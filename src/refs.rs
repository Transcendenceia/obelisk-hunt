//! Reference index loader for Stanford Clustered Obelisks (nucleotide 21-mers and Oblin AA 8-mers).

use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufRead, BufReader};
use std::path::Path;

use anyhow::{Context, Result};

use crate::seq::{encode_aa_8mer, for_each_canonical_21mer, scan_circular_orfs};

/// Pre-indexed Obelisk nucleotide 21-mers and Oblin amino-acid 8-mers.
#[derive(Debug)]
pub struct RefIndex {
    /// Canonical DNA 21-mer -> index into `names`.
    pub dna_kmers: HashMap<u64, u32>,
    /// Oblin amino-acid 8-mers for distant translated homology detection.
    pub oblin_aa8: HashSet<u64>,
    /// Reference Obelisk labels (`Obelisk_ID|Obelisk_name`).
    pub names: Vec<String>,
}

impl RefIndex {
    /// Loads one or more Stanford `Clustered_Obelisks` TSV files (7 or 8 columns).
    pub fn load_tsvs(paths: &[impl AsRef<Path>]) -> Result<Self> {
        let mut dna_kmers = HashMap::with_capacity(2_500_000);
        let mut oblin_aa8 = HashSet::with_capacity(400_000);
        let mut names = Vec::with_capacity(22_000);

        for path in paths {
            let p = path.as_ref();
            let file = File::open(p).with_context(|| format!("opening {}", p.display()))?;
            let reader = BufReader::new(file);
            for (idx, line_res) in reader.lines().enumerate() {
                let line = line_res?;
                if idx == 0 || line.is_empty() {
                    continue;
                }
                let cols: Vec<&str> = line.split('\t').collect();
                if cols.len() < 7 {
                    continue;
                }
                let ob_id = cols[0].trim();
                let ob_name = cols[1].trim();
                let nt_seq = cols[6].trim().as_bytes();
                let orf_aa = cols.get(7).copied().unwrap_or("").trim().as_bytes();

                let ref_idx = names.len() as u32;
                let label = if ob_name == "." || ob_name.is_empty() {
                    ob_id.to_owned()
                } else {
                    format!("{ob_id}|{ob_name}")
                };
                names.push(label);

                // Stride 3 keeps RAM compact while preserving high recall on >=40 nt contigs.
                for_each_canonical_21mer(nt_seq, 3, |kmer| {
                    dna_kmers.entry(kmer).or_insert(ref_idx);
                });

                if orf_aa.len() >= 8 && orf_aa != b"." {
                    for w in orf_aa.windows(8) {
                        if let Some(code) = encode_aa_8mer(w) {
                            oblin_aa8.insert(code);
                        }
                    }
                }
            }
        }

        dna_kmers.shrink_to_fit();
        oblin_aa8.shrink_to_fit();
        Ok(Self {
            dna_kmers,
            oblin_aa8,
            names,
        })
    }

    /// Indexes additional circular Obelisk reference sequences from a FASTA file
    /// at full nucleotide resolution (stride 1, including circular wrap-around junction)
    /// and adds their longest circular ORF amino-acid 8-mers.
    ///
    /// Extra references take precedence over catalog entries on shared 21-mers so targeted
    /// queries (e.g. `Clonal_eCLIP_Obelisk_1003nt.fa`) are accurately attributed in `best_known_ref`.
    pub fn add_fasta(&mut self, path: impl AsRef<Path>) -> Result<usize> {
        let path = path.as_ref();
        let file = File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let reader = BufReader::new(file);
        let mut added = 0usize;
        let mut cur_name = String::new();
        let mut cur_seq: Vec<u8> = Vec::new();
        let empty_aa = HashSet::new();

        let mut flush = |name: &str, seq: &[u8]| {
            if name.is_empty() || seq.len() < 25 {
                return;
            }
            let ref_idx = self.names.len() as u32;
            self.names.push(name.to_owned());
            let mut circular = Vec::with_capacity(seq.len() + 20);
            circular.extend_from_slice(seq);
            circular.extend_from_slice(&seq[..20.min(seq.len())]);
            for_each_canonical_21mer(&circular, 1, |kmer| {
                self.dna_kmers.insert(kmer, ref_idx);
            });
            let (_, best_orf, _) = scan_circular_orfs(seq, &empty_aa);
            if best_orf.len() >= 8 {
                for w in best_orf.as_bytes().windows(8) {
                    if let Some(code) = encode_aa_8mer(w) {
                        self.oblin_aa8.insert(code);
                    }
                }
            }
            added += 1;
        };

        for line_res in reader.lines() {
            let line = line_res?;
            let trimmed = line.trim();
            if let Some(hdr) = trimmed.strip_prefix('>') {
                flush(&cur_name, &cur_seq);
                hdr.split_whitespace()
                    .next()
                    .unwrap_or("")
                    .clone_into(&mut cur_name);
                cur_seq.clear();
            } else if !trimmed.is_empty() {
                cur_seq.extend_from_slice(trimmed.as_bytes());
            }
        }
        flush(&cur_name, &cur_seq);
        Ok(added)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    #[test]
    fn add_fasta_indexes_circular_junction_and_oblin_orf() {
        let mut seq = String::from("ATG");
        for _ in 0..99 {
            seq.push_str("GCT");
        }
        seq.push_str("TAA");
        // Append distinct flanking bases so the end->start wrap-around 21-mer is unique.
        let tail = "ACGTTGCATGCATGCCAATTGG";
        seq.push_str(tail);

        let tmp_path =
            std::env::temp_dir().join(format!("obelisk_hunt_refs_test_{}.fa", std::process::id()));
        {
            let mut f = File::create(&tmp_path).expect("create temp fasta");
            writeln!(f, ">Test_Circular_Obelisk extra description").expect("write hdr");
            writeln!(f, "{seq}").expect("write seq");
        }

        let mut index = RefIndex {
            dna_kmers: HashMap::new(),
            oblin_aa8: HashSet::new(),
            names: Vec::new(),
        };
        let added = index.add_fasta(&tmp_path).expect("add_fasta succeeds");
        let _ = std::fs::remove_file(&tmp_path);

        assert_eq!(added, 1, "expected 1 FASTA record added");
        assert_eq!(index.names, vec!["Test_Circular_Obelisk"]);

        // Verify a 21-mer spanning the circular end->start junction is indexed.
        let junction = format!("{}{}", &seq[seq.len() - 10..], &seq[..11]);
        let mut junction_kmer = None;
        for_each_canonical_21mer(junction.as_bytes(), 1, |k| junction_kmer = Some(k));
        let k = junction_kmer.expect("valid 21-mer");
        assert_eq!(
            index.dna_kmers.get(&k),
            Some(&0),
            "circular wrap-around 21-mer must be indexed"
        );
        assert!(
            !index.oblin_aa8.is_empty(),
            "circular ORF AA 8-mers should be populated"
        );

        // Verify extra FASTA overrides an already-indexed catalog k-mer.
        let mut with_base = RefIndex {
            dna_kmers: HashMap::from([(k, 0)]),
            oblin_aa8: HashSet::new(),
            names: vec!["Base_Catalog_Ref".to_owned()],
        };
        {
            let mut f = File::create(&tmp_path).expect("create temp fasta");
            writeln!(f, ">Targeted_Extra_Ref").expect("write hdr");
            writeln!(f, "{seq}").expect("write seq");
        }
        with_base.add_fasta(&tmp_path).expect("add_fasta succeeds");
        let _ = std::fs::remove_file(&tmp_path);
        assert_eq!(
            with_base.dna_kmers.get(&k),
            Some(&1),
            "extra FASTA must take precedence over catalog reference on shared 21-mers"
        );
    }
}
