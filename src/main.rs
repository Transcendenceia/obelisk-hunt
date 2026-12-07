//! `obelisk-hunt`: High-throughput Rust scanner for discovering hidden cellular hosts
//! of known and *de novo* Obelisks across pure microbial isolate RNA-seq runs in Logan (`s3://logan-pub`).

mod graph;
mod refs;
mod seq;

use std::env;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Cursor, Read, Write};
use std::path::Path;
use std::sync::Mutex;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Duration;

use anyhow::{Context, Result, bail};
use rayon::prelude::*;

use crate::graph::{RunReport, analyze_logan_stream};
use crate::refs::RefIndex;
use crate::seq::{complexity_6mer_ratio, rod_pairing_score, scan_circular_orfs};

/// Default max compressed `.contigs.fa.zst` size to download per run (25 MB).
/// Override via the positional `[max_mb]` argument of `scan` (typically 50–250 MB for deep human runs).
const DEFAULT_MAX_COMPRESSED_MB: usize = 25;
const BYTES_PER_MIB: usize = 1024 * 1024;

#[derive(Debug, Clone)]
struct RunMeta {
    run: String,
    organism: String,
    bioproject: String,
    biosample: String,
}

fn build_http_agent() -> ureq::Agent {
    ureq::AgentBuilder::new()
        .timeout_connect(Duration::from_secs(15))
        .timeout_read(Duration::from_secs(180))
        .build()
}

fn fetch_and_scan(
    agent: &ureq::Agent,
    meta: &RunMeta,
    refs: &RefIndex,
    max_compressed_bytes: usize,
) -> RunReport {
    let url = format!(
        "https://s3.amazonaws.com/logan-pub/c/{}/{}.contigs.fa.zst",
        meta.run, meta.run
    );

    let resp = match agent.get(&url).call() {
        Ok(r) => r,
        Err(ureq::Error::Status(404, _)) => {
            return empty_report(meta, "not_in_logan", 0);
        }
        Err(e) => {
            return empty_report(meta, &format!("http_err:{e}"), 0);
        }
    };

    if let Some(cl) = resp
        .header("Content-Length")
        .and_then(|s| s.parse::<usize>().ok())
        && cl > max_compressed_bytes
    {
        return empty_report(meta, "skipped_too_large", cl);
    }

    let mut compressed = Vec::new();
    let limit = max_compressed_bytes.saturating_add(1) as u64;
    if let Err(e) = resp.into_reader().take(limit).read_to_end(&mut compressed) {
        return empty_report(meta, &format!("read_err:{e}"), compressed.len());
    }
    if compressed.len() > max_compressed_bytes {
        return empty_report(meta, "skipped_too_large", compressed.len());
    }

    let decoder = match zstd::stream::read::Decoder::new(Cursor::new(&compressed)) {
        Ok(d) => d,
        Err(e) => return empty_report(meta, &format!("zstd_err:{e}"), compressed.len()),
    };

    match analyze_logan_stream(
        decoder,
        &meta.run,
        &meta.organism,
        &meta.bioproject,
        &meta.biosample,
        compressed.len(),
        refs,
    ) {
        Ok(report) => report,
        Err(e) => empty_report(meta, &format!("parse_err:{e}"), compressed.len()),
    }
}

fn empty_report(meta: &RunMeta, status: &str, compressed_bytes: usize) -> RunReport {
    RunReport {
        run: meta.run.clone(),
        organism: meta.organism.clone(),
        bioproject: meta.bioproject.clone(),
        biosample: meta.biosample.clone(),
        status: status.to_owned(),
        compressed_bytes,
        total_contigs: 0,
        total_bp: 0,
        known_kmer_hits_total: 0,
        known_kmer_contigs: 0,
        known_kmer_max_cov: 0.0,
        best_known_ref: None,
        candidates: Vec::new(),
    }
}

fn load_default_refs(ref_dir: &Path) -> Result<RefIndex> {
    // Use only the stringent curated Obelisk clustering (excludes rRNA/tRNA noise in nonstringent).
    let p1 = ref_dir.join("Supplementary_table_1_stringent_Obelisk_clustering_011724.tsv");
    RefIndex::load_tsvs(&[p1])
}

fn run_calibrate(ref_dir: &Path) -> Result<()> {
    eprintln!("Loading Stanford Obelisk references...");
    let refs = load_default_refs(ref_dir)?;
    eprintln!(
        "Loaded {} Obelisks | {} canonical DNA 21-mers | {} Oblin AA 8-mers",
        refs.names.len(),
        refs.dna_kmers.len(),
        refs.oblin_aa8.len()
    );

    let alpha_path = ref_dir
        .parent()
        .unwrap_or(ref_dir)
        .join("alpha_sanguinis.fa");
    if let Ok(content) = fs::read_to_string(&alpha_path) {
        let mut hdr = String::new();
        let mut seq = Vec::new();
        let check_ref = |h: &str, s: &[u8]| {
            if h.contains("full_nt") && !s.is_empty() {
                let rod = rod_pairing_score(s);
                let comp = complexity_6mer_ratio(s);
                let (orf_len, _, aa_hits) = scan_circular_orfs(s, &refs.oblin_aa8);
                println!(
                    "REF {h} | len={} rod={rod:.3} comp={comp:.3} orf={orf_len}aa aa8_hits={aa_hits}",
                    s.len()
                );
            }
        };
        for line in content.lines() {
            if line.starts_with('>') {
                if !hdr.is_empty() {
                    check_ref(&hdr, &seq);
                }
                line.clone_into(&mut hdr);
                seq.clear();
            } else {
                seq.extend_from_slice(line.trim().as_bytes());
            }
        }
        if !hdr.is_empty() {
            check_ref(&hdr, &seq);
        }
    }

    let controls = vec![
        RunMeta {
            run: "SRR5950468".to_owned(),
            organism: "positive_ctrl_human_gut_alpha".to_owned(),
            bioproject: "CTRL".to_owned(),
            biosample: "CTRL".to_owned(),
        },
        RunMeta {
            run: "SRR11790914".to_owned(),
            organism: "positive_ctrl_S_sanguinis_SK36_25000x".to_owned(),
            bioproject: "CTRL".to_owned(),
            biosample: "CTRL".to_owned(),
        },
        RunMeta {
            run: "SRR24578654".to_owned(),
            organism: "negative_ctrl_S_sanguinis_SK36_no_obelisk".to_owned(),
            bioproject: "CTRL".to_owned(),
            biosample: "CTRL".to_owned(),
        },
    ];

    let agent = build_http_agent();
    let max_bytes = DEFAULT_MAX_COMPRESSED_MB * BYTES_PER_MIB;
    for meta in &controls {
        let rep = fetch_and_scan(&agent, meta, &refs, max_bytes);
        println!(
            "CTRL {} ({}) -> status={} bytes={} contigs={} known_kmers={} max_cov={:.1} ref={:?} candidates={}",
            rep.run,
            rep.organism,
            rep.status,
            rep.compressed_bytes,
            rep.total_contigs,
            rep.known_kmer_hits_total,
            rep.known_kmer_max_cov,
            rep.best_known_ref,
            rep.candidates.len()
        );
        for c in &rep.candidates {
            println!(
                "   HIT kind={} len={} cov={:.1} nodes={} rod={:.3} orf={}aa aa8={} dna21={} ref={:?}",
                c.kind,
                c.length,
                c.mean_cov,
                c.nodes_used,
                c.rod_score,
                c.longest_orf_aa,
                c.oblin_aa8_hits,
                c.known_dna_kmer_hits,
                c.best_known_ref
            );
        }
    }
    Ok(())
}

fn run_scan(
    ref_dir: &Path,
    input_tsv: &Path,
    output_jsonl: &Path,
    threads: usize,
    max_mb: usize,
    extra_fasta: Option<&Path>,
) -> Result<()> {
    if threads == 0 {
        bail!("threads must be >= 1");
    }
    let max_compressed_bytes = max_mb
        .checked_mul(BYTES_PER_MIB)
        .filter(|&b| b > 0)
        .context("max_mb must be a positive integer without byte overflow")?;

    let mut refs = load_default_refs(ref_dir)?;
    if let Some(extra) = extra_fasta {
        let added = refs.add_fasta(extra)?;
        eprintln!(
            "Added {added} extra reference Obelisks from {}",
            extra.display()
        );
    }
    eprintln!(
        "Loaded {} Obelisks ({} DNA 21-mers, {} Oblin AA 8-mers)",
        refs.names.len(),
        refs.dna_kmers.len(),
        refs.oblin_aa8.len()
    );

    let file = File::open(input_tsv).with_context(|| format!("opening {}", input_tsv.display()))?;
    let mut runs = Vec::new();
    for (idx, line_res) in BufReader::new(file).lines().enumerate() {
        let line = line_res?;
        if idx == 0 && line.starts_with("run\t") {
            continue;
        }
        let cols: Vec<&str> = line.split('\t').collect();
        if cols.is_empty() || cols[0].trim().is_empty() {
            continue;
        }
        runs.push(RunMeta {
            run: cols[0].trim().to_owned(),
            organism: cols.get(1).copied().unwrap_or("").trim().to_owned(),
            bioproject: cols.get(2).copied().unwrap_or("").trim().to_owned(),
            biosample: cols.get(3).copied().unwrap_or("").trim().to_owned(),
        });
    }
    eprintln!(
        "Scanning {} SRA runs using {threads} threads (max {max_mb} MB/run)...",
        runs.len()
    );

    let out = File::create(output_jsonl)
        .with_context(|| format!("creating {}", output_jsonl.display()))?;
    let writer = Mutex::new(BufWriter::new(out));
    let agent = build_http_agent();

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .context("building rayon pool")?;

    let done = AtomicUsize::new(0);
    let hits_found = AtomicUsize::new(0);
    let total = runs.len();

    pool.install(|| -> Result<()> {
        runs.par_iter().try_for_each(|meta| -> Result<()> {
            let rep = fetch_and_scan(&agent, meta, &refs, max_compressed_bytes);
            let n = done.fetch_add(1, Ordering::Relaxed) + 1;
            if !rep.candidates.is_empty() || rep.known_kmer_hits_total >= 10 {
                hits_found.fetch_add(1, Ordering::Relaxed);
                eprintln!(
                    "  [HIT {n}/{total}] {} | {} | {} | known_kmers={} max_cov={:.1} cands={} best={:?}",
                    rep.run,
                    rep.organism,
                    rep.bioproject,
                    rep.known_kmer_hits_total,
                    rep.known_kmer_max_cov,
                    rep.candidates.len(),
                    rep.best_known_ref
                );
            } else if n % 25 == 0 || n == total {
                eprintln!(
                    "  [progress {n}/{total}] hits_so_far={}",
                    hits_found.load(Ordering::Relaxed)
                );
            }
            let mut guard = writer.lock().expect("output writer lock poisoned");
            serde_json::to_writer(&mut *guard, &rep)?;
            writeln!(&mut *guard)?;
            if n % 25 == 0 {
                guard.flush()?;
            }
            Ok(())
        })
    })?;

    writer
        .into_inner()
        .expect("output writer lock poisoned")
        .flush()?;
    eprintln!(
        "Done. Scanned {total} runs -> wrote {} (runs with signals: {})",
        output_jsonl.display(),
        hits_found.load(Ordering::Relaxed)
    );
    Ok(())
}

fn parse_positive_usize(raw: &str, name: &str) -> Result<usize> {
    let value = raw
        .parse::<usize>()
        .with_context(|| format!("invalid integer for {name}: {raw:?}"))?;
    if value == 0 {
        bail!("{name} must be >= 1");
    }
    Ok(value)
}

fn main() -> Result<()> {
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        bail!(
            "usage: obelisk-hunt <calibrate <ref_dir> | scan <ref_dir> <runs.tsv> <out.jsonl> [threads] [max_mb] [extra_refs.fa]>"
        );
    }
    match args[1].as_str() {
        "calibrate" => {
            let ref_dir = args
                .get(2)
                .map_or_else(|| Path::new("refs/Clustered_Obelisks"), Path::new);
            run_calibrate(ref_dir)
        }
        "scan" => {
            if args.len() < 5 {
                bail!(
                    "usage: obelisk-hunt scan <ref_dir> <runs.tsv> <out.jsonl> [threads] [max_mb] [extra_refs.fa]"
                );
            }
            let threads = match args.get(5) {
                Some(s) => parse_positive_usize(s, "threads")?,
                None => 8,
            };
            let max_mb = match args.get(6) {
                Some(s) => parse_positive_usize(s, "max_mb")?,
                None => DEFAULT_MAX_COMPRESSED_MB,
            };
            let extra_fasta = args.get(7).map(Path::new);
            run_scan(
                Path::new(&args[2]),
                Path::new(&args[3]),
                Path::new(&args[4]),
                threads,
                max_mb,
                extra_fasta,
            )
        }
        other => bail!("unknown command: {other}"),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parse_positive_usize_rejects_zero_and_invalid() {
        assert!(parse_positive_usize("0", "threads").is_err());
        assert!(parse_positive_usize("-1", "threads").is_err());
        assert!(parse_positive_usize("abc", "max_mb").is_err());
        assert_eq!(parse_positive_usize("1", "threads").expect("1 is valid"), 1);
        assert_eq!(
            parse_positive_usize("16", "max_mb").expect("16 is valid"),
            16
        );
    }
}
