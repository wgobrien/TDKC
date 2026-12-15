mod cache;
use crate::references;
use anyhow::{Context, Result};
pub(crate) use cache::installed;
use hyperloglogplus::{HyperLogLog, HyperLogLogPlus};
use rayon::prelude::*;
use std::fs::File;
use std::io::Read;
use std::sync::atomic::{AtomicU64, AtomicU8, Ordering};
use std::sync::Arc;
use std::time::Instant;
use std::{collections::HashSet, path::PathBuf};

use crate::database::DomainBloomFilter;
use crate::hash::{bloom_hash_pair, BuildFmix64Hasher};
use crate::minimizer::MinimizerScanner;
use crate::taxonomy::{TAXID_ARCHAEA, TAXID_BACTERIA, TAXID_FUNGI, TAXID_VIRAL};
use crate::utils::{init_thread_pool, scan_fasta_ranges_parallel, ProgressBar};

const RAW_FPR: f64 = 0.0001;

const BACTERIA: usize = 0;
const OTHER: usize = 4;
const GROUP_NAMES: [&str; 5] = ["bacteria", "archaea", "viral", "fungi", "other"];

struct AtomicBloom {
    data: Vec<AtomicU8>,
    num_hashes: u32,
    num_bits: u64,
}

impl AtomicBloom {
    fn new(expected_items: usize, fpr: f64) -> Self {
        let n = (expected_items.max(1)) as f64;
        let ln2 = std::f64::consts::LN_2;
        let m = (-n * fpr.ln() / (ln2 * ln2)).ceil() as u64;
        let k = ((m as f64 / n) * ln2).round() as u32;
        let k = k.max(1);

        let num_bytes = ((m + 7) / 8) as usize;
        // AtomicU8 is repr(transparent) over u8 (same size and alignment = 1).
        // Allocating via vec![0u8; num_bytes] uses OS zero-pages (calloc) instead of
        // pushing one byte at a time on a single thread.
        let raw = vec![0u8; num_bytes];
        let data: Vec<AtomicU8> = unsafe {
            let mut raw = std::mem::ManuallyDrop::new(raw);
            Vec::from_raw_parts(raw.as_mut_ptr() as *mut AtomicU8, raw.len(), raw.capacity())
        };

        eprintln!(
            "  {} bits ({:.2} GiB), {} hashes for {} items @ {}% FPR",
            m,
            num_bytes as f64 / 1_073_741_824.0,
            k,
            expected_items,
            fpr * 100.0
        );

        Self {
            data,
            num_hashes: k,
            num_bits: m,
        }
    }

    #[inline]
    fn insert(&self, item: u64) {
        let (h1, h2) = bloom_hash_pair(item);
        for i in 0..self.num_hashes {
            let bit_pos = (h1.wrapping_add((i as u64).wrapping_mul(h2))) % self.num_bits;
            let byte_idx = (bit_pos / 8) as usize;
            let bit_mask = 1u8 << (bit_pos % 8);
            if self.data[byte_idx].load(Ordering::Relaxed) & bit_mask == 0 {
                self.data[byte_idx].fetch_or(bit_mask, Ordering::Relaxed);
            }
        }
    }

    #[inline]
    fn contains(&self, item: u64) -> bool {
        let (h1, h2) = bloom_hash_pair(item);
        for i in 0..self.num_hashes {
            let bit_pos = (h1.wrapping_add((i as u64).wrapping_mul(h2))) % self.num_bits;
            let byte_idx = (bit_pos / 8) as usize;
            let bit_mask = 1u8 << (bit_pos % 8);
            if self.data[byte_idx].load(Ordering::Relaxed) & bit_mask == 0 {
                return false;
            }
        }
        true
    }

    fn into_filter(self) -> DomainBloomFilter {
        let (k, m) = (self.num_hashes, self.num_bits);
        DomainBloomFilter::new(
            self.data.into_iter().map(|a| a.into_inner()).collect(),
            k,
            m,
        )
    }
}

pub struct BuildDomainConfig {
    pub db_dir: String,
    pub threads: usize,
    pub fpr: f64,
    pub verify_cache: bool,
    pub bacteria: bool,
    pub archaea: bool,
    pub viral: bool,
    pub fungi: bool,
}

struct RefFile {
    path: PathBuf,
    group: usize,
}

type Hll = HyperLogLogPlus<u64, BuildFmix64Hasher>;

fn new_hll() -> Hll {
    HyperLogLogPlus::<u64, BuildFmix64Hasher>::new(16, BuildFmix64Hasher::default()).unwrap()
}

pub fn run_build_domain(config: BuildDomainConfig) -> Result<()> {
    init_thread_pool(config.threads);

    let total_start = Instant::now();
    let db_path = std::path::PathBuf::from(&config.db_dir);
    let db_prefix = db_path.join("db").to_string_lossy().into_owned();
    let genome_dir = db_path.join("genome");

    let (k, l, spaced_seed_mask, toggle_mask) = load_db_meta(&db_prefix)?;
    let scanner = MinimizerScanner::new(k, l, spaced_seed_mask, toggle_mask);

    let none_specified = !config.bacteria && !config.archaea && !config.viral && !config.fungi;
    anyhow::ensure!(
        config.fpr > 0.0 && config.fpr < 1.0,
        "--fpr must be between 0 and 1"
    );
    crate::prep::check_ready(&db_path)?;
    let _lock = references::lock(&genome_dir)?;
    anyhow::ensure!(
        db_path.join("target.fasta").is_file(),
        "Missing target.fasta. Prepare targets before building domain filters"
    );
    let sources = references::discover(&db_path)?;
    let hashes = references::inventory(&db_path, &sources)?;
    let mut cache = cache::Cache::open(
        &db_path,
        &sources,
        &hashes,
        (k, l, spaced_seed_mask, toggle_mask),
        config.fpr,
    )?;
    let mut group_taxids = vec![TAXID_BACTERIA, TAXID_ARCHAEA, TAXID_VIRAL, TAXID_FUNGI, 0];
    let mut group_names: Vec<String> = GROUP_NAMES.iter().map(|n| n.to_string()).collect();
    let mut requested = Vec::new();
    let mut ref_files = Vec::new();
    let (mut reused, mut bytes) = (0, 0u64);
    eprintln!("Checking domain Bloom filter cache...");
    for (index, source) in sources.iter().enumerate() {
        let group = if let Some(domain) = &source.domain {
            let g = group_taxids
                .iter()
                .position(|&t| t == domain.taxid)
                .unwrap_or_else(|| {
                    group_taxids.push(domain.taxid);
                    group_names.push(domain.label.clone());
                    group_taxids.len() - 1
                });
            let selected = none_specified
                || match domain.label.as_str() {
                    "bacteria" => config.bacteria,
                    "archaea" => config.archaea,
                    "viral" | "viruses" => config.viral,
                    "fungi" => config.fungi,
                    _ => false,
                };
            if selected {
                let entry = cache.entry(index, &source.id);
                if let Some(size) = cache.hit(&entry, config.verify_cache)? {
                    cache.link(&entry)?;
                    reused += 1;
                    bytes += size;
                    eprintln!("  {} REUSE {}", source.id, &entry.key[..12]);
                } else {
                    eprintln!("  {} REBUILD {}", source.id, &entry.key[..12]);
                    requested.push((g, source, entry));
                }
            }
            g
        } else {
            OTHER
        };
        for path in &source.paths {
            if path.metadata()?.len() > 0 {
                ref_files.push(RefFile {
                    path: path.clone(),
                    group,
                });
            }
        }
    }
    eprintln!(
        "{} filters reused ({} bytes), {} require construction [{:.2}s]",
        reused,
        bytes,
        requested.len(),
        total_start.elapsed().as_secs_f64()
    );
    if requested.is_empty() {
        return Ok(());
    }
    // A raw group is only used to challenge outputs belonging to other groups.
    ref_files.retain(|f| requested.iter().any(|(g, _, _)| *g != f.group));
    let ngroups = group_taxids.len();
    let excluded = Arc::new(references::targets(&db_path)?);
    eprintln!("\nPass A: estimating unique minimizers per domain group over the reference...");
    let t = Instant::now();
    let rec_counts: Vec<AtomicU64> = (0..ngroups).map(|_| AtomicU64::new(0)).collect();
    let total_ref_bytes: u64 = ref_files
        .iter()
        .map(|f| f.path.metadata().map(|m| m.len()).unwrap_or(0))
        .sum();
    let ref_jobs: Vec<(PathBuf, usize)> = ref_files
        .iter()
        .map(|f| (f.path.clone(), f.group))
        .collect();

    let mut hlls = {
        let progress = ProgressBar::new("Pass A", total_ref_bytes);
        let partials = scan_fasta_ranges_parallel(
            &ref_jobs,
            Some(&progress),
            || ((0..ngroups).map(|_| new_hll()).collect::<Vec<Hll>>(), Vec::<u64>::new()),
            |(local, mins), g, _id, seq| {
                rec_counts[g].fetch_add(1, Ordering::Relaxed);
                scanner.scan_into(seq, mins);
                mins.dedup();
                for &m in mins.iter() {
                    if m != u64::MAX {
                        local[g].insert(&m);
                    }
                }
            },
        )?;
        progress.finish();
        let merged = partials
            .into_par_iter()
            .map(|(h, _)| h)
            .reduce(Vec::new, merge_hll_vecs);
        if merged.is_empty() {
            (0..ngroups).map(|_| new_hll()).collect()
        } else {
            merged
        }
    };
    let mut raw_counts = vec![0usize; ngroups];
    for g in 0..ngroups {
        raw_counts[g] = hlls[g].count().round() as usize;
        eprintln!(
            "  {:9} {:>9} records  ~{} unique minimizers",
            group_names[g],
            rec_counts[g].load(Ordering::Relaxed),
            raw_counts[g]
        );
    }
    drop(hlls);
    eprintln!("  [pass A] {:.1}s", t.elapsed().as_secs_f64());

    eprintln!(
        "\nPass B: building raw per-group filters @ {}% FPR...",
        RAW_FPR * 100.0
    );
    let t = Instant::now();
    let mut raw: Vec<Option<AtomicBloom>> = (0..ngroups)
        .map(|g| {
            if raw_counts[g] == 0 {
                None
            } else {
                eprintln!(" {}:", group_names[g]);
                Some(AtomicBloom::new(raw_counts[g], RAW_FPR))
            }
        })
        .collect();
    {
        let raw_ref = &raw;
        let progress = ProgressBar::new("Pass B", total_ref_bytes);
        scan_fasta_ranges_parallel(
            &ref_jobs,
            Some(&progress),
            Vec::<u64>::new,
            |mins, g, _id, seq| {
                if let Some(b) = &raw_ref[g] {
                    scanner.scan_into(seq, mins);
                    mins.dedup();
                    for &m in mins.iter() {
                        if m != u64::MAX {
                            b.insert(m);
                        }
                    }
                }
            },
        )?;
        progress.finish();
    }
    eprintln!("  [pass B] {:.1}s", t.elapsed().as_secs_f64());

    // bacteria last so its raw filter, the largest, is freed before its output filter is built
    requested.sort_by_key(|(g, _, _)| (*g == BACTERIA, *g));
    for (d, source, entry) in requested {
        if d == BACTERIA {
            raw[BACTERIA] = None;
        }
        let filter = build_distilled(d, source, &raw, &scanner, &excluded, config.fpr)?;
        cache.publish(&entry, filter)?;
        cache.link(&entry)?;
    }

    eprintln!(
        "\nDone. It took {:.2}s",
        total_start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn build_distilled(
    d: usize,
    source: &references::Source,
    raw: &[Option<AtomicBloom>],
    scanner: &MinimizerScanner,
    excluded: &Arc<HashSet<String>>,
    fpr: f64,
) -> Result<DomainBloomFilter> {
    let name = &source.id;
    eprintln!("\nDomain {}:", name);
    let others: Vec<&AtomicBloom> = (0..raw.len())
        .filter(|&g| g != d)
        .filter_map(|g| raw[g].as_ref())
        .collect();
    let exclusive = |m: u64| !others.iter().any(|b| b.contains(m));

    let t = Instant::now();
    let total = AtomicU64::new(0);
    let kept = AtomicU64::new(0);
    let total_bytes: u64 = source
        .paths
        .iter()
        .map(|p| p.metadata().map(|m| m.len()).unwrap_or(0))
        .sum();
    let file_jobs: Vec<(PathBuf, ())> = source.paths.iter().map(|p| (p.clone(), ())).collect();

    let mut hll = {
        let progress = ProgressBar::new(format!("Pass C ({name})"), total_bytes);
        let partials = scan_fasta_ranges_parallel(
            &file_jobs,
            Some(&progress),
            || (new_hll(), Vec::<u64>::new(), 0u64, 0u64),
            |(h, mins, tot, kp), (), id, seq| {
                if excluded.contains(id) {
                    return;
                }
                scanner.scan_into(seq, mins);
                let mut prev = u64::MAX;
                let mut prev_excl = false;
                for &m in mins.iter() {
                    if m == u64::MAX {
                        prev = u64::MAX;
                        continue;
                    }
                    *tot += 1;
                    if m != prev {
                        prev = m;
                        prev_excl = exclusive(m);
                        if prev_excl {
                            h.insert(&m);
                        }
                    }
                    if prev_excl {
                        *kp += 1;
                    }
                }
            },
        )?;
        progress.finish();
        for (_, _, tot, kp) in &partials {
            total.fetch_add(*tot, Ordering::Relaxed);
            kept.fetch_add(*kp, Ordering::Relaxed);
        }
        partials
            .into_par_iter()
            .map(|(h, _, _, _)| h)
            .reduce(new_hll, |mut a, b| {
                a.merge(&b).unwrap();
                a
            })
    };
    let unique = hll.count().round() as usize;
    let (tot, kp) = (total.load(Ordering::Relaxed), kept.load(Ordering::Relaxed));
    eprintln!("  Pass C: {} minimizers (incl. duplicates), {} domain-exclusive ({:.4}% removed), ~{} unique exclusive  [{:.1}s]",
        tot, kp, 100.0 * (tot - kp) as f64 / tot.max(1) as f64, unique, t.elapsed().as_secs_f64());
    if unique == 0 {
        eprintln!("WARNING: no domain-exclusive minimizers for {}", name);
    }

    let t = Instant::now();
    let bloom = AtomicBloom::new(unique, fpr);
    {
        let bloom_ref = &bloom;
        let progress = ProgressBar::new(format!("Pass D ({name})"), total_bytes);
        scan_fasta_ranges_parallel(
            &file_jobs,
            Some(&progress),
            Vec::<u64>::new,
            |mins, (), id, seq| {
                if excluded.contains(id) {
                    return;
                }
                scanner.scan_into(seq, mins);
                mins.dedup();
                for &m in mins.iter() {
                    if m != u64::MAX && exclusive(m) {
                        bloom_ref.insert(m);
                    }
                }
            },
        )?;
        progress.finish();
    }
    eprintln!("  Pass D: inserted [{:.1}s]", t.elapsed().as_secs_f64());

    Ok(bloom.into_filter())
}

fn merge_hll_vecs(mut a: Vec<Hll>, b: Vec<Hll>) -> Vec<Hll> {
    if a.is_empty() {
        return b;
    }
    for (x, y) in a.iter_mut().zip(b.iter()) {
        x.merge(y).unwrap();
    }
    a
}

fn load_db_meta(prefix: &str) -> Result<(usize, usize, u64, u64)> {
    let mut f = File::open(format!("{}.meta", prefix))
        .context("Cannot open .meta file to read scanner parameters")?;
    let mut buf4 = [0u8; 4];
    let mut buf8 = [0u8; 8];

    f.read_exact(&mut buf4)?;
    let k = u32::from_le_bytes(buf4) as usize;
    f.read_exact(&mut buf4)?;
    let l = u32::from_le_bytes(buf4) as usize;
    f.read_exact(&mut buf8)?;
    let spaced_seed_mask = u64::from_le_bytes(buf8);
    f.read_exact(&mut buf8)?;
    let toggle_mask = u64::from_le_bytes(buf8);

    Ok((k, l, spaced_seed_mask, toggle_mask))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn distills_registered_custom_domains_against_each_other() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("tdkc-domain-merge-{}", std::process::id()));
        std::fs::create_dir_all(dir.join("genome"))?;
        std::fs::create_dir_all(dir.join("taxonomy"))?;
        let result = (|| -> Result<()> {
            std::fs::copy("data/influenza_test_db/db.meta", dir.join("db.meta"))?;
            std::fs::write(dir.join("taxonomy/nodes.dmp"), "1\t|\t1\t|\tno rank\t|\n")?;
            std::fs::write(dir.join("prelim_map.txt"), "")?;
            std::fs::write(dir.join("target.fasta"), "")?;
            let (k, l, seed, toggle) = load_db_meta(&dir.join("db").to_string_lossy())?;
            let scanner = MinimizerScanner::new(k, l, seed, toggle);
            let mut state = 42u64;
            let mut sequence = || -> Vec<u8> {
                (0..k)
                    .map(|_| {
                        state ^= state << 13;
                        state ^= state >> 7;
                        state ^= state << 17;
                        b"ACGT"[(state & 3) as usize]
                    })
                    .collect()
            };
            let shared = sequence();
            let unique = [sequence(), sequence(), sequence()];
            let mut domains = Vec::new();
            for (i, (label, taxid)) in [("bacteria", 2), ("viral", 10239), ("human", 9606)]
                .into_iter()
                .enumerate()
            {
                let identity = format!("{label}_custom");
                let fasta = format!("_domain.{identity}.fna");
                std::fs::write(
                    dir.join("genome").join(&fasta),
                    format!(
                        ">shared\n{}\n>unique\n{}\n",
                        String::from_utf8_lossy(&shared),
                        String::from_utf8_lossy(&unique[i]),
                    ),
                )?;
                domains.push(crate::custom::CustomDomain {
                    identity,
                    label: label.into(),
                    taxid,
                    fasta,
                    sha256: String::new(),
                });
            }
            crate::custom::save_domains(&dir, &domains)?;
            run_build_domain(BuildDomainConfig {
                db_dir: dir.to_string_lossy().into_owned(),
                threads: 2,
                fpr: 1e-8,
                verify_cache: true,
                bacteria: false,
                archaea: false,
                viral: false,
                fungi: false,
            })?;
            let mut mins = Vec::new();
            for (i, domain) in domains.iter().enumerate() {
                let filter = DomainBloomFilter::load(
                    &dir.join(format!("db.{}.bloom", domain.identity))
                        .to_string_lossy(),
                )?;
                scanner.scan_into(&unique[i], &mut mins);
                assert!(mins.iter().any(|&m| m != u64::MAX));
                assert!(mins.iter().all(|&m| m == u64::MAX || filter.contains(m)));
                scanner.scan_into(&shared, &mut mins);
                assert!(mins.iter().all(|&m| m == u64::MAX || !filter.contains(m)));
            }
            Ok(())
        })();
        std::fs::remove_dir_all(dir)?;
        result
    }
}
