use std::collections::{BTreeSet, HashMap, HashSet};
use std::sync::{Arc, RwLock};
use std::time::Instant;
use anyhow::Result;
use boomphf::Mphf;
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use crate::database::{AccessionRegistry, EqClassAccessions, KmerDatabase};
use crate::minimizer::{create_spaced_seed_mask, MinimizerScanner, SPACED_PATTERN, TOGGLE_MASK};
use crate::prep::load_prelim_map;
use crate::database::TaxIdx;
use crate::taxonomy::{load_target_taxids, BfsTaxonomy, TargetTaxIDManager, TaxonomyTree};
use crate::utils::{init_thread_pool,segment_ranges};
use crate::hash::compute_fingerprint;

pub struct BuildConfig {
    /// FASTAs to challenge against. An empty list disables the challenge.
    pub fasta_files: Vec<String>,
    pub target_fasta_file: String,
    pub prelim_map_file: String,
    pub targets_file: String,
    pub nodes_file: String,
    pub db_prefix: String,
    pub threads: usize,
    pub track_accessions: bool,
    pub k: usize,
    pub l: usize,
    pub names_dmp_path: String,
    pub domain_taxids: Vec<u32>,
    pub fp_width: usize,
}

const NUM_SHARDS: usize = 256;
const BATCH_ITEM_LIMIT: usize = 2048;
const BATCH_BYTE_LIMIT: usize = 256 * 1024 * 1024;
const EXTRACT_CHUNK_SIZE: usize = 4;
const SEG_TARGET_LEN: usize = 4 * 1024 * 1024;
const MAX_REPORT_TAXIDS: usize = crate::database::MAX_TAXA;
const CORE_REPORT_TAXIDS: [u32; 6] = [
    crate::taxonomy::TAXID_ROOT,
    crate::taxonomy::TAXID_CELLULAR,
    crate::taxonomy::TAXID_BACTERIA,
    crate::taxonomy::TAXID_ARCHAEA,
    crate::taxonomy::TAXID_FUNGI,
    crate::taxonomy::TAXID_VIRAL,
];

fn validate_report_taxid_capacity(targets: &HashSet<u32>, domain_taxids: &[u32]) -> Result<()> {
    let mut reserved_taxids: BTreeSet<u32> = CORE_REPORT_TAXIDS.into_iter().collect();
    reserved_taxids.extend(domain_taxids.iter().copied());

    let additional_reserved = reserved_taxids
        .iter()
        .filter(|taxid| !targets.contains(taxid))
        .count();
    let total = targets.len() + additional_reserved;

    if total > MAX_REPORT_TAXIDS {
        anyhow::bail!(
            "Too many reportable taxids: {} targets + {} additional core/domain taxids = {} distinct taxids (max {}). Remove at least {} target(s) or domain taxid(s) before building.",
            targets.len(),
            additional_reserved,
            total,
            MAX_REPORT_TAXIDS,
            total - MAX_REPORT_TAXIDS,
        );
    }

    Ok(())
}

pub fn run_build(config: BuildConfig) -> Result<()> {
    anyhow::ensure!((1..=31).contains(&config.l) && config.l <= config.k,
        "Require 1 <= minimizer length <= 31 and window size >= minimizer length");
    let spaced_seed_mask = create_spaced_seed_mask(SPACED_PATTERN);
    init_thread_pool(config.threads);

    let total_start = Instant::now();

    eprintln!("Loading target TaxIDs...");
    let targets = load_target_taxids(&config.targets_file)?;
    validate_report_taxid_capacity(&targets, &config.domain_taxids)?;

    eprintln!("Loading taxonomy...");
    let taxonomy = TaxonomyTree::load(&config.nodes_file)?;
    let taxid_manager = TargetTaxIDManager::new(&targets, &taxonomy);

    let relevant_taxids = taxid_manager.all_relevant_taxids();
    let bfs_tax = BfsTaxonomy::build(&taxonomy, &relevant_taxids);
    let name_file = format!("{}.names", config.db_prefix);
    let mut named_taxids = targets.clone();
    named_taxids.extend(config.domain_taxids.iter().copied());
    crate::taxonomy::lookup_names(&config.names_dmp_path, &named_taxids, &name_file)?;
    
    eprintln!("\nLoading prelim_map...");
    let mut targets_by_acc = load_prelim_map(&config.prelim_map_file)?;
    targets_by_acc.retain(|_, taxid| {
        let Some(id) = bfs_tax.to_internal(*taxid) else { return false };
        *taxid = id;
        bfs_tax.is_relevant(id)
    });
    targets_by_acc.shrink_to_fit();
    let targets_by_acc = Arc::new(targets_by_acc);
    eprintln!("{} accessions belong to target clades", targets_by_acc.len());

    let scanner = MinimizerScanner::new(config.k, config.l, spaced_seed_mask, TOGGLE_MASK);
    let registry = config.track_accessions.then(|| {
        presort_accessions_by_lineage(&targets_by_acc, &bfs_tax, &taxonomy, &taxid_manager)
    });

    eprintln!("\nExtracting target minimizers...");
    let phase = Instant::now();
    let global = ShardedMinimizerMap::new();

    let accession_registry = extract_target_minimizers(
        &config.target_fasta_file,
        Arc::clone(&targets_by_acc),
        &bfs_tax,
        &scanner,
        &global,
        registry,
    )?;

    eprintln!("  [extract] {:.1}s", phase.elapsed().as_secs_f64());

    if !config.fasta_files.is_empty() {
        eprintln!("\nChallenging minimizers...");
        let phase = Instant::now();
        let to_remove = collect_background_hits(
            &config.fasta_files,
            Arc::clone(&targets_by_acc),
            &scanner,
            &global,
        )?;
        challenge_bulk_remove(&global, &to_remove);
        eprintln!("Removed {} minimizers shared with non-target records", to_remove.len());
        eprintln!("  [challenge] {:.1}s", phase.elapsed().as_secs_f64());
    }

    drop(targets_by_acc);
    let db = build_database_from_shards(
        global,
        &bfs_tax,
        &taxid_manager,
        &taxonomy,
        config.k,
        config.l,
        spaced_seed_mask,
        TOGGLE_MASK,
        config.track_accessions,
        &config.domain_taxids,
        config.fp_width,
    )?;

    let phase = Instant::now();
    db.save(&config.db_prefix)?;
    eprintln!("  [save] {:.1}s", phase.elapsed().as_secs_f64());

    if let Some(reg) = accession_registry {
        reg.save(&format!("{}.accessions", config.db_prefix))?;
        eprintln!("Saved {} accessions", reg.len());
    }

    eprintln!(
        "\nDone! Total time: {:.2}s",
        total_start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn build_database_from_shards(
    global: ShardedMinimizerMap,
    bfs_tax: &BfsTaxonomy,
    taxid_manager: &TargetTaxIDManager,
    taxonomy: &TaxonomyTree,
    k: usize,
    l: usize,
    spaced_seed_mask: u64,
    toggle_mask: u64,
    track_accessions: bool,
    domain_taxids: &[u32],
    fp_width: usize,
) -> Result<KmerDatabase> {
    let start = Instant::now();
    eprintln!("\nBuilding k-mer database");
    let mut unique_taxids = BTreeSet::new();
    let mut num_minimizers: usize = 0;

    for shard_lock in &global.shards {
        let shard = shard_lock.read().unwrap();
        for entry in shard.values() {
            if !bfs_tax.is_relevant(entry.int_taxid) {
                continue;
            }
            let ext_taxid = bfs_tax.to_external(entry.int_taxid);
            let report_taxid = taxid_manager.get_target(ext_taxid).unwrap_or(ext_taxid);
            unique_taxids.insert(report_taxid);
            num_minimizers += 1;
        }
    }
    for &domain in &CORE_REPORT_TAXIDS {
        unique_taxids.insert(domain);
    }
    unique_taxids.extend(domain_taxids.iter().copied());
    
    eprintln!("Found {} unique taxIDs", unique_taxids.len());
    eprintln!("{} unique minimizers", num_minimizers);

    if unique_taxids.len() > crate::database::MAX_TAXA {
        anyhow::bail!(
            "Too many unique taxids ({}) for u16 storage (max {})",
            unique_taxids.len(), crate::database::MAX_TAXA
        );
    }
    if num_minimizers == 0 {
        anyhow::bail!("No minimizers found");
    }

    let mut index_to_taxid: Vec<u32> = Vec::new();
    let mut taxid_to_index: HashMap<u32, TaxIdx> = HashMap::new();
    for (i, &taxid) in unique_taxids.iter().enumerate() {
        index_to_taxid.push(taxid);
        taxid_to_index.insert(taxid, i as TaxIdx);
    }
    let n = index_to_taxid.len();
    let mut ancestor_matrix = vec![0u8; n * n];
    for (child, &taxid) in index_to_taxid.iter().enumerate() {
        for ancestor in taxonomy.lineage_path(taxid) {
            if let Some(&row) = taxid_to_index.get(&ancestor) {
                ancestor_matrix[row as usize * n + child] = 1;
            }
        }
    }
    let mut keys: Vec<u64> = Vec::with_capacity(num_minimizers);
    for shard_lock in &global.shards {
        let shard = shard_lock.read().unwrap();
        for (&minimizer, entry) in shard.iter() {
            if bfs_tax.is_relevant(entry.int_taxid) {
                keys.push(minimizer);
            }
        }
    }

    eprintln!("Building MPHF...");
    let phase = Instant::now();
    let mphf = Mphf::new_parallel(2.0, &keys, None);
    drop(keys);
    eprintln!("  [mphf] {:.1}s", phase.elapsed().as_secs_f64());

    eprintln!("\nPopulating arrays...");
    let phase = Instant::now();
    let mut fingerprints = vec![0u32; num_minimizers];
    let mut taxid_indices: Vec<TaxIdx> = vec![0; num_minimizers];
    let mut accessions = track_accessions
        .then(|| EqClassAccessions::new_empty(num_minimizers));
    let mut hash_to_class: FxHashMap<u64, u32> = FxHashMap::default();
    let mut build_map: FxHashMap<u32, u32> = FxHashMap::default();

    struct SyncPtr<T>(*mut T);
    unsafe impl<T> Send for SyncPtr<T> {}
    unsafe impl<T> Sync for SyncPtr<T> {}
    let fp_ptr = SyncPtr(fingerprints.as_mut_ptr());
    let tx_ptr = SyncPtr(taxid_indices.as_mut_ptr());
    let shards: Vec<FxHashMap<u64, BuildEntry>> = global
        .shards
        .into_iter()
        .map(|l| l.into_inner().unwrap())
        .collect();
    let acc_lists: Vec<Vec<(usize, Box<Vec<u32>>)>> = shards
        .into_par_iter()
        .map(|shard| {
            let (fp_ptr, tx_ptr) = (&fp_ptr, &tx_ptr);
            let mut local: Vec<(usize, Box<Vec<u32>>)> = Vec::new();
            for (minimizer, entry) in shard {
                if !bfs_tax.is_relevant(entry.int_taxid) {
                    continue;
                }
                let ext_taxid = bfs_tax.to_external(entry.int_taxid);
                let report_taxid = taxid_manager.get_target(ext_taxid).unwrap_or(ext_taxid);
                let idx = mphf.hash(&minimizer) as usize;
                if idx >= num_minimizers {
                    continue;
                }
                unsafe {
                    *fp_ptr.0.add(idx) = compute_fingerprint(minimizer);
                    *tx_ptr.0.add(idx) = taxid_to_index[&report_taxid];
                }
                if track_accessions {
                    if let Some(boxed_vec) = entry.accession_ids {
                        if !boxed_vec.is_empty() {
                            local.push((idx, boxed_vec));
                        }
                    }
                }
            }
            local
        })
        .collect();

    if let Some(ref mut acc) = accessions {
        for list in acc_lists {
            for (idx, mut boxed_vec) in list {
                boxed_vec.sort_unstable();
                boxed_vec.dedup();
                acc.add_accessions(idx, &boxed_vec, &mut hash_to_class, &mut build_map);
            }
        }
    }

    drop(hash_to_class);

    if let Some(ref mut acc) = accessions {
        acc.finalize_for_save(build_map);
    } else {
        drop(build_map);
    }

    eprintln!("  [populate] {:.1}s", phase.elapsed().as_secs_f64());
    eprintln!("\nDone building in {:.2}s", start.elapsed().as_secs_f64());

    Ok(KmerDatabase::new(
        k,
        l,
        spaced_seed_mask,
        toggle_mask,
        num_minimizers,
        mphf,
        fingerprints,
        fp_width,
        taxid_indices,
        index_to_taxid,
        ancestor_matrix,
        accessions,
        None,
    ))
}

fn presort_accessions_by_lineage(
    targets: &FxHashMap<String, u32>,
    bfs: &BfsTaxonomy,
    taxonomy: &TaxonomyTree,
    taxid_manager: &TargetTaxIDManager,
) -> AccessionRegistry {
    let mut accession_seqs = Vec::new();
    for (acc, &internal) in targets {
        let taxid = bfs.to_external(internal);
        let report = taxid_manager.get_target(taxid).unwrap_or(taxid);
        if report != 9606 {
            accession_seqs.push((acc, report));
        }
    }

    let mut lineage_cache: FxHashMap<u32, Vec<u32>> = FxHashMap::default();
    for &(_, taxid) in &accession_seqs {
        lineage_cache
            .entry(taxid)
            .or_insert_with(|| taxonomy.lineage_path(taxid));
    }

    accession_seqs.sort_unstable_by(|a, b| {
        lineage_cache[&a.1].cmp(&lineage_cache[&b.1]).then_with(|| a.0.cmp(b.0))
    });

    let mut registry = AccessionRegistry::new();
    for (seq_id, _) in &accession_seqs {
        registry.get_or_create(seq_id);
    }
    registry
}

struct BuildEntry {
    int_taxid: u32,
    accession_ids: Option<Box<Vec<u32>>>,
}

struct ShardedMinimizerMap {
    shards: Vec<RwLock<FxHashMap<u64, BuildEntry>>>,
}

impl ShardedMinimizerMap {
    fn new() -> Self {
        Self {
            shards: (0..NUM_SHARDS)
                .map(|_| RwLock::new(FxHashMap::default()))
                .collect(),
        }
    }
}
#[inline(always)]
fn shard_for(minimizer: u64) -> usize {
    // Raw high bits can all be zero for short minimizers.
    compute_fingerprint(minimizer) as usize % NUM_SHARDS
}

struct WorkItem {
    seq_data: Arc<Vec<u8>>,
    start: usize,
    end: usize,
    int_taxid: u32,
    accession: Option<u32>,
}

fn extract_target_minimizers(
    target_fasta_path: &str,
    targets: Arc<FxHashMap<String, u32>>,
    bfs_tax: &BfsTaxonomy,
    scanner: &MinimizerScanner,
    global: &ShardedMinimizerMap,
    mut registry: Option<AccessionRegistry>,
) -> Result<Option<AccessionRegistry>> {
    let k = scanner.k();
    let (tx, rx) = crossbeam_channel::bounded::<Vec<WorkItem>>(4);
    let fasta_file = target_fasta_path.to_string();
    let human = bfs_tax.to_internal(9606);
    let reader = std::thread::spawn(move || -> Result<_> {
        let mut reader = needletail::parse_fastx_file(&fasta_file)?;
        let mut work_items = Vec::new();
        let mut batch_bytes = 0;
        while let Some(record) = reader.next() {
            let rec = record?;
            let name = crate::utils::extract_accession(rec.id());
            let Some(&int_taxid) = targets.get(name) else { continue };
            let accession = registry.as_mut().filter(|_| Some(int_taxid) != human)
                .map(|reg| reg.get_or_create(name));
            let seq_data = Arc::new(rec.seq().into_owned());
            for (start, end) in segment_ranges(seq_data.len(), k, SEG_TARGET_LEN) {
                batch_bytes += end - start;
                work_items.push(WorkItem {
                    seq_data: Arc::clone(&seq_data),
                    start,
                    end,
                    int_taxid,
                    accession,
                });
            }
            if work_items.len() >= BATCH_ITEM_LIMIT || batch_bytes >= BATCH_BYTE_LIMIT {
                if tx.send(std::mem::take(&mut work_items)).is_err() {
                    break;
                }
                batch_bytes = 0;
            }
        }
        if !work_items.is_empty() {
            let _ = tx.send(work_items);
        }
        Ok(registry)
    });

    for batch in rx {
        batch.par_chunks(EXTRACT_CHUNK_SIZE).for_each(|chunk| {
            let mut shards = vec![Vec::new(); NUM_SHARDS];
            let mut mins = Vec::new();
            for (index, item) in chunk.iter().enumerate() {
                scanner.scan_into(&item.seq_data[item.start..item.end], &mut mins);
                mins.dedup();
                for &m in &mins {
                    if m != u64::MAX {
                        shards[shard_for(m)].push((m, index));
                    }
                }
            }
            for (lock, mut hits) in global.shards.iter().zip(shards) {
                if hits.is_empty() {
                    continue;
                }
                // Keep one contribution per segment and minimizer. The final
                // accession list is deduplicated across segments before saving.
                hits.sort_unstable();
                hits.dedup();
                let mut shard = lock.write().unwrap();
                for (m, index) in hits {
                    let item = &chunk[index];
                    let entry = shard.entry(m).or_insert(BuildEntry {
                        int_taxid: item.int_taxid,
                        accession_ids: None,
                    });
                    if entry.int_taxid != item.int_taxid {
                        entry.int_taxid = bfs_tax.lca(entry.int_taxid, item.int_taxid);
                    }
                    if !bfs_tax.is_relevant(entry.int_taxid) {
                        entry.accession_ids = None;
                    } else if let Some(id) = item.accession {
                        entry.accession_ids.get_or_insert_with(Default::default).push(id);
                    }
                }
            }
        });
    }
    reader.join().map_err(|_| anyhow::anyhow!("target FASTA reader panicked"))?
}

fn collect_background_hits(
    fasta_paths: &[String],
    target_acc: Arc<FxHashMap<String, u32>>,
    scanner: &MinimizerScanner,
    global: &ShardedMinimizerMap,
) -> Result<Vec<u64>> {
    let jobs: Vec<(std::path::PathBuf, ())> = fasta_paths
        .iter()
        .map(|p| (std::path::PathBuf::from(p), ()))
        .collect();
    let total_bytes: u64 = jobs
        .iter()
        .map(|(p, _)| p.metadata().map(|m| m.len()).unwrap_or(0))
        .sum();
    let progress = crate::utils::ProgressBar::new("Challenging", total_bytes);

    let shard_guards: Vec<std::sync::RwLockReadGuard<'_, FxHashMap<u64, BuildEntry>>> =
        global.shards.iter().map(|s| s.read().unwrap()).collect();
    let guards = &shard_guards;

    let partials = crate::utils::scan_fasta_ranges_parallel(
        &jobs,
        Some(&progress),
        || (Vec::<u64>::new(), Vec::<u64>::new()),
        |(local_hits, mins), (), accession, seq| {
            if target_acc.contains_key(accession) {
                return;
            }
            scanner.scan_into(seq, mins);
            mins.dedup();
            for &m in mins.iter() {
                if m != u64::MAX && guards[shard_for(m)].contains_key(&m) {
                    local_hits.push(m);
                }
            }
            if local_hits.len() > (1 << 20) {
                local_hits.sort_unstable();
                local_hits.dedup();
            }
        },
    )?;
    progress.finish();
    drop(shard_guards);

    let mut all_hits: Vec<u64> = Vec::new();
    for (mut hits, _) in partials {
        all_hits.append(&mut hits);
        if all_hits.len() > (1 << 27) {
            all_hits.sort_unstable();
            all_hits.dedup();
        }
    }
    all_hits.sort_unstable();
    all_hits.dedup();
    Ok(all_hits)
}

fn challenge_bulk_remove(global: &ShardedMinimizerMap, to_remove: &[u64]) {
    let mut by_shard: Vec<Vec<u64>> = (0..NUM_SHARDS).map(|_| Vec::new()).collect();
    for &m in to_remove {
        by_shard[shard_for(m)].push(m);
    }

    for (shard_idx, removals) in by_shard.into_iter().enumerate() {
        if removals.is_empty() {
            continue;
        }
        let mut shard = global.shards[shard_idx].write().unwrap();
        for m in removals {
            shard.remove(&m);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn targets(count: usize) -> HashSet<u32> {
        (1_000_000..).take(count).collect()
    }

    #[test]
    fn report_taxid_capacity_accepts_exact_limit_and_deduplicates_domains() {
        let mut target_taxids = targets(MAX_REPORT_TAXIDS - 7);
        target_taxids.insert(777);

        assert!(validate_report_taxid_capacity(
            &target_taxids,
            &[777, 777, crate::taxonomy::TAXID_VIRAL],
        )
        .is_ok());
    }

    #[test]
    fn report_taxid_capacity_rejects_before_build_work() {
        let error = validate_report_taxid_capacity(&targets(MAX_REPORT_TAXIDS - 5), &[]).unwrap_err();
        assert_eq!(
            error.to_string(),
            "Too many reportable taxids: 65531 targets + 6 additional core/domain taxids = 65537 distinct taxids (max 65536). Remove at least 1 target(s) or domain taxid(s) before building."
        );
    }

    #[test]
    fn empty_challenger_set_is_valid() {
        let scanner = MinimizerScanner::new(
            35,
            31,
            create_spaced_seed_mask(SPACED_PATTERN),
            TOGGLE_MASK,
        );
        let global = ShardedMinimizerMap::new();
        let hits = collect_background_hits(&[], Arc::default(), &scanner, &global).unwrap();
        assert!(hits.is_empty());
    }
}
