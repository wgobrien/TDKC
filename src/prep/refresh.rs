use super::download;
use crate::{
    custom,
    references::{self, Fingerprint, Inventory},
    taxonomy::{load_target_taxids, TargetTaxIDManager, TaxonomyTree},
};
use anyhow::{ensure, Context, Result};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::{
    fs::{self, File},
    io::{BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write},
    path::{Path, PathBuf},
    time::Instant,
};

const FASTA_INDEX_MIN_RANGE_BYTES: u64 = 32 * 1024 * 1024;
const FASTA_INDEX_BUF_BYTES: usize = 4 * 1024 * 1024;
const TARGET_EXTRACT_BATCH_BYTES: usize = 8 * 1024 * 1024;
const TARGET_COALESCE_GAP_BYTES: u64 = 64 * 1024;

pub fn check_ready(db: &Path) -> Result<()> {
    ensure!(
        !db.join(".refresh-incomplete").try_exists()?,
        "Interrupted refresh. Run prep --refresh again before building"
    );
    Ok(())
}

type Mappings = FxHashMap<String, u32>;

struct RecordSpan {
    id: Box<str>,
    start: u64,
    end: u64,
}

struct IndexedFile {
    stamp: String,
    records: Vec<RecordSpan>,
}

struct FileSelection {
    name: String,
    count: u64,
    selected: u64,
    unknown: usize,
    unmapped: usize,
    changed: bool,
    hashes: (String, String),
    spans: Vec<(u64, u64)>,
}

struct ExtractBatch {
    path: PathBuf,
    spans: Vec<(u64, u64)>,
}

// Merge one row at a time without allocating a second domain-sized map.
fn add_mappings(map: &mut Mappings, path: &Path) -> Result<()> {
    let mut reader = BufReader::with_capacity(1 << 20, File::open(path)?);
    let mut line = String::new();
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        let trimmed = line.trim_end_matches(['\r', '\n']);
        if trimmed.is_empty() || trimmed == "accession\ttaxid" {
            continue;
        }
        let (id, value) = trimmed
            .split_once('\t')
            .with_context(|| format!("Malformed row in {}", path.display()))?;
        let taxid = value
            .parse()
            .with_context(|| format!("Invalid taxid for {id} in {}", path.display()))?;
        if let Some(previous) = map.insert(id.into(), taxid) {
            ensure!(previous == taxid, "Conflicting taxids for {id}");
        }
    }
    Ok(())
}

pub(super) fn check_destination(db: &Path) -> Result<()> {
    for entry in fs::read_dir(db)? {
        let name = entry?.file_name();
        let n = name.to_string_lossy();
        let compiled = matches!(
            &*n,
            "db.meta"
                | "db.mphf"
                | "db.fp"
                | "db.taxid"
                | "db.taxmap"
                | "db.accessions"
                | "db.accession"
                | "db.bloom_manifest.tsv"
        ) || (n.starts_with("db.") && n.ends_with(".bloom"));
        ensure!(!compiled, "Compiled database file {n} found. Move genome/ and taxonomy/ to a fresh database directory");
    }
    Ok(())
}

fn index_fasta_files(
    paths: &[&Path],
    map: &Mappings,
    pool: &rayon::ThreadPool,
    min_range_bytes: u64,
    buf_bytes: usize,
) -> Result<(Vec<IndexedFile>, FxHashSet<Vec<u8>>)> {
    let mut stamps = Vec::with_capacity(paths.len());
    let mut file_lens = Vec::with_capacity(paths.len());
    let mut jobs: Vec<(usize, usize, u64, u64)> = Vec::new();

    for (file_idx, path) in paths.iter().enumerate() {
        let stamp = references::stamp(path)?;
        let len = fs::metadata(path)
            .with_context(|| format!("stat {}", path.display()))?
            .len();
        stamps.push(stamp);
        file_lens.push(len);
        if len == 0 {
            continue;
        }
        let range_count = (len.div_ceil(min_range_bytes.max(1)) as usize).max(1);
        let range_size = len.div_ceil(range_count as u64);
        for range_idx in 0..range_count {
            let start = range_idx as u64 * range_size;
            let end = ((range_idx + 1) as u64 * range_size).min(len);
            if start < end {
                jobs.push((file_idx, range_idx, start, end));
            }
        }
    }

    let results: Vec<Result<(usize, usize, Vec<(Box<str>, u64)>, FxHashSet<Vec<u8>>)>> =
        pool.install(|| {
            jobs.into_par_iter()
                .map(|(file_idx, range_idx, start, end)| {
                    let (headers, missing) =
                        scan_fasta_range(paths[file_idx], map, start, end, buf_bytes)?;
                    Ok((file_idx, range_idx, headers, missing))
                })
                .collect()
        });

    let mut per_file_chunks: Vec<Vec<(usize, Vec<(Box<str>, u64)>)>> =
        (0..paths.len()).map(|_| Vec::new()).collect();
    let mut missing = FxHashSet::default();

    for res in results {
        let (file_idx, range_idx, headers, chunk_missing) = res?;
        per_file_chunks[file_idx].push((range_idx, headers));
        missing.extend(chunk_missing);
    }

    let mut indexed = Vec::with_capacity(paths.len());
    for (file_idx, mut chunks) in per_file_chunks.into_iter().enumerate() {
        chunks.sort_unstable_by_key(|(range_idx, _)| *range_idx);
        let total_headers: usize = chunks.iter().map(|(_, h)| h.len()).sum();
        let mut flat = Vec::with_capacity(total_headers);
        for (_, h) in chunks {
            flat.extend(h);
        }
        let file_len = file_lens[file_idx];
        let mut records = Vec::with_capacity(flat.len());
        for i in 0..flat.len() {
            let end = flat.get(i + 1).map_or(file_len, |next| next.1);
            let (id, start) = (flat[i].0.clone(), flat[i].1);
            records.push(RecordSpan { id, start, end });
        }
        indexed.push(IndexedFile {
            stamp: std::mem::take(&mut stamps[file_idx]),
            records,
        });
    }

    Ok((indexed, missing))
}

fn scan_fasta_range(
    path: &Path,
    map: &Mappings,
    start: u64,
    end: u64,
    buf_bytes: usize,
) -> Result<(Vec<(Box<str>, u64)>, FxHashSet<Vec<u8>>)> {
    let mut file = File::open(path).with_context(|| format!("Opening {}", path.display()))?;
    let mut prev = if start == 0 {
        b'\n'
    } else {
        file.seek(SeekFrom::Start(start - 1))?;
        let mut b = [0u8; 1];
        file.read_exact(&mut b)?;
        b[0]
    };
    file.seek(SeekFrom::Start(start))?;

    let cap = buf_bytes.max(64);
    let mut buf = vec![0u8; cap];
    let mut header_scratch = Vec::with_capacity(256);
    let mut headers = Vec::new();
    let mut missing = FxHashSet::default();
    let mut pos = start;
    let mut checked_first = start > 0;

    while pos < end {
        let want = ((end - pos) as usize).min(cap);
        let n = read_full(&mut file, &mut buf[..want])?;
        if n == 0 {
            break;
        }
        if !checked_first {
            ensure!(
                buf[0] == b'>',
                "Invalid FASTA record in {}",
                path.display()
            );
            checked_first = true;
        }

        let chunk = &buf[..n];
        for rel in memchr::memchr_iter(b'>', chunk) {
            let at_line_start = if rel == 0 {
                prev == b'\n'
            } else {
                chunk[rel - 1] == b'\n'
            };
            if !at_line_start {
                continue;
            }
            let header_offset = pos + rel as u64;
            let after_gt = rel + 1;
            let header_bytes: &[u8] = if let Some(nl) = memchr::memchr(b'\n', &chunk[after_gt..]) {
                &chunk[after_gt..after_gt + nl]
            } else {
                // Header spans past the current read buffer (or past range `end`).
                header_scratch.clear();
                header_scratch.extend_from_slice(&chunk[after_gt..]);
                let resume_pos = pos + n as u64;
                read_until_newline(&mut file, &mut header_scratch)?;
                file.seek(SeekFrom::Start(resume_pos))?;
                &header_scratch
            };
            let id = crate::utils::extract_accession(header_bytes);
            ensure!(!id.is_empty(), "Empty accession in {}", path.display());
            if !map.contains_key(id) {
                missing.insert(id.as_bytes().to_vec());
            }
            headers.push((Box::<str>::from(id), header_offset));
        }

        prev = chunk[n - 1];
        pos += n as u64;
    }

    Ok((headers, missing))
}

fn read_full(file: &mut File, mut buf: &mut [u8]) -> std::io::Result<usize> {
    let mut total = 0;
    while !buf.is_empty() {
        match file.read(buf) {
            Ok(0) => break,
            Ok(n) => {
                total += n;
                buf = &mut buf[n..];
            }
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(total)
}

fn read_until_newline(file: &mut File, out: &mut Vec<u8>) -> std::io::Result<()> {
    let mut tmp = [0u8; 4096];
    loop {
        let n = match file.read(&mut tmp) {
            Ok(0) => break,
            Ok(n) => n,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if let Some(nl) = memchr::memchr(b'\n', &tmp[..n]) {
            out.extend_from_slice(&tmp[..nl]);
            break;
        }
        out.extend_from_slice(&tmp[..n]);
    }
    Ok(())
}

fn extract_batch_bytes(batch: &ExtractBatch) -> Result<Vec<u8>> {
    let mut file = File::open(&batch.path)
        .with_context(|| format!("Opening {}", batch.path.display()))?;
    let total_bytes: usize = batch
        .spans
        .iter()
        .map(|(s, e)| (e - s) as usize + 1)
        .sum();
    let mut out = Vec::with_capacity(total_bytes);
    let mut read_buf = Vec::new();

    let mut i = 0;
    while i < batch.spans.len() {
        let run_start = batch.spans[i].0;
        let mut run_end = batch.spans[i].1;
        let mut j = i + 1;
        while j < batch.spans.len()
            && batch.spans[j].0 >= run_end
            && batch.spans[j].0 - run_end <= TARGET_COALESCE_GAP_BYTES
            && (batch.spans[j].1 - run_start) <= (TARGET_EXTRACT_BATCH_BYTES as u64 * 2)
        {
            run_end = batch.spans[j].1;
            j += 1;
        }

        let run_len = (run_end - run_start) as usize;
        read_buf.resize(run_len, 0);
        file.seek(SeekFrom::Start(run_start))?;
        file.read_exact(&mut read_buf)?;

        for &(s, e) in &batch.spans[i..j] {
            let rel_s = (s - run_start) as usize;
            let rel_e = (e - run_start) as usize;
            let mut rec = &read_buf[rel_s..rel_e];
            ensure!(
                rec.starts_with(b">"),
                "Invalid FASTA record in {}",
                batch.path.display()
            );
            while let Some(&last) = rec.last() {
                if last == b'\n' || last == b'\r' {
                    rec = &rec[..rec.len() - 1];
                } else {
                    break;
                }
            }
            out.extend_from_slice(rec);
            out.push(b'\n');
        }
        i = j;
    }

    Ok(out)
}

pub fn refresh(db: &Path, targets_file: &str, threads: usize, use_taxutils: bool) -> Result<()> {
    let started = Instant::now();
    let worker_count = threads.max(1);
    let genome = db.join("genome");
    let tax = db.join("taxonomy");
    ensure!(
        genome.is_dir() && tax.is_dir(),
        "--refresh requires existing genome/ and taxonomy/ directories"
    );
    ensure!(
        tax.join("names.dmp").is_file(),
        "Missing taxonomy/names.dmp"
    );
    let _lock = references::lock(&genome)?;
    check_destination(db)?;
    let targets = load_target_taxids(targets_file)?;
    ensure!(!targets.is_empty(), "No target taxids supplied");
    let tree = TaxonomyTree::load(&tax.join("nodes.dmp").to_string_lossy())?;
    for id in &targets {
        ensure!(
            tree.contains(*id),
            "Target taxid {id} is absent from taxonomy/nodes.dmp"
        );
    }
    let manager = TargetTaxIDManager::new(&targets, &tree);
    let sources = references::discover(db)?;
    ensure!(!sources.is_empty(), "No retained references in genome/");
    let old = references::read_inventory(&genome)?;
    let mut map = Mappings::default();
    let mut domains = Vec::new();
    for s in &sources {
        if let Some(d) = &s.domain {
            let shard = format!("_target.{}.fna", s.id);
            ensure!(
                !d.fasta.starts_with("_domain.")
                    || !old.contains_key(&shard)
                    || genome.join(&shard).is_file(),
                "Missing custom partition {shard}"
            );
            domains.push(d.clone());
        }
        let file = genome.join(format!("_prelim.{}.txt", s.id));
        if file.try_exists()? {
            add_mappings(&mut map, &file)?;
        }
    }
    let supplemental = genome.join("resolved_accessions.tsv");
    if supplemental.try_exists()? {
        add_mappings(&mut map, &supplemental)?;
    }

    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(worker_count)
        .thread_name(|idx| format!("tdkc-refresh-{idx}"))
        .build()
        .context("build refresh thread pool")?;

    let stage = db.join(format!(".refresh-{}", std::process::id()));
    fs::create_dir(&stage)?;
    let result = (|| -> Result<()> {
        fs::create_dir(stage.join("genome"))?;
        fs::copy(targets_file, stage.join("targets.txt"))?;

        let all_paths: Vec<&Path> = sources
            .iter()
            .flat_map(|s| s.paths.iter().map(PathBuf::as_path))
            .collect();

        let scan_started = Instant::now();
        let (indexed_files, missing) = index_fasta_files(
            &all_paths,
            &map,
            &pool,
            FASTA_INDEX_MIN_RANGE_BYTES,
            FASTA_INDEX_BUF_BYTES,
        )?;
        for (path, file) in all_paths.iter().zip(&indexed_files) {
            eprintln!("{}: {} records", path.display(), file.records.len());
        }
        eprintln!(
            "Indexed {} FASTA files in {:.2}s ({} threads)",
            all_paths.len(),
            scan_started.elapsed().as_secs_f64(),
            worker_count
        );

        if !missing.is_empty() {
            let wanted = missing.len();
            let wanted_strings: Vec<String> = missing
                .iter()
                .map(|bytes| {
                    String::from_utf8(bytes.clone())
                        .context("Non-UTF-8 accession encountered during refresh")
                })
                .collect::<Result<_>>()?;

            let resolved = if use_taxutils {
                let db_file = tax.join("nucl.accession2taxid.db");
                ensure!(
                    db_file.is_file(),
                    "{wanted} unmapped accessions. Missing {} for offline --refresh --taxutils",
                    db_file.display()
                );
                let wanted_set: std::collections::HashSet<String> =
                    wanted_strings.iter().cloned().collect();
                download::lookup_taxutils_local(&tax, wanted_set, worker_count)?
            } else {
                let paths = download::ACC2TAXID_SOURCES
                    .iter()
                    .map(|p| tax.join(p.trim_end_matches(".gz")))
                    .filter(|p| p.is_file())
                    .collect::<Vec<_>>();
                ensure!(
                    !paths.is_empty(),
                    "{wanted} unmapped accessions. Restore matching _prelim files or local taxonomy accession tables"
                );
                download::lookup_local(&paths, missing, worker_count)?
            };

            let mut unmapped: Vec<&str> = wanted_strings
                .iter()
                .filter(|id| !resolved.contains_key(id.as_str()))
                .map(String::as_str)
                .collect();
            if !unmapped.is_empty() {
                unmapped.sort_unstable();
                let examples = unmapped
                    .iter()
                    .take(5)
                    .copied()
                    .collect::<Vec<_>>()
                    .join(", ");
                eprintln!(
                    "WARNING: {} accessions could not be mapped and will be ignored. Examples: {}",
                    unmapped.len(),
                    examples
                );
            }

            // Save both resolved mappings and unmapped tombstones (taxid = 0) so
            // subsequent refreshes reuse the lookup without re-querying.
            let mut rows = BufWriter::with_capacity(
                1 << 20,
                File::create(stage.join("resolved_accessions.tsv"))?,
            );
            if supplemental.try_exists()? {
                std::io::copy(&mut File::open(&supplemental)?, &mut rows)?;
            }
            let mut itoa_buf = itoa::Buffer::new();
            for (id, tid) in &resolved {
                rows.write_all(id.as_bytes())?;
                rows.write_all(b"\t")?;
                rows.write_all(itoa_buf.format(*tid).as_bytes())?;
                rows.write_all(b"\n")?;
            }
            for id in &unmapped {
                rows.write_all(id.as_bytes())?;
                rows.write_all(b"\t0\n")?;
            }
            rows.flush()?;
            fs::rename(stage.join("resolved_accessions.tsv"), &supplemental)?;

            map.extend(resolved);
            for id in unmapped {
                map.insert(id.to_owned(), 0);
            }
        }

        // Verify no reference file changed during scanning/lookup.
        for (path, file) in all_paths.iter().zip(&indexed_files) {
            ensure!(
                references::stamp(path)? == file.stamp,
                "Reference changed during refresh: {}",
                path.display()
            );
        }

        // Compute per-file Fingerprints, counts, and selected spans in parallel.
        let selections: Vec<FileSelection> = pool.install(|| {
            all_paths
                .par_iter()
                .zip(indexed_files.par_iter())
                .map(|(path, file)| {
                    let name = path.file_name().unwrap().to_str().unwrap().to_owned();
                    let previous = old.get(&name);
                    let mut hash = Fingerprint::default();
                    let mut count = 0u64;
                    let mut selected = 0u64;
                    let mut unknown = 0usize;
                    let mut unmapped = 0usize;
                    let mut spans = Vec::new();

                    for rec in &file.records {
                        count += 1;
                        let taxid = map.get(rec.id.as_ref()).copied().unwrap_or(0);
                        if taxid == 0 {
                            unmapped += 1;
                            continue;
                        }
                        if manager.get_target(taxid).is_some() {
                            selected += 1;
                            hash.exclude(&rec.id);
                            spans.push((rec.start, rec.end));
                        } else if !tree.contains(taxid) {
                            unknown += 1;
                        }
                    }

                    // Only build-domain needs a full sequence digest.
                    let content = previous.map(|v| v.0.clone()).unwrap_or_default();
                    let hashes = (content, hash.finish().1);
                    let changed = previous.is_none_or(|v| v.1 != hashes.1);
                    FileSelection {
                        name,
                        count,
                        selected,
                        unknown,
                        unmapped,
                        changed,
                        hashes,
                        spans,
                    }
                })
                .collect()
        });

        let mut inventory = Inventory::new();
        let mut total = 0u64;
        let mut unknown = 0usize;
        let mut unmapped_total = 0usize;
        let mut batches = Vec::new();

        let mut file_cursor = 0usize;
        for s in &sources {
            let (mut count, mut selected) = (0u64, 0u64);
            let mut changed = false;
            for path in &s.paths {
                let sel = &selections[file_cursor];
                file_cursor += 1;
                count += sel.count;
                selected += sel.selected;
                unknown += sel.unknown;
                unmapped_total += sel.unmapped;
                changed |= sel.changed;
                inventory.insert(sel.name.clone(), sel.hashes.clone());

                let mut cur_spans = Vec::new();
                let mut cur_bytes = 0usize;
                for &(start, end) in &sel.spans {
                    let len = (end - start) as usize;
                    if !cur_spans.is_empty() && cur_bytes + len > TARGET_EXTRACT_BATCH_BYTES {
                        batches.push(ExtractBatch {
                            path: path.clone(),
                            spans: std::mem::take(&mut cur_spans),
                        });
                        cur_bytes = 0;
                    }
                    cur_spans.push((start, end));
                    cur_bytes += len;
                }
                if !cur_spans.is_empty() {
                    batches.push(ExtractBatch {
                        path: path.clone(),
                        spans: cur_spans,
                    });
                }
            }
            total += selected;
            eprintln!(
                "{}: {selected}/{count} targets, membership {}",
                s.id,
                if changed {
                    "new or changed"
                } else {
                    "unchanged"
                }
            );
        }

        if unknown > 0 {
            eprintln!("Warning: background records with unknown taxids = {unknown}");
        }
        if unmapped_total > 0 {
            eprintln!("Warning: unmapped records ignored = {unmapped_total}");
        }
        ensure!(total > 0, "No target records found in retained references");

        // Extract selected target records in parallel in bounded windows and write in order.
        let extract_started = Instant::now();
        let mut fasta =
            BufWriter::with_capacity(4 << 20, File::create(stage.join("target.fasta"))?);
        let window_size = (worker_count * 2).max(1);
        for window in batches.chunks(window_size) {
            let rendered: Vec<Result<Vec<u8>>> = pool.install(|| {
                window
                    .par_iter()
                    .map(extract_batch_bytes)
                    .collect()
            });
            for chunk in rendered {
                fasta.write_all(&chunk?)?;
            }
        }
        fasta.flush()?;

        // Write prelim_map.txt with a 4 MiB buffer and itoa formatting.
        let mut prelim =
            BufWriter::with_capacity(4 << 20, File::create(stage.join("prelim_map.txt"))?);
        prelim.write_all(b"accession\ttaxid\n")?;
        let mut itoa_buf = itoa::Buffer::new();
        for file in &indexed_files {
            for rec in &file.records {
                let taxid = map.get(rec.id.as_ref()).copied().unwrap_or(0);
                if taxid == 0 {
                    continue;
                }
                prelim.write_all(rec.id.as_bytes())?;
                prelim.write_all(b"\t")?;
                prelim.write_all(itoa_buf.format(taxid).as_bytes())?;
                prelim.write_all(b"\n")?;
            }
        }
        prelim.flush()?;
        eprintln!(
            "Extracted {total} target records and wrote prelim_map.txt in {:.2}s",
            extract_started.elapsed().as_secs_f64()
        );

        custom::save_domains(&stage, &domains)?;
        // The marker prevents a build from consuming a partially published refresh.
        let marker = db.join(".refresh-incomplete");
        fs::write(&marker, b"rerun prep --refresh\n")?;
        for name in [
            "targets.txt",
            "target.fasta",
            "prelim_map.txt",
            "genome/domains.tsv",
        ] {
            fs::rename(stage.join(name), db.join(name))?;
        }
        references::save_inventory(db, &sources, &inventory)?;
        fs::write(genome.join(".refreshed"), b"")?;
        fs::remove_file(marker)?;
        Ok(())
    })();
    let _ = fs::remove_dir_all(&stage);
    result?;
    eprintln!(
        "Refreshed {} sources offline in {:.2}s",
        sources.len(),
        started.elapsed().as_secs_f64()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn temp_fasta(label: &str, content: &[u8]) -> PathBuf {
        let path = std::env::temp_dir().join(format!(
            "tdkc-refresh-idx-{label}-{}-{:?}.fna",
            std::process::id(),
            std::thread::current().id()
        ));
        fs::write(&path, content).unwrap();
        path
    }

    #[test]
    fn parallel_simd_indexer_matches_needletail_across_boundaries() {
        let mut content = Vec::new();
        for i in 0..40 {
            let ending = if i % 2 == 0 { "\r\n" } else { "\n" };
            content.extend_from_slice(
                format!(">ACC_{i:04}.1 description with > inside header {i}{ending}").as_bytes(),
            );
            content.extend_from_slice(format!("ACGTACGTACGT{ending}TGCATGCATGCA{ending}").as_bytes());
        }
        // Final record without trailing newline.
        content.extend_from_slice(b">LAST_9999.1 final record\nAAAACCCC");

        let path = temp_fasta("boundaries", &content);
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let map = Mappings::default();

        // Force tiny ranges (37 bytes) and tiny read buffers (64 bytes) so headers
        // span both range boundaries and read-buffer boundaries.
        let (indexed, missing) = index_fasta_files(&[path.as_path()], &map, &pool, 37, 64).unwrap();
        assert_eq!(indexed.len(), 1);
        assert_eq!(missing.len(), 41);

        let mut expected = Vec::new();
        references::scan(&path, |id, rec| {
            expected.push((id.to_owned(), rec.position().byte(), rec.all().to_vec()));
            Ok(())
        })
        .unwrap();

        assert_eq!(indexed[0].records.len(), expected.len());
        let batch = ExtractBatch {
            path: path.clone(),
            spans: indexed[0].records.iter().map(|r| (r.start, r.end)).collect(),
        };
        let extracted = extract_batch_bytes(&batch).unwrap();
        let mut expected_bytes = Vec::new();
        for (_, _, raw) in &expected {
            let mut slice = raw.as_slice();
            while let Some(&last) = slice.last() {
                if last == b'\n' || last == b'\r' {
                    slice = &slice[..slice.len() - 1];
                } else {
                    break;
                }
            }
            expected_bytes.extend_from_slice(slice);
            expected_bytes.push(b'\n');
        }
        assert_eq!(extracted, expected_bytes);

        for (got, (exp_id, exp_start, _)) in indexed[0].records.iter().zip(&expected) {
            assert_eq!(got.id.as_ref(), exp_id.as_str());
            assert_eq!(got.start, *exp_start);
        }

        fs::remove_file(path).unwrap();
    }

    #[test]
    fn parallel_simd_indexer_handles_empty_and_malformed_fastas() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(2).build().unwrap();
        let map = Mappings::default();

        let empty = temp_fasta("empty", b"");
        let (indexed, missing) =
            index_fasta_files(&[empty.as_path()], &map, &pool, 64, 64).unwrap();
        assert!(indexed[0].records.is_empty());
        assert!(missing.is_empty());
        fs::remove_file(empty).unwrap();

        let bad = temp_fasta("bad", b"NOT_A_FASTA\nACGT\n");
        assert!(index_fasta_files(&[bad.as_path()], &map, &pool, 64, 64).is_err());
        fs::remove_file(bad).unwrap();
    }
}
