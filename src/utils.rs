#[inline(always)]
pub fn extract_accession(id_bytes: &[u8]) -> &str {
    let id_full = std::str::from_utf8(id_bytes).unwrap_or("");
    id_full.split_whitespace().next().unwrap_or("")
}

#[inline]
pub fn segment_ranges(seq_len: usize, k: usize, seg_target_len: usize) -> Vec<(usize, usize)> {
    if seq_len <= seg_target_len || k > seg_target_len {
        return vec![(0, seq_len)];
    }

    let overlap = k.saturating_sub(1);
    let stride = seg_target_len - overlap;
    let mut ranges = Vec::new();
    let mut start = 0;

    while start < seq_len {
        let end = (start + seg_target_len).min(seq_len);
        ranges.push((start, end));
        if end == seq_len {
            break;
        }
        start += stride;
    }

    ranges
}


pub fn init_thread_pool(threads: usize) {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()
        .ok();
}

use std::io::{IsTerminal, Write};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
use std::time::{Duration, Instant};

/// Lightweight tqdm-style progress bar written to stderr.
/// Renders an in-place filling bar on interactive terminals and periodic
/// newline summaries when stderr is redirected.
pub struct ProgressBar {
    label: String,
    total: u64,
    done: AtomicU64,
    started: Instant,
    is_tty: bool,
    render_state: Mutex<RenderState>,
}

struct RenderState {
    last_render: Instant,
    last_width: usize,
    finished: bool,
}

impl ProgressBar {
    pub fn new(label: impl Into<String>, total: u64) -> Self {
        let now = Instant::now();
        let is_tty = std::io::stderr().is_terminal();
        let bar = Self {
            label: label.into(),
            total,
            done: AtomicU64::new(0),
            started: now,
            is_tty,
            render_state: Mutex::new(RenderState {
                last_render: now.checked_sub(Duration::from_secs(10)).unwrap_or(now),
                last_width: 0,
                finished: false,
            }),
        };
        if total > 0 && is_tty {
            bar.maybe_render(true);
        }
        bar
    }

    #[inline]
    pub fn inc(&self, delta: u64) {
        if self.total == 0 || delta == 0 {
            return;
        }
        self.done.fetch_add(delta, Ordering::Relaxed);
        self.maybe_render(false);
    }

    pub fn finish(&self) {
        if self.total == 0 {
            return;
        }
        self.done.store(self.total, Ordering::Relaxed);
        let Ok(mut state) = self.render_state.lock() else {
            return;
        };
        if state.finished {
            return;
        }
        state.finished = true;
        let line = self.format_line(self.total);
        let mut stderr = std::io::stderr().lock();
        if self.is_tty {
            let pad = state.last_width.saturating_sub(line.len());
            let _ = write!(stderr, "\r{line}{}\n", " ".repeat(pad));
        } else {
            let _ = writeln!(stderr, "{line}");
        }
        let _ = stderr.flush();
    }

    fn maybe_render(&self, force: bool) {
        let Ok(mut state) = self.render_state.try_lock() else {
            return;
        };
        if state.finished {
            return;
        }
        let interval = if self.is_tty {
            Duration::from_millis(200)
        } else {
            Duration::from_secs(5)
        };
        let now = Instant::now();
        if !force && now.duration_since(state.last_render) < interval {
            return;
        }
        state.last_render = now;
        let done = self.done.load(Ordering::Relaxed).min(self.total);
        let line = self.format_line(done);
        let mut stderr = std::io::stderr().lock();
        if self.is_tty {
            let pad = state.last_width.saturating_sub(line.len());
            let _ = write!(stderr, "\r{line}{}", " ".repeat(pad));
            state.last_width = line.len();
        } else {
            let _ = writeln!(stderr, "{line}");
        }
        let _ = stderr.flush();
    }

    fn format_line(&self, done: u64) -> String {
        const BAR_WIDTH: usize = 24;
        let frac = if self.total == 0 {
            1.0
        } else {
            (done as f64 / self.total as f64).clamp(0.0, 1.0)
        };
        let filled = (frac * BAR_WIDTH as f64).round() as usize;
        let filled = filled.min(BAR_WIDTH);
        let elapsed = self.started.elapsed().as_secs_f64();
        let rate = if elapsed > 0.05 {
            done as f64 / elapsed
        } else {
            0.0
        };
        let eta = if done >= self.total {
            format_duration(elapsed)
        } else if rate > 1.0 {
            format!("ETA {}", format_duration((self.total - done) as f64 / rate))
        } else {
            "ETA --".to_string()
        };
        format!(
            "  {} [{}{}] {:5.1}% {}/{} ({}/s, {})",
            self.label,
            "█".repeat(filled),
            "░".repeat(BAR_WIDTH - filled),
            frac * 100.0,
            format_bytes(done as f64),
            format_bytes(self.total as f64),
            format_bytes(rate),
            eta,
        )
    }
}

fn format_bytes(bytes: f64) -> String {
    const KIB: f64 = 1024.0;
    const MIB: f64 = 1024.0 * 1024.0;
    const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
    if bytes >= GIB {
        format!("{:.2} GiB", bytes / GIB)
    } else if bytes >= MIB {
        format!("{:.1} MiB", bytes / MIB)
    } else if bytes >= KIB {
        format!("{:.1} KiB", bytes / KIB)
    } else {
        format!("{:.0} B", bytes)
    }
}

fn format_duration(secs: f64) -> String {
    let total = secs.round().max(0.0) as u64;
    let h = total / 3600;
    let m = (total % 3600) / 60;
    let s = total % 60;
    if h > 0 {
        format!("{h}h{m:02}m")
    } else if m > 0 {
        format!("{m}m{s:02}s")
    } else {
        format!("{s}s")
    }
}

#[cfg(test)]
mod progress_tests {
    use super::*;

    #[test]
    fn formats_bar_and_units() {
        let bar = ProgressBar::new("Pass A", 1024 * 1024 * 1024);
        let half = bar.format_line(512 * 1024 * 1024);
        assert!(half.contains("Pass A ["));
        assert!(half.contains("50.0%"));
        assert!(half.contains("512.0 MiB/1.00 GiB"));
        assert_eq!(format_duration(75.0), "1m15s");
        assert_eq!(format_duration(3665.0), "1h01m");
    }

    #[test]
    fn parallel_fasta_scanner_matches_needletail_across_tiny_chunks() {
        let mut content = Vec::new();
        for i in 0..30 {
            let ending = if i % 2 == 0 { "\r\n" } else { "\n" };
            content.extend_from_slice(format!(">REC_{i:03}.1 desc {i}{ending}").as_bytes());
            // Include multi-line sequences that span multiple 37-byte chunks.
            content.extend_from_slice(
                format!("ACGTACGTACGTACGTACGT{ending}TGCATGCATGCATGCATGCA{ending}").as_bytes(),
            );
        }
        content.extend_from_slice(b">LAST.1 no trailing newline\nAAACCCGGGTTT");

        let path = std::env::temp_dir().join(format!(
            "tdkc-par-fasta-{}-{:?}.fna",
            std::process::id(),
            std::thread::current().id()
        ));
        std::fs::write(&path, &content).unwrap();

        let mut expected = Vec::new();
        let mut r = needletail::parse_fastx_file(&path).unwrap();
        while let Some(rec) = r.next() {
            let rec = rec.unwrap();
            expected.push((
                extract_accession(rec.id()).to_owned(),
                rec.seq().into_owned(),
            ));
        }

        let got = scan_fasta_ranges_parallel_with_chunk(
            &[(path.clone(), 0usize)],
            37,
            None,
            || Vec::<(String, Vec<u8>)>::new(),
            |acc, _meta, id, seq| {
                acc.push((id.to_owned(), seq.to_vec()));
            },
        )
        .unwrap();
        let mut flat: Vec<(String, Vec<u8>)> = got.into_iter().flatten().collect();
        flat.sort_by(|a, b| a.0.cmp(&b.0));
        expected.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(flat, expected);

        std::fs::remove_file(path).unwrap();
    }
}

use anyhow::{Context, Result};
use rayon::prelude::*;
use std::fs::File;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom};
use std::path::{Path, PathBuf};

const PARALLEL_FASTA_CHUNK_BYTES: u64 = 32 * 1024 * 1024;

/// Scan one or more uncompressed FASTA files in parallel by splitting large files
/// into byte ranges. Each range owns every record whose `>` starts in `[start, end)`.
/// Returns one thread/chunk accumulator `T` per byte-range job.
pub fn scan_fasta_ranges_parallel<M, T, Init, Visit>(
    files: &[(PathBuf, M)],
    progress: Option<&ProgressBar>,
    init: Init,
    visit: Visit,
) -> Result<Vec<T>>
where
    M: Copy + Send + Sync,
    T: Send,
    Init: Fn() -> T + Sync,
    Visit: Fn(&mut T, M, &str, &[u8]) + Sync,
{
    scan_fasta_ranges_parallel_with_chunk(files, PARALLEL_FASTA_CHUNK_BYTES, progress, init, visit)
}

fn scan_fasta_ranges_parallel_with_chunk<M, T, Init, Visit>(
    files: &[(PathBuf, M)],
    chunk_bytes: u64,
    progress: Option<&ProgressBar>,
    init: Init,
    visit: Visit,
) -> Result<Vec<T>>
where
    M: Copy + Send + Sync,
    T: Send,
    Init: Fn() -> T + Sync,
    Visit: Fn(&mut T, M, &str, &[u8]) + Sync,
{
    let mut jobs: Vec<(&Path, M, u64, u64)> = Vec::new();
    for (path, meta) in files {
        let len = std::fs::metadata(path)
            .with_context(|| format!("stat {}", path.display()))?
            .len();
        if len == 0 {
            continue;
        }
        let ranges = (len.div_ceil(chunk_bytes.max(1)) as usize).max(1);
        let range_size = len.div_ceil(ranges as u64);
        for idx in 0..ranges {
            let start = idx as u64 * range_size;
            let end = ((idx + 1) as u64 * range_size).min(len);
            if start < end {
                jobs.push((path.as_path(), *meta, start, end));
            }
        }
    }

    jobs.into_par_iter()
        .map(|(path, meta, start, end)| {
            let mut acc = init();
            scan_single_fasta_range(path, meta, start, end, progress, &mut acc, &visit)?;
            Ok(acc)
        })
        .collect()
}

fn scan_single_fasta_range<M, T, Visit>(
    path: &Path,
    meta: M,
    start: u64,
    end: u64,
    progress: Option<&ProgressBar>,
    acc: &mut T,
    visit: &Visit,
) -> Result<()>
where
    M: Copy,
    Visit: Fn(&mut T, M, &str, &[u8]),
{
    let mut file = File::open(path).with_context(|| format!("Cannot open FASTA {}", path.display()))?;
    let starts_at_line_boundary = if start == 0 {
        true
    } else {
        file.seek(SeekFrom::Start(start - 1))?;
        let mut prev = [0u8; 1];
        file.read_exact(&mut prev)?;
        prev[0] == b'\n'
    };
    file.seek(SeekFrom::Start(start))?;
    let mut reader = BufReader::with_capacity(4 * 1024 * 1024, file);
    let mut pos = start;
    let mut line = Vec::with_capacity(256);

    // Advance to the first header line starting in [start, end).
    if !starts_at_line_boundary {
        let n = reader.read_until(b'\n', &mut line)?;
        if n == 0 {
            return Ok(());
        }
        pos += n as u64;
    }

    let mut header = Vec::with_capacity(256);
    loop {
        if pos >= end {
            return Ok(());
        }
        header.clear();
        let n = reader.read_until(b'\n', &mut header)?;
        if n == 0 {
            return Ok(());
        }
        pos += n as u64;
        if header.first() == Some(&b'>') {
            break;
        }
    }

    let mut seq = Vec::with_capacity(64 * 1024);
    let mut id_buf = String::with_capacity(64);
    let mut reported_bytes = 0u64;

    loop {
        let mut rec_bytes = header.len() as u64;
        id_buf.clear();
        id_buf.push_str(extract_accession(strip_line_end(&header[1..])));
        seq.clear();

        let mut next_header_pos: Option<u64> = None;
        loop {
            line.clear();
            let n = reader.read_until(b'\n', &mut line)?;
            if n == 0 {
                break;
            }
            if line.first() == Some(&b'>') {
                next_header_pos = Some(pos);
                pos += n as u64;
                std::mem::swap(&mut header, &mut line);
                break;
            }
            pos += n as u64;
            rec_bytes += n as u64;
            let trimmed = strip_line_end(&line);
            seq.extend_from_slice(trimmed);
        }

        if !id_buf.is_empty() {
            visit(acc, meta, &id_buf, &seq);
        }

        reported_bytes += rec_bytes;
        if reported_bytes >= 4 * 1024 * 1024 {
            if let Some(p) = progress {
                p.inc(reported_bytes);
            }
            reported_bytes = 0;
        }

        match next_header_pos {
            Some(hpos) if hpos < end => continue,
            _ => break,
        }
    }

    if reported_bytes > 0 {
        if let Some(p) = progress {
            p.inc(reported_bytes);
        }
    }
    Ok(())
}

#[inline]
fn strip_line_end(mut line: &[u8]) -> &[u8] {
    while let Some(&last) = line.last() {
        if last == b'\n' || last == b'\r' {
            line = &line[..line.len() - 1];
        } else {
            break;
        }
    }
    line
}