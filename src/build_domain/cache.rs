use crate::references::{field, stamp, Inventory, Source};
use anyhow::{Context, Result};
use sha2::{Digest, Sha256};
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::{Path, PathBuf},
};

// Bump when scanner, hashing, grouping, HLL or serialization semantics change.
const VERSION: u32 = 2;
const HEADER:&str="key\tdomain\ttaxid\tcontent\texcluded\tcomparisons\tversion\tk\tl\tseed\ttoggle\traw_fpr\tfpr\tbytes\tsha256\tstamp";

pub(super) struct Entry {
    pub key: String,
    pub id: String,
    prefix: String,
    path: PathBuf,
}

pub(super) struct Cache {
    db: PathBuf,
    root: PathBuf,
    entries: BTreeMap<String, String>,
    links: BTreeMap<String, String>,
    params: String,
    fpr: f64,
    link_header: String,
    // Complete, stable reference hashes. Target membership is local to each output.
    groups: Vec<(u32, String, String)>,
}

fn read_rows(path: &Path) -> Result<BTreeMap<String, String>> {
    if !path.try_exists()? {
        return Ok(BTreeMap::new());
    }
    Ok(parse_rows(&fs::read_to_string(path)?))
}

fn parse_rows(text: &str) -> BTreeMap<String, String> {
    let mut rows = BTreeMap::new();
    for row in text.lines().skip(1) {
        if let Some((key, _)) = row.split_once('\t') {
            rows.insert(key.to_owned(), row.to_owned());
        }
    }
    rows
}

fn save_rows(path: &Path, header: &str, rows: &BTreeMap<String, String>) -> Result<()> {
    let tmp = path.with_extension("tsv.tmp");
    let mut writer = BufWriter::new(File::create(&tmp)?);
    writeln!(writer, "{header}")?;
    for row in rows.values() {
        writeln!(writer, "{row}")?;
    }
    writer.flush()?;
    fs::rename(tmp, path)?;
    Ok(())
}

fn checksum(path: &Path) -> Result<String> {
    let mut file = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = [0u8; 64 * 1024];
    loop {
        let n = file.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(hex::encode(h.finalize()))
}

fn link_header((k, l, seed, toggle): (usize, usize, u64, u64)) -> String {
    format!("domain\tkey\tversion={VERSION} k={k} l={l} seed={seed} toggle={toggle}")
}

// The root manifest travels with the index, even after genome/ has moved.
pub(crate) fn installed(
    db: &Path,
    scanner: (usize, usize, u64, u64),
) -> Result<Option<BTreeMap<String, String>>> {
    let path = db.join("db.bloom_manifest.tsv");
    if !path.try_exists()? {
        return Ok(None);
    }
    let text = fs::read_to_string(&path)?;
    anyhow::ensure!(text.lines().next()==Some(link_header(scanner).as_str()),
        "Domain filters are incompatible with this index or lack scanner metadata. Run tdkc build-domain again");
    Ok(Some(parse_rows(&text)))
}

impl Cache {
    pub fn open(
        db: &Path,
        sources: &[Source],
        inventory: &Inventory,
        scanner: (usize, usize, u64, u64),
        fpr: f64,
    ) -> Result<Self> {
        let root = db.join("genome/bloom_cache");
        fs::create_dir_all(&root)?;
        let (k, l, seed, toggle) = scanner;
        let params = format!("{VERSION}\t{k}\t{l}\t{seed}\t{toggle}\t{}", super::RAW_FPR);
        let mut groups = Vec::new();
        for source in sources {
            let mut content = Sha256::new();
            let mut excluded = Sha256::new();
            for path in &source.paths {
                let (a, b) = &inventory[path.file_name().unwrap().to_str().unwrap()];
                field(&mut content, a.as_bytes());
                field(&mut excluded, b.as_bytes());
            }
            groups.push((
                source.domain.as_ref().map_or(0, |d| d.taxid),
                hex::encode(content.finalize()),
                hex::encode(excluded.finalize()),
            ));
        }
        let mut cache = Self {
            db: db.into(),
            link_header: link_header(scanner),
            entries: read_rows(&root.join("manifest.tsv"))?,
            links: read_rows(&db.join("db.bloom_manifest.tsv"))?,
            root,
            params,
            fpr,
            groups,
        };
        // Keep unselected domains only if the original inputs still match.
        // Each installed filter may have its own final false positive rate.
        let previous = std::mem::take(&mut cache.links);
        for (i, source) in sources.iter().enumerate() {
            let Some(row) = previous.get(&source.id) else {
                continue;
            };
            let Some((_, key)) = row.split_once('\t') else {
                continue;
            };
            let compatible = cache.inputs(i, &source.id);
            if cache
                .entries
                .get(key)
                .is_some_and(|r| r.starts_with(&format!("{key}\t{compatible}\t")))
            {
                cache.links.insert(source.id.clone(), row.clone());
            }
        }
        if previous != cache.links {
            cache.save_links()?;
        }
        Ok(cache)
    }

    fn save_links(&self) -> Result<()> {
        save_rows(
            &self.db.join("db.bloom_manifest.tsv"),
            &self.link_header,
            &self.links,
        )
    }

    fn inputs(&self, index: usize, id: &str) -> String {
        let (taxid, content, excluded) = &self.groups[index];
        let mut others: Vec<_> = self
            .groups
            .iter()
            .filter(|(t, _, _)| t != taxid)
            .map(|(t, c, _)| (*t, c))
            .collect();
        others.sort_unstable();
        let mut comparisons = Sha256::new();
        for (group, hash) in others {
            comparisons.update(group.to_le_bytes());
            field(&mut comparisons, hash.as_bytes());
        }
        let comparisons = hex::encode(comparisons.finalize());
        format!(
            "{id}\t{taxid}\t{content}\t{excluded}\t{comparisons}\t{}",
            self.params
        )
    }

    pub fn entry(&self, index: usize, id: &str) -> Entry {
        let fields = format!("{}\t{}", self.inputs(index, id), self.fpr);
        let key = hex::encode(Sha256::digest(fields.as_bytes()));
        let prefix = format!("{key}\t{fields}\t");
        let path = self.root.join(id).join(format!("{key}.bloom"));
        Entry {
            key,
            id: id.to_owned(),
            prefix,
            path,
        }
    }

    pub fn hit(&self, entry: &Entry, verify: bool) -> Result<Option<u64>> {
        let Some(row) = self
            .entries
            .get(&entry.key)
            .and_then(|r| r.strip_prefix(&entry.prefix))
        else {
            return Ok(None);
        };
        let [bytes, digest, previous] = row.split('\t').collect::<Vec<_>>()[..] else {
            return Ok(None);
        };
        if !entry.path.try_exists()? {
            return Ok(None);
        }
        let metadata = fs::symlink_metadata(&entry.path)?;
        if metadata.is_file() && bytes.parse() == Ok(metadata.len()) {
            let trusted = cfg!(unix)
                && !verify
                && metadata.permissions().readonly()
                && previous == stamp(&entry.path)?;
            if trusted || checksum(&entry.path)? == digest {
                return Ok(Some(metadata.len()));
            }
        }
        eprintln!("Rejected corrupt cached filter {}", entry.path.display());
        Ok(None)
    }

    pub fn publish(
        &mut self,
        entry: &Entry,
        filter: crate::database::DomainBloomFilter,
    ) -> Result<()> {
        fs::create_dir_all(entry.path.parent().unwrap())?;
        let tmp = entry.path.with_extension("tmp");
        // Match the fixed-width bincode layout read by DomainBloomFilter::load.
        // Write and checksum the bulk bytes in one pass, even for multi-GB filters.
        let mut writer = File::create(&tmp)?;
        let mut digest = Sha256::new();
        let size = filter.data.len() as u64;
        for bytes in [
            &size.to_le_bytes()[..],
            &filter.data,
            &filter.num_hashes.to_le_bytes(),
            &filter.num_bits.to_le_bytes(),
        ] {
            writer.write_all(bytes)?;
            digest.update(bytes);
        }
        writer.flush()?;
        #[cfg(unix)]
        {
            // Protect every installed link against accidental in-place writes.
            let mut permissions = writer.metadata()?.permissions();
            permissions.set_readonly(true);
            writer.set_permissions(permissions)?;
        }
        let row = format!(
            "{}{}\t{}\t",
            entry.prefix,
            writer.metadata()?.len(),
            hex::encode(digest.finalize())
        );
        drop(writer);
        fs::rename(tmp, &entry.path)?;
        self.entries.insert(entry.key.clone(), row);
        Ok(())
    }

    pub fn link(&mut self, entry: &Entry) -> Result<()> {
        // Never open an installed filter for writing. Other databases can share its inode.
        let dest = self.db.join(format!("db.{}.bloom", entry.id));
        let tmp = dest.with_extension("bloom.link");
        if tmp.try_exists()? {
            fs::remove_file(&tmp)?;
        }
        fs::hard_link(&entry.path, &tmp).with_context(|| {
            format!("Cannot hard-link {}. Cache and database must support hard links on the same filesystem",entry.path.display())
        })?;
        fs::rename(&tmp, dest)?;
        // POSIX rename is a no-op when both names already reference the same inode.
        if tmp.try_exists()? {
            fs::remove_file(tmp)?;
        }
        // Linking itself changes ctime. Record it after the final rename.
        let row = self
            .entries
            .get_mut(&entry.key)
            .context("Missing cache entry")?;
        row.truncate(row.rfind('\t').context("Malformed cache entry")? + 1);
        row.push_str(&stamp(&entry.path)?);
        save_rows(&self.root.join("manifest.tsv"), HEADER, &self.entries)?;
        self.links
            .insert(entry.id.clone(), format!("{}\t{}", entry.id, entry.key));
        self.save_links()
    }
}
