//! Authoritative retained sequences. A downloaded target shard is a duplicate,
//! whereas a custom target shard is the other half of a disjoint partition.
use crate::custom::{self, CustomDomain};
use anyhow::{ensure, Context, Result};
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, HashSet},
    fs,
    path::{Path, PathBuf},
};

pub(crate) struct Source {
    pub id: String,
    pub domain: Option<CustomDomain>,
    pub paths: Vec<PathBuf>,
}

pub(crate) fn discover(db: &Path) -> Result<Vec<Source>> {
    let dir = db.join("genome");
    let mut sources = BTreeMap::new();
    let mut claimed = HashSet::new();
    for d in custom::load_domains(db)? {
        let id = d.identity.clone();
        ensure!(
            d.fasta == format!("{id}.fna") || d.fasta == format!("_domain.{id}.fna"),
            "Unexpected domain filename {}",
            d.fasta
        );
        ensure!(
            claimed.insert(d.fasta.clone()) && !sources.contains_key(&id),
            "Duplicate domain {id}"
        );
        sources.insert(id, d);
    }
    let mut shards = BTreeMap::new();
    for entry in fs::read_dir(&dir).context("Reading genome directory")? {
        let path = entry?.path();
        if path.extension().is_none_or(|e| e != "fna") || !path.is_file() {
            continue;
        }
        let name = path
            .file_stem()
            .unwrap()
            .to_str()
            .context("Non-UTF8 reference name")?;
        if let Some(id) = name.strip_prefix("_target.") {
            shards.insert(id.to_string(), path);
        } else if !claimed.contains(path.file_name().unwrap().to_str().unwrap()) {
            let taxid = custom::default_domain_taxid(name).with_context(|| {
                format!(
                    "Unregistered reference {}. Restore its genome/domains.tsv entry",
                    path.display()
                )
            })?;
            ensure!(!sources.contains_key(name), "Conflicting reference {name}");
            sources.insert(
                name.into(),
                CustomDomain {
                    identity: name.into(),
                    label: name.into(),
                    taxid,
                    fasta: format!("{name}.fna"),
                    sha256: "-".into(),
                },
            );
        }
    }
    let mut out = Vec::new();
    for (id, domain) in sources {
        let path = dir.join(&domain.fasta);
        ensure!(
            path.is_file(),
            "Missing registered FASTA {}",
            path.display()
        );
        let mut paths = vec![path];
        if let Some(shard) = shards.remove(&id) {
            if domain.fasta.starts_with("_domain.") {
                paths.push(shard);
            }
        }
        out.push(Source {
            id,
            domain: Some(domain),
            paths,
        });
    }
    for (id, path) in shards {
        ensure!(
            custom::default_domain_taxid(&id).is_none(),
            "Missing full reference {id}.fna"
        );
        eprintln!("WARNING: {id} has only retained targets. Discarded background records cannot be recovered.");
        out.push(Source {
            id,
            domain: None,
            paths: vec![path],
        });
    }
    for s in &out {
        ensure!(
            !s.id.is_empty()
                && s.id
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b"_-.".contains(&b))
                && s.id != "."
                && s.id != "..",
            "Invalid reference identity {:?}",
            s.id
        );
    }
    Ok(out)
}

pub(crate) fn scan(
    path: &Path,
    mut visit: impl FnMut(&str, &needletail::parser::SequenceRecord) -> Result<()>,
) -> Result<()> {
    if path.metadata()?.len() == 0 {
        return Ok(());
    }
    let mut reader = needletail::parse_fastx_file(path)
        .with_context(|| format!("Opening {}", path.display()))?;
    while let Some(rec) = reader.next() {
        let rec = rec.with_context(|| format!("Parsing {}", path.display()))?;
        let id = crate::utils::extract_accession(rec.id());
        ensure!(!id.is_empty(), "Empty accession in {}", path.display());
        visit(id, &rec)?;
    }
    Ok(())
}

// Length framing prevents ambiguities across record and field boundaries.
pub(crate) fn field(h: &mut Sha256, b: &[u8]) {
    h.update((b.len() as u64).to_le_bytes());
    h.update(b);
}

#[derive(Default)]
pub(crate) struct Fingerprint {
    reference: Sha256,
    excluded: Sha256,
}
impl Fingerprint {
    pub fn add(&mut self, id: &str, seq: &[u8], target: bool) {
        field(&mut self.reference, id.as_bytes());
        field(&mut self.reference, seq);
        if target {
            self.exclude(id);
        }
    }
    pub fn exclude(&mut self, id: &str) {
        field(&mut self.excluded, id.as_bytes());
    }
    pub fn finish(self) -> (String, String) {
        (
            hex::encode(self.reference.finalize()),
            hex::encode(self.excluded.finalize()),
        )
    }
}

// File stamps are only a local freshness check. They never enter a cache key.
pub(crate) fn stamp(path: &Path) -> Result<String> {
    let m = path.metadata()?;
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok(format!(
            "{}:{}:{}:{}:{}",
            m.dev(),
            m.ino(),
            m.len(),
            m.ctime(),
            m.ctime_nsec()
        ))
    }
    #[cfg(not(unix))]
    Ok(format!("{}:{:?}", m.len(), m.modified()?))
}

pub(crate) type Inventory = BTreeMap<String, (String, String)>;
pub(crate) fn inventory_text(
    sources: &[Source],
    hashes: &Inventory,
    target: &Path,
) -> Result<String> {
    // Older readers must never mistake pending hashes for usable cache keys.
    let state = if hashes.values().any(|(content, _)| content.is_empty()) {
        "pending"
    } else {
        "target"
    };
    let mut text = format!("{state}\t{}\n", stamp(target)?);
    for s in sources {
        for p in &s.paths {
            let name = p.file_name().unwrap().to_str().unwrap();
            let (content, excluded) = &hashes[name];
            text.push_str(&format!(
                "{}\t{name}\t{}\t{content}\t{excluded}\n",
                s.id,
                stamp(p)?
            ));
        }
    }
    Ok(text)
}
pub(crate) fn read_inventory(dir: &Path) -> Result<Inventory> {
    let mut hashes = Inventory::new();
    let path = dir.join("reference_manifest.tsv");
    if path.try_exists()? {
        for line in fs::read_to_string(path)?.lines().skip(1) {
            if let [_, name, recorded, content, excluded] = line.split('\t').collect::<Vec<_>>()[..]
            {
                let source = dir.join(name);
                // Preserve missing entries so refresh can detect lost custom partitions.
                if source.parent() == Some(dir)
                    && (!source.try_exists()? || stamp(&source)? == recorded)
                {
                    hashes.insert(name.to_owned(), (content.into(), excluded.into()));
                }
            }
        }
    }
    Ok(hashes)
}

pub(crate) fn targets(db: &Path) -> Result<HashSet<String>> {
    let mut ids = HashSet::new();
    let path = db.join("target.fasta");
    if path.try_exists()? {
        scan(&path, |id, _| {
            ids.insert(id.into());
            Ok(())
        })?;
    }
    Ok(ids)
}

pub(crate) fn inventory(db: &Path, sources: &[Source]) -> Result<Inventory> {
    let dir = db.join("genome");
    let path = dir.join("reference_manifest.tsv");
    let target = db.join("target.fasta");
    let mut hashes = read_inventory(&dir)?;
    if target.is_file()
        && path.is_file()
        && sources
            .iter()
            .flat_map(|s| &s.paths)
            .all(|p| hashes.contains_key(p.file_name().unwrap().to_str().unwrap()))
        && fs::read_to_string(&path)? == inventory_text(sources, &hashes, &target)?
    {
        if hashes.values().all(|(content, _)| !content.is_empty()) {
            return Ok(hashes);
        }
        hashes.retain(|_, (content, _)| !content.is_empty());
    } else {
        hashes.clear();
    }
    let excluded = targets(db)?;
    let pending: Vec<(&PathBuf, String, u64)> = sources
        .iter()
        .flat_map(|s| &s.paths)
        .filter_map(|p| {
            let name = p.file_name().unwrap().to_str().unwrap().to_owned();
            if hashes.contains_key(&name) {
                None
            } else {
                let len = p.metadata().map(|m| m.len()).unwrap_or(0);
                Some((p, name, len))
            }
        })
        .collect();

    if !pending.is_empty() {
        use rayon::prelude::*;
        let total_bytes: u64 = pending.iter().map(|(_, _, len)| *len).sum();
        eprintln!(
            "Fingerprinting {} reference FASTA{} in parallel...",
            pending.len(),
            if pending.len() == 1 { "" } else { "s" }
        );
        let progress = crate::utils::ProgressBar::new("Fingerprinting", total_bytes);
        let computed: Vec<Result<(String, (String, String))>> = pending
            .into_par_iter()
            .map(|(p, name, _)| {
                let mut h = Fingerprint::default();
                let mut chunk_bytes = 0u64;
                scan(p, |id, rec| {
                    h.add(id, &rec.seq(), excluded.contains(id));
                    chunk_bytes += rec.all().len() as u64 + 1;
                    if chunk_bytes >= 4 * 1024 * 1024 {
                        progress.inc(chunk_bytes);
                        chunk_bytes = 0;
                    }
                    Ok(())
                })?;
                if chunk_bytes > 0 {
                    progress.inc(chunk_bytes);
                }
                Ok((name, h.finish()))
            })
            .collect();
        for item in computed {
            let (name, digest) = item?;
            hashes.insert(name, digest);
        }
        progress.finish();
    }
    if target.is_file() {
        save_inventory(db, sources, &hashes)?;
    }
    Ok(hashes)
}

pub(crate) fn save_inventory(db: &Path, sources: &[Source], hashes: &Inventory) -> Result<()> {
    let path = db.join("genome/reference_manifest.tsv");
    let tmp = path.with_extension("tsv.tmp");
    fs::write(
        &tmp,
        inventory_text(sources, hashes, &db.join("target.fasta"))?,
    )?;
    fs::rename(tmp, path)?;
    Ok(())
}

pub(crate) fn lock(dir: &Path) -> Result<fs::File> {
    let f = fs::File::options()
        .write(true)
        .create(true)
        .truncate(false)
        .open(dir.join(".tdkc.lock"))?;
    f.try_lock()
        .context("Another operation is using this genome directory")?;
    Ok(f)
}
