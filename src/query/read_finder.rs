use anyhow::{Context, Result};
use std::collections::HashMap;
use std::path::{Path, PathBuf};

pub struct Sample {
    pub name: String,
    pub r1: PathBuf,
    pub r2: Option<PathBuf>,
    pub interleaved: bool,
}

pub fn discover_samples(dir: &Path) -> Result<Vec<Sample>> {
    discover(dir, false)
}

pub fn discover_interleaved_samples(dir: &Path) -> Result<Vec<Sample>> {
    discover(dir, true)
}

fn discover(dir: &Path, interleaved: bool) -> Result<Vec<Sample>> {
    let mut samples = HashMap::new();
    for entry in std::fs::read_dir(dir).context("Failed to read input dir")? {
        let path = entry?.path();
        if !path.is_file() {
            continue;
        }
        let filename = path.file_name().unwrap_or_default().to_string_lossy();
        let Some(stem) = [".fastq.gz", ".fq.gz", ".fastq", ".fq"]
            .iter()
            .find_map(|ext| filename.strip_suffix(ext))
        else {
            continue;
        };
        // Remove only the mate token. Lane and chunk suffixes identify distinct inputs.
        let mate = (!interleaved)
            .then(|| stem.rsplit_once("_R"))
            .flatten()
            .filter(|(_, tail)| {
                matches!(
                    tail.as_bytes(),
                    [b'1' | b'2'] | [b'1' | b'2', b'_' | b'.', ..]
                )
            });
        let (name, r2) = match mate {
            Some((base, tail)) => (format!("{base}{}", &tail[1..]), tail.starts_with('2')),
            None => (stem.to_string(), false),
        };
        // Only pair names with the mate token in the same position.
        let token = mate.map(|(base, _)| base.len());
        let (position, sample) = samples.entry(name.clone()).or_insert_with(|| {
            (
                token,
                Sample {
                    name,
                    r1: PathBuf::new(),
                    r2: None,
                    interleaved,
                },
            )
        });
        anyhow::ensure!(
            *position == token,
            "Conflicting input names for sample {}",
            sample.name
        );
        let slot = if r2 {
            sample.r2.get_or_insert_with(PathBuf::new)
        } else {
            &mut sample.r1
        };
        anyhow::ensure!(
            slot.as_os_str().is_empty(),
            "Duplicate input for sample {}: {} and {}",
            sample.name,
            slot.display(),
            path.display()
        );
        *slot = path;
    }
    let mut samples: Vec<_> = samples.into_values().map(|(_, sample)| sample).collect();
    for sample in &samples {
        anyhow::ensure!(
            !sample.r1.as_os_str().is_empty(),
            "Missing R1 for sample {}",
            sample.name
        );
    }
    samples.sort_by(|a, b| a.name.cmp(&b.name));
    Ok(samples)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interleaved_discovery_preserves_filenames_and_sorting() -> Result<()> {
        let dir = std::env::temp_dir().join(format!("tdkc-discovery-{}", std::process::id()));
        std::fs::create_dir_all(&dir)?;
        let result = (|| -> Result<()> {
            for name in [
                "z_R2.fq.gz",
                "z_R1.fastq",
                "a.v1.fastq.gz",
                "b.fq",
                "ignored.txt",
            ] {
                std::fs::write(dir.join(name), b"")?;
            }
            std::fs::create_dir_all(dir.join("ignored.fastq"))?;
            let samples = discover_interleaved_samples(&dir)?;
            assert_eq!(
                samples.iter().map(|s| s.name.as_str()).collect::<Vec<_>>(),
                ["a.v1", "b", "z_R1", "z_R2"]
            );
            assert!(samples.iter().all(|s| s.interleaved && s.r2.is_none()));
            let normal = discover_samples(&dir)?;
            assert!(normal.iter().all(|s| !s.interleaved));
            assert!(normal.iter().any(|s| s.name == "z" && s.r2.is_some()));
            for chunk in ["001", "002"] {
                for mate in [1, 2] {
                    std::fs::write(dir.join(format!("a_R{mate}_{chunk}.fq")), b"")?;
                }
            }
            let chunks = discover_samples(&dir)?;
            assert_eq!(
                chunks
                    .iter()
                    .filter(|s| s.name.starts_with("a_") && s.r2.is_some())
                    .count(),
                2
            );
            std::fs::write(dir.join("b_R2.fq"), b"")?;
            assert!(discover_samples(&dir).is_err());
            std::fs::remove_file(dir.join("b_R2.fq"))?;
            std::fs::write(dir.join("b.fastq.gz"), b"")?;
            assert!(discover_samples(&dir).is_err());
            assert!(discover_interleaved_samples(&dir)
                .err()
                .unwrap()
                .to_string()
                .contains("Duplicate"));
            Ok(())
        })();
        std::fs::remove_dir_all(dir)?;
        result
    }
}
