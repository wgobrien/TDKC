#![cfg(unix)]
use flate2::{write::GzEncoder, Compression};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    process::Command,
};

struct Fixture(PathBuf);
impl Fixture {
    fn new(label: &str) -> Self {
        let dir = std::env::temp_dir().join(format!(
            "tdkc-taxutils-{label}-{}-{:?}",
            std::process::id(),
            std::thread::current().id()
        ));
        let _ = fs::remove_dir_all(&dir);
        fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn write_gz(path: &Path, content: &str) -> anyhow::Result<()> {
    let file = fs::File::create(path)?;
    let mut encoder = GzEncoder::new(file, Compression::default());
    encoder.write_all(content.as_bytes())?;
    encoder.finish()?;
    Ok(())
}

fn run(dir: &Path, args: &[&str], success: bool) -> String {
    let result = Command::new(env!("CARGO_BIN_EXE_tdkc"))
        .current_dir(dir)
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.success(), success, "{args:?}: {log}");
    log.into_owned()
}

#[test]
fn prep_custom_and_refresh_with_taxutils_sqlite_index() -> anyhow::Result<()> {
    let root = Fixture::new("custom-and-refresh");
    let db = root.0.join("db");
    let tax = db.join("taxonomy");
    fs::create_dir_all(&tax)?;

    fs::write(
        tax.join("nodes.dmp"),
        "1\t|\t1\t|\tno rank\t|\n\
         2\t|\t1\t|\tsuperkingdom\t|\n\
         10\t|\t2\t|\tspecies\t|\n\
         11\t|\t2\t|\tspecies\t|\n",
    )?;
    fs::write(
        tax.join("names.dmp"),
        "1\t|\troot\t|\t\t|\tscientific name\t|\n\
         2\t|\tBacteria\t|\t\t|\tscientific name\t|\n\
         10\t|\tTargetBug\t|\t\t|\tscientific name\t|\n\
         11\t|\tOtherBug\t|\t\t|\tscientific name\t|\n",
    )?;

    // Cached gzipped NCBI accession tables (sorted by accession, matching NCBI format).
    // taxutils builds nucl.accession2taxid.db directly from these offline.
    write_gz(
        &tax.join("nucl_gb.accession2taxid.gz"),
        "accession\taccession.version\ttaxid\tgi\n\
         GB000001\tGB000001.1\t10\t100\n",
    )?;
    write_gz(
        &tax.join("nucl_wgs.accession2taxid.gz"),
        "accession\taccession.version\ttaxid\tgi\n\
         WGS00001\tWGS00001.1\t11\t200\n",
    )?;

    let fasta = root.0.join("custom.fna");
    fs::write(
        &fasta,
        format!(
            ">GB000001.1 gb target\n{}\n>WGS00001.1 wgs background\n{}\n",
            "ACGT".repeat(20),
            "TGCA".repeat(20)
        ),
    )?;
    let targets = root.0.join("targets.txt");
    fs::write(&targets, "10\n")?;

    let log = run(
        &root.0,
        &[
            "prep",
            "--db",
            db.to_str().unwrap(),
            "-t",
            targets.to_str().unwrap(),
            "--custom",
            fasta.to_str().unwrap(),
            "--domain",
            "--domain-taxid",
            "2",
            "--no-mask",
            "--taxutils",
            "-j",
            "2",
        ],
        true,
    );
    assert!(
        log.contains("via taxutils"),
        "expected taxutils lookup log, got:\n{log}"
    );

    // Indexed SQLite DB must be created inside <db>/taxonomy (low_memory = false).
    assert!(tax.join("nucl.accession2taxid.db").is_file());
    // Flat uncompressed tables must NOT be created when --taxutils is used.
    assert!(!tax.join("nucl_gb.accession2taxid").exists());
    assert!(!tax.join("nucl_wgs.accession2taxid").exists());

    // Both GB and WGS accessions should be resolved in prelim_map.txt.
    let prelim = fs::read_to_string(db.join("prelim_map.txt"))?;
    assert!(prelim.contains("GB000001.1\t10"), "prelim:\n{prelim}");
    assert!(prelim.contains("WGS00001.1\t11"), "prelim:\n{prelim}");

    let target_fasta = fs::read_to_string(db.join("target.fasta"))?;
    assert!(target_fasta.contains(">GB000001.1"));
    assert!(!target_fasta.contains(">WGS00001.1"));

    // Now test offline `prep --refresh --taxutils`: remove _prelim.*.txt shards and
    // append an unmapped/withdrawn accession to the retained FASTA so refresh must
    // resolve accessions from <db>/taxonomy/nucl.accession2taxid.db, warn on the
    // unmapped accession without failing, and cache it as 0 in resolved_accessions.tsv.
    for entry in fs::read_dir(db.join("genome"))? {
        let path = entry?.path();
        let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
        if name.starts_with("_prelim.") {
            fs::remove_file(&path)?;
        } else if name.starts_with("_domain.") && name.ends_with(".fna") {
            let mut body = fs::read_to_string(&path)?;
            body.push_str(&format!(
                ">WITHDRAWN_999.1 withdrawn record\n{}\n",
                "CCCC".repeat(20)
            ));
            fs::write(&path, body)?;
        }
    }
    let targets2 = root.0.join("targets2.txt");
    fs::write(&targets2, "11\n")?;

    let refresh_log = run(
        &root.0,
        &[
            "prep",
            "--refresh",
            "--db",
            db.to_str().unwrap(),
            "-t",
            targets2.to_str().unwrap(),
            "--taxutils",
            "-j",
            "2",
        ],
        true,
    );
    assert!(
        refresh_log.contains("WARNING: 1 accessions could not be mapped"),
        "expected unmapped warning, got:\n{refresh_log}"
    );

    let refreshed_target = fs::read_to_string(db.join("target.fasta"))?;
    assert!(refreshed_target.contains(">WGS00001.1"));
    assert!(!refreshed_target.contains(">GB000001.1"));
    assert!(!refreshed_target.contains(">WITHDRAWN_999.1"));

    let resolved_cache = fs::read_to_string(db.join("genome/resolved_accessions.tsv"))?;
    assert!(resolved_cache.contains("WITHDRAWN_999.1\t0\n"));

    // A second refresh should reuse resolved_accessions.tsv without re-querying taxutils.
    let second_log = run(
        &root.0,
        &[
            "prep",
            "--refresh",
            "--db",
            db.to_str().unwrap(),
            "-t",
            targets2.to_str().unwrap(),
            "--taxutils",
            "-j",
            "2",
        ],
        true,
    );
    assert!(
        !second_log.contains("Looking up"),
        "expected cached lookup reuse, got:\n{second_log}"
    );

    Ok(())
}
