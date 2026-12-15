#![cfg(unix)]
use std::{
    fs,
    os::unix::fs::MetadataExt,
    path::{Path, PathBuf},
    process::Command,
};
use tdkc::engine::{Engine, EngineConfig};

struct Fixture(PathBuf);
impl Fixture {
    fn new(label: &str) -> Self {
        let dir = std::env::temp_dir().join(format!("tdkc-refresh-{label}-{}", std::process::id()));
        fs::create_dir(&dir).unwrap();
        Self(dir)
    }
}
impl Drop for Fixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

fn run(db: &Path, args: &[&str], success: bool) -> String {
    let result = Command::new(env!("CARGO_BIN_EXE_tdkc"))
        .current_dir(db)
        .args(args)
        .output()
        .unwrap();
    let log = String::from_utf8_lossy(&result.stderr);
    assert_eq!(result.status.success(), success, "{args:?}: {log}");
    log.into_owned()
}
fn inode(dir: &Path, name: &str) -> u64 {
    fs::metadata(dir.join(format!("db.{name}.bloom")))
        .unwrap()
        .ino()
}
fn build(dir: &Path) -> String {
    run(dir, &["build", "-d", ".", "-j", "2"], true);
    run(dir, &["build-domain", "-d", ".", "-j", "2"], true)
}
fn move_refs(src: &Path, dst: &Path, targets: &str) {
    fs::create_dir(dst).unwrap();
    for folder in ["taxonomy", "genome"] {
        fs::rename(src.join(folder), dst.join(folder)).unwrap();
    }
    fs::write(dst.join("new.txt"), targets).unwrap();
    run(
        dst,
        &["prep", "--refresh", "--db", ".", "--targets", "new.txt"],
        true,
    );
}
fn load(db: &Path) -> std::sync::Arc<Engine> {
    let mut cfg = EngineConfig::new(db.to_str().unwrap());
    cfg.background = true;
    cfg.threads = 1;
    Engine::load(&cfg).unwrap()
}

#[test]
fn move_references_and_share_historical_filters() -> anyhow::Result<()> {
    let root = Fixture::new("chain");
    let [a, b, c, d] = ["db1", "db2", "db3", "db4"].map(|p| root.0.join(p));
    fs::create_dir_all(a.join("taxonomy"))?;
    fs::write(a.join("taxonomy/nodes.dmp"),"1\t|\t1\n2\t|\t1\n10239\t|\t1\n4751\t|\t1\n10\t|\t2\n11\t|\t2\n12\t|\t10239\n13\t|\t4751\n14\t|\t4751\n")?;
    fs::write(a.join("taxonomy/names.dmp"), "")?;
    fs::write(
        a.join("taxonomy/nucl_gb.accession2taxid"),
        "A\tA.1\t10\t1\nB\tB.1\t11\t2\nC\tC.1\t12\t3\nD\tD.1\t13\t4\nE\tE.1\t14\t5\n",
    )?;
    fs::write(a.join("taxonomy/nucl_wgs.accession2taxid"), "")?;
    fs::write(
        a.join("bacteria.fna"),
        format!(">A.1\n{}\n>B.1\n{}\n", "A".repeat(70), "C".repeat(70)),
    )?;
    fs::write(
        a.join("viral.fna"),
        format!(">C.1\n{}\n", "ACGTA".repeat(14)),
    )?;
    fs::write(
        a.join("fungi.fna"),
        format!(">D.1\n{}\n>E.1\n{}\n", "AC".repeat(35), "AT".repeat(35)),
    )?;
    fs::write(a.join("new.txt"), "10\n")?;
    run(
        &a,
        &[
            "prep",
            "--db",
            ".",
            "--custom",
            "bacteria.fna,viral.fna,fungi.fna",
            "--domain",
            "--no-mask",
            "-t",
            "new.txt",
            "-j",
            "2",
        ],
        true,
    );
    let domains = tdkc::custom::load_domains(&a)?;
    let id = |label: &str| {
        domains
            .iter()
            .find(|e| e.label == label)
            .unwrap()
            .identity
            .as_str()
    };
    let (bac, vir, fun) = (id("bacteria"), id("viral"), id("fungi"));
    assert!(a.join("genome/reference_manifest.tsv").is_file());
    assert!(build(&a).contains("3 require construction"));
    // No fallback lookup should be necessary for either custom partition.
    fs::remove_file(a.join("taxonomy/nucl_gb.accession2taxid"))?;
    fs::remove_file(a.join("taxonomy/nucl_wgs.accession2taxid"))?;
    move_refs(&a, &b, "11\n");
    assert!(fs::read_to_string(b.join("target.fasta"))?.starts_with(">B.1"));
    let log = build(&b);
    assert!(log.contains("2 filters reused"), "{log}");
    assert_ne!(inode(&a, bac), inode(&b, bac));
    assert_eq!(inode(&a, vir), inode(&b, vir));
    assert_eq!(inode(&a, fun), inode(&b, fun));
    move_refs(&b, &c, "13\n11\n");
    assert!(build(&c).contains("2 filters reused"));
    assert_eq!(inode(&b, bac), inode(&c, bac));
    assert_ne!(inode(&b, fun), inode(&c, fun));
    for db in [&a, &b, &c] {
        assert_eq!(load(db).bg_filters().len(), 3);
    }
    // The same record moved from target to background, and vice versa.
    assert_eq!(load(&a).query_one(&[b'A'; 70]), vec![10; 36]);
    assert_eq!(load(&b).query_one(&[b'A'; 70]), vec![2; 36]);
    assert_eq!(load(&b).query_one(&[b'C'; 70]), vec![11; 36]);
    fs::remove_dir_all(&b)?;
    move_refs(&c, &d, "10\n");
    let log = build(&d);
    assert!(
        log.contains("3 filters reused") && !log.contains("Pass A"),
        "{log}"
    );
    let verified = run(&d, &["build-domain", "-d", ".", "--verify-cache"], true);
    assert!(verified.contains("3 filters reused"), "{verified}");
    for domain in &domains {
        assert_eq!(inode(&a, &domain.identity), inode(&d, &domain.identity));
    }
    for db in [&a, &c, &d] {
        assert_eq!(load(db).bg_filters().len(), 3);
    }
    let changed = run(
        &d,
        &["build-domain", "-d", ".", "--bacteria", "--fpr", "0.01"],
        true,
    );
    assert!(changed.contains("1 require construction"));
    assert_ne!(inode(&a, bac), inode(&d, bac));
    let path = d.join(format!("db.{bac}.bloom"));
    let good = fs::read(&path)?;
    let mut bad = good.clone();
    bad[8] ^= 1;
    assert!(path.metadata()?.permissions().readonly());
    let key = fs::read_to_string(d.join("db.bloom_manifest.tsv"))?
        .lines()
        .find_map(|line| line.strip_prefix(&format!("{bac}\t")))
        .unwrap()
        .to_owned();
    let cache_path = d.join(format!("genome/bloom_cache/{bac}/{key}.bloom"));
    fs::remove_file(&cache_path)?;
    fs::write(&cache_path, bad)?;
    let repaired_inode = inode(&d, bac);
    let log = run(
        &d,
        &["build-domain", "-d", ".", "--bacteria", "--fpr", "0.01"],
        true,
    );
    assert!(log.contains("Rejected corrupt"));
    assert_ne!(inode(&d, bac), repaired_inode);
    assert_eq!(fs::read(&path)?, good);
    assert!(run(&d, &["build-domain", "-d", "."], true).contains("3 filters reused"));
    assert_eq!(inode(&a, bac), inode(&d, bac));
    assert!(run(
        &d,
        &["prep", "--refresh", "-d", ".", "-t", "new.txt"],
        false
    )
    .contains("Compiled database"));

    let registry = fs::read(d.join("genome/domains.tsv"))?;
    let rejected = run(
        &d,
        &[
            "prep",
            "-d",
            ".",
            "--custom",
            "unused.fna",
            "-t",
            "new.txt",
            "--no-mask",
        ],
        false,
    );
    assert!(rejected.contains("Compiled database"), "{rejected}");
    assert_eq!(registry, fs::read(d.join("genome/domains.tsv"))?);

    // Force an independent cold construction and compare outputs and calls.
    fs::rename(d.join("genome/bloom_cache"), root.0.join("historical"))?;
    let cold = run(&d, &["build-domain", "-d", ".", "-j", "1"], true);
    assert!(cold.contains("3 require construction"));
    for domain in &domains {
        let filename = format!("db.{}.bloom", domain.identity);
        assert_eq!(fs::read(a.join(&filename))?, fs::read(d.join(&filename))?);
        assert_ne!(inode(&a, &domain.identity), inode(&d, &domain.identity));
    }
    let reads = [
        "A".repeat(70),
        "C".repeat(70),
        "ACGTA".repeat(14),
        "AT".repeat(35),
    ];
    assert_eq!(load(&a).query_batch(&reads), load(&d).query_batch(&reads));
    run(&d, &["build", "-d", ".", "-k", "36"], true);
    let mut cfg = EngineConfig::new(d.to_str().unwrap());
    cfg.background = true;
    assert!(Engine::load(&cfg).is_err());
    run(&d, &["build-domain", "-d", ".", "--bacteria"], true);
    assert_eq!(load(&d).bg_filters().len(), 1);
    assert!(run(&d, &["build-domain", "-d", "."], true).contains("2 require construction"));
    // A comparison sequence changed, so all three outputs must be reconsidered.
    fs::write(
        d.join(format!("genome/_domain.{vir}.fna")),
        format!(">C.1\n{}\n", "TGCAA".repeat(14)),
    )?;
    assert!(run(&d, &["build-domain", "-d", "."], true).contains("3 require construction"));
    let e = root.0.join("db5");
    fs::create_dir(&e)?;
    for folder in ["taxonomy", "genome"] {
        fs::rename(d.join(folder), e.join(folder))?;
    }
    fs::remove_file(e.join(format!("genome/_target.{bac}.fna")))?;
    fs::write(e.join("new.txt"), "11\n")?;
    assert!(run(
        &e,
        &["prep", "--refresh", "-d", ".", "-t", "new.txt"],
        false
    )
    .contains("Missing custom partition"));
    Ok(())
}

#[test]
fn downloaded_references_and_failure_safety() -> anyhow::Result<()> {
    let fixture = Fixture::new("offline");
    let db = &fixture.0;
    let refresh = ["prep", "--refresh", "-d", ".", "-t", "new.txt"];
    assert!(run(db, &["prep", "--refresh", "-t", "new.txt"], false).contains("--db"));
    run(
        db,
        &[
            "prep",
            "--refresh",
            "-t",
            "new.txt",
            "-d",
            ".",
            "--custom",
            "x",
        ],
        false,
    );
    run(db, &refresh, false);
    fs::create_dir(db.join("genome"))?;
    fs::create_dir(db.join("taxonomy"))?;
    fs::write(
        db.join("taxonomy/nodes.dmp"),
        "1\t|\t1\n2\t|\t1\n10\t|\t2\n11\t|\t2\n12\t|\t2\n",
    )?;
    fs::write(db.join("taxonomy/names.dmp"), "")?;
    fs::write(db.join("new.txt"), "11\n")?;
    fs::write(db.join("target.fasta"), "old")?;
    let reference = format!(">A.1\n{}\n>B.1\n{}\n", "A".repeat(70), "C".repeat(70));
    fs::write(db.join("genome/bacteria.fna"), &reference)?;
    fs::write(db.join("genome/_target.bacteria.fna"), ">OLD\nACGT\n")?;
    fs::write(db.join("genome/.bacteria.done"), "")?;
    fs::write(db.join("genome/_prelim.bacteria.txt"), "A.1\t99\n")?;
    assert!(run(db, &refresh, false).contains("unmapped"));
    assert_eq!(fs::read_to_string(db.join("target.fasta"))?, "old");
    let accessions = db.join("taxonomy/nucl_gb.accession2taxid");
    fs::write(&accessions, "B\tB.1\t11\t2\n")?;
    fs::write(db.join("new.txt"), "99\n")?;
    assert!(run(db, &refresh, false).contains("Target taxid 99"));
    fs::write(db.join("new.txt"), "12\n")?;
    assert!(run(db, &refresh, false).contains("No target records"));
    // Even after a failed selection the retry can reuse the accession lookup.
    fs::remove_file(accessions)?;
    fs::write(db.join("new.txt"), "11\n")?;
    fs::write(db.join(".refresh-incomplete"), "")?;
    assert!(run(db, &["build", "-d", "."], false).contains("Interrupted"));
    assert!(run(db, &refresh, true).contains("unknown taxids"));
    assert_eq!(fs::read_to_string(db.join("targets.txt"))?, "11\n");
    assert!(fs::read_to_string(db.join("prelim_map.txt"))?.contains("B.1\t11\n"));
    assert_eq!(
        fs::read_to_string(db.join("target.fasta"))?,
        format!(">B.1\n{}\n", "C".repeat(70))
    );
    assert_eq!(
        fs::read_to_string(db.join("genome/bacteria.fna"))?,
        reference
    );
    // Subsequent refreshes should reuse the resolved mapping.
    fs::write(db.join("new.txt"), "11\n12\n")?;
    run(db, &refresh, true);
    let first = fs::read_to_string(db.join("genome/reference_manifest.tsv"))?;
    fs::write(db.join("new.txt"), "12\n11\n")?;
    run(db, &refresh, true);
    let second = fs::read_to_string(db.join("genome/reference_manifest.tsv"))?;
    assert_eq!(first.lines().nth(1), second.lines().nth(1));
    fs::write(db.join("new.txt"), "12\n")?;
    assert!(run(db, &refresh, false).contains("No target records"));
    assert_eq!(fs::read_to_string(db.join("targets.txt"))?, "12\n11\n");
    assert!(second.starts_with("pending\t"));
    build(db);
    let ready = fs::read_to_string(db.join("genome/reference_manifest.tsv"))?;
    assert!(ready.starts_with("target\t"));
    assert!(run(db, &["build-domain", "-d", "."], true).contains("1 filters reused"));
    let engine = load(db);
    let filter = &engine.bg_filters()[0].0;
    assert!(filter.contains(0));
    assert!(!filter.contains(
        0x1555555555555555
            & tdkc::minimizer::create_spaced_seed_mask(tdkc::minimizer::SPACED_PATTERN)
    ));
    Ok(())
}
