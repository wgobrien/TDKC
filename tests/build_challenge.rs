use std::{fs, process::Command};

#[test]
fn challenge_is_opt_in_and_checks_all_prepared_fastas() -> anyhow::Result<()> {
    let db = std::env::temp_dir().join(format!("tdkc-challenge-{}", std::process::id()));
    fs::create_dir(&db)?;
    let genome = db.join("genome");
    fs::create_dir(&genome)?;
    fs::create_dir(db.join("taxonomy"))?;
    fs::write(db.join("taxonomy/nodes.dmp"), "1\t|\t1\t|\n10\t|\t1\t|\n")?;
    fs::write(
        db.join("taxonomy/names.dmp"),
        "10\t|\tTest\t|\t\t|\tscientific name\t|\n",
    )?;
    fs::write(db.join("targets.txt"), "10\n")?;
    fs::write(db.join("prelim_map.txt"), "A\t10\nB\t10\nC\t10\nD\t10\n")?;

    // One 35-base window per target. C and D share the only target-exclusive window.
    let a = "A".repeat(35);
    let b = "C".repeat(35);
    let c = "ACGTA".repeat(7);
    let targets = format!(">A\n{a}\n>B\n{b}\n>C\n{c}\n>D\n{c}\n");
    fs::write(db.join("target.fasta"), &targets)?;
    fs::write(genome.join("_target.sample.fna"), &targets)?;
    fs::write(genome.join("sample.fna"), format!(">C\n{c}\n>OTHER\n{a}\n"))?;
    fs::write(genome.join("_domain.custom.fna"), format!(">CUSTOM\n{b}\n"))?;
    fs::write(genome.join("_target.empty.fna"), "")?;

    for (args, expected, fp_width) in [
        (vec![], 3, 2),
        (vec!["--challenge"], 1, 2),
        (vec!["--fingerprint", "32"], 3, 4),
        (vec!["--challenge", "--fingerprint", "32"], 1, 4),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_tdkc"))
            .args(["build", "-a", "-j", "1", "--db"])
            .arg(&db)
            .args(&args)
            .output()?;
        let log = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{log}");
        assert_eq!(log.contains("Challenging minimizers"), args.contains(&"--challenge"));
        let meta = tdkc::database::read_meta(&db.join("db").to_string_lossy())?;
        assert_eq!(meta.num_minimizers, expected, "{log}");
        assert_eq!(fs::metadata(db.join("db.fp"))?.len(), expected as u64 * fp_width);

        let query = Command::new(env!("CARGO_BIN_EXE_tdkc"))
            .current_dir(&db)
            .args([
                "query",
                "-d",
                ".",
                "-1",
                "target.fasta",
                "-a",
                "-g",
                "1",
                "-o",
                "test",
            ])
            .output()?;
        assert!(
            query.status.success(),
            "{}",
            String::from_utf8_lossy(&query.stderr)
        );
        let reads = fs::read_to_string(db.join("test.output"))?;
        assert_eq!(reads.matches("10-{C,D}:1").count(), 2, "{reads}");
    }

    fs::remove_dir_all(db)?;
    Ok(())
}
