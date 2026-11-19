<div align="center">

<img src="./tdkc_logo.png" width="500" alt="TDKC Logo"/>

# TDKC

### Target Distilled K-mer Classifier: Ultrafast and Memory-Efficient Metagenomic Sequence Classification for Target Pathogen Diagnostics

[![Build](https://github.com/543090lee/TDKC/actions/workflows/rust.yml/badge.svg)](https://github.com/543090lee/TDKC/actions/workflows/rust.yml)
[![Tests](https://github.com/543090lee/TDKC/actions/workflows/query-tests.yml/badge.svg)](https://github.com/543090lee/TDKC/actions/workflows/query-tests.yml)
[![Release](https://github.com/543090lee/TDKC/actions/workflows/release.yml/badge.svg)](https://github.com/543090lee/TDKC/actions/workflows/release.yml)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](https://opensource.org/licenses/MIT)
[![Rust](https://img.shields.io/badge/built%20with-Rust-orange?logo=rust)](https://www.rust-lang.org/)
[![Paper](https://img.shields.io/badge/paper-preprint-purple)](https://www.biorxiv.org/content/10.64898/2026.06.05.730319v1)
[![version](https://img.shields.io/github/v/release/543090lee/TDKC?style=flat-square&labelColor=21262d&color=30363d)](https://github.com/543090lee/TDKC/releases/latest)

[![Bioconda downloads](https://img.shields.io/conda/dn/bioconda/tdkc)](https://anaconda.org/bioconda/tdkc) [![Install with Bioconda](https://img.shields.io/badge/install%20with-bioconda-brightgreen.svg?style=flat)](https://bioconda.github.io/recipes/tdkc/README.html)

[Paper](https://www.biorxiv.org/content/10.64898/2026.06.05.730319v1) · [Getting Started](#quick-start) · [Citation](#citation)


</div>

> [TIP]
> **Just want to run TDKC?** A prebuilt, target-distilled index is available on Zenodo. See [Prebuilt Database](#prebuilt-database).

---
## Installation

### Bioconda

Install TDKC in a new environment:

```bash
mamba create -n tdkc -c conda-forge -c bioconda tdkc
mamba activate tdkc
```

### From source

To build the latest code from this repository:

```bash
git clone https://github.com/543090lee/TDKC.git
cd TDKC
mamba env create -f environment.yml
mamba activate tdkc
cargo install --path .
```

This installs the tdkc binary to `~/.cargo/bin` (on your `PATH`)

---

## Quick Start

TDKC has three main steps: `prep` → `build` → `query`.

### 1. Prep

Download reference sequences from NCBI via HTTPS concurrently (no FTP or rsync), filter to your target taxa, and produce a local accession2taxid map. The output directory is the database, and every later command points at it.

```bash
tdkc prep \
  --domains bacteria,viral,human,archaea,plasmid \
  -t data/targets.txt \
  --db tdkc_db/
```

> **Tip:** When making your own target list, it's recommended to put genus-level target taxIDs along with species-level. Many k-mers get pushed up due to conserved regions.

**Adding a user-supplied FASTA (GenBank / WGS)**

Use `--custom` to process a local FASTA or a comma-separated list of FASTAs without downloading RefSeq or UniVec sequences. TDKC reads plain FASTA and streams gzip (`.gz`) and Zstandard (`.zst`) inputs directly. If the database has no `taxonomy/` directory, TDKC downloads the taxonomy and accession maps once. An existing taxonomy directory is used offline.

```bash
tdkc prep \
  -t data/targets.txt \
  --db tdkc_db/ \
  --custom /data/my_genbank_sequences.fasta
```

Custom files are identified from the sanitized input basename plus a short SHA-256. Headers must use an NCBI accession (including its version when available) as the first whitespace-delimited token. TDKC resolves those accessions through the GenBank and WGS accession maps and stages only target-subtree records as `genome/_target.my_genbank_sequences_a1b2c3d4e5f6.fna`. Unmapped records are reported and ignored. Repeating `prep` adds more hashed FASTAs to the same database.

Pass `--domain` to retain mapped non-target records from each FASTA in a separate shard such as `genome/_domain.my_genbank_sequences_a1b2c3d4e5f6.fna` and register each shard for `build-domain`. This also makes those records available to `tdkc build --challenge`. Without `--domain`, every FASTA still contributes its mapped target records, and non-target records are discarded. TDKC infers each reporting taxid from the filename. If a reporting taxid needs an explicit override, add that FASTA in a single-file command with `--domain-taxid`.

Custom entries prepared by earlier TDKC versions keep their existing full-FASTA layout. Re-add or rebuild those entries to opt into partitioning.

```bash
tdkc prep -t data/targets.txt --db tdkc_db/ \
  --custom /data/human.fna,/data/fungi.fna.gz,/data/bacteria.fna.zst --domain

tdkc prep -t data/targets.txt --db tdkc_db/ \
  --custom /data/wastewater.fna --domain --domain-taxid 12345
```

| Flag | Default | Description |
|------|---------|-------------|
| `--domains` | `bacteria,viral,archaea,human,plasmid` | Comma-separated RefSeq domains to download. Valid values: `bacteria`, `viral`, `archaea`, `human`, `fungi`, `invertebrate`, `plant`, `plasmid`, `protozoa`. UniVec_Core is always included automatically. |
| `-t` / `--targets` | — | Path to targets file (one NCBI taxid per line, any rank). A copy is saved into the db dir as `targets.txt`. |
| `-d` / `--db` | `tdkc_db` | Database output directory. This becomes the input for every subsequent command. |
| `--custom` | — | Process one or more comma-separated local FASTAs without downloading sequence datasets. |
| `--domain` | off | Retain each custom FASTA's mapped non-target records for its own query-time domain Bloom filter. |
| `--domain-taxid` | inferred | Override the reporting taxid when adding a single custom FASTA. |
| `--concurrent-downloads` | `6` | Number of genome files being streamed from NCBI in parallel. I don't recommend going over 6, NCBI server might complain... |
| `-j` / `--threads` | all cores | CPU workers used to scan accession-to-taxid tables. |
| `--in-flight-chunks` | `2` | Number of dust-masking jobs to run in parallel. Increase this separately from `-j` when memory allows. |
| `--no-mask` | - | Skips dust-masking |
| `--taxutils` | off | Use the `taxutils` crate (`TAXUTILS_GLOBALS=<db>/taxonomy`, `low_memory=false`, `wgs=true`) for indexed SQLite accession-to-taxid lookups instead of scanning uncompressed flat files. |



### Reuse an existing genome collection offline

To change targets, move the complete `genome/` and `taxonomy/` directories from a database built with this version into a fresh directory on the same filesystem. Keep the old database root and its `db.*` files in place. Run these commands after the previous build finishes.

```bash
mkdir db2
mv db1/genome db1/taxonomy db2/
tdkc prep --refresh --db db2 --targets targets2.txt
tdkc build --db db2 -j 32
tdkc build-domain --db db2 -j 32
```

Both databases can now run `query -b` and `serve -b`. To create a third database, move the two directories from `db2` to `db3` and repeat. Only the newest directory has the inputs needed for another refresh. Older releases without the root-level domain registry snapshot may still need `genome/domains.tsv` to query custom domains.

- `--refresh` requires explicit `--db` and `--targets` arguments. It cannot be combined with `--domains`, `--custom`, `--domain`, or `--domain-taxid`. A compiled index or installed filter in the destination blocks refresh.
- Refresh scans the retained FASTA files once and remembers record positions in memory. It uses the original `_prelim.*.txt` mappings and checks local accession tables for missing entries. It then copies only selected records, preserving masking. Refresh stays offline.
- Reference TaxIDs missing from the local tree stay in the background with a warning. Requested target TaxIDs must exist in the tree and are checked before the genome scan.
- Refresh saves successful accession lookups in `genome/resolved_accessions.tsv` before rechecking references, so a retry can reuse them even after a failed run.
- Refresh reuses existing sequence hashes for unchanged files. The next `build-domain` computes any missing hashes before checking the Bloom filter cache.
- Downloaded FASTAs already include their targets. For custom inputs prepared with `--domain`, keep both the `_domain.*.fna` and any `_target.*.fna` partitions. Without `--domain`, only the original targets were retained. Refresh cannot recover discarded records.
- Refresh replaces `targets.txt`, `target.fasta`, `prelim_map.txt` and the preparation metadata. Old completion markers and downloaded target shards do not control the selection. If publication is interrupted, rerun the same refresh before building.

### 2. Build

By default, `tdkc build` indexes target minimizers without scanning background FASTAs or removing shared minimizers.

```bash
tdkc build --db tdkc_db/ -j 32
```

To remove target minimizers shared with non-target records, pass `--challenge`. This scans every `genome/*.fna` file, including custom domain shards, and skips records with target accessions.

```bash
tdkc build --db tdkc_db/ -j 32 --challenge
```

Add `-a` to enable per-minimizer accession tracking (TDKC-A mode).

You can find an example `targets.txt` in the `data/` directory of this repo. The target taxa list covers the most common human respiratory and enteric viruses — feel free to use it as-is or as a starting point.

| Flag | Default | Description |
|------|---------|-------------|
| `-d` / `--db` | — | Database directory (output of `prep`) |
| `-j` | all cores | Threads |
| `-k` | `35` | Window size k |
| `-l` | `31` | Minimizer length l |
| `-a` | off | Enable accession tracking |
| `--challenge` | off | Remove target minimizers found in non-target records across all prepared genome FASTAs. |
| `--fingerprint` | `16` | Fingerprint bits per minimizer (`16` or `32`). Recommend 32 if classification is run on a surveillance scale |

---

### 3. Query

#### Default Classification

Query a single sample:

```bash
tdkc query \
  --db tdkc_db/ \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -j 32 \
  -o results/sample
```

Or query an entire directory of FASTQ files at once:

```bash
tdkc query \
  --db tdkc_db/ \
  -i /data/fastq_dir/ \
  -j 32 \
  -o results/
```

TDKC detects reads in the directory and processes samples sequentially. It keeps chunk suffixes when pairing files, so `sample_R1_001.fastq` and `sample_R2_001.fastq` produce `sample_001` under `-o`. Duplicate inputs for the same mate, R2 files without R1, unequal mate counts and empty sequences produce errors.

Outputs: `results/sample.output` (per-read) and `results/sample.report`.

#### Interleaved Paired Reads

Use `--interleaved` when adjacent FASTQ records are the two mates of a pair:

```bash
tdkc query --db tdkc_db/ -1 sample.fastq.gz --interleaved -j 32 -o results/sample

# Each FASTQ in the directory is an independent interleaved sample.
tdkc query --db tdkc_db/ -i /data/fastq_dir/ --interleaved -j 32 -o results/
```

Directory samples are processed alphabetically. Output names retain the full filename
except `.fastq`, `.fq`, and optional `.gz`; `_R1` and `_R2` files remain separate samples.
Duplicate sample names are rejected. Without `--interleaved`, existing directory
mate detection applies.

Pairs must have matching read identifiers, either identical (such as
`SRR24948974.135`) or ending in `/1` and `/2`. Illumina mate labels after whitespace
are also checked when present. Mismatched IDs, incorrect mate labels, malformed or
empty records, and missing mates cause an error. Each pair produces one output
record and contributes once to report counts. `--interleaved` cannot be used with `-2`.

#### Subtype Classification

If you would like to also classify which specific subtype/strain the sample has,  make sure you built the database with accession tracking (-a).

Query with `-a`, `-c` flags:

```bash
tdkc query \
  --db tdkc_db/ \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -j 32 \
  -o results/sample \
  -a -c
```

Using these flags provides detailed strain-level information:
* `-a`: Includes the per k-mer set of accession hits in .output file
* `-c`: Generate `results/sample.strain.txt` summary file that includes the per-accession total and unique hit counts for the entire sample

`-c` requires `-a`. If you only want the strain summary and not the (potentially very large) per-read .output file, add `--no-output`: `tdkc query ... -a -c --no-output` writes only `.report` and `.strain.txt`. `-a --no-output` without `-c` is rejected, since nothing would be left to write the accession hits to.


| Flag | Default | Description |
|------|---------|-------------|
| `-d` / `--db` | — | Database directory |
| `-1` | — | R1 FASTQ (required unless `-i` is used) |
| `-2` | — | R2 FASTQ (optional, for paired-end) |
| `--interleaved` | off | Read adjacent paired mates from each `-1` or `-i` FASTQ; conflicts with `-2` |
| `-i` | — | Input directory of FASTQ files (alternative to `-1`/`-2`) |
| `-g` | `2` | Min distinct minimizer hit groups |
| `-a` | off | Output per k-mer accession hits |
| `-b` | off | Enable domain-level detection (requires built bloom filters) |
| `-p` | `1` | Penalty applied to domain hit group prevent FP read classifications |
| `-f` | off | Enable multithreaded gzip decompression. Recommended for short-read (50-100bp) |
| `-z` / `--gzip-output` | off | Compress per-read output to `.output.gz`; conflicts with `--no-output` |
| `-c` | off | Output per-accession total and unique hit counts to .strain.txt |
| `--no-output` | off | skip the per-read .output file (with `-a` this requires `-c`) |



---

### (Optional) Build Domain Bloom Filters

Domain bloom filters are driven by `<db>/genome/domains.tsv`. `prep` registers every downloaded domain and the disjoint non-target shard of every custom FASTA passed with `--domain`. With no selection flags, `build-domain` builds every registered entry; built-in flags such as `--bacteria` filter registry entries by label, including hashed custom files with that label.

Each comparison group includes its complete retained references. Final filters exclude current target records and retain only minimizers exclusive to their reporting group. Changing bacterial targets alone can therefore reuse the viral filter. Changing bacterial reference sequences can also affect the viral filter.

#### Filter reuse and storage

`build-domain` automatically checks `genome/bloom_cache/` before constructing filters. The cache key includes the domain identity, reporting taxid, reference and excluded target fingerprints, comparison groups, scanner settings, FPR and algorithm version. If all requested filters match, all four construction passes are skipped. A partial rebuild can still read other references to compute comparisons.

On Unix, TDKC reuses a read-only filter without rereading its contents when its device, inode, size and change time match the cache record. A size mismatch causes a rebuild. Other metadata changes trigger a SHA-256 check before linking. Use `--verify-cache` to check the contents of every requested cache hit, including files whose metadata is unchanged.

After a partial rebuild, `query -b` and `serve -b` use only filters listed as compatible in the database manifest. Older databases without a manifest still use file discovery.

**Upgrading existing databases** — The scanner now skips every window containing a base outside A, C, G and T, including masked bases such as N. With the original references available, rerun `build` with your original options and then `build-domain` to update both indexes. Background queries reject manifests that lack scanner settings or disagree with the index.

The cache retains historical versions. `genome/bloom_cache/manifest.tsv` lists the versions, and `db.bloom_manifest.tsv` records the filters installed in this database. The root-level `domains.tsv` preserves query-time labels and taxids after the move. To confirm sharing, compare inode numbers on the same filesystem.

```bash
ls -li db1/db.*.bloom db2/db.*.bloom
```

Hard links require filesystem support. Keep the databases and cache on one filesystem to preserve sharing across moves. Treat the linked filters as immutable. Editing any link in place changes every database sharing that file. TDKC replaces links atomically when it installs a new version. Deleting a database root leaves other links intact.

```bash
# Build all available domains
tdkc build-domain --db tdkc_db/ -j 32

# Or pick specific domains
tdkc build-domain \
  --db tdkc_db/ \
  --bacteria \
  --viral \
  --archaea \
  -j 32
```

Activate at query time with `-b` to classify against broad domains too.

| Flag | Default | Description |
|------|---------|-------------|
| `-d` / `--db` | — | Database directory |
| `-p` | `0.0001` | Bloom filter false positive rate (e.g. `0.001` for 0.1%) |
| `--verify-cache` | off | Recompute SHA-256 before reusing each requested cached filter |
| `-j` | all cores | Threads |
| `--bacteria` / `--archaea` / `--viral` / `--fungi` | off | Select domains you want to include only. If none are passed, all available are built. |

> **Note:** Lower FPR values produce more accurate domain classification but require more memory. The default 0.01% FPR is recommended for most use cases — raising it significantly (e.g. above 0.1%) may introduce spurious hits...

---

### Inspect TDKC Database

Inspect pre-built TDKC database to analyze k-mer compositions of targets

```bash
tdkc inspect --db tdkc_db/ 
```

This will output inspect.txt with number of minimizers each taxID has and its ratio.

---

## Resident Database Server (`serve`)

`tdkc query` reloads the database on every invocation. `tdkc serve` loads it **once**, keeps it
resident in memory, and answers many sequence batches with low latency — useful for interactive
or high-throughput querying where the load cost would otherwise dominate.

```bash
# Unix socket (accepts many concurrent clients)
tdkc serve --db tdkc_db/ -j 32 --socket /tmp/tdkc.sock

# Or a single session over stdin/stdout
tdkc serve --db tdkc_db/ -j 32 --stdio
```

It accepts `-a` (return accession classes instead of taxids; requires a database built with
`-a`) and `-b` (background domain filters). On startup it prints the database load time and
then a `READY <target>` line on stderr.

Each connection is handled on its own thread and shares one `Arc<Engine>`, so the database is
never copied. Batches are dispatched across a single shared rayon pool, meaning both one large
batch and many concurrent small batches keep all `-j` threads busy.

Connections reuse flat request and response buffers. Classification uses coarse parallel
chunks with reusable scratch space, and responses are written in bulk. Without `-a`, every
k-mer taxid is preserved in sequence order and the wire format is unchanged.

### Wire format

All integers are little-endian `u32`. A connection may send many requests back to back.

```text
Request:   n_seqs, then n_seqs * ( len, len bytes of sequence )
Response:  n_seqs, then n_seqs * ( n_kmers, n_kmers * taxid )
Error:     0xFFFFFFFF, then msg_len, msg_len bytes of UTF-8
```

Responses are index-aligned with the request. Each sequence yields one taxid **per k-mer, in
sequence order**: `0` for a miss, the resolved taxid for a database hit, and the domain taxid for
a background bloom-filter hit. Sequences shorter than `k` yield zero k-mers. Callers get this raw
per-k-mer signal and can apply their own LCA or scoring logic.

The format is binary rather than JSON so a client can decode a response body with a single
`numpy.frombuffer`:

```python
import socket, struct, numpy as np

def query(sock_path, seqs):
    s = socket.socket(socket.AF_UNIX, socket.SOCK_STREAM)
    s.connect(sock_path)
    f = s.makefile("rwb")
    f.write(struct.pack("<I", len(seqs)))
    for q in seqs:
        f.write(struct.pack("<I", len(q)) + q.encode())
    f.flush()

    (n,) = struct.unpack("<I", f.read(4))
    out = []
    for _ in range(n):
        (k,) = struct.unpack("<I", f.read(4))
        out.append(np.frombuffer(f.read(4 * k), dtype="<u4"))
    return out

print(query("/tmp/tdkc.sock", ["TAGTGTGTGCCACTTGTGAACAGATTGCTGATTCACAGCATCGGTCTCAC"]))
```

With `tdkc serve --db tdkc_db/ -a --socket /tmp/tdkc.sock`, sequence requests stay the same,
but the response contains accession classes rather than per-k-mer taxids:

```text
Response: n_seqs, n_seqs * ( n_kmers, n_classes,
                           n_classes * ( class_id, hit_kmers ) )
```

Each sequence lists its distinct nonempty classes in ascending `class_id` order, with the
number of k-mers hitting each class. K-mers without a class still count in `n_kmers`.
Empty sequences and sequences shorter than `k` return `n_kmers=0, n_classes=0`.
Sequences remain in request order. Accessions are tracked per **minimizer**, so these are
candidate accessions, not confirmation that an accession contains the exact full k-mer.
Class IDs are valid only for the database that issued them and may change after rebuilding.

Fetch the class table once per database by sending `0xFFFF_FFFE` as the request's `n_seqs`,
with no request body. All counts, lengths and IDs below are little-endian `u32`:

```text
Response: n_accessions, n_accessions * ( name_len, name bytes ),
          n_classes, n_classes * ( n_ids, n_ids * accession_id )
```

Names are UTF-8 without terminators. Accession IDs and class IDs are zero-based positions
in their respective tables; class 0 is empty. Resolve a read's class IDs through the class
table, then map accession IDs to names and take their union to obtain its candidate set.
No accession sets are decoded per read on the server. Without `-a`, a class-table request
returns the error frame described above; the connection remains usable.

### Embedding in Rust

TDKC also builds as a library. `tdkc::engine::Engine` is the same resident core `serve` uses:

```rust
use tdkc::engine::{Engine, EngineConfig};

let engine = Engine::load(&EngineConfig::new("tdkc_db"))?;   // pay the load once
let hits = engine.query_batch(&[b"ACGT...".to_vec()]);       // Vec<Vec<u32>>, one taxid per k-mer
```

`Engine` is `Sync` and holds no per-request state, so an `Arc<Engine>` can be shared freely.

---


## Prebuilt Database
  
**https://doi.org/10.5281/zenodo.21343246** &nbsp;·&nbsp; CC-BY-4.0
 
```bash
wget "https://zenodo.org/records/21343246/files/tdkc_db_v1.0.0.tar.gz"
tar xzf tdkc_db_v1.0.0.tar.gz
 
# Verify integrity
cd tdkc_db && sha256sum -c checksums.sha256 && cd ..
 
# Classify
tdkc query \
  --db tdkc_db/ \
  -1 sample_R1.fastq.gz \
  -2 sample_R2.fastq.gz \
  -j 32 \
  -o results
```

> **Coming soon:** We are planning to build a dedicated platform serving periodically updated TDKC databases

---

## Citation

```bibtex
@article{lee2026tdkc,
  title   = {TDKC: Ultrafast and Memory-Efficient Sequence Classification
             for Target Pathogen Diagnostics},
  author  = {Lee, Seungmo and Eskin, Eleazar},
  year    = {2026},
  url     = {https://github.com/543090lee/TDKC}
}
```

---

## License

MIT © Seungmo Lee
