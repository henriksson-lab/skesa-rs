# skesa-rs

Pure Rust port of NCBI's [SKESA](https://github.com/ncbi/SKESA) (Strategic K-mer Extension for Scrupulous Assemblies) — a de-novo sequence read assembler for microbial genomes.

Based on SKESA v2.4.0 / SAUTE v1.3.0 (commit [`27caba2`](https://github.com/ncbi/SKESA/commit/27caba2ed075c7f44dd5bd4a24332c23b5b2bdaa), 2024-10-11)

* 2026-12-13: 0.4.0 adds the `gfa-connector` CLI and library API. Fixed automatic maximum k-mer selection and paired-read graph filtering. The Shovill fixture now produces a byte-identical draft FASTA and GFA to upstream SKESA.
* 2026-08-16: New Rust API, exposing less of the internals (let me know if you need more access). Rust crate version bumped
* 2026-08-16: Performance and parity now back
* 2026-08-14: SAUTE parity but more testing needed. Changing data structures to be closer to original, improving performance
* 2026-08-13: Initial SAUTE translation
* 2026-08-11: Larger audit performed
* 2026-08-11: CI added
* 2026-05-23: New audit, speed and RSS now on par
* 2026-05-02: Exposed internals better for library use
* 2026-04-27: This crate has only passed a bare minimum of testing. Current local `--cores 4` SKESA benchmarks are roughly on par with the original. Use at your own risk

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Missing Features

- SRA input is not supported in the Rust port; `--sra_run` / `--sra-run` are rejected with a clear error.


## Building

```bash
# Library only (default; no clap dependency)
cargo build --release

# Library + CLI
cargo build --release --features cli

# Native CPU optimizations (recommended for benchmarking)
RUSTFLAGS="-C target-cpu=native" cargo build --release --features cli
```

## Usage

### K-mer counting

```bash
skesa-rs kmercounter --reads input.fasta --kmer 21 --text-out kmers.txt --hist histogram.txt
```

### Assembly

```bash
# Basic assembly
skesa-rs skesa --reads input.fasta --contigs-out contigs.fasta

# With options
skesa-rs skesa --reads input.fasta --cores 4 --kmer 21 --min-contig 200 --contigs-out contigs.fasta

# GFA output
skesa-rs skesa --reads input.fasta --contigs-out contigs.fasta --gfa-out graph.gfa
```

### Contig connection

```bash
skesa-rs gfa-connector --contigs contigs.fasta --reads reads.fastq \
    --gfa connected.gfa --csv colors.csv
```

Omit `--gfa` to write the graph to standard output. Use `--dbg` to load a
saved SKESA hash graph. With `--kmer`, `--no-filter-by-reads`, and
`--no-filter-by-pairs`, the saved graph can be used without read files.
Library callers can pass packed reads from `api::ReadSet` and an in-memory
contig FASTA to `gfa::connector::connect_contigs_from_reads`.

On the Shovill 1.4.3 fixture, the connector produced the same 34 segments and
40 links as upstream C++ with the default read and paired-read filters enabled.
The GFA was byte-identical.

### Library usage

Use `api::Assembler` for the full SKESA-style iterative assembly pipeline. Reads
can come from your own parser or data source; `ReadSet` just accumulates them in
the paired/unpaired holder shape expected by the assembler.

```rust
use skesa_rs::api::{Assembler, ReadSet};

let mut reads = ReadSet::new();
reads.add_pair("ACGTACGTACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCATGCATGCA");
reads.add_single("ACGTACGTACGTACGTACGTACGTACGT");

let result = Assembler::new()
    .min_kmer(21)
    .max_kmer(0)              // 0 lets the assembler choose from read length
    .steps(11)
    .min_count(2)
    .estimate_min_count(true)
    .allow_snps(false)
    .ncores(4)
    .assemble(reads.into_pairs(), &[]);

for contig in &result.contigs {
    println!("{}", contig.primary_sequence());
}
```

For nucleotide SAUTE-style guided assembly, use `api::SauteAssembler` to run the
guided assembler and collect GFA plus variant outputs as owned buffers:

```rust
use skesa_rs::api::{ReadSet, SauteAssembler};

let mut reads = ReadSet::new();
reads.add_pair("ACGTACGTACGTACGTACGTACGTACGT", "TGCATGCATGCATGCATGCATGCATGCA");

let targets = ">target1\nACGTACGTACGTACGTACGTACGTACGT\n";
let result = SauteAssembler::new()
    .kmer_len(21)
    .secondary_kmer_len(21)
    .min_count(2)
    .ncores(4)
    .estimated_kmers(10_000_000)
    .max_variants(10_000)
    .assemble_nucleotide(reads.into_pairs(), targets, 0, 1, 1)
    .unwrap();

println!("{}", result.gfa_text().unwrap());
```

For SAUTE-prot, use the same facade with a genetic-code table:

```rust
use skesa_rs::api::{ReadSet, SauteAssembler};
use skesa_rs::genetic_code::GeneticCode;

let mut reads = ReadSet::new();
reads.add_pair("ATGGCTGCTGCTGCTGCTGCTGCTGCT", "AGCAGCAGCAGCAGCAGCAGCAGCCAT");

let protein_targets = ">target1\nMAAA\n";
let result = SauteAssembler::new()
    .kmer_len(21)
    .secondary_kmer_len(21)
    .assemble_protein(
        reads.into_pairs(),
        protein_targets,
        GeneticCode::new(1).unwrap(),
        false,
        -25,
        false,
    )
    .unwrap();

println!("{}", result.gfa_text().unwrap());
```

### Library API boundary

The stable library entry points live in `api`: `ReadSet`, `Assembler`, and
`SauteAssembler`. Lower-level modules such as `kmer`, `large_int`,
`read_holder`, `reads_getter`, `genetic_code`, and alignment utilities remain
public for advanced users who need direct data-structure access. Translation
scaffolding and audit-only internals are not part of the default public API.
Graph-query primitives in `db_graph`, the counter lookup trait in
`kmer_lookup`, and histogram utilities remain public for advanced workflows.
Advanced k-mer counting modules remain public, including
`sorted_counter`, `kmer_counter`, and `concurrent_hash::KmerHashCount`; packed
atomic counter cells, unfinished orchestration wrappers, and CLI-only counting
switches are internal. The legacy single-pass sorted-counter fast path is
available per assembly through `Assembler::single_pass_counter`,
`AssemblerParams::single_pass_counter`, or `SortedCounterOptions::single_pass`;
it is not process-global state.
For graph-level assembly experiments, `graph_digger::DiggerParams` and
`graph_digger::assemble_contigs` remain public; extension, connection,
visited-state, and repeat-trimming substeps are crate-internal translation
details. Read-cleaning pipeline entry points remain public, while the
single-read clipping helper is internal.
Paired-read connection/insert-size functions and SNP-discovery functions remain
public advanced APIs. Output modules expose artifact readers/writers and
`RunOutput` implementations for embedding; crate-local formatting shims are
internal.
The translated `guided_graph`, `guided_path`, `linked_contig`, and
`untranslated` modules are available with the `unstable-internals` feature only
for parity work or experiments that can tolerate breaking changes. The
resource-limit helper is CLI-only. Within `gfa`, graph and segment inspection,
builder-style segment/link mutation, path queries, and output methods remain
public. Raw `GfaGraph` metadata fields, SAUTE `GraphCleaner` implementation
types, direct link-transfer plumbing, and SAUTE cleanup/reduction
postprocessing methods are internal; use `GfaGraph` accessors for metadata
inspection.

For lower-level experiments, the k-mer counter and graph digger can be used
directly:

```rust
use skesa_rs::reads_getter::ReadsGetter;
use skesa_rs::sorted_counter;
use skesa_rs::graph_digger::{self, DiggerParams};

// Load reads from file
let rg = ReadsGetter::new(&["reads.fasta".to_string()], false).unwrap();

// Count k-mers
let mut kmers = sorted_counter::count_kmers_sorted(
    rg.reads(), 21, 2, 32,
);
sorted_counter::get_branches(&mut kmers, 21);

// Assemble contigs
let contigs = graph_digger::assemble_contigs(
    &mut kmers, 21, &DiggerParams::default(),
);

for contig in &contigs {
    println!("{}", contig.primary_sequence());
}
```

## Verification

[Tests and upstream comparisons](VERIFICATION.md)

## Benchmarking

Use `tools/benchmark_command.py` for parity/performance measurements so Rust and
bundled C++ commands record the same metadata. Put large temporary inputs,
outputs, and JSON results under `/somewhere` when that
path is writable in the current environment.

Original benchmark baseline: `/usr/bin/skesa` reports SKESA 2.4.0; the source snapshot documented above is commit `27caba2ed075c7f44dd5bd4a24332c23b5b2bdaa`.

Current local diagnostic snapshot (`SRR1703350_10x`, paired FASTQ.gz, `--cores 4`,
`--kmer 21 --min-count 2 --vector-percent 1.0 --estimated-kmers 100
--min-contig 200`, contigs-only output, single local run measured 2026-08-16
against the current Rust source and bundled C++ binary):

| implementation | wall time | wall ratio | CPU time | CPU ratio | max RSS | RSS ratio | output SHA-256 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| Rust `target/release/skesa-rs skesa` | `45.18s` | `0.834x` | `136.04s` | `0.719x` | `786,360 KB` | `1.004x` | `37788987fae96213428bb0782826823c188c3cac58ab0c1903f8bbbe28893060` |
| bundled C++ `SKESA/skesa` | `54.19s` | `1.000x` | `189.14s` | `1.000x` | `783,196 KB` | `1.000x` | `37788987fae96213428bb0782826823c188c3cac58ab0c1903f8bbbe28893060` |

Treat this as a local diagnostic run, not a portable performance claim. The Rust
and C++ contig files were compared byte-for-byte for this snapshot.

Current SAUTE local diagnostic snapshot (`SRR1703350` first 25k FASTQ records
per mate, target `.tmp/saute-real-bench/srr_1180_target1.fasta`, `--cores 4`,
`--kmer 21 --secondary-kmer 21 --min-count 2 --estimated-kmers 10
--vector-percent 1.0`, measured 2026-08-16):

| mode | implementation | wall time | wall ratio | max RSS | RSS ratio | parity |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| no-filter | Rust `target/release/skesa-rs saute` | `2.71s` | `0.97x` | `243,516 KB` | `0.77x` | byte-identical GFA/all/selected |
| no-filter | bundled C++ `SKESA/saute` | `2.80s` | `1.00x` | `315,412 KB` | `1.00x` | baseline |
| default filtering | Rust `target/release/skesa-rs saute` | `3.34s` | `0.62x` | `243,612 KB` | `0.79x` | byte-identical GFA/all/selected |
| default filtering | bundled C++ `SKESA/saute` | `5.38s` | `1.00x` | `310,036 KB` | `1.00x` | baseline |

This SAUTE snapshot is a local regression/parity benchmark. It is not yet broad
enough to claim general SAUTE performance. The same fixture directory also
contains the full gzipped SRR1703350 mate files, which should be used for the
next larger SAUTE comparison once runtime is acceptable.

Larger SAUTE probe (`SRR1703350` first 100k FASTQ records per mate, same target
and parameters, measured 2026-08-16 after the guided-graph fork metadata fix):
default filtering is byte-identical for GFA/all/selected outputs. No-filter
still differs byte-for-byte in names/order/coverage, but sorted FASTA sequence
sets match for both all and selected variants.

| mode | implementation | wall time | wall ratio | max RSS | RSS ratio | parity |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| no-filter | Rust `target/release/skesa-rs saute` | `7.96s` | `0.88x` | `423,212 KB` | `0.71x` | matching sequence sets; GFA 56 S / 69 L |
| no-filter | bundled C++ `SKESA/saute` | `9.05s` | `1.00x` | `593,588 KB` | `1.00x` | baseline |
| default filtering | Rust `target/release/skesa-rs saute` | `10.28s` | `0.87x` | `424,432 KB` | `0.73x` | byte-identical GFA/all/selected |
| default filtering | bundled C++ `SKESA/saute` | `11.78s` | `1.00x` | `581,888 KB` | `1.00x` | baseline |

The default-filter 100k run shows byte parity with faster Rust wall time and
lower Rust RSS on this no-LTO local build after adding a cleaner-local graph
k-mer membership cache and typed map lookups for `CheckAndClipReadLite`.
No-filter still needs a smaller audit if byte-identical metadata/order parity
is required.

```bash
python3 tools/benchmark_command.py \
  --output /somewhere/rust-small.json \
  --label rust-small --repeat 3 -- \
  target/release/skesa-rs skesa --reads tests/data/small_test.fasta --contigs-out /tmp/rust-contigs.fasta

python3 tools/benchmark_command.py \
  --output /somewhere/cpp-small.json \
  --label cpp-small --repeat 3 -- \
  SKESA/skesa --reads tests/data/small_test.fasta --contigs_out /tmp/cpp-contigs.fasta
```

Record the command, platform, wall time, CPU time, max RSS, return code, and
stderr tail with the correctness fixture notes. Do not treat benchmark numbers as
parity evidence unless the corresponding outputs have already been compared. See
`BENCHMARKS.md` for recorded local snapshots.

For a deterministic local smoke input, generate synthetic reads with
`tools/generate_synthetic_medium_reads.py`. The default `medium` profile has a
recorded Rust/C++ parity benchmark. The `high-error` and `high-repeat` profiles
currently expose assembly-output divergences and should be used as correctness
probes, not performance benchmarks.


## Architecture

| Module | Description |
|--------|-------------|
| `large_int`, `kmer` | Multi-precision k-mer representation (1-512bp) |
| `read_holder` | 2-bit packed DNA storage with zero-alloc k-mer iteration |
| `reads_getter` | FASTA/FASTQ/gzip reader (noodles + flate2) |
| `bloom_filter`, `concurrent_hash` | Concurrent k-mer counting structures |
| `counter`, `sorted_counter`, `flat_counter` | Sorted k-mer counting pipeline |
| `graph_digger` | De Bruijn graph traversal with fork resolution |
| `assembler` | Iterative multi-k assembly orchestration |
| `linked_contig` | ConnectFragments link chain walking; `unstable-internals` only |
| `snp_discovery` | SNP/indel detection at fork points |
| `clean_reads` | Read-to-contig mapping and filtering |
| `paired_reads` | Paired-end connection + insert size estimation |
| `guided_path`, `guided_graph` | Target-guided SAUTE assembly translation internals; `unstable-internals` only |
| `gfa::connector` | Connects contigs using reads or a saved hash graph and writes GFA and CSV |
| `spider_graph` | Simplified experimental connector-path helper |
| `glb_align` | Needleman-Wunsch, Smith-Waterman, BLOSUM62 |
| `genetic_code` | 25 NCBI genetic code tables |
| `gfa` | GFA 1.0 format output |


## Citation

Please cite the original work:

> Alexandre Souvorov, Richa Agarwala and David J. Lipman.
> **SKESA: strategic k-mer extension for scrupulous assemblies.**
> *Genome Biology* 2018 **19**:153.
> [doi.org/10.1186/s13059-018-1540-z](https://doi.org/10.1186/s13059-018-1540-z)

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029


## License

The original SKESA is public domain (US Government Work). This port follows the same terms (Unlicense).
