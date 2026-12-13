use std::fs::File;
use std::io::{BufWriter, Write};

use clap::{CommandFactory, Parser, Subcommand};

use crate::assembler::{self, AssemblerParams};
use crate::contig_output;
use crate::genetic_code::GeneticCode;
use crate::guided_assembly::{
    GuidedAssembler, GuidedAssemblerAa, GuidedAssemblerConfig, GuidedAssemblerNa,
};
use crate::kmer_counter;
use crate::kmer_output;
use crate::reads_getter::ReadsGetter;

const SAUTE_ADAPTER_MIN_COUNT: u32 = 15;

fn hardware_threads() -> usize {
    std::thread::available_parallelism()
        .map(|threads| threads.get())
        .unwrap_or(1)
}

fn resolve_cores(cores: i32) -> usize {
    let hardware = hardware_threads();
    if cores == 0 {
        hardware
    } else {
        (cores as usize).min(hardware)
    }
}

fn warn_if_cores_reduced(cores: i32) {
    let hardware = hardware_threads();
    if cores > hardware as i32 {
        eprintln!(
            "WARNING: number of cores was reduced to the hardware limit of {} cores",
            hardware
        );
    }
}

fn flush_file_or_report<W: Write>(writer: &mut W, path: &str) -> bool {
    match writer.flush() {
        Ok(()) => true,
        Err(e) => {
            eprintln!("Can't write to file {}: {}", path, e);
            false
        }
    }
}

fn flush_stdout_or_report<W: Write>(writer: &mut W) -> bool {
    match writer.flush() {
        Ok(()) => true,
        Err(e) => {
            eprintln!("Write failed: {}", e);
            false
        }
    }
}

#[derive(Parser)]
#[command(name = "skesa-rs", version = env!("CARGO_PKG_VERSION"), about = "Rust port of NCBI's SKESA genome assembler\n\nOriginal: SKESA 2.5.1 by Souvorov et al., Genome Biology 2018")]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// De-novo sequence assembler for microbial genomes
    Skesa(SkesaArgs),
    /// Count k-mers in a read set
    Kmercounter(KmercounterArgs),
    /// Target-enriched de-novo assembler (unsupported; use C++ backend)
    Saute(SauteArgs),
    /// Protein-guided target-enriched assembler (unsupported; use C++ backend)
    #[command(alias = "saute_prot")]
    SauteProt(SauteProtArgs),
    /// Connect contigs using reads and output a GFA graph
    #[command(alias = "gfa_connector")]
    GfaConnector(GfaConnectorArgs),
    /// Compute assembly statistics from a FASTA file
    Stats(StatsArgs),
}

#[derive(Parser)]
#[command(name = "skesa")]
struct SkesaArgs {
    /// Print version
    #[arg(long, short = 'v', default_value_t = false)]
    version: bool,

    /// Input fasta/fastq file(s) (can be specified multiple times, can be gzipped)
    #[arg(long)]
    reads: Vec<String>,

    /// C++ SKESA compatibility spelling for FASTA input files
    #[arg(long)]
    fasta: Vec<String>,

    /// C++ SKESA compatibility spelling for FASTQ input files
    #[arg(long)]
    fastq: Vec<String>,

    /// C++ SKESA compatibility flag. Rust auto-detects gzip per input file.
    #[arg(long, default_value_t = false)]
    gz: bool,

    /// SRA run accession input is not supported by this Rust port
    #[arg(long, alias = "sra_run")]
    sra_run: Vec<String>,

    /// Indicates that single fasta/fastq files contain paired reads
    #[arg(long, alias = "use_paired_ends", default_value_t = false)]
    use_paired_ends: bool,

    /// Output file for contigs (stdout if not specified)
    #[arg(long, alias = "contigs_out")]
    contigs_out: Option<String>,

    /// Number of cores to use (0 = all)
    #[arg(long, default_value_t = 0)]
    cores: i32,

    /// Memory available in GB (only for sorted counter)
    #[arg(long, default_value_t = 32)]
    memory: i32,

    /// Use hash counter instead of sorted counter
    #[arg(long, alias = "hash_count", default_value_t = false)]
    hash_count: bool,

    /// C++ compatibility flag for hash-based read finding (default off)
    #[arg(long, alias = "hash_find", default_value_t = false)]
    hash_find: bool,

    /// Estimated number of distinct k-mers for bloom filter (millions, only for hash counter)
    #[arg(long, alias = "estimated_kmers", default_value_t = 100)]
    estimated_kmers: i32,

    /// Skip bloom filter; use estimated_kmers as hash table size
    #[arg(long, alias = "skip_bloom_filter", default_value_t = false)]
    skip_bloom_filter: bool,

    /// Minimal k-mer length for assembly
    #[arg(long, default_value_t = 21)]
    kmer: i32,

    /// Maximal k-mer length for assembly (0 = auto)
    #[arg(long, alias = "max_kmer", default_value_t = 0)]
    max_kmer: i32,

    /// Number of assembly iterations from minimal to maximal k-mer length
    #[arg(long, default_value_t = 11)]
    steps: i32,

    /// Minimal count for k-mers retained for comparing alternate choices
    #[arg(long, alias = "min_count")]
    min_count: Option<i32>,

    /// Minimum acceptable average count for estimating maximal k-mer length
    #[arg(long, alias = "max_kmer_count")]
    max_kmer_count: Option<i32>,

    /// Percentage of reads containing 19-mer for adapter detection (1.0 disables)
    #[arg(long, alias = "vector_percent", default_value_t = 0.05)]
    vector_percent: f64,

    /// Expected insert size for paired reads (0 = auto)
    #[arg(long, alias = "insert_size", default_value_t = 0)]
    insert_size: i32,

    /// Maximum noise to signal ratio acceptable for extension
    #[arg(long, default_value_t = 0.1)]
    fraction: f64,

    /// Maximal SNP length
    #[arg(long, alias = "max_snp_len", default_value_t = 150)]
    max_snp_len: i32,

    /// Minimal contig length reported in output
    #[arg(long, alias = "min_contig", default_value_t = 200)]
    min_contig: i32,

    /// Allow additional step for SNP discovery
    #[arg(long, alias = "allow_snps", default_value_t = false)]
    allow_snps: bool,

    /// Don't use paired-end information
    #[arg(long, alias = "force_single_ends", default_value_t = false)]
    force_single_ends: bool,

    /// Input file with seeds
    #[arg(long)]
    seeds: Option<String>,

    /// Output FASTA for each iteration
    #[arg(long)]
    all: Option<String>,

    /// Output k-mer file (binary)
    #[arg(long, alias = "dbg_out")]
    dbg_out: Option<String>,

    /// File for histogram
    #[arg(long)]
    hist: Option<String>,

    /// File for connected paired reads
    #[arg(long, alias = "connected_reads")]
    connected_reads: Option<String>,

    /// Output assembly in GFA format
    #[arg(long, alias = "gfa_out")]
    gfa_out: Option<String>,

    /// Use the legacy single-pass k-mer counter (collects all raw k-mers in
    /// one Vec before dedup). Faster on small inputs but inflates peak RSS
    /// by the raw k-mer total — defaults to false to keep RSS comparable
    /// with the bundled C++ build, which uses the bucketed counter always.
    #[arg(long, alias = "single_pass_counter", default_value_t = false)]
    single_pass_counter: bool,
}

#[derive(Parser)]
#[command(name = "kmercounter")]
struct KmercounterArgs {
    /// Print version
    #[arg(long, short = 'v', default_value_t = false)]
    version: bool,

    /// Input fasta/fastq file(s) (can be specified multiple times)
    #[arg(long)]
    reads: Vec<String>,

    /// SRA run accession input is not supported by this Rust port
    #[arg(long, alias = "sra_run")]
    sra_run: Vec<String>,

    /// K-mer length
    #[arg(long, default_value_t = 21)]
    kmer: i32,

    /// Minimal count for k-mers retained
    #[arg(long, alias = "min_count", default_value_t = 2)]
    min_count: i32,

    /// Percentage of reads containing 19-mer for adapter detection (1.0 disables)
    #[arg(long, alias = "vector_percent", default_value_t = 0.05)]
    vector_percent: f64,

    /// Disable directional filtering in graph
    #[arg(long, alias = "no_strand_info", default_value_t = false)]
    no_strand_info: bool,

    /// Estimated number of distinct k-mers for bloom filter (millions)
    #[arg(long, alias = "estimated_kmers", default_value_t = 100)]
    estimated_kmers: i32,

    /// Skip bloom filter; use estimated_kmers as hash table size
    #[arg(long, alias = "skip_bloom_filter", default_value_t = false)]
    skip_bloom_filter: bool,

    /// De Bruijn graph binary output file
    #[arg(long, alias = "dbg_out")]
    dbg_out: Option<String>,

    /// Text k-mer output file
    #[arg(long, alias = "text_out")]
    text_out: Option<String>,

    /// Histogram output file
    #[arg(long)]
    hist: Option<String>,

    /// Number of cores to use (0 = all)
    #[arg(long, default_value_t = 0)]
    cores: i32,
}

#[derive(Parser)]
#[command(name = "saute")]
struct SauteArgs {
    /// Print version
    #[arg(long, short = 'v', default_value_t = false)]
    version: bool,

    /// Input fasta/fastq file(s) for reads
    #[arg(long)]
    reads: Vec<String>,

    /// SRA run accession input is not supported by this Rust port
    #[arg(long, alias = "sra_run")]
    sra_run: Vec<String>,

    /// Input file with reference/target sequences
    #[arg(long)]
    targets: Option<String>,

    /// Output GFA graph file
    #[arg(long)]
    gfa: Option<String>,

    /// Output all variants
    #[arg(long, alias = "all_variants")]
    all_variants: Option<String>,

    /// Maximal number of variants to print
    #[arg(long, alias = "max_variants")]
    max_variants: Option<i32>,

    /// Output selected variants
    #[arg(long, alias = "selected_variants")]
    selected_variants: Option<String>,

    /// K-mer length (default: automatic)
    #[arg(long)]
    kmer: Option<i32>,

    /// Shorter k-mer length for low coverage spots
    #[arg(long, alias = "secondary_kmer")]
    secondary_kmer: Option<i32>,

    /// Coverage threshold for using shorter k-mer
    #[arg(long, alias = "secondary_kmer_threshold", default_value_t = 1)]
    secondary_kmer_threshold: i32,

    /// Minimal count for k-mers
    #[arg(long, alias = "min_count", default_value_t = 2)]
    min_count: i32,

    /// Number of cores (0 = all)
    #[arg(long, default_value_t = 0)]
    cores: i32,

    /// Percentage for adapter detection (1.0 disables)
    #[arg(long, alias = "vector_percent", default_value_t = 0.05)]
    vector_percent: f64,

    /// Maximum noise to signal ratio acceptable for extension
    #[arg(long, default_value_t = 0.05)]
    fraction: f64,

    /// Estimated distinct k-mers (millions)
    #[arg(long, alias = "estimated_kmers", default_value_t = 1000)]
    estimated_kmers: i32,

    /// Indicates paired reads
    #[arg(long, alias = "use_paired_ends", default_value_t = false)]
    use_paired_ends: bool,

    /// Extend graph ends using de-novo assembly
    #[arg(long, alias = "extend_ends", default_value_t = false)]
    extend_ends: bool,

    /// Word size for seeds
    #[arg(long, default_value_t = 8)]
    word: i32,

    #[arg(long, alias = "protect_reference_ends", default_value_t = false)]
    protect_reference_ends: bool,

    #[arg(long, alias = "keep_subgraphs", default_value_t = false)]
    keep_subgraphs: bool,

    #[arg(long = "match", default_value_t = 2)]
    match_score: i32,

    #[arg(long, default_value_t = 3)]
    mismatch: i32,

    #[arg(long, alias = "gap_open", default_value_t = 5)]
    gap_open: i32,

    #[arg(long, alias = "gap_extend", default_value_t = 3)]
    gap_extend: i32,

    #[arg(long, alias = "drop_off", default_value_t = 300)]
    drop_off: i32,

    #[arg(long, alias = "kmer_complexity", default_value_t = 2000)]
    kmer_complexity: i32,

    #[arg(long, alias = "max_fork_density", default_value_t = 0.1)]
    max_fork_density: f64,

    #[arg(long, alias = "buf_length", default_value_t = 200)]
    buf_length: i32,

    #[arg(long, alias = "not_aligned_len", default_value_t = 10)]
    not_aligned_len: i32,

    #[arg(long, alias = "not_aligned_count", default_value_t = 3)]
    not_aligned_count: i32,

    #[arg(long, alias = "aligned_count", default_value_t = 2)]
    aligned_count: i32,

    #[arg(long, alias = "target_coverage", default_value_t = 0.5)]
    target_coverage: f64,

    #[arg(long, alias = "min_hit_len")]
    min_hit_len: Option<i32>,

    #[arg(long, alias = "max_path", default_value_t = 1000)]
    max_path: i32,

    #[arg(long, alias = "no_filter_by_reads", default_value_t = false)]
    no_filter_by_reads: bool,

    #[arg(long, alias = "no_filter_by_pairs", default_value_t = false)]
    no_filter_by_pairs: bool,

    #[arg(long, alias = "remove_homopolymer_indels", default_value_t = false)]
    remove_homopolymer_indels: bool,

    #[arg(long, alias = "homopolymer_len", default_value_t = 4)]
    homopolymer_len: i32,

    #[arg(long, alias = "homopolymer_ratio", default_value_t = 0.33)]
    homopolymer_ratio: f64,

    #[arg(long, alias = "use_ambiguous_na", default_value_t = false)]
    use_ambiguous_na: bool,
}

#[derive(Parser)]
#[command(name = "saute-prot")]
struct SauteProtArgs {
    /// Print version
    #[arg(long, short = 'v', default_value_t = false)]
    version: bool,

    /// Input fasta/fastq file(s) for reads
    #[arg(long)]
    reads: Vec<String>,

    /// SRA run accession input is not supported by this Rust port
    #[arg(long, alias = "sra_run")]
    sra_run: Vec<String>,

    /// Input file with protein reference sequences
    #[arg(long)]
    targets: Option<String>,

    /// Output GFA graph file
    #[arg(long)]
    gfa: Option<String>,

    /// Output all variants
    #[arg(long, alias = "all_variants")]
    all_variants: Option<String>,

    /// Maximal number of variants to print
    #[arg(long, alias = "max_variants")]
    max_variants: Option<i32>,

    /// Output selected variants
    #[arg(long, alias = "selected_variants")]
    selected_variants: Option<String>,

    /// NCBI genetic code number (default: 1 = Standard)
    #[arg(long, alias = "genetic_code")]
    genetic_code: Option<u32>,

    /// K-mer length (default: automatic)
    #[arg(long)]
    kmer: Option<i32>,

    /// Shorter k-mer length for low coverage spots
    #[arg(long, alias = "secondary_kmer")]
    secondary_kmer: Option<i32>,

    /// Coverage threshold for using shorter k-mer
    #[arg(long, alias = "secondary_kmer_threshold", default_value_t = 1)]
    secondary_kmer_threshold: i32,

    /// Minimal count for k-mers
    #[arg(long, alias = "min_count", default_value_t = 2)]
    min_count: i32,

    /// Number of cores (0 = all)
    #[arg(long, default_value_t = 0)]
    cores: i32,

    /// Percentage for adapter detection (1.0 disables)
    #[arg(long, alias = "vector_percent", default_value_t = 0.05)]
    vector_percent: f64,

    /// Maximum noise to signal ratio acceptable for extension
    #[arg(long, default_value_t = 0.05)]
    fraction: f64,

    /// Estimated distinct k-mers (millions)
    #[arg(long, alias = "estimated_kmers", default_value_t = 1000)]
    estimated_kmers: i32,

    #[arg(long, alias = "use_paired_ends", default_value_t = false)]
    use_paired_ends: bool,

    #[arg(long, alias = "extend_ends", default_value_t = false)]
    extend_ends: bool,

    #[arg(long, default_value_t = 12)]
    word: i32,

    #[arg(long, alias = "protect_reference_ends", default_value_t = false)]
    protect_reference_ends: bool,

    #[arg(long, alias = "keep_subgraphs", default_value_t = false)]
    keep_subgraphs: bool,

    #[arg(long, alias = "gap_open", default_value_t = 11)]
    gap_open: i32,

    #[arg(long, alias = "gap_extend", default_value_t = 1)]
    gap_extend: i32,

    #[arg(long, alias = "allow_frameshifts", default_value_t = false)]
    allow_frameshifts: bool,

    #[arg(long, alias = "fs_open", default_value_t = 25)]
    fs_open: i32,

    #[arg(long, alias = "drop_off", default_value_t = 300)]
    drop_off: i32,

    #[arg(long, alias = "kmer_complexity", default_value_t = 2000)]
    kmer_complexity: i32,

    #[arg(long, alias = "max_fork_density", default_value_t = 0.1)]
    max_fork_density: f64,

    #[arg(long, alias = "buf_length", default_value_t = 200)]
    buf_length: i32,

    #[arg(long, alias = "na_targets", default_value_t = false)]
    na_targets: bool,

    #[arg(long, alias = "not_aligned_len", default_value_t = 10)]
    not_aligned_len: i32,

    #[arg(long, alias = "not_aligned_count", default_value_t = 3)]
    not_aligned_count: i32,

    #[arg(long, alias = "aligned_count", default_value_t = 2)]
    aligned_count: i32,

    #[arg(long, alias = "target_coverage", default_value_t = 0.5)]
    target_coverage: f64,

    #[arg(long, alias = "min_hit_len")]
    min_hit_len: Option<i32>,

    #[arg(long, alias = "max_path", default_value_t = 1000)]
    max_path: i32,

    #[arg(long, alias = "no_filter_by_reads", default_value_t = false)]
    no_filter_by_reads: bool,

    #[arg(long, alias = "no_filter_by_pairs", default_value_t = false)]
    no_filter_by_pairs: bool,

    #[arg(long, alias = "remove_homopolymer_indels", default_value_t = false)]
    remove_homopolymer_indels: bool,

    #[arg(long, alias = "homopolymer_len", default_value_t = 4)]
    homopolymer_len: i32,

    #[arg(long, alias = "homopolymer_ratio", default_value_t = 0.33)]
    homopolymer_ratio: f64,

    #[arg(long, alias = "use_ambiguous_na", default_value_t = false)]
    use_ambiguous_na: bool,
}

#[derive(Parser)]
#[command(name = "gfa-connector")]
struct GfaConnectorArgs {
    /// Print version
    #[arg(long, short = 'v', default_value_t = false)]
    version: bool,

    /// Input fasta/fastq file(s) for reads
    #[arg(long)]
    reads: Vec<String>,

    /// SRA run accession input is not supported by this Rust port
    #[arg(long, alias = "sra_run")]
    sra_run: Vec<String>,

    /// Input file with contigs
    #[arg(long)]
    contigs: Option<String>,

    /// Output GFA graph file (stdout if not specified)
    #[arg(long)]
    gfa: Option<String>,

    /// De Bruijn graph binary input file
    #[arg(long)]
    dbg: Option<String>,

    /// CSV color table output
    #[arg(long)]
    csv: Option<String>,

    #[arg(long, alias = "contig_color", default_value = "Purple")]
    contig_color: String,

    #[arg(long, alias = "connector_color", default_value = "Lime Green")]
    connector_color: String,

    /// K-mer length
    #[arg(long)]
    kmer: Option<i32>,

    /// Minimal count for k-mers
    #[arg(long, alias = "min_count", default_value_t = 2)]
    min_count: i32,

    /// Number of cores (0 = all)
    #[arg(long, default_value_t = 0)]
    cores: i32,

    /// Maximum extension length
    #[arg(long, alias = "ext_len", default_value_t = 2000)]
    ext_len: i32,

    #[arg(long, alias = "vector_percent", default_value_t = 0.05)]
    vector_percent: f64,

    /// Noise-to-signal ratio threshold
    #[arg(long, default_value_t = 0.1)]
    fraction: f64,

    #[arg(long, default_value_t = 0.51)]
    entropy: f64,

    #[arg(long, alias = "estimated_kmers", default_value_t = 100)]
    estimated_kmers: i32,

    #[arg(long, alias = "skip_bloom_filter", default_value_t = false)]
    skip_bloom_filter: bool,

    #[arg(long, alias = "use_paired_ends", default_value_t = false)]
    use_paired_ends: bool,

    #[arg(long, alias = "not_aligned_len", default_value_t = 10)]
    not_aligned_len: i32,

    #[arg(long, alias = "not_aligned_count", default_value_t = 3)]
    not_aligned_count: i32,

    #[arg(long, alias = "aligned_count", default_value_t = 2)]
    aligned_count: i32,

    #[arg(long, alias = "max_path", default_value_t = 1000)]
    max_path: i32,

    #[arg(long, alias = "no_filter_by_reads", default_value_t = false)]
    no_filter_by_reads: bool,

    #[arg(long, alias = "no_filter_by_pairs", default_value_t = false)]
    no_filter_by_pairs: bool,
}

#[derive(Parser)]
struct StatsArgs {
    /// Input FASTA file with contigs
    #[arg(required = true)]
    fasta: String,

    /// Minimum contig length to include
    #[arg(long, alias = "min_length", default_value_t = 0)]
    min_length: usize,
}

fn run_stats(args: &StatsArgs) -> i32 {
    match crate::assembly_stats::fasta_lengths(&args.fasta) {
        Ok(mut lengths) => {
            if args.min_length > 0 {
                lengths.retain(|&l| l >= args.min_length);
            }
            let stats = crate::assembly_stats::AssemblyStats::from_lengths(&lengths);
            stats.print();
            0
        }
        Err(e) => {
            eprintln!("{}", e);
            1
        }
    }
}

fn run_gfa_connector(args: &GfaConnectorArgs, no_subcommand_options: bool) -> i32 {
    if args.version {
        println!("gfa_connector 1.1.1");
        return 0;
    }
    if no_subcommand_options {
        let mut command = GfaConnectorArgs::command();
        let _ = command.print_help();
        println!();
        return 0;
    }
    match connect_contigs_from_cli(args) {
        Ok(()) => 0,
        Err(error) => {
            eprintln!("{error}");
            1
        }
    }
}

fn connect_contigs_from_cli(args: &GfaConnectorArgs) -> Result<(), String> {
    use crate::gfa::connector::{connect_contigs, ConnectorConfig};
    use std::path::Path;

    if !args.sra_run.is_empty() {
        return Err("SRA input is not supported in this Rust port".into());
    }
    if args.cores < 0 {
        return Err("Value of --cores must be >= 0".into());
    }
    if !(0.0..1.0).contains(&args.fraction) {
        return Err("Value of --fraction must be >= 0 and < 1".into());
    }
    if !(args.vector_percent > 0.0 && args.vector_percent <= 1.0) {
        return Err("Value of --vector_percent must be > 0 and <= 1".into());
    }
    for (name, value) in [
        ("min_count", args.min_count),
        ("estimated_kmers", args.estimated_kmers),
    ] {
        if value <= 0 {
            return Err(format!("Value of --{name} must be > 0"));
        }
    }
    if args
        .kmer
        .is_some_and(|k| k <= 0 || k % 2 == 0 || k as usize > crate::kmer::MAX_KMER)
    {
        return Err(format!(
            "Kmer must be a positive odd number no greater than {}",
            crate::kmer::MAX_KMER
        ));
    }
    let needs_reads = args.kmer.is_none()
        || args.dbg.is_none()
        || !args.no_filter_by_reads
        || !args.no_filter_by_pairs;
    if needs_reads && args.reads.is_empty() {
        return Err("Provide some input reads".into());
    }
    let contigs = args
        .contigs
        .as_deref()
        .map(Path::new)
        .ok_or("Provide contigs")?;
    for (name, value) in [
        ("ext_len", args.ext_len),
        ("not_aligned_len", args.not_aligned_len),
        ("not_aligned_count", args.not_aligned_count),
        ("aligned_count", args.aligned_count),
        ("max_path", args.max_path),
    ] {
        if value < 0 {
            return Err(format!("Value of --{name} must be >= 0"));
        }
    }
    let config = ConnectorConfig {
        kmer: args.kmer.map(|k| k as usize),
        cores: resolve_cores(args.cores),
        estimated_kmers: (args.estimated_kmers as usize)
            .checked_mul(1_000_000)
            .ok_or("Estimated k-mer count is too large")?,
        skip_bloom: args.skip_bloom_filter,
        paired: args.use_paired_ends,
        vector_percent: args.vector_percent,
        min_count: args.min_count as usize,
        fraction: args.fraction,
        entropy: args.entropy,
        ext_len: args.ext_len as usize,
        not_aligned_len: args.not_aligned_len as usize,
        not_aligned_count: args.not_aligned_count as usize,
        aligned_count: args.aligned_count as usize,
        max_path: args.max_path as usize,
        no_reads: args.no_filter_by_reads,
        no_pairs: args.no_filter_by_pairs,
        contig_color: args.contig_color.clone(),
        connector_color: args.connector_color.clone(),
    };
    let open = |path: &str| {
        File::create(path)
            .map(BufWriter::new)
            .map_err(|error| format!("Can't open file {path}: {error}"))
    };
    let mut gfa = args.gfa.as_deref().map(open).transpose()?;
    let mut csv = args.csv.as_deref().map(open).transpose()?;
    let mut stdout = std::io::stdout().lock();
    let gfa_writer = gfa
        .as_mut()
        .map_or(&mut stdout as &mut dyn Write, |writer| writer);
    let csv_writer = csv.as_mut().map(|writer| writer as &mut dyn Write);
    connect_contigs(
        &args.reads,
        contigs,
        args.dbg.as_deref().map(Path::new),
        &config,
        gfa_writer,
        csv_writer,
    )
}

fn write_accepted_genetic_codes<W: Write>(mut out: W) {
    let Ok(gcode) = GeneticCode::new(1) else {
        return;
    };
    let _ = writeln!(out, "Accepted genetic codes:");
    for info in gcode.all_info() {
        let _ = writeln!(out, "      {} {}", info.code_number, info.name);
    }
}

fn write_command_help_to_stderr<C: CommandFactory>() {
    let mut command = C::command();
    let _ = command.write_help(&mut std::io::stderr());
    eprintln!();
}

struct SauteOutputWriters {
    gfa_path: String,
    gfa_writer: BufWriter<File>,
    all_variants_writer: Option<(String, BufWriter<File>)>,
    selected_variants_writer: Option<(String, BufWriter<File>)>,
}

fn open_saute_outputs(
    gfa_path: &str,
    all_variants_path: Option<&str>,
    selected_variants_path: Option<&str>,
) -> Result<SauteOutputWriters, ()> {
    let gfa_file = File::create(gfa_path).map_err(|e| {
        eprintln!("Can't open file {}: {}", gfa_path, e);
    })?;
    let all_variants_writer = match all_variants_path {
        Some(path) => Some((
            path.to_string(),
            BufWriter::new(File::create(path).map_err(|e| {
                eprintln!("Can't open file {}: {}", path, e);
            })?),
        )),
        None => None,
    };
    let selected_variants_writer = match selected_variants_path {
        Some(path) => Some((
            path.to_string(),
            BufWriter::new(File::create(path).map_err(|e| {
                eprintln!("Can't open file {}: {}", path, e);
            })?),
        )),
        None => None,
    };

    Ok(SauteOutputWriters {
        gfa_path: gfa_path.to_string(),
        gfa_writer: BufWriter::new(gfa_file),
        all_variants_writer,
        selected_variants_writer,
    })
}

fn run_saute_prot(args: &SauteProtArgs, no_subcommand_options: bool) -> i32 {
    if args.version {
        println!("saute_prot 1.3.0");
        return 0;
    }
    if no_subcommand_options {
        let mut command = SauteProtArgs::command();
        let _ = command.print_help();
        println!();
        write_accepted_genetic_codes(std::io::stdout());
        return 0;
    }

    let genetic_code_id = match args.genetic_code {
        Some(id) => id,
        None => {
            eprintln!("Provide genetic code");
            write_command_help_to_stderr::<SauteProtArgs>();
            write_accepted_genetic_codes(std::io::stderr());
            return 1;
        }
    };
    let genetic_code = match GeneticCode::new(genetic_code_id) {
        Ok(code) => code,
        Err(e) => {
            eprintln!();
            eprintln!("{}", e);
            eprintln!();
            write_accepted_genetic_codes(std::io::stderr());
            return 1;
        }
    };

    let Some(gfa_path) = args.gfa.as_deref() else {
        eprintln!("Provide file for GFA graph");
        write_command_help_to_stderr::<SauteProtArgs>();
        return 1;
    };
    let mut output_writers = match open_saute_outputs(
        gfa_path,
        args.all_variants.as_deref(),
        args.selected_variants.as_deref(),
    ) {
        Ok(writers) => writers,
        Err(()) => return 1,
    };
    let Some(targets_path) = args.targets.as_deref() else {
        eprintln!("Provide target sequences");
        write_command_help_to_stderr::<SauteProtArgs>();
        return 1;
    };
    if !args.sra_run.is_empty() {
        eprintln!("SRA input is not supported; use --reads with local FASTA/FASTQ files");
        return 1;
    }
    let input_files = saute_input_files(&args.reads);
    if input_files.is_empty() {
        eprintln!("Provide some input reads");
        write_command_help_to_stderr::<SauteProtArgs>();
        return 1;
    }
    if let Err(e) = validate_saute_common(
        args.cores,
        args.fraction,
        args.min_count,
        args.vector_percent,
        args.target_coverage,
        args.min_hit_len,
        args.estimated_kmers,
    ) {
        eprintln!("{}", e);
        return 1;
    }
    if args.kmer.is_some() != args.secondary_kmer.is_some() {
        eprintln!("Either specify both --kmer and --secondary_kmer or use automatic for both");
        return 1;
    }

    let ncores = resolve_cores(args.cores);
    warn_if_cores_reduced(args.cores);
    let mut reads = match load_saute_reads(
        &input_files,
        args.use_paired_ends,
        ncores,
        args.vector_percent,
        args.estimated_kmers as usize,
    ) {
        Ok(reads) => reads,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };

    let read_len = saute_read_len(&reads);
    let (kmer, secondary_kmer) = match saute_prot_kmers(args.kmer, args.secondary_kmer, read_len) {
        Ok(kmers) => kmers,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    eprintln!(
        "Read length: {} Kmer: {} Secondary kmer: {}",
        read_len, kmer, secondary_kmer
    );

    let targets_fasta = match std::fs::read_to_string(targets_path) {
        Ok(text) => text,
        Err(e) => {
            eprintln!("Can't open file {}: {}", targets_path, e);
            return 1;
        }
    };
    let config = saute_guided_config(
        kmer,
        secondary_kmer,
        args.extend_ends,
        args.protect_reference_ends,
        args.keep_subgraphs,
        args.min_count,
        args.fraction,
        saute_prot_word_size(args.word),
        args.gap_open,
        args.gap_extend,
        args.drop_off,
        args.kmer_complexity,
        args.max_fork_density,
        args.buf_length,
        ncores,
        args.not_aligned_len,
        args.not_aligned_count,
        args.aligned_count,
        args.max_path,
        args.target_coverage,
        args.min_hit_len,
        args.no_filter_by_reads,
        args.no_filter_by_pairs,
        args.secondary_kmer_threshold,
        args.remove_homopolymer_indels,
        args.homopolymer_len,
        args.homopolymer_ratio,
    );
    let base = match GuidedAssembler::from_reads_with_estimated_kmers(
        config,
        &mut reads,
        args.estimated_kmers as usize * 1_000_000,
        false,
    ) {
        Ok(base) => base,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    let mut assembler = match GuidedAssemblerAa::new(
        base,
        &targets_fasta,
        genetic_code,
        args.na_targets,
        args.fs_open,
        args.allow_frameshifts,
    ) {
        Ok(assembler) => assembler,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    if let Err(e) = assembler.assemble() {
        eprintln!("{}", e);
        return 1;
    }
    write_saute_outputs(
        &mut assembler.base,
        &mut output_writers,
        args.max_variants.unwrap_or(1000).max(0) as usize,
        args.use_ambiguous_na,
    )
}

fn run_saute(args: &SauteArgs, no_subcommand_options: bool) -> i32 {
    if args.version {
        println!("saute 1.3.0");
        return 0;
    }
    if no_subcommand_options {
        let mut command = SauteArgs::command();
        let _ = command.print_help();
        println!();
        return 0;
    }

    let Some(gfa_path) = args.gfa.as_deref() else {
        eprintln!("Provide file for GFA graph");
        write_command_help_to_stderr::<SauteArgs>();
        return 1;
    };
    let mut output_writers = match open_saute_outputs(
        gfa_path,
        args.all_variants.as_deref(),
        args.selected_variants.as_deref(),
    ) {
        Ok(writers) => writers,
        Err(()) => return 1,
    };
    let Some(targets_path) = args.targets.as_deref() else {
        eprintln!("Provide target sequences");
        write_command_help_to_stderr::<SauteArgs>();
        return 1;
    };
    if !args.sra_run.is_empty() {
        eprintln!("SRA input is not supported; use --reads with local FASTA/FASTQ files");
        return 1;
    }
    let input_files = saute_input_files(&args.reads);
    if input_files.is_empty() {
        eprintln!("Provide some input reads");
        write_command_help_to_stderr::<SauteArgs>();
        return 1;
    }
    if let Err(e) = validate_saute_common(
        args.cores,
        args.fraction,
        args.min_count,
        args.vector_percent,
        args.target_coverage,
        args.min_hit_len,
        args.estimated_kmers,
    ) {
        eprintln!("{}", e);
        return 1;
    }
    if args.kmer.is_some() != args.secondary_kmer.is_some() {
        eprintln!("Either specify both --kmer and --secondary_kmer or use automatic for both");
        return 1;
    }

    let ncores = resolve_cores(args.cores);
    warn_if_cores_reduced(args.cores);
    let mut reads = match load_saute_reads(
        &input_files,
        args.use_paired_ends,
        ncores,
        args.vector_percent,
        args.estimated_kmers as usize,
    ) {
        Ok(reads) => reads,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };

    let read_len = saute_read_len(&reads);
    let seed_prec = read_len / 10;
    let (kmer, secondary_kmer) = match saute_na_kmers(args.kmer, args.secondary_kmer, read_len) {
        Ok(kmers) => kmers,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    eprintln!(
        "Read length: {} Kmer: {} Secondary kmer: {} Seed precision: {}",
        read_len, kmer, secondary_kmer, seed_prec
    );

    let targets_fasta = match std::fs::read_to_string(targets_path) {
        Ok(text) => text,
        Err(e) => {
            eprintln!("Can't open file {}: {}", targets_path, e);
            return 1;
        }
    };
    let config = saute_guided_config(
        kmer,
        secondary_kmer,
        args.extend_ends,
        args.protect_reference_ends,
        args.keep_subgraphs,
        args.min_count,
        args.fraction,
        args.word.min(16),
        args.gap_open,
        args.gap_extend,
        args.drop_off,
        args.kmer_complexity,
        args.max_fork_density,
        args.buf_length,
        ncores,
        args.not_aligned_len,
        args.not_aligned_count,
        args.aligned_count,
        args.max_path,
        args.target_coverage,
        args.min_hit_len,
        args.no_filter_by_reads,
        args.no_filter_by_pairs,
        args.secondary_kmer_threshold,
        args.remove_homopolymer_indels,
        args.homopolymer_len,
        args.homopolymer_ratio,
    );
    let base = match GuidedAssembler::from_reads_with_estimated_kmers(
        config,
        &mut reads,
        args.estimated_kmers as usize * 1_000_000,
        false,
    ) {
        Ok(base) => base,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    let mut assembler = match GuidedAssemblerNa::new(
        base,
        &targets_fasta,
        seed_prec,
        args.match_score,
        args.mismatch,
    ) {
        Ok(assembler) => assembler,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };
    if let Err(e) = assembler.assemble() {
        eprintln!("{}", e);
        return 1;
    }
    write_saute_outputs(
        &mut assembler.base,
        &mut output_writers,
        args.max_variants.unwrap_or(1000).max(0) as usize,
        args.use_ambiguous_na,
    )
}

fn saute_input_files(reads: &[String]) -> Vec<String> {
    let mut files = reads.to_vec();
    files.sort();
    let original_len = files.len();
    files.dedup();
    if files.len() != original_len {
        eprintln!("WARNING: duplicate input entries were removed from file list");
    }
    files
}

fn validate_saute_common(
    cores: i32,
    fraction: f64,
    min_count: i32,
    vector_percent: f64,
    target_coverage: f64,
    min_hit_len: Option<i32>,
    estimated_kmers: i32,
) -> Result<(), String> {
    if cores < 0 {
        return Err("Value of --cores must be >= 0".to_string());
    }
    if fraction >= 1.0 {
        return Err(
            "Value of --fraction must be < 1 (more than 0.25 is not recommended)".to_string(),
        );
    }
    if fraction < 0.0 {
        return Err("Value of --fraction must be >= 0".to_string());
    }
    if min_count <= 0 {
        return Err("Value of --min_count must be > 0".to_string());
    }
    if vector_percent > 1.0 {
        return Err("Value of --vector_percent  must be <= 1".to_string());
    }
    if vector_percent <= 0.0 {
        return Err("Value of --vector_percent  must be > 0".to_string());
    }
    if target_coverage > 1.0 {
        return Err("Value of --target_coverage  must be <= 1".to_string());
    }
    if target_coverage <= 0.0 {
        return Err("Value of --target_coverage  must be > 0".to_string());
    }
    if min_hit_len.is_some_and(|min_hit_len| min_hit_len <= 0) {
        return Err("Value of --min_hit_len must be > 0".to_string());
    }
    if estimated_kmers <= 0 {
        return Err("Value of --estimated_kmers must be > 0".to_string());
    }
    Ok(())
}

fn load_saute_reads(
    input_files: &[String],
    use_paired_ends: bool,
    ncores: usize,
    vector_percent: f64,
    estimated_kmers: usize,
) -> Result<Vec<crate::reads_getter::ReadPair>, String> {
    let output = crate::output::StdioOutput;
    let rg =
        ReadsGetter::new_with_ncores_and_output(input_files, use_paired_ends, ncores, &output)?;
    let mut reads = rg.reads().to_vec();
    if vector_percent < 1.0 {
        crate::reads_getter::clip_adapters_hash_counter_with_output(
            &mut reads,
            vector_percent,
            SAUTE_ADAPTER_MIN_COUNT,
            estimated_kmers * 1_000_000,
            false,
            ncores,
            &output,
        );
    } else {
        eprintln!("Adapters clip is disabled");
    }
    Ok(reads)
}

fn saute_read_len(reads: &[crate::reads_getter::ReadPair]) -> i32 {
    let total_seq: usize = reads
        .iter()
        .map(|read_pair| read_pair[0].total_seq() + read_pair[1].total_seq())
        .sum();
    let total_reads: usize = reads
        .iter()
        .map(|read_pair| read_pair[0].read_num() + read_pair[1].read_num())
        .sum();
    if total_reads == 0 {
        0
    } else {
        (total_seq as f64 / total_reads as f64 + 0.5) as i32
    }
}

fn saute_na_kmers(
    kmer: Option<i32>,
    secondary_kmer: Option<i32>,
    read_len: i32,
) -> Result<(usize, usize), String> {
    if let Some(kmer) = kmer {
        let secondary_kmer = secondary_kmer.expect("checked together");
        if kmer % 2 == 0 {
            return Err("Kmer must be an odd number".to_string());
        }
        if secondary_kmer > kmer || secondary_kmer % 2 == 0 {
            return Err("Secondary kmer must be an odd number smaller or equal kmer".to_string());
        }
        if kmer <= 0 || secondary_kmer <= 0 {
            return Err("Kmer lengths must be > 0".to_string());
        }
        return Ok((kmer as usize, secondary_kmer as usize));
    }

    let mut kmer = read_len / 2;
    if kmer % 2 == 0 {
        kmer -= 1;
    }
    let mut secondary_kmer = read_len / 5;
    if secondary_kmer % 2 == 0 {
        secondary_kmer -= 1;
    }
    secondary_kmer = secondary_kmer.max(21);
    if secondary_kmer > kmer {
        return Err("Automatic kmer selection failed. Use --kmer --secondary_kmer".to_string());
    }
    Ok((kmer as usize, secondary_kmer as usize))
}

fn saute_prot_kmers(
    kmer: Option<i32>,
    secondary_kmer: Option<i32>,
    read_len: i32,
) -> Result<(usize, usize), String> {
    if let Some(kmer) = kmer {
        let secondary_kmer = secondary_kmer.expect("checked together");
        if kmer % 2 == 0 || kmer % 3 != 0 {
            return Err("Kmer must be an odd number divisible by 3".to_string());
        }
        if secondary_kmer > kmer || secondary_kmer % 2 == 0 || secondary_kmer % 3 != 0 {
            return Err(
                "Secondary kmer must be an odd number divisible by 3 smaller or equal kmer"
                    .to_string(),
            );
        }
        if kmer <= 0 || secondary_kmer <= 0 {
            return Err("Kmer lengths must be > 0".to_string());
        }
        return Ok((kmer as usize, secondary_kmer as usize));
    }

    let mut kmer = read_len / 2;
    if kmer % 2 == 0 {
        kmer -= 1;
    }
    while kmer % 3 != 0 && kmer > 3 {
        kmer -= 2;
    }
    let mut secondary_kmer = read_len / 5;
    if secondary_kmer % 2 == 0 {
        secondary_kmer -= 1;
    }
    while secondary_kmer % 3 != 0 && secondary_kmer > 3 {
        secondary_kmer -= 2;
    }
    secondary_kmer = secondary_kmer.max(21);
    if secondary_kmer > kmer {
        return Err("Automatic kmer selection failed. Use --kmer --secondary_kmer".to_string());
    }
    Ok((kmer as usize, secondary_kmer as usize))
}

fn saute_prot_word_size(word: i32) -> i32 {
    let mut word = word.min(15);
    word -= word % 3;
    word
}

#[allow(clippy::too_many_arguments)]
fn saute_guided_config(
    kmer: usize,
    secondary_kmer: usize,
    extend_ends: bool,
    protect_ends: bool,
    keep_subgraphs: bool,
    min_count: i32,
    fraction: f64,
    word_size: i32,
    gap_open: i32,
    gap_extend: i32,
    drop_off: i32,
    kmer_complexity: i32,
    max_fork_density: f64,
    buf_length: i32,
    ncores: usize,
    not_aligned_len: i32,
    not_aligned_count: i32,
    aligned_count: i32,
    maxp: i32,
    target_coverage: f64,
    min_hit_len: Option<i32>,
    no_reads: bool,
    no_pairs: bool,
    secondary_kmer_threshold: i32,
    remove_homopolymer_indels: bool,
    homopolymer_len: i32,
    homopolymer_ratio: f64,
) -> GuidedAssemblerConfig {
    GuidedAssemblerConfig {
        kmer_len: kmer,
        secondary_kmer_len: secondary_kmer,
        extend_ends,
        protect_ends,
        keep_subgraphs,
        min_count: min_count as u32,
        fraction,
        graph_is_stranded: true,
        word_size: word_size.max(0) as usize,
        gap_open,
        gap_extend,
        drop_off,
        kmer_complexity: kmer_complexity.max(0) as usize,
        max_fork_density,
        buf_length: buf_length.max(0) as usize,
        ncores,
        not_aligned_len,
        not_aligned_count,
        aligned_count,
        maxp,
        target_coverage,
        min_hit_len: min_hit_len.unwrap_or(i32::MAX).max(1) as usize,
        no_reads,
        no_pairs,
        secondary_kmer_threshold,
        remove_homopolymer_indels,
        homopolymer_len: homopolymer_len.max(0) as usize,
        homopolymer_ratio,
    }
}

fn write_saute_outputs(
    assembler: &mut GuidedAssembler<'_>,
    output_writers: &mut SauteOutputWriters,
    max_variants: usize,
    use_ambiguous: bool,
) -> i32 {
    let all_variants = output_writers
        .all_variants_writer
        .as_mut()
        .map(|(_, writer)| writer);
    let selected_variants = output_writers
        .selected_variants_writer
        .as_mut()
        .map(|(_, writer)| writer);
    if let Err(e) = assembler.print_rslt(
        &mut output_writers.gfa_writer,
        all_variants,
        max_variants,
        selected_variants,
        use_ambiguous,
    ) {
        eprintln!("Can't write SAUTE output: {}", e);
        return 1;
    }
    if !flush_file_or_report(&mut output_writers.gfa_writer, &output_writers.gfa_path) {
        return 1;
    }
    if let Some((path, writer)) = output_writers.all_variants_writer.as_mut() {
        if !flush_file_or_report(writer, path) {
            return 1;
        }
    }
    if let Some((path, writer)) = output_writers.selected_variants_writer.as_mut() {
        if !flush_file_or_report(writer, path) {
            return 1;
        }
    }
    eprintln!("DONE");
    0
}

fn skesa_input_files(args: &SkesaArgs) -> Vec<String> {
    let _gzip_compat_flag = args.gz;
    let mut files = Vec::new();
    files.extend(args.reads.iter().cloned());
    files.extend(args.fasta.iter().cloned());
    files.extend(args.fastq.iter().cloned());
    files.sort();
    let original_len = files.len();
    files.dedup();
    if files.len() != original_len {
        eprintln!("WARNING: duplicate input entries were removed from file list");
    }
    files
}

fn run_skesa(args: &SkesaArgs, explicit_max_kmer: bool, no_subcommand_options: bool) -> i32 {
    let output = crate::output::StdioOutput;
    if args.version {
        println!("SKESA 2.5.1");
        return 0;
    }

    let input_files = skesa_input_files(args);

    if !args.sra_run.is_empty() {
        eprintln!("SRA input is not supported; use --reads with local FASTA/FASTQ files");
        return 1;
    }
    if args.hash_count {
        eprintln!(
            "--hash_count assembly mode is not yet parity-supported in skesa-rs; use the bundled C++ skesa for this mode"
        );
        return 1;
    }
    let _hash_find = args.hash_find;
    if input_files.is_empty() {
        if no_subcommand_options {
            let mut command = SkesaArgs::command();
            let _ = command.print_help();
            println!();
            return 0;
        }
        eprintln!("Provide some input reads");
        return 1;
    }
    if args.cores < 0 {
        eprintln!("Value of --cores must be >= 0");
        return 1;
    }
    if args.steps <= 0 {
        eprintln!("Value of --steps must be > 0");
        return 1;
    }
    if args.fraction >= 1.0 {
        eprintln!("Value of --fraction must be < 1 (more than 0.25 is not recommended)");
        return 1;
    }
    if args.fraction < 0.0 {
        eprintln!("Value of --fraction must be >= 0");
        return 1;
    }
    if args.max_snp_len < 0 {
        eprintln!("Value of --max_snp_len must be >= 0");
        return 1;
    }
    if args.kmer <= 0 {
        eprintln!("Value of --kmer must be > 0");
        return 1;
    }
    if args.kmer < 21 || args.kmer % 2 == 0 {
        eprintln!("Kmer must be an odd number >= 21");
        return 1;
    }
    if args.max_kmer < 0 || (explicit_max_kmer && args.max_kmer == 0) {
        eprintln!("Value of --max_kmer must be > 0");
        return 1;
    }
    if let Some(min_count) = args.min_count {
        if min_count <= 0 {
            eprintln!("Value of --min_count must be > 0");
            return 1;
        }
    }
    if let Some(max_kmer_count) = args.max_kmer_count {
        if max_kmer_count <= 0 {
            eprintln!("Value of --max_kmer_count must be > 0");
            return 1;
        }
    }
    if args.kmer as usize > crate::kmer::MAX_KMER {
        eprintln!("Not supported kmer length");
        return 1;
    }
    if args.max_kmer > 0 && args.max_kmer as usize > crate::kmer::MAX_KMER {
        eprintln!("Not supported kmer length");
        return 1;
    }
    if args.insert_size < 0 {
        eprintln!("Value of --insert_size must be >= 0");
        return 1;
    }
    if args.vector_percent > 1.0 {
        eprintln!("Value of --vector_percent  must be <= 1");
        return 1;
    }
    if args.vector_percent <= 0.0 {
        eprintln!("Value of --vector_percent  must be > 0");
        return 1;
    }
    if args.memory <= 0 {
        eprintln!("Value of --memory must be > 0");
        return 1;
    }
    if args.memory <= 2 {
        eprintln!("Memory provided is insufficient to do runs in 10 cycles for the read coverage. We find that 16 Gb for 20x coverage of a 5 Mb genome is usually sufficient");
        return 1;
    }
    if args.min_contig <= 0 {
        eprintln!("Value of --min_contig must be > 0");
        return 1;
    }

    // Load reads
    let ncores = resolve_cores(args.cores);
    let rg = match ReadsGetter::new_with_ncores_and_output(
        &input_files,
        args.use_paired_ends,
        ncores,
        &output,
    ) {
        Ok(rg) => rg,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };

    // Clip adapters (only clone if clipping is needed)
    let clipped;
    let reads_ref = if args.vector_percent < 1.0 {
        clipped = {
            let mut v = rg.reads().to_vec();
            crate::reads_getter::clip_adapters_with_output(
                &mut v,
                args.vector_percent,
                100,
                &output,
            );
            v
        };
        &clipped[..]
    } else {
        eprintln!("Adapters clip is disabled");
        rg.reads()
    };

    let raw_kmer_num: usize = reads_ref
        .iter()
        .map(|read_pair| {
            read_pair[0].kmer_num(args.kmer as usize) + read_pair[1].kmer_num(args.kmer as usize)
        })
        .sum();
    if raw_kmer_num == 0 {
        eprintln!("Reads are too short for selected minimal kmer length");
        return 1;
    }
    if let Err(e) = crate::sorted_counter::sorted_counter_plan(
        raw_kmer_num,
        reads_ref.len(),
        args.kmer as usize,
        args.memory as usize,
    ) {
        eprintln!("{}", e);
        return 1;
    }

    let min_count = args.min_count.unwrap_or(2) as usize;
    let max_kmer_count = args.max_kmer_count.unwrap_or(10) as usize;
    let estimate_min_count = args.min_count.is_none() && args.max_kmer_count.is_none();

    let params = AssemblerParams {
        min_kmer: args.kmer as usize,
        max_kmer: args.max_kmer as usize,
        steps: args.steps as usize,
        fraction: args.fraction,
        max_snp_len: args.max_snp_len as usize,
        min_count,
        estimate_min_count,
        max_kmer_count,
        force_single_reads: args.force_single_ends,
        insert_size: args.insert_size as usize,
        allow_snps: args.allow_snps,
        ncores,
        memory_gb: args.memory as usize,
        single_pass_counter: args.single_pass_counter,
        retain_all_iterations: args.all.is_some(),
        retain_all_graphs: args.hist.is_some()
            || args.dbg_out.is_some()
            || args.all.is_some()
            || args.allow_snps,
    };

    let seeds = match load_seed_fasta(args.seeds.as_deref()) {
        Ok(seeds) => seeds,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };

    let result = assembler::run_assembly_with_output(reads_ref, &params, &seeds, &output);

    // Output contigs
    let min_contig = args.min_contig as usize;
    let first_graph = result.graphs.first();

    if let Some(ref path) = args.contigs_out {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        if let Some((kmer_len, ref kmers)) = first_graph {
            if let Err(e) = contig_output::write_contigs_with_abundance(
                &mut writer,
                &result.contigs,
                kmers,
                *kmer_len,
                min_contig,
            ) {
                eprintln!("Can't write to file {}: {}", path, e);
                return 1;
            }
        } else if let Err(e) =
            contig_output::write_contigs(&mut writer, &result.contigs, min_contig)
        {
            eprintln!("Can't write to file {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    } else {
        let stdout = std::io::stdout();
        let mut writer = BufWriter::new(stdout.lock());
        if let Some((kmer_len, ref kmers)) = first_graph {
            if let Err(e) = contig_output::write_contigs_with_abundance(
                &mut writer,
                &result.contigs,
                kmers,
                *kmer_len,
                min_contig,
            ) {
                eprintln!("Write failed: {}", e);
                return 1;
            }
        } else if let Err(e) =
            contig_output::write_contigs(&mut writer, &result.contigs, min_contig)
        {
            eprintln!("Write failed: {}", e);
            return 1;
        }
        if !flush_stdout_or_report(&mut writer) {
            return 1;
        }
    }

    // GFA output
    if let Some(ref path) = args.gfa_out {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        if let Err(e) = crate::gfa::write_gfa(&mut writer, &result.contigs, min_contig) {
            eprintln!("Can't write GFA to {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    if let Some(ref path) = args.all {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        if let Err(e) = contig_output::write_all_iterations(
            &mut writer,
            &result,
            args.allow_snps,
            !seeds.is_empty(),
        ) {
            eprintln!("Can't write to file {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    if let Some(ref path) = args.hist {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        for (kmer_len, kmers) in &result.graphs {
            let bins = crate::sorted_counter::get_bins(kmers);
            for (count, freq) in bins {
                if let Err(e) = writeln!(writer, "{}\t{}\t{}", kmer_len, count, freq) {
                    eprintln!("Can't write to file {}: {}", path, e);
                    return 1;
                }
            }
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    if let Some(ref path) = args.connected_reads {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        let mut num = 0usize;
        let mut read_iter = result.connected_reads.string_iter();
        while !read_iter.at_end() {
            num += 1;
            if let Err(e) = writeln!(writer, ">ConnectedRead_{}\n{}", num, read_iter.get()) {
                eprintln!("Can't write to file {}: {}", path, e);
                return 1;
            }
            read_iter.advance();
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    // DBG output: SKESA's assembler writes sorted graph records.
    if let Some(ref path) = args.dbg_out {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        for (_, kmers) in &result.graphs {
            if let Err(e) = crate::graph_io::write_sorted_graph(&mut writer, kmers, true) {
                eprintln!("Can't write to file {}: {}", path, e);
                return 1;
            }
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    eprintln!("DONE");
    0
}

fn load_seed_fasta(path: Option<&str>) -> Result<Vec<String>, String> {
    let Some(path) = path else {
        return Ok(Vec::new());
    };

    let text =
        std::fs::read_to_string(path).map_err(|e| format!("Can't open file {}: {}", path, e))?;
    if text.is_empty() {
        eprintln!("Empty fasta file for seeds");
        return Ok(Vec::new());
    }
    if !text.starts_with('>') {
        return Err(format!("Invalid fasta file format in {}", path));
    }

    let mut seeds = Vec::new();
    for record in text[1..].split('>') {
        let Some(first_ret) = record.find('\n') else {
            return Err(format!("Invalid fasta file format in {}", path));
        };
        let mut sequence = record[first_ret + 1..].replace('\n', "");
        if sequence.ends_with('\r') {
            sequence.pop();
        }
        if sequence.chars().any(|c| !"ACGTYRWSKMDVHBN".contains(c)) {
            return Err(format!("Invalid fasta file format in {}", path));
        }
        seeds.push(sequence);
    }

    Ok(seeds)
}

fn kmercounter_input_files(args: &KmercounterArgs) -> Vec<String> {
    let mut files = args.reads.clone();
    files.sort();
    let original_len = files.len();
    files.dedup();
    if files.len() != original_len {
        eprintln!("WARNING: duplicate input entries were removed from file list");
    }
    files
}

fn print_kmercounter_help_stderr() {
    let mut command = KmercounterArgs::command();
    let _ = command.write_help(&mut std::io::stderr());
    eprintln!();
}

fn run_kmercounter(args: &KmercounterArgs, no_subcommand_options: bool) -> i32 {
    let output = crate::output::StdioOutput;
    if args.version {
        println!("kmercounter 2.1.1");
        return 0;
    }
    let input_files = kmercounter_input_files(args);
    if !args.sra_run.is_empty() {
        eprintln!("SRA input is not supported; use --reads with local FASTA/FASTQ files");
        return 1;
    }
    if input_files.is_empty() {
        if no_subcommand_options {
            let mut command = KmercounterArgs::command();
            let _ = command.print_help();
            println!();
            return 0;
        }
        eprintln!("Provide some input reads");
        print_kmercounter_help_stderr();
        return 1;
    }
    if args.cores < 0 {
        eprintln!("Value of --cores must be >= 0");
        return 1;
    }
    if args.kmer <= 0 {
        eprintln!("Value of --kmer must be > 0");
        return 1;
    }
    if args.kmer as usize > crate::kmer::MAX_KMER {
        eprintln!("Not supported kmer length");
        return 1;
    }
    if args.min_count <= 0 {
        eprintln!("Value of --min_count must be > 0");
        return 1;
    }
    if args.vector_percent > 1.0 {
        eprintln!("Value of --vector_percent  must be <= 1");
        return 1;
    }
    if args.vector_percent <= 0.0 {
        eprintln!("Value of --vector_percent  must be > 0");
        return 1;
    }
    if args.estimated_kmers <= 0 {
        eprintln!("Value of --estimated_kmers must be > 0");
        return 1;
    }

    // Load reads
    let ncores = resolve_cores(args.cores);
    let rg = match ReadsGetter::new_with_ncores_and_output(&input_files, false, ncores, &output) {
        Ok(rg) => rg,
        Err(e) => {
            eprintln!("{}", e);
            return 1;
        }
    };

    // Clip adapters (only clone reads if clipping is needed)
    let clipped;
    let reads_ref = if args.vector_percent < 1.0 {
        clipped = {
            let mut v = rg.reads().to_vec();
            crate::reads_getter::clip_adapters_with_output(
                &mut v,
                args.vector_percent,
                15,
                &output,
            );
            v
        };
        &clipped[..]
    } else {
        eprintln!("Adapters clip is disabled");
        rg.reads()
    };

    // Count k-mers
    let mb: usize = 1_000_000;
    let hash_table = kmer_counter::count_kmers_with_ncores(
        reads_ref,
        args.kmer as usize,
        args.min_count as usize,
        args.estimated_kmers as usize * mb,
        true, // is_stranded
        args.skip_bloom_filter,
        ncores,
    );

    // Text output
    if let Some(ref path) = args.text_out {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);
        if let Err(e) = kmer_output::write_text_output(&mut writer, &hash_table, args.kmer as usize)
        {
            eprintln!("Can't write to file {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    // Histogram output
    if let Some(ref path) = args.hist {
        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let bins = hash_table.get_bins();
        let mut writer = BufWriter::new(file);
        if let Err(e) = kmer_output::write_histogram(&mut writer, &bins) {
            eprintln!("Can't write to file {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    // DBG output: write SKESA's hash graph file format.
    if let Some(ref path) = args.dbg_out {
        let mut sorted_kmers = crate::sorted_counter::count_kmers_sorted_with_output(
            reads_ref,
            args.kmer as usize,
            args.min_count as usize,
            32,
            &output,
        );
        crate::sorted_counter::get_branches_with_output(
            &mut sorted_kmers,
            args.kmer as usize,
            &output,
        );

        let file = match File::create(path) {
            Ok(f) => f,
            Err(e) => {
                eprintln!("Can't open file {}: {}", path, e);
                return 1;
            }
        };
        let mut writer = BufWriter::new(file);

        if let Err(e) = crate::hash_graph_output::write_hash_graph(
            &mut writer,
            reads_ref,
            &sorted_kmers,
            args.kmer as usize,
            !args.no_strand_info,
        ) {
            eprintln!("Can't write to file {}: {}", path, e);
            return 1;
        }
        if !flush_file_or_report(&mut writer, path) {
            return 1;
        }
    }

    eprintln!("DONE");
    0
}

pub fn run_cli_from<I, T>(args: I) -> i32
where
    I: IntoIterator<Item = T>,
    T: Into<std::ffi::OsString> + Clone,
{
    // Honor SKESA_RS_RLIMIT_GB before any allocation-heavy work, so a tight
    // cap fires early during dev/testing instead of after we've already
    // grabbed memory.
    crate::rlimit::apply_from_env();

    let argv: Vec<std::ffi::OsString> = args.into_iter().map(Into::into).collect();
    let no_subcommand = argv.len() == 1;
    let selected_command = argv.get(1).and_then(|arg| arg.to_str());
    let skesa_selected = no_subcommand || selected_command.is_some_and(|arg| arg == "skesa");
    let upstream_tool_selected = no_subcommand
        || selected_command.is_some_and(|arg| {
            matches!(
                arg,
                "skesa"
                    | "kmercounter"
                    | "saute"
                    | "saute-prot"
                    | "saute_prot"
                    | "gfa-connector"
                    | "gfa_connector"
            )
        });
    if upstream_tool_selected {
        for arg in &argv {
            eprint!("{} ", arg.to_string_lossy());
        }
        eprintln!("\n");
    }
    if no_subcommand {
        let mut command = SkesaArgs::command();
        let _ = command.print_help();
        println!();
        return 0;
    }
    let skesa_explicit_max_kmer = skesa_selected
        && argv.iter().skip(2).any(|arg| {
            let arg = arg.to_string_lossy();
            arg == "--max_kmer"
                || arg == "--max-kmer"
                || arg.starts_with("--max_kmer=")
                || arg.starts_with("--max-kmer=")
        });
    let skesa_no_options = argv.len() == 2
        && argv
            .get(1)
            .and_then(|arg| arg.to_str())
            .is_some_and(|arg| arg == "skesa");
    let saute_no_options = argv.len() == 2
        && argv
            .get(1)
            .and_then(|arg| arg.to_str())
            .is_some_and(|arg| arg == "saute");
    let saute_prot_no_options = argv.len() == 2
        && argv
            .get(1)
            .and_then(|arg| arg.to_str())
            .is_some_and(|arg| arg == "saute-prot" || arg == "saute_prot");
    let gfa_connector_no_options = argv.len() == 2
        && argv
            .get(1)
            .and_then(|arg| arg.to_str())
            .is_some_and(|arg| arg == "gfa-connector" || arg == "gfa_connector");
    let kmercounter_no_options = argv.len() == 2
        && argv
            .get(1)
            .and_then(|arg| arg.to_str())
            .is_some_and(|arg| arg == "kmercounter");
    let cli = Cli::parse_from(argv);

    // Set rayon thread pool based on --cores if available
    let cores = match &cli.command {
        Commands::Skesa(args) => args.cores,
        Commands::Kmercounter(args) => args.cores,
        Commands::Saute(args) => args.cores,
        Commands::SauteProt(args) => args.cores,
        Commands::GfaConnector(args) => args.cores,
        Commands::Stats(_) => 0,
    };
    if cores >= 0 {
        warn_if_cores_reduced(cores);
        rayon::ThreadPoolBuilder::new()
            .num_threads(resolve_cores(cores))
            .build_global()
            .ok(); // ignore if already initialized
    }

    let exit_code = match &cli.command {
        Commands::Skesa(args) => run_skesa(args, skesa_explicit_max_kmer, skesa_no_options),
        Commands::Kmercounter(args) => run_kmercounter(args, kmercounter_no_options),
        Commands::Saute(args) => run_saute(args, saute_no_options),
        Commands::SauteProt(args) => run_saute_prot(args, saute_prot_no_options),
        Commands::GfaConnector(args) => run_gfa_connector(args, gfa_connector_no_options),
        Commands::Stats(args) => run_stats(args),
    };

    exit_code
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn load_saute_reads_uses_hash_counter_adapter_threshold() {
        let path = std::env::temp_dir().join(format!(
            "skesa_rs_saute_adapter_threshold_{}.fasta",
            std::process::id()
        ));
        let adapter = "ACGTACGTACGTACGTACG";
        let mut fasta = String::new();
        for idx in 0..20 {
            fasta.push_str(&format!(">r{idx}\n{adapter}TTTTTTTTTTTTTTTTTTTT\n"));
        }
        std::fs::write(&path, fasta).unwrap();

        let reads = load_saute_reads(&[path.to_string_lossy().into_owned()], false, 1, 0.5, 1)
            .expect("SAUTE reads should load");

        let remaining_reads: usize = reads
            .iter()
            .map(|read_pair| read_pair[0].read_num() + read_pair[1].read_num())
            .sum();
        assert_eq!(remaining_reads, 0);

        let _ = std::fs::remove_file(path);
    }
}
