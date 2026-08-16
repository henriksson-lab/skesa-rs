//! # skesa-rs
//!
//! Rust port of NCBI's SKESA genome assembler.
//!
//! This crate provides both a command-line interface and a library API for
//! de-novo assembly of microbial genomes from short reads, plus SAUTE-style
//! target-guided assembly.
//!
//! Prefer [`api`] for stable library entry points. Lower-level modules remain
//! public where they are useful data structures or advanced building blocks,
//! but some translation/audit internals are available only with the
//! `unstable-internals` feature and may change while parity work continues.
//!
//! ## Library Usage
//!
//! ```no_run
//! use skesa_rs::api::{Assembler, ReadSet};
//!
//! let mut reads = ReadSet::new();
//! reads.add_single("ACGTACGTACGTACGTACGTACGT");
//!
//! let result = Assembler::new()
//!     .min_kmer(21)
//!     .assemble(reads.into_pairs(), &[]);
//! ```
//!
//! ## API Boundary
//!
//! The [`api`] module is the preferred stable entry point for embedding this
//! crate. Public lower-level modules expose useful data structures and advanced
//! building blocks for callers that need more control. Translation scaffolding
//! and audit-only internals are hidden by default; enable the
//! `unstable-internals` feature only for parity work or experiments that can
//! tolerate breaking changes.

// Core types
pub mod kmer;
pub mod large_int;
pub mod model;

// Data structures
pub mod bloom_filter;
pub mod concurrent_hash;
pub mod contig;
pub mod counter;
pub mod db_graph;
pub mod flat_counter;
pub mod histogram;
pub mod kmer_lookup;
pub mod read_holder;

// I/O
pub mod assembly_stats;
pub mod clean_reads;
#[cfg(feature = "cli")]
pub mod cli;
pub mod contig_output;
pub mod genetic_code;
pub mod gfa;
pub mod glb_align;
pub mod graph_io;
pub mod guided_assembly;
#[cfg(feature = "unstable-internals")]
pub mod guided_graph;
#[cfg_attr(not(feature = "unstable-internals"), allow(dead_code))]
#[cfg(not(feature = "unstable-internals"))]
mod guided_graph;
#[cfg(feature = "unstable-internals")]
pub mod guided_path;
#[cfg_attr(not(feature = "unstable-internals"), allow(dead_code))]
#[cfg(not(feature = "unstable-internals"))]
mod guided_path;
pub mod hash_graph_output;
pub mod kmer_output;
#[cfg(feature = "unstable-internals")]
pub mod linked_contig;
#[cfg_attr(not(feature = "unstable-internals"), allow(dead_code))]
#[cfg(not(feature = "unstable-internals"))]
mod linked_contig;
pub mod nuc_prot_align;
pub mod output;
pub mod paired_reads;
pub mod reads_getter;
pub mod snp_discovery;
pub mod spider_graph;

// Processing pipelines
pub mod assembler;
pub mod graph_digger;
pub mod kmer_counter;
#[cfg(feature = "cli")]
mod rlimit;
mod rss_probe;
pub mod sorted_counter;

// High-level builder API for library users
pub mod api;

// Panic-stub skeletons for C++ functions not yet ported. This is translation
// audit scaffolding, not stable library API.
#[cfg(feature = "unstable-internals")]
pub mod untranslated;
#[cfg(not(feature = "unstable-internals"))]
mod untranslated;
