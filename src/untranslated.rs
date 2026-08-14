//! Skeleton stubs for C++ SKESA functions not yet translated to Rust.
//!
//! Each submodule mirrors the origin C++ source file. Function names are
//! snake_case translations of the C++ names with an annotation comment giving
//! the original class/function and line number. Signatures are placeholder
//! approximations — argument types are `_a0, _a1, ...: ()` or `&[u8]` where
//! the intent is obvious, but every real port must revisit the signature.
//!
//! Bodies all `panic!("yet to be translated: ...")`. Use `grep -rn
//! "yet to be translated"` to find the next target.
//!
//! The bottom-up porting order (callees before callers) lives in
//! `analysis/skesa_port_order_annotated.csv` — start at the top.
//!
//! This module is deliberately gated on `#[allow(dead_code)]` so these stubs
//! do not produce warnings while they wait to be ported.

#![allow(
    dead_code,
    unused_variables,
    non_snake_case,
    clippy::too_many_arguments
)]

/// Stubs ported from `SKESA/DBGraph.hpp`.
pub mod db_graph_hpp {
    // CDBGraph ctors (DBGraph.hpp:51/59/68) — C++'s concrete sorted-counter
    // graph class. Rust splits this into `db_graph::DBGraph` as a trait plus
    // `db_graph::SortedDbGraph`, which borrows the existing `KmerCount` and
    // histogram state instead of owning a separate copied graph container.

    // PlusFraction / MinusFraction from DBGraph.hpp:181/185/433/437 ported to
    // db_graph::DBGraph::{plus_fraction, minus_fraction}; SortedDbGraph
    // overrides plus_fraction to read packed strand counts while the trait
    // default covers unstranded/incomplete graph implementations.
    // HistogramMinimum from DBGraph.hpp:281/526 ported to
    // db_graph::DBGraph::histogram_minimum (shared default method).

    // CDBHashGraph ctors (DBGraph.hpp:309/320) — C++'s concrete hash-counter
    // graph. Rust's KmerHashCount / KmerHashCounter in concurrent_hash.rs own
    // the hash-graph state; no standalone CDBHashGraph struct is needed.

    // SetVisited / ClearHoldings / SetColor / GetColor (DBGraph.hpp:457-487) —
    // C++ stores per-node atomic visited/color bits inside the kmer count
    // slot. Rust graph traversal tracks visited/temporary/multicontig state
    // externally via `Vec<AtomicU8>` inside `assemble_contigs_with_visited`.
    // Color bits have no current Rust consumer. Revisit when a concrete graph
    // consumer needs them.
}

/// Stubs ported from `SKESA/LargeInt.hpp`.
pub mod large_int_hpp {
    // getName from LargeInt.hpp:124 ported to LargeInt::type_name (returns
    // e.g. "LargeInt<2>"). Const generic N is known at monomorphisation so no
    // C++-style static buffer is required.
}

/// Stubs ported from `SKESA/assembler.hpp`.
pub mod assembler_hpp {
    // GetAssembledKmers from assembler.hpp:372 builds a kmer→contig map from
    // all contigs produced so far. The Rust equivalent is
    // `clean_reads::build_kmer_to_contig_map` (src/clean_reads.rs:25) which
    // takes the current contig list directly rather than reaching into
    // persistent CDBGAssembler state.

    // AssembledKmersJob from assembler.hpp:447 is the per-thread worker
    // backing GetAssembledKmers. Rust's build_kmer_to_contig_map
    // (src/clean_reads.rs:25) iterates contigs in a single pass with rayon
    // internals, rather than explicit per-thread jobs.

    // RemoveUsedReads / RemoveUsedPairs (assembler.hpp:658/673) are thin
    // parallel-dispatch wrappers around RemoveUsedReadsJob in C++. Rust-side
    // read cleaning happens inside `clean_reads::clean_reads` and parallelizes
    // over read-pair groups rather than keeping separate wrapper functions.

    // ImproveContigs from assembler.hpp:713 runs the per-iteration
    // improvement pass (connect overlapping, extend, clip, filter) between
    // graph iterations. Rust performs these steps inline inside run_assembly:
    // clip_new_seed_flanks → connect_and_extend_contigs →
    // merge_overlapping_contigs → filter_poorly_anchored →
    // stabilize_contig_directions. TRANSLATION_AUDIT_PLAN.md tracks the
    // remaining multi-iteration timing and behavior gaps.

    // ConverToSContigAndMarkVisited / …Job (assembler.hpp:806/845) convert a
    // contig list into SContig form while marking the consumed graph kmers
    // as visited. Rust splits that boundary: `mark_previous_contigs`
    // builds the prior-contig node-state vector, then
    // `assemble_contigs_with_visited` (src/graph_digger.rs:154) converts it
    // to `Vec<AtomicU8>` for seed assembly and skips already-covered graph
    // nodes. LinkedContig/ContigSequence are already the Rust SContig
    // equivalents, so there is no separate conversion job object.

    // AvailableMemory from assembler.hpp:859 inspects C++'s CDBGAssembler
    // member state (m_raw_reads, m_graphs, m_contigs, …) to compute remaining
    // memory for the next graph iteration. The Rust port's run_assembly is a
    // top-level function without persistent member state; it passes a flat
    // `memory_gb` down to `sorted_counter_plan` (src/sorted_counter.rs:90).
    // A faithful port requires an AssemblerState struct first; DEV-018 tracks
    // the current flat-budget behavior until multi-iteration parity lands.

    // CDBGAssembler<CDBHashGraph>::EstimateMaxKmer (assembler.hpp:937) is the
    // hash-graph specialization. DEV-010 tracks --hash_count being rejected
    // until the C++ hash-count assembly path is ported; this specialization is
    // deferred with the rest of hash_count mode.
    //
    // CDBGAssembler<CDBGraph>::GetGraph (assembler.hpp:956) has a Rust
    // equivalent in `assembler::build_graph` (src/assembler.rs:953). The
    // CDBHashGraph variant at :1000 is deferred with --hash_count mode.
}

/// Stubs ported from `SKESA/common_util.hpp`.
pub mod common_util_hpp {
    // RunThreads from common_util.hpp:71 has no single Rust boundary. Sorted
    // counter, read-cleaning, and assembly paths use rayon/scoped parallelism,
    // while the hash-counter path is currently serial and tracked in DEV-013.
    // There is intentionally no standalone thread-pool wrapper.

    // BSeq and TrueBSeq from common_util.hpp:303/311 ported to
    // read_holder::StringIterator::{b_seq, true_b_seq}.

    // CommomSeqLen from common_util.hpp:345 ported to
    // read_holder::common_seq_len (free function).

    // CKmerMap<V> from common_util.hpp:580 is replaced by
    // `kmer::KmerHashMap<V>`, which uses the SKESA-compatible `oahash`
    // hasher over the runtime-polymorphic `Kmer` enum.
}

/// Stubs ported from `SKESA/concurrenthash.hpp`.
pub mod concurrenthash_hpp {
    // All of C++ concurrenthash.hpp (CForwardList, CDeque, CHashMap,
    // SHashBlock, CKmerHashMap, CKmerHashCounter, and their internal
    // primitives NewNode / Emplace / PushFront / remove_if / Reset /
    // ResetChunk / FindOrInsert / IndexGet / InitCell / FindIndex /
    // next_available / …) is a hand-rolled lock-free concurrent hash map.
    //
    // The Rust port now represents the live hash counter with
    // `concurrent_hash::KmerHashCount` / `KmerHashCounter` wrappers
    // (src/concurrent_hash.rs). Supported SKESA precision uses blocked
    // `HashBucket<K>` storage with eight inline cells plus spill entries and
    // concrete `KmerN<N>` keys. Unsupported precision is rejected at
    // construction rather than falling back to boxed dynamic hash storage.
    //
    // The C++ internal primitives still have no direct Rust equivalents for
    // lock state and node allocation: Rust uses per-bucket `Mutex` locking and
    // append-backed `Vec` spill storage with reverse logical iteration rather
    // than C++ atomic status words and `CForwardList` nodes. Serial dynamic
    // rehashing is implemented in `KmerHashCount`; full C++ worker scheduling
    // remains tracked separately. Concrete architectural divergence, not a
    // missing port.
}

/// Stubs ported from `SKESA/counter.hpp`.
pub mod counter_hpp {
    // MergeSortedKmers from counter.hpp:487 is absorbed into
    // `sorted_counter::count_kmers_sorted`, which collects per-bucket
    // sorted/unique KmerCounts via rayon and merges those buckets with
    // `merge_sorted_from`. This preserves the pairwise sorted-merge shape of
    // C++'s iterative reduction while adapting storage ownership to Rust.
}

/// Stubs ported from `SKESA/gfa.hpp`.
pub mod gfa_hpp {
    // `SVarNum::ToString` is not a standalone Rust method because Rust GFA
    // variant output currently formats `VarNum` through the graph-printing
    // helpers that own the output order.

    // C++ `SegBase`/`SegSeq` storage is folded into `GfaSegment` fields:
    // `seq`, `forks`, `left_kmers`, and `right_kmers`. The k-mer evidence
    // vectors store typed `GfaKmerEvidence` keys rather than strings. The
    // corresponding `SegSeq::{RightExtend,LeftExtend,substr,ToString}`
    // operations live as direct `GfaSegment` vector mutations and path/print
    // helpers in src/gfa.rs rather than as a separate Rust deque wrapper.

    // `Path::CurrentPosition` lives in src/gfa.rs as
    // `GfaPath::current_position`.

    // `Path::StepRight` lives in src/gfa.rs as `GfaPath::step_right`.

    // `Path::StepLeft` lives in src/gfa.rs as `GfaPath::step_left`.

    // `Path::JumpToRightEnd` lives in src/gfa.rs as
    // `GfaPath::jump_to_right_end`.

    // `Path::JumpToLeftEnd` lives in src/gfa.rs as
    // `GfaPath::jump_to_left_end`.

    // `Path::Sequence` lives in src/gfa.rs as `GfaPath::sequence`.

    // `Path::LeftEnd` lives in src/gfa.rs as `GfaPath::left_end`.

    // `Path::RightEnd` lives in src/gfa.rs as `GfaPath::right_end`.

    // `Path::IntactPath` lives in src/gfa.rs as `GfaPath::intact_path`.

    // `RecalculateCopyInfo` lives in src/gfa.rs as
    // `GfaGraph::recalculate_copy_info`.

    // `CutToChunks` lives in src/gfa.rs as `GfaGraph::cut_to_chunks`.

    // `RemovePath` lives in src/gfa.rs as `GfaGraph::remove_path`.

    // `SplitInletsBeforeClip` lives in src/gfa.rs as
    // `GfaGraph::split_inlets_before_clip`.

    // `GenerateKmers` lives in src/gfa.rs as `GfaGraph::generate_kmers`.

    // `GenerateKmersAndScores` lives in src/gfa.rs as
    // `GfaGraph::generate_kmers_and_scores`.

    // `ExpandEdgeToMax` lives in src/gfa.rs as
    // `GfaGraph::expand_edge_to_max`.

    // `ExpandToMax` lives in src/gfa.rs as `GfaGraph::expand_to_max`.

    // `ExpandToFork` lives in src/gfa.rs as `GfaGraph::expand_to_fork`.

    // `Expand` lives in src/gfa.rs as `GfaGraph::expand`.

    // `NumberOfVariants` path counting lives in src/gfa.rs as
    // `GfaGraph::number_of_variants`.

    // `CheckConnections` lives in src/gfa.rs as `GfaGraph::check_connections`.

    // `RemoveLinksToSegment` lives in src/gfa.rs as
    // `GfaGraph::remove_links_to_segment`.

    // `LinkSegments` lives in src/gfa.rs as `GfaGraph::link_segments`.

    // `UnLinkSegments` lives in src/gfa.rs as `GfaGraph::unlink_segments`.

    // `TransferRightLinks` lives in src/gfa.rs as
    // `GfaGraph::transfer_right_links`.

    // `TransferLeftLinks` lives in src/gfa.rs as
    // `GfaGraph::transfer_left_links`.

    // `RemoveSegment` lives in src/gfa.rs as `GfaGraph::remove_segment`.

    // `PushSegmentBack` lives in src/gfa.rs as `GfaGraph::push_segment_back`.

    // `PushSegmentFront` lives in src/gfa.rs as `GfaGraph::push_segment_front`.

    // First-pass `CalculateChainLength` for the simplified vector-backed GFA
    // lives in src/gfa.rs as `GfaGraph::calculate_chain_length`.

    // First-pass `ClipToCodons` terminal codon-boundary clipping lives in
    // src/gfa.rs as `GfaGraph::clip_to_codons`.

    // `TranslateToAA` lives in src/gfa.rs as `GfaGraph::translate_to_aa`.

    // `SnpsToAmbig` lives in src/gfa.rs as `GfaGraph::snps_to_ambig`.

    // `RemoveHomopolymerIndels` lives in src/gfa.rs as
    // `GfaGraph::remove_homopolymer_indels`.

    // `RemoveShortChains` lives in src/gfa.rs as
    // `GfaGraph::remove_short_chains`.

    // `MergeRedundantDuplicates` lives in src/gfa.rs as
    // `GfaGraph::merge_redundant_duplicates`.

    // `RemoveRedundantPaths` lives in src/gfa.rs as
    // `GfaGraph::remove_redundant_paths`.

    // First-pass `AssignGroupNumber` and `SplitGroups` for the simplified
    // vector-backed GFA live in src/gfa.rs as
    // `GfaGraph::assign_group_number` and `GfaGraph::split_groups`.

    // First-pass `MergeSimpleLinks` for the simplified vector-backed GFA graph
    // lives in src/gfa.rs as `GfaGraph::merge_simple_links`.

    // `MergeForks` lives in src/gfa.rs as `GfaGraph::merge_forks`.

    // First-pass `MergeRedundantLinks` link deduplication plus chain-length
    // refresh lives in src/gfa.rs as `GfaGraph::merge_redundant_links`.

    // `CollapsFreeEnds` shared terminal-base compaction lives in src/gfa.rs as
    // `GfaGraph::collaps_free_ends`.

    // `LeftBranchSegments` and `RightBranchSegments` closure checks live in
    // src/gfa.rs as `GfaGraph::left_branch_segments` and
    // `GfaGraph::right_branch_segments`.

    // `RemoveHair` lives in src/gfa.rs as `GfaGraph::remove_hair` and
    // `GfaGraph::remove_hair_with_successors`.

    // `EnumerateSegments` is represented by the private
    // `GfaGraph::enumerate_segments` helper used by generated k-mer/coverage
    // methods in src/gfa.rs.

    // `CalculateCoverageAndEnumerateSegments` lives in src/gfa.rs as
    // `GfaGraph::calculate_coverage_and_enumerate_segments`.

    // `ExtendToFirstFork` lives in src/gfa.rs as
    // `GfaGraph::extend_to_first_fork`.

    // `PrintGFA` lives in src/gfa.rs as `GfaGraph::print_gfa`.

    // `PrintAllVariants` lives in src/gfa.rs as
    // `GfaGraph::print_all_variants`.

    // `PrintAllTranslatedVariants` lives in src/gfa.rs as
    // `GfaGraph::print_all_translated_variants`.

    // `PrintSelectedVariants` lives in src/gfa.rs as
    // `GfaGraph::print_selected_variants`.

    // First-pass `ScoreGraph` target-word scoring lives in src/gfa.rs as
    // `GfaGraph::score_graph`.

    /// `Spider` from `gfa.hpp:3009` (loc=11).
    pub fn spider() {
        panic!("yet to be translated: gfa.hpp:3009 Spider");
    }

    /// `Spider` from `gfa.hpp:3022` (loc=3).
    pub fn spider_v2() {
        panic!("yet to be translated: gfa.hpp:3022 Spider");
    }

    /// `DetectCycles` from `gfa.hpp:3028` (loc=15).
    pub fn detect_cycles() {
        panic!("yet to be translated: gfa.hpp:3028 DetectCycles");
    }

    /// `UpdateEndKmers` from `gfa.hpp:3051` (loc=33).
    pub fn update_end_kmers() {
        panic!("yet to be translated: gfa.hpp:3051 UpdateEndKmers");
    }

    /// `ResetEndKmers` from `gfa.hpp:3098` (loc=8).
    pub fn reset_end_kmers() {
        panic!("yet to be translated: gfa.hpp:3098 ResetEndKmers");
    }

    /// `EndsIntersect` from `gfa.hpp:3110` (loc=4).
    pub fn ends_intersect() {
        panic!("yet to be translated: gfa.hpp:3110 EndsIntersect");
    }

    /// `ConnectOneEnd` from `gfa.hpp:3118` (loc=43).
    pub fn connect_one_end() {
        panic!("yet to be translated: gfa.hpp:3118 ConnectOneEnd");
    }

    /// `CalculateDistanceToStartingEnds` from `gfa.hpp:3207` (loc=30).
    pub fn calculate_distance_to_starting_ends() {
        panic!("yet to be translated: gfa.hpp:3207 CalculateDistanceToStartingEnds");
    }

    /// `RemoveLooseEnds` from `gfa.hpp:3251` (loc=9).
    pub fn remove_loose_ends() {
        panic!("yet to be translated: gfa.hpp:3251 RemoveLooseEnds");
    }

    /// `MergeRedundantDuplicates` from `gfa.hpp:3265` (loc=9).
    pub fn merge_redundant_duplicates_v2() {
        panic!("yet to be translated: gfa.hpp:3265 MergeRedundantDuplicates");
    }

    /// `MergeForks` from `gfa.hpp:3278` (loc=18).
    pub fn merge_forks_v2() {
        panic!("yet to be translated: gfa.hpp:3278 MergeForks");
    }

    /// `Absorb` from `gfa.hpp:3313` (loc=78).
    pub fn absorb() {
        panic!("yet to be translated: gfa.hpp:3313 Absorb");
    }

    /// `SplitGroups` from `gfa.hpp:3423` (loc=21).
    pub fn split_groups_v2() {
        panic!("yet to be translated: gfa.hpp:3423 SplitGroups");
    }

    /// `OneRightStep` from `gfa.hpp:3469` (loc=57).
    pub fn one_right_step() {
        panic!("yet to be translated: gfa.hpp:3469 OneRightStep");
    }

    /// `BranchToRight` from `gfa.hpp:3565` (loc=4).
    pub fn branch_to_right() {
        panic!("yet to be translated: gfa.hpp:3565 BranchToRight");
    }

    /// `BranchToLeft` from `gfa.hpp:3573` (loc=4).
    pub fn branch_to_left() {
        panic!("yet to be translated: gfa.hpp:3573 BranchToLeft");
    }

    /// `CutOffLeft` from `gfa.hpp:3616` (loc=10).
    pub fn cut_off_left() {
        panic!("yet to be translated: gfa.hpp:3616 CutOffLeft");
    }

    /// `CutOffRight` from `gfa.hpp:3634` (loc=10).
    pub fn cut_off_right() {
        panic!("yet to be translated: gfa.hpp:3634 CutOffRight");
    }

    /// `UpdateLinks` from `gfa.hpp:3652` (loc=28).
    pub fn update_links() {
        panic!("yet to be translated: gfa.hpp:3652 UpdateLinks");
    }

    // `EnumerateCollection`, `SortCollection`, and `RemoveRedundantGraphs`
    // live in src/guided_assembly.rs as `GuidedAssembler` collection helpers.

    /// `RemoveSpiderSubGraphs` from `gfa.hpp:3780` (loc=17).
    pub fn remove_spider_sub_graphs() {
        panic!("yet to be translated: gfa.hpp:3780 RemoveSpiderSubGraphs");
    }

    /// `Reset` from `gfa.hpp:3812` (loc=4).
    pub fn reset() {
        panic!("yet to be translated: gfa.hpp:3812 Reset");
    }

    /// `GetBlock` from `gfa.hpp:3817` (loc=5).
    pub fn get_block() {
        panic!("yet to be translated: gfa.hpp:3817 GetBlock");
    }

    // `IndexToRead` lives in src/gfa.rs as `GraphCleaner::index_to_read`.

    // First-pass `GraphCleaner` construction through read indexing lives in
    // src/gfa.rs as `GraphCleaner`. Ported method boundaries include
    // `estimate_reads`, `color_kmers`, `color_kmers_job`, `clip_reads`,
    // `clip_reads_job`, `init_kmer_hash`, `kmer_hash_job`, `index_reads`, and
    // `index_reads_job`, first-pass `length_supported_by_reads`, and
    // first-pass `length_supported_by_pairs`, `align_reads`, and
    // `align_reads_job`, including same-pair bubble pruning.
    // `CheckAndClipReadLite`-style longest colored-span trimming now lives as
    // `GraphCleaner::check_and_clip_read_lite`; the support pass also has
    // first-pass unchecked-copy scheduling and calls
    // `GfaGraph::reduce_graph` with target-derived min length. Exact
    // `CBlockedIndex` storage/thread scheduling and high-level fixture parity
    // remain open.
}

/// Stubs ported from `SKESA/gfa_connector.cpp`.
pub mod gfa_connector_cpp {
    // ConnectContigsJob (gfa_connector.cpp:41) is the per-thread connector
    // worker for the gfa_connector binary. DEV-008 tracks gfa_connector as
    // unsupported until full spider/graph-cleaner parity is proven; Rust
    // `spider_graph::find_contig_connections` is a simplified library helper
    // that is not wired to the CLI and is not a 1-to-1 port of this job.
}

/// Stubs ported from `SKESA/glb_align.cpp`.
pub mod glb_align_cpp {
    // CCigar::BtopString, ToAlign, PrintAlign from glb_align.cpp:129/168/262
    // ported to Cigar::btop_string / to_align / print_align.

    // BackTrackBand from glb_align.cpp:310 is absorbed into the Rust
    // `constrained_lcl_align` shared by `band_align` and `vari_band_align`.

    // SRawMemory from glb_align.cpp:343/349 are raw `new[]/delete[]` buffer
    // allocators for alignment DP scratch space. The Rust port uses `Vec`s
    // inside `constrained_lcl_align`, so no separate allocator type exists.
}

/// Stubs ported from `SKESA/graphdigger.hpp`.
pub mod graphdigger_hpp {
    // SContig SNP-cluster manipulation helpers from graphdigger.hpp:
    //   RemoveShortUniqIntervals          (:182)
    //   ContractVariableIntervals         (:218)
    //   AllSameL / AllSameR               (:266, :292)
    //   IncludeRepeatsInVariableIntervals (:318)
    //   CombineSimilarContigs             (:350)
    //   GenerateKmersAndCleanSNPs         (:516)
    //
    // Rust's SNP pipeline (src/snp_discovery.rs + src/linked_contig.rs)
    // takes a different shape: `discover_snp` finds bubbles and
    // `connect_fragments` merges. The current SNP/indel fixtures cover simple
    // bubbles, adjacent SNPs, short indels, homopolymer indels, and
    // repeat-adjacent SNPs against C++ golden output. These C++ helper symbols
    // stay unmapped until there is a direct low-level port boundary for them.

    // MinKmerPosition and SelectMinDirection (graphdigger.hpp:858/940) are
    // combined into `assembler::stabilize_contig_directions`
    // (src/assembler.rs:911). The Rust version finds the minimum unique
    // canonical kmer and reverse-complements the contig in a single pass,
    // rather than exposing MinKmerPosition as a separate tuple-returning
    // accessor.

    // RotateCircularToMinKmer (graphdigger.hpp:947) finds a stable origin for
    // circular contigs by rotating so the minimum canonical kmer sits at
    // position 0. Rust implements this as
    // `assembler::rotate_circular_contig_to_min_kmer`; the FASTA writer emits
    // the already-rotated sequence and circular marker.

    // ConnectContigsJob (graphdigger.hpp:1510) is the per-thread worker for
    // ConnectAndExtendContigs. Rust implements the phase inside
    // `assembler::connect_and_extend_contigs` with rayon-parallel per-contig
    // extension jobs and atomic visited state instead of explicit job objects.

    // MostLikelySeq from graphdigger.hpp:1636 is a trivial two-line helper
    // (`base.nt + MostLikelyExtension(node, len-1)`). Rust callers of
    // `most_likely_extension_from` (src/paired_reads.rs:150) prepend the base
    // nucleotide at the call site rather than wrap it in a helper.

    // CheckAndClipReadLite (graphdigger.hpp:3260) ported as
    // clean_reads::check_and_clip_read_lite. The C++ form additionally
    // returns a uint8_t color (OR of node colors in the retained range)
    // used by GFA Connector's read-tagging; the Rust port returns just
    // the clipped read because per-node colors aren't tracked yet.

    // NewSeedsJob (graphdigger.hpp:3208) / ExtendContigsJob (graphdigger.hpp:3226)
    // are per-thread workers for GenerateNewSeeds and ConnectAndExtendContigs.
    // Rust maps them to rayon-parallel seed generation and per-contig extension
    // phases rather than keeping separate worker classes.
}

/// Stubs ported from `SKESA/guidedassembler.hpp`.
pub mod guidedassembler_hpp {
    // `PrintRslt` lives in src/guided_assembly.rs as
    // `GuidedAssembler::print_rslt`.

    // `Assemble` lives in src/guided_assembly.rs as
    // `GuidedAssembler::assemble_with`; Rust passes the C++ virtual target
    // reader/assembler job behavior as closures.

    // First-pass `CGuidedAssembler` constructor state, `CreateGraph`,
    // `CreateGraphHash` plus its GraphHashJob/GraphHashSortJob workers,
    // `ClearGraphHash` plus GraphHashClearJob, sequential `AssembleGraphs`
    // dispatch, and `CheckSeed` now live in src/guided_assembly.rs as
    // `GuidedAssembler`.
    // The nucleotide/protein `ReadTargets` parsers live there as
    // `GuidedAssemblerNa::read_targets_na_from_str` and
    // `GuidedAssemblerAa::read_targets_aa_from_str`. The shared `Assemble`
    // workflow, result printing, and `TranslateToAA` are first-pass ports. The
    // deterministic target-word setup loops at the start of
    // both `AssemblerJob` implementations are ported as `populate_target_words`
    // methods; the nucleotide/protein seed discovery and filtering blocks are
    // ported as graph-hash-backed `find_target_kmers_na`/`select_next_seed_na`
    // and `find_target_kmers_aa`/`select_next_seed_aa`; the seed boundary
    // not-aligned/penalty calculations are ported as `score_seed_boundary_na`
    // and `score_seed_boundary_aa`, with selected-seed extender input setup in
    // `prepare_seed_extension_na` and `prepare_seed_extension_aa`.
    // The nucleotide selected-seed extension block is partially ported as
    // `GuidedAssemblerNa::assemble_seed_na` / `extend_seed_na_side`, including
    // left/right `GuidedPathNa` traversal and `GuidedGraph` segment insertion.
    // The protein selected-seed extension block is partially ported as
    // `GuidedAssemblerAa::assemble_seed_aa`, `extend_seed_aa_side`, and
    // `extend_seed_fs_side`, including left/right `GuidedPathAa` or
    // `GuidedPathFs` traversal and codon-scaled seed accounting.
    // The selected-seed successor lookup now has first-pass secondary-kmer
    // fallback wiring, `GuidedAssembler::from_reads` counts both primary and
    // shorter secondary graphs from the same raw reads, and
    // `GuidedAssembler::print_rslt` writes GFA plus all/selected variant
    // streams. The NA/AA constructor-time dispatch through shared `Assemble`
    // now lives in `GuidedAssemblerNa::assemble` and
    // `GuidedAssemblerAa::assemble`; their first-pass `AssemblerJob` bodies are
    // shared with the focused per-target helpers as `assemble_targets_na_job`
    // and `assemble_targets_aa_job`. The selected-seed successor lookup now
    // propagates C++-shaped `fork_info` and secondary-kmer flags; full
    // GraphCleaner read/pair support beyond the promoted SAUTE/SAUTE-prot
    // golden fixtures is still open.

    // First-pass `CGuidedAssemblerAA::TranslateToAA` behavior lives in
    // `GuidedAssemblerAa::translate_results_to_aa`, which translates each
    // returned GFA graph through `GfaGraph::translate_to_aa`.
}

/// Stubs ported from `SKESA/guidedgraph.hpp`.
pub mod guidedgraph_hpp {
    // First-pass `CGuidedGraph` construction, `StartNewAssembly`,
    // `RemoveNotAlignedSegments`, `KnownRightAnchor`, `KnownLeftAnchor`,
    // `KnownRightNotAligned`, `KnownLeftNotAligned`, `CleanBranch`,
    // `RewindLeftBranch`, `RewindRightBranch`, `AddLeftSegment`,
    // `AddRightSegment`, `GetGFAGraph`, `Total`, `Size`, `StepRight`, and
    // `StepLeft` now live in src/guided_graph.rs. Remaining guided graph work
    // here still includes broader segment/link cleanup integration.
}

/// Stubs ported from `SKESA/guidedpath_naa.hpp`.
pub mod guidedpath_naa_hpp {
    // `SBranch`, `SBranchFS`, `SPathBase`, `SPathBaseKmer`, `SPathChunk`, the
    // shared `CGuidedPath` branch-stack helpers, first-pass `CGuidedPathNA`
    // nucleotide logic, first-pass `CGuidedPathAA` protein logic, and
    // first-pass `CGuidedPathFS` frameshift protein logic now live in
    // src/guided_path.rs. Full graph-successor/secondary-kmer integration is
    // still completed through the later guided graph/assembler rows.
}

/// Stubs ported from `SKESA/nuc_prot_align.hpp`.
pub mod nuc_prot_align_hpp {
    // The main C++ nucleotide-to-protein alignment primitives now have Rust
    // counterparts in src/nuc_prot_align.rs: `CigarNaToAa`,
    // `RawMemoryNaToAa`, `backtrack_na_to_aa`, and `lcl_align_na_to_aa`.
    // `~SRawMemoryNAtoAA` has no explicit Rust stub because the Vec-backed
    // buffers are released by ordinary Rust drop semantics.
}

/// Stubs ported from `SKESA/readsgetter.hpp`.
pub mod readsgetter_hpp {
    // ClipAdaptersFromReads_SortedCounter / ClipAdaptersFromReadsJob
    // (readsgetter.hpp:148/517) are per-thread worker functions in C++'s
    // adapter-clipping pipeline. The Rust port folds them into the single
    // `reads_getter::clip_adapters` function (src/reads_getter.rs:310) which
    // runs on rayon-parallelised read vectors.
    //
    // MaxCount (readsgetter.hpp:450) is inlined as `vector_percent * total_reads`
    // inside `clip_adapters` at reads_getter.rs:319-323.
    //
    // PrintAdapters (readsgetter.hpp:176) is a C++ diagnostic writer; Rust
    // emits adapter counts via direct `eprintln!` calls inside
    // `clip_adapters` rather than a dedicated writer helper.
    //
    // ReadJobInputs (readsgetter.hpp:612) is a boost::variant worker-input
    // struct. Rust passes reads as typed function arguments, so the wrapper
    // type isn't needed.

    // GetFromSRA / GetFromSRAJob from readsgetter.hpp:643/682 — SRA input is
    // explicitly unsupported in skesa-rs per README.md and DEV-002. Rust
    // rejects `--use_paired_ends` SRA accessions at CLI parse time instead.
}

/// Stubs ported from `SKESA/skesa.cpp`.
pub mod skesa_cpp {
    // PrintRslt (skesa.cpp:37, loc=188) is C++'s monolithic result-printing
    // function — handles --contigs_out, --hist, --all, --connected_reads,
    // --dbg_out, --gfa_out, and stats sections in one pass. The Rust port
    // splits these across dedicated writers in src/contig_output.rs,
    // src/kmer_output.rs, src/hash_graph_output.rs, src/graph_io.rs, and
    // src/gfa.rs, dispatched from the `run_skesa` flow in src/cli.rs.
    // DEV-019 tracks the graph-free `write_contigs` fallback that cannot
    // reproduce C++ abundance and variant scoring without a kmer graph.
}
