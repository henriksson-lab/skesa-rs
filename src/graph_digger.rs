/// De Bruijn graph traversal and contig assembly.
///
/// Rust graph traversal modeled on SKESA's CDBGraphDigger from graphdigger.hpp.
///
/// This module implements the core graph traversal algorithm that:
/// 1. Finds unvisited k-mers as seeds
/// 2. Extends seeds left and right through the graph
/// 3. Handles forks using noise-to-signal ratio filtering
/// 4. Produces contigs as CContigSequence structures
///
/// The full implementation is complex (~3000 lines in C++). This initial version
/// provides the essential framework and will be expanded incrementally.
use crate::contig::{ContigSequence, ContigSequenceList, Variation};
use crate::counter::KmerCount;
use crate::kmer::{Kmer, KmerN, KmerNHashMap};
use crate::large_int::LargeInt;
use crate::model::BIN2NT;
use std::sync::atomic::{AtomicU8, AtomicUsize, Ordering};

static DEBUG_EXTENSION_TRACE_COUNTER: AtomicUsize = AtomicUsize::new(0);

const NODE_STATE_UNSET: u8 = 0;
const NODE_STATE_VISITED: u8 = 1;
const NODE_STATE_TEMP_HOLDING: u8 = 2;
const NODE_STATE_MULTI_CONTIG: u8 = 3;

fn debug_extension_trace_limit() -> Option<usize> {
    std::env::var("SKESA_DEBUG_EXTENSION_TRACE")
        .ok()
        .and_then(|s| s.parse::<usize>().ok())
}

fn debug_extension_trace_enabled(trace_id: usize) -> bool {
    debug_extension_trace_limit().is_some_and(|limit| trace_id < limit)
}

fn debug_extension_seed_target() -> Option<String> {
    std::env::var("SKESA_DEBUG_EXTENSION_SEED").ok()
}

fn debug_seed_trace_enabled() -> bool {
    std::env::var_os("SKESA_DEBUG_SEED_TRACE").is_some()
}

fn debug_seed_phase_enabled() -> bool {
    std::env::var_os("SKESA_DEBUG_SEED_PHASE").is_some()
}

fn debug_seed_phase_details_enabled() -> bool {
    std::env::var_os("SKESA_DEBUG_SEED_PHASE_DETAILS").is_some()
}

/// Atomically transition UNSET → VISITED. Returns true if this thread won
/// the CAS (i.e. it is now responsible for the node). Mirrors C++
/// `m_visited[node].Set(1, 0)` in `DBGraph::SetVisited` (DBGraph.hpp:204).
fn try_mark_node_visited(state: &AtomicU8) -> bool {
    state
        .compare_exchange(
            NODE_STATE_UNSET,
            NODE_STATE_VISITED,
            Ordering::AcqRel,
            Ordering::Relaxed,
        )
        .is_ok()
}

fn mark_node_visited(state: &AtomicU8) {
    let _ = state.compare_exchange(
        NODE_STATE_UNSET,
        NODE_STATE_VISITED,
        Ordering::AcqRel,
        Ordering::Relaxed,
    );
}

fn promote_node_multicontig(state: &AtomicU8) {
    state
        .fetch_update(Ordering::AcqRel, Ordering::Relaxed, |cur| {
            if cur != NODE_STATE_UNSET {
                Some(NODE_STATE_MULTI_CONTIG)
            } else {
                None
            }
        })
        .ok();
}

fn set_temp_holding(state: &AtomicU8) {
    let _ = state.compare_exchange(
        NODE_STATE_VISITED,
        NODE_STATE_TEMP_HOLDING,
        Ordering::AcqRel,
        Ordering::Relaxed,
    );
}

/// Parameters for the graph traversal algorithm
pub struct DiggerParams {
    /// Maximum noise-to-signal ratio for fork resolution
    pub fraction: f64,
    /// Maximum SNP length (dead-end length for trimming)
    pub jump: usize,
    /// Histogram minimum (`Valley`) for starting a new seed contig
    pub hist_min: usize,
    /// Minimum k-mer count for contig inclusion
    pub low_count: usize,
    /// Whether SNP/fork traversal is allowed during extension
    pub allow_snps: bool,
    /// Whether the underlying graph carries plus/minus strand information.
    /// Mirrors C++ `CDBGraph::GraphIsStranded()`: the GGT, ACC, and strand-
    /// balance Illumina filters in `FilterNeighbors` are no-ops on unstranded
    /// graphs.
    pub is_stranded: bool,
}

#[derive(Clone, Copy)]
pub(crate) struct SeedTestGraph<'a> {
    pub(crate) kmers: &'a KmerCount,
    pub(crate) kmer_len: usize,
    pub(crate) hist_min: usize,
}

impl Default for DiggerParams {
    fn default() -> Self {
        DiggerParams {
            fraction: 0.1,
            jump: 150,
            hist_min: 0,
            low_count: 2,
            allow_snps: false,
            is_stranded: true,
        }
    }
}

/// Assemble contigs from a sorted k-mer counter using the de Bruijn graph approach.
///
/// This compatibility-oriented implementation:
/// 1. Iterates over k-mers as seeds
/// 2. Extends each seed left and right through filtered graph successors
/// 3. Stops at hard forks unless SNP-aware traversal is explicitly enabled
/// 4. Tracks endpoints for later contig connection and overlap passes
///
/// The small de novo fixtures match C++ output, but full SKESA parity still
/// depends on broader `ImproveContigs`, SNP recovery, and repeat fixtures.
pub fn assemble_contigs(
    kmers: &mut KmerCount,
    kmer_len: usize,
    params: &DiggerParams,
) -> ContigSequenceList {
    assemble_contigs_with_visited(kmers, kmer_len, params, Vec::new(), None)
}

/// Assemble contigs with pre-visited k-mers (for iterative assembly).
/// pre_visited: k-mers already covered by previous iteration's contigs.
pub(crate) fn assemble_contigs_with_visited(
    kmers: &mut KmerCount,
    kmer_len: usize,
    params: &DiggerParams,
    pre_visited: Vec<u8>,
    test_graph: Option<SeedTestGraph<'_>>,
) -> ContigSequenceList {
    let size = kmers.size();
    let min_len_for_new_seeds = 3 * kmer_len;
    if size == 0 {
        return Vec::new();
    }

    // Build hash index for fast lookups during graph traversal
    kmers.build_hash_index();

    let use_oriented_seed_endpoints = pre_visited.is_empty();

    // Track graph-owned node state from previous iterations when provided.
    // C++ `CDBGraph::m_visited` is a `vector<SAtomic<uint8_t>>` (DBGraph.hpp:301)
    // — every load/store is atomic so multiple `NewSeedsJob` threads share it
    // safely. Mirror that with `Vec<AtomicU8>` here.
    let visited: Vec<AtomicU8> = if pre_visited.len() == size {
        pre_visited.into_iter().map(AtomicU8::new).collect()
    } else {
        (0..size).map(|_| AtomicU8::new(NODE_STATE_UNSET)).collect()
    };

    let mut contigs: Vec<ContigSequence> = crate::dispatch_kmer_precision!(kmer_len, |N| {
        generate_new_seeds_n::<N>(
            kmers,
            kmer_len,
            params,
            &visited,
            use_oriented_seed_endpoints,
            min_len_for_new_seeds,
        )
    });
    clear_temp_holdings(&visited);

    if debug_seed_phase_enabled() {
        let total = contigs.len();
        let len: usize = contigs
            .iter()
            .map(|contig| contig.len_max().saturating_sub(kmer_len).saturating_add(1))
            .sum();
        eprintln!("RUST_SEED Fragments before: {} {}", total, len);
    }

    crate::linked_contig::connect_fragments_from_contigs_with_graph(
        &mut contigs,
        kmer_len,
        Some(kmers),
    );

    if debug_seed_phase_enabled() {
        let total = contigs.len();
        let len: usize = contigs
            .iter()
            .map(|contig| contig.len_max().saturating_sub(kmer_len).saturating_add(1))
            .sum();
        eprintln!("RUST_SEED Fragments after connect: {} {}", total, len);
    }
    if debug_seed_phase_details_enabled() {
        let mut details: Vec<(usize, String)> = contigs
            .iter()
            .map(|contig| {
                let seq = contig.primary_sequence();
                let prefix_len = seq.len().min(30);
                let suffix_start = seq.len().saturating_sub(30);
                (
                    contig.len_max(),
                    format!(
                        "RUST_SEED after_connect len={} prefix={} suffix={}",
                        contig.len_max(),
                        &seq[..prefix_len],
                        &seq[suffix_start..]
                    ),
                )
            })
            .collect();
        details.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        for (_, line) in details.into_iter().take(25) {
            eprintln!("{}", line);
        }
    }

    finalize_new_seed_contigs(&mut contigs, kmers, kmer_len, &visited, test_graph);
    if debug_seed_phase_enabled() {
        let total = contigs.len();
        let len: usize = contigs.iter().map(ContigSequence::len_max).sum();
        eprintln!("RUST_SEED Seeds after finalize: {} {}", total, len);
    }
    // Note: BFS-based connect_contigs_through_graph is NOT called here in
    // initial seed assembly. C++ ConnectOverlappingContigs (graphdigger.hpp:
    // 2649) only joins contigs with direct k-mer-level sequence overlap;
    // BFS-finding-paths between endpoints over-extends through graph paths
    // C++ would not bridge. The overlap join above is the C++ equivalent.
    contigs
}

fn generate_new_seeds_n<const N: usize>(
    kmers: &KmerCount,
    kmer_len: usize,
    params: &DiggerParams,
    visited: &[AtomicU8],
    use_oriented_seed_endpoints: bool,
    min_len_for_new_seeds: usize,
) -> Vec<ContigSequence> {
    // Max kmer mask for shifting
    let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(kmer_len));

    // Mirror C++ `GenerateNewSeeds` (graphdigger.hpp:3163-3170): each thread
    // iterates over the kmer table and atomically claims unvisited seeds via
    // `SetVisited` (DBGraph.hpp:204). Threads accumulate into per-thread
    // contig lists which are merged after the parallel phase. The atomic
    // `visited` array ensures every kmer is claimed by at most one thread.
    use rayon::prelude::*;
    let size = kmers.size();
    (0..size)
        .into_par_iter()
        .fold(Vec::new, |mut local_contigs, seed_idx| {
            if visited[seed_idx].load(Ordering::Relaxed) != NODE_STATE_UNSET {
                return local_contigs;
            }

            let (seed_kmer_n, seed_count) = kmers.get_kmer_count_n::<N>(seed_idx);
            let total_count = (seed_count & 0xFFFFFFFF) as u32;
            if total_count < params.hist_min as u32 || total_count < params.low_count as u32 {
                return local_contigs;
            }

            if debug_seed_trace_enabled() {
                eprintln!(
                    "SEED_TRACE consider idx={} seed={} count={}",
                    seed_idx,
                    seed_kmer_n.to_kmer_string(kmer_len),
                    total_count
                );
            }

            // Atomically claim this seed kmer. Any other thread that observes
            // VISITED before reaching `try_mark_node_visited` will skip; the
            // CAS race is resolved here (only one thread can transition
            // UNSET -> VISITED).
            if !try_mark_node_visited(&visited[seed_idx]) {
                return local_contigs;
            }

            // Extend right with endpoint tracking
            let right_ext =
                extend_right_with_endpoint_n::<N>(kmers, &seed_kmer_n, kmer_len, &max_kmer, visited, params);
            // Extend left (extend revcomp to the right)
            let rc_seed = seed_kmer_n.revcomp(kmer_len);
            let left_ext =
                extend_right_with_endpoint_n::<N>(kmers, &rc_seed, kmer_len, &max_kmer, visited, params);

            // Combine: reverse(left) + seed_kmer + right
            let left_seq: Vec<char> = left_ext
                .sequence
                .iter()
                .rev()
                .map(|&c| crate::model::complement(c))
                .collect();
            let seed_str = seed_kmer_n.to_kmer_string(kmer_len);
            let mut full_seq: Vec<char> = left_seq;
            full_seq.extend(seed_str.chars());
            full_seq.extend(&right_ext.sequence);

            if debug_seed_trace_enabled() {
                let left_endpoint = left_ext
                    .last_kmer
                    .map(|k| k.to_kmer_string(kmer_len))
                    .unwrap_or_else(|| "-".to_string());
                let right_endpoint = right_ext
                    .last_kmer
                    .map(|k| k.to_kmer_string(kmer_len))
                    .unwrap_or_else(|| "-".to_string());
                let full_seq_str: String = full_seq.iter().collect();
                let prefix_len = full_seq_str.len().min(30);
                let suffix_start = full_seq_str.len().saturating_sub(30);
                eprintln!(
                    "SEED_TRACE assembled idx={} seed={} left_len={} right_len={} total_len={} left_denied={} right_denied={} prefix={} suffix={}",
                    seed_idx,
                    seed_str,
                    left_ext.sequence.len(),
                    right_ext.sequence.len(),
                    full_seq_str.len(),
                    left_endpoint,
                    right_endpoint,
                    &full_seq_str[..prefix_len],
                    &full_seq_str[suffix_start..]
                );
            }

            if full_seq.len() >= kmer_len {
                // Build contig -- if forks were detected, create multi-chunk sequence
                let mut contig = if right_ext.forks.is_empty() && left_ext.forks.is_empty() {
                    let mut c = ContigSequence::new();
                    c.insert_new_chunk_with(full_seq.clone());
                    c
                } else {
                    build_multi_chunk_contig(
                        &full_seq,
                        &right_ext.forks,
                        left_ext.sequence.len() + seed_str.len(),
                    )
                };
                // Record endpoint k-mers (denied nodes) for contig connection
                let precision = kmer_len.div_ceil(32);
                contig.right_endpoint = right_ext.last_kmer.map(|k| {
                    let rk = k.revcomp(kmer_len);
                    let canonical = if k < rk { k } else { rk };
                    canonical.as_words()[..precision].to_vec()
                });
                if use_oriented_seed_endpoints {
                    contig.right_endpoint_oriented = right_ext
                        .last_kmer
                        .map(|k| k.as_words()[..precision].to_vec());
                }
                contig.left_endpoint = left_ext.last_kmer.map(|k| {
                    // Left extension was done on revcomp, so the endpoint is in revcomp space
                    let rk = k.revcomp(kmer_len);
                    let canonical = if k < rk { k } else { rk };
                    canonical.as_words()[..precision].to_vec()
                });
                if use_oriented_seed_endpoints {
                    contig.left_endpoint_oriented = left_ext
                        .last_kmer
                        .map(|k| k.revcomp(kmer_len).as_words()[..precision].to_vec());
                }

                mark_contig_kmers(&full_seq, kmers, kmer_len, visited);

                if contig.left_endpoint.is_none()
                    && contig.right_endpoint.is_none()
                    && contig.len_min() < min_len_for_new_seeds
                {
                    for seq in collect_temp_holding_sequences(&contig, kmer_len) {
                        set_contig_kmers_state(
                            &seq,
                            kmers,
                            kmer_len,
                            visited,
                            NODE_STATE_TEMP_HOLDING,
                        );
                    }
                    if debug_seed_trace_enabled() {
                        eprintln!(
                            "SEED_TRACE temp_hold idx={} seed={} total_len={}",
                            seed_idx,
                            seed_str,
                            contig.len_max()
                        );
                    }
                } else {
                    local_contigs.push(contig);
                }
            } else if debug_seed_trace_enabled() {
                eprintln!(
                    "SEED_TRACE reject_short idx={} seed={} total_len={}",
                    seed_idx,
                    seed_str,
                    full_seq.len()
                );
            }
            local_contigs
        })
        .reduce(Vec::new, |mut a, b| {
            a.extend(b);
            a
        })
}

/// A successor candidate with its graph information
pub(crate) struct SuccessorCandidate {
    pub(crate) kmer: Kmer,     // the oriented (not canonical) next k-mer
    pub(crate) index: usize,   // index in the sorted k-mer array
    pub(crate) nt: u64,        // nucleotide added (0-3)
    pub(crate) abundance: u32, // k-mer count
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct SuccessorCandidateN<const N: usize> {
    pub(crate) kmer: KmerN<N>, // the oriented (not canonical) next k-mer
    pub(crate) index: usize,   // index in the sorted k-mer array
    pub(crate) nt: u64,        // nucleotide added (0-3)
    pub(crate) abundance: u32, // k-mer count
}

/// Find successors by checking all four nucleotide extensions directly against
/// the graph, matching the neighbor-existence test in C++
/// `CKmerCounter::GetBranchesJob`.
fn find_successors_direct(
    kmers: &KmerCount,
    current: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    _low_count: usize,
) -> Vec<SuccessorCandidate> {
    assert!(
        kmer_len <= 32,
        "long-k graph-digger callers must dispatch to compact successor helpers"
    );
    // Mirror C++ `DBGraph::GetNodeSuccessors` (DBGraph.hpp:249-267) which
    // consults the precomputed branch bitmask in the kmer count's high byte.
    // The bitmask was set by `sorted_counter::get_branches` (= C++
    // `GetBranchesJob`) which already excludes self-loop palindromes, so we
    // skip find() entirely for nts the bitmask says don't exist.
    //
    // Strand-aware nibble: bits 0..3 are successors when `current` is the
    // canonical/plus form, bits 4..7 are successors when `current` is the
    // minus form (= predecessors of canonical in the plus direction).
    let current_rc = current.revcomp(kmer_len);
    let is_minus = current_rc < *current;
    let current_canonical = if is_minus { current_rc } else { *current };
    let current_idx = kmers.find(&current_canonical);
    let mut successors = Vec::new();
    if current_idx >= kmers.size() {
        return successors;
    }

    let shifted = (current.shl(2)) & *max_kmer;
    let branch_info = (kmers.get_count(current_idx) >> 32) as u8;
    let branches = if is_minus {
        branch_info >> 4
    } else {
        branch_info & 0x0F
    };
    for nt in 0..4u64 {
        if branches != 0 && branches & (1 << nt) == 0 {
            continue;
        }
        let next = shifted + nt;
        let rnext = next.revcomp(kmer_len);
        let canonical = if next < rnext { next } else { rnext };
        let idx = kmers.find(&canonical);
        if idx < kmers.size() && (branches != 0 || idx != current_idx) {
            let count = kmers.get_count(idx);
            let total_count = (count & 0xFFFF_FFFF) as u32;
            successors.push(SuccessorCandidate {
                kmer: next,
                index: idx,
                nt,
                abundance: total_count,
            });
        }
    }

    successors
}

fn find_successors_direct_n<const N: usize>(
    kmers: &KmerCount,
    current: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    _low_count: usize,
) -> Vec<SuccessorCandidateN<N>> {
    let current_rc = current.revcomp(kmer_len);
    let is_minus = current_rc < *current;
    let current_canonical = if is_minus { current_rc } else { *current };
    let current_idx = kmers.find_n(&current_canonical);
    let mut successors = Vec::new();
    if current_idx >= kmers.size() {
        return successors;
    }

    let shifted = current.shl(2).bitand(max_kmer);
    let branch_info = (kmers.get_count(current_idx) >> 32) as u8;
    let branches = if is_minus {
        branch_info >> 4
    } else {
        branch_info & 0x0F
    };
    for nt in 0..4u64 {
        if branches != 0 && branches & (1 << nt) == 0 {
            continue;
        }
        let next = shifted.add_u64(nt);
        let rnext = next.revcomp(kmer_len);
        let canonical = if next < rnext { next } else { rnext };
        let idx = kmers.find_n(&canonical);
        if idx < kmers.size() && (branches != 0 || idx != current_idx) {
            let count = kmers.get_count(idx);
            let total_count = (count & 0xFFFF_FFFF) as u32;
            successors.push(SuccessorCandidateN {
                kmer: next,
                index: idx,
                nt,
                abundance: total_count,
            });
        }
    }

    successors
}

/// Find successors (backward compatibility alias)
fn find_all_successors(
    kmers: &KmerCount,
    current: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    low_count: usize,
) -> Vec<SuccessorCandidate> {
    find_successors_direct(kmers, current, kmer_len, max_kmer, low_count)
}

pub(crate) fn find_all_successors_n<const N: usize>(
    kmers: &KmerCount,
    current: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    low_count: usize,
) -> Vec<SuccessorCandidateN<N>> {
    find_successors_direct_n(kmers, current, kmer_len, max_kmer, low_count)
}

fn inflate_successors<const N: usize>(
    successors: Vec<SuccessorCandidateN<N>>,
    kmer_len: usize,
) -> Vec<SuccessorCandidate> {
    successors
        .into_iter()
        .map(|successor| SuccessorCandidate {
            kmer: successor.kmer.into_runtime(kmer_len),
            index: successor.index,
            nt: successor.nt,
            abundance: successor.abundance,
        })
        .collect()
}

/// Filter successors by abundance (noise-to-signal ratio). Mirrors the
/// low-abundance branch of C++ `FilterLowAbundanceNeighbors`
/// (graphdigger.hpp:1924-1946): stable-sort by abundance descending with
/// nucleotide as the secondary key, then (when `low_count == 1` and the
/// dominant successor is well-supported) drop trailing singletons, then
/// drop successors at or below `fraction × total` abundance.
fn filter_by_abundance(successors: &mut Vec<SuccessorCandidate>, fraction: f64, low_count: usize) {
    if successors.len() > 1 {
        successors.sort_by_key(|s| (std::cmp::Reverse(s.abundance), BIN2NT[s.nt as usize]));
        let total_abundance: u32 = successors.iter().map(|s| s.abundance).sum();
        // C++ singleton trim (graphdigger.hpp:1940-1943): when low_count == 1
        // and the dominant successor has > 5 support, peel off trailing
        // abundance-1 successors so they don't dilute the noise threshold.
        if low_count == 1 && successors[0].abundance > 5 {
            while successors.len() > 1 && successors.last().unwrap().abundance == 1 {
                successors.pop();
            }
        }
        let threshold = (fraction * total_abundance as f64) as u32;
        while successors.len() > 1 && successors.last().unwrap().abundance <= threshold {
            successors.pop();
        }
    }
}

fn filter_by_abundance_n<const N: usize>(
    successors: &mut Vec<SuccessorCandidateN<N>>,
    fraction: f64,
    low_count: usize,
) {
    if successors.len() > 1 {
        successors.sort_by_key(|s| (std::cmp::Reverse(s.abundance), BIN2NT[s.nt as usize]));
        let total_abundance: u32 = successors.iter().map(|s| s.abundance).sum();
        if low_count == 1 && successors[0].abundance > 5 {
            while successors.len() > 1 && successors.last().unwrap().abundance == 1 {
                successors.pop();
            }
        }
        let threshold = (fraction * total_abundance as f64) as u32;
        while successors.len() > 1 && successors.last().unwrap().abundance <= threshold {
            successors.pop();
        }
    }
}

/// Illumina GGT→GG[ACG] strand-bias filter (graphdigger.hpp:1794-1816).
/// When the graph is stranded and >1 successors exist, any successor whose
/// oriented k-mer ends in "GGT" is the likely-true target. Other successors
/// whose **minus-strand** count is below `factor × fraction × target_minus`
/// are dropped as reverse-strand artifacts. No-op when no GGT target exists
/// or when the target is low abundance.
fn filter_illumina_ggt(
    successors: &mut Vec<SuccessorCandidate>,
    kmers: &KmerCount,
    kmer_len: usize,
    fraction: f64,
    factor: f64,
) {
    if successors.len() < 2 {
        return;
    }
    let minus_count = |s: &SuccessorCandidate| -> f64 {
        let plus_frac = successor_plus_fraction(s, kmers, kmer_len);
        s.abundance as f64 * (1.0 - plus_frac)
    };
    // 2-bit encoding A=0 C=1 T=2 G=3 with low bits = last char (matches
    // `to_kmer_string`'s convention at large_int.rs:154-160). The last 3
    // characters live in bits 0..6:
    //   last     (bits 0-1) = T = 2
    //   2nd last (bits 2-3) = G = 3
    //   3rd last (bits 4-5) = G = 3
    // → expected pattern 0b11_11_10 = 0x3E.
    const GGT_TAIL: u64 = 0b11_11_10;
    let target_idx = successors
        .iter()
        .position(|s| kmer_len >= 3 && (s.kmer.as_words()[0] & 0x3F) == GGT_TAIL);
    let Some(target_idx) = target_idx else { return };
    if successors[target_idx].abundance <= 5 {
        return;
    }
    let am = minus_count(&successors[target_idx]);
    let threshold = factor * fraction * am;
    successors.retain(|s| minus_count(s) >= threshold);
}

fn filter_illumina_ggt_n<const N: usize>(
    successors: &mut Vec<SuccessorCandidateN<N>>,
    kmers: &KmerCount,
    kmer_len: usize,
    fraction: f64,
    factor: f64,
) {
    if successors.len() < 2 {
        return;
    }
    let minus_count = |s: &SuccessorCandidateN<N>| -> f64 {
        let plus_frac = successor_plus_fraction_n(s, kmers, kmer_len);
        s.abundance as f64 * (1.0 - plus_frac)
    };
    const GGT_TAIL: u64 = 0b11_11_10;
    let target_idx = successors
        .iter()
        .position(|s| kmer_len >= 3 && (s.kmer.as_words()[0] & 0x3F) == GGT_TAIL);
    let Some(target_idx) = target_idx else { return };
    if successors[target_idx].abundance <= 5 {
        return;
    }
    let am = minus_count(&successors[target_idx]);
    let threshold = factor * fraction * am;
    successors.retain(|s| minus_count(s) >= threshold);
}

/// Illumina ACC-based strand-noise filter (graphdigger.hpp:1838-1860).
/// Complement of the GGT filter, on the forward strand: when the most-likely
/// 3-base extension from a successor is "ACC", compare its plus-strand count
/// against other successors and drop plus-strand-depleted ones. Only runs
/// when `check_extension` is false OR the top successor is weak (≤ 5). Walks
/// 2 more steps via `find_all_successors` to form the 3-base probe.
fn filter_illumina_acc(
    successors: &mut Vec<SuccessorCandidate>,
    kmers: &KmerCount,
    kmer_len: usize,
    max_kmer: &Kmer,
    fraction: f64,
    factor: f64,
    low_count: usize,
    check_extension: bool,
) {
    if successors.len() < 2 {
        return;
    }
    if check_extension && successors[0].abundance > 5 {
        return;
    }
    let plus_count = |s: &SuccessorCandidate| -> f64 {
        let plus_frac = successor_plus_fraction(s, kmers, kmer_len);
        s.abundance as f64 * plus_frac
    };
    // `MostLikelySeq(suc, 3)` = `suc.nt + MostLikelyExtension(suc.node, 2)`.
    // We walk 2 more highest-abundance steps from the successor's kmer.
    let most_likely_3_bits = |s: &SuccessorCandidate| -> Option<u8> {
        let mut bits = s.nt as u8;
        let mut cur = s.kmer;
        for _ in 0..2 {
            let mut nexts = find_all_successors(kmers, &cur, kmer_len, max_kmer, low_count);
            if nexts.is_empty() {
                return None;
            }
            nexts.sort_by(|a, b| b.abundance.cmp(&a.abundance));
            bits = (bits << 2) | nexts[0].nt as u8;
            cur = nexts[0].kmer;
        }
        Some(bits)
    };
    const ACC_BITS: u8 = (0b00 << 4) | (0b01 << 2) | 0b01;
    let target_idx = successors
        .iter()
        .position(|s| most_likely_3_bits(s) == Some(ACC_BITS));
    let Some(target_idx) = target_idx else { return };
    if successors[target_idx].abundance <= 5 {
        return;
    }
    let ap = plus_count(&successors[target_idx]);
    let threshold = factor * fraction * ap;
    successors.retain(|s| plus_count(s) >= threshold);
}

fn filter_illumina_acc_n<const N: usize>(
    successors: &mut Vec<SuccessorCandidateN<N>>,
    kmers: &KmerCount,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    factor: f64,
    low_count: usize,
    check_extension: bool,
) {
    if successors.len() < 2 {
        return;
    }
    if check_extension && successors[0].abundance > 5 {
        return;
    }
    let plus_count = |s: &SuccessorCandidateN<N>| -> f64 {
        let plus_frac = successor_plus_fraction_n(s, kmers, kmer_len);
        s.abundance as f64 * plus_frac
    };
    let most_likely_3_bits = |s: &SuccessorCandidateN<N>| -> Option<u8> {
        let mut bits = s.nt as u8;
        let mut cur = s.kmer;
        for _ in 0..2 {
            let mut nexts = find_all_successors_n(kmers, &cur, kmer_len, max_kmer, low_count);
            if nexts.is_empty() {
                return None;
            }
            nexts.sort_by(|a, b| b.abundance.cmp(&a.abundance));
            bits = (bits << 2) | nexts[0].nt as u8;
            cur = nexts[0].kmer;
        }
        Some(bits)
    };
    const ACC_BITS: u8 = (0b00 << 4) | (0b01 << 2) | 0b01;
    let target_idx = successors
        .iter()
        .position(|s| most_likely_3_bits(s) == Some(ACC_BITS));
    let Some(target_idx) = target_idx else { return };
    if successors[target_idx].abundance <= 5 {
        return;
    }
    let ap = plus_count(&successors[target_idx]);
    let threshold = factor * fraction * ap;
    successors.retain(|s| plus_count(s) >= threshold);
}

fn filter_neighbors_with_factor(
    successors: &mut Vec<SuccessorCandidate>,
    kmers: &KmerCount,
    kmer_len: usize,
    max_kmer: &Kmer,
    fraction: f64,
    factor: f64,
    low_count: usize,
    check_extension: bool,
    is_stranded: bool,
) {
    filter_by_abundance(successors, fraction, low_count);
    if is_stranded {
        filter_illumina_ggt(successors, kmers, kmer_len, fraction, factor);
    }
    if check_extension && successors.len() > 1 && successors[0].abundance > 5 {
        let check_len = kmer_len.max(100);
        successors.retain(|s| {
            is_extendable(
                kmers,
                &s.kmer,
                s.nt,
                kmer_len,
                max_kmer,
                check_len,
                fraction,
                low_count,
                is_stranded,
            )
        });
    }
    if is_stranded {
        filter_illumina_acc(
            successors,
            kmers,
            kmer_len,
            max_kmer,
            fraction,
            factor,
            low_count,
            check_extension,
        );
        filter_by_strand_balance(successors, kmers, kmer_len, fraction, low_count);
    }
}

fn filter_neighbors_with_factor_n<const N: usize>(
    successors: &mut Vec<SuccessorCandidateN<N>>,
    kmers: &KmerCount,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    factor: f64,
    low_count: usize,
    check_extension: bool,
    is_stranded: bool,
) {
    filter_by_abundance_n(successors, fraction, low_count);
    if is_stranded {
        filter_illumina_ggt_n(successors, kmers, kmer_len, fraction, factor);
    }
    if check_extension && successors.len() > 1 && successors[0].abundance > 5 {
        let check_len = kmer_len.max(100);
        successors.retain(|s| {
            is_extendable_n(
                kmers,
                &s.kmer,
                s.nt,
                kmer_len,
                max_kmer,
                check_len,
                fraction,
                low_count,
                is_stranded,
            )
        });
    }
    if is_stranded {
        filter_illumina_acc_n(
            successors,
            kmers,
            kmer_len,
            max_kmer,
            fraction,
            factor,
            low_count,
            check_extension,
        );
        filter_by_strand_balance_n(successors, kmers, kmer_len, fraction, low_count);
    }
}

/// Filtered `CDBGraph::GetNodeSuccessors` equivalent without the reversible
/// back-step rejection. C++ `GetReversibleNodeSuccessorsF` uses this shape
/// when calculating fork metadata from forward and backward neighbor sets.
pub(crate) fn get_filtered_node_successors_f(
    kmers: &KmerCount,
    node: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
    check_extension: bool,
) -> Vec<SuccessorCandidate> {
    if kmer_len > 32 {
        return crate::dispatch_kmer_precision!(kmer_len, |N| {
            let node = KmerN::<N>::from_runtime(node);
            let max_kmer = KmerN::<N>::from_runtime(max_kmer);
            inflate_successors(
                get_filtered_node_successors_f_n::<N>(
                    kmers,
                    &node,
                    kmer_len,
                    &max_kmer,
                    fraction,
                    low_count,
                    is_stranded,
                    check_extension,
                ),
                kmer_len,
            )
        });
    }

    let mut neighbors = find_all_successors(kmers, node, kmer_len, max_kmer, low_count);
    filter_neighbors_with_factor(
        &mut neighbors,
        kmers,
        kmer_len,
        max_kmer,
        fraction,
        1.0,
        low_count,
        check_extension,
        is_stranded,
    );
    neighbors
}

pub(crate) fn get_filtered_node_successors_f_n<const N: usize>(
    kmers: &KmerCount,
    node: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
    check_extension: bool,
) -> Vec<SuccessorCandidateN<N>> {
    let mut neighbors = find_all_successors_n(kmers, node, kmer_len, max_kmer, low_count);
    filter_neighbors_with_factor_n(
        &mut neighbors,
        kmers,
        kmer_len,
        max_kmer,
        fraction,
        1.0,
        low_count,
        check_extension,
        is_stranded,
    );
    neighbors
}

/// Port of `CDBGraphDigger::GetReversibleNodeSuccessorsF` for the sorted
/// k-mer graph helpers used by SAUTE guided assembly.
pub(crate) fn get_reversible_node_successors_f(
    kmers: &KmerCount,
    node: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
    check_forward_extension: bool,
    check_backward_extension: bool,
) -> Vec<SuccessorCandidate> {
    if kmer_len > 32 {
        return crate::dispatch_kmer_precision!(kmer_len, |N| {
            let node = KmerN::<N>::from_runtime(node);
            let max_kmer = KmerN::<N>::from_runtime(max_kmer);
            inflate_successors(
                get_reversible_node_successors_f_n::<N>(
                    kmers,
                    &node,
                    kmer_len,
                    &max_kmer,
                    fraction,
                    low_count,
                    is_stranded,
                    check_forward_extension,
                    check_backward_extension,
                ),
                kmer_len,
            )
        });
    }

    let neighbors = get_filtered_node_successors_f(
        kmers,
        node,
        kmer_len,
        max_kmer,
        fraction,
        low_count,
        is_stranded,
        check_forward_extension,
    );

    for neighbor in &neighbors {
        let step_back = get_filtered_node_successors_f(
            kmers,
            &neighbor.kmer.revcomp(kmer_len),
            kmer_len,
            max_kmer,
            fraction,
            low_count,
            is_stranded,
            check_backward_extension,
        );
        if !step_back
            .iter()
            .any(|back| back.kmer == node.revcomp(kmer_len))
        {
            return Vec::new();
        }
    }

    neighbors
}

/// The Spider uses GetReversibleNodeSuccessors, whose strand and extension
/// filters use a different factor from the guided assembler's F variant.
pub(crate) fn get_spider_successors(
    kmers: &KmerCount,
    node: &Kmer,
    max_kmer: &Kmer,
    fraction: f64,
    stranded: bool,
) -> Vec<SuccessorCandidate> {
    let kmer_len = kmers.kmer_len();
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let node = KmerN::<N>::from_runtime(node);
        let max_kmer = KmerN::<N>::from_runtime(max_kmer);
        let neighbors = |node: &KmerN<N>| {
            let mut candidates = find_all_successors_n(kmers, node, kmer_len, &max_kmer, 0);
            filter_neighbors_with_factor_n(
                &mut candidates,
                kmers,
                kmer_len,
                &max_kmer,
                fraction,
                0.1,
                0,
                true,
                stranded,
            );
            candidates
        };
        let forward = neighbors(&node);
        let reverse = node.revcomp(kmer_len);
        if forward.iter().all(|successor| {
            neighbors(&successor.kmer.revcomp(kmer_len))
                .iter()
                .any(|candidate| candidate.kmer == reverse)
        }) {
            inflate_successors(forward, kmer_len)
        } else {
            Vec::new()
        }
    })
}

pub(crate) fn get_reversible_node_successors_f_n<const N: usize>(
    kmers: &KmerCount,
    node: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
    check_forward_extension: bool,
    check_backward_extension: bool,
) -> Vec<SuccessorCandidateN<N>> {
    let neighbors = get_filtered_node_successors_f_n(
        kmers,
        node,
        kmer_len,
        max_kmer,
        fraction,
        low_count,
        is_stranded,
        check_forward_extension,
    );

    for neighbor in &neighbors {
        let step_back = get_filtered_node_successors_f_n(
            kmers,
            &neighbor.kmer.revcomp(kmer_len),
            kmer_len,
            max_kmer,
            fraction,
            low_count,
            is_stranded,
            check_backward_extension,
        );
        if !step_back
            .iter()
            .any(|back| back.kmer == node.revcomp(kmer_len))
        {
            return Vec::new();
        }
    }

    neighbors
}

/// Strand-balance filter for stranded graphs. Removes successors with very
/// imbalanced plus/minus strand counts, matching C++ FilterNeighbors at
/// graphdigger.hpp:1862-1885.
///
/// Triggers only when at least one well-supported successor (abundance >=
/// low_count) has both strands represented (min(plus, minus) > 0.25).
/// Successors with abundance > 1 and minor-strand fraction below
/// 0.1 * fraction × major-strand fraction are dropped as Illumina
/// strand-bias artifacts. No-op on unstranded graphs because plus_fraction
/// is 0.5 throughout.
fn filter_by_strand_balance(
    successors: &mut Vec<SuccessorCandidate>,
    kmers: &KmerCount,
    kmer_len: usize,
    fraction: f64,
    low_count: usize,
) {
    if successors.len() < 2 {
        return;
    }
    let plus_frac = |s: &SuccessorCandidate| -> f64 { successor_plus_fraction(s, kmers, kmer_len) };
    let has_both = successors.iter().any(|s| {
        if s.abundance < low_count as u32 {
            return false;
        }
        let p = plus_frac(s);
        p.min(1.0 - p) > 0.25
    });
    if !has_both {
        return;
    }
    let strand_fraction = 0.1 * fraction;
    successors.retain(|s| {
        if s.abundance <= 1 {
            return true;
        }
        let p = plus_frac(s);
        let m = 1.0 - p;
        p.min(m) >= strand_fraction * p.max(m)
    });
}

fn filter_by_strand_balance_n<const N: usize>(
    successors: &mut Vec<SuccessorCandidateN<N>>,
    kmers: &KmerCount,
    kmer_len: usize,
    fraction: f64,
    low_count: usize,
) {
    if successors.len() < 2 {
        return;
    }
    let plus_frac =
        |s: &SuccessorCandidateN<N>| -> f64 { successor_plus_fraction_n(s, kmers, kmer_len) };
    let has_both = successors.iter().any(|s| {
        if s.abundance < low_count as u32 {
            return false;
        }
        let p = plus_frac(s);
        p.min(1.0 - p) > 0.25
    });
    if !has_both {
        return;
    }
    let strand_fraction = 0.1 * fraction;
    successors.retain(|s| {
        if s.abundance <= 1 {
            return true;
        }
        let p = plus_frac(s);
        let m = 1.0 - p;
        p.min(m) >= strand_fraction * p.max(m)
    });
}

fn successor_plus_fraction(
    successor: &SuccessorCandidate,
    kmers: &KmerCount,
    kmer_len: usize,
) -> f64 {
    let count = kmers.get_count(successor.index);
    let mut plus_frac = ((count >> 48) as u16) as f64 / u16::MAX as f64;
    if successor.kmer.revcomp(kmer_len) < successor.kmer {
        plus_frac = 1.0 - plus_frac;
    }
    plus_frac
}

fn successor_plus_fraction_n<const N: usize>(
    successor: &SuccessorCandidateN<N>,
    kmers: &KmerCount,
    kmer_len: usize,
) -> f64 {
    let count = kmers.get_count(successor.index);
    let mut plus_frac = ((count >> 48) as u16) as f64 / u16::MAX as f64;
    if successor.kmer.revcomp(kmer_len) < successor.kmer {
        plus_frac = 1.0 - plus_frac;
    }
    plus_frac
}

/// Check if a successor can extend for at least `min_len` steps.
/// Returns true if the path reaches the required length.
/// Uses a lightweight check that only follows the highest-abundance path.
fn is_extendable(
    kmers: &KmerCount,
    start: &Kmer,
    initial_nt: u64,
    kmer_len: usize,
    max_kmer: &Kmer,
    min_len: usize,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
) -> bool {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let start_n = KmerN::<N>::from_runtime(start);
        let max_kmer_n = KmerN::<N>::from_runtime(max_kmer);
        is_extendable_n::<N>(
            kmers,
            &start_n,
            initial_nt,
            kmer_len,
            &max_kmer_n,
            min_len,
            fraction,
            low_count,
            is_stranded,
        )
    })
}

fn is_extendable_n<const N: usize>(
    kmers: &KmerCount,
    start: &KmerN<N>,
    initial_nt: u64,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    min_len: usize,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
) -> bool {
    let total_len = min_len;
    let complement_nt = initial_nt ^ 0b10;
    let mut active_nodes = vec![(*start, 0usize)];
    let mut node_len: KmerNHashMap<N, usize> = KmerNHashMap::default();

    while let Some((node, len)) = active_nodes.pop() {
        if len == kmer_len {
            let mut step_back = find_all_successors_n(
                kmers,
                &node.revcomp(kmer_len),
                kmer_len,
                max_kmer,
                low_count,
            );
            filter_by_abundance_n(&mut step_back, fraction, low_count);
            if is_stranded {
                filter_illumina_ggt_n(&mut step_back, kmers, kmer_len, fraction, 0.1);
            }
            if !step_back.iter().any(|back| back.nt == complement_nt) {
                continue;
            }
        }

        if len == total_len {
            return true;
        }

        if len > kmer_len {
            let best = node_len.entry(node).or_insert(0);
            if len > *best {
                *best = len;
            } else {
                continue;
            }
        }

        let mut successors = find_all_successors_n(kmers, &node, kmer_len, max_kmer, low_count);
        filter_by_abundance_n(&mut successors, fraction, low_count);
        if is_stranded {
            filter_illumina_ggt_n(&mut successors, kmers, kmer_len, fraction, 0.1);
        }
        for suc in successors.into_iter().rev() {
            active_nodes.push((suc.kmer, len + 1));
        }
    }

    false
}

pub(crate) fn find_and_filter_successors_n<const N: usize>(
    kmers: &KmerCount,
    current: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    low_count: usize,
    _jump: usize,
    is_stranded: bool,
) -> Vec<SuccessorCandidateN<N>> {
    let mut successors = find_all_successors_n(kmers, current, kmer_len, max_kmer, low_count);

    filter_by_abundance_n(&mut successors, fraction, low_count);

    if is_stranded {
        filter_illumina_ggt_n(&mut successors, kmers, kmer_len, fraction, 0.1);
    }

    if successors.len() > 1 && successors[0].abundance > 5 {
        let check_len = kmer_len.max(100);
        let mut i = 0;
        while i < successors.len() {
            if is_extendable_n(
                kmers,
                &successors[i].kmer,
                successors[i].nt,
                kmer_len,
                max_kmer,
                check_len,
                fraction,
                low_count,
                is_stranded,
            ) {
                i += 1;
            } else {
                successors.remove(i);
            }
        }
    }

    if is_stranded {
        filter_illumina_acc_n(
            &mut successors,
            kmers,
            kmer_len,
            max_kmer,
            fraction,
            0.1,
            low_count,
            true,
        );
    }

    if is_stranded {
        filter_by_strand_balance_n(&mut successors, kmers, kmer_len, fraction, low_count);
    }

    successors
}

fn has_backward_reachability_n<const N: usize>(
    kmers: &KmerCount,
    node: &KmerN<N>,
    expected_predecessor: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    fraction: f64,
    low_count: usize,
    is_stranded: bool,
) -> bool {
    let rc = node.revcomp(kmer_len);
    let mut predecessors = find_all_successors_n(kmers, &rc, kmer_len, max_kmer, low_count);
    filter_by_abundance_n(&mut predecessors, fraction, low_count);
    if is_stranded {
        filter_illumina_ggt_n(&mut predecessors, kmers, kmer_len, fraction, 0.1);
    }
    if predecessors.len() > 1 && predecessors[0].abundance > 5 {
        let check_len = kmer_len.max(100);
        predecessors.retain(|p| {
            is_extendable_n(
                kmers,
                &p.kmer,
                p.nt,
                kmer_len,
                max_kmer,
                check_len,
                fraction,
                low_count,
                is_stranded,
            )
        });
    }
    if is_stranded {
        filter_illumina_acc_n(
            &mut predecessors,
            kmers,
            kmer_len,
            max_kmer,
            fraction,
            0.1,
            low_count,
            true,
        );
        filter_by_strand_balance_n(&mut predecessors, kmers, kmer_len, fraction, low_count);
    }

    if predecessors.len() != 1 {
        return false;
    }

    let pred_rc = predecessors[0].kmer.revcomp(kmer_len);
    pred_rc == *expected_predecessor
}

#[cfg(test)]
fn validate_reverse_snp(
    forward: &crate::snp_discovery::SnpResult,
    backward: &crate::snp_discovery::SnpResult,
    kmer_len: usize,
) -> bool {
    validate_reverse_snp_variants(&forward.variants, &backward.variants, kmer_len)
}

fn validate_reverse_snp_variants(
    forward: &[crate::contig::Variation],
    backward: &[crate::contig::Variation],
    kmer_len: usize,
) -> bool {
    // Mirrors C++ ExtendToRight (graphdigger.hpp:2592-2610). Backward variants
    // run RC(conv) → fork → RC(source), so to compare them with forward
    // variants we (a) RC each backward variant, (b) erase the first kmer_len
    // chars (the entry kmer of the backward walk, which on RC is the
    // convergence kmer), and (c) re-append the last kmer_len chars of
    // forward[0] (the convergence kmer in forward orientation). After the
    // transform both lists must hold the same bubble paths.
    let forward_max = forward.iter().map(|v| v.len()).max().unwrap_or(0);
    let backward_max = backward.iter().map(|v| v.len()).max().unwrap_or(0);
    if forward_max != backward_max {
        return false;
    }
    if forward.is_empty() || backward.is_empty() {
        return false;
    }
    let forward_first = &forward[0];
    if forward_first.len() < kmer_len {
        return false;
    }
    let conv_tail: Vec<char> = forward_first[forward_first.len() - kmer_len..].to_vec();

    let mut forward_variants = forward.to_vec();
    forward_variants.sort();

    let mut backward_variants: Vec<Vec<char>> = backward
        .iter()
        .filter_map(|variant| {
            // RC the backward variant.
            let rc: Vec<char> = variant
                .iter()
                .rev()
                .map(|&base| crate::model::complement(base))
                .collect();
            // Drop the first kmer_len chars (entry kmer on the backward walk).
            if rc.len() < kmer_len {
                return None;
            }
            let mut transformed: Vec<char> = rc[kmer_len..].to_vec();
            // Append forward convergence tail to produce a full forward-bubble path.
            transformed.extend_from_slice(&conv_tail);
            Some(transformed)
        })
        .collect();
    if backward_variants.len() != backward.len() {
        return false;
    }
    backward_variants.sort();

    forward_variants == backward_variants
}

/// Extend a k-mer to the right, following successors with fork resolution
/// and backward reachability checking.
/// Returns the extension sequence (NOT including the seed k-mer).
#[allow(dead_code)]
fn extend_right(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let start_n = KmerN::<N>::from_runtime(start_kmer);
        let max_n = KmerN::<N>::from_runtime(max_kmer);
        extend_right_n::<N>(kmers, &start_n, kmer_len, &max_n, visited, params)
    })
}

#[allow(dead_code)]
fn extend_right_n<const N: usize>(
    kmers: &KmerCount,
    start_kmer: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    let mut extension = Vec::new();
    let mut current = *start_kmer;
    let bin2nt = ['A', 'C', 'T', 'G'];

    loop {
        let successors = find_and_filter_successors_n(
            kmers,
            &current,
            kmer_len,
            max_kmer,
            params.fraction,
            params.low_count,
            params.jump,
            params.is_stranded,
        );

        if successors.is_empty() {
            break; // Dead end
        }

        // Take the strongest successor
        let suc = &successors[0];

        if successors.len() > 1 && !params.allow_snps {
            break;
        }

        if successors.len() == 1 && suc.abundance < params.low_count as u32 {
            break;
        }

        if successors.len() == 1
            && !has_backward_reachability_n(
                kmers,
                &suc.kmer,
                &current,
                kmer_len,
                max_kmer,
                params.fraction,
                params.low_count,
                params.is_stranded,
            )
        {
            break; // End of unique sequence before repeat
        }

        // Check if this k-mer is already visited
        if visited[suc.index].load(Ordering::Relaxed) != NODE_STATE_UNSET {
            break;
        }

        mark_node_visited(&visited[suc.index]);
        extension.push(bin2nt[suc.nt as usize]);
        current = suc.kmer;
    }

    extension
}

/// A fork detected during extension
pub(crate) struct ForkInfo {
    /// Position in the extension sequence where the fork occurs
    pub(crate) position: usize,
    /// Variant paths at this fork, with the primary/highest-abundance path first.
    pub(crate) variants: Vec<Vec<char>>,
}

/// Result of extending a contig in one direction
#[allow(dead_code)]
pub(crate) struct ExtensionResult {
    /// The nucleotides added during extension
    pub(crate) sequence: Vec<char>,
    /// The last k-mer reached (the oriented k-mer at the end of extension)
    pub(crate) last_kmer: Option<Kmer>,
    /// Forks detected during extension (for SNP encoding)
    pub(crate) forks: Vec<ForkInfo>,
}

struct ExtensionResultN<const N: usize> {
    sequence: Vec<char>,
    last_kmer: Option<KmerN<N>>,
    forks: Vec<ForkInfo>,
}

/// Connect/extend-only result that also carries C++ `initial_node_intrusion`.
#[allow(dead_code)]
pub(crate) struct ConnectExtensionResult {
    pub(crate) sequence: crate::contig::ContigSequence,
    pub(crate) last_kmer: Option<Kmer>,
    pub(crate) intrusion: usize,
}

pub(crate) struct ConnectExtensionResultN<const N: usize> {
    pub(crate) sequence: crate::contig::ContigSequence,
    pub(crate) last_kmer: Option<KmerN<N>>,
    pub(crate) intrusion: usize,
}

/// Extend right and return both the sequence and endpoint k-mer
#[allow(dead_code)]
pub(crate) fn extend_right_with_endpoint(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> ExtensionResult {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let start_n = KmerN::<N>::from_runtime(start_kmer);
        let max_n = KmerN::<N>::from_runtime(max_kmer);
        let result =
            extend_right_with_endpoint_n::<N>(kmers, &start_n, kmer_len, &max_n, visited, params);
        ExtensionResult {
            sequence: result.sequence,
            last_kmer: result.last_kmer.map(|kmer| kmer.into_runtime(kmer_len)),
            forks: result.forks,
        }
    })
}

fn extend_right_with_endpoint_n<const N: usize>(
    kmers: &KmerCount,
    start_kmer: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> ExtensionResultN<N> {
    let trace_id = DEBUG_EXTENSION_TRACE_COUNTER.fetch_add(1, Ordering::Relaxed);
    let start_seed = start_kmer.to_kmer_string(kmer_len);
    let trace_enabled = debug_extension_trace_enabled(trace_id)
        || debug_extension_seed_target().as_deref() == Some(start_seed.as_str());
    let mut extension = Vec::new();
    let mut forks = Vec::new();
    let mut current = *start_kmer;
    let bin2nt = ['A', 'C', 'T', 'G'];

    if trace_enabled {
        eprintln!("EXT_TRACE start id={} start={}", trace_id, start_seed);
    }

    loop {
        let successors = find_and_filter_successors_n(
            kmers,
            &current,
            kmer_len,
            max_kmer,
            params.fraction,
            params.low_count,
            params.jump,
            params.is_stranded,
        );

        if successors.is_empty() {
            if trace_enabled {
                eprintln!(
                    "EXT_TRACE stop id={} reason=dead_end current={} ext_len={}",
                    trace_id,
                    current.to_kmer_string(kmer_len),
                    extension.len()
                );
            }
            return ExtensionResultN {
                sequence: extension,
                last_kmer: None,
                forks,
            };
        }

        let suc = &successors[0];
        if trace_enabled {
            let succ_desc = successors
                .iter()
                .map(|s| {
                    format!(
                        "{}:{}:{}:{}",
                        bin2nt[s.nt as usize],
                        s.abundance,
                        s.index,
                        s.kmer.to_kmer_string(kmer_len)
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            eprintln!(
                "EXT_TRACE step id={} current={} successors=[{}]",
                trace_id,
                current.to_kmer_string(kmer_len),
                succ_desc
            );
        }

        if successors.len() == 1 {
            if suc.abundance < params.low_count as u32 {
                if trace_enabled {
                    eprintln!(
                        "EXT_TRACE stop id={} reason=low_count denied={} count={} ext_len={}",
                        trace_id,
                        suc.kmer.to_kmer_string(kmer_len),
                        suc.abundance,
                        extension.len()
                    );
                }
                return ExtensionResultN {
                    sequence: extension,
                    last_kmer: None,
                    forks,
                };
            }
            let backward_ok = has_backward_reachability_n(
                kmers,
                &suc.kmer,
                &current,
                kmer_len,
                max_kmer,
                params.fraction,
                params.low_count,
                params.is_stranded,
            );
            if trace_enabled {
                eprintln!(
                    "EXT_TRACE check id={} kind=backward succ={} ok={}",
                    trace_id,
                    suc.kmer.to_kmer_string(kmer_len),
                    backward_ok
                );
            }
            if !backward_ok {
                if trace_enabled {
                    eprintln!(
                        "EXT_TRACE stop id={} reason=backward_mismatch denied={} ext_len={}",
                        trace_id,
                        suc.kmer.to_kmer_string(kmer_len),
                        extension.len()
                    );
                }
                return ExtensionResultN {
                    sequence: extension,
                    last_kmer: None,
                    forks,
                };
            }
        } else if !params.allow_snps {
            if trace_enabled {
                eprintln!(
                    "EXT_TRACE stop id={} reason=fork_no_snps denied={} fork_size={} ext_len={}",
                    trace_id,
                    suc.kmer.to_kmer_string(kmer_len),
                    successors.len(),
                    extension.len()
                );
            }
            return ExtensionResultN {
                sequence: extension,
                last_kmer: None,
                forks,
            };
        } else {
            // Try SNP discovery: check if all branches converge
            let snp_succs: Vec<(KmerN<N>, u64, char)> = successors
                .iter()
                .map(|s| (s.kmer, s.abundance as u64, bin2nt[s.nt as usize]))
                .collect();

            if let Some(snp) = crate::snp_discovery::discover_snp_cluster_n(
                kmers,
                &snp_succs,
                kmer_len,
                params.jump,
            ) {
                if let Some(conv) = snp.convergence_kmer {
                    // Backward validation: check SNP from reverse complement of convergence
                    let rc_conv = conv.revcomp(kmer_len);
                    let mut back_succs_raw = find_all_successors_n(
                        kmers,
                        &rc_conv,
                        kmer_len,
                        max_kmer,
                        params.low_count,
                    );
                    filter_by_abundance_n(&mut back_succs_raw, params.fraction, params.low_count);

                    let back_snp_succs: Vec<(KmerN<N>, u64, char)> = back_succs_raw
                        .iter()
                        .map(|s| (s.kmer, s.abundance as u64, bin2nt[s.nt as usize]))
                        .collect();

                    let backward_ok = if back_snp_succs.len() >= 2 {
                        crate::snp_discovery::discover_snp_cluster_n(
                            kmers,
                            &back_snp_succs,
                            kmer_len,
                            params.jump,
                        )
                        .is_some_and(|back_snp| {
                            validate_reverse_snp_variants(
                                &snp.variants,
                                &back_snp.variants,
                                kmer_len,
                            )
                        })
                    } else {
                        false
                    };

                    if backward_ok {
                        if trace_enabled {
                            eprintln!(
                                "EXT_TRACE snp_accept id={} convergence={} ext_len={}",
                                trace_id,
                                conv.to_kmer_string(kmer_len),
                                extension.len()
                            );
                        }
                        let mut last_chunk = start_kmer
                            .to_kmer_string(kmer_len)
                            .chars()
                            .collect::<Vec<_>>();
                        if !extension.is_empty() {
                            last_chunk.extend_from_slice(&extension);
                        }
                        let snp_nodes = collect_accepted_snp_nodes_n::<N>(
                            &last_chunk,
                            &snp.variants,
                            snp.shift,
                            kmer_len,
                            kmers,
                        );
                        if snp_nodes
                            .iter()
                            .any(|&idx| visited[idx].load(Ordering::Relaxed) != NODE_STATE_UNSET)
                        {
                            return ExtensionResultN {
                                sequence: extension,
                                last_kmer: Some(conv),
                                forks,
                            };
                        }
                        let rconv = conv.revcomp(kmer_len);
                        let canonical = if conv < rconv { conv } else { rconv };
                        let idx = kmers.find_n(&canonical);
                        if idx < kmers.size()
                            && visited[idx].load(Ordering::Relaxed) != NODE_STATE_UNSET
                        {
                            return ExtensionResultN {
                                sequence: extension,
                                last_kmer: Some(conv),
                                forks,
                            };
                        }
                        // SNP validated! Record and skip through
                        forks.push(ForkInfo {
                            position: extension.len(),
                            variants: snp.variants.clone(),
                        });

                        for &c in &snp.variants[0] {
                            extension.push(c);
                        }

                        if idx < kmers.size() {
                            mark_node_visited(&visited[idx]);
                        }
                        for snp_idx in snp_nodes {
                            mark_node_visited(&visited[snp_idx]);
                        }
                        current = conv;
                        continue;
                    }
                }
            }

            // No SNP convergence — record fork and stop. Mirrors
            // C++ ExtendToRight (graphdigger.hpp:2545-2568) which `break`s
            // on a fork when SNP discovery returns empty, and then falls
            // through to a return with `last_kmer = Node()` (invalid).
            let variants = successors
                .iter()
                .map(|s| vec![bin2nt[s.nt as usize]])
                .collect();
            forks.push(ForkInfo {
                position: extension.len(),
                variants,
            });
            if trace_enabled {
                eprintln!(
                    "EXT_TRACE stop id={} reason=fork_no_snp_convergence fork_size={} ext_len={}",
                    trace_id,
                    successors.len(),
                    extension.len()
                );
            }
            return ExtensionResultN {
                sequence: extension,
                last_kmer: None,
                forks,
            };
        }

        // Atomic claim: mirror C++ `m_graph.SetVisited(node)` inside
        // ExtendToRight (graphdigger.hpp:2569-2578). If another thread (or
        // an earlier extension on this thread) already owns this node, stop
        // here with `last_kmer = suc.kmer` so the caller treats it as a
        // denied/landing node. Without the CAS, two threads could race past
        // a non-atomic visited check and both push the same kmer into their
        // contigs.
        if !try_mark_node_visited(&visited[suc.index]) {
            if trace_enabled {
                eprintln!(
                    "EXT_TRACE stop id={} reason=visited denied={} index={} ext_len={}",
                    trace_id,
                    suc.kmer.to_kmer_string(kmer_len),
                    suc.index,
                    extension.len()
                );
            }
            return ExtensionResultN {
                sequence: extension,
                last_kmer: Some(suc.kmer),
                forks,
            };
        }

        extension.push(bin2nt[suc.nt as usize]);
        current = suc.kmer;
        if trace_enabled {
            eprintln!(
                "EXT_TRACE advance id={} nt={} next={} ext_len={}",
                trace_id,
                bin2nt[suc.nt as usize],
                current.to_kmer_string(kmer_len),
                extension.len()
            );
        }
    }
}

/// Extend left and return both added bases and the denied endpoint k-mer.
#[allow(dead_code)]
pub(crate) fn extend_left_with_endpoint(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> ExtensionResult {
    let rc = start_kmer.revcomp(kmer_len);
    let right_ext = extend_right_with_endpoint(kmers, &rc, kmer_len, max_kmer, visited, params);
    ExtensionResult {
        sequence: right_ext
            .sequence
            .iter()
            .rev()
            .map(|&c| crate::model::complement(c))
            .collect(),
        last_kmer: right_ext.last_kmer.map(|k| k.revcomp(kmer_len)),
        forks: right_ext.forks,
    }
}

/// C++ `ExtendContigsJob` uses `ExtendToRight(initial_node, allowed_intrusion)`
/// rather than the general seed-extension helper. This variant keeps the
/// intrusion bookkeeping isolated to connect/extend parity work.
#[allow(dead_code)]
pub(crate) fn extend_right_for_connect(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
    allowed_intrusion: usize,
) -> ConnectExtensionResult {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let start_n = KmerN::<N>::from_runtime(start_kmer);
        let max_n = KmerN::<N>::from_runtime(max_kmer);
        let result = extend_right_for_connect_n::<N>(
            kmers,
            &start_n,
            kmer_len,
            &max_n,
            visited,
            params,
            allowed_intrusion,
        );
        ConnectExtensionResult {
            sequence: result.sequence,
            last_kmer: result.last_kmer.map(|kmer| kmer.into_runtime(kmer_len)),
            intrusion: result.intrusion,
        }
    })
}

pub(crate) fn extend_right_for_connect_n<const N: usize>(
    kmers: &KmerCount,
    start_kmer: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    visited: &[AtomicU8],
    params: &DiggerParams,
    allowed_intrusion: usize,
) -> ConnectExtensionResultN<N> {
    let trace_target = std::env::var("SKESA_DEBUG_CONNECT_START").ok();
    let trace_enabled = trace_target
        .as_deref()
        .is_some_and(|target| target == start_kmer.to_kmer_string(kmer_len));
    let mut extension = crate::contig::ContigSequence::new();
    let mut current = *start_kmer;
    let mut initial_node_intrusion = 0usize;
    let bin2nt = ['A', 'C', 'T', 'G'];

    if trace_enabled {
        eprintln!(
            "CEC_TRACE start={} allowed_intrusion={}",
            start_kmer.to_kmer_string(kmer_len),
            allowed_intrusion
        );
    }

    loop {
        let successors = find_and_filter_successors_n(
            kmers,
            &current,
            kmer_len,
            max_kmer,
            params.fraction,
            params.low_count,
            params.jump,
            params.is_stranded,
        );

        if trace_enabled {
            let desc = successors
                .iter()
                .map(|s| {
                    format!(
                        "{}:{}:{}",
                        s.kmer.to_kmer_string(kmer_len),
                        s.abundance,
                        bin2nt[s.nt as usize]
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            eprintln!(
                "CEC_TRACE current={} ext_len={} successors=[{}]",
                current.to_kmer_string(kmer_len),
                extension.len_max(),
                desc
            );
        }

        if successors.is_empty() {
            break;
        } else if successors.len() == 1 {
            let suc = &successors[0];
            if suc.abundance < params.low_count as u32 {
                break;
            }
            if trace_enabled {
                let rc = suc.kmer.revcomp(kmer_len);
                let mut preds =
                    find_all_successors_n(kmers, &rc, kmer_len, max_kmer, params.low_count);
                let shifted = rc.shl(2).bitand(max_kmer);
                let mut preds_full = Vec::new();
                for nt in 0..4u64 {
                    let next = shifted.add_u64(nt);
                    let rnext = next.revcomp(kmer_len);
                    let canonical = if next < rnext { next } else { rnext };
                    let idx = kmers.find_n(&canonical);
                    if idx < kmers.size() {
                        let count = kmers.get_count(idx);
                        let total_count = (count & 0xFFFFFFFF) as u32;
                        if total_count >= params.low_count as u32 {
                            preds_full.push(next);
                        }
                    }
                }
                filter_by_abundance_n(&mut preds, params.fraction, params.low_count);
                filter_illumina_ggt_n(&mut preds, kmers, kmer_len, params.fraction, 0.1);
                filter_illumina_acc_n(
                    &mut preds,
                    kmers,
                    kmer_len,
                    max_kmer,
                    params.fraction,
                    0.1,
                    params.low_count,
                    true,
                );
                if preds.len() > 1 && preds[0].abundance > 5 {
                    let check_len = kmer_len.max(100);
                    preds.retain(|p| {
                        is_extendable_n(
                            kmers,
                            &p.kmer,
                            p.nt,
                            kmer_len,
                            max_kmer,
                            check_len,
                            params.fraction,
                            params.low_count,
                            params.is_stranded,
                        )
                    });
                }
                filter_by_strand_balance_n(
                    &mut preds,
                    kmers,
                    kmer_len,
                    params.fraction,
                    params.low_count,
                );
                eprintln!(
                    "CEC_TRACE unique next={} backward_ok={} preds=[{}] preds_full=[{}]",
                    suc.kmer.to_kmer_string(kmer_len),
                    has_backward_reachability_n(
                        kmers,
                        &suc.kmer,
                        &current,
                        kmer_len,
                        max_kmer,
                        params.fraction,
                        params.low_count,
                        params.is_stranded,
                    ),
                    preds
                        .iter()
                        .map(|p| p.kmer.revcomp(kmer_len).to_kmer_string(kmer_len))
                        .collect::<Vec<_>>()
                        .join(","),
                    preds_full
                        .iter()
                        .map(|p| p.revcomp(kmer_len).to_kmer_string(kmer_len))
                        .collect::<Vec<_>>()
                        .join(",")
                );
            }
            if !has_backward_reachability_n(
                kmers,
                &suc.kmer,
                &current,
                kmer_len,
                max_kmer,
                params.fraction,
                params.low_count,
                params.is_stranded,
            ) {
                break;
            }

            current = suc.kmer;
            if visited[suc.index].load(Ordering::Relaxed) != NODE_STATE_UNSET {
                return ConnectExtensionResultN {
                    sequence: extension,
                    last_kmer: Some(current),
                    intrusion: initial_node_intrusion,
                };
            }

            mark_node_visited(&visited[suc.index]);
            if extension.is_empty() {
                extension.insert_new_chunk();
                extension.insert_new_variant();
            }
            extension.extend_top_variant(bin2nt[suc.nt as usize]);
        } else if !params.allow_snps {
            break;
        } else {
            let last_chunk_len = if extension.is_empty() {
                0
            } else {
                extension.chunk(extension.len() - 1)[0].len()
            };
            let mut last_chunk = if last_chunk_len >= kmer_len {
                extension.chunk(extension.len() - 1)[0].clone()
            } else {
                start_kmer
                    .to_kmer_string(kmer_len)
                    .chars()
                    .collect::<Vec<_>>()
            };
            if last_chunk_len > 0 && last_chunk_len < kmer_len {
                last_chunk.extend_from_slice(&extension.chunk(extension.len() - 1)[0]);
            }

            let snp_succs: Vec<(KmerN<N>, u64, char)> = successors
                .iter()
                .map(|s| (s.kmer, s.abundance as u64, bin2nt[s.nt as usize]))
                .collect();

            let Some(snp) = crate::snp_discovery::discover_snp_cluster_n(
                kmers,
                &snp_succs,
                kmer_len,
                params.jump,
            ) else {
                break;
            };
            if trace_enabled {
                eprintln!(
                    "CEC_TRACE snp shift={} variants={}",
                    snp.shift,
                    snp.variants
                        .iter()
                        .map(|v| v.iter().collect::<String>())
                        .collect::<Vec<_>>()
                        .join("|")
                );
            }
            let Some(conv) = snp.convergence_kmer else {
                break;
            };

            let rc_conv = conv.revcomp(kmer_len);
            let back_succs_raw = find_and_filter_successors_n(
                kmers,
                &rc_conv,
                kmer_len,
                max_kmer,
                params.fraction,
                params.low_count,
                params.jump,
                params.is_stranded,
            );

            let back_snp_succs: Vec<(KmerN<N>, u64, char)> = back_succs_raw
                .iter()
                .map(|s| (s.kmer, s.abundance as u64, bin2nt[s.nt as usize]))
                .collect();

            let backward_ok = if back_snp_succs.len() >= 2 {
                crate::snp_discovery::discover_snp_cluster_n(
                    kmers,
                    &back_snp_succs,
                    kmer_len,
                    params.jump,
                )
                .is_some_and(|back_snp| {
                    validate_reverse_snp_variants(&snp.variants, &back_snp.variants, kmer_len)
                })
            } else {
                false
            };
            if !backward_ok {
                break;
            }

            current = conv;
            let snp_nodes = collect_accepted_snp_nodes_n::<N>(
                &last_chunk,
                &snp.variants,
                snp.shift,
                kmer_len,
                kmers,
            );
            if snp_nodes
                .iter()
                .any(|&idx| visited[idx].load(Ordering::Relaxed) != NODE_STATE_UNSET)
            {
                if trace_enabled {
                    eprintln!(
                        "CEC_TRACE visited convergence={} ext_len={} intrusion={}",
                        current.to_kmer_string(kmer_len),
                        extension.len_max(),
                        initial_node_intrusion
                    );
                }
                return ConnectExtensionResultN {
                    sequence: extension,
                    last_kmer: Some(current),
                    intrusion: initial_node_intrusion,
                };
            }
            let rconv = conv.revcomp(kmer_len);
            let canonical = if conv < rconv { conv } else { rconv };
            let idx = kmers.find_n(&canonical);
            if idx < kmers.size() && visited[idx].load(Ordering::Relaxed) != NODE_STATE_UNSET {
                if trace_enabled {
                    eprintln!(
                        "CEC_TRACE visited convergence={} ext_len={} intrusion={}",
                        current.to_kmer_string(kmer_len),
                        extension.len_max(),
                        initial_node_intrusion
                    );
                }
                return ConnectExtensionResultN {
                    sequence: extension,
                    last_kmer: Some(current),
                    intrusion: initial_node_intrusion,
                };
            }
            if snp.shift > 0 {
                if snp.shift >= last_chunk_len {
                    initial_node_intrusion = snp.shift - last_chunk_len;
                    if initial_node_intrusion > allowed_intrusion {
                        initial_node_intrusion = 0;
                        break;
                    }
                    if last_chunk_len > 0 && !extension.is_empty() {
                        extension.chunks.pop();
                    }
                    if trace_enabled {
                        eprintln!(
                            "CEC_TRACE intrusion shift={} intrusion={} action=clear",
                            snp.shift, initial_node_intrusion
                        );
                    }
                } else {
                    let last = extension.len() - 1;
                    let new_len = extension.chunk(last)[0].len() - snp.shift;
                    extension.chunks[last][0].truncate(new_len);
                    if trace_enabled {
                        eprintln!(
                            "CEC_TRACE intrusion shift={} action=truncate new_len={}",
                            snp.shift,
                            extension.len_max()
                        );
                    }
                }
            }

            extension.insert_new_chunk();
            for variant in &snp.variants {
                extension
                    .insert_new_variant_slice(&variant[..variant.len().saturating_sub(kmer_len)]);
            }
            extension.insert_new_chunk();
            if let Some(primary) = snp.variants.first() {
                extension.insert_new_variant_slice(
                    &primary
                        [primary.len().saturating_sub(kmer_len)..primary.len().saturating_sub(1)],
                );
            }

            if let Some(primary) = snp.variants.first() {
                extension.extend_top_variant(primary[primary.len() - 1]);
            }

            if idx < kmers.size() {
                mark_node_visited(&visited[idx]);
            }
            for snp_idx in snp_nodes {
                mark_node_visited(&visited[snp_idx]);
            }
        }
    }

    ConnectExtensionResultN {
        sequence: extension,
        last_kmer: None,
        intrusion: initial_node_intrusion,
    }
}

pub(crate) fn extend_left_for_connect_n<const N: usize>(
    kmers: &KmerCount,
    start_kmer: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    visited: &[AtomicU8],
    params: &DiggerParams,
    allowed_intrusion: usize,
) -> ConnectExtensionResultN<N> {
    let rc = start_kmer.revcomp(kmer_len);
    let right_ext = extend_right_for_connect_n(
        kmers,
        &rc,
        kmer_len,
        max_kmer,
        visited,
        params,
        allowed_intrusion,
    );
    let mut sequence = right_ext.sequence;
    sequence.reverse_complement();
    ConnectExtensionResultN {
        sequence,
        last_kmer: right_ext.last_kmer.map(|k| k.revcomp(kmer_len)),
        intrusion: right_ext.intrusion,
    }
}

#[allow(dead_code)]
pub(crate) fn extend_left_for_connect(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
    allowed_intrusion: usize,
) -> ConnectExtensionResult {
    let rc = start_kmer.revcomp(kmer_len);
    let right_ext = extend_right_for_connect(
        kmers,
        &rc,
        kmer_len,
        max_kmer,
        visited,
        params,
        allowed_intrusion,
    );
    let mut sequence = right_ext.sequence;
    sequence.reverse_complement();
    ConnectExtensionResult {
        sequence,
        last_kmer: right_ext.last_kmer.map(|k| k.revcomp(kmer_len)),
        intrusion: right_ext.intrusion,
    }
}

/// Public wrapper for right extension (used by assembler for contig extension).
#[allow(dead_code)]
pub(crate) fn extend_right_simple(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    extend_right(kmers, start_kmer, kmer_len, max_kmer, visited, params)
}

/// Public wrapper for left extension (used by assembler for contig extension).
#[allow(dead_code)]
pub(crate) fn extend_left_simple(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    extend_left(kmers, start_kmer, kmer_len, max_kmer, visited, params)
}

/// Build a multi-chunk ContigSequence from a flat sequence and fork information.
/// Each fork becomes a variable chunk with the primary + alternative nucleotides.
fn build_multi_chunk_contig(
    seq: &[char],
    forks: &[ForkInfo],
    offset: usize, // offset of the right extension in the full sequence
) -> ContigSequence {
    if forks.is_empty() {
        let mut c = ContigSequence::new();
        c.insert_new_chunk_with(seq.to_vec());
        return c;
    }

    let mut contig = ContigSequence::new();
    let mut pos = 0;

    for fork in forks {
        let fork_pos = offset + fork.position;
        if fork_pos >= seq.len() {
            continue;
        }

        // Add uniq chunk before the fork
        if fork_pos > pos {
            contig.insert_new_chunk_with(seq[pos..fork_pos].to_vec());
        }

        // Add variable chunk at the fork. For validated SNP/indel clusters this
        // is the full branch path, while unresolved forks use one-base paths.
        contig.chunks.push(fork.variants.clone());

        let primary_len = fork.variants.first().map_or(1, Vec::len);
        pos = fork_pos + primary_len;
    }

    // Add remaining uniq chunk
    if pos < seq.len() {
        contig.insert_new_chunk_with(seq[pos..].to_vec());
    }

    contig
}

fn collect_temp_holding_sequences(contig: &ContigSequence, kmer_len: usize) -> Vec<Vec<char>> {
    if contig.is_empty() {
        return Vec::new();
    }

    let mut sequences = Vec::new();
    let last = contig.len() - 1;
    let mut i = last as isize;
    while i >= 0 {
        let chunk = &contig.chunks[i as usize];
        if i as usize == last {
            if chunk[0].len() >= kmer_len {
                sequences.push(chunk[0].clone());
            }
        } else {
            if chunk[0].len() >= kmer_len {
                sequences.push(chunk[0].clone());
            }
            let right_chunk = &contig.chunks[i as usize + 2][0];
            let uniq = &chunk[0];
            let prefix_start = uniq.len().saturating_sub(kmer_len - 1);
            for variant in &contig.chunks[i as usize + 1] {
                let mut seq = Vec::with_capacity((kmer_len - 1) * 2 + variant.len());
                seq.extend_from_slice(&uniq[prefix_start..]);
                seq.extend_from_slice(variant);
                seq.extend_from_slice(&right_chunk[..right_chunk.len().min(kmer_len - 1)]);
                sequences.push(seq);
            }
        }
        i -= 2;
    }

    sequences
}

/// Mark all k-mers along a contig sequence as visited in the visited array.
fn mark_contig_kmers(seq: &[char], kmers: &KmerCount, kmer_len: usize, visited: &[AtomicU8]) {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        mark_contig_kmers_n::<N>(seq, kmers, kmer_len, visited)
    })
}

fn mark_contig_kmers_n<const N: usize>(
    seq: &[char],
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
) {
    if seq.len() < kmer_len {
        return;
    }
    let mut rh = crate::read_holder::ReadHolder::new(false);
    rh.push_back_chars(seq);
    let mut ki = rh.kmer_iter(kmer_len);
    while !ki.at_end() {
        let kmer = ki.get_n::<N>();
        let rkmer = kmer.revcomp(kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        let idx = kmers.find_n(&canonical);
        if idx < kmers.size() {
            // Atomic CAS: UNSET -> VISITED. If already non-unset, promote to MULTI_CONTIG.
            if visited[idx]
                .compare_exchange(
                    NODE_STATE_UNSET,
                    NODE_STATE_VISITED,
                    Ordering::AcqRel,
                    Ordering::Relaxed,
                )
                .is_err()
            {
                promote_node_multicontig(&visited[idx]);
            }
        }
        ki.advance();
    }
}

/// Set the node state for all k-mers along a sequence.
fn set_contig_kmers_state(
    seq: &[char],
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
    value: u8,
) {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        set_contig_kmers_state_n::<N>(seq, kmers, kmer_len, visited, value)
    })
}

fn set_contig_kmers_state_n<const N: usize>(
    seq: &[char],
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
    value: u8,
) {
    if seq.len() < kmer_len {
        return;
    }
    // Use ReadHolder to iterate k-mers along the sequence
    let mut rh = crate::read_holder::ReadHolder::new(false);
    rh.push_back_chars(seq);
    let mut ki = rh.kmer_iter(kmer_len);
    while !ki.at_end() {
        let kmer = ki.get_n::<N>();
        let rkmer = kmer.revcomp(kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        let idx = kmers.find_n(&canonical);
        if idx < kmers.size() {
            if value == NODE_STATE_TEMP_HOLDING {
                set_temp_holding(&visited[idx]);
            } else {
                visited[idx].store(value, Ordering::Relaxed);
            }
        }
        ki.advance();
    }
}

fn clear_temp_holdings(visited: &[AtomicU8]) {
    for state in visited.iter() {
        let _ = state.compare_exchange(
            NODE_STATE_TEMP_HOLDING,
            NODE_STATE_UNSET,
            Ordering::AcqRel,
            Ordering::Relaxed,
        );
    }
}

fn clear_contig_kmers_state(
    seq: &[char],
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
) {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        clear_contig_kmers_state_n::<N>(seq, kmers, kmer_len, visited)
    })
}

fn clear_contig_kmers_state_n<const N: usize>(
    seq: &[char],
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
) {
    if seq.len() < kmer_len {
        return;
    }
    let mut rh = crate::read_holder::ReadHolder::new(false);
    rh.push_back_chars(seq);
    let mut ki = rh.kmer_iter(kmer_len);
    while !ki.at_end() {
        let kmer = ki.get_n::<N>();
        let rkmer = kmer.revcomp(kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        let idx = kmers.find_n(&canonical);
        if idx < kmers.size() {
            visited[idx].store(NODE_STATE_UNSET, Ordering::Relaxed);
        }
        ki.advance();
    }
}

#[cfg(test)]
fn collect_accepted_snp_nodes(
    last_chunk: &[char],
    variants: &[Variation],
    shift: usize,
    kmer_len: usize,
    kmers: &KmerCount,
) -> Vec<usize> {
    if last_chunk.len() < kmer_len - 1 {
        return Vec::new();
    }

    let (prefix_start, prefix_end) = if shift == 0 {
        (last_chunk.len() - (kmer_len - 1), last_chunk.len())
    } else if shift > last_chunk.len() {
        (last_chunk.len() - (kmer_len - 1), last_chunk.len() - shift)
    } else {
        (last_chunk.len() - (kmer_len - 1 - shift), last_chunk.len())
    };

    let mut nodes = std::collections::BTreeSet::new();
    for variant in variants {
        let mut seq = Vec::with_capacity(prefix_end - prefix_start + variant.len());
        seq.extend_from_slice(&last_chunk[prefix_start..prefix_end]);
        seq.extend_from_slice(variant);
        if seq.len() < kmer_len {
            continue;
        }
        let mut rh = crate::read_holder::ReadHolder::new(false);
        rh.push_back_chars(&seq);
        let mut ki = rh.kmer_iter(kmer_len);
        while !ki.at_end() {
            let kmer = ki.get();
            let rkmer = kmer.revcomp(kmer_len);
            let canonical = if kmer < rkmer { kmer } else { rkmer };
            let idx = kmers.find(&canonical);
            if idx < kmers.size() {
                nodes.insert(idx);
            }
            ki.advance();
        }
    }
    nodes.into_iter().collect()
}

fn collect_accepted_snp_nodes_n<const N: usize>(
    last_chunk: &[char],
    variants: &[Variation],
    shift: usize,
    kmer_len: usize,
    kmers: &KmerCount,
) -> Vec<usize> {
    if last_chunk.len() < kmer_len - 1 {
        return Vec::new();
    }

    let (prefix_start, prefix_end) = if shift == 0 {
        (last_chunk.len() - (kmer_len - 1), last_chunk.len())
    } else if shift > last_chunk.len() {
        (last_chunk.len() - (kmer_len - 1), last_chunk.len() - shift)
    } else {
        (last_chunk.len() - (kmer_len - 1 - shift), last_chunk.len())
    };

    let mut nodes = std::collections::BTreeSet::new();
    for variant in variants {
        let mut seq = Vec::with_capacity(prefix_end - prefix_start + variant.len());
        seq.extend_from_slice(&last_chunk[prefix_start..prefix_end]);
        seq.extend_from_slice(variant);
        if seq.len() < kmer_len {
            continue;
        }
        for window in seq.windows(kmer_len) {
            let kmer = KmerN::<N>(LargeInt::from_iter(window.iter().copied()));
            let rkmer = kmer.revcomp(kmer_len);
            let canonical = if kmer < rkmer { kmer } else { rkmer };
            let idx = kmers.find_n(&canonical);
            if idx < kmers.size() {
                nodes.insert(idx);
            }
        }
    }
    nodes.into_iter().collect()
}

/// Mirror C++ GenerateNewSeeds post-processing: reject short fragments, clip
/// k-mer flanks, and put removed flank/fragment kmers back into the graph.
fn seed_survives_test_graph(contig: &ContigSequence, test_graph: SeedTestGraph<'_>) -> bool {
    crate::dispatch_kmer_precision!(test_graph.kmer_len, |N| {
        seed_survives_test_graph_n::<N>(contig, test_graph)
    })
}

fn seed_survives_test_graph_n<const N: usize>(
    contig: &ContigSequence,
    test_graph: SeedTestGraph<'_>,
) -> bool {
    let Some(first_chunk) = contig.chunks.first().and_then(|chunk| chunk.first()) else {
        return true;
    };
    if first_chunk.len() < test_graph.kmer_len {
        return true;
    }

    let mut rh = crate::read_holder::ReadHolder::new(false);
    rh.push_back_chars(first_chunk);
    let mut ki = rh.kmer_iter(test_graph.kmer_len);
    let mut abundance = 0.0f64;
    let mut knum = 0usize;
    while !ki.at_end() {
        let kmer = ki.get_n::<N>();
        let rkmer = kmer.revcomp(test_graph.kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        let idx = test_graph.kmers.find_n(&canonical);
        if idx < test_graph.kmers.size() {
            abundance += (test_graph.kmers.get_count(idx) & 0xFFFF_FFFF) as f64;
        }
        knum += 1;
        ki.advance();
    }

    abundance >= knum as f64 * test_graph.hist_min as f64
}

fn finalize_new_seed_contigs(
    contigs: &mut ContigSequenceList,
    kmers: &KmerCount,
    kmer_len: usize,
    visited: &[AtomicU8],
    test_graph: Option<SeedTestGraph<'_>>,
) {
    let min_len_for_new_seeds = 3 * kmer_len;
    let min_preclip_len = min_len_for_new_seeds + 2 * kmer_len;
    let flank_len = 2 * kmer_len - 1;
    let mut removed_sequences: Vec<Vec<char>> = Vec::new();

    contigs.retain_mut(|contig| {
        let first_chunk = contig
            .chunks
            .first()
            .and_then(|chunk| chunk.first())
            .cloned()
            .unwrap_or_default();
        if contig.len_min() < min_preclip_len {
            removed_sequences.push(first_chunk);
            return false;
        }

        if let Some(test_graph) = test_graph {
            if !seed_survives_test_graph(contig, test_graph) {
                removed_sequences.push(first_chunk);
                return false;
            }
        }

        if !contig.circular {
            if first_chunk.len() >= flank_len {
                removed_sequences.push(first_chunk[..flank_len].to_vec());
                removed_sequences.push(first_chunk[first_chunk.len() - flank_len..].to_vec());
            }
            if debug_seed_phase_details_enabled() {
                let seq = contig.primary_sequence();
                let prefix_len = seq.len().min(30);
                let suffix_start = seq.len().saturating_sub(30);
                eprintln!(
                    "RUST_SEED preclip len={} prefix={} suffix={}",
                    contig.len_max(),
                    &seq[..prefix_len],
                    &seq[suffix_start..]
                );
            }
            clip_new_seed_flanks(contig, kmers, kmer_len);
            if debug_seed_phase_details_enabled() {
                let seq = contig.primary_sequence();
                let prefix_len = seq.len().min(30);
                let suffix_start = seq.len().saturating_sub(30);
                eprintln!(
                    "RUST_SEED postclip len={} prefix={} suffix={}",
                    contig.len_max(),
                    &seq[..prefix_len],
                    &seq[suffix_start..]
                );
            }
            contig.left_repeat = (kmer_len - 1) as i32;
            contig.right_repeat = (kmer_len - 1) as i32;
        }
        true
    });

    for seq in removed_sequences {
        clear_contig_kmers_state(&seq, kmers, kmer_len, visited);
    }
}

fn clip_new_seed_flanks(contig: &mut ContigSequence, kmers: &KmerCount, kmer_len: usize) {
    // C++ GenerateNewSeeds only removes kmer_len flanks here
    // (graphdigger.hpp:3179-3181). The abundance loop belongs to
    // ConnectContigsJob, not seed finalization. But the clip itself still
    // runs through SContig state, so the remaining clip budgets come from a
    // fresh linked contig initialized to the current sequence length.
    let _ = kmers;
    let mut linked = crate::linked_contig::LinkedContig::new(std::mem::take(contig), kmer_len);
    linked.clip_left(kmer_len);
    linked.clip_right(kmer_len);
    *contig = linked.seq;
    contig.left_extend = linked.left_extend;
    contig.right_extend = linked.right_extend;
}

/// Extend a k-mer to the left (by extending revcomp to the right).
/// Returns the extension in left-to-right order of the EXTENSION ONLY.
#[allow(dead_code)]
fn extend_left(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    kmer_len: usize,
    max_kmer: &Kmer,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        let start_n = KmerN::<N>::from_runtime(start_kmer);
        let max_n = KmerN::<N>::from_runtime(max_kmer);
        extend_left_n::<N>(kmers, &start_n, kmer_len, &max_n, visited, params)
    })
}

#[allow(dead_code)]
fn extend_left_n<const N: usize>(
    kmers: &KmerCount,
    start_kmer: &KmerN<N>,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    visited: &[AtomicU8],
    params: &DiggerParams,
) -> Vec<char> {
    // Extending left = extending revcomp to the right, then reverse-complementing the result
    let rc = start_kmer.revcomp(kmer_len);
    let right_ext = extend_right_n(kmers, &rc, kmer_len, max_kmer, visited, params);

    // Reverse complement the extension
    right_ext
        .iter()
        .rev()
        .map(|&c| crate::model::complement(c))
        .collect()
}

/// Connect contigs by finding paths from each contig's endpoint to another contig's start.
/// Uses a single BFS from each endpoint that checks against ALL target contigs simultaneously.
///
/// Currently NOT called from the production assembly pipeline — C++
/// ConnectOverlappingContigs (graphdigger.hpp:2649) only joins contigs with
/// direct k-mer-level sequence overlap, which `join_overlapping_contigs` /
/// `merge_overlapping_contigs` already cover. BFS-based path finding here
/// over-extends through graph paths C++ would not bridge. Retained for
/// future fixtures that may need it explicitly.
#[allow(dead_code)]
pub(crate) fn connect_contigs_through_graph(
    contigs: &mut ContigSequenceList,
    kmers: &KmerCount,
    kmer_len: usize,
) {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        connect_contigs_through_graph_n::<N>(contigs, kmers, kmer_len)
    })
}

fn max_kmer_n<const N: usize>(kmer_len: usize) -> KmerN<N> {
    let mut kmer = KmerN::<N>::zero();
    for _ in 0..kmer_len {
        kmer = kmer.shl(2).add_u64(3);
    }
    kmer
}

fn connect_contigs_through_graph_n<const N: usize>(
    contigs: &mut ContigSequenceList,
    kmers: &KmerCount,
    kmer_len: usize,
) {
    if contigs.len() < 2 || kmer_len < 2 {
        return;
    }

    let max_kmer = max_kmer_n::<N>(kmer_len);
    let max_steps = kmer_len; // Connect within kmer_len steps
    let bin2nt = ['A', 'C', 'T', 'G'];

    let seqs: Vec<String> = contigs.iter().map(|c| c.primary_sequence()).collect();
    let mut first_kmer_map: KmerNHashMap<N, usize> =
        crate::kmer::kmer_n_hash_map_with_capacity(contigs.len());
    for (i, seq) in seqs.iter().enumerate() {
        if seq.len() >= kmer_len {
            let first_kmer = KmerN::<N>::from_ascii_bytes(&seq.as_bytes()[..kmer_len]);
            let rkmer = first_kmer.revcomp(kmer_len);
            let canonical = if first_kmer < rkmer {
                first_kmer
            } else {
                rkmer
            };
            first_kmer_map.entry(canonical).or_insert(i);
        }
    }

    // Find the right-neighbor (if any) for each contig via BFS from its last
    // k-mer. A right-neighbor is determined by a single reachable first_kmer
    // among all contigs within max_steps.
    let find_neighbor = |i: usize, seqs: &[String]| -> Option<(usize, Vec<char>)> {
        if seqs[i].len() < kmer_len {
            return None;
        }
        let last_kmer =
            KmerN::<N>::from_ascii_bytes(&seqs[i].as_bytes()[seqs[i].len() - kmer_len..]);
        let mut frontier: Vec<(KmerN<N>, Vec<char>)> = Vec::with_capacity(4);
        let mut merge_info: Option<(usize, Vec<char>)> = None;

        let succs = find_all_successors_n(kmers, &last_kmer, kmer_len, &max_kmer, 2);
        for suc in &succs {
            let canonical = {
                let r = suc.kmer.revcomp(kmer_len);
                if suc.kmer < r {
                    suc.kmer
                } else {
                    r
                }
            };
            if let Some(&right_idx) = first_kmer_map.get(&canonical) {
                if right_idx != i {
                    return Some((right_idx, vec![bin2nt[suc.nt as usize]]));
                }
            }
            frontier.push((suc.kmer, vec![bin2nt[suc.nt as usize]]));
        }

        for _step in 1..max_steps {
            if frontier.is_empty() || frontier.len() > 50 {
                break;
            }
            let mut next_frontier = Vec::with_capacity(frontier.len().saturating_mul(2).min(50));
            let mut found = false;
            for (node, path) in &frontier {
                let succs = find_all_successors_n(kmers, node, kmer_len, &max_kmer, 2);
                for suc in &succs {
                    let canonical = {
                        let r = suc.kmer.revcomp(kmer_len);
                        if suc.kmer < r {
                            suc.kmer
                        } else {
                            r
                        }
                    };
                    if let Some(&right_idx) = first_kmer_map.get(&canonical) {
                        if right_idx != i {
                            let mut p = path.clone();
                            p.push(bin2nt[suc.nt as usize]);
                            if merge_info.is_some() {
                                // Ambiguous — give up on this contig.
                                return None;
                            }
                            merge_info = Some((right_idx, p));
                            found = true;
                        }
                    }
                    if !found {
                        let mut p = path.clone();
                        p.push(bin2nt[suc.nt as usize]);
                        next_frontier.push((suc.kmer, p));
                    }
                }
                if found {
                    break;
                }
            }
            if found || merge_info.is_some() {
                break;
            }
            frontier = next_frontier;
        }

        merge_info
    };

    // Compute each contig's right-neighbor-if-unique once, then chain-walk.
    let neighbors: Vec<Option<(usize, Vec<char>)>> = (0..contigs.len())
        .map(|i| find_neighbor(i, &seqs))
        .collect();

    let mut consumed = vec![false; contigs.len()];
    let mut new_contigs: ContigSequenceList = Vec::with_capacity(contigs.len());

    for start in 0..contigs.len() {
        if consumed[start] {
            continue;
        }
        let mut chain: Vec<(usize, Option<Vec<char>>)> = vec![(start, None)];
        consumed[start] = true;
        let mut cur = start;
        while let Some((next, path)) = neighbors[cur].as_ref() {
            if consumed[*next] || *next == cur {
                break;
            }
            chain.push((*next, Some(path.clone())));
            consumed[*next] = true;
            cur = *next;
        }

        if chain.len() == 1 {
            new_contigs.push(std::mem::replace(
                &mut contigs[start],
                ContigSequence::new(),
            ));
            continue;
        }

        let mut merged: Vec<char> = seqs[chain[0].0].chars().collect();
        for (idx, path_opt) in &chain[1..] {
            if let Some(p) = path_opt {
                merged.extend(p.iter().copied());
            }
            let s = &seqs[*idx];
            if s.len() > kmer_len - 1 {
                merged.extend(s[kmer_len - 1..].chars());
            }
        }
        let mut nc = ContigSequence::new();
        nc.insert_new_chunk_with(merged);
        new_contigs.push(nc);
    }

    *contigs = new_contigs;
    contigs.sort();
}

fn kmer_exists_with_abundance_n<const N: usize>(
    kmers: &KmerCount,
    kmer: &KmerN<N>,
    kmer_len: usize,
) -> Option<u32> {
    let rc = kmer.revcomp(kmer_len);
    let canonical = if *kmer < rc { *kmer } else { rc };
    let idx = kmers.find_n(&canonical);
    if idx >= kmers.size() {
        None
    } else {
        Some((kmers.get_count(idx) & 0xFFFF_FFFF) as u32)
    }
}

fn collect_left_repeat_windows(
    contig: &ContigSequence,
    last_chunk: usize,
    check_len: usize,
    chunk_idx: usize,
    current: &mut Vec<char>,
    out: &mut Vec<Vec<char>>,
) {
    if current.len() >= check_len || chunk_idx > last_chunk {
        out.push(current[..current.len().min(check_len)].to_vec());
        return;
    }

    for variant in contig.chunk(chunk_idx) {
        let remaining = check_len.saturating_sub(current.len());
        let take = remaining.min(variant.len());
        let original_len = current.len();
        current.extend(variant.iter().take(take).copied());
        if chunk_idx == last_chunk || current.len() >= check_len {
            out.push(current.clone());
        } else {
            collect_left_repeat_windows(contig, last_chunk, check_len, chunk_idx + 1, current, out);
        }
        current.truncate(original_len);
    }
}

fn collect_right_repeat_windows(
    contig: &ContigSequence,
    first_chunk: usize,
    check_len: usize,
    chunk_idx: usize,
    current: &mut Vec<char>,
    out: &mut Vec<Vec<char>>,
) {
    for variant in contig.chunk(chunk_idx) {
        let original_len = current.len();
        current.extend(variant.iter().copied());
        if chunk_idx + 1 == contig.len() {
            let start = current.len().saturating_sub(check_len);
            out.push(current[start..].to_vec());
        } else {
            collect_right_repeat_windows(
                contig,
                first_chunk,
                check_len,
                chunk_idx + 1,
                current,
                out,
            );
        }
        current.truncate(original_len);
    }
    if chunk_idx < first_chunk {
        unreachable!("right repeat traversal stepped before first chunk");
    }
}

fn build_left_repeat_kmer_sets_n<const N: usize>(
    contig: &ContigSequence,
    kmer_len: usize,
    left_repeat: i32,
) -> Vec<Vec<KmerN<N>>> {
    let check_len = (left_repeat + 1) as usize;
    let mut last_chunk = 0usize;
    let mut len = contig.chunk_len_min(last_chunk);
    while len < check_len {
        last_chunk += 1;
        len += contig.chunk_len_min(last_chunk);
    }

    let mut seqs = Vec::new();
    let mut current = Vec::new();
    collect_left_repeat_windows(contig, last_chunk, check_len, 0, &mut current, &mut seqs);

    let mut kmers_by_pos = vec![Vec::new(); check_len - kmer_len + 1];
    for seq in seqs {
        if seq.len() < kmer_len {
            continue;
        }
        for start in 0..=seq.len() - kmer_len {
            let kmer = KmerN::<N>(crate::large_int::LargeInt::from_iter(
                seq[start..start + kmer_len].iter().copied(),
            ));
            let pos = kmers_by_pos.len() - 1 - start;
            if !kmers_by_pos[pos].contains(&kmer) {
                kmers_by_pos[pos].push(kmer);
            }
        }
    }
    kmers_by_pos
}

fn build_right_repeat_kmer_sets_n<const N: usize>(
    contig: &ContigSequence,
    kmer_len: usize,
    right_repeat: i32,
) -> Vec<Vec<KmerN<N>>> {
    let check_len = (right_repeat + 1) as usize;
    let mut first_chunk = contig.len() - 1;
    let mut len = contig.chunk_len_min(first_chunk);
    while len < check_len {
        first_chunk -= 1;
        len += contig.chunk_len_min(first_chunk);
    }

    let mut seqs = Vec::new();
    let mut current = Vec::new();
    collect_right_repeat_windows(
        contig,
        first_chunk,
        check_len,
        first_chunk,
        &mut current,
        &mut seqs,
    );

    let mut kmers_by_pos = vec![Vec::new(); check_len - kmer_len + 1];
    for seq in seqs {
        if seq.len() < kmer_len {
            continue;
        }
        for start in 0..=seq.len() - kmer_len {
            let kmer = KmerN::<N>(crate::large_int::LargeInt::from_iter(
                seq[start..start + kmer_len].iter().copied(),
            ));
            let pos = kmers_by_pos.len() - 1 - start;
            if !kmers_by_pos[pos].contains(&kmer) {
                kmers_by_pos[pos].push(kmer);
            }
        }
    }
    kmers_by_pos
}

pub(crate) fn check_repeats(
    contigs: &mut ContigSequenceList,
    kmers: &KmerCount,
    kmer_len: usize,
    params: &DiggerParams,
) {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        check_repeats_n::<N>(contigs, kmers, kmer_len, params)
    });
}

fn check_repeats_n<const N: usize>(
    contigs: &mut ContigSequenceList,
    kmers: &KmerCount,
    kmer_len: usize,
    params: &DiggerParams,
) {
    if kmers.size() == 0 {
        return;
    }
    let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(kmer_len));

    for contig in contigs.iter_mut() {
        if contig.left_repeat >= kmer_len as i32 && contig.left_repeat < contig.len_min() as i32 {
            let kmers_by_pos =
                build_left_repeat_kmer_sets_n::<N>(contig, kmer_len, contig.left_repeat);
            while contig.left_repeat >= kmer_len as i32 {
                let p = (contig.left_repeat - kmer_len as i32) as usize;
                let mut bad_node = false;
                for kmer in &kmers_by_pos[p] {
                    if kmer_exists_with_abundance_n(kmers, kmer, kmer_len)
                        .is_none_or(|count| count < params.low_count as u32)
                    {
                        bad_node = true;
                        break;
                    }
                }
                if bad_node {
                    break;
                }

                let mut no_step = false;
                for kmer in &kmers_by_pos[p] {
                    let successors = find_and_filter_successors_n(
                        kmers,
                        kmer,
                        kmer_len,
                        &max_kmer,
                        params.fraction,
                        params.low_count,
                        params.jump,
                        params.is_stranded,
                    );
                    if successors.is_empty() {
                        no_step = true;
                        break;
                    }
                    let next_lst = &kmers_by_pos[p + 1];
                    if successors
                        .iter()
                        .any(|suc| !next_lst.iter().any(|node| *node == suc.kmer))
                    {
                        no_step = true;
                        break;
                    }
                }
                if no_step {
                    break;
                }
                contig.left_repeat -= 1;
            }
        }

        if contig.right_repeat >= kmer_len as i32 && contig.right_repeat < contig.len_min() as i32 {
            let kmers_by_pos =
                build_right_repeat_kmer_sets_n::<N>(contig, kmer_len, contig.right_repeat);
            while contig.right_repeat >= kmer_len as i32 {
                let p = kmers_by_pos.len() - (contig.right_repeat as usize - kmer_len + 1);
                let mut bad_node = false;
                for kmer in &kmers_by_pos[p] {
                    if kmer_exists_with_abundance_n(kmers, kmer, kmer_len)
                        .is_none_or(|count| count < params.low_count as u32)
                    {
                        bad_node = true;
                        break;
                    }
                }
                if bad_node {
                    break;
                }

                let mut no_step = false;
                for kmer in &kmers_by_pos[p] {
                    let rc = kmer.revcomp(kmer_len);
                    let successors = find_and_filter_successors_n(
                        kmers,
                        &rc,
                        kmer_len,
                        &max_kmer,
                        params.fraction,
                        params.low_count,
                        params.jump,
                        params.is_stranded,
                    );
                    if successors.is_empty() {
                        no_step = true;
                        break;
                    }
                    let prev_lst = &kmers_by_pos[p - 1];
                    if successors.iter().any(|suc| {
                        let back = suc.kmer.revcomp(kmer_len);
                        !prev_lst.iter().any(|node| *node == back)
                    }) {
                        no_step = true;
                        break;
                    }
                }
                if no_step {
                    break;
                }
                contig.right_repeat -= 1;
            }
        }
    }
}

/// Join contigs that share k-1 suffix/prefix overlaps. Walks chains in a
/// single pass with pre-built prefix/suffix maps (was O(N² log N) per
/// loop+sort+remove pair; now O(N) total).
#[allow(dead_code)]
pub(crate) fn join_overlapping_contigs(contigs: &mut ContigSequenceList, kmer_len: usize) {
    use std::collections::HashMap;

    if contigs.len() < 2 || kmer_len < 2 {
        return;
    }
    let min_overlap = kmer_len - 1;

    let seqs: Vec<String> = contigs.iter().map(|c| c.primary_sequence()).collect();

    let mut prefix_map: HashMap<&str, usize> = HashMap::new();
    for (i, seq) in seqs.iter().enumerate() {
        if seq.len() >= min_overlap {
            prefix_map.entry(&seq[..min_overlap]).or_insert(i);
        }
    }

    let mut consumed = vec![false; contigs.len()];
    let mut new_contigs: ContigSequenceList = Vec::with_capacity(contigs.len());

    for start in 0..contigs.len() {
        if consumed[start] {
            continue;
        }
        let mut chain = vec![start];
        consumed[start] = true;
        let mut cur = start;
        loop {
            if seqs[cur].len() < min_overlap {
                break;
            }
            let suffix = &seqs[cur][seqs[cur].len() - min_overlap..];
            match prefix_map.get(suffix) {
                Some(&j) if j != cur && !consumed[j] => {
                    chain.push(j);
                    consumed[j] = true;
                    cur = j;
                }
                _ => break,
            }
        }
        if chain.len() == 1 {
            new_contigs.push(std::mem::replace(
                &mut contigs[start],
                ContigSequence::new(),
            ));
            continue;
        }
        let mut merged: Vec<char> = seqs[chain[0]].chars().collect();
        for &j in &chain[1..] {
            merged.extend(seqs[j][min_overlap..].chars());
        }
        let mut nc = ContigSequence::new();
        nc.insert_new_chunk_with(merged);
        new_contigs.push(nc);
    }

    *contigs = new_contigs;
    contigs.sort();
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::read_holder::ReadHolder;
    use crate::reads_getter::ReadsGetter;
    use crate::sorted_counter;

    #[test]
    fn test_digger_params_default() {
        let params = DiggerParams::default();
        assert!((params.fraction - 0.1).abs() < f64::EPSILON);
        assert_eq!(params.jump, 150);
        assert_eq!(params.low_count, 2);
    }

    #[test]
    fn test_reverse_snp_validation_requires_matching_reverse_complement_variants() {
        // The validator follows C++ ExtendToRight (graphdigger.hpp:2598-2610):
        //   step_back ← RC each backward variant
        //   for each: erase first kmer_len chars (RC(conv) entry kmer), then
        //   append last kmer_len chars of forward[0] (the conv kmer in
        //   forward orientation). Compared sorted lists must equal forward.
        //
        // Backward variants thus have the form: <kmer_len arbitrary entry
        // bases> + RC(forward bubble prefix). We construct two backward
        // bubbles below by reverse-engineering that requirement directly.
        let kmer_len = 5;
        // Forward bubble: 5-char SNP prefix + 5-char convergence tail "GCAGT".
        let forward = crate::snp_discovery::SnpResult {
            variants: vec![
                "GTCATGCAGT".chars().collect(),
                "ACCATGCAGT".chars().collect(),
            ],
            convergence_kmer: None,
            shift: 0,
            intrusion_node: None,
            diff_len: 0,
        };
        // For each forward variant build a backward variant whose RC has an
        // arbitrary 5-char entry prefix (here "AAAAA") followed by the
        // forward variant's SNP prefix.
        // RC(backward[0]) = "AAAAA" + "GTCAT"  → backward[0] = RC("AAAAAGTCAT") = "ATGACTTTTT"
        // RC(backward[1]) = "AAAAA" + "ACCAT"  → backward[1] = RC("AAAAAACCAT") = "ATGGTTTTTT"
        let backward = crate::snp_discovery::SnpResult {
            variants: vec![
                "ATGACTTTTT".chars().collect(),
                "ATGGTTTTTT".chars().collect(),
            ],
            convergence_kmer: None,
            shift: 0,
            intrusion_node: None,
            diff_len: 0,
        };
        // Mismatched: different SNP content (RC prefix has CCCAT instead of ACCAT).
        let mismatched = crate::snp_discovery::SnpResult {
            variants: vec![
                "ATGACTTTTT".chars().collect(),
                "ATGGGTTTTT".chars().collect(),
            ],
            convergence_kmer: None,
            shift: 0,
            intrusion_node: None,
            diff_len: 0,
        };
        // Length-mismatched: one extra char.
        let length_mismatched = crate::snp_discovery::SnpResult {
            variants: vec![
                "ATGACTTTTTC".chars().collect(),
                "ATGGTTTTTTC".chars().collect(),
            ],
            convergence_kmer: None,
            shift: 0,
            intrusion_node: None,
            diff_len: 0,
        };

        assert!(validate_reverse_snp(&forward, &backward, kmer_len));
        assert!(!validate_reverse_snp(&forward, &mismatched, kmer_len));
        assert!(!validate_reverse_snp(
            &forward,
            &length_mismatched,
            kmer_len
        ));
    }

    #[test]
    fn test_build_multi_chunk_contig_preserves_full_variant_paths() {
        let seq: Vec<char> = "AAACCCGGG".chars().collect();
        let forks = vec![ForkInfo {
            position: 3,
            variants: vec![vec!['C', 'C', 'C'], vec!['G', 'G', 'G']],
        }];

        let contig = build_multi_chunk_contig(&seq, &forks, 0);
        assert_eq!(contig.chunks.len(), 3);
        assert_eq!(contig.chunks[0], vec![vec!['A', 'A', 'A']]);
        assert_eq!(
            contig.chunks[1],
            vec![vec!['C', 'C', 'C'], vec!['G', 'G', 'G']]
        );
        assert_eq!(contig.chunks[2], vec![vec!['G', 'G', 'G']]);
    }

    #[test]
    fn test_collect_accepted_snp_nodes_dedupes_duplicate_variant_paths() {
        let mut kmers = KmerCount::new(3);
        let kmer = Kmer::from_kmer_str("ACT");
        let rkmer = kmer.revcomp(3);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        kmers.push_back(&canonical, 1);
        kmers.sort_and_uniq(0);

        let nodes =
            collect_accepted_snp_nodes(&['A', 'A', 'C'], &[vec!['T'], vec!['T']], 0, 3, &kmers);

        assert_eq!(nodes.len(), 1);
    }

    #[test]
    fn test_collect_accepted_snp_nodes_precision_two_uses_compact_lookup() {
        let kmer_len = 33;
        let mut kmers = KmerCount::new(kmer_len);
        let mut seq = "A".repeat(kmer_len - 1);
        seq.push('T');
        let kmer = Kmer::from_kmer_str(&seq);
        let rkmer = kmer.revcomp(kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        kmers.push_back(&canonical, 1);
        kmers.sort_and_uniq(0);
        kmers.build_hash_index();

        let last_chunk: Vec<char> = "A".repeat(kmer_len - 1).chars().collect();
        let nodes = collect_accepted_snp_nodes_n::<2>(
            &last_chunk,
            &[vec!['T'], vec!['T']],
            0,
            kmer_len,
            &kmers,
        );

        assert_eq!(nodes.len(), 1);
    }

    #[test]
    fn test_find_successors_direct_uses_kmer_presence_when_branch_bits_are_stale() {
        let kmer_len = 21;
        let mut kmers = KmerCount::new(kmer_len);
        for (seq, count) in [
            ("CTGCGCCCCGACACCCCGCCA", 21),
            ("GGCGGGGTGTCGGGGCGCAGC", 14),
            ("GGCGGGGTGTCGGGGCGCAGT", 7),
        ] {
            let kmer = Kmer::from_kmer_str(seq);
            let rkmer = kmer.revcomp(kmer_len);
            let canonical = if kmer < rkmer { kmer } else { rkmer };
            kmers.push_back(&canonical, count);
        }
        kmers.sort_and_uniq(0);
        kmers.build_hash_index();

        let reverse_neighbor = Kmer::from_kmer_str("CTGCGCCCCGACACCCCGCCA").revcomp(kmer_len);
        let max_kmer = Kmer::from_kmer_str("GGGGGGGGGGGGGGGGGGGGG");
        let successors = find_successors_direct(&kmers, &reverse_neighbor, kmer_len, &max_kmer, 2);

        assert!(successors
            .iter()
            .any(|s| s.kmer == Kmer::from_kmer_str("GGCGGGGTGTCGGGGCGCAGC") && s.nt == 1));
        assert!(successors
            .iter()
            .any(|s| s.kmer == Kmer::from_kmer_str("GGCGGGGTGTCGGGGCGCAGT") && s.nt == 2));
    }

    #[test]
    fn test_runtime_reversible_successors_precision_two_dispatches_compact() {
        let kmer_len = 33;
        let sequence = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTACGTAC";
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(sequence);
        let reads = vec![[holder, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, kmer_len, 1, 32);
        sorted_counter::get_branches(&mut kmers, kmer_len);

        let node = Kmer::from_kmer_str(&sequence[..kmer_len]);
        let max_kmer = Kmer::from_chars(kmer_len, std::iter::repeat_n('G', kmer_len));
        let node_n = KmerN::<2>::from_runtime(&node);
        let max_kmer_n = KmerN::<2>::from_runtime(&max_kmer);

        let runtime = get_reversible_node_successors_f(
            &kmers, &node, kmer_len, &max_kmer, 0.1, 1, false, false, false,
        );
        let compact = get_reversible_node_successors_f_n::<2>(
            &kmers,
            &node_n,
            kmer_len,
            &max_kmer_n,
            0.1,
            1,
            false,
            false,
            false,
        );

        assert!(!runtime.is_empty());
        assert_eq!(runtime.len(), compact.len());
        assert_eq!(
            runtime
                .iter()
                .map(|successor| successor.kmer.to_kmer_string(kmer_len))
                .collect::<Vec<_>>(),
            compact
                .iter()
                .map(|successor| successor.kmer.to_kmer_string(kmer_len))
                .collect::<Vec<_>>()
        );
    }

    #[test]
    fn test_extend_right_simple_precision_two_uses_compact_path() {
        let kmer_len = 33;
        let seq = format!("{}CG", "A".repeat(kmer_len));
        let mut reads = ReadHolder::new(false);
        reads.push_back_str(&seq);
        let holders = vec![[reads, ReadHolder::new(false)]];
        let mut kmers = crate::sorted_counter::count_kmers_sorted(&holders, kmer_len, 1, 32);
        crate::sorted_counter::get_branches(&mut kmers, kmer_len);
        kmers.build_hash_index();

        let start = Kmer::from_kmer_str(&seq[..kmer_len]);
        let max_kmer = Kmer::from_chars(kmer_len, std::iter::repeat_n('G', kmer_len));
        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_UNSET))
            .collect();
        let params = DiggerParams {
            fraction: 0.1,
            jump: 150,
            hist_min: 0,
            low_count: 1,
            allow_snps: false,
            is_stranded: true,
        };

        let extension = extend_right_simple(&kmers, &start, kmer_len, &max_kmer, &visited, &params);

        assert_eq!(extension, vec!['C', 'G']);
    }

    #[test]
    fn test_connect_contigs_through_graph_precision_two_uses_compact_frontier() {
        let kmer_len = 33;
        let read = format!("{}CGG", "A".repeat(kmer_len));
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(&read);
        let holders = vec![[holder, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&holders, kmer_len, 1, 32);
        sorted_counter::get_branches(&mut kmers, kmer_len);
        kmers.build_hash_index();

        let mut left = ContigSequence::new();
        left.insert_new_chunk_with("A".repeat(kmer_len).chars().collect());
        let mut right = ContigSequence::new();
        right.insert_new_chunk_with(format!("{}CGG", "A".repeat(kmer_len - 1)).chars().collect());
        let mut contigs = vec![left, right];

        connect_contigs_through_graph(&mut contigs, &kmers, kmer_len);

        assert_eq!(contigs.len(), 1);
        assert_eq!(
            contigs[0].primary_sequence(),
            format!("{}CCGG", "A".repeat(kmer_len))
        );
    }

    #[test]
    fn test_new_seed_flank_clip_preserves_cpp_extend_budget() {
        let kmer_len = 5;
        let mut contig = ContigSequence::new();
        contig.insert_new_chunk_with("ACGTACGTACGTACGTACGT".chars().collect());
        let kmers = KmerCount::new(kmer_len);

        clip_new_seed_flanks(&mut contig, &kmers, kmer_len);

        assert_eq!(contig.primary_sequence(), "CGTACGTACG");
        assert_eq!(contig.left_extend, 15);
        assert_eq!(contig.right_extend, 15);
    }

    #[test]
    fn test_finalize_new_seed_contigs_clears_removed_first_chunk_sequence() {
        let mut left = ReadHolder::new(false);
        left.push_back_str("AAAAAACGGGGG");
        let reads = vec![[left, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 3, 1, 32);
        sorted_counter::get_branches(&mut kmers, 3);
        kmers.build_hash_index();

        let mut contig = ContigSequence::new();
        contig.chunks = vec![
            vec![vec!['A', 'A', 'A', 'A', 'A', 'A']],
            vec![vec!['C']],
            vec![vec!['G', 'G', 'G', 'G', 'G']],
        ];
        let mut contigs = vec![contig];
        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_VISITED))
            .collect();

        finalize_new_seed_contigs(&mut contigs, &kmers, 3, &visited, None);

        assert!(contigs.is_empty());
        let aaa = kmers.find(&Kmer::from_kmer_str("AAA"));
        let ccc = kmers.find(&Kmer::from_kmer_str("CCC"));
        assert_eq!(visited[aaa].load(Ordering::Relaxed), NODE_STATE_UNSET);
        assert_eq!(
            visited[ccc].load(Ordering::Relaxed),
            NODE_STATE_VISITED,
            "removed short seed should clear only the first stored chunk sequence, matching C++"
        );
    }

    #[test]
    fn test_collect_temp_holding_sequences_matches_chunk_windows() {
        let mut contig = ContigSequence::new();
        contig.chunks = vec![
            vec![vec!['A', 'A', 'A', 'A']],
            vec![vec!['C'], vec!['G']],
            vec![vec!['T', 'T', 'T', 'T']],
        ];

        let seqs = collect_temp_holding_sequences(&contig, 3);
        assert_eq!(
            seqs,
            vec![
                "TTTT".chars().collect::<Vec<_>>(),
                "AAAA".chars().collect::<Vec<_>>(),
                "AACTT".chars().collect::<Vec<_>>(),
                "AAGTT".chars().collect::<Vec<_>>(),
            ]
        );
    }

    #[test]
    fn test_finalize_new_seed_contigs_can_reject_seed_via_test_graph() {
        let mut left = ReadHolder::new(false);
        left.push_back_str("AAACCCGGG");
        let reads = vec![[left, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 3, 1, 32);
        sorted_counter::get_branches(&mut kmers, 3);
        kmers.build_hash_index();

        let mut test_kmers = KmerCount::new(3);
        for kmer in ["AAA", "AAC", "ACC", "CCC"] {
            test_kmers.push_back(&Kmer::from_kmer_str(kmer), 1);
        }
        test_kmers.sort_and_uniq(0);
        test_kmers.build_hash_index();

        let mut contig = ContigSequence::new();
        contig.insert_new_chunk_with("AAACCCGGG".chars().collect());
        let mut contigs = vec![contig];
        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_VISITED))
            .collect();

        finalize_new_seed_contigs(
            &mut contigs,
            &kmers,
            3,
            &visited,
            Some(SeedTestGraph {
                kmers: &test_kmers,
                kmer_len: 3,
                hist_min: 2,
            }),
        );

        assert!(contigs.is_empty());
    }

    #[test]
    fn test_finalize_new_seed_contigs_precision_two_seed_test_uses_compact_lookup() {
        let k = 33;
        let sequence = format!("{}{}{}", "A".repeat(k), "C".repeat(k), "G".repeat(k));
        let mut reads_holder = ReadHolder::new(false);
        reads_holder.push_back_str(&sequence);
        let reads = vec![[reads_holder, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, k, 1, 32);
        sorted_counter::get_branches(&mut kmers, k);

        let mut test_kmers = KmerCount::new(k);
        let first = Kmer::from_kmer_str(&sequence[..k]);
        let rfirst = first.revcomp(k);
        let canonical = if first < rfirst { first } else { rfirst };
        test_kmers.push_back(&canonical, 1);
        test_kmers.sort_and_uniq(0);
        test_kmers.build_hash_index();

        let mut contig = ContigSequence::new();
        contig.insert_new_chunk_with(sequence.chars().collect());
        let mut contigs = vec![contig];
        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_VISITED))
            .collect();

        finalize_new_seed_contigs(
            &mut contigs,
            &kmers,
            k,
            &visited,
            Some(SeedTestGraph {
                kmers: &test_kmers,
                kmer_len: k,
                hist_min: 2,
            }),
        );

        assert!(contigs.is_empty());
    }

    #[test]
    fn test_set_temp_holding_only_changes_visited_nodes() {
        let states: Vec<AtomicU8> = [
            NODE_STATE_UNSET,
            NODE_STATE_VISITED,
            NODE_STATE_MULTI_CONTIG,
            NODE_STATE_TEMP_HOLDING,
        ]
        .into_iter()
        .map(AtomicU8::new)
        .collect();
        for state in &states {
            set_temp_holding(state);
        }
        let observed: Vec<u8> = states.iter().map(|s| s.load(Ordering::Relaxed)).collect();
        assert_eq!(
            observed,
            vec![
                NODE_STATE_UNSET,
                NODE_STATE_TEMP_HOLDING,
                NODE_STATE_MULTI_CONTIG,
                NODE_STATE_TEMP_HOLDING,
            ]
        );
    }

    #[test]
    fn test_clear_contig_kmers_state_clears_multicontig_too() {
        let mut left = ReadHolder::new(false);
        left.push_back_str("AAACCC");
        let reads = vec![[left, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 3, 1, 32);
        sorted_counter::get_branches(&mut kmers, 3);
        kmers.build_hash_index();

        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_MULTI_CONTIG))
            .collect();
        let seq: Vec<char> = "AAACC".chars().collect();
        clear_contig_kmers_state(&seq, &kmers, 3, &visited);

        let aaa = Kmer::from_kmer_str("AAA");
        let aac = Kmer::from_kmer_str("AAC");
        let acc = Kmer::from_kmer_str("ACC");
        for kmer in [aaa, aac, acc] {
            let idx = kmers.find(&kmer);
            assert_eq!(visited[idx].load(Ordering::Relaxed), NODE_STATE_UNSET);
        }
    }

    #[test]
    fn test_mark_contig_kmers_promotes_revisited_nodes_to_multicontig() {
        let mut left = ReadHolder::new(false);
        left.push_back_str("ACGTACTGCA");
        let reads = vec![[left, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 5, 1, 32);
        sorted_counter::get_branches(&mut kmers, 5);
        kmers.build_hash_index();

        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_UNSET))
            .collect();
        let seq: Vec<char> = "ACGTACTGCA".chars().collect();
        mark_contig_kmers(&seq, &kmers, 5, &visited);
        let once_marked: Vec<u8> = visited.iter().map(|s| s.load(Ordering::Relaxed)).collect();
        mark_contig_kmers(&seq, &kmers, 5, &visited);
        let twice_marked: Vec<u8> = visited.iter().map(|s| s.load(Ordering::Relaxed)).collect();

        assert!(once_marked.contains(&NODE_STATE_VISITED));
        assert!(twice_marked
            .iter()
            .all(|&state| { state == NODE_STATE_UNSET || state == NODE_STATE_MULTI_CONTIG }));
        assert!(twice_marked.contains(&NODE_STATE_MULTI_CONTIG));
    }

    #[test]
    fn test_contig_kmer_state_helpers_precision_two_use_compact_lookup() {
        let k = 33;
        let seq = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTACGTAC";
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(seq);
        let reads = vec![[holder, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, k, 1, 32);
        sorted_counter::get_branches(&mut kmers, k);

        let visited: Vec<AtomicU8> = (0..kmers.size())
            .map(|_| AtomicU8::new(NODE_STATE_UNSET))
            .collect();
        let chars: Vec<char> = seq.chars().collect();

        mark_contig_kmers(&chars, &kmers, k, &visited);
        assert_eq!(
            visited
                .iter()
                .filter(|state| state.load(Ordering::Relaxed) == NODE_STATE_VISITED)
                .count(),
            kmers.size()
        );

        set_contig_kmers_state(&chars, &kmers, k, &visited, NODE_STATE_TEMP_HOLDING);
        assert_eq!(
            visited
                .iter()
                .filter(|state| state.load(Ordering::Relaxed) == NODE_STATE_TEMP_HOLDING)
                .count(),
            kmers.size()
        );

        clear_contig_kmers_state(&chars, &kmers, k, &visited);
        assert!(visited
            .iter()
            .all(|state| state.load(Ordering::Relaxed) == NODE_STATE_UNSET));
    }

    #[test]
    fn test_check_repeats_does_not_overtrim_simple_linear_contig() {
        let mut left = ReadHolder::new(false);
        left.push_back_str("ACGTACTGCA");
        let reads = vec![[left, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 5, 1, 32);
        sorted_counter::get_branches(&mut kmers, 5);

        let mut contig = ContigSequence::new();
        contig.insert_new_chunk_with("ACGTACTGCA".chars().collect());
        contig.left_repeat = 6;
        contig.right_repeat = 6;

        let mut contigs = vec![contig];
        let params = DiggerParams {
            fraction: 0.1,
            jump: 150,
            hist_min: 0,
            low_count: 1,
            allow_snps: true,
            is_stranded: true,
        };
        check_repeats(&mut contigs, &kmers, 5, &params);

        assert_eq!(contigs[0].left_repeat, 6);
        assert_eq!(contigs[0].right_repeat, 6);
    }

    #[test]
    fn test_check_repeats_precision_two_uses_compact_kmer_sets() {
        let sequence = "AAAACCCCGGGGTTTTAAAACCCCGGGGTTTTACGTACGT";
        let kmer_len = 33;
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(sequence);
        let reads = vec![[holder, ReadHolder::new(false)]];
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, kmer_len, 1, 32);
        sorted_counter::get_branches(&mut kmers, kmer_len);

        let mut contig = ContigSequence::new();
        contig.insert_new_chunk_with(sequence.chars().collect());
        contig.left_repeat = 34;
        contig.right_repeat = 34;

        let mut contigs = vec![contig];
        let params = DiggerParams {
            fraction: 0.1,
            jump: 150,
            hist_min: 0,
            low_count: 1,
            allow_snps: true,
            is_stranded: false,
        };
        check_repeats(&mut contigs, &kmers, kmer_len, &params);

        assert_eq!(contigs[0].left_repeat, 34);
        assert_eq!(contigs[0].right_repeat, 34);
    }

    #[test]
    fn test_simple_assembly() {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        let rg = ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false).unwrap();
        let reads = rg.reads().to_vec();

        // Count k-mers and compute branches
        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 21, 2, 32);
        sorted_counter::get_branches(&mut kmers, 21);

        let params = DiggerParams::default();

        let contigs = assemble_contigs(&mut kmers, 21, &params);

        // Should produce some contigs
        assert!(!contigs.is_empty(), "Expected at least one contig");

        // Total assembled bases should be reasonable
        let total_bases: usize = contigs.iter().map(|c| c.len_min()).sum();
        assert!(
            total_bases > 1000,
            "Expected >1000 assembled bases, got {}",
            total_bases
        );

        // C++ assembles ~2342bp genome, 16 contigs, N50=242
        // Our simplified assembler should produce a comparable result
        eprintln!(
            "Assembled {} contigs, total {}bp, longest {}bp",
            contigs.len(),
            total_bases,
            contigs.first().map(|c| c.len_min()).unwrap_or(0)
        );
    }
}
