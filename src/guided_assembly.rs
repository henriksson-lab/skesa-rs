//! Target-guided assembly support for SAUTE and SAUTE-prot.
//!
//! This module is being translated bottom-up from upstream `guidedassembler.hpp`
//! and related guided-path/GFA code. The active parity tracker is
//! `SAUTE_TRANSLATION_PLAN.md`; documented open gaps remain until the relevant
//! plan rows receive two fresh audits.

use crate::counter::KmerCount;
use crate::db_graph::{DBGraph, SortedDbGraph, Successor};
use crate::genetic_code::GeneticCode;
use crate::gfa::{GfaBase, GfaGraph, GraphCleaner, VarNum};
use crate::glb_align::SMatrix;
use crate::graph_digger::{
    get_filtered_node_successors_f, get_filtered_node_successors_f_n,
    get_reversible_node_successors_f, get_reversible_node_successors_f_n, SuccessorCandidate,
    SuccessorCandidateN,
};
use crate::guided_graph::{Anchor, GuidedGraph, NodeKey};
use crate::guided_path::{
    GuidedBranch, GuidedNode, GuidedPath, GuidedPathAa, GuidedPathFs, GuidedPathNa,
    GUIDED_LEFT_FORK, GUIDED_NO_FORK, GUIDED_RIGHT_FORK, GUIDED_SECONDARY_KMER,
};
use crate::kmer::{kmer_n_hash_map_with_capacity, Kmer, KmerN, KmerNHashMap};
use crate::kmer_counter;
use crate::model::{reverse_complement, BIN2NT};
use crate::reads_getter::ReadPair;
use crate::sorted_counter;
use rayon::prelude::*;
use std::collections::BTreeMap;
use std::collections::BTreeSet;
use std::collections::HashMap;
use std::collections::HashSet;
use std::io::Write;
use std::sync::Mutex;

/// A target/reference sequence for guided assembly
#[derive(Clone, Debug)]
pub struct Target {
    pub name: String,
    pub sequence: String,
}

/// Constructor parameters for the shared SAUTE guided assembler base.
///
/// Mirrors `CGuidedAssembler` constructor arguments from
/// `guidedassembler.hpp`; read storage and concrete NA/AA target parsing are
/// wired in later rows.
#[derive(Clone, Debug)]
pub struct GuidedAssemblerConfig {
    pub kmer_len: usize,
    pub secondary_kmer_len: usize,
    pub extend_ends: bool,
    pub protect_ends: bool,
    pub keep_subgraphs: bool,
    pub min_count: u32,
    pub fraction: f64,
    pub graph_is_stranded: bool,
    pub word_size: usize,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub drop_off: i32,
    pub kmer_complexity: usize,
    pub max_fork_density: f64,
    pub buf_length: usize,
    pub ncores: usize,
    pub not_aligned_len: i32,
    pub not_aligned_count: i32,
    pub aligned_count: i32,
    pub maxp: i32,
    pub target_coverage: f64,
    pub min_hit_len: usize,
    pub no_reads: bool,
    pub no_pairs: bool,
    pub secondary_kmer_threshold: i32,
    pub remove_homopolymer_indels: bool,
    pub homopolymer_len: usize,
    pub homopolymer_ratio: f64,
}

impl Default for GuidedAssemblerConfig {
    fn default() -> Self {
        Self {
            kmer_len: 21,
            secondary_kmer_len: 21,
            extend_ends: false,
            protect_ends: false,
            keep_subgraphs: false,
            min_count: 2,
            fraction: 0.1,
            graph_is_stranded: true,
            word_size: 12,
            gap_open: 5,
            gap_extend: 3,
            drop_off: 300,
            kmer_complexity: 0,
            max_fork_density: 0.0,
            buf_length: 200,
            ncores: 1,
            not_aligned_len: 10,
            not_aligned_count: 3,
            aligned_count: 3,
            maxp: 20,
            target_coverage: 0.05,
            min_hit_len: 100,
            no_reads: false,
            no_pairs: false,
            secondary_kmer_threshold: 0,
            remove_homopolymer_indels: false,
            homopolymer_len: 10,
            homopolymer_ratio: 0.8,
        }
    }
}

/// First-pass shared base for upstream `CGuidedAssembler`.
pub struct GuidedAssembler<'a> {
    pub config: GuidedAssemblerConfig,
    pub(crate) graph_uniformity: f64,
    pub(crate) min_bases_per_fork: f64,
    pub(crate) graph: KmerCount,
    pub(crate) secondary_graph: Option<KmerCount>,
    pub(crate) secondary_graph_shares_primary: bool,
    pub(crate) raw_reads: Option<&'a mut [ReadPair]>,
    pub(crate) kmer_hash: GraphHashBuckets,
    pub(crate) gfa_collection: Vec<GfaGraph>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[allow(dead_code)]
pub(crate) struct GraphHashEntry {
    pub node_id: usize,
    pub count: u32,
}

impl GraphHashEntry {
    fn new(graph_index: usize, reverse: bool, count: u64) -> Self {
        Self {
            node_id: graph_index * 2 + usize::from(reverse),
            count: count as u32,
        }
    }

    fn graph_index(&self) -> usize {
        self.node_id / 2
    }

    fn reverse(&self) -> bool {
        self.node_id % 2 != 0
    }

    fn node_n<const N: usize>(&self, graph: &KmerCount, kmer_len: usize) -> KmerN<N> {
        let (node, _) = graph.get_kmer_count_n::<N>(self.graph_index());
        if self.reverse() {
            node.revcomp(kmer_len)
        } else {
            node
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[allow(dead_code)]
pub(crate) struct GraphHashBuckets {
    buckets: Vec<Vec<GraphHashEntry>>,
}

#[allow(dead_code)]
impl GraphHashBuckets {
    pub(crate) fn new(bucket_count: usize) -> Self {
        Self {
            buckets: vec![Vec::new(); bucket_count],
        }
    }

    pub(crate) fn len(&self) -> usize {
        self.buckets.len()
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.buckets.is_empty()
    }

    pub(crate) fn push(&mut self, bucket: usize, entry: GraphHashEntry) {
        if let Some(entries) = self.buckets.get_mut(bucket) {
            entries.push(entry);
        }
    }

    pub(crate) fn extend_bucket(&mut self, bucket: usize, entries: Vec<GraphHashEntry>) {
        if let Some(dst) = self.buckets.get_mut(bucket) {
            dst.extend(entries);
        }
    }

    pub(crate) fn bucket(&self, bucket: usize) -> &[GraphHashEntry] {
        self.buckets.get(bucket).map_or(&[], Vec::as_slice)
    }

    pub(crate) fn iter(&self) -> impl Iterator<Item = &[GraphHashEntry]> {
        self.buckets.iter().map(Vec::as_slice)
    }

    pub(crate) fn entries_iter(&self) -> impl Iterator<Item = &GraphHashEntry> {
        self.buckets.iter().flat_map(|bucket| bucket.iter())
    }

    pub(crate) fn entry_count(&self) -> usize {
        self.buckets.iter().map(Vec::len).sum()
    }

    pub(crate) fn entry_capacity(&self) -> usize {
        self.buckets.iter().map(Vec::capacity).sum()
    }

    pub(crate) fn occupied_bucket_count(&self) -> usize {
        self.buckets
            .iter()
            .filter(|bucket| !bucket.is_empty())
            .count()
    }

    pub(crate) fn memory_footprint(&self) -> usize {
        self.buckets.capacity() * std::mem::size_of::<Vec<GraphHashEntry>>()
            + self.entry_capacity() * std::mem::size_of::<GraphHashEntry>()
    }

    pub(crate) fn sort_buckets_by_count(&mut self) {
        self.buckets
            .par_iter_mut()
            .for_each(|bucket| bucket.sort_unstable_by(|a, b| b.count.cmp(&a.count)));
    }

    pub(crate) fn clear(&mut self) {
        self.buckets.par_iter_mut().for_each(Vec::clear);
        self.buckets.clear();
    }

    pub(crate) fn clear_range(&mut self, from: usize, step: usize) {
        let to = from.saturating_add(step).min(self.buckets.len());
        if from >= to {
            return;
        }
        self.buckets[from..to].par_iter_mut().for_each(Vec::clear);
    }
}

/// Upstream-shaped target entry from `TTargets`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) struct GuidedTarget {
    pub sequence: String,
    pub min_len: usize,
    pub words: HashSet<u32>,
    pub claimed: bool,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[allow(dead_code)]
pub(crate) struct NaSeedDiscovery {
    pub target_kmers: BTreeMap<Kmer, usize>,
    pub periodic_points: BTreeSet<usize>,
    pub simplified_bases: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(dead_code)]
struct NaSeedDiscoveryN<const N: usize> {
    target_kmers: KmerNHashMap<N, usize>,
    periodic_points: BTreeSet<usize>,
    simplified_bases: usize,
}

impl<const N: usize> Default for NaSeedDiscoveryN<N> {
    fn default() -> Self {
        Self {
            target_kmers: KmerNHashMap::default(),
            periodic_points: BTreeSet::new(),
            simplified_bases: 0,
        }
    }
}

impl<const N: usize> NaSeedDiscoveryN<N> {
    fn into_runtime(self, kmer_len: usize) -> NaSeedDiscovery {
        let mut target_kmers = BTreeMap::new();
        for (node, pos) in self.target_kmers {
            target_kmers.insert(node.into_runtime(kmer_len), pos);
        }
        NaSeedDiscovery {
            target_kmers,
            periodic_points: self.periodic_points,
            simplified_bases: self.simplified_bases,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
#[allow(dead_code)]
pub(crate) struct AaSeedDiscovery {
    pub target_kmers: BTreeMap<Kmer, usize>,
    pub periodic_points: BTreeSet<usize>,
    pub simplified_bases: usize,
    pub seed_positions: usize,
    pub target_len: usize,
}

#[derive(Clone, Debug, PartialEq, Eq)]
#[allow(dead_code)]
struct AaSeedDiscoveryN<const N: usize> {
    target_kmers: KmerNHashMap<N, usize>,
    periodic_points: BTreeSet<usize>,
    simplified_bases: usize,
    seed_positions: usize,
    target_len: usize,
}

impl<const N: usize> Default for AaSeedDiscoveryN<N> {
    fn default() -> Self {
        Self {
            target_kmers: KmerNHashMap::default(),
            periodic_points: BTreeSet::new(),
            simplified_bases: 0,
            seed_positions: 0,
            target_len: 0,
        }
    }
}

impl<const N: usize> AaSeedDiscoveryN<N> {
    fn into_runtime(self, kmer_len: usize) -> AaSeedDiscovery {
        let mut target_kmers = BTreeMap::new();
        for (node, pos) in self.target_kmers {
            target_kmers.insert(node.into_runtime(kmer_len), pos);
        }
        AaSeedDiscovery {
            target_kmers,
            periodic_points: self.periodic_points,
            simplified_bases: self.simplified_bases,
            seed_positions: self.seed_positions,
            target_len: self.target_len,
        }
    }
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SeedBoundary {
    pub left_not_aligned: usize,
    pub right_not_aligned: usize,
    pub left_penalty: i32,
    pub right_penalty: i32,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct SeedExtensionPlan {
    pub boundary: SeedBoundary,
    pub left_target: String,
    pub right_target: String,
    pub left_remaining_len: usize,
    pub right_left_len: usize,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub(crate) struct GuidedSeedExtensionStats {
    pub assembled_len: usize,
    pub collapsed_left: usize,
    pub collapsed_right: usize,
    pub interrupted: bool,
    pub total_forks: i32,
    pub aligned_forks: i32,
    pub total_length: usize,
    pub aligned_length: usize,
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) struct GuidedAssemblyResult {
    pub accession: String,
    pub graph: GfaGraph,
    pub seed_count: usize,
    pub(crate) stats: GuidedSeedExtensionStats,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GuidedAssembleSummary {
    pub variants_before: VarNum,
    pub variants_after: VarNum,
    pub graph_count_before_cleanup: usize,
    pub graph_count_after_cleanup: usize,
}

impl GuidedNode for Kmer {
    fn is_valid(&self) -> bool {
        true
    }
}

impl<const N: usize> GuidedNode for KmerN<N> {
    fn is_valid(&self) -> bool {
        true
    }
}

impl SeedExtensionPlan {
    pub fn needs_left_extension(&self) -> bool {
        !self.left_target.is_empty()
    }

    pub fn needs_right_extension(&self) -> bool {
        !self.right_target.is_empty()
    }
}

impl SeedBoundary {
    pub fn accepted_for_kmer_len(&self, kmer_len: usize) -> bool {
        self.left_not_aligned + self.right_not_aligned <= kmer_len / 2
    }
}

impl GuidedTarget {
    fn new(sequence: String, min_len: usize) -> Self {
        Self {
            sequence,
            min_len,
            words: HashSet::new(),
            claimed: false,
        }
    }
}

/// First-pass nucleotide guided assembler wrapper for `CGuidedAssemblerNA`.
pub struct GuidedAssemblerNa<'a> {
    pub(crate) base: GuidedAssembler<'a>,
    pub(crate) seed_prec: i32,
    pub(crate) match_score: i32,
    pub(crate) mismatch: i32,
    pub(crate) targets: BTreeMap<String, GuidedTarget>,
}

/// First-pass protein guided assembler wrapper for `CGuidedAssemblerAA`.
pub struct GuidedAssemblerAa<'a> {
    pub(crate) base: GuidedAssembler<'a>,
    pub(crate) genetic_code: GeneticCode,
    #[allow(dead_code)]
    pub(crate) translate_na: bool,
    pub(crate) fs_open: i32,
    pub(crate) allow_frameshifts: bool,
    pub(crate) targets: BTreeMap<String, GuidedTarget>,
}

#[allow(dead_code)]
impl<'a> GuidedAssemblerNa<'a> {
    /// Constructor-state portion of `CGuidedAssemblerNA`.
    pub fn new(
        base: GuidedAssembler<'a>,
        targets_fasta: &str,
        seed_prec: i32,
        match_score: i32,
        mismatch: i32,
    ) -> Result<Self, String> {
        let targets = Self::read_targets_na_from_str(
            targets_fasta,
            base.config.target_coverage,
            base.config.min_hit_len,
        )?;
        Ok(Self {
            base,
            seed_prec,
            match_score,
            mismatch,
            targets,
        })
    }

    /// Public wrapper for `CGuidedAssemblerNA` construction-time `Assemble`.
    pub fn assemble(&mut self) -> Result<GuidedAssembleSummary, String> {
        let targets = Mutex::new(std::mem::take(&mut self.targets));
        let seed_prec = self.seed_prec;
        let match_score = self.match_score;
        let mismatch = self.mismatch;
        let result = self.base.assemble_with(
            false,
            |acc| {
                targets
                    .lock()
                    .expect("target metadata mutex poisoned")
                    .get(acc)
                    .map(|target| (target.min_len, target.words.clone()))
            },
            |base, thr, rslts| {
                let results = assemble_targets_na_job_shared(
                    base,
                    &targets,
                    thr,
                    seed_prec,
                    match_score,
                    mismatch,
                );
                rslts.extend(results.into_iter().map(|result| result.graph));
            },
        );
        self.targets = targets
            .into_inner()
            .expect("target metadata mutex poisoned after assembly");
        result
    }

    /// Port of `CGuidedAssemblerNA::ReadTargets`.
    pub(crate) fn read_targets_na_from_str(
        targets_fasta: &str,
        target_coverage: f64,
        min_hit_len: usize,
    ) -> Result<BTreeMap<String, GuidedTarget>, String> {
        let mut chars = targets_fasta.trim_start().chars();
        if chars.next() != Some('>') {
            return Err("Invalid fasta file format for targets".to_string());
        }

        let mut targets = BTreeMap::new();
        let body: String = chars.collect();
        for record in split_fasta_records_preserving_embedded_gt(&body) {
            let first_ret = record
                .find('\n')
                .ok_or_else(|| "Invalid fasta file format for targets".to_string())?;
            let acc_line = &record[..first_ret];
            let acc = acc_line.split([' ', '\t']).next().unwrap_or("").to_string();
            let mut target = record[first_ret + 1..].replace('\n', "");
            target.make_ascii_uppercase();
            if target.chars().any(|c| !"ACGTYRWSKMDVHBXN".contains(c)) {
                return Err("Invalid sequence in fasta file for targets".to_string());
            }
            let min_len =
                ((target.len() as f64 * target_coverage).min(min_hit_len as f64)) as usize;
            targets.insert(acc, GuidedTarget::new(target, min_len));
        }

        Ok(targets)
    }

    /// Port of the nucleotide target-word setup loop at the start of
    /// `CGuidedAssemblerNA::AssemblerJob`.
    pub(crate) fn populate_target_words(&mut self) {
        for target in self.targets.values_mut() {
            populate_na_target_words(target, self.base.config.word_size);
        }
    }

    /// First-pass port of the nucleotide seed-discovery phase inside
    /// `CGuidedAssemblerNA::AssemblerJob`, returning C++'s `target_kmers`
    /// equivalent plus diagnostic counters.
    pub(crate) fn find_target_kmers_na(&self, target: &mut GuidedTarget) -> NaSeedDiscovery {
        find_target_kmers_na(
            target,
            &self.base.graph,
            self.base.config.kmer_len,
            self.base.config.word_size,
            self.match_score,
            self.mismatch,
            self.seed_prec,
            self.base.config.kmer_complexity,
            self.base.config.fraction,
            Some(&self.base.kmer_hash),
        )
    }

    /// Port of the nucleotide `min_element` seed ordering in
    /// `CGuidedAssemblerNA::AssemblerJob`.
    pub(crate) fn select_next_seed_na(&self, discovery: &NaSeedDiscovery) -> Option<(Kmer, usize)> {
        select_next_seed_na(
            &discovery.target_kmers,
            &self.base.graph,
            self.base.config.kmer_len,
        )
    }

    /// Port of the nucleotide seed boundary penalty block before
    /// `CGuidedGraph::StartNewAssembly`.
    pub(crate) fn score_seed_boundary_na(
        &self,
        kmer_seq: &str,
        target: &str,
        first_matching_kmer: usize,
    ) -> SeedBoundary {
        score_seed_boundary_na(
            kmer_seq,
            target,
            first_matching_kmer,
            self.base.config.kmer_len,
            self.match_score,
            self.mismatch,
        )
    }

    /// Port of selected-seed extension target setup in
    /// `CGuidedAssemblerNA::AssemblerJob`.
    pub(crate) fn prepare_seed_extension_na(
        &self,
        kmer_seq: &str,
        target: &str,
        first_matching_kmer: usize,
    ) -> Option<SeedExtensionPlan> {
        prepare_seed_extension_na(
            kmer_seq,
            target,
            first_matching_kmer,
            self.base.config.kmer_len,
            self.match_score,
            self.mismatch,
        )
    }

    /// Port of the selected-seed extension block in
    /// `CGuidedAssemblerNA::AssemblerJob`.
    pub(crate) fn assemble_seed_na(
        &self,
        guided_graph: &mut GuidedGraph,
        target_kmers: &mut BTreeMap<Kmer, usize>,
        initial_node: Kmer,
        first_matching_kmer: usize,
        target: &str,
    ) -> Option<GuidedSeedExtensionStats> {
        assemble_seed_na_with_base(
            &self.base,
            guided_graph,
            target_kmers,
            initial_node,
            first_matching_kmer,
            target,
            self.match_score,
            self.mismatch,
        )
    }

    /// First-pass per-target loop from `CGuidedAssemblerNA::AssemblerJob`.
    ///
    /// This drives the already translated target-word setup, seed discovery,
    /// selected-seed extension, and `CGuidedGraph::GetGFAGraph` conversion.
    /// Upstream GFA cleanup/scoring/output phases remain tracked separately.
    pub(crate) fn assemble_targets_na(&mut self) -> Vec<GuidedAssemblyResult> {
        crate::dispatch_kmer_precision!(self.base.config.kmer_len, |N| {
            self.assemble_targets_na_n::<N>()
        })
    }

    fn assemble_targets_na_n<const N: usize>(&mut self) -> Vec<GuidedAssemblyResult> {
        if self.base.kmer_hash.is_empty() {
            self.base.create_graph_hash();
        }

        let mut results = Vec::new();
        let accessions: Vec<String> = self.targets.keys().cloned().collect();
        for acc in accessions {
            let (target_seq, target_words, min_len, mut target_kmers) = {
                let Some(target) = self.targets.get_mut(&acc) else {
                    continue;
                };
                if target.claimed {
                    continue;
                }
                target.claimed = true;
                if target.sequence.len() < self.base.config.kmer_len {
                    continue;
                }
                populate_na_target_words(target, self.base.config.word_size);
                let discovery = find_target_kmers_na_n::<N>(
                    target,
                    &self.base.graph,
                    self.base.config.kmer_len,
                    self.base.config.word_size,
                    self.match_score,
                    self.mismatch,
                    self.seed_prec,
                    self.base.config.kmer_complexity,
                    self.base.config.fraction,
                    Some(&self.base.kmer_hash),
                );
                (
                    target.sequence.clone(),
                    target.words.clone(),
                    target.min_len,
                    discovery.target_kmers,
                )
            };

            let seed_count = target_kmers.len();
            let mut guided_graph = GuidedGraph::<KmerN<N>>::new_for_key_with_secondary_kmer_len(
                self.base.config.kmer_len,
                self.base.config.secondary_kmer_len,
            );
            guided_graph.set_target(&acc);
            log_guided_graph_storage("na_after_seed_discovery", &guided_graph, target_kmers.len());
            let mut stats = GuidedSeedExtensionStats::default();

            while let Some((initial_node, first_matching_kmer)) =
                select_next_seed_na_n(&target_kmers, &self.base.graph, self.base.config.kmer_len)
            {
                target_kmers.remove(&initial_node);
                if let Some(seed_stats) = assemble_seed_na_with_base_n::<N>(
                    &self.base,
                    &mut guided_graph,
                    &mut target_kmers,
                    initial_node,
                    first_matching_kmer,
                    &target_seq,
                    self.match_score,
                    self.mismatch,
                ) {
                    stats.assembled_len += seed_stats.assembled_len;
                    stats.collapsed_left += seed_stats.collapsed_left;
                    stats.collapsed_right += seed_stats.collapsed_right;
                    stats.interrupted |= seed_stats.interrupted;
                }
            }
            log_guided_graph_storage("na_after_seed_extension", &guided_graph, target_kmers.len());

            let gfa_graph = guided_graph.get_gfa_graph();
            crate::rss_probe::log("na_after_get_gfa_graph");
            let graphs = postprocess_guided_gfa(gfa_graph, &self.base, min_len, &target_words);
            crate::rss_probe::log("na_after_postprocess_guided_gfa");
            for graph in graphs {
                results.push(GuidedAssemblyResult {
                    accession: acc.clone(),
                    graph,
                    seed_count,
                    stats: stats.clone(),
                });
            }
        }

        results
    }
}

#[allow(dead_code)]
impl<'a> GuidedAssemblerAa<'a> {
    /// Constructor-state portion of `CGuidedAssemblerAA`.
    pub fn new(
        base: GuidedAssembler<'a>,
        targets_fasta: &str,
        genetic_code: GeneticCode,
        translate_na: bool,
        fs_open: i32,
        allow_frameshifts: bool,
    ) -> Result<Self, String> {
        let targets = Self::read_targets_aa_from_str(
            targets_fasta,
            base.config.target_coverage,
            base.config.min_hit_len,
            &genetic_code,
            translate_na,
        )?;
        Ok(Self {
            base,
            genetic_code,
            translate_na,
            fs_open,
            allow_frameshifts,
            targets,
        })
    }

    /// Public wrapper for `CGuidedAssemblerAA` construction-time `Assemble`.
    pub fn assemble(&mut self) -> Result<GuidedAssembleSummary, String> {
        let targets = Mutex::new(std::mem::take(&mut self.targets));
        let genetic_code = self.genetic_code.clone();
        let allow_frameshifts = self.allow_frameshifts;
        let fs_open = self.fs_open;
        let result = self.base.assemble_with(
            !allow_frameshifts,
            |acc| {
                targets
                    .lock()
                    .expect("target metadata mutex poisoned")
                    .get(acc)
                    .map(|target| (target.min_len, target.words.clone()))
            },
            |base, thr, rslts| {
                let results = assemble_targets_aa_job_shared(
                    base,
                    &targets,
                    thr,
                    &genetic_code,
                    allow_frameshifts,
                    fs_open,
                );
                rslts.extend(results.into_iter().map(|result| result.graph));
            },
        );
        self.targets = targets
            .into_inner()
            .expect("target metadata mutex poisoned after assembly");
        result
    }

    /// Port of `CGuidedAssemblerAA::ReadTargets`.
    pub(crate) fn read_targets_aa_from_str(
        targets_fasta: &str,
        target_coverage: f64,
        min_hit_len: usize,
        genetic_code: &GeneticCode,
        translate_na: bool,
    ) -> Result<BTreeMap<String, GuidedTarget>, String> {
        let mut chars = targets_fasta.trim_start().chars();
        if chars.next() != Some('>') {
            return Err("Invalid fasta file format for targets".to_string());
        }

        let accepted_symbols = if translate_na {
            "ACGTYRWSKMDVHBXN"
        } else {
            "UARNDCQEGHILKMFPSTWYVBJZX*"
        };
        let mut targets = BTreeMap::new();
        let body: String = chars.collect();
        for record in split_fasta_records_preserving_embedded_gt(&body) {
            let first_ret = record
                .find('\n')
                .ok_or_else(|| "Invalid fasta file format for targets".to_string())?;
            let acc_line = &record[..first_ret];
            let acc = acc_line.split([' ', '\t']).next().unwrap_or("").to_string();
            let mut target = record[first_ret + 1..].replace('\n', "");
            target.make_ascii_uppercase();
            if target.chars().any(|c| !accepted_symbols.contains(c)) {
                return Err("Invalid sequence in fasta file for targets".to_string());
            }
            if translate_na {
                target = genetic_code.translate(&target, true);
            } else {
                target = target
                    .chars()
                    .map(|c| if c == 'U' || c == 'J' { 'X' } else { c })
                    .collect();
            }
            let min_len =
                ((3.0 * target.len() as f64 * target_coverage).min(min_hit_len as f64)) as usize;
            targets.insert(acc, GuidedTarget::new(target, min_len));
        }

        Ok(targets)
    }

    /// Port of the protein target-word setup loop at the start of
    /// `CGuidedAssemblerAA::AssemblerJob`.
    pub(crate) fn populate_target_words(&mut self) {
        for target in self.targets.values_mut() {
            populate_aa_target_words(target, self.base.config.word_size, &self.genetic_code);
        }
    }

    /// First-pass port of the protein seed-discovery phase inside
    /// `CGuidedAssemblerAA::AssemblerJob`.
    pub(crate) fn find_target_kmers_aa(&self, target: &mut GuidedTarget) -> AaSeedDiscovery {
        let blosum = SMatrix::new_blosum62();
        find_target_kmers_aa(
            target,
            &self.base.graph,
            self.base.config.kmer_len,
            self.base.config.word_size,
            self.base.config.kmer_complexity,
            self.base.config.fraction,
            &self.genetic_code,
            &blosum.matrix,
            Some(&self.base.kmer_hash),
        )
    }

    /// Port of the protein `min_element` seed ordering in
    /// `CGuidedAssemblerAA::AssemblerJob`.
    pub(crate) fn select_next_seed_aa(&self, discovery: &AaSeedDiscovery) -> Option<(Kmer, usize)> {
        select_next_seed_aa(
            &discovery.target_kmers,
            &self.base.graph,
            self.base.config.kmer_len,
            discovery.target_len,
        )
    }

    /// Port of the protein seed boundary penalty block before
    /// `CGuidedGraph::StartNewAssembly`.
    pub(crate) fn score_seed_boundary_aa(
        &self,
        kmer_prot: &str,
        target: &str,
        first_matching_kmer: usize,
    ) -> SeedBoundary {
        let blosum = SMatrix::new_blosum62();
        score_seed_boundary_aa(
            kmer_prot,
            target,
            first_matching_kmer,
            self.base.config.kmer_len,
            &blosum.matrix,
        )
    }

    /// Port of selected-seed extension target setup in
    /// `CGuidedAssemblerAA::AssemblerJob`.
    pub(crate) fn prepare_seed_extension_aa(
        &self,
        kmer_prot: &str,
        target: &str,
        first_matching_kmer: usize,
    ) -> Option<SeedExtensionPlan> {
        let blosum = SMatrix::new_blosum62();
        prepare_seed_extension_aa(
            kmer_prot,
            target,
            first_matching_kmer,
            self.base.config.kmer_len,
            &blosum.matrix,
        )
    }

    /// First-pass port of the selected-seed extension block in
    /// `CGuidedAssemblerAA::AssemblerJob`.
    pub(crate) fn assemble_seed_aa(
        &self,
        guided_graph: &mut GuidedGraph,
        target_kmers: &mut BTreeMap<Kmer, usize>,
        initial_node: Kmer,
        first_matching_kmer: usize,
        target: &str,
    ) -> Option<GuidedSeedExtensionStats> {
        assemble_seed_aa_with_base(
            &self.base,
            guided_graph,
            target_kmers,
            initial_node,
            first_matching_kmer,
            target,
            &self.genetic_code,
            self.allow_frameshifts,
            self.fs_open,
        )
    }

    /// First-pass per-target loop from `CGuidedAssemblerAA::AssemblerJob`.
    ///
    /// This drives target-word setup, protein seed discovery, selected-seed
    /// extension, and `CGuidedGraph::GetGFAGraph` conversion. `TranslateToAA`
    /// and upstream GFA cleanup/scoring/output phases remain tracked
    /// separately.
    pub(crate) fn assemble_targets_aa(&mut self) -> Vec<GuidedAssemblyResult> {
        crate::dispatch_kmer_precision!(self.base.config.kmer_len, |N| {
            self.assemble_targets_aa_n::<N>()
        })
    }

    fn assemble_targets_aa_n<const N: usize>(&mut self) -> Vec<GuidedAssemblyResult> {
        if self.base.kmer_hash.is_empty() {
            self.base.create_graph_hash();
        }

        let mut results = Vec::new();
        let accessions: Vec<String> = self.targets.keys().cloned().collect();
        for acc in accessions {
            let (target_seq, target_words, min_len, mut target_kmers, target_len) = {
                let Some(target) = self.targets.get_mut(&acc) else {
                    continue;
                };
                if target.claimed {
                    continue;
                }
                target.claimed = true;
                if target.sequence.len() * 3 < self.base.config.kmer_len {
                    continue;
                }
                populate_aa_target_words(target, self.base.config.word_size, &self.genetic_code);
                let blosum = SMatrix::new_blosum62();
                let discovery = find_target_kmers_aa_n::<N>(
                    target,
                    &self.base.graph,
                    self.base.config.kmer_len,
                    self.base.config.word_size,
                    self.base.config.kmer_complexity,
                    self.base.config.fraction,
                    &self.genetic_code,
                    &blosum.matrix,
                    Some(&self.base.kmer_hash),
                );
                (
                    target.sequence.clone(),
                    target.words.clone(),
                    target.min_len,
                    discovery.target_kmers,
                    discovery.target_len,
                )
            };

            let seed_count = target_kmers.len();
            let mut guided_graph = GuidedGraph::<KmerN<N>>::new_for_key_with_secondary_kmer_len(
                self.base.config.kmer_len,
                self.base.config.secondary_kmer_len,
            );
            guided_graph.set_target(&acc);
            log_guided_graph_storage("aa_after_seed_discovery", &guided_graph, target_kmers.len());
            let mut stats = GuidedSeedExtensionStats::default();

            while let Some((initial_node, first_matching_kmer)) = select_next_seed_aa_n::<N>(
                &target_kmers,
                &self.base.graph,
                self.base.config.kmer_len,
                target_len,
            ) {
                target_kmers.remove(&initial_node);
                if let Some(seed_stats) = assemble_seed_aa_with_base_n::<N>(
                    &self.base,
                    &mut guided_graph,
                    &mut target_kmers,
                    initial_node,
                    first_matching_kmer,
                    &target_seq,
                    &self.genetic_code,
                    self.allow_frameshifts,
                    self.fs_open,
                ) {
                    stats.assembled_len += seed_stats.assembled_len;
                    stats.collapsed_left += seed_stats.collapsed_left;
                    stats.collapsed_right += seed_stats.collapsed_right;
                    stats.interrupted |= seed_stats.interrupted;
                    stats.total_forks += seed_stats.total_forks;
                    stats.aligned_forks += seed_stats.aligned_forks;
                    stats.total_length += seed_stats.total_length;
                    stats.aligned_length += seed_stats.aligned_length;
                }
            }
            log_guided_graph_storage("aa_after_seed_extension", &guided_graph, target_kmers.len());

            let gfa_graph = guided_graph.get_gfa_graph();
            crate::rss_probe::log("aa_after_get_gfa_graph");
            let mut graphs = postprocess_guided_gfa(gfa_graph, &self.base, min_len, &target_words);
            crate::rss_probe::log("aa_after_postprocess_guided_gfa");
            let mut target_results = graphs
                .drain(..)
                .map(|graph| GuidedAssemblyResult {
                    accession: acc.clone(),
                    graph,
                    seed_count,
                    stats: stats.clone(),
                })
                .collect::<Vec<_>>();
            set_aa_result_frames(self.allow_frameshifts, &mut target_results);
            results.extend(target_results);
        }

        results
    }

    /// Port of `CGuidedAssemblerAA::TranslateToAA` for already collected GFA
    /// results.
    pub(crate) fn translate_results_to_aa(&self, results: &mut [GuidedAssemblyResult]) {
        translate_results_to_aa_with_base(
            &self.base,
            &self.genetic_code,
            self.allow_frameshifts,
            results,
        );
    }
}

fn split_fasta_records_preserving_embedded_gt(body: &str) -> Vec<String> {
    let mut records = Vec::new();
    for part in body.split('>') {
        if records
            .last()
            .is_some_and(|record: &String| !record.ends_with('\n'))
        {
            records.last_mut().unwrap().push('>');
            records.last_mut().unwrap().push_str(part);
        } else {
            records.push(part.to_string());
        }
    }
    records
}

fn log_guided_graph_storage<K>(label: &str, graph: &GuidedGraph<K>, target_kmers: usize)
where
    K: Clone + Eq + std::hash::Hash,
{
    if !crate::rss_probe::enabled() {
        return;
    }
    crate::rss_probe::log(label);
    let stats = graph.storage_stats();
    crate::rss_probe::log_values(
        label,
        &[
            ("target_kmers", target_kmers),
            ("guided_segments_len", stats.segments_len),
            ("guided_segments_capacity", stats.segments_capacity),
            ("guided_bases_len", stats.bases_len),
            ("guided_bases_capacity", stats.bases_capacity),
            ("guided_left_connection_keys", stats.left_connection_keys),
            ("guided_right_connection_keys", stats.right_connection_keys),
            (
                "guided_left_connection_values",
                stats.left_connection_values,
            ),
            (
                "guided_right_connection_values",
                stats.right_connection_values,
            ),
            (
                "guided_left_connection_value_capacity",
                stats.left_connection_value_capacity,
            ),
            (
                "guided_right_connection_value_capacity",
                stats.right_connection_value_capacity,
            ),
            ("guided_left_anchors_len", stats.left_anchors_len),
            ("guided_left_anchors_capacity", stats.left_anchors_capacity),
            ("guided_right_anchors_len", stats.right_anchors_len),
            (
                "guided_right_anchors_capacity",
                stats.right_anchors_capacity,
            ),
            ("guided_not_aligned_len", stats.not_aligned_len),
            ("guided_not_aligned_capacity", stats.not_aligned_capacity),
            ("guided_not_aligned_values", stats.not_aligned_values),
            (
                "guided_not_aligned_value_capacity",
                stats.not_aligned_value_capacity,
            ),
            ("guided_last_segments_len", stats.last_segments_len),
            (
                "guided_last_segments_capacity",
                stats.last_segments_capacity,
            ),
            ("guided_last_chain_len", stats.last_chain_len),
            ("guided_last_chain_capacity", stats.last_chain_capacity),
            ("guided_estimated_bytes", stats.estimated_bytes),
        ],
    );
}

#[allow(dead_code)]
fn assemble_seed_na_with_base(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    match_score: i32,
    mismatch: i32,
) -> Option<GuidedSeedExtensionStats> {
    crate::dispatch_kmer_precision!(base.config.kmer_len, |N| {
        assemble_seed_na_with_base_compat_n::<N>(
            base,
            guided_graph,
            target_kmers,
            initial_node,
            first_matching_kmer,
            target,
            match_score,
            mismatch,
        )
        .or_else(|| {
            assemble_seed_na_with_base_runtime(
                base,
                guided_graph,
                target_kmers,
                initial_node,
                first_matching_kmer,
                target,
                match_score,
                mismatch,
            )
        })
    })
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_na_with_base_compat_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    match_score: i32,
    mismatch: i32,
) -> Option<GuidedSeedExtensionStats> {
    let mut compact_graph = guided_graph.try_clone_with_kmer_n::<N>()?;
    let mut compact_target_kmers = target_kmers_runtime_to_n::<N>(target_kmers);
    let stats = assemble_seed_na_with_base_n::<N>(
        base,
        &mut compact_graph,
        &mut compact_target_kmers,
        KmerN::from_runtime(&initial_node),
        first_matching_kmer,
        target,
        match_score,
        mismatch,
    )?;
    guided_graph.replace_from_kmer_n(compact_graph);
    replace_target_kmers_from_n(target_kmers, compact_target_kmers, base.config.kmer_len);
    Some(stats)
}

fn target_kmers_runtime_to_n<const N: usize>(
    target_kmers: &BTreeMap<Kmer, usize>,
) -> KmerNHashMap<N, usize> {
    let mut compact = kmer_n_hash_map_with_capacity(target_kmers.len());
    for (kmer, position) in target_kmers {
        compact.insert(KmerN::from_runtime(kmer), *position);
    }
    compact
}

fn replace_target_kmers_from_n<const N: usize>(
    target_kmers: &mut BTreeMap<Kmer, usize>,
    compact_target_kmers: KmerNHashMap<N, usize>,
    kmer_len: usize,
) {
    target_kmers.clear();
    for (kmer, position) in compact_target_kmers {
        target_kmers.insert(kmer.into_runtime(kmer_len), position);
    }
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_na_with_base_runtime(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    match_score: i32,
    mismatch: i32,
) -> Option<GuidedSeedExtensionStats> {
    if target.len() < base.config.kmer_len
        || first_matching_kmer + base.config.kmer_len > target.len()
    {
        return None;
    }
    if !base.check_seed(
        initial_node,
        first_matching_kmer,
        target.len() - first_matching_kmer - base.config.kmer_len,
    ) {
        return None;
    }

    let kmer_seq = initial_node.to_kmer_string(base.config.kmer_len);
    let plan = prepare_seed_extension_na(
        &kmer_seq,
        target,
        first_matching_kmer,
        base.config.kmer_len,
        match_score,
        mismatch,
    )?;
    guided_graph.start_new_assembly(
        &kmer_seq,
        plan.boundary.left_not_aligned as i32,
        plan.boundary.right_not_aligned as i32,
    );
    crate::rss_probe::log("na_seed_after_start_new_assembly");

    let mut stats = GuidedSeedExtensionStats::default();
    let delta = SMatrix::new_dna(match_score as i8, mismatch as i8).matrix;
    let needs_left_extension = plan.needs_left_extension();
    let needs_right_extension = plan.needs_right_extension();
    if needs_left_extension {
        let left_stats = extend_seed_na_side_with_remove(
            &base.graph,
            base.secondary_graph.as_ref(),
            &base.config,
            guided_graph,
            |erase_node| {
                target_kmers.remove(&erase_node);
            },
            initial_node.revcomp(base.config.kmer_len),
            plan.boundary.left_penalty,
            plan.boundary.left_not_aligned as i32,
            plan.left_target,
            plan.left_remaining_len,
            first_matching_kmer,
            target.len(),
            base.min_bases_per_fork,
            delta,
            true,
        );
        stats.assembled_len += left_stats.assembled_len;
        stats.collapsed_left += left_stats.collapsed_left;
        stats.interrupted |= left_stats.interrupted;
    }

    guided_graph.clean_branch();

    if needs_right_extension {
        let right_stats = extend_seed_na_side_with_remove(
            &base.graph,
            base.secondary_graph.as_ref(),
            &base.config,
            guided_graph,
            |erase_node| {
                target_kmers.remove(&erase_node);
            },
            initial_node,
            plan.boundary.right_penalty,
            plan.boundary.right_not_aligned as i32,
            plan.right_target,
            plan.right_left_len,
            first_matching_kmer,
            target.len(),
            base.min_bases_per_fork,
            delta,
            false,
        );
        stats.assembled_len += right_stats.assembled_len;
        stats.collapsed_right += right_stats.collapsed_right;
        stats.interrupted |= right_stats.interrupted;
    }

    guided_graph.remove_not_aligned_segments(0.25);
    Some(stats)
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_na_with_base_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    target_kmers: &mut KmerNHashMap<N, usize>,
    initial_node: KmerN<N>,
    first_matching_kmer: usize,
    target: &str,
    match_score: i32,
    mismatch: i32,
) -> Option<GuidedSeedExtensionStats> {
    if target.len() < base.config.kmer_len
        || first_matching_kmer + base.config.kmer_len > target.len()
    {
        return None;
    }
    if !base.check_seed_n(
        initial_node,
        first_matching_kmer,
        target.len() - first_matching_kmer - base.config.kmer_len,
    ) {
        return None;
    }

    let kmer_seq = initial_node.to_kmer_string(base.config.kmer_len);
    let plan = prepare_seed_extension_na(
        &kmer_seq,
        target,
        first_matching_kmer,
        base.config.kmer_len,
        match_score,
        mismatch,
    )?;
    guided_graph.start_new_assembly(
        &kmer_seq,
        plan.boundary.left_not_aligned as i32,
        plan.boundary.right_not_aligned as i32,
    );
    crate::rss_probe::log("na_seed_after_start_new_assembly");

    let mut stats = GuidedSeedExtensionStats::default();
    let delta = SMatrix::new_dna(match_score as i8, mismatch as i8).matrix;
    let needs_left_extension = plan.needs_left_extension();
    let needs_right_extension = plan.needs_right_extension();
    if needs_left_extension {
        crate::rss_probe::log("na_seed_before_left_extension");
        let left_initial = initial_node.revcomp(base.config.kmer_len);
        let left_stats = extend_seed_na_side_with_remove_n(
            &base.graph,
            base.secondary_graph.as_ref(),
            &base.config,
            guided_graph,
            |erase_node| {
                target_kmers.remove(&erase_node);
            },
            left_initial,
            plan.boundary.left_penalty,
            plan.boundary.left_not_aligned as i32,
            plan.left_target,
            plan.left_remaining_len,
            first_matching_kmer,
            target.len(),
            base.min_bases_per_fork,
            delta,
            true,
        );
        stats.assembled_len += left_stats.assembled_len;
        stats.collapsed_left += left_stats.collapsed_left;
        stats.interrupted |= left_stats.interrupted;
        crate::rss_probe::log("na_seed_after_left_extension");
    }

    crate::rss_probe::log("na_seed_before_clean_branch");
    guided_graph.clean_branch();
    crate::rss_probe::log("na_seed_after_clean_branch");

    if needs_right_extension {
        crate::rss_probe::log("na_seed_before_right_extension");
        let right_stats = extend_seed_na_side_with_remove_n(
            &base.graph,
            base.secondary_graph.as_ref(),
            &base.config,
            guided_graph,
            |erase_node| {
                target_kmers.remove(&erase_node);
            },
            initial_node,
            plan.boundary.right_penalty,
            plan.boundary.right_not_aligned as i32,
            plan.right_target,
            plan.right_left_len,
            first_matching_kmer,
            target.len(),
            base.min_bases_per_fork,
            delta,
            false,
        );
        stats.assembled_len += right_stats.assembled_len;
        stats.collapsed_right += right_stats.collapsed_right;
        stats.interrupted |= right_stats.interrupted;
        crate::rss_probe::log("na_seed_after_right_extension");
    }

    guided_graph.remove_not_aligned_segments(0.25);
    crate::rss_probe::log("na_seed_after_remove_not_aligned");
    Some(stats)
}

fn claim_next_target(
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
) -> Option<(String, String, usize)> {
    let mut targets = targets.lock().expect("target claim mutex poisoned");
    let acc = targets
        .iter()
        .find_map(|(acc, target)| (!target.claimed).then(|| acc.clone()))?;
    let target = targets
        .get_mut(&acc)
        .expect("target disappeared after claim selection");
    target.claimed = true;
    Some((acc, target.sequence.clone(), target.min_len))
}

fn store_target_words(
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
    acc: &str,
    words: &HashSet<u32>,
) {
    if let Some(target) = targets
        .lock()
        .expect("target metadata mutex poisoned")
        .get_mut(acc)
    {
        target.words = words.clone();
    }
}

fn assemble_targets_na_job_shared(
    base: &GuidedAssembler<'_>,
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
    thr: usize,
    seed_prec: i32,
    match_score: i32,
    mismatch: i32,
) -> Vec<GuidedAssemblyResult> {
    crate::dispatch_kmer_precision!(base.config.kmer_len, |N| {
        assemble_targets_na_job_shared_n::<N>(base, targets, thr, seed_prec, match_score, mismatch)
    })
}

fn assemble_targets_na_job_shared_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
    _thr: usize,
    seed_prec: i32,
    match_score: i32,
    mismatch: i32,
) -> Vec<GuidedAssemblyResult> {
    let mut results = Vec::new();
    while let Some((acc, target_seq, min_len)) = claim_next_target(targets) {
        if target_seq.len() < base.config.kmer_len {
            continue;
        }
        let mut target = GuidedTarget::new(target_seq.clone(), min_len);
        target.claimed = true;
        populate_na_target_words(&mut target, base.config.word_size);
        let discovery = find_target_kmers_na_n::<N>(
            &mut target,
            &base.graph,
            base.config.kmer_len,
            base.config.word_size,
            match_score,
            mismatch,
            seed_prec,
            base.config.kmer_complexity,
            base.config.fraction,
            Some(&base.kmer_hash),
        );
        let target_words = target.words.clone();
        store_target_words(targets, &acc, &target_words);

        let seed_count = discovery.target_kmers.len();
        let mut target_kmers = discovery.target_kmers;
        let mut guided_graph = GuidedGraph::<KmerN<N>>::new_for_key_with_secondary_kmer_len(
            base.config.kmer_len,
            base.config.secondary_kmer_len,
        );
        guided_graph.set_target(&acc);
        log_guided_graph_storage(
            "na_shared_after_seed_discovery",
            &guided_graph,
            target_kmers.len(),
        );
        let mut stats = GuidedSeedExtensionStats::default();

        while let Some((initial_node, first_matching_kmer)) =
            select_next_seed_na_n(&target_kmers, &base.graph, base.config.kmer_len)
        {
            target_kmers.remove(&initial_node);
            if let Some(seed_stats) = assemble_seed_na_with_base_n::<N>(
                base,
                &mut guided_graph,
                &mut target_kmers,
                initial_node,
                first_matching_kmer,
                &target_seq,
                match_score,
                mismatch,
            ) {
                stats.assembled_len += seed_stats.assembled_len;
                stats.collapsed_left += seed_stats.collapsed_left;
                stats.collapsed_right += seed_stats.collapsed_right;
                stats.interrupted |= seed_stats.interrupted;
            }
        }
        log_guided_graph_storage(
            "na_shared_after_seed_extension",
            &guided_graph,
            target_kmers.len(),
        );

        let gfa_graph = guided_graph.get_gfa_graph();
        crate::rss_probe::log("na_shared_after_get_gfa_graph");
        let graphs = postprocess_guided_gfa(gfa_graph, base, min_len, &target_words);
        crate::rss_probe::log("na_shared_after_postprocess_guided_gfa");
        for graph in graphs {
            results.push(GuidedAssemblyResult {
                accession: acc.clone(),
                graph,
                seed_count,
                stats: stats.clone(),
            });
        }
    }
    results
}

#[allow(dead_code)]
#[allow(clippy::too_many_arguments)]
fn assemble_seed_aa_with_base(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Option<GuidedSeedExtensionStats> {
    crate::dispatch_kmer_precision!(base.config.kmer_len, |N| {
        assemble_seed_aa_with_base_compat_n::<N>(
            base,
            guided_graph,
            target_kmers,
            initial_node,
            first_matching_kmer,
            target,
            genetic_code,
            allow_frameshifts,
            fs_open,
        )
        .or_else(|| {
            assemble_seed_aa_with_base_runtime(
                base,
                guided_graph,
                target_kmers,
                initial_node,
                first_matching_kmer,
                target,
                genetic_code,
                allow_frameshifts,
                fs_open,
            )
        })
    })
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_aa_with_base_compat_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Option<GuidedSeedExtensionStats> {
    let mut compact_graph = guided_graph.try_clone_with_kmer_n::<N>()?;
    let mut compact_target_kmers = target_kmers_runtime_to_n::<N>(target_kmers);
    let stats = assemble_seed_aa_with_base_n::<N>(
        base,
        &mut compact_graph,
        &mut compact_target_kmers,
        KmerN::from_runtime(&initial_node),
        first_matching_kmer,
        target,
        genetic_code,
        allow_frameshifts,
        fs_open,
    )?;
    guided_graph.replace_from_kmer_n(compact_graph);
    replace_target_kmers_from_n(target_kmers, compact_target_kmers, base.config.kmer_len);
    Some(stats)
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_aa_with_base_runtime(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    first_matching_kmer: usize,
    target: &str,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Option<GuidedSeedExtensionStats> {
    let kmer_aa_len = base.config.kmer_len / 3;
    if kmer_aa_len == 0 {
        return None;
    }
    if target.len() < kmer_aa_len || first_matching_kmer + kmer_aa_len > target.len() {
        return None;
    }
    if !base.check_seed(
        initial_node,
        3 * first_matching_kmer,
        3 * target.len() - 3 * first_matching_kmer - base.config.kmer_len,
    ) {
        return None;
    }

    let alts = first_matching_kmer == 0 && target.starts_with('M');
    let kmer_seq = initial_node.to_kmer_string(base.config.kmer_len);
    let kmer_prot = genetic_code.translate_kmer(&initial_node, base.config.kmer_len, alts);
    let blosum = SMatrix::new_blosum62();
    let plan = prepare_seed_extension_aa(
        &kmer_prot,
        target,
        first_matching_kmer,
        base.config.kmer_len,
        &blosum.matrix,
    )?;
    guided_graph.start_new_assembly(
        &kmer_seq,
        plan.boundary.left_not_aligned as i32,
        plan.boundary.right_not_aligned as i32,
    );

    let mut stats = GuidedSeedExtensionStats {
        total_length: base.config.kmer_len,
        aligned_length: base.config.kmer_len,
        ..GuidedSeedExtensionStats::default()
    };
    let needs_left_extension = plan.needs_left_extension();
    let needs_right_extension = plan.needs_right_extension();
    if needs_left_extension {
        let initial_left = initial_node.revcomp(base.config.kmer_len);
        let left_stats = if allow_frameshifts {
            extend_seed_fs_side_with_remove(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_left,
                plan.boundary.left_penalty,
                plan.boundary.left_not_aligned as i32,
                plan.left_target,
                plan.left_remaining_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                fs_open,
                false,
                true,
            )
        } else {
            extend_seed_aa_side_with_remove(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_left,
                plan.boundary.left_penalty,
                plan.boundary.left_not_aligned as i32,
                plan.left_target,
                plan.left_remaining_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                false,
                true,
            )
        };
        stats.assembled_len += left_stats.assembled_len;
        stats.total_length += left_stats.total_length;
        stats.aligned_length += left_stats.aligned_length;
        stats.total_forks += left_stats.total_forks;
        stats.aligned_forks += left_stats.aligned_forks;
        stats.interrupted |= left_stats.interrupted;
    }

    guided_graph.clean_branch();

    if needs_right_extension {
        let right_stats = if allow_frameshifts {
            extend_seed_fs_side_with_remove(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_node,
                plan.boundary.right_penalty,
                plan.boundary.right_not_aligned as i32,
                plan.right_target,
                plan.right_left_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                fs_open,
                true,
                false,
            )
        } else {
            extend_seed_aa_side_with_remove(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_node,
                plan.boundary.right_penalty,
                plan.boundary.right_not_aligned as i32,
                plan.right_target,
                plan.right_left_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                true,
                false,
            )
        };
        stats.assembled_len += right_stats.assembled_len;
        stats.total_length += right_stats.total_length;
        stats.aligned_length += right_stats.aligned_length;
        stats.total_forks += right_stats.total_forks;
        stats.aligned_forks += right_stats.aligned_forks;
        stats.interrupted |= right_stats.interrupted;
    }

    guided_graph.remove_not_aligned_segments(0.25);
    Some(stats)
}

#[allow(clippy::too_many_arguments)]
fn assemble_seed_aa_with_base_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    target_kmers: &mut KmerNHashMap<N, usize>,
    initial_node: KmerN<N>,
    first_matching_kmer: usize,
    target: &str,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Option<GuidedSeedExtensionStats> {
    let kmer_aa_len = base.config.kmer_len / 3;
    if kmer_aa_len == 0 {
        return None;
    }
    if target.len() < kmer_aa_len || first_matching_kmer + kmer_aa_len > target.len() {
        return None;
    }
    if !base.check_seed_n(
        initial_node,
        3 * first_matching_kmer,
        3 * target.len() - 3 * first_matching_kmer - base.config.kmer_len,
    ) {
        return None;
    }

    let alts = first_matching_kmer == 0 && target.starts_with('M');
    let kmer_seq = initial_node.to_kmer_string(base.config.kmer_len);
    let kmer_prot = genetic_code.translate_kmer_n(&initial_node, base.config.kmer_len, alts);
    let blosum = SMatrix::new_blosum62();
    let plan = prepare_seed_extension_aa(
        &kmer_prot,
        target,
        first_matching_kmer,
        base.config.kmer_len,
        &blosum.matrix,
    )?;
    guided_graph.start_new_assembly(
        &kmer_seq,
        plan.boundary.left_not_aligned as i32,
        plan.boundary.right_not_aligned as i32,
    );

    let mut stats = GuidedSeedExtensionStats {
        total_length: base.config.kmer_len,
        aligned_length: base.config.kmer_len,
        ..GuidedSeedExtensionStats::default()
    };
    let needs_left_extension = plan.needs_left_extension();
    let needs_right_extension = plan.needs_right_extension();
    if needs_left_extension {
        let initial_left = initial_node.revcomp(base.config.kmer_len);
        let left_stats = if allow_frameshifts {
            extend_seed_fs_side_with_remove_n(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_left,
                plan.boundary.left_penalty,
                plan.boundary.left_not_aligned as i32,
                plan.left_target,
                plan.left_remaining_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                fs_open,
                false,
                true,
            )
        } else {
            extend_seed_aa_side_with_remove_n(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_left,
                plan.boundary.left_penalty,
                plan.boundary.left_not_aligned as i32,
                plan.left_target,
                plan.left_remaining_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                false,
                true,
            )
        };
        stats.assembled_len += left_stats.assembled_len;
        stats.total_length += left_stats.total_length;
        stats.aligned_length += left_stats.aligned_length;
        stats.total_forks += left_stats.total_forks;
        stats.aligned_forks += left_stats.aligned_forks;
        stats.interrupted |= left_stats.interrupted;
    }

    guided_graph.clean_branch();

    if needs_right_extension {
        let right_stats = if allow_frameshifts {
            extend_seed_fs_side_with_remove_n(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_node,
                plan.boundary.right_penalty,
                plan.boundary.right_not_aligned as i32,
                plan.right_target,
                plan.right_left_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                fs_open,
                true,
                false,
            )
        } else {
            extend_seed_aa_side_with_remove_n(
                &base.graph,
                base.secondary_graph.as_ref(),
                &base.config,
                guided_graph,
                |erase_node| {
                    target_kmers.remove(&erase_node);
                },
                initial_node,
                plan.boundary.right_penalty,
                plan.boundary.right_not_aligned as i32,
                plan.right_target,
                plan.right_left_len,
                first_matching_kmer,
                target.len(),
                base.min_bases_per_fork,
                blosum.matrix,
                genetic_code.clone(),
                true,
                false,
            )
        };
        stats.assembled_len += right_stats.assembled_len;
        stats.total_length += right_stats.total_length;
        stats.aligned_length += right_stats.aligned_length;
        stats.total_forks += right_stats.total_forks;
        stats.aligned_forks += right_stats.aligned_forks;
        stats.interrupted |= right_stats.interrupted;
    }

    guided_graph.remove_not_aligned_segments(0.25);
    Some(stats)
}

fn assemble_targets_aa_job_shared(
    base: &GuidedAssembler<'_>,
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
    _thr: usize,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Vec<GuidedAssemblyResult> {
    crate::dispatch_kmer_precision!(base.config.kmer_len, |N| {
        assemble_targets_aa_job_shared_n::<N>(
            base,
            targets,
            genetic_code,
            allow_frameshifts,
            fs_open,
        )
    })
}

fn assemble_targets_aa_job_shared_n<const N: usize>(
    base: &GuidedAssembler<'_>,
    targets: &Mutex<BTreeMap<String, GuidedTarget>>,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    fs_open: i32,
) -> Vec<GuidedAssemblyResult> {
    let mut results = Vec::new();
    while let Some((acc, target_seq, min_len)) = claim_next_target(targets) {
        if target_seq.len() * 3 < base.config.kmer_len {
            continue;
        }
        let mut target = GuidedTarget::new(target_seq.clone(), min_len);
        target.claimed = true;
        populate_aa_target_words(&mut target, base.config.word_size, genetic_code);
        let blosum = SMatrix::new_blosum62();
        let discovery = find_target_kmers_aa_n::<N>(
            &mut target,
            &base.graph,
            base.config.kmer_len,
            base.config.word_size,
            base.config.kmer_complexity,
            base.config.fraction,
            genetic_code,
            &blosum.matrix,
            Some(&base.kmer_hash),
        );
        let target_words = target.words.clone();
        store_target_words(targets, &acc, &target_words);

        let seed_count = discovery.target_kmers.len();
        let target_len = discovery.target_len;
        let mut target_kmers = discovery.target_kmers;
        let mut guided_graph = GuidedGraph::<KmerN<N>>::new_for_key_with_secondary_kmer_len(
            base.config.kmer_len,
            base.config.secondary_kmer_len,
        );
        guided_graph.set_target(&acc);
        log_guided_graph_storage(
            "aa_shared_after_seed_discovery",
            &guided_graph,
            target_kmers.len(),
        );
        let mut stats = GuidedSeedExtensionStats::default();

        while let Some((initial_node, first_matching_kmer)) =
            select_next_seed_aa_n::<N>(&target_kmers, &base.graph, base.config.kmer_len, target_len)
        {
            target_kmers.remove(&initial_node);
            if let Some(seed_stats) = assemble_seed_aa_with_base_n::<N>(
                base,
                &mut guided_graph,
                &mut target_kmers,
                initial_node,
                first_matching_kmer,
                &target_seq,
                genetic_code,
                allow_frameshifts,
                fs_open,
            ) {
                stats.assembled_len += seed_stats.assembled_len;
                stats.collapsed_left += seed_stats.collapsed_left;
                stats.collapsed_right += seed_stats.collapsed_right;
                stats.interrupted |= seed_stats.interrupted;
                stats.total_forks += seed_stats.total_forks;
                stats.aligned_forks += seed_stats.aligned_forks;
                stats.total_length += seed_stats.total_length;
                stats.aligned_length += seed_stats.aligned_length;
            }
        }
        log_guided_graph_storage(
            "aa_shared_after_seed_extension",
            &guided_graph,
            target_kmers.len(),
        );

        let gfa_graph = guided_graph.get_gfa_graph();
        crate::rss_probe::log("aa_shared_after_get_gfa_graph");
        let mut graphs = postprocess_guided_gfa(gfa_graph, base, min_len, &target_words);
        crate::rss_probe::log("aa_shared_after_postprocess_guided_gfa");
        let mut target_results = graphs
            .drain(..)
            .map(|graph| GuidedAssemblyResult {
                accession: acc.clone(),
                graph,
                seed_count,
                stats: stats.clone(),
            })
            .collect::<Vec<_>>();
        set_aa_result_frames(allow_frameshifts, &mut target_results);
        results.extend(target_results);
    }
    results
}

fn translate_results_to_aa_with_base(
    base: &GuidedAssembler<'_>,
    genetic_code: &GeneticCode,
    allow_frameshifts: bool,
    results: &mut [GuidedAssemblyResult],
) {
    let bins = sorted_counter::get_bins(&base.graph);
    let graph = SortedDbGraph::new(&base.graph, &bins, base.config.graph_is_stranded, 0.0);
    set_aa_result_frames(allow_frameshifts, results);
    for result in results {
        result.graph.translate_to_aa(genetic_code, &graph);
    }
}

fn set_aa_result_frames(allow_frameshifts: bool, results: &mut [GuidedAssemblyResult]) {
    if allow_frameshifts {
        return;
    }
    for result in results {
        result.graph.set_frames_from_left_len_mod3();
    }
}

fn postprocess_guided_gfa(
    mut graph: GfaGraph,
    base: &GuidedAssembler<'_>,
    min_len: usize,
    target_words: &HashSet<u32>,
) -> Vec<GfaGraph> {
    if graph.is_empty() {
        return Vec::new();
    }
    graph.calculate_chain_length();
    graph.assign_group_number();
    graph.trim_groups(base.graph_uniformity, min_len);
    graph.merge_redundant_links();
    graph.assign_group_number();

    let primary_bins = sorted_counter::get_bins(&base.graph);
    let primary_graph = SortedDbGraph::new(
        &base.graph,
        &primary_bins,
        base.config.graph_is_stranded,
        base.graph_uniformity,
    );
    let secondary_storage = base.secondary_graph.as_ref().unwrap_or(&base.graph);
    let secondary_bins = sorted_counter::get_bins(secondary_storage);
    let secondary_graph = SortedDbGraph::new(
        secondary_storage,
        &secondary_bins,
        base.config.graph_is_stranded,
        base.graph_uniformity,
    );

    let mut groups = graph.split_groups_into();
    for group in &mut groups {
        if base.config.min_count == 1 {
            if group.remove_hair(&secondary_graph, base.config.fraction) {
                group.merge_forks();
            }
            group.remove_singl_read_snps(&secondary_graph);
        }
        if base.config.remove_homopolymer_indels {
            group.remove_homopolymer_indels(
                &secondary_graph,
                base.config.homopolymer_ratio,
                base.config.homopolymer_len.min(i32::MAX as usize) as i32,
            );
        }
        if base.config.no_reads && base.config.no_pairs {
            if group.collaps_free_ends() > 0 {
                group.merge_redundant_links();
            }
            if base.config.extend_ends {
                group.generate_kmers(&primary_graph);
                group.extend_to_first_fork(
                    &base.graph,
                    base.config.fraction,
                    base.config.min_count as usize,
                    base.config.graph_is_stranded,
                );
            }
            group.generate_kmers_and_scores(&secondary_graph);
        } else {
            group.generate_kmers_and_scores(&primary_graph);
        }
        group.score_graph(target_words, base.config.word_size);
    }
    groups
}

fn populate_na_target_words(target: &mut GuidedTarget, word_size: usize) {
    if word_size == 0 {
        return;
    }
    let Some(last_start) = target.sequence.len().checked_sub(word_size) else {
        return;
    };
    let tcopy = target.sequence.to_ascii_uppercase();
    for p in 0..=last_start {
        let seed = &tcopy[p..p + word_size];
        if seed.chars().any(|c| !"ACGT".contains(c)) {
            continue;
        }
        target.words.insert(encode_skesa_nt_word(seed));
    }
}

fn populate_aa_target_words(
    target: &mut GuidedTarget,
    word_size: usize,
    genetic_code: &GeneticCode,
) {
    let aa_word_len = word_size / 3;
    if aa_word_len == 0 {
        return;
    }
    let Some(last_start) = target.sequence.len().checked_sub(aa_word_len) else {
        return;
    };
    let tcopy = target.sequence.to_ascii_uppercase();
    let tstart = tcopy.starts_with('M');
    for p in 0..=last_start {
        let aa_seed = &tcopy[p..p + aa_word_len];
        if aa_seed.chars().any(|c| !"ARNDCQEGHILKMFPSTWYV".contains(c)) {
            continue;
        }
        for seed in protein_seed_codons(aa_seed, p == 0 && tstart, genetic_code) {
            target.words.insert(encode_skesa_nt_word(&seed));
        }
    }
}

fn protein_seed_codons(aa_seed: &str, use_starts: bool, genetic_code: &GeneticCode) -> Vec<String> {
    let mut chars = aa_seed.chars();
    let Some(first_aa) = chars.next() else {
        return Vec::new();
    };
    let mut seeds: Vec<String> = if use_starts {
        genetic_code.starts().to_vec()
    } else {
        genetic_code.codons_for(first_aa)
    };
    for aa in chars {
        let codons = genetic_code.codons_for(aa);
        let mut next = Vec::new();
        for seed in &seeds {
            for codon in &codons {
                let mut extended = seed.clone();
                extended.push_str(codon);
                next.push(extended);
            }
        }
        seeds = next;
    }
    seeds
}

fn encode_skesa_nt_word(seed: &str) -> u32 {
    seed.chars().fold(0, |word, c| {
        (word << 2)
            + match c {
                'A' => 0,
                'C' => 1,
                'T' => 2,
                'G' => 3,
                _ => 0,
            }
    })
}

fn reverse_complement_word(mut word: u32, word_size: usize) -> u32 {
    let mut rc = 0;
    for _ in 0..word_size {
        rc = (rc << 2) | ((word & 0b11) ^ 0b10);
        word >>= 2;
    }
    rc
}

fn graph_hash_word_for_node_n<const N: usize>(
    node: &KmerN<N>,
    kmer_len: usize,
    word_size: usize,
    bucket_count: usize,
) -> Option<usize> {
    if word_size == 0 || word_size > kmer_len || bucket_count == 0 {
        return None;
    }
    let mask = (1usize << (2 * word_size)) - 1;
    let word = (node.as_words()[0] as usize) & mask;
    Some(word % bucket_count)
}

fn count_kmer_matches_n<const N: usize>(a: &KmerN<N>, b: &KmerN<N>, kmer_len: usize) -> usize {
    (0..kmer_len)
        .filter(|&idx| a.nucleotide_at(idx) == b.nucleotide_at(idx))
        .count()
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
fn find_target_kmers_na(
    target: &mut GuidedTarget,
    graph: &KmerCount,
    kmer_len: usize,
    word_size: usize,
    match_score: i32,
    mismatch: i32,
    seed_prec: i32,
    kmer_complexity: usize,
    fraction: f64,
    graph_hash: Option<&GraphHashBuckets>,
) -> NaSeedDiscovery {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        find_target_kmers_na_n::<N>(
            target,
            graph,
            kmer_len,
            word_size,
            match_score,
            mismatch,
            seed_prec,
            kmer_complexity,
            fraction,
            graph_hash,
        )
        .into_runtime(kmer_len)
    })
}

#[allow(clippy::too_many_arguments)]
fn find_target_kmers_na_n<const N: usize>(
    target: &mut GuidedTarget,
    graph: &KmerCount,
    kmer_len: usize,
    word_size: usize,
    match_score: i32,
    mismatch: i32,
    seed_prec: i32,
    kmer_complexity: usize,
    fraction: f64,
    graph_hash: Option<&GraphHashBuckets>,
) -> NaSeedDiscoveryN<N> {
    let target_len = target.sequence.len();
    let Some(positions_len) = target_len.checked_sub(kmer_len - 1) else {
        return NaSeedDiscoveryN::default();
    };
    let mut kmers_for_pos: Vec<BTreeSet<KmerN<N>>> = vec![BTreeSet::new(); positions_len];
    let mut max_counts_for_pos = vec![0_u64; positions_len];
    let threshold = ((mismatch as f64 / (match_score + mismatch) as f64) * kmer_len as f64
        + seed_prec as f64)
        .min(kmer_len.saturating_sub(1) as f64);
    let graph_hash = graph_hash.filter(|hash| !hash.is_empty());
    let mut abundance_by_node: KmerNHashMap<N, u64> = KmerNHashMap::default();
    let graph_kmers = if graph_hash.is_none() {
        let graph_kmers = oriented_graph_kmers_n::<N>(graph, kmer_len);
        abundance_by_node.reserve(graph_kmers.len());
        for (node, count) in &graph_kmers {
            abundance_by_node.insert(*node, *count);
        }
        graph_kmers
    } else {
        Vec::new()
    };

    if let Some(hash) = graph_hash {
        if word_size == 0 || target_len <= word_size {
            return NaSeedDiscoveryN::default();
        }
        let tcopy = target.sequence.to_ascii_uppercase();
        for p in 0..target_len - word_size {
            let seed = &tcopy[p..p + word_size];
            if seed.chars().any(|c| !"ACGT".contains(c)) {
                continue;
            }
            let mut word = encode_skesa_nt_word(seed) as usize;
            let pos = [
                p as isize + word_size as isize - kmer_len as isize,
                p as isize + word_size as isize - kmer_len as isize,
                p as isize,
                p as isize,
            ];
            let mut templates: [Option<(usize, KmerN<N>)>; 4] = [None, None, None, None];
            if pos[0] >= 0 {
                let leftp = pos[0] as usize;
                if leftp + kmer_len <= target_len {
                    let tkmer = &tcopy[leftp..leftp + kmer_len];
                    if tkmer.chars().all(|c| "ACGT".contains(c)) {
                        let direct = KmerN::from_kmer_str(tkmer);
                        templates[0] = Some((leftp, direct));
                        templates[1] = Some((leftp, direct.revcomp(kmer_len)));
                    }
                }
            }
            if pos[2] >= 0 && (pos[2] as usize) + kmer_len <= target_len {
                let leftp = pos[2] as usize;
                let tkmer = &tcopy[leftp..leftp + kmer_len];
                if tkmer.chars().all(|c| "ACGT".contains(c)) {
                    let direct = KmerN::from_kmer_str(tkmer);
                    templates[2] = Some((leftp, direct));
                    templates[3] = Some((leftp, direct.revcomp(kmer_len)));
                }
            }
            if templates[0].is_none() && templates[2].is_none() {
                continue;
            }

            for wdir in 0..2 {
                let bucket = hash.bucket(word);
                if !bucket.is_empty() {
                    'bucket_hits: for entry in bucket {
                        let bucket_node = entry.node_n::<N>(graph, kmer_len);
                        let hit_count = (entry.count & 0xFFFF_FFFF) as u64;
                        let kdir = bucket_node.revcomp(kmer_len) < bucket_node;
                        let mut node = bucket_node;
                        if wdir > 0 {
                            node = node.revcomp(kmer_len);
                        }
                        let template_index = match (wdir, kdir) {
                            (0, false) => 0,
                            (0, true) => 1,
                            (_, false) => 3,
                            (_, true) => 2,
                        };
                        if let Some((leftp, template)) = &templates[template_index] {
                            let matches = count_kmer_matches_n(&node, template, kmer_len);
                            if (matches as f64) > threshold {
                                abundance_by_node.entry(node).or_insert(hit_count);
                                kmers_for_pos[*leftp].insert(node);
                                max_counts_for_pos[*leftp] =
                                    max_counts_for_pos[*leftp].max(hit_count);
                                if kmers_for_pos[*leftp].len() >= kmer_complexity {
                                    break 'bucket_hits;
                                }
                            }
                        }
                    }
                }
                if wdir == 0 {
                    word = reverse_complement_word(word as u32, word_size) as usize;
                }
            }
        }
    } else if word_size > 0 && target_len >= word_size {
        let last_seed_start = target_len - word_size;
        let tcopy = target.sequence.to_ascii_uppercase();
        for leftp in 0..positions_len {
            let window = &tcopy[leftp..leftp + kmer_len];
            if window.chars().any(|c| !"ACGT".contains(c)) {
                continue;
            }
            let prefix_gate = leftp < last_seed_start;
            let suffix_gate =
                leftp + kmer_len >= word_size && leftp + kmer_len - word_size < last_seed_start;
            if !prefix_gate && !suffix_gate {
                continue;
            }
            for (node, count) in &graph_kmers {
                let template = KmerN::<N>::from_kmer_str(window);
                let matches = count_kmer_matches_n(node, &template, kmer_len);
                if (matches as f64) > threshold {
                    kmers_for_pos[leftp].insert(*node);
                    max_counts_for_pos[leftp] = max_counts_for_pos[leftp].max(*count);
                    if kmers_for_pos[leftp].len() >= kmer_complexity {
                        break;
                    }
                }
            }
        }
    }

    let effective_complexity = kmer_complexity.max(1);
    let kcount: Vec<usize> = kmers_for_pos.iter().map(BTreeSet::len).collect();
    for (p, count) in kcount.iter().copied().enumerate() {
        if count >= effective_complexity {
            for base in p..p + kmer_len {
                if base < target.sequence.len() {
                    target.sequence.replace_range(base..base + 1, "N");
                }
            }
            let start = p.saturating_sub(kmer_len - 1);
            let end = (p + kmer_len).min(positions_len);
            for hits in kmers_for_pos.iter_mut().take(end).skip(start) {
                hits.clear();
            }
        }
    }
    let simplified_bases = target.sequence.chars().filter(|&c| c == 'N').count();

    for (p, kfp) in kmers_for_pos.iter_mut().enumerate() {
        let max_count = max_counts_for_pos[p] as f64;
        kfp.retain(|node| {
            let abundance = *abundance_by_node.get(node).unwrap_or(&0);
            abundance != 1 && (abundance as f64) >= fraction * max_count
        });
    }

    let mut positions: KmerNHashMap<N, Vec<usize>> =
        kmer_n_hash_map_with_capacity(kmers_for_pos.iter().map(BTreeSet::len).sum());
    for (p, kfp) in kmers_for_pos.iter().enumerate() {
        for node in kfp {
            positions.entry(*node).or_default().push(p);
        }
    }
    let mut periodic_points = BTreeSet::new();
    for pos in positions.values() {
        if pos.len() > 1 {
            periodic_points.extend(pos.iter().copied());
        }
    }

    let mut target_kmers =
        kmer_n_hash_map_with_capacity(kmers_for_pos.iter().map(BTreeSet::len).sum());
    for (p, kfp) in kmers_for_pos.iter().enumerate() {
        if periodic_points.contains(&p) {
            continue;
        }
        for node in kfp {
            target_kmers.entry(*node).or_insert(p);
        }
    }

    NaSeedDiscoveryN {
        target_kmers,
        periodic_points,
        simplified_bases,
    }
}

fn oriented_graph_kmers_n<const N: usize>(
    graph: &KmerCount,
    kmer_len: usize,
) -> Vec<(KmerN<N>, u64)> {
    let mut kmers = Vec::new();
    for index in 0..graph.size() {
        let (kmer, count) = graph.get_kmer_count_n::<N>(index);
        let abundance = count & 0xFFFF_FFFF;
        kmers.push((kmer, abundance));
        let rc = kmer.revcomp(kmer_len);
        if rc != kmer {
            kmers.push((rc, abundance));
        }
    }
    kmers
}

#[allow(dead_code)]
fn select_next_seed_na(
    target_kmers: &BTreeMap<Kmer, usize>,
    graph: &KmerCount,
    kmer_len: usize,
) -> Option<(Kmer, usize)> {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        select_next_seed_na_runtime_n::<N>(target_kmers, graph, kmer_len)
    })
}

#[allow(dead_code)]
fn select_next_seed_na_runtime_n<const N: usize>(
    target_kmers: &BTreeMap<Kmer, usize>,
    graph: &KmerCount,
    kmer_len: usize,
) -> Option<(Kmer, usize)> {
    let mut compact_target_kmers: KmerNHashMap<N, usize> =
        kmer_n_hash_map_with_capacity(target_kmers.len());
    for (node, pos) in target_kmers {
        compact_target_kmers.insert(KmerN::from_runtime(node), *pos);
    }
    select_next_seed_na_n::<N>(&compact_target_kmers, graph, kmer_len)
        .map(|(node, pos)| (node.into_runtime(kmer_len), pos))
}

fn select_next_seed_na_n<const N: usize>(
    target_kmers: &KmerNHashMap<N, usize>,
    graph: &KmerCount,
    kmer_len: usize,
) -> Option<(KmerN<N>, usize)> {
    target_kmers
        .iter()
        .min_by(|(node_a, pos_a), (node_b, pos_b)| {
            pos_a
                .cmp(pos_b)
                .then_with(|| {
                    graph_abundance_n(graph, node_b, kmer_len)
                        .cmp(&graph_abundance_n(graph, node_a, kmer_len))
                })
                .then_with(|| {
                    node_a
                        .to_kmer_string(kmer_len)
                        .cmp(&node_b.to_kmer_string(kmer_len))
                })
        })
        .map(|(node, pos)| (*node, *pos))
}

fn score_seed_boundary_na(
    kmer_seq: &str,
    target: &str,
    first_matching_kmer: usize,
    kmer_len: usize,
    match_score: i32,
    mismatch: i32,
) -> SeedBoundary {
    let kmer = kmer_seq.as_bytes();
    let target = target.as_bytes();

    let mut left_min_score = i32::MAX;
    let mut left_min_pos = 0usize;
    let mut score = 0;
    for p in 0..kmer_len {
        if kmer[p] == target[first_matching_kmer + p] {
            score += match_score;
        } else {
            score -= mismatch;
        }
        if score <= left_min_score {
            left_min_score = score;
            left_min_pos = p;
        }
    }

    let mut right_min_score = i32::MAX;
    let mut right_min_pos = 0usize;
    score = 0;
    for p in 0..kmer_len {
        if kmer[kmer_len - 1 - p] == target[first_matching_kmer + kmer_len - 1 - p] {
            score += match_score;
        } else {
            score -= mismatch;
        }
        if score <= right_min_score {
            right_min_score = score;
            right_min_pos = p;
        }
    }

    let mut boundary = SeedBoundary::default();
    if left_min_score <= 0 {
        boundary.left_not_aligned = left_min_pos + 1;
        boundary.left_penalty = -left_min_score;
    }
    if right_min_score <= 0 {
        boundary.right_not_aligned = right_min_pos + 1;
        boundary.right_penalty = -right_min_score;
    }
    boundary
}

fn prepare_seed_extension_na(
    kmer_seq: &str,
    target: &str,
    first_matching_kmer: usize,
    kmer_len: usize,
    match_score: i32,
    mismatch: i32,
) -> Option<SeedExtensionPlan> {
    let boundary = score_seed_boundary_na(
        kmer_seq,
        target,
        first_matching_kmer,
        kmer_len,
        match_score,
        mismatch,
    );
    if !boundary.accepted_for_kmer_len(kmer_len) {
        return None;
    }
    let left_target = if first_matching_kmer > 0 {
        reverse_complement(&target[..first_matching_kmer])
    } else {
        String::new()
    };
    let seed_right = first_matching_kmer + kmer_len;
    let right_target = if seed_right < target.len() {
        target[seed_right..].to_string()
    } else {
        String::new()
    };

    Some(SeedExtensionPlan {
        boundary,
        left_target,
        right_target,
        left_remaining_len: target.len().saturating_sub(first_matching_kmer + kmer_len),
        right_left_len: first_matching_kmer,
    })
}

fn kmer_key(kmer: &Kmer) -> NodeKey {
    NodeKey::from_kmer(kmer)
}

fn add_left_segment_with_compact_maps<const N: usize>(
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    chunk: crate::guided_path::PathChunk,
    anchors: &HashMap<Anchor<KmerN<N>>, i32>,
    not_aligned: &KmerNHashMap<N, i32>,
    hook: Option<(usize, i32)>,
) {
    guided_graph.add_left_segment(chunk, anchors, not_aligned, hook);
}

fn add_right_segment_with_compact_maps<const N: usize>(
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    chunk: crate::guided_path::PathChunk,
    anchors: &HashMap<Anchor<KmerN<N>>, i32>,
    not_aligned: &KmerNHashMap<N, i32>,
    hook: Option<(usize, i32)>,
) {
    guided_graph.add_right_segment(chunk, anchors, not_aligned, hook);
}

fn graph_contains_kmer(graph: &KmerCount, kmer: &Kmer, kmer_len: usize) -> bool {
    let rc = kmer.revcomp(kmer_len);
    let canonical = if *kmer < rc { *kmer } else { rc };
    graph.find(&canonical) < graph.size()
}

fn graph_abundance(graph: &KmerCount, kmer: &Kmer, kmer_len: usize) -> u64 {
    let rc = kmer.revcomp(kmer_len);
    let canonical = if *kmer < rc { *kmer } else { rc };
    let idx = graph.find(&canonical);
    if idx < graph.size() {
        graph.get_count(idx) & 0xFFFF_FFFF
    } else {
        0
    }
}

fn graph_abundance_n<const N: usize>(graph: &KmerCount, kmer: &KmerN<N>, kmer_len: usize) -> u64 {
    let rc = kmer.revcomp(kmer_len);
    let canonical = if *kmer < rc { *kmer } else { rc };
    let idx = graph.find_n(&canonical);
    if idx < graph.size() {
        graph.get_count(idx) & 0xFFFF_FFFF
    } else {
        0
    }
}

fn guided_kmer_successors<B>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    core: &GuidedPath<B, Kmer>,
) -> (Vec<Successor<Kmer>>, i32)
where
    B: GuidedBranch<Kmer>,
{
    let mut remaining_len =
        core.target_extension
            .len()
            .saturating_sub((core.get_max_pos() + 1).max(0) as usize) as isize
            - core.not_aligned() as isize;
    let mut target_len = core.target_extension.len() as isize + core.position_on_target as isize;
    if core.is_prot {
        remaining_len *= 3;
        target_len *= 3;
    }
    let target_len = target_len + config.kmer_len as isize;
    let back_step_len = target_len - (remaining_len + config.kmer_len as isize - 1);
    let margin = 100.max(config.kmer_len) as isize;
    let check_forward = !core.protect_ends || margin < remaining_len;
    let check_backward = !core.protect_ends || margin < back_step_len;
    let max_kmer = Kmer::from_chars(config.kmer_len, std::iter::repeat_n('G', config.kmer_len));

    let primary_candidates = get_reversible_node_successors_f(
        graph,
        core.last_step_node(),
        config.kmer_len,
        &max_kmer,
        config.fraction,
        config.min_count as usize,
        config.graph_is_stranded,
        check_forward,
        check_backward,
    );
    let mut fork_info = guided_successor_fork_info(
        graph,
        config.kmer_len,
        &max_kmer,
        config,
        &primary_candidates,
        check_backward,
    );
    let mut neighbors: Vec<Successor<Kmer>> = primary_candidates
        .into_iter()
        .map(|successor| Successor {
            node: successor.kmer,
            nt: BIN2NT[successor.nt as usize],
        })
        .collect();

    let need_secondary = neighbors.is_empty()
        || (neighbors.len() == 1
            && (config.min_count == 1 || config.secondary_kmer_threshold > 1)
            && graph_abundance(graph, &neighbors[0].node, config.kmer_len)
                <= config.secondary_kmer_threshold.max(0) as u64);
    if need_secondary {
        if let Some(secondary_graph) = secondary_graph {
            let secondary_kmer_len = secondary_graph.kmer_len();
            let assembled_len = core.assembled_seq().len();
            if secondary_kmer_len < config.kmer_len
                && core.not_aligned() < config.kmer_len as i32
                && assembled_len >= config.kmer_len
            {
                let long_kmer: String = core.assembled_seq()
                    [assembled_len.saturating_sub(config.kmer_len)..assembled_len]
                    .iter()
                    .map(|base| base.base.nt)
                    .collect();
                if long_kmer.len() == config.kmer_len {
                    let secondary_max = Kmer::from_chars(
                        secondary_kmer_len,
                        std::iter::repeat_n('G', secondary_kmer_len),
                    );
                    let secondary_nodes: Vec<Kmer> = long_kmer
                        .as_bytes()
                        .windows(secondary_kmer_len)
                        .map(Kmer::from_ascii_bytes)
                        .collect();
                    let mut good_extension = !secondary_nodes.is_empty()
                        && secondary_nodes.iter().all(|node| {
                            graph_contains_kmer(secondary_graph, node, secondary_kmer_len)
                        });
                    for i in 0..secondary_nodes.len().saturating_sub(1) {
                        if !good_extension {
                            break;
                        }
                        let rl = remaining_len + config.kmer_len as isize
                            - secondary_kmer_len as isize
                            + i as isize;
                        let bcl = target_len - (rl + secondary_kmer_len as isize - 1);
                        let check_frwd = !core.protect_ends || margin < rl;
                        let check_bckwd = !core.protect_ends || margin < bcl;
                        let nbrs = get_reversible_node_successors_f(
                            secondary_graph,
                            &secondary_nodes[i],
                            secondary_kmer_len,
                            &secondary_max,
                            config.fraction,
                            config.min_count as usize,
                            config.graph_is_stranded,
                            check_frwd,
                            check_bckwd,
                        );
                        good_extension = nbrs.iter().any(|nbr| nbr.kmer == secondary_nodes[i + 1]);
                    }

                    if good_extension {
                        let long_kmer_bytes = long_kmer.as_bytes();
                        let secondary_kmer = Kmer::from_ascii_bytes(
                            &long_kmer_bytes[long_kmer_bytes.len() - secondary_kmer_len..],
                        );
                        let rl = remaining_len;
                        let bcl = target_len - (rl + secondary_kmer_len as isize - 1);
                        let check_frwd = !core.protect_ends || margin < rl;
                        let check_bckwd = !core.protect_ends || margin < bcl;
                        let secondary_candidates = get_reversible_node_successors_f(
                            secondary_graph,
                            &secondary_kmer,
                            secondary_kmer_len,
                            &secondary_max,
                            config.fraction,
                            config.min_count as usize,
                            config.graph_is_stranded,
                            check_frwd,
                            check_bckwd,
                        );
                        let mut secondary_fork_info = guided_successor_fork_info(
                            secondary_graph,
                            secondary_kmer_len,
                            &secondary_max,
                            config,
                            &secondary_candidates,
                            check_bckwd,
                        );
                        let prefix = &long_kmer[1..];
                        let remapped: Vec<Successor<Kmer>> = secondary_candidates
                            .into_iter()
                            .map(|neighbor| {
                                let mut kmer_seq = prefix.to_string();
                                kmer_seq.push(BIN2NT[neighbor.nt as usize]);
                                let primary = Kmer::from_kmer_str(&kmer_seq);
                                Successor {
                                    node: primary,
                                    nt: BIN2NT[neighbor.nt as usize],
                                }
                            })
                            .collect();
                        if !remapped.is_empty() {
                            neighbors = remapped;
                            if secondary_fork_info & GUIDED_LEFT_FORK != 0 {
                                secondary_fork_info |= GUIDED_SECONDARY_KMER;
                            }
                            fork_info = secondary_fork_info;
                        }
                    }
                }
            }
        }
    }

    (neighbors, fork_info)
}

fn guided_kmer_successors_n<const N: usize, B>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    core: &GuidedPath<B, KmerN<N>>,
) -> (Vec<Successor<KmerN<N>>>, i32)
where
    B: GuidedBranch<KmerN<N>>,
{
    let mut remaining_len =
        core.target_extension
            .len()
            .saturating_sub((core.get_max_pos() + 1).max(0) as usize) as isize
            - core.not_aligned() as isize;
    let mut target_len = core.target_extension.len() as isize + core.position_on_target as isize;
    if core.is_prot {
        remaining_len *= 3;
        target_len *= 3;
    }
    let target_len = target_len + config.kmer_len as isize;
    let back_step_len = target_len - (remaining_len + config.kmer_len as isize - 1);
    let margin = 100.max(config.kmer_len) as isize;
    let check_forward = !core.protect_ends || margin < remaining_len;
    let check_backward = !core.protect_ends || margin < back_step_len;
    let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(config.kmer_len));

    let primary_candidates = get_reversible_node_successors_f_n(
        graph,
        core.last_step_node(),
        config.kmer_len,
        &max_kmer,
        config.fraction,
        config.min_count as usize,
        config.graph_is_stranded,
        check_forward,
        check_backward,
    );
    let mut fork_info = guided_successor_fork_info_n(
        graph,
        config.kmer_len,
        &max_kmer,
        config,
        &primary_candidates,
        check_backward,
    );
    let mut neighbors: Vec<Successor<KmerN<N>>> = primary_candidates
        .into_iter()
        .map(|successor| Successor {
            node: successor.kmer,
            nt: BIN2NT[successor.nt as usize],
        })
        .collect();

    let need_secondary = neighbors.is_empty()
        || (neighbors.len() == 1
            && (config.min_count == 1 || config.secondary_kmer_threshold > 1)
            && graph_abundance_n(graph, &neighbors[0].node, config.kmer_len)
                <= config.secondary_kmer_threshold.max(0) as u64);
    if need_secondary {
        if let Some(secondary_graph) = secondary_graph {
            let secondary_kmer_len = secondary_graph.kmer_len();
            let assembled_len = core.assembled_seq().len();
            if secondary_kmer_len < config.kmer_len
                && core.not_aligned() < config.kmer_len as i32
                && assembled_len >= config.kmer_len
            {
                let long_kmer: String = core.assembled_seq()
                    [assembled_len.saturating_sub(config.kmer_len)..assembled_len]
                    .iter()
                    .map(|base| base.base.nt)
                    .collect();
                if long_kmer.len() == config.kmer_len {
                    let secondary = crate::dispatch_kmer_precision!(secondary_kmer_len, |M| {
                        guided_secondary_successors_n::<N, M>(
                            secondary_graph,
                            config,
                            &long_kmer,
                            remaining_len,
                            target_len,
                            margin,
                            core.protect_ends,
                        )
                    });
                    if let Some((remapped, mut secondary_fork_info)) = secondary {
                        if !remapped.is_empty() {
                            neighbors = remapped;
                            if secondary_fork_info & GUIDED_LEFT_FORK != 0 {
                                secondary_fork_info |= GUIDED_SECONDARY_KMER;
                            }
                            fork_info = secondary_fork_info;
                        }
                    }
                }
            }
        }
    }

    (neighbors, fork_info)
}

fn graph_contains_kmer_n<const N: usize>(
    graph: &KmerCount,
    kmer: &KmerN<N>,
    kmer_len: usize,
) -> bool {
    let rc = kmer.revcomp(kmer_len);
    let canonical = if *kmer < rc { *kmer } else { rc };
    graph.find_n(&canonical) < graph.size()
}

fn guided_secondary_successors_n<const P: usize, const S: usize>(
    secondary_graph: &KmerCount,
    config: &GuidedAssemblerConfig,
    long_kmer: &str,
    remaining_len: isize,
    target_len: isize,
    margin: isize,
    protect_ends: bool,
) -> Option<(Vec<Successor<KmerN<P>>>, i32)> {
    let secondary_kmer_len = secondary_graph.kmer_len();
    let secondary_max = KmerN::<S>::from_kmer_str(&"G".repeat(secondary_kmer_len));
    let secondary_nodes: Vec<KmerN<S>> = long_kmer
        .as_bytes()
        .windows(secondary_kmer_len)
        .map(KmerN::<S>::from_ascii_bytes)
        .collect();
    let mut good_extension = !secondary_nodes.is_empty()
        && secondary_nodes
            .iter()
            .all(|node| graph_contains_kmer_n(secondary_graph, node, secondary_kmer_len));
    for i in 0..secondary_nodes.len().saturating_sub(1) {
        if !good_extension {
            break;
        }
        let rl =
            remaining_len + config.kmer_len as isize - secondary_kmer_len as isize + i as isize;
        let bcl = target_len - (rl + secondary_kmer_len as isize - 1);
        let check_frwd = !protect_ends || margin < rl;
        let check_bckwd = !protect_ends || margin < bcl;
        let nbrs = get_reversible_node_successors_f_n(
            secondary_graph,
            &secondary_nodes[i],
            secondary_kmer_len,
            &secondary_max,
            config.fraction,
            config.min_count as usize,
            config.graph_is_stranded,
            check_frwd,
            check_bckwd,
        );
        good_extension = nbrs.iter().any(|nbr| nbr.kmer == secondary_nodes[i + 1]);
    }

    if !good_extension {
        return None;
    }

    let long_kmer_bytes = long_kmer.as_bytes();
    let secondary_kmer = KmerN::<S>::from_ascii_bytes(
        &long_kmer_bytes[long_kmer_bytes.len() - secondary_kmer_len..],
    );
    let rl = remaining_len;
    let bcl = target_len - (rl + secondary_kmer_len as isize - 1);
    let check_frwd = !protect_ends || margin < rl;
    let check_bckwd = !protect_ends || margin < bcl;
    let secondary_candidates = get_reversible_node_successors_f_n(
        secondary_graph,
        &secondary_kmer,
        secondary_kmer_len,
        &secondary_max,
        config.fraction,
        config.min_count as usize,
        config.graph_is_stranded,
        check_frwd,
        check_bckwd,
    );
    let secondary_fork_info = guided_successor_fork_info_n(
        secondary_graph,
        secondary_kmer_len,
        &secondary_max,
        config,
        &secondary_candidates,
        check_bckwd,
    );
    let prefix = &long_kmer[1..];
    let remapped: Vec<Successor<KmerN<P>>> = secondary_candidates
        .into_iter()
        .map(|neighbor| {
            let mut kmer_seq = prefix.to_string();
            kmer_seq.push(BIN2NT[neighbor.nt as usize]);
            let primary = KmerN::<P>::from_kmer_str(&kmer_seq);
            Successor {
                node: primary,
                nt: BIN2NT[neighbor.nt as usize],
            }
        })
        .collect();
    Some((remapped, secondary_fork_info))
}

fn guided_successor_fork_info(
    graph: &KmerCount,
    kmer_len: usize,
    max_kmer: &Kmer,
    config: &GuidedAssemblerConfig,
    neighbors: &[SuccessorCandidate],
    check_backward: bool,
) -> i32 {
    let mut fork_info = GUIDED_NO_FORK;
    if neighbors.len() > 1
        && (config.min_count > 1 || graph_abundance(graph, &neighbors[1].kmer, kmer_len) > 1)
    {
        fork_info |= GUIDED_RIGHT_FORK;
    }
    for neighbor in neighbors {
        let step_back = get_filtered_node_successors_f(
            graph,
            &neighbor.kmer.revcomp(kmer_len),
            kmer_len,
            max_kmer,
            config.fraction,
            config.min_count as usize,
            config.graph_is_stranded,
            check_backward,
        );
        if step_back.len() > 1
            && (config.min_count > 1 || graph_abundance(graph, &step_back[1].kmer, kmer_len) > 1)
        {
            fork_info |= GUIDED_LEFT_FORK;
        }
    }
    fork_info
}

fn guided_successor_fork_info_n<const N: usize>(
    graph: &KmerCount,
    kmer_len: usize,
    max_kmer: &KmerN<N>,
    config: &GuidedAssemblerConfig,
    neighbors: &[SuccessorCandidateN<N>],
    check_backward: bool,
) -> i32 {
    let mut fork_info = GUIDED_NO_FORK;
    if neighbors.len() > 1
        && (config.min_count > 1 || graph_abundance_n(graph, &neighbors[1].kmer, kmer_len) > 1)
    {
        fork_info |= GUIDED_RIGHT_FORK;
    }
    for neighbor in neighbors {
        let step_back = get_filtered_node_successors_f_n(
            graph,
            &neighbor.kmer.revcomp(kmer_len),
            kmer_len,
            max_kmer,
            config.fraction,
            config.min_count as usize,
            config.graph_is_stranded,
            check_backward,
        );
        if step_back.len() > 1
            && (config.min_count > 1 || graph_abundance_n(graph, &step_back[1].kmer, kmer_len) > 1)
        {
            fork_info |= GUIDED_LEFT_FORK;
        }
    }
    fork_info
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
fn extend_seed_na_side(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    full_target_len: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    extend_left: bool,
) -> GuidedSeedExtensionStats {
    extend_seed_na_side_with_remove(
        graph,
        secondary_graph,
        config,
        guided_graph,
        |erase_node| {
            target_kmers.remove(&erase_node);
        },
        initial_node,
        initial_penalty,
        initial_not_aligned,
        target_extension,
        position_on_target,
        first_matching_kmer,
        full_target_len,
        min_bases_per_fork,
        delta,
        extend_left,
    )
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_na_side_with_remove<F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    mut remove_target_kmer: F,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    full_target_len: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(Kmer),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathNa::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        config.drop_off,
        anchor_frac,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor, i32> = HashMap::new();
    let mut not_aligned: HashMap<NodeKey, i32> = HashMap::new();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let mut dead_ends = BTreeSet::new();

    while extender
        .process_next_edge_with(|core| guided_kmer_successors(graph, secondary_graph, config, core))
    {
        if extender.core.path_end()
            || (extender.core.not_aligned() >= config.kmer_len as i32
                && dead_ends.contains(extender.core.last_step_node()))
        {
            if extender.core.not_aligned() >= config.kmer_len as i32 {
                let nkmer = extender.core.not_aligned() - config.kmer_len as i32 + 1;
                let start = extender.core.assembled_seq_length() - nkmer;
                for p in start.max(0)..extender.core.assembled_seq_length() {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        dead_ends.insert(node.node);
                    }
                }
            }
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            if extend_left {
                guided_graph.add_left_segment(chunk, &anchors, &not_aligned, None);
            } else {
                guided_graph.add_right_segment(chunk, &anchors, &not_aligned, None);
            }

            let mut check_len = extender.core.assembled_seq_length();
            check_len =
                check_len.min(check_len - extender.core.not_aligned() + config.kmer_len as i32 - 1);
            for p in extender.core.starting_shift()..check_len {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            not_aligned.clear();

            if extender.core.path_end() {
                extender.core.delete_not_aligned_forks(
                    extender.core.assembled_seq_length() - extender.core.not_aligned()
                        + config.kmer_len as i32,
                );
            } else {
                extender.core.delete_last_branch();
            }
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else {
            let last_node = *extender.core.last_step_node();
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            if extender.core.solid_kmer() {
                let target_pos = if extend_left {
                    first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
                } else {
                    first_matching_kmer as i32
                        + config.kmer_len as i32
                        + extender.core.get_max_pos()
                };
                let anchor = Anchor {
                    kmer_key: kmer_key(&last_node),
                    target_pos,
                };
                let hook = if extend_left {
                    guided_graph
                        .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                        .copied()
                } else {
                    guided_graph
                        .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                        .copied()
                };
                anchors.insert(anchor, chunk_len - 1);
                if let Some(hook) = hook {
                    let chunk = extender.core.get_last_segment();
                    total += chunk.seq.len();
                    if extend_left {
                        guided_graph.add_left_segment(chunk, &anchors, &not_aligned, Some(hook));
                    } else {
                        guided_graph.add_right_segment(chunk, &anchors, &not_aligned, Some(hook));
                    }
                    for p in extender.core.starting_shift()..extender.core.assembled_seq_length() {
                        if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                            let erase_node = if extend_left {
                                node.node.revcomp(config.kmer_len)
                            } else {
                                node.node
                            };
                            remove_target_kmer(erase_node);
                        }
                    }
                    anchors.clear();
                    not_aligned.clear();
                    extender.core.delete_last_branch();
                    if extend_left {
                        guided_graph
                            .rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                    } else {
                        guided_graph
                            .rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                    }
                }
            } else if chunk_len > config.kmer_len as i32 {
                let node_key = kmer_key(&last_node);
                not_aligned.insert(node_key.clone(), chunk_len - 1);
                let hook = if extend_left {
                    guided_graph.known_left_not_aligned(
                        node_key,
                        chunk_len,
                        extender.core.starting_shift(),
                        extender.core.assembled_seq(),
                    )
                } else {
                    guided_graph.known_right_not_aligned(
                        node_key,
                        chunk_len,
                        extender.core.starting_shift(),
                        extender.core.assembled_seq(),
                    )
                };
                if let Some(hook) = hook {
                    if extend_left {
                        stats.collapsed_left += 1;
                    } else {
                        stats.collapsed_right += 1;
                    }
                    let chunk = extender.core.get_last_segment();
                    total += chunk.seq.len();
                    if extend_left {
                        guided_graph.add_left_segment(chunk, &anchors, &not_aligned, Some(hook));
                    } else {
                        guided_graph.add_right_segment(chunk, &anchors, &not_aligned, Some(hook));
                    }
                    for p in extender.core.starting_shift()..extender.core.assembled_seq_length() {
                        if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                            let erase_node = if extend_left {
                                node.node.revcomp(config.kmer_len)
                            } else {
                                node.node
                            };
                            remove_target_kmer(erase_node);
                        }
                    }
                    anchors.clear();
                    not_aligned.clear();
                    extender.core.delete_last_branch();
                    if extend_left {
                        guided_graph
                            .rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                    } else {
                        guided_graph
                            .rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                    }
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * full_target_len
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_na_side_with_remove_n<const N: usize, F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    mut remove_target_kmer: F,
    initial_node: KmerN<N>,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    full_target_len: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(KmerN<N>),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathNa::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        config.drop_off,
        anchor_frac,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors_n(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor<KmerN<N>>, i32> = HashMap::new();
    let mut not_aligned: KmerNHashMap<N, i32> = KmerNHashMap::default();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let mut dead_ends = BTreeSet::new();

    while extender.process_next_edge_with(|core| {
        guided_kmer_successors_n(graph, secondary_graph, config, core)
    }) {
        if extender.core.path_end()
            || (extender.core.not_aligned() >= config.kmer_len as i32
                && dead_ends.contains(extender.core.last_step_node()))
        {
            if extender.core.not_aligned() >= config.kmer_len as i32 {
                let nkmer = extender.core.not_aligned() - config.kmer_len as i32 + 1;
                let start = extender.core.assembled_seq_length() - nkmer;
                for p in start.max(0)..extender.core.assembled_seq_length() {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        dead_ends.insert(node.node);
                    }
                }
            }
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            if extend_left {
                add_left_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            } else {
                add_right_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            }

            let mut check_len = extender.core.assembled_seq_length();
            check_len =
                check_len.min(check_len - extender.core.not_aligned() + config.kmer_len as i32 - 1);
            for p in extender.core.starting_shift()..check_len {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            not_aligned.clear();

            if extender.core.path_end() {
                extender.core.delete_not_aligned_forks(
                    extender.core.assembled_seq_length() - extender.core.not_aligned()
                        + config.kmer_len as i32,
                );
            } else {
                extender.core.delete_last_branch();
            }
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else {
            let last_node = *extender.core.last_step_node();
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            if extender.core.solid_kmer() {
                let target_pos = if extend_left {
                    first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
                } else {
                    first_matching_kmer as i32
                        + config.kmer_len as i32
                        + extender.core.get_max_pos()
                };
                let anchor = Anchor {
                    kmer_key: last_node,
                    target_pos,
                };
                let hook = if extend_left {
                    guided_graph
                        .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                        .copied()
                } else {
                    guided_graph
                        .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                        .copied()
                };
                anchors.insert(anchor, chunk_len - 1);
                if let Some(hook) = hook {
                    let chunk = extender.core.get_last_segment();
                    total += chunk.seq.len();
                    if extend_left {
                        add_left_segment_with_compact_maps(
                            guided_graph,
                            chunk,
                            &anchors,
                            &not_aligned,
                            Some(hook),
                        );
                    } else {
                        add_right_segment_with_compact_maps(
                            guided_graph,
                            chunk,
                            &anchors,
                            &not_aligned,
                            Some(hook),
                        );
                    }
                    for p in extender.core.starting_shift()..extender.core.assembled_seq_length() {
                        if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                            let erase_node = if extend_left {
                                node.node.revcomp(config.kmer_len)
                            } else {
                                node.node
                            };
                            remove_target_kmer(erase_node);
                        }
                    }
                    anchors.clear();
                    not_aligned.clear();
                    extender.core.delete_last_branch();
                    if extend_left {
                        guided_graph
                            .rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                    } else {
                        guided_graph
                            .rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                    }
                }
            } else if chunk_len > config.kmer_len as i32 {
                not_aligned.insert(last_node, chunk_len - 1);
                let hook = if extend_left {
                    guided_graph.known_left_not_aligned(
                        last_node,
                        chunk_len,
                        extender.core.starting_shift(),
                        extender.core.assembled_seq(),
                    )
                } else {
                    guided_graph.known_right_not_aligned(
                        last_node,
                        chunk_len,
                        extender.core.starting_shift(),
                        extender.core.assembled_seq(),
                    )
                };
                if let Some(hook) = hook {
                    if extend_left {
                        stats.collapsed_left += 1;
                    } else {
                        stats.collapsed_right += 1;
                    }
                    let chunk = extender.core.get_last_segment();
                    total += chunk.seq.len();
                    if extend_left {
                        add_left_segment_with_compact_maps(
                            guided_graph,
                            chunk,
                            &anchors,
                            &not_aligned,
                            Some(hook),
                        );
                    } else {
                        add_right_segment_with_compact_maps(
                            guided_graph,
                            chunk,
                            &anchors,
                            &not_aligned,
                            Some(hook),
                        );
                    }
                    for p in extender.core.starting_shift()..extender.core.assembled_seq_length() {
                        if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                            let erase_node = if extend_left {
                                node.node.revcomp(config.kmer_len)
                            } else {
                                node.node
                            };
                            remove_target_kmer(erase_node);
                        }
                    }
                    anchors.clear();
                    not_aligned.clear();
                    extender.core.delete_last_branch();
                    if extend_left {
                        guided_graph
                            .rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                    } else {
                        guided_graph
                            .rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                    }
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * full_target_len
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
fn extend_seed_aa_side(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats {
    extend_seed_aa_side_with_remove(
        graph,
        secondary_graph,
        config,
        guided_graph,
        |erase_node| {
            target_kmers.remove(&erase_node);
        },
        initial_node,
        initial_penalty,
        initial_not_aligned,
        target_extension,
        position_on_target,
        first_matching_kmer,
        target_len_aa,
        min_bases_per_fork,
        delta,
        genetic_code,
        forward,
        extend_left,
    )
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_aa_side_with_remove<F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    mut remove_target_kmer: F,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(Kmer),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathAa::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        config.drop_off,
        anchor_frac,
        genetic_code,
        forward,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor, i32> = HashMap::new();
    let not_aligned: HashMap<NodeKey, i32> = HashMap::new();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let kmer_aa_len = config.kmer_len / 3;

    while extender
        .process_next_edge_with(|core| guided_kmer_successors(graph, secondary_graph, config, core))
    {
        if extender.core.path_end() {
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            stats.total_length += chunk.seq.len();
            let aligned = chunk.seq.len() as i32 - extender.core.not_aligned();
            if aligned > 0 {
                stats.aligned_length += aligned as usize;
            }
            if extend_left {
                guided_graph.add_left_segment(chunk, &anchors, &not_aligned, None);
            } else {
                guided_graph.add_right_segment(chunk, &anchors, &not_aligned, None);
            }
            for p in extender.core.starting_shift()
                ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
            {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            extender.core.delete_not_aligned_forks(
                extender.core.assembled_seq_length() - extender.core.not_aligned()
                    + config.kmer_len as i32,
            );
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else if extender.core.not_aligned() % 3 == 0 && extender.core.solid_kmer() {
            let last_node = *extender.core.last_step_node();
            let target_pos = if extend_left {
                first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
            } else {
                first_matching_kmer as i32 + kmer_aa_len as i32 + extender.core.get_max_pos()
            };
            let anchor = Anchor {
                kmer_key: kmer_key(&last_node),
                target_pos,
            };
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            anchors.insert(anchor.clone(), chunk_len - 1);
            let hook = if extend_left {
                guided_graph
                    .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            } else {
                guided_graph
                    .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            };
            if let Some(hook) = hook {
                let chunk = extender.core.get_last_segment();
                total += chunk.seq.len();
                stats.total_length += chunk.seq.len();
                stats.aligned_length += chunk.seq.len();
                if extend_left {
                    guided_graph.add_left_segment(chunk, &anchors, &not_aligned, Some(hook));
                } else {
                    guided_graph.add_right_segment(chunk, &anchors, &not_aligned, Some(hook));
                }
                for p in extender.core.starting_shift()
                    ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
                {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        let erase_node = if extend_left {
                            node.node.revcomp(config.kmer_len)
                        } else {
                            node.node
                        };
                        remove_target_kmer(erase_node);
                    }
                }
                anchors.clear();
                extender.core.delete_last_branch();
                if extend_left {
                    guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                } else {
                    guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * target_len_aa * 3
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats.total_forks = extender.core.fork_count();
    stats.aligned_forks = extender.core.aligned_fork_count();
    stats
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_aa_side_with_remove_n<const N: usize, F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    mut remove_target_kmer: F,
    initial_node: KmerN<N>,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(KmerN<N>),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathAa::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        config.drop_off,
        anchor_frac,
        genetic_code,
        forward,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors_n(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor<KmerN<N>>, i32> = HashMap::new();
    let not_aligned: KmerNHashMap<N, i32> = KmerNHashMap::default();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let kmer_aa_len = config.kmer_len / 3;

    while extender.process_next_edge_with(|core| {
        guided_kmer_successors_n(graph, secondary_graph, config, core)
    }) {
        if extender.core.path_end() {
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            stats.total_length += chunk.seq.len();
            let aligned = chunk.seq.len() as i32 - extender.core.not_aligned();
            if aligned > 0 {
                stats.aligned_length += aligned as usize;
            }
            if extend_left {
                add_left_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            } else {
                add_right_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            }
            for p in extender.core.starting_shift()
                ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
            {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            extender.core.delete_not_aligned_forks(
                extender.core.assembled_seq_length() - extender.core.not_aligned()
                    + config.kmer_len as i32,
            );
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else if extender.core.not_aligned() % 3 == 0 && extender.core.solid_kmer() {
            let last_node = *extender.core.last_step_node();
            let target_pos = if extend_left {
                first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
            } else {
                first_matching_kmer as i32 + kmer_aa_len as i32 + extender.core.get_max_pos()
            };
            let anchor = Anchor {
                kmer_key: last_node,
                target_pos,
            };
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            let hook = if extend_left {
                guided_graph
                    .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            } else {
                guided_graph
                    .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            };
            anchors.insert(anchor, chunk_len - 1);
            if let Some(hook) = hook {
                let chunk = extender.core.get_last_segment();
                total += chunk.seq.len();
                stats.total_length += chunk.seq.len();
                stats.aligned_length += chunk.seq.len();
                if extend_left {
                    add_left_segment_with_compact_maps(
                        guided_graph,
                        chunk,
                        &anchors,
                        &not_aligned,
                        Some(hook),
                    );
                } else {
                    add_right_segment_with_compact_maps(
                        guided_graph,
                        chunk,
                        &anchors,
                        &not_aligned,
                        Some(hook),
                    );
                }
                for p in extender.core.starting_shift()
                    ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
                {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        let erase_node = if extend_left {
                            node.node.revcomp(config.kmer_len)
                        } else {
                            node.node
                        };
                        remove_target_kmer(erase_node);
                    }
                }
                anchors.clear();
                extender.core.delete_last_branch();
                if extend_left {
                    guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                } else {
                    guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * target_len_aa * 3
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats.total_forks = extender.core.fork_count();
    stats.aligned_forks = extender.core.aligned_fork_count();
    stats
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
fn extend_seed_fs_side(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    target_kmers: &mut BTreeMap<Kmer, usize>,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    fs_open: i32,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats {
    extend_seed_fs_side_with_remove(
        graph,
        secondary_graph,
        config,
        guided_graph,
        |erase_node| {
            target_kmers.remove(&erase_node);
        },
        initial_node,
        initial_penalty,
        initial_not_aligned,
        target_extension,
        position_on_target,
        first_matching_kmer,
        target_len_aa,
        min_bases_per_fork,
        delta,
        genetic_code,
        fs_open,
        forward,
        extend_left,
    )
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_fs_side_with_remove<F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph,
    mut remove_target_kmer: F,
    initial_node: Kmer,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    fs_open: i32,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(Kmer),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathFs::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        fs_open,
        config.drop_off,
        anchor_frac,
        genetic_code,
        forward,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor, i32> = HashMap::new();
    let not_aligned: HashMap<NodeKey, i32> = HashMap::new();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let kmer_aa_len = config.kmer_len / 3;

    while extender
        .process_next_edge_with(|core| guided_kmer_successors(graph, secondary_graph, config, core))
    {
        if extender.core.path_end() {
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            stats.total_length += chunk.seq.len();
            let aligned = chunk.seq.len() as i32 - extender.core.not_aligned();
            if aligned > 0 {
                stats.aligned_length += aligned as usize;
            }
            if extend_left {
                guided_graph.add_left_segment(chunk, &anchors, &not_aligned, None);
            } else {
                guided_graph.add_right_segment(chunk, &anchors, &not_aligned, None);
            }
            for p in extender.core.starting_shift()
                ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
            {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            extender.core.delete_not_aligned_forks(
                extender.core.assembled_seq_length() - extender.core.not_aligned()
                    + config.kmer_len as i32,
            );
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else if extender.core.not_aligned() % 3 == 0 && extender.core.solid_kmer() {
            let last_node = *extender.core.last_step_node();
            let target_pos = if extend_left {
                first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
            } else {
                first_matching_kmer as i32 + kmer_aa_len as i32 + extender.core.get_max_pos()
            };
            let anchor = Anchor {
                kmer_key: kmer_key(&last_node),
                target_pos,
            };
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            anchors.insert(anchor.clone(), chunk_len - 1);
            let hook = if extend_left {
                guided_graph
                    .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            } else {
                guided_graph
                    .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            };
            if let Some(hook) = hook {
                let chunk = extender.core.get_last_segment();
                total += chunk.seq.len();
                stats.total_length += chunk.seq.len();
                stats.aligned_length += chunk.seq.len();
                if extend_left {
                    guided_graph.add_left_segment(chunk, &anchors, &not_aligned, Some(hook));
                } else {
                    guided_graph.add_right_segment(chunk, &anchors, &not_aligned, Some(hook));
                }
                for p in extender.core.starting_shift()
                    ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
                {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        let erase_node = if extend_left {
                            node.node.revcomp(config.kmer_len)
                        } else {
                            node.node
                        };
                        remove_target_kmer(erase_node);
                    }
                }
                anchors.clear();
                extender.core.delete_last_branch();
                if extend_left {
                    guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                } else {
                    guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * target_len_aa * 3
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats.total_forks = extender.core.fork_count();
    stats.aligned_forks = extender.core.aligned_fork_count();
    stats
}

#[allow(clippy::too_many_arguments)]
fn extend_seed_fs_side_with_remove_n<const N: usize, F>(
    graph: &KmerCount,
    secondary_graph: Option<&KmerCount>,
    config: &GuidedAssemblerConfig,
    guided_graph: &mut GuidedGraph<KmerN<N>>,
    mut remove_target_kmer: F,
    initial_node: KmerN<N>,
    initial_penalty: i32,
    initial_not_aligned: i32,
    target_extension: String,
    position_on_target: usize,
    first_matching_kmer: usize,
    target_len_aa: usize,
    min_bases_per_fork: f64,
    delta: [[i8; 256]; 256],
    genetic_code: GeneticCode,
    fs_open: i32,
    forward: bool,
    extend_left: bool,
) -> GuidedSeedExtensionStats
where
    F: FnMut(KmerN<N>),
{
    let anchor_frac = 0.25;
    let mut extender = GuidedPathFs::new_with_successors(
        initial_node,
        initial_penalty,
        initial_not_aligned,
        config.protect_ends,
        target_extension,
        position_on_target as i32,
        delta,
        config.gap_open,
        config.gap_extend,
        fs_open,
        config.drop_off,
        anchor_frac,
        genetic_code,
        forward,
        config.secondary_kmer_threshold,
        initial_node.to_kmer_string(config.kmer_len),
        config.kmer_len,
        |core| guided_kmer_successors_n(graph, secondary_graph, config, core),
    );

    let mut stats = GuidedSeedExtensionStats::default();
    let mut anchors: HashMap<Anchor<KmerN<N>>, i32> = HashMap::new();
    let not_aligned: KmerNHashMap<N, i32> = KmerNHashMap::default();
    let mut total = 0usize;
    let mut forks = std::collections::VecDeque::from(vec![0_i32; config.buf_length + 1]);
    let kmer_aa_len = config.kmer_len / 3;

    while extender.process_next_edge_with(|core| {
        guided_kmer_successors_n(graph, secondary_graph, config, core)
    }) {
        if extender.core.path_end() {
            let chunk = extender.core.get_last_segment();
            total += chunk.seq.len();
            stats.total_length += chunk.seq.len();
            let aligned = chunk.seq.len() as i32 - extender.core.not_aligned();
            if aligned > 0 {
                stats.aligned_length += aligned as usize;
            }
            if extend_left {
                add_left_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            } else {
                add_right_segment_with_compact_maps(
                    guided_graph,
                    chunk,
                    &anchors,
                    &not_aligned,
                    None,
                );
            }
            for p in extender.core.starting_shift()
                ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
            {
                if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                    let erase_node = if extend_left {
                        node.node.revcomp(config.kmer_len)
                    } else {
                        node.node
                    };
                    remove_target_kmer(erase_node);
                }
            }
            anchors.clear();
            extender.core.delete_not_aligned_forks(
                extender.core.assembled_seq_length() - extender.core.not_aligned()
                    + config.kmer_len as i32,
            );
            if extend_left {
                guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
            } else {
                guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
            }
        } else if extender.core.not_aligned() % 3 == 0 && extender.core.solid_kmer() {
            let last_node = *extender.core.last_step_node();
            let target_pos = if extend_left {
                first_matching_kmer as i32 - 1 - extender.core.get_max_pos()
            } else {
                first_matching_kmer as i32 + kmer_aa_len as i32 + extender.core.get_max_pos()
            };
            let anchor = Anchor {
                kmer_key: last_node,
                target_pos,
            };
            let chunk_len = extender.core.assembled_seq_length() - extender.core.starting_shift();
            let hook = if extend_left {
                guided_graph
                    .known_left_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            } else {
                guided_graph
                    .known_right_anchor(anchor.kmer_key, anchor.target_pos)
                    .copied()
            };
            anchors.insert(anchor, chunk_len - 1);
            if let Some(hook) = hook {
                let chunk = extender.core.get_last_segment();
                total += chunk.seq.len();
                stats.total_length += chunk.seq.len();
                stats.aligned_length += chunk.seq.len();
                if extend_left {
                    add_left_segment_with_compact_maps(
                        guided_graph,
                        chunk,
                        &anchors,
                        &not_aligned,
                        Some(hook),
                    );
                } else {
                    add_right_segment_with_compact_maps(
                        guided_graph,
                        chunk,
                        &anchors,
                        &not_aligned,
                        Some(hook),
                    );
                }
                for p in extender.core.starting_shift()
                    ..(extender.core.assembled_seq_length() - extender.core.not_aligned())
                {
                    if let Some(node) = extender.core.assembled_seq().get(p as usize) {
                        let erase_node = if extend_left {
                            node.node.revcomp(config.kmer_len)
                        } else {
                            node.node
                        };
                        remove_target_kmer(erase_node);
                    }
                }
                anchors.clear();
                extender.core.delete_last_branch();
                if extend_left {
                    guided_graph.rewind_left_branch(extender.core.starting_shift(), anchor_frac);
                } else {
                    guided_graph.rewind_right_branch(extender.core.starting_shift(), anchor_frac);
                }
            }
        }

        forks.pop_front();
        forks.push_back(extender.core.fork_count());
        let fork_delta = forks.back().copied().unwrap_or(0) - forks.front().copied().unwrap_or(0);
        if total > 10 * target_len_aa * 3
            || (total > 0 && min_bases_per_fork * f64::from(fork_delta) > config.buf_length as f64)
        {
            stats.interrupted = true;
            break;
        }
    }

    stats.assembled_len = total;
    stats.total_forks = extender.core.fork_count();
    stats.aligned_forks = extender.core.aligned_fork_count();
    stats
}

fn score_protein_pair(a: &str, b: &str, delta: &[[i8; 256]; 256]) -> i32 {
    a.bytes()
        .zip(b.bytes())
        .map(|(aa, bb)| delta[aa as usize][bb as usize] as i32)
        .sum()
}

fn score_seed_boundary_aa(
    kmer_prot: &str,
    target: &str,
    first_matching_kmer: usize,
    kmer_len: usize,
    delta: &[[i8; 256]; 256],
) -> SeedBoundary {
    let kmer = kmer_prot.as_bytes();
    let target = target.as_bytes();
    let kmer_aa_len = kmer_len / 3;

    let mut left_min_score = i32::MAX;
    let mut left_min_pos = 0usize;
    let mut score = 0;
    for p in 0..kmer_aa_len {
        score += delta[kmer[p] as usize][target[first_matching_kmer + p] as usize] as i32;
        if score <= left_min_score {
            left_min_score = score;
            left_min_pos = p;
        }
    }

    let mut right_min_score = i32::MAX;
    let mut right_min_pos = 0usize;
    score = 0;
    for p in 0..kmer_aa_len {
        score += delta[kmer[kmer_aa_len - 1 - p] as usize]
            [target[first_matching_kmer + kmer_aa_len - 1 - p] as usize] as i32;
        if score <= right_min_score {
            right_min_score = score;
            right_min_pos = p;
        }
    }

    let mut boundary = SeedBoundary::default();
    if left_min_score <= 0 {
        boundary.left_not_aligned = 3 * (left_min_pos + 1);
        boundary.left_penalty = -left_min_score;
    }
    if right_min_score <= 0 {
        boundary.right_not_aligned = 3 * (right_min_pos + 1);
        boundary.right_penalty = -right_min_score;
    }
    boundary
}

fn prepare_seed_extension_aa(
    kmer_prot: &str,
    target: &str,
    first_matching_kmer: usize,
    kmer_len: usize,
    delta: &[[i8; 256]; 256],
) -> Option<SeedExtensionPlan> {
    let boundary = score_seed_boundary_aa(kmer_prot, target, first_matching_kmer, kmer_len, delta);
    if !boundary.accepted_for_kmer_len(kmer_len) {
        return None;
    }
    let kmer_aa_len = kmer_len / 3;
    let left_target = if first_matching_kmer > 0 {
        target[..first_matching_kmer].chars().rev().collect()
    } else {
        String::new()
    };
    let seed_right = first_matching_kmer + kmer_aa_len;
    let right_target = if seed_right < target.len() {
        target[seed_right..].to_string()
    } else {
        String::new()
    };

    Some(SeedExtensionPlan {
        boundary,
        left_target,
        right_target,
        left_remaining_len: target
            .len()
            .saturating_sub(first_matching_kmer + kmer_aa_len),
        right_left_len: first_matching_kmer,
    })
}

#[allow(clippy::too_many_arguments)]
#[allow(dead_code)]
fn find_target_kmers_aa(
    target: &mut GuidedTarget,
    graph: &KmerCount,
    kmer_len: usize,
    word_size: usize,
    kmer_complexity: usize,
    fraction: f64,
    genetic_code: &GeneticCode,
    delta: &[[i8; 256]; 256],
    graph_hash: Option<&GraphHashBuckets>,
) -> AaSeedDiscovery {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        find_target_kmers_aa_n::<N>(
            target,
            graph,
            kmer_len,
            word_size,
            kmer_complexity,
            fraction,
            genetic_code,
            delta,
            graph_hash,
        )
        .into_runtime(kmer_len)
    })
}

#[allow(clippy::too_many_arguments)]
fn find_target_kmers_aa_n<const N: usize>(
    target: &mut GuidedTarget,
    graph: &KmerCount,
    kmer_len: usize,
    word_size: usize,
    kmer_complexity: usize,
    fraction: f64,
    genetic_code: &GeneticCode,
    delta: &[[i8; 256]; 256],
    graph_hash: Option<&GraphHashBuckets>,
) -> AaSeedDiscoveryN<N> {
    let target_len = target.sequence.len();
    let kmer_aa_len = kmer_len / 3;
    let word_aa_len = word_size / 3;
    if kmer_aa_len == 0 || word_aa_len == 0 {
        return AaSeedDiscoveryN::default();
    }
    let Some(positions_len) = target_len.checked_sub(kmer_aa_len - 1) else {
        return AaSeedDiscoveryN::default();
    };
    let Some(last_seed_start) = target_len.checked_sub(word_aa_len) else {
        return AaSeedDiscoveryN::default();
    };

    let tcopy = target.sequence.to_ascii_uppercase();
    let tstart = tcopy.starts_with('M');
    let mut kmers_for_pos: Vec<BTreeSet<KmerN<N>>> = vec![BTreeSet::new(); positions_len];
    let mut max_counts_for_pos = vec![0_u64; positions_len];
    let graph_hash = graph_hash.filter(|hash| !hash.is_empty());
    let mut abundance_by_node: KmerNHashMap<N, u64> = KmerNHashMap::default();
    let graph_kmers = if graph_hash.is_none() {
        let graph_kmers = oriented_graph_kmers_n::<N>(graph, kmer_len);
        abundance_by_node.reserve(graph_kmers.len());
        for (node, count) in &graph_kmers {
            abundance_by_node.insert(*node, *count);
        }
        graph_kmers
    } else {
        Vec::new()
    };
    let left_offset = (word_size as isize - kmer_len as isize) / 3;
    let complexity_limit = kmer_complexity.max(1);

    for p in 0..=last_seed_start {
        let aa_seed = &tcopy[p..p + word_aa_len];
        if aa_seed.chars().any(|c| !"ARNDCQEGHILKMFPSTWYV".contains(c)) {
            continue;
        }

        let leftp = p as isize + left_offset;
        let target_protl = if leftp >= 0 && (leftp as usize) + kmer_aa_len <= target_len {
            let seq = &tcopy[leftp as usize..leftp as usize + kmer_aa_len];
            if seq.chars().all(|c| "ARNDCQEGHILKMFPSTWYVBZX*".contains(c)) {
                Some((
                    leftp as usize,
                    seq.to_string(),
                    score_protein_pair(seq, seq, delta),
                ))
            } else {
                None
            }
        } else {
            None
        };
        let target_protr = if p + kmer_aa_len <= target_len {
            let seq = &tcopy[p..p + kmer_aa_len];
            if seq.chars().all(|c| "ARNDCQEGHILKMFPSTWYVBZX*".contains(c)) {
                Some((p, seq.to_string(), score_protein_pair(seq, seq, delta)))
            } else {
                None
            }
        } else {
            None
        };
        if target_protl.is_none() && target_protr.is_none() {
            continue;
        }

        if let Some(hash) = graph_hash {
            for seed in protein_seed_codons(aa_seed, p == 0 && tstart, genetic_code) {
                let mut word = encode_skesa_nt_word(&seed) as usize;
                for wdir in 0..2 {
                    let bucket = hash.bucket(word);
                    if !bucket.is_empty() {
                        for entry in bucket {
                            let bucket_node = entry.node_n::<N>(graph, kmer_len);
                            let hit_count = (entry.count & 0xFFFF_FFFF) as u64;
                            if wdir == 0 {
                                if let Some((left_pos, target_prot, selfscore)) = &target_protl {
                                    let alts =
                                        left_offset >= 0 && p == left_offset as usize && tstart;
                                    let kmer_prot =
                                        genetic_code.translate_kmer_n(&bucket_node, kmer_len, alts);
                                    if !kmer_prot.contains('*')
                                        && score_protein_pair(&kmer_prot, target_prot, delta) as f64
                                            > 0.75 * *selfscore as f64
                                        && kmers_for_pos[*left_pos].len() < complexity_limit
                                    {
                                        abundance_by_node.entry(bucket_node).or_insert(hit_count);
                                        kmers_for_pos[*left_pos].insert(bucket_node);
                                        max_counts_for_pos[*left_pos] =
                                            max_counts_for_pos[*left_pos].max(hit_count);
                                    }
                                }
                            } else if let Some((right_pos, target_prot, selfscore)) = &target_protr
                            {
                                let node = bucket_node.revcomp(kmer_len);
                                let alts = p == 0 && tstart;
                                let kmer_prot =
                                    genetic_code.translate_kmer_n(&node, kmer_len, alts);
                                if !kmer_prot.contains('*')
                                    && score_protein_pair(&kmer_prot, target_prot, delta) as f64
                                        > 0.75 * *selfscore as f64
                                    && kmers_for_pos[*right_pos].len() < complexity_limit
                                {
                                    abundance_by_node.entry(node).or_insert(hit_count);
                                    kmers_for_pos[*right_pos].insert(node);
                                    max_counts_for_pos[*right_pos] =
                                        max_counts_for_pos[*right_pos].max(hit_count);
                                }
                            }
                        }
                    }
                    if wdir == 0 {
                        word = reverse_complement_word(word as u32, word_size) as usize;
                    }
                }
            }
        } else {
            for (node, count) in &graph_kmers {
                if let Some((left_pos, target_prot, selfscore)) = &target_protl {
                    let alts = left_offset >= 0 && p == left_offset as usize && tstart;
                    let kmer_prot = genetic_code.translate_kmer_n(node, kmer_len, alts);
                    if !kmer_prot.contains('*')
                        && score_protein_pair(&kmer_prot, target_prot, delta) as f64
                            > 0.75 * *selfscore as f64
                        && kmers_for_pos[*left_pos].len() < complexity_limit
                    {
                        kmers_for_pos[*left_pos].insert(*node);
                        max_counts_for_pos[*left_pos] = max_counts_for_pos[*left_pos].max(*count);
                    }
                }

                if let Some((right_pos, target_prot, selfscore)) = &target_protr {
                    let alts = p == 0 && tstart;
                    let kmer_prot = genetic_code.translate_kmer_n(node, kmer_len, alts);
                    if !kmer_prot.contains('*')
                        && score_protein_pair(&kmer_prot, target_prot, delta) as f64
                            > 0.75 * *selfscore as f64
                        && kmers_for_pos[*right_pos].len() < complexity_limit
                    {
                        kmers_for_pos[*right_pos].insert(*node);
                        max_counts_for_pos[*right_pos] = max_counts_for_pos[*right_pos].max(*count);
                    }
                }
            }
        }
    }

    let kcount: Vec<usize> = kmers_for_pos.iter().map(BTreeSet::len).collect();
    for (p, count) in kcount.iter().copied().enumerate() {
        if count >= complexity_limit {
            for aa in p..p + kmer_aa_len {
                if aa < target.sequence.len() {
                    target.sequence.replace_range(aa..aa + 1, "X");
                }
            }
            let start = p.saturating_sub(kmer_aa_len - 1);
            let end = (p + kmer_aa_len).min(positions_len);
            for hits in kmers_for_pos.iter_mut().take(end).skip(start) {
                hits.clear();
            }
        }
    }
    let simplified_bases = target.sequence.chars().filter(|&c| c == 'X').count();

    for (p, kfp) in kmers_for_pos.iter_mut().enumerate() {
        let max_count = max_counts_for_pos[p] as f64;
        kfp.retain(|node| {
            let abundance = *abundance_by_node.get(node).unwrap_or(&0);
            abundance != 1 && (abundance as f64) >= fraction * max_count
        });
    }

    let mut positions: KmerNHashMap<N, Vec<usize>> =
        kmer_n_hash_map_with_capacity(kmers_for_pos.iter().map(BTreeSet::len).sum());
    for (p, kfp) in kmers_for_pos.iter().enumerate() {
        for node in kfp {
            positions.entry(*node).or_default().push(p);
        }
    }
    let mut periodic_points = BTreeSet::new();
    for pos in positions.values() {
        if pos.len() > 1 {
            periodic_points.extend(pos.iter().copied());
        }
    }

    let mut seed_positions = 0;
    let mut target_kmers =
        kmer_n_hash_map_with_capacity(kmers_for_pos.iter().map(BTreeSet::len).sum());
    for (p, kfp) in kmers_for_pos.iter().enumerate() {
        if periodic_points.contains(&p) || kfp.is_empty() {
            continue;
        }
        seed_positions += 1;
        for node in kfp {
            target_kmers.entry(*node).or_insert(p);
        }
    }

    AaSeedDiscoveryN {
        target_kmers,
        periodic_points,
        simplified_bases,
        seed_positions,
        target_len,
    }
}

#[allow(dead_code)]
fn select_next_seed_aa(
    target_kmers: &BTreeMap<Kmer, usize>,
    graph: &KmerCount,
    kmer_len: usize,
    target_len: usize,
) -> Option<(Kmer, usize)> {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        select_next_seed_aa_runtime_n::<N>(target_kmers, graph, kmer_len, target_len)
    })
}

#[allow(dead_code)]
fn select_next_seed_aa_runtime_n<const N: usize>(
    target_kmers: &BTreeMap<Kmer, usize>,
    graph: &KmerCount,
    kmer_len: usize,
    target_len: usize,
) -> Option<(Kmer, usize)> {
    let mut compact_target_kmers: KmerNHashMap<N, usize> =
        kmer_n_hash_map_with_capacity(target_kmers.len());
    for (node, pos) in target_kmers {
        compact_target_kmers.insert(KmerN::from_runtime(node), *pos);
    }
    select_next_seed_aa_n::<N>(&compact_target_kmers, graph, kmer_len, target_len)
        .map(|(node, pos)| (node.into_runtime(kmer_len), pos))
}

fn select_next_seed_aa_n<const N: usize>(
    target_kmers: &KmerNHashMap<N, usize>,
    graph: &KmerCount,
    kmer_len: usize,
    target_len: usize,
) -> Option<(KmerN<N>, usize)> {
    let center = (target_len as i64 - kmer_len as i64) / 2;
    target_kmers
        .iter()
        .min_by(|(node_a, pos_a), (node_b, pos_b)| {
            let dist_a = (center - **pos_a as i64).abs();
            let dist_b = (center - **pos_b as i64).abs();
            dist_a
                .cmp(&dist_b)
                .then_with(|| {
                    graph_abundance_n(graph, node_b, kmer_len)
                        .cmp(&graph_abundance_n(graph, node_a, kmer_len))
                })
                .then_with(|| {
                    node_a
                        .to_kmer_string(kmer_len)
                        .cmp(&node_b.to_kmer_string(kmer_len))
                })
        })
        .map(|(node, pos)| (*node, *pos))
}

impl<'a> GuidedAssembler<'a> {
    /// Port of `CGuidedAssembler` constructor state setup.
    pub fn new(config: GuidedAssemblerConfig, graph: KmerCount) -> Result<Self, String> {
        let mut config = config;
        if config.kmer_complexity == 0 {
            config.kmer_complexity = usize::MAX;
        }
        let min_bases_per_fork = if config.max_fork_density > 0.0 {
            1.0 / config.max_fork_density
        } else {
            0.0
        };

        let graph = Self::create_graph(graph, config.kmer_len, config.min_count)?;
        let secondary_graph_shares_primary = config.secondary_kmer_len == config.kmer_len;
        let secondary_graph = if secondary_graph_shares_primary {
            None
        } else {
            Some(KmerCount::new(config.secondary_kmer_len))
        };

        Ok(Self {
            config,
            graph_uniformity: 0.0,
            min_bases_per_fork,
            graph,
            secondary_graph,
            secondary_graph_shares_primary,
            raw_reads: None,
            kmer_hash: GraphHashBuckets::default(),
            gfa_collection: Vec::new(),
        })
    }

    /// Read-backed constructor mirroring upstream `CGuidedAssembler` graph
    /// construction for both primary and secondary k-mer lengths.
    pub fn from_reads(
        config: GuidedAssemblerConfig,
        reads: &'a mut [ReadPair],
        mem_available_gb: usize,
    ) -> Result<Self, String> {
        let kmer_len = config.kmer_len;
        let secondary_kmer_len = config.secondary_kmer_len;
        let min_count = config.min_count;
        let primary = sorted_counter::count_kmers_sorted(
            &*reads,
            kmer_len,
            min_count as usize,
            mem_available_gb,
        );
        crate::rss_probe::log("after_primary_graph_count_sorted");
        let mut assembler = Self::new(config, primary)?;
        crate::rss_probe::log("after_primary_graph_create");
        if !assembler.secondary_graph_shares_primary {
            let secondary = sorted_counter::count_kmers_sorted(
                &*reads,
                secondary_kmer_len,
                min_count as usize,
                mem_available_gb,
            );
            crate::rss_probe::log("after_secondary_graph_count_sorted");
            assembler.secondary_graph = Some(Self::create_graph(
                secondary,
                secondary_kmer_len,
                min_count,
            )?);
            crate::rss_probe::log("after_secondary_graph_create");
        }
        assembler.raw_reads = Some(reads);
        Ok(assembler)
    }

    /// Read-backed constructor using the upstream `CGuidedAssembler::CreateGraph`
    /// hash-counter path and `estimated_kmers` sizing.
    pub fn from_reads_with_estimated_kmers(
        config: GuidedAssemblerConfig,
        reads: &'a mut [ReadPair],
        estimated_kmers: usize,
        skip_bloom_filter: bool,
    ) -> Result<Self, String> {
        let kmer_len = config.kmer_len;
        let secondary_kmer_len = config.secondary_kmer_len;
        let min_count = config.min_count;
        let ncores = config.ncores;
        let primary = Self::count_kmers_from_reads_hash(
            &*reads,
            kmer_len,
            min_count,
            estimated_kmers,
            skip_bloom_filter,
            ncores,
        )?;
        crate::rss_probe::log("after_primary_graph_count_hash");
        let mut assembler = Self::new(config, primary)?;
        crate::rss_probe::log("after_primary_graph_create");
        if !assembler.secondary_graph_shares_primary {
            let secondary = Self::count_kmers_from_reads_hash(
                &*reads,
                secondary_kmer_len,
                min_count,
                estimated_kmers,
                skip_bloom_filter,
                ncores,
            )?;
            crate::rss_probe::log("after_secondary_graph_count_hash");
            assembler.secondary_graph = Some(Self::create_graph(
                secondary,
                secondary_kmer_len,
                min_count,
            )?);
            crate::rss_probe::log("after_secondary_graph_create");
        }
        assembler.raw_reads = Some(reads);
        Ok(assembler)
    }

    fn count_kmers_from_reads_hash(
        reads: &[ReadPair],
        kmer_len: usize,
        min_count: u32,
        estimated_kmers: usize,
        skip_bloom_filter: bool,
        ncores: usize,
    ) -> Result<KmerCount, String> {
        let counted = kmer_counter::count_kmers_with_ncores(
            reads,
            kmer_len,
            min_count as usize,
            estimated_kmers,
            true,
            skip_bloom_filter,
            ncores,
        );
        if counted.size() == 0 {
            return Err(format!(
                "Not enough quality reads which are at least {}bp long",
                kmer_len
            ));
        }

        let mut kmers = KmerCount::new(kmer_len);
        kmers.reserve(counted.size());
        counted.for_each_raw(|words, raw_count| {
            let mut kmer = Kmer::zero(kmer_len);
            kmer.copy_words_from(words);
            kmers.push_back(&kmer, raw_count);
        });
        kmers.sort();
        Ok(kmers)
    }

    /// First-pass port of `CGuidedAssembler::CreateGraph`.
    ///
    /// The C++ method builds the graph from raw reads via `CKmerHashCounter`.
    /// This Rust entry point consumes an already counted `KmerCount`; read
    /// counting is supplied by existing counter modules until SAUTE CLI/API
    /// wiring lands.
    pub fn create_graph(
        mut kmers: KmerCount,
        kmer_len: usize,
        min_count: u32,
    ) -> Result<KmerCount, String> {
        if kmers.kmer_len() != kmer_len {
            return Err(format!(
                "graph k-mer length {} does not match requested {}",
                kmers.kmer_len(),
                kmer_len
            ));
        }
        if kmers.size() == 0 {
            return Err(format!(
                "Not enough quality reads which are at least {}bp long",
                kmer_len
            ));
        }
        if min_count > 1 {
            let mut filtered = KmerCount::new(kmer_len);
            for (kmer, count) in kmers.iter() {
                if (count as u32) >= min_count {
                    filtered.push_back(&kmer, count);
                }
            }
            kmers = filtered;
            if kmers.size() == 0 {
                return Err(format!(
                    "Not enough quality reads which are at least {}bp long",
                    kmer_len
                ));
            }
        }
        crate::sorted_counter::get_branches(&mut kmers, kmer_len);
        Ok(kmers)
    }

    /// Port of `CGuidedAssembler::PrintRslt`.
    pub fn print_rslt<G, A, S>(
        &mut self,
        gfa_out: &mut G,
        mut all_variants: Option<&mut A>,
        max_variants: usize,
        mut selected_variants: Option<&mut S>,
        use_ambiguous: bool,
    ) -> std::io::Result<Option<VarNum>>
    where
        G: Write,
        A: Write,
        S: Write,
    {
        let mut collapsed_variants = None;
        if use_ambiguous {
            let mut variants = VarNum::zero();
            for graph in &mut self.gfa_collection {
                graph.snps_to_ambig();
                variants.add_assign(&graph.number_of_variants());
            }
            collapsed_variants = Some(variants);
        }

        for graph in &self.gfa_collection {
            graph.print_gfa(gfa_out)?;
        }

        if let Some(out) = all_variants.as_deref_mut() {
            let mut seqs = BTreeSet::new();
            for graph in &self.gfa_collection {
                if !self.config.keep_subgraphs {
                    seqs.clear();
                }
                graph.print_all_variants(out, max_variants, &mut seqs)?;
            }
        }

        if let Some(out) = selected_variants.as_deref_mut() {
            for graph in &self.gfa_collection {
                graph.print_selected_variants(out)?;
            }
        }

        Ok(collapsed_variants)
    }

    /// First-pass port of shared `CGuidedAssembler::Assemble` orchestration.
    pub(crate) fn assemble_with<F, T>(
        &mut self,
        clip_to_codons: bool,
        mut target_meta: T,
        assembler_job: F,
    ) -> Result<GuidedAssembleSummary, String>
    where
        F: Fn(&GuidedAssembler<'_>, usize, &mut Vec<GfaGraph>) + Sync,
        T: FnMut(&str) -> Option<(usize, HashSet<u32>)>,
    {
        self.create_graph_hash();
        crate::rss_probe::log("after_create_graph_hash");
        self.log_storage_state("after_create_graph_hash");
        let ncores = self.config.ncores.max(1);
        let mut thread_results = vec![Vec::new(); ncores];
        thread_results
            .par_iter_mut()
            .enumerate()
            .for_each(|(thr, rslts)| assembler_job(self, thr, rslts));
        for mut rslts in thread_results {
            self.gfa_collection.append(&mut rslts);
        }
        crate::rss_probe::log("after_guided_graph_to_gfa_collection");
        self.log_storage_state("after_guided_graph_to_gfa_collection");
        self.clear_graph_hash();
        crate::rss_probe::log("after_clear_graph_hash");
        self.log_storage_state("after_clear_graph_hash");

        if self.config.keep_subgraphs {
            Self::sort_collection(&mut self.gfa_collection);
            Self::enumerate_collection(&mut self.gfa_collection);
        } else {
            Self::remove_redundant_graphs(&mut self.gfa_collection);
        }
        self.log_storage_state("after_collection_dedup");

        let variants_before = Self::collection_variants(&self.gfa_collection);
        let graph_count_before_cleanup = self.gfa_collection.len();
        if (self.config.no_reads && self.config.no_pairs) || self.gfa_collection.is_empty() {
            self.log_storage_state("before_no_filter_return");
            return Ok(GuidedAssembleSummary {
                variants_after: variants_before.clone(),
                variants_before,
                graph_count_before_cleanup,
                graph_count_after_cleanup: self.gfa_collection.len(),
            });
        }

        let mut collection = std::mem::take(&mut self.gfa_collection);
        if let Some(raw_reads) = self.raw_reads.as_deref_mut() {
            let mut target_min_lens = BTreeMap::new();
            for graph in &collection {
                if !target_min_lens.contains_key(&graph.target) {
                    if let Some((min_len, _)) = target_meta(&graph.target) {
                        target_min_lens.insert(graph.target.clone(), min_len);
                    }
                }
            }
            let mut cleaner = GraphCleaner::new_with_graph(
                &mut collection,
                &self.graph,
                raw_reads,
                self.config.kmer_len,
                self.config.fraction,
                0.51,
                self.config.no_reads,
                self.config.no_pairs,
                self.config.ncores,
            );
            crate::rss_probe::log("after_graph_cleaner_setup");
            crate::rss_probe::log_values(
                "after_graph_cleaner_setup",
                &[("collection_graphs", collection.len())],
            );
            collection = cleaner.align_colored_graphs(
                collection,
                raw_reads,
                &target_min_lens,
                self.config.maxp.max(0) as usize,
                self.config.not_aligned_len.max(0) as usize,
                self.config.not_aligned_count.max(0) as usize,
                self.config.aligned_count.max(0) as usize,
            );
            crate::rss_probe::log("after_graph_cleaner_alignment");
            crate::rss_probe::log_values(
                "after_graph_cleaner_alignment",
                &[("collection_graphs", collection.len())],
            );
        }
        if self.secondary_graph_shares_primary {
            let bins = sorted_counter::get_bins(&self.graph);
            let graph = SortedDbGraph::new(
                &self.graph,
                &bins,
                self.config.graph_is_stranded,
                self.graph_uniformity,
            );
            collection = self.cleanup_assembled_collection(
                collection,
                &graph,
                clip_to_codons,
                &mut target_meta,
            )?;
        } else {
            let secondary = self
                .secondary_graph
                .as_ref()
                .ok_or_else(|| "secondary graph is missing".to_string())?;
            let bins = sorted_counter::get_bins(secondary);
            let graph = SortedDbGraph::new(
                secondary,
                &bins,
                self.config.graph_is_stranded,
                self.graph_uniformity,
            );
            collection = self.cleanup_assembled_collection(
                collection,
                &graph,
                clip_to_codons,
                &mut target_meta,
            )?;
        }
        self.gfa_collection = collection;
        crate::rss_probe::log("after_final_cleanup_collection");
        self.log_storage_state("after_final_cleanup_collection");

        if self.config.keep_subgraphs {
            Self::sort_collection(&mut self.gfa_collection);
            Self::enumerate_collection(&mut self.gfa_collection);
        } else {
            Self::remove_redundant_graphs(&mut self.gfa_collection);
        }
        self.log_storage_state("after_final_collection_dedup");

        Ok(GuidedAssembleSummary {
            variants_before,
            variants_after: Self::collection_variants(&self.gfa_collection),
            graph_count_before_cleanup,
            graph_count_after_cleanup: self.gfa_collection.len(),
        })
    }

    fn log_storage_state(&self, label: &str) {
        if !crate::rss_probe::enabled() {
            return;
        }
        let mut gfa_stats = crate::gfa::GfaGraphStorageStats::default();
        for graph in &self.gfa_collection {
            gfa_stats.add_assign(graph.storage_stats());
        }
        crate::rss_probe::log_values(
            label,
            &[
                ("graph_size", self.graph.size()),
                ("graph_capacity", self.graph.capacity()),
                ("graph_bytes", self.graph.memory_footprint()),
                (
                    "secondary_graph_size",
                    self.secondary_graph.as_ref().map_or(0, KmerCount::size),
                ),
                (
                    "secondary_graph_capacity",
                    self.secondary_graph.as_ref().map_or(0, KmerCount::capacity),
                ),
                (
                    "secondary_graph_bytes",
                    self.secondary_graph
                        .as_ref()
                        .map_or(0, KmerCount::memory_footprint),
                ),
                ("graph_hash_buckets", self.kmer_hash.len()),
                (
                    "graph_hash_occupied",
                    self.kmer_hash.occupied_bucket_count(),
                ),
                ("graph_hash_entries", self.kmer_hash.entry_count()),
                ("graph_hash_entry_capacity", self.kmer_hash.entry_capacity()),
                ("graph_hash_bytes", self.kmer_hash.memory_footprint()),
                ("gfa_graphs", gfa_stats.graphs),
                ("gfa_live_segments", gfa_stats.live_segments),
                ("gfa_segment_slots_len", gfa_stats.segment_slots_len),
                (
                    "gfa_segment_slots_capacity",
                    gfa_stats.segment_slots_capacity,
                ),
                ("gfa_segment_free_len", gfa_stats.segment_free_len),
                ("gfa_bases_len", gfa_stats.bases_len),
                ("gfa_bases_capacity", gfa_stats.bases_capacity),
                ("gfa_forks_len", gfa_stats.forks_len),
                ("gfa_forks_capacity", gfa_stats.forks_capacity),
                ("gfa_evidence_rows_len", gfa_stats.evidence_rows_len),
                (
                    "gfa_evidence_rows_capacity",
                    gfa_stats.evidence_rows_capacity,
                ),
                ("gfa_evidence_entries_len", gfa_stats.evidence_entries_len),
                (
                    "gfa_evidence_entries_capacity",
                    gfa_stats.evidence_entries_capacity,
                ),
                ("gfa_left_connections", gfa_stats.left_connections),
                ("gfa_right_connections", gfa_stats.right_connections),
                ("gfa_compat_refs", gfa_stats.compat_refs),
                ("gfa_estimated_bytes", gfa_stats.estimated_bytes),
            ],
        );
    }

    /// Port of `CGuidedAssembler::CreateGraphHash` for the current graph.
    pub(crate) fn create_graph_hash(&mut self) {
        let buckets = 1_usize << (2 * self.config.word_size);
        self.kmer_hash = GraphHashBuckets::new(buckets);
        if buckets == 0 {
            return;
        }
        let size = self.graph.size();
        let ncores = self.config.ncores.max(1).min(size.max(1));
        if ncores > 1 && size > 1 {
            let chunk_size = size.div_ceil(ncores);
            let chunks = (0..ncores)
                .map(|thr| {
                    let from = thr * chunk_size;
                    let to = ((thr + 1) * chunk_size).min(size);
                    (from, to)
                })
                .filter(|(from, to)| from < to)
                .collect::<Vec<_>>();
            let entry_chunks = chunks
                .into_par_iter()
                .map(|(from, to)| self.graph_hash_entries_for_range_dispatched(from, to, buckets))
                .collect::<Vec<_>>();
            crate::rss_probe::log("after_graph_hash_entry_chunks");
            if crate::rss_probe::enabled() {
                let chunk_entries = entry_chunks.iter().map(Vec::len).sum();
                let chunk_capacity = entry_chunks.iter().map(Vec::capacity).sum();
                crate::rss_probe::log_values(
                    "after_graph_hash_entry_chunks",
                    &[
                        ("graph_hash_chunk_count", entry_chunks.len()),
                        ("graph_hash_chunk_entries", chunk_entries),
                        ("graph_hash_chunk_capacity", chunk_capacity),
                        (
                            "graph_hash_chunk_bytes",
                            chunk_capacity * std::mem::size_of::<(usize, GraphHashEntry)>(),
                        ),
                    ],
                );
            }
            for chunk in entry_chunks {
                for (bucket, entry) in chunk {
                    self.kmer_hash.push(bucket, entry);
                }
            }
            crate::rss_probe::log("after_graph_hash_entry_merge");
        } else {
            self.graph_hash_job(0, size);
        }
        self.graph_hash_sort_job();
        crate::rss_probe::log("after_graph_hash_sort");
    }

    /// Port of `CGuidedAssembler::GraphHashJob`.
    pub(crate) fn graph_hash_job(&mut self, from: usize, to: usize) {
        if self.kmer_hash.is_empty() {
            return;
        }
        for (bucket, entry) in
            self.graph_hash_entries_for_range_dispatched(from, to, self.kmer_hash.len())
        {
            self.kmer_hash.push(bucket, entry);
        }
    }

    fn graph_hash_entries_for_range_dispatched(
        &self,
        from: usize,
        to: usize,
        buckets: usize,
    ) -> Vec<(usize, GraphHashEntry)> {
        crate::dispatch_kmer_precision!(self.config.kmer_len, |N| {
            self.graph_hash_entries_for_range_n::<N>(from, to, buckets)
        })
    }

    fn graph_hash_entries_for_range_n<const N: usize>(
        &self,
        from: usize,
        to: usize,
        buckets: usize,
    ) -> Vec<(usize, GraphHashEntry)> {
        let end = to.min(self.graph.size());
        let mut bucket_entries = Vec::new();
        for idx in from.min(end)..end {
            let (kmer, count) = self.graph.get_kmer_count_n::<N>(idx);
            if (count as u32) <= 1 {
                continue;
            }
            for (reverse, node) in [(false, kmer), (true, kmer.revcomp(self.config.kmer_len))] {
                let Some(word) = graph_hash_word_for_node_n(
                    &node,
                    self.config.kmer_len,
                    self.config.word_size,
                    buckets,
                ) else {
                    continue;
                };
                bucket_entries.push((word, GraphHashEntry::new(idx, reverse, count)));
            }
        }
        bucket_entries
    }

    /// Port of `CGuidedAssembler::GraphHashSortJob`.
    pub(crate) fn graph_hash_sort_job(&mut self) {
        self.kmer_hash.sort_buckets_by_count();
    }

    /// Port of `CGuidedAssembler::ClearGraphHash`.
    pub(crate) fn clear_graph_hash(&mut self) {
        self.kmer_hash.clear();
    }

    /// Port of `CGuidedAssembler::GraphHashClearJob`.
    #[allow(dead_code)]
    pub(crate) fn graph_hash_clear_job(&mut self, from: usize, step: usize) {
        self.kmer_hash.clear_range(from, step);
    }

    fn cleanup_assembled_collection<G, T>(
        &self,
        collection: Vec<GfaGraph>,
        secondary_graph: &G,
        clip_to_codons: bool,
        target_meta: &mut T,
    ) -> Result<Vec<GfaGraph>, String>
    where
        G: DBGraph,
        T: FnMut(&str) -> Option<(usize, HashSet<u32>)>,
    {
        let mut results = Vec::new();
        let primary_bins = if self.config.extend_ends {
            Some(sorted_counter::get_bins(&self.graph))
        } else {
            None
        };
        for mut graph in collection {
            graph.remove_hair(secondary_graph, self.config.fraction);
            graph.calculate_chain_length();
            let (min_len, target_words) = target_meta(&graph.target).unwrap_or_default();
            graph.trim_groups(self.graph_uniformity, min_len);
            graph.merge_redundant_links();
            if clip_to_codons {
                graph.clip_to_codons()?;
            }
            graph.assign_group_number();
            for mut group in graph.split_groups_into() {
                if self.config.min_count == 1 {
                    group.remove_singl_read_snps(secondary_graph);
                }
                if group.collaps_free_ends() > 0 {
                    group.merge_redundant_links();
                }
                if let Some(primary_bins) = &primary_bins {
                    let primary_graph = SortedDbGraph::new(
                        &self.graph,
                        primary_bins,
                        self.config.graph_is_stranded,
                        self.graph_uniformity,
                    );
                    group.generate_kmers(&primary_graph);
                    group.extend_to_first_fork(
                        &self.graph,
                        self.config.fraction,
                        self.config.min_count as usize,
                        self.config.graph_is_stranded,
                    );
                }
                if self.config.remove_homopolymer_indels {
                    group.remove_homopolymer_indels(
                        secondary_graph,
                        self.config.homopolymer_ratio,
                        self.config.homopolymer_len.min(i32::MAX as usize) as i32,
                    );
                }
                group.generate_kmers_and_scores(secondary_graph);
                group.score_graph(&target_words, self.config.word_size);
                results.push(group);
            }
        }
        Ok(results)
    }

    /// Equivalent of `CGuidedAssembler::AssembleGraphs`.
    #[allow(dead_code)]
    pub(crate) fn assemble_graphs_with<F>(&mut self, assembler_job: F)
    where
        F: Fn(usize, &mut Vec<GfaGraph>) + Sync,
    {
        let ncores = self.config.ncores.max(1);
        let mut thread_results = vec![Vec::new(); ncores];
        thread_results
            .par_iter_mut()
            .enumerate()
            .for_each(|(thr, rslts)| assembler_job(thr, rslts));
        for mut rslts in thread_results {
            self.gfa_collection.append(&mut rslts);
        }
    }

    pub(crate) fn enumerate_collection(collection: &mut [GfaGraph]) {
        let mut target_groups = BTreeMap::<String, i32>::new();
        for graph in collection {
            graph.enumerate_segments();
            let group = target_groups.entry(graph.target.clone()).or_default();
            *group += 1;
            graph.set_group_for_all_segments(*group);
        }
    }

    pub(crate) fn sort_collection(collection: &mut [GfaGraph]) {
        collection.sort_by(|left, right| {
            left.target
                .cmp(&right.target)
                .then_with(|| right.score.cmp(&left.score))
                .then_with(|| Self::sequence_signature(left).cmp(&Self::sequence_signature(right)))
                .then_with(|| {
                    Self::connection_signature(left).cmp(&Self::connection_signature(right))
                })
        });
    }

    pub(crate) fn remove_redundant_graphs(collection: &mut Vec<GfaGraph>) {
        Self::sort_collection(collection);
        let mut remove = BTreeSet::new();
        for idx in 0..collection.len() {
            if remove.contains(&idx) || collection[idx].k_signature.is_empty() {
                continue;
            }
            for jdx in 0..collection.len() {
                if idx == jdx || remove.contains(&jdx) {
                    continue;
                }
                if collection[jdx].k_signature.len() == collection[idx].k_signature.len()
                    && collection[idx].score > collection[jdx].score
                {
                    continue;
                }
                if collection[idx].is_subgraph_of(&collection[jdx]) {
                    remove.insert(idx);
                    break;
                }
            }
        }
        let mut idx = 0;
        collection.retain(|_| {
            let keep = !remove.contains(&idx);
            idx += 1;
            keep
        });
        Self::enumerate_collection(collection);
    }

    fn collection_variants(collection: &[GfaGraph]) -> VarNum {
        let mut total = VarNum::zero();
        for graph in collection {
            total.add_assign(&graph.number_of_variants());
        }
        total
    }

    fn sequence_signature(graph: &GfaGraph) -> Vec<Vec<GfaBase>> {
        graph.sequence_signature()
    }

    fn connection_signature(
        graph: &GfaGraph,
    ) -> Vec<(usize, Vec<Vec<GfaBase>>, usize, Vec<Vec<GfaBase>>)> {
        graph.connection_sequence_signature()
    }

    /// Port of `CGuidedAssembler::CheckSeed`.
    pub(crate) fn check_seed(
        &self,
        seed: Kmer,
        left_target_len: usize,
        right_target_len: usize,
    ) -> bool {
        crate::dispatch_kmer_precision!(self.config.kmer_len, |N| {
            self.check_seed_n::<N>(
                KmerN::<N>::from_runtime(&seed),
                left_target_len,
                right_target_len,
            )
        })
    }

    fn check_seed_n<const N: usize>(
        &self,
        mut seed: KmerN<N>,
        mut left_target_len: usize,
        mut right_target_len: usize,
    ) -> bool {
        let margin = if self.config.protect_ends {
            100.max(self.config.kmer_len) as isize
        } else {
            isize::MIN
        };
        let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(self.config.kmer_len));

        for _ in 0..2 {
            let mut kmers = BTreeSet::new();
            kmers.insert(seed);
            for step in 0..self.config.kmer_len {
                let mut new_kmers = BTreeSet::new();
                for node in &kmers {
                    let remaining_len = right_target_len as isize - step as isize;
                    let back_step_len = left_target_len as isize + step as isize + 1;
                    let check_forward = margin < remaining_len;
                    let check_backward = margin < back_step_len;
                    for successor in get_reversible_node_successors_f_n(
                        &self.graph,
                        node,
                        self.config.kmer_len,
                        &max_kmer,
                        self.config.fraction,
                        self.config.min_count as usize,
                        self.config.graph_is_stranded,
                        check_forward,
                        check_backward,
                    ) {
                        new_kmers.insert(successor.kmer);
                    }
                }
                if new_kmers.is_empty() {
                    return false;
                }
                kmers = new_kmers;
            }
            seed = seed.revcomp(self.config.kmer_len);
            std::mem::swap(&mut left_target_len, &mut right_target_len);
        }

        true
    }
}

/// Load target sequences from a FASTA file
pub fn load_targets(path: &str) -> Result<Vec<Target>, String> {
    let content =
        std::fs::read_to_string(path).map_err(|e| format!("Can't read {}: {}", path, e))?;

    let mut targets = Vec::new();
    let mut name = String::new();
    let mut seq = String::new();

    for line in content.lines() {
        if line.starts_with('>') {
            if !seq.is_empty() {
                targets.push(Target {
                    name: name.clone(),
                    sequence: seq.clone(),
                });
                seq.clear();
            }
            name = line[1..].trim().to_string();
        } else {
            seq.push_str(line.trim());
        }
    }
    if !seq.is_empty() {
        targets.push(Target {
            name,
            sequence: seq,
        });
    }

    Ok(targets)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::gfa::GfaSegment;
    use crate::read_holder::ReadHolder;
    use crate::reads_getter::ReadPair;
    use crate::sorted_counter;

    #[test]
    fn test_load_targets() {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        let targets = load_targets(fasta.to_str().unwrap()).unwrap();
        assert_eq!(targets.len(), 200);
        assert_eq!(targets[0].sequence.len(), 100);
    }

    fn kmer_count_from_entries(kmer_len: usize, entries: &[(&str, u64)]) -> KmerCount {
        let mut kmers = KmerCount::new(kmer_len);
        for &(seq, count) in entries {
            kmers.push_back(&Kmer::from_kmer_str(seq), count);
        }
        kmers.sort();
        kmers
    }

    fn kmer_count_from_reads(kmer_len: usize, reads: &[&str]) -> KmerCount {
        let mut unpaired = ReadHolder::new(false);
        for read in reads {
            unpaired.push_back_str(read);
        }
        let pairs: Vec<ReadPair> = vec![[ReadHolder::new(false), unpaired]];
        sorted_counter::count_kmers_sorted(&pairs, kmer_len, 1, 32)
    }

    fn kmer_graph_from_reads(kmer_len: usize, reads: &[&str]) -> KmerCount {
        GuidedAssembler::create_graph(kmer_count_from_reads(kmer_len, reads), kmer_len, 1).unwrap()
    }

    #[test]
    fn test_postprocess_guided_gfa_generates_job_level_kmer_evidence() {
        let graph = kmer_count_from_entries(3, &[("AAA", 5), ("AAC", 4), ("ACC", 3)]);
        let assembler = GuidedAssembler::new(
            GuidedAssemblerConfig {
                kmer_len: 3,
                word_size: 3,
                no_reads: false,
                no_pairs: false,
                ..GuidedAssemblerConfig::default()
            },
            graph,
        )
        .unwrap();

        let mut gfa = GfaGraph::new_with_target("target1".to_string(), 3);
        gfa.push_segment_back(GfaSegment::new("AAACC".chars().collect()));
        let target_words = HashSet::from([encode_skesa_nt_word("AAA")]);

        let graphs = postprocess_guided_gfa(gfa, &assembler, 1, &target_words);

        assert_eq!(graphs.len(), 1);
        let segment = graphs[0].segments.front().expect("GFA segment");
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert!(
            segment.kmer_count > 0,
            "AssemblerJob must populate coverage before GraphCleaner"
        );
        assert!(
            !segment.left_kmers.iter().all(|row| row.is_empty())
                || !segment.right_kmers.iter().all(|row| row.is_empty()),
            "AssemblerJob must populate per-base k-mer evidence"
        );
    }

    fn dna_delta(match_score: i8, mismatch: i8) -> [[i8; 256]; 256] {
        let mut delta = [[mismatch; 256]; 256];
        for nt in b"ACGT" {
            delta[*nt as usize][*nt as usize] = match_score;
        }
        delta
    }

    fn read_pairs_from_unpaired(reads: &[&str]) -> Vec<ReadPair> {
        let mut unpaired = ReadHolder::new(false);
        for read in reads {
            unpaired.push_back_str(read);
        }
        vec![[ReadHolder::new(false), unpaired]]
    }

    #[test]
    fn test_guided_assembler_print_rslt_writes_gfa_and_variants() {
        let graph = kmer_count_from_entries(3, &[("AAA", 3), ("CCC", 3), ("GGG", 3)]);
        let mut assembler = GuidedAssembler::new(
            GuidedAssemblerConfig {
                kmer_len: 3,
                keep_subgraphs: false,
                ..GuidedAssemblerConfig::default()
            },
            graph,
        )
        .unwrap();

        let mut gfa = GfaGraph::new_with_target("target1".to_string(), 3);
        for (seq, num, count) in [("AAA", 1, 5_usize), ("CCC", 2, 8), ("GGG", 3, 4)] {
            let mut segment = GfaSegment::new(seq.chars().collect());
            segment.group = 2;
            segment.num = num;
            segment.kmer_count = count;
            gfa.push_segment_back(segment);
        }
        let segments: Vec<_> = gfa.segments.iter().cloned().collect();
        gfa.link_segment_refs(&segments[0], &segments[1]);
        gfa.link_segment_refs(&segments[1], &segments[2]);
        assembler.gfa_collection.push(gfa);

        let mut gfa_out = Vec::new();
        let mut all_variants = Vec::new();
        let mut selected_variants = Vec::new();
        let collapsed = assembler
            .print_rslt(
                &mut gfa_out,
                Some(&mut all_variants),
                10,
                Some(&mut selected_variants),
                false,
            )
            .unwrap();

        assert!(collapsed.is_none());
        let gfa_out = String::from_utf8(gfa_out).unwrap();
        let all_variants = String::from_utf8(all_variants).unwrap();
        let selected_variants = String::from_utf8(selected_variants).unwrap();
        assert!(gfa_out.contains("S\ttarget1:2:1\tAAA\tKC:i:5\n"));
        assert!(gfa_out.contains("L\ttarget1:2:2\t+\ttarget1:2:3\t+\t0M\n"));
        assert!(all_variants.contains(">target1:2:1:17 1 2 3\nAAACCCGGG\n"));
        assert!(selected_variants.contains(">Contig_target1:2:1:2:13\nAAACCCGGG\n"));
    }

    #[test]
    fn test_guided_assembler_assemble_with_runs_worker_phase_and_early_return() {
        let graph = kmer_count_from_entries(3, &[("AAA", 3), ("CCC", 3)]);
        let mut assembler = GuidedAssembler::new(
            GuidedAssemblerConfig {
                kmer_len: 3,
                ncores: 2,
                word_size: 1,
                no_reads: true,
                no_pairs: true,
                ..GuidedAssemblerConfig::default()
            },
            graph,
        )
        .unwrap();

        let summary = assembler
            .assemble_with(
                false,
                |_| None,
                |_, thr, rslts| {
                    let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
                    let mut segment = GfaSegment::new(if thr == 0 {
                        "AAA".chars().collect()
                    } else {
                        "CCC".chars().collect()
                    });
                    segment.group = 1;
                    segment.num = thr as i32 + 1;
                    segment.kmer_count = 3;
                    graph.push_segment_back(segment);
                    graph.k_signature.push(thr + 1);
                    rslts.push(graph);
                },
            )
            .unwrap();

        assert!(assembler.kmer_hash.is_empty());
        assert_eq!(summary.graph_count_before_cleanup, 2);
        assert_eq!(summary.graph_count_after_cleanup, 2);
        assert_eq!(assembler.gfa_collection.len(), 2);
        assert_eq!(
            assembler.gfa_collection[0]
                .segments
                .front()
                .expect("GFA segment")
                .lock()
                .expect("GFA segment mutex poisoned")
                .group,
            1
        );
        assert_eq!(
            assembler.gfa_collection[1]
                .segments
                .front()
                .expect("GFA segment")
                .lock()
                .expect("GFA segment mutex poisoned")
                .group,
            2
        );
    }

    #[test]
    fn test_guided_assembler_assemble_with_runs_cleanup_and_scoring() {
        let graph = kmer_count_from_entries(
            3,
            &[
                ("AAA", 3),
                ("AAC", 3),
                ("ACC", 3),
                ("CCC", 3),
                ("CCG", 3),
                ("CGG", 3),
                ("GGG", 3),
            ],
        );
        let mut assembler = GuidedAssembler::new(
            GuidedAssemblerConfig {
                kmer_len: 3,
                word_size: 2,
                ..GuidedAssemblerConfig::default()
            },
            graph,
        )
        .unwrap();

        let summary = assembler
            .assemble_with(
                false,
                |_| Some((0, HashSet::from([encode_skesa_nt_word("AA")]))),
                |_, _, rslts| {
                    let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
                    let mut left = GfaSegment::new("AAA".chars().collect());
                    left.group = 1;
                    left.num = 1;
                    left.kmer_count = 3;
                    let mut right = GfaSegment::new("CCCGGG".chars().collect());
                    right.group = 1;
                    right.num = 2;
                    right.kmer_count = 6;
                    let left = graph.push_segment_back(left);
                    let right = graph.push_segment_back(right);
                    graph.link_segment_refs(&left, &right);
                    graph.k_signature = vec![1, 2, 3];
                    rslts.push(graph);
                },
            )
            .unwrap();

        assert_eq!(summary.graph_count_before_cleanup, 1);
        assert_eq!(summary.graph_count_after_cleanup, 1);
        assert_eq!(assembler.gfa_collection.len(), 1);
        assert!(assembler.gfa_collection[0].score > 0);
        assert_eq!(assembler.gfa_collection[0].target, "target1");
    }

    #[test]
    fn test_guided_assembler_constructor_state_matches_cpp_defaults() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            kmer_complexity: 0,
            max_fork_density: 0.25,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_entries(3, &[("ACG", 3)]);

        let assembler = GuidedAssembler::new(config, kmers).unwrap();

        assert_eq!(assembler.config.kmer_complexity, usize::MAX);
        assert_eq!(assembler.min_bases_per_fork, 4.0);
        assert_eq!(assembler.graph_uniformity, 0.0);
        assert!(assembler.secondary_graph_shares_primary);
        assert!(assembler.secondary_graph.is_none());
    }

    #[test]
    fn test_guided_assembler_precounted_secondary_graph_placeholder_when_lengths_differ() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 5,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_entries(3, &[("ACG", 3)]);

        let assembler = GuidedAssembler::new(config, kmers).unwrap();

        assert!(!assembler.secondary_graph_shares_primary);
        assert_eq!(assembler.secondary_graph.as_ref().unwrap().kmer_len(), 5);
    }

    #[test]
    fn test_guided_assembler_from_reads_shares_primary_graph_for_same_secondary_len() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            min_count: 1,
            ..GuidedAssemblerConfig::default()
        };
        let mut reads = read_pairs_from_unpaired(&["AAACCC"]);

        let assembler = GuidedAssembler::from_reads(config, &mut reads, 32).unwrap();

        assert_eq!(assembler.graph.kmer_len(), 3);
        assert!(assembler.graph.size() > 0);
        assert!(assembler.secondary_graph_shares_primary);
        assert!(assembler.secondary_graph.is_none());
    }

    #[test]
    fn test_guided_assembler_from_hash_reads_packs_graph_once() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            min_count: 1,
            graph_is_stranded: true,
            ..GuidedAssemblerConfig::default()
        };
        let mut reads = read_pairs_from_unpaired(&["AAACCC", "AAACCC", "GGGTTT"]);

        let assembler =
            GuidedAssembler::from_reads_with_estimated_kmers(config, &mut reads, 1_000, false)
                .unwrap();
        let bins = sorted_counter::get_bins(&assembler.graph);
        let graph = SortedDbGraph::new(&assembler.graph, &bins, true, 0.0);
        let node = graph.get_node(&Kmer::from_kmer_str("AAA"));

        assert_eq!(graph.abundance(&node), 3);
        assert!((graph.plus_fraction(&node) - (2.0 / 3.0)).abs() < 0.0001);
    }

    #[test]
    fn test_guided_assembler_from_reads_populates_distinct_secondary_graph() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 4,
            min_count: 1,
            ..GuidedAssemblerConfig::default()
        };
        let mut reads = read_pairs_from_unpaired(&["AAACCC"]);

        let assembler = GuidedAssembler::from_reads(config, &mut reads, 32).unwrap();

        let secondary = assembler.secondary_graph.as_ref().unwrap();
        assert!(!assembler.secondary_graph_shares_primary);
        assert_eq!(secondary.kmer_len(), 4);
        assert!(secondary.size() > 0);
        assert!(secondary.find(&Kmer::from_kmer_str("AAAC")) < secondary.size());
    }

    #[test]
    fn test_guided_assembler_na_assemble_targets_claims_without_synthetic_empty_graph() {
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            word_size: 2,
            min_count: 1,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let graph = kmer_count_from_entries(4, &[("ACGT", 5), ("CGTG", 3), ("GGGG", 4)]);
        let base = GuidedAssembler::new(config, graph).unwrap();
        let mut assembler = GuidedAssemblerNa::new(base, ">target1\nACGTGG\n", 0, 1, 1).unwrap();

        let results = assembler.assemble_targets_na();

        assert!(results.is_empty());
        assert!(assembler.targets.get("target1").unwrap().claimed);
        assert!(assembler.assemble_targets_na().is_empty());
    }

    #[test]
    fn test_guided_assembler_na_assemble_uses_shared_orchestration() {
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            word_size: 2,
            min_count: 1,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            no_reads: true,
            no_pairs: true,
            ..GuidedAssemblerConfig::default()
        };
        let graph = kmer_count_from_entries(4, &[("ACGT", 5), ("CGTG", 3), ("GGGG", 4)]);
        let base = GuidedAssembler::new(config, graph).unwrap();
        let mut assembler = GuidedAssemblerNa::new(base, ">target1\nACGTGG\n", 0, 1, 1).unwrap();

        let summary = assembler.assemble().unwrap();

        assert_eq!(summary.graph_count_before_cleanup, 0);
        assert_eq!(
            summary.graph_count_after_cleanup,
            assembler.base.gfa_collection.len()
        );
        assert!(assembler.base.kmer_hash.is_empty());
        assert!(assembler.targets.get("target1").unwrap().claimed);
    }

    #[test]
    fn test_guided_assembler_aa_assemble_targets_claims_without_synthetic_empty_graph() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            word_size: 3,
            min_count: 1,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("TGA", 5), ("GAT", 5), ("GCT", 5)]);
        let base = GuidedAssembler::new(config, graph).unwrap();
        let code = GeneticCode::new(1).unwrap();
        let mut assembler =
            GuidedAssemblerAa::new(base, ">target1\nMA\n", code, false, -25, false).unwrap();

        let results = assembler.assemble_targets_aa();

        assert!(results.is_empty());
        assert!(assembler.targets.get("target1").unwrap().claimed);
        assert!(assembler.assemble_targets_aa().is_empty());
    }

    #[test]
    fn test_guided_assembler_aa_assemble_uses_shared_orchestration() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            word_size: 3,
            min_count: 1,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            no_reads: true,
            no_pairs: true,
            ..GuidedAssemblerConfig::default()
        };
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("TGA", 5), ("GAT", 5), ("GCT", 5)]);
        let base = GuidedAssembler::new(config, graph).unwrap();
        let code = GeneticCode::new(1).unwrap();
        let mut assembler =
            GuidedAssemblerAa::new(base, ">target1\nMA\n", code, false, -25, false).unwrap();

        let summary = assembler.assemble().unwrap();

        assert_eq!(summary.graph_count_before_cleanup, 0);
        assert_eq!(
            summary.graph_count_after_cleanup,
            assembler.base.gfa_collection.len()
        );
        assert!(assembler.base.kmer_hash.is_empty());
        assert!(assembler.targets.get("target1").unwrap().claimed);
    }

    #[test]
    fn test_create_graph_rejects_empty_or_wrong_kmer_len() {
        let empty = KmerCount::new(3);
        let err = match GuidedAssembler::create_graph(empty, 3, 1) {
            Ok(_) => panic!("empty graph should fail"),
            Err(err) => err,
        };
        assert!(err.contains("at least 3bp"));

        let kmers = kmer_count_from_entries(3, &[("ACG", 2)]);
        let err = match GuidedAssembler::create_graph(kmers, 4, 1) {
            Ok(_) => panic!("wrong k-mer length should fail"),
            Err(err) => err,
        };
        assert!(err.contains("does not match"));
    }

    #[test]
    fn test_create_graph_filters_below_min_count() {
        let kmers = kmer_count_from_entries(3, &[("AAA", 1), ("ACG", 3)]);
        let graph = GuidedAssembler::create_graph(kmers, 3, 2).unwrap();

        assert_eq!(graph.size(), 1);
    }

    #[test]
    fn test_create_and_clear_graph_hash() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            word_size: 1,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_entries(3, &[("ACG", 5), ("AAA", 2), ("CCC", 1)]);
        let mut assembler = GuidedAssembler::new(config, kmers).unwrap();

        assembler.create_graph_hash();

        assert_eq!(assembler.kmer_hash.len(), 4);
        assert!(assembler
            .kmer_hash
            .bucket(3)
            .iter()
            .any(|entry| entry.node_n::<1>(&assembler.graph, 3).to_kmer_string(3) == "ACG"));
        assert!(assembler
            .kmer_hash
            .bucket(2)
            .iter()
            .any(|entry| entry.node_n::<1>(&assembler.graph, 3).to_kmer_string(3) == "CGT"));
        assert!(!assembler
            .kmer_hash
            .bucket(0)
            .iter()
            .any(|entry| entry.node_n::<1>(&assembler.graph, 3).to_kmer_string(3) == "ACG"));
        assert!(!assembler
            .kmer_hash
            .bucket(1)
            .iter()
            .any(|entry| entry.node_n::<1>(&assembler.graph, 3).to_kmer_string(3) == "CGT"));
        assert!(
            assembler
                .kmer_hash
                .entries_iter()
                .all(|entry| (entry.count as u32) > 1),
            "C++ graph hash skips abundance <= 1 nodes"
        );
        for bucket in assembler.kmer_hash.iter() {
            assert!(bucket.windows(2).all(|w| w[0].count >= w[1].count));
        }

        assembler.clear_graph_hash();
        assert!(assembler.kmer_hash.is_empty());
    }

    #[test]
    fn test_graph_hash_worker_sort_and_clear_ranges() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            word_size: 1,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_entries(3, &[("ACG", 5), ("AAA", 2), ("CCC", 7)]);
        let mut assembler = GuidedAssembler::new(config, kmers).unwrap();
        assembler.kmer_hash = GraphHashBuckets::new(4);

        assembler.graph_hash_job(0, assembler.graph.size());
        assert!(assembler
            .kmer_hash
            .entries_iter()
            .all(|entry| (entry.count as u32) > 1));
        assembler.graph_hash_sort_job();
        for bucket in assembler.kmer_hash.iter() {
            assert!(bucket.windows(2).all(|w| w[0].count >= w[1].count));
        }

        assembler.graph_hash_clear_job(1, 2);
        assert!(assembler.kmer_hash.bucket(1).is_empty());
        assert!(assembler.kmer_hash.bucket(2).is_empty());
        assert_eq!(assembler.kmer_hash.len(), 4);
    }

    #[test]
    fn test_assemble_graphs_with_appends_thread_results_in_order() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            ncores: 3,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_entries(3, &[("ACG", 3)]);
        let mut assembler = GuidedAssembler::new(config, kmers).unwrap();

        assembler.assemble_graphs_with(|thr, rslts| {
            let mut graph = GfaGraph::new();
            graph.push_segment_back(crate::gfa::GfaSegment::new(vec![char::from(
                b'A' + thr as u8,
            )]));
            rslts.push(graph);
        });

        let seqs: Vec<String> = assembler
            .gfa_collection
            .iter()
            .map(|graph| {
                graph
                    .segments
                    .front()
                    .expect("GFA segment")
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
            })
            .collect();
        assert_eq!(seqs, vec!["A", "B", "C"]);
    }

    #[test]
    fn test_check_seed_requires_reversible_walk_in_both_orientations() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            min_count: 1,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_reads(3, &["AAACTGACGTTTAAA"]);
        let assembler = GuidedAssembler::new(config, kmers).unwrap();

        assert!(assembler.check_seed(Kmer::from_kmer_str("CTG"), 6, 6));
    }

    #[test]
    fn test_check_seed_rejects_dead_end_before_kmer_length_walk() {
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            min_count: 1,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let kmers = kmer_count_from_reads(3, &["AACGT"]);
        let assembler = GuidedAssembler::new(config, kmers).unwrap();

        assert!(!assembler.check_seed(Kmer::from_kmer_str("CGT"), 3, 3));
    }

    #[test]
    fn test_check_seed_precision_two_uses_compact_reversible_walk() {
        let kmer_len = 33;
        let config = GuidedAssemblerConfig {
            kmer_len,
            secondary_kmer_len: kmer_len,
            min_count: 1,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let read = concat!(
            "ACGTTGCATGTCAGTACCGATGCTAGGCTAACGATTCGATGACCTGACTGACGGTACGATCGTACCTAGG",
            "TGCATGACTGACCGTACGATTCGATGCTAACCGTACGATGTCAGTACCGATGCTAACGATTCGAT"
        );
        let kmers = kmer_count_from_reads(kmer_len, &[read]);
        let assembler = GuidedAssembler::new(config, kmers).unwrap();
        let seed = Kmer::from_kmer_str(&read[kmer_len..2 * kmer_len]);

        assert!(assembler.check_seed(seed, kmer_len, kmer_len));
    }

    #[test]
    fn test_saute_exact_fixture_seed_passes_check_seed() {
        let target = "ACGTTGCATGTCAGTACCGATGCTAGGCTAACGATTCGATGACCTGACTGACGGTACGATCGTACCTAGG";
        let reads = [
            "ACGTTGCATGTCAGTACCGATGCTAGGCTAACGATTCGAT",
            "TCAGTACCGATGCTAGGCTAACGATTCGATGACCTGACTG",
            "TGCTAGGCTAACGATTCGATGACCTGACTGACGGTACGAT",
            "ACGATTCGATGACCTGACTGACGGTACGATCGTACCTAGG",
            "ACGTTGCATGTCAGTACCGATGCTAGGCTAACGATTCGAT",
            "TCAGTACCGATGCTAGGCTAACGATTCGATGACCTGACTG",
            "TGCTAGGCTAACGATTCGATGACCTGACTGACGGTACGAT",
            "ACGATTCGATGACCTGACTGACGGTACGATCGTACCTAGG",
            "ACGTTGCATGTCAGTACCGATGCTAGGCTAACGATTCGAT",
            "TCAGTACCGATGCTAGGCTAACGATTCGATGACCTGACTG",
            "TGCTAGGCTAACGATTCGATGACCTGACTGACGGTACGAT",
            "ACGATTCGATGACCTGACTGACGGTACGATCGTACCTAGG",
        ];
        let config = GuidedAssemblerConfig {
            kmer_len: 21,
            secondary_kmer_len: 21,
            word_size: 8,
            min_count: 2,
            kmer_complexity: 2000,
            fraction: 0.05,
            gap_open: 11,
            gap_extend: 1,
            drop_off: 300,
            buf_length: 200,
            max_fork_density: 0.1,
            graph_is_stranded: true,
            ..GuidedAssemblerConfig::default()
        };
        let mut read_pairs = read_pairs_from_unpaired(&reads);
        let mut assembler = GuidedAssembler::from_reads(config, &mut read_pairs, 32).unwrap();
        assembler.create_graph_hash();
        let first_target_kmer = &target[..assembler.config.kmer_len];
        let first_seed_word = encode_skesa_nt_word(
            &first_target_kmer[assembler.config.kmer_len - assembler.config.word_size..],
        ) as usize;
        assert!(
            assembler
                .kmer_hash
                .bucket(first_seed_word)
                .iter()
                .any(|entry| entry
                    .node_n::<1>(&assembler.graph, assembler.config.kmer_len)
                    .to_kmer_string(assembler.config.kmer_len)
                    == first_target_kmer),
            "first target kmer should be indexed under its suffix target word"
        );
        let mut guided_target = GuidedTarget::new(target.to_string(), target.len() / 2);
        let direct_discovery = find_target_kmers_na(
            &mut guided_target.clone(),
            &assembler.graph,
            assembler.config.kmer_len,
            assembler.config.word_size,
            2,
            3,
            4,
            assembler.config.kmer_complexity,
            assembler.config.fraction,
            None,
        );
        assert!(
            !direct_discovery.target_kmers.is_empty(),
            "direct scan should find exact fixture seeds"
        );

        let discovery = find_target_kmers_na(
            &mut guided_target,
            &assembler.graph,
            assembler.config.kmer_len,
            assembler.config.word_size,
            2,
            3,
            4,
            assembler.config.kmer_complexity,
            assembler.config.fraction,
            Some(&assembler.kmer_hash),
        );
        let passing_seed = discovery.target_kmers.iter().find(|(seed, pos)| {
            assembler.check_seed(
                **seed,
                **pos,
                target.len() - **pos - assembler.config.kmer_len,
            )
        });
        assert!(
            passing_seed.is_some(),
            "fixture should expose at least one candidate seed accepted by CheckSeed"
        );
    }

    #[test]
    fn test_extend_seed_na_side_right_adds_segment_and_erases_seen_kmers() {
        let graph = kmer_count_from_entries(
            4,
            &[
                ("AAAA", 5 | ((1_u64 << 1) << 32)),
                ("AAAC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("AACC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("ACCC", 5 | ((1_u64 << 6) << 32)),
            ],
        );
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            min_count: 1,
            fraction: 0.1,
            protect_ends: true,
            graph_is_stranded: false,
            buf_length: 20,
            ..GuidedAssemblerConfig::default()
        };
        let mut guided_graph = GuidedGraph::new_with_secondary_kmer_len(4, 4);
        guided_graph.start_new_assembly("AAAA", 0, 0);
        let mut target_kmers = BTreeMap::new();
        target_kmers.insert(Kmer::from_kmer_str("AAAC"), 1);
        target_kmers.insert(Kmer::from_kmer_str("AACC"), 2);
        target_kmers.insert(Kmer::from_kmer_str("ACCC"), 3);
        let dna = SMatrix::new_dna(1, 1);

        let stats = extend_seed_na_side(
            &graph,
            None,
            &config,
            &mut guided_graph,
            &mut target_kmers,
            Kmer::from_kmer_str("AAAA"),
            0,
            0,
            "CCCC".to_string(),
            0,
            0,
            8,
            4.0,
            dna.matrix,
            false,
        );

        assert!(stats.assembled_len > 0);
        assert!(!stats.interrupted);
        assert!(
            target_kmers.len() < 3,
            "C++ right extension erases assembled target k-mers"
        );
        assert!(guided_graph.total() > 4);
    }

    #[test]
    fn test_extend_seed_na_side_n_erases_compact_target_kmers() {
        let graph = kmer_count_from_entries(
            4,
            &[
                ("AAAA", 5 | ((1_u64 << 1) << 32)),
                ("AAAC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("AACC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("ACCC", 5 | ((1_u64 << 6) << 32)),
            ],
        );
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            min_count: 1,
            fraction: 0.1,
            protect_ends: true,
            graph_is_stranded: false,
            buf_length: 20,
            ..GuidedAssemblerConfig::default()
        };
        let mut guided_graph = GuidedGraph::new_with_secondary_kmer_len(4, 4);
        guided_graph.start_new_assembly("AAAA", 0, 0);
        let mut target_kmers = kmer_n_hash_map_with_capacity(3);
        target_kmers.insert(KmerN::<1>::from_kmer_str("AAAC"), 1);
        target_kmers.insert(KmerN::<1>::from_kmer_str("AACC"), 2);
        target_kmers.insert(KmerN::<1>::from_kmer_str("ACCC"), 3);
        let dna = SMatrix::new_dna(1, 1);

        let stats = extend_seed_na_side_with_remove(
            &graph,
            None,
            &config,
            &mut guided_graph,
            |erase_node| {
                target_kmers.remove(&KmerN::<1>::from_runtime(&erase_node));
            },
            Kmer::from_kmer_str("AAAA"),
            0,
            0,
            "CCCC".to_string(),
            0,
            0,
            8,
            4.0,
            dna.matrix,
            false,
        );

        assert!(stats.assembled_len > 0);
        assert!(!stats.interrupted);
        assert!(
            target_kmers.len() < 3,
            "compact target-kmer map erases assembled target k-mers"
        );
        assert!(guided_graph.total() > 4);
    }

    #[test]
    fn test_extend_seed_na_side_left_erases_reverse_complement_seen_kmers() {
        let graph = kmer_count_from_entries(
            4,
            &[
                ("AAAA", 5 | ((1_u64 << 1) << 32)),
                ("AAAC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("AACC", 5 | (((1_u64 << 1) | (1_u64 << 6)) << 32)),
                ("ACCC", 5 | ((1_u64 << 6) << 32)),
            ],
        );
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            min_count: 1,
            fraction: 0.1,
            protect_ends: true,
            buf_length: 20,
            ..GuidedAssemblerConfig::default()
        };
        let mut guided_graph = GuidedGraph::new_with_secondary_kmer_len(4, 4);
        guided_graph.start_new_assembly("ACCC", 0, 0);
        let mut target_kmers = BTreeMap::new();
        target_kmers.insert(Kmer::from_kmer_str("AAAA"), 0);
        target_kmers.insert(Kmer::from_kmer_str("AAAC"), 1);
        target_kmers.insert(Kmer::from_kmer_str("AACC"), 2);
        let dna = SMatrix::new_dna(1, 1);

        let stats = extend_seed_na_side(
            &graph,
            None,
            &config,
            &mut guided_graph,
            &mut target_kmers,
            Kmer::from_kmer_str("GGGT"),
            0,
            0,
            reverse_complement("AAAA").to_string(),
            0,
            4,
            8,
            4.0,
            dna.matrix,
            true,
        );

        assert!(stats.assembled_len > 0);
        assert!(!stats.interrupted);
        assert!(
            target_kmers.len() < 3,
            "C++ left extension erases reverse-complement assembled target k-mers"
        );
        assert!(guided_graph.total() > 4);
    }

    #[test]
    fn test_guided_assembler_na_read_targets_matches_cpp_validation() {
        let targets = GuidedAssemblerNa::read_targets_na_from_str(
            ">acc1 description\twith tabs\nacgtyr\nwskmdvhbnx\n>acc2\nNNNN\n",
            0.5,
            4,
        )
        .unwrap();

        let acc1 = targets.get("acc1").unwrap();
        assert_eq!(acc1.sequence, "ACGTYRWSKMDVHBNX");
        assert_eq!(acc1.min_len, 4);
        assert!(acc1.words.is_empty());
        assert!(!acc1.claimed);

        let acc2 = targets.get("acc2").unwrap();
        assert_eq!(acc2.sequence, "NNNN");
        assert_eq!(acc2.min_len, 2);

        let targets =
            GuidedAssemblerNa::read_targets_na_from_str(" \n\t>acc\nACGT\n", 1.0, 100).unwrap();
        assert_eq!(targets.get("acc").unwrap().sequence, "ACGT");
    }

    #[test]
    fn test_guided_assembler_na_read_targets_rejects_bad_format_or_sequence() {
        let err = GuidedAssemblerNa::read_targets_na_from_str("acc\nACGT\n", 0.5, 100).unwrap_err();
        assert_eq!(err, "Invalid fasta file format for targets");

        let err = GuidedAssemblerNa::read_targets_na_from_str(">acc ACGT", 0.5, 100).unwrap_err();
        assert_eq!(err, "Invalid fasta file format for targets");

        let err =
            GuidedAssemblerNa::read_targets_na_from_str(">acc\nACGTZ\n", 0.5, 100).unwrap_err();
        assert_eq!(err, "Invalid sequence in fasta file for targets");
    }

    #[test]
    fn test_guided_assembler_na_embedded_gt_is_sequence_until_newline() {
        let records = split_fasta_records_preserving_embedded_gt("acc\nAC>GT\n>next\nAAAA\n");
        assert_eq!(records, vec!["acc\nAC>GT\n", "next\nAAAA\n"]);
        assert_eq!(
            GuidedAssemblerNa::read_targets_na_from_str(">acc\nAC>GT\n", 1.0, 100).unwrap_err(),
            "Invalid sequence in fasta file for targets"
        );
    }

    #[test]
    fn test_guided_assembler_aa_read_targets_protein_mode() {
        let code = GeneticCode::new(1).unwrap();
        let targets = GuidedAssemblerAa::read_targets_aa_from_str(
            " \n>prot full name\nuarnDCQEGHILKMFPSTWYVBJZX*\n",
            0.5,
            100,
            &code,
            false,
        )
        .unwrap();

        let target = targets.get("prot").unwrap();
        assert_eq!(target.sequence, "XARNDCQEGHILKMFPSTWYVBXZX*");
        assert_eq!(target.min_len, 39);
    }

    #[test]
    fn test_guided_assembler_aa_read_targets_translate_na_mode() {
        let code = GeneticCode::new(1).unwrap();
        let targets = GuidedAssemblerAa::read_targets_aa_from_str(
            ">nucl\natggctnnntaa\n",
            1.0,
            100,
            &code,
            true,
        )
        .unwrap();

        let target = targets.get("nucl").unwrap();
        assert_eq!(target.sequence, "MAX*");
        assert_eq!(target.min_len, 12);
    }

    #[test]
    fn test_guided_assembler_aa_read_targets_rejects_bad_sequences() {
        let code = GeneticCode::new(1).unwrap();
        let protein_err =
            GuidedAssemblerAa::read_targets_aa_from_str(">prot\nO\n", 1.0, 100, &code, false)
                .unwrap_err();
        assert_eq!(protein_err, "Invalid sequence in fasta file for targets");

        let nuc_err =
            GuidedAssemblerAa::read_targets_aa_from_str(">nucl\nACGTZ\n", 1.0, 100, &code, true)
                .unwrap_err();
        assert_eq!(nuc_err, "Invalid sequence in fasta file for targets");
    }

    #[test]
    fn test_populate_na_target_words_uses_skesa_word_encoding() {
        let mut target = GuidedTarget::new("ACGTNNNCGTA".to_string(), 0);

        populate_na_target_words(&mut target, 4);

        assert_eq!(target.words.len(), 2);
        assert!(target.words.contains(&encode_skesa_nt_word("ACGT")));
        assert!(target.words.contains(&encode_skesa_nt_word("CGTA")));
    }

    #[test]
    fn test_populate_aa_target_words_expands_codons_and_starts() {
        let code = GeneticCode::new(1).unwrap();
        let mut target = GuidedTarget::new("MAZ".to_string(), 0);

        populate_aa_target_words(&mut target, 3, &code);

        let expected = code.starts().len() + code.codons_for('A').len();
        assert_eq!(target.words.len(), expected);
        assert!(target.words.contains(&encode_skesa_nt_word("ATG")));
        assert!(target.words.contains(&encode_skesa_nt_word("GCT")));
        assert!(
            !target.words.contains(&encode_skesa_nt_word("GAT")),
            "Z is skipped in the C++ target-word loop"
        );
    }

    #[test]
    fn test_reverse_complement_word_uses_skesa_encoding() {
        assert_eq!(
            reverse_complement_word(encode_skesa_nt_word("ACGT"), 4),
            encode_skesa_nt_word("ACGT")
        );
        assert_eq!(
            reverse_complement_word(encode_skesa_nt_word("AAGT"), 4),
            encode_skesa_nt_word("ACTT")
        );
    }

    #[test]
    fn test_find_target_kmers_na_filters_single_read_hits() {
        let graph = kmer_count_from_entries(4, &[("ACGT", 5), ("CGTG", 1)]);
        let mut target = GuidedTarget::new("ACGTGG".to_string(), 0);

        let discovery = find_target_kmers_na(&mut target, &graph, 4, 2, 1, 1, 0, 100, 0.1, None);

        assert_eq!(target.sequence, "ACGTGG");
        assert_eq!(discovery.target_kmers.len(), 1);
        assert_eq!(
            discovery
                .target_kmers
                .get(&Kmer::from_kmer_str("ACGT"))
                .copied(),
            Some(0)
        );
    }

    #[test]
    fn test_find_target_kmers_na_uses_graph_hash_buckets() {
        let hash_graph = kmer_count_from_entries(4, &[("ACGT", 5), ("CGTG", 3), ("GGGG", 4)]);
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 4,
            word_size: 2,
            min_count: 1,
            kmer_complexity: 100,
            fraction: 0.1,
            ..GuidedAssemblerConfig::default()
        };
        let mut assembler = GuidedAssembler::new(config, hash_graph).unwrap();
        assembler.create_graph_hash();

        let mut hash_target = GuidedTarget::new("ACGTGG".to_string(), 0);
        let hashed = find_target_kmers_na(
            &mut hash_target,
            &assembler.graph,
            4,
            2,
            1,
            1,
            0,
            100,
            0.1,
            Some(&assembler.kmer_hash),
        );

        assert_eq!(hash_target.sequence, "ACGTGG");
        assert_eq!(hashed.target_kmers.len(), 1);
        assert_eq!(
            hashed
                .target_kmers
                .get(&Kmer::from_kmer_str("ACGT"))
                .copied(),
            Some(0)
        );
        assert!(!hashed
            .target_kmers
            .contains_key(&Kmer::from_kmer_str("CGTG")));
        assert!(!hashed
            .target_kmers
            .contains_key(&Kmer::from_kmer_str("CACG")));
        assert!(hashed.periodic_points.is_empty());
        assert_eq!(hashed.simplified_bases, 0);
    }

    #[test]
    fn test_find_target_kmers_na_removes_periodic_positions() {
        let graph = kmer_count_from_entries(4, &[("ACGT", 5)]);
        let mut target = GuidedTarget::new("ACGTACGT".to_string(), 0);

        let discovery = find_target_kmers_na(&mut target, &graph, 4, 2, 1, 1, 0, 100, 0.1, None);

        assert!(discovery.target_kmers.is_empty());
        assert!(discovery.periodic_points.contains(&0));
        assert!(discovery.periodic_points.contains(&4));
    }

    #[test]
    fn test_find_target_kmers_na_masks_complex_positions() {
        let graph = kmer_count_from_entries(4, &[("ACGT", 5)]);
        let mut target = GuidedTarget::new("ACGTGG".to_string(), 0);

        let discovery = find_target_kmers_na(&mut target, &graph, 4, 2, 1, 1, 0, 1, 0.1, None);

        assert_eq!(target.sequence, "NNNNGG");
        assert_eq!(discovery.simplified_bases, 4);
        assert!(discovery.target_kmers.is_empty());
    }

    #[test]
    fn test_select_next_seed_na_uses_cpp_tie_breaks() {
        let graph = kmer_count_from_entries(4, &[("TTTT", 5), ("AAAA", 9), ("CCCC", 7)]);
        let mut target_kmers = BTreeMap::new();
        target_kmers.insert(Kmer::from_kmer_str("TTTT"), 3);
        target_kmers.insert(Kmer::from_kmer_str("AAAA"), 3);
        target_kmers.insert(Kmer::from_kmer_str("CCCC"), 2);

        let selected = select_next_seed_na(&target_kmers, &graph, 4).unwrap();

        assert_eq!(selected.0.to_kmer_string(4), "CCCC");
        assert_eq!(selected.1, 2);

        target_kmers.remove(&Kmer::from_kmer_str("CCCC"));
        let selected = select_next_seed_na(&target_kmers, &graph, 4).unwrap();
        assert_eq!(
            selected.0.to_kmer_string(4),
            "AAAA",
            "same target position chooses higher abundance before sequence order"
        );
    }

    #[test]
    fn test_select_next_seed_na_n_uses_cpp_tie_breaks() {
        let graph = kmer_count_from_entries(4, &[("TTTT", 5), ("AAAA", 9), ("CCCC", 7)]);
        let mut target_kmers = kmer_n_hash_map_with_capacity(3);
        target_kmers.insert(KmerN::<1>::from_kmer_str("TTTT"), 3);
        target_kmers.insert(KmerN::<1>::from_kmer_str("AAAA"), 3);
        target_kmers.insert(KmerN::<1>::from_kmer_str("CCCC"), 2);

        let selected = select_next_seed_na_n(&target_kmers, &graph, 4).unwrap();

        assert_eq!(selected.0.to_kmer_string(4), "CCCC");
        assert_eq!(selected.1, 2);

        target_kmers.remove(&KmerN::<1>::from_kmer_str("CCCC"));
        let selected = select_next_seed_na_n(&target_kmers, &graph, 4).unwrap();
        assert_eq!(
            selected.0.to_kmer_string(4),
            "AAAA",
            "same target position chooses higher abundance before sequence order"
        );
    }

    #[test]
    fn test_guided_kmer_successors_returns_primary_fork_info() {
        let graph = kmer_graph_from_reads(3, &["AAAC", "AAAG", "GTTT", "CTTT"]);
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            min_count: 1,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let path = GuidedPathNa::new_with_successors(
            Kmer::from_kmer_str("AAA"),
            0,
            0,
            false,
            "AAC".to_string(),
            0,
            dna_delta(1, -1),
            3,
            1,
            100,
            0.25,
            0,
            "AAA".to_string(),
            3,
            |core| guided_kmer_successors(&graph, None, &config, core),
        );

        assert_eq!(path.core.edges.len(), 2);
        assert_ne!(path.core.branch.is_fork & GUIDED_RIGHT_FORK, 0);
    }

    #[test]
    fn test_guided_kmer_successors_secondary_fallback_sets_secondary_fork_info() {
        let graph = kmer_count_from_entries(4, &[("AAAA", 1)]);
        let secondary_graph = kmer_count_from_entries(
            3,
            &[
                (
                    "AAA",
                    (1_u64 << (32 + 0)) | (1_u64 << (32 + 1)) | (1_u64 << (32 + 6)) | 3,
                ),
                (
                    "AAC",
                    (1_u64 << (32 + 1))
                        | (1_u64 << (32 + 2))
                        | (1_u64 << (32 + 5))
                        | (1_u64 << (32 + 6))
                        | 3,
                ),
                ("GAA", 3),
                ("TTC", 3),
            ],
        );
        let config = GuidedAssemblerConfig {
            kmer_len: 4,
            secondary_kmer_len: 3,
            min_count: 2,
            secondary_kmer_threshold: 2,
            kmer_complexity: 10_000,
            graph_is_stranded: false,
            ..GuidedAssemblerConfig::default()
        };
        let mut path = GuidedPathNa::new_with_successors(
            Kmer::from_kmer_str("AAAA"),
            0,
            0,
            false,
            "ACG".to_string(),
            0,
            dna_delta(1, -1),
            3,
            1,
            100,
            0.25,
            config.secondary_kmer_threshold,
            "AAAA".to_string(),
            config.kmer_len,
            |core| guided_kmer_successors(&graph, Some(&secondary_graph), &config, core),
        );
        path.core.assembled_seq = "AAAA"
            .chars()
            .map(|nt| crate::guided_path::PathBaseKmer {
                base: crate::guided_path::PathBase {
                    fork: GUIDED_NO_FORK,
                    nt,
                },
                node: Kmer::from_kmer_str("AAAA"),
            })
            .collect();
        path.core.branch.na = 4;
        path.core.branch.max_pos_a = 3;
        path.core.branch.max_pos_b = 2;
        path.core.branch.node = Kmer::from_kmer_str("AAAA");

        let (neighbors, fork) =
            guided_kmer_successors(&graph, Some(&secondary_graph), &config, &path.core);
        assert_ne!(fork & GUIDED_LEFT_FORK, 0);
        assert_ne!(fork & GUIDED_SECONDARY_KMER, 0);
        assert_eq!(
            neighbors
                .iter()
                .map(|edge| edge.node.to_kmer_string(config.kmer_len))
                .collect::<Vec<_>>(),
            vec!["AAAA".to_string(), "AAAC".to_string()]
        );
    }

    #[test]
    fn test_score_seed_boundary_na_exact_seed_is_accepted_without_penalty() {
        let boundary = score_seed_boundary_na("ACGT", "TTACGTAA", 2, 4, 1, 1);

        assert_eq!(boundary, SeedBoundary::default());
        assert!(boundary.accepted_for_kmer_len(4));
    }

    #[test]
    fn test_score_seed_boundary_na_clips_terminal_mismatches() {
        let boundary = score_seed_boundary_na("ACGT", "TTTCGA", 2, 4, 2, 1);

        assert_eq!(boundary.left_not_aligned, 1);
        assert_eq!(boundary.left_penalty, 1);
        assert_eq!(boundary.right_not_aligned, 1);
        assert_eq!(boundary.right_penalty, 1);
        assert!(boundary.accepted_for_kmer_len(4));
    }

    #[test]
    fn test_score_seed_boundary_na_rejects_seed_when_clip_exceeds_half_kmer() {
        let boundary = score_seed_boundary_na("ACGT", "TTTTTT", 2, 4, 1, 2);

        assert_eq!(boundary.left_not_aligned, 3);
        assert_eq!(boundary.right_not_aligned, 4);
        assert!(!boundary.accepted_for_kmer_len(4));
    }

    #[test]
    fn test_prepare_seed_extension_na_builds_cpp_extender_inputs() {
        let plan = prepare_seed_extension_na("ACGT", "ARYACGTTC", 3, 4, 1, 1).unwrap();

        assert_eq!(plan.left_target, "RYT");
        assert_eq!(plan.right_target, "TC");
        assert_eq!(plan.left_remaining_len, 2);
        assert_eq!(plan.right_left_len, 3);
        assert!(plan.needs_left_extension());
        assert!(plan.needs_right_extension());
    }

    #[test]
    fn test_prepare_seed_extension_na_rejects_bad_boundary() {
        assert!(prepare_seed_extension_na("ACGT", "TTTTTT", 2, 4, 1, 2).is_none());
    }

    #[test]
    fn test_find_target_kmers_aa_filters_single_read_hits() {
        let code = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("GCT", 1)]);
        let mut target = GuidedTarget::new("MA".to_string(), 0);

        let discovery = find_target_kmers_aa(
            &mut target,
            &graph,
            3,
            3,
            100,
            0.1,
            &code,
            &blosum.matrix,
            None,
        );

        assert_eq!(target.sequence, "MA");
        assert_eq!(discovery.target_kmers.len(), 1);
        assert_eq!(
            discovery
                .target_kmers
                .get(&Kmer::from_kmer_str("ATG"))
                .copied(),
            Some(0)
        );
    }

    #[test]
    fn test_find_target_kmers_aa_hash_matches_direct_scan() {
        let code = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("GCT", 3), ("AAA", 4)]);
        let hash_graph = kmer_count_from_entries(3, &[("ATG", 5), ("GCT", 3), ("AAA", 4)]);
        let config = GuidedAssemblerConfig {
            kmer_len: 3,
            secondary_kmer_len: 3,
            word_size: 3,
            min_count: 1,
            kmer_complexity: 100,
            fraction: 0.1,
            ..GuidedAssemblerConfig::default()
        };
        let mut assembler = GuidedAssembler::new(config, hash_graph).unwrap();
        assembler.create_graph_hash();

        let mut direct_target = GuidedTarget::new("MA".to_string(), 0);
        let mut hash_target = GuidedTarget::new("MA".to_string(), 0);
        let direct = find_target_kmers_aa(
            &mut direct_target,
            &graph,
            3,
            3,
            100,
            0.1,
            &code,
            &blosum.matrix,
            None,
        );
        let hashed = find_target_kmers_aa(
            &mut hash_target,
            &assembler.graph,
            3,
            3,
            100,
            0.1,
            &code,
            &blosum.matrix,
            Some(&assembler.kmer_hash),
        );

        assert_eq!(hash_target.sequence, direct_target.sequence);
        assert_eq!(hashed.target_kmers, direct.target_kmers);
        assert_eq!(hashed.periodic_points, direct.periodic_points);
        assert_eq!(hashed.simplified_bases, direct.simplified_bases);
    }

    #[test]
    #[ignore = "diagnostic for SAUTE-prot standard fixture seed extension"]
    fn test_saute_prot_standard_fixture_seed_passes_check_seed() {
        let target = "MAELKRAGKFADLYERPLGNAFKEGLP";
        let reads = [
            "ATGGCTGAACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCC",
            "ACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTA",
            "GTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTC",
            "AAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTCAAAGAAGG",
            "ATGGCTGAACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCC",
            "ACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTA",
            "GTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTC",
            "AAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTCAAAGAAGG",
            "ATGGCTGAACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCC",
            "ACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTA",
            "GTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTC",
            "AAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTCAAAGAAGG",
            "ATGGCTGAACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCC",
            "ACTGAAACGTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTA",
            "GTGCTGGTAAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTC",
            "AAATTTGCCGATCTGTACGAACGTCCGTTAGGTAACGCCTTCAAAGAAGG",
        ];
        let code = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let config = GuidedAssemblerConfig {
            kmer_len: 21,
            secondary_kmer_len: 21,
            word_size: 12,
            min_count: 2,
            kmer_complexity: 2000,
            fraction: 0.05,
            graph_is_stranded: true,
            gap_open: 11,
            gap_extend: 1,
            drop_off: 300,
            ..GuidedAssemblerConfig::default()
        };
        let mut read_pairs = read_pairs_from_unpaired(&reads);
        let mut assembler = GuidedAssembler::from_reads(config, &mut read_pairs, 32).unwrap();
        assembler.create_graph_hash();
        let mut hash_target = GuidedTarget::new(target.to_string(), target.len() * 3 / 2);
        let discovery = find_target_kmers_aa(
            &mut hash_target,
            &assembler.graph,
            assembler.config.kmer_len,
            assembler.config.word_size,
            assembler.config.kmer_complexity,
            assembler.config.fraction,
            &code,
            &blosum.matrix,
            Some(&assembler.kmer_hash),
        );
        assert!(
            !discovery.target_kmers.is_empty(),
            "hash-backed scan should find protein fixture seeds"
        );
        let (seed, pos) = select_next_seed_aa(
            &discovery.target_kmers,
            &assembler.graph,
            assembler.config.kmer_len,
            discovery.target_len,
        )
        .expect("protein fixture should expose a selected seed");
        let mut guided_graph = GuidedGraph::new_with_secondary_kmer_len(
            assembler.config.kmer_len,
            assembler.config.secondary_kmer_len,
        );
        guided_graph.set_target("protein1");
        let mut target_kmers = discovery.target_kmers;
        target_kmers.remove(&seed);
        let stats = assemble_seed_aa_with_base(
            &assembler,
            &mut guided_graph,
            &mut target_kmers,
            seed,
            pos,
            target,
            &code,
            false,
            -25,
        )
        .expect("selected protein fixture seed should assemble");
        assert!(
            stats.assembled_len > 0 || !guided_graph.get_gfa_graph().is_empty(),
            "selected protein fixture seed should produce guided graph content"
        );
        let mut target_words_target = GuidedTarget::new(target.to_string(), target.len() * 3 / 2);
        populate_aa_target_words(&mut target_words_target, assembler.config.word_size, &code);
        let raw_gfa = guided_graph.get_gfa_graph();
        assert!(
            !raw_gfa.is_empty(),
            "protein fixture raw GFA should be non-empty"
        );
        let raw_lengths: Vec<(usize, i32, i32, i32)> = raw_gfa
            .segments
            .iter()
            .map(|segment| {
                let segment = segment.lock().expect("GFA segment mutex poisoned");
                (
                    segment.len(),
                    segment.left_len,
                    segment.right_len,
                    segment.left_len + segment.len() as i32 + segment.right_len,
                )
            })
            .collect();
        let graphs = postprocess_guided_gfa(
            raw_gfa,
            &assembler,
            target_words_target.min_len,
            &target_words_target.words,
        );
        assert!(
            !graphs.is_empty(),
            "protein fixture guided graph should survive postprocess; seed: {} pos: {pos}, stats: {:?}, raw lengths: {raw_lengths:?}, min_len: {}",
            seed.to_kmer_string(assembler.config.kmer_len),
            stats,
            target_words_target.min_len
        );
        let mut results = graphs
            .into_iter()
            .map(|graph| GuidedAssemblyResult {
                accession: "protein1".to_string(),
                graph,
                seed_count: 1,
                stats: stats.clone(),
            })
            .collect::<Vec<_>>();
        translate_results_to_aa_with_base(&assembler, &code, false, &mut results);
        assert!(
            results.iter().any(|result| !result.graph.is_empty()),
            "protein fixture graph should survive TranslateToAA"
        );
    }

    #[test]
    fn test_find_target_kmers_aa_removes_periodic_positions() {
        let code = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let graph = kmer_count_from_entries(3, &[("ATG", 5)]);
        let mut target = GuidedTarget::new("MM".to_string(), 0);

        let discovery = find_target_kmers_aa(
            &mut target,
            &graph,
            3,
            3,
            100,
            0.1,
            &code,
            &blosum.matrix,
            None,
        );

        assert!(discovery.target_kmers.is_empty());
        assert!(discovery.periodic_points.contains(&0));
        assert!(discovery.periodic_points.contains(&1));
    }

    #[test]
    fn test_find_target_kmers_aa_masks_complex_positions() {
        let code = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let graph = kmer_count_from_entries(3, &[("ATG", 5)]);
        let mut target = GuidedTarget::new("MA".to_string(), 0);

        let discovery = find_target_kmers_aa(
            &mut target,
            &graph,
            3,
            3,
            1,
            0.1,
            &code,
            &blosum.matrix,
            None,
        );

        assert_eq!(target.sequence, "XA");
        assert_eq!(discovery.simplified_bases, 1);
        assert!(discovery.target_kmers.is_empty());
    }

    #[test]
    fn test_select_next_seed_aa_prefers_center_then_abundance() {
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("GCT", 8), ("AAA", 7)]);
        let mut target_kmers = BTreeMap::new();
        target_kmers.insert(Kmer::from_kmer_str("ATG"), 0);
        target_kmers.insert(Kmer::from_kmer_str("GCT"), 2);
        target_kmers.insert(Kmer::from_kmer_str("AAA"), 4);

        let selected = select_next_seed_aa(&target_kmers, &graph, 3, 7).unwrap();
        assert_eq!(selected.0.to_kmer_string(3), "GCT");
        assert_eq!(selected.1, 2);

        target_kmers.remove(&Kmer::from_kmer_str("GCT"));
        let selected = select_next_seed_aa(&target_kmers, &graph, 3, 7).unwrap();
        assert_eq!(
            selected.0.to_kmer_string(3),
            "AAA",
            "same center distance chooses higher abundance before sequence order"
        );
    }

    #[test]
    fn test_select_next_seed_aa_n_matches_runtime_order() {
        let graph = kmer_count_from_entries(3, &[("ATG", 5), ("GCT", 8), ("AAA", 7)]);
        let mut runtime_kmers = BTreeMap::new();
        runtime_kmers.insert(Kmer::from_kmer_str("ATG"), 0);
        runtime_kmers.insert(Kmer::from_kmer_str("GCT"), 2);
        runtime_kmers.insert(Kmer::from_kmer_str("AAA"), 4);
        let mut compact_kmers = kmer_n_hash_map_with_capacity(3);
        compact_kmers.insert(KmerN::<1>::from_kmer_str("ATG"), 0);
        compact_kmers.insert(KmerN::<1>::from_kmer_str("GCT"), 2);
        compact_kmers.insert(KmerN::<1>::from_kmer_str("AAA"), 4);

        let runtime = select_next_seed_aa(&runtime_kmers, &graph, 3, 7).unwrap();
        let compact = select_next_seed_aa_n(&compact_kmers, &graph, 3, 7).unwrap();
        assert_eq!(compact.0.to_kmer_string(3), runtime.0.to_kmer_string(3));
        assert_eq!(compact.1, runtime.1);

        compact_kmers.remove(&KmerN::<1>::from_kmer_str("GCT"));
        let selected = select_next_seed_aa_n(&compact_kmers, &graph, 3, 7).unwrap();
        assert_eq!(
            selected.0.to_kmer_string(3),
            "AAA",
            "compact path keeps runtime/C++ tie-break order"
        );
    }

    #[test]
    fn test_select_next_seed_aa_uses_upstream_nucleotide_kmer_center() {
        let graph =
            kmer_count_from_entries(9, &[("ATGATGATG", 5), ("GCTGCTGCT", 99), ("AAAAAAAAC", 98)]);
        let mut target_kmers = BTreeMap::new();
        target_kmers.insert(Kmer::from_kmer_str("ATGATGATG"), 0);
        target_kmers.insert(Kmer::from_kmer_str("GCTGCTGCT"), 2);
        target_kmers.insert(Kmer::from_kmer_str("AAAAAAAAC"), 4);

        let selected = select_next_seed_aa(&target_kmers, &graph, 9, 8).unwrap();
        assert_eq!(selected.0.to_kmer_string(9), "ATGATGATG");
        assert_eq!(selected.1, 0);
    }

    #[test]
    fn test_score_seed_boundary_aa_uses_codon_scaled_clip_lengths() {
        let blosum = SMatrix::new_blosum62();
        let boundary = score_seed_boundary_aa("MA", "RA", 0, 6, &blosum.matrix);

        assert_eq!(boundary.left_not_aligned, 3);
        assert_eq!(boundary.left_penalty, 1);
        assert_eq!(boundary.right_not_aligned, 0);
        assert_eq!(boundary.right_penalty, 0);
        assert!(boundary.accepted_for_kmer_len(6));
    }

    #[test]
    fn test_score_seed_boundary_aa_rejects_excessive_terminal_clips() {
        let blosum = SMatrix::new_blosum62();
        let boundary = score_seed_boundary_aa("MA", "**", 0, 6, &blosum.matrix);

        assert_eq!(boundary.left_not_aligned, 6);
        assert_eq!(boundary.right_not_aligned, 6);
        assert!(!boundary.accepted_for_kmer_len(6));
    }

    #[test]
    fn test_prepare_seed_extension_aa_builds_cpp_extender_inputs() {
        let blosum = SMatrix::new_blosum62();
        let plan = prepare_seed_extension_aa("MA", "QRMAST", 2, 6, &blosum.matrix).unwrap();

        assert_eq!(plan.left_target, "RQ");
        assert_eq!(plan.right_target, "ST");
        assert_eq!(plan.left_remaining_len, 2);
        assert_eq!(plan.right_left_len, 2);
        assert!(plan.needs_left_extension());
        assert!(plan.needs_right_extension());
    }

    #[test]
    fn test_prepare_seed_extension_aa_rejects_bad_boundary() {
        let blosum = SMatrix::new_blosum62();
        assert!(prepare_seed_extension_aa("MA", "**", 0, 6, &blosum.matrix).is_none());
    }
}
