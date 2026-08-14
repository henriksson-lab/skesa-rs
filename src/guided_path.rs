//! Target-guided path extension helpers.
//!
//! This module still contains older simplified guided-extension helpers, but it
//! also holds the bottom-up SAUTE ports of the `guidedpath_naa.hpp` data structs
//! and shared `CGuidedPath` branch-stack state. The nucleotide/protein concrete
//! path states remain under active translation; see `SAUTE_TRANSLATION_PLAN.md`.

use crate::counter::KmerCount;
use crate::db_graph::{HashNode, SortedNode, Successor};
use crate::kmer::Kmer;

pub type GuidedForkFlags = i32;
pub const GUIDED_NO_FORK: GuidedForkFlags = crate::contig::fork_type::NO_FORK as i32;
pub const GUIDED_LEFT_FORK: GuidedForkFlags = crate::contig::fork_type::LEFT_FORK as i32;
pub const GUIDED_RIGHT_FORK: GuidedForkFlags = crate::contig::fork_type::RIGHT_FORK as i32;
pub const GUIDED_LEFT_BRANCH: GuidedForkFlags = crate::contig::fork_type::LEFT_BRANCH as i32;
pub const GUIDED_RIGHT_BRANCH: GuidedForkFlags = crate::contig::fork_type::RIGHT_BRANCH as i32;
pub const GUIDED_SECONDARY_KMER: GuidedForkFlags = crate::contig::fork_type::SECONDARY_KMER as i32;

/// Parameters for guided extension
pub struct GuidedParams {
    /// Match score
    pub match_score: i32,
    /// Mismatch penalty (negative)
    pub mismatch: i32,
    /// Gap open penalty (negative)
    pub gap_open: i32,
    /// Gap extend penalty (negative)
    pub gap_extend: i32,
    /// Score dropoff threshold (stop if score drops below max - dropoff)
    pub dropoff: i32,
    /// Maximum extension length
    pub max_len: usize,
    /// Minimum k-mer count for successors
    pub low_count: usize,
    /// Noise-to-signal ratio for fork filtering
    pub fraction: f64,
}

impl Default for GuidedParams {
    fn default() -> Self {
        GuidedParams {
            match_score: 1,
            mismatch: -1,
            gap_open: -3,
            gap_extend: -1,
            dropoff: 50,
            max_len: 100_000,
            low_count: 2,
            fraction: 0.1,
        }
    }
}

/// Result of a guided extension
pub struct GuidedExtensionResult {
    /// The assembled sequence
    pub sequence: Vec<char>,
    /// Best alignment score achieved
    pub best_score: i32,
    /// Position on target where best alignment ends
    pub target_pos: usize,
    /// Whether the extension reached the end of the target
    pub reached_target_end: bool,
}

/// Port of C++ `SBranch` from `guidedpath_naa.hpp`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Branch<N = SortedNode> {
    /// `m_sm`: best scores in previous assembled-sequence row.
    pub sm: Vec<i32>,
    /// `m_gapb`: best score with a target gap.
    pub gapb: Vec<i32>,
    /// `m_node`: last graph node.
    pub node: N,
    /// `m_na`: number of assembled bases considered by the DP.
    pub na: i32,
    /// `m_maxscore`: best score seen on this branch.
    pub max_score: i32,
    /// `m_maxposa`: assembled-sequence position of the best score.
    pub max_pos_a: i32,
    /// `m_maxposb`: target position of the best score.
    pub max_pos_b: i32,
    /// `m_jmin`: lower target interval evaluated from previous row results.
    pub j_min: i32,
    /// `m_jmax`: upper target interval evaluated from previous row results.
    pub j_max: i32,
    /// `m_isfork`: fork flags from `EForkType`.
    pub is_fork: i32,
}

impl<N> Branch<N> {
    pub fn new(
        node: N,
        sm: Vec<i32>,
        gapb: Vec<i32>,
        na: i32,
        max_score: i32,
        max_pos_a: i32,
        max_pos_b: i32,
        j_min: i32,
        j_max: i32,
        is_fork: i32,
    ) -> Self {
        Self {
            sm,
            gapb,
            node,
            na,
            max_score,
            max_pos_a,
            max_pos_b,
            j_min,
            j_max,
            is_fork,
        }
    }
}

/// Port of C++ `SBranchFS` from `guidedpath_naa.hpp`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct BranchFs<N = SortedNode> {
    /// `m_s`: best scores in the last four assembled-sequence rows.
    pub s: [Vec<i32>; 4],
    /// `m_gapb`: best gap scores in the last four assembled-sequence rows.
    pub gapb: [Vec<i32>; 4],
    /// `m_node`: last graph node.
    pub node: N,
    pub na: i32,
    pub max_score: i32,
    pub max_pos_a: i32,
    pub max_pos_b: i32,
    pub is_fork: i32,
}

impl<N> BranchFs<N> {
    pub fn new(
        node: N,
        s: [Vec<i32>; 4],
        gapb: [Vec<i32>; 4],
        na: i32,
        max_score: i32,
        max_pos_a: i32,
        max_pos_b: i32,
        is_fork: i32,
    ) -> Self {
        Self {
            s,
            gapb,
            node,
            na,
            max_score,
            max_pos_a,
            max_pos_b,
            is_fork,
        }
    }

    /// Port of `SBranchFS::Rotate`.
    pub fn rotate(&mut self) {
        self.s.rotate_right(1);
        self.gapb.rotate_right(1);
    }
}

/// Port of C++ `SPathBase`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathBase {
    /// `m_fork`: fork flags for this assembled base.
    pub fork: i32,
    /// `m_nt`: nucleotide character.
    pub nt: char,
}

impl PathBase {
    pub fn new(nt: char) -> Self {
        Self {
            fork: GUIDED_NO_FORK,
            nt,
        }
    }
}

impl Default for PathBase {
    fn default() -> Self {
        Self::new('\0')
    }
}

/// Port of C++ `SPathBaseKmer`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathBaseKmer<N = SortedNode> {
    pub base: PathBase,
    pub node: N,
}

impl<N> PathBaseKmer<N> {
    pub fn new(nt: char, node: N) -> Self {
        Self {
            base: PathBase::new(nt),
            node,
        }
    }
}

/// Port of C++ `SPathChunk`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct PathChunk {
    pub score: i32,
    pub target_len: i32,
    pub starting_shift: i32,
    pub not_aligned: i32,
    pub seq: Vec<PathBase>,
}

impl Default for PathChunk {
    fn default() -> Self {
        Self {
            score: i32::MIN,
            target_len: 0,
            starting_shift: 0,
            // C++ leaves m_not_aligned uninitialized in the default
            // constructor; Rust uses zero and callers should overwrite it
            // before semantic use.
            not_aligned: 0,
            seq: Vec::new(),
        }
    }
}

pub trait GuidedNode {
    fn is_valid(&self) -> bool;
}

impl GuidedNode for SortedNode {
    fn is_valid(&self) -> bool {
        SortedNode::is_valid(self)
    }
}

impl GuidedNode for HashNode {
    fn is_valid(&self) -> bool {
        HashNode::is_valid(self)
    }
}

pub trait GuidedBranch<N>: Clone {
    fn node(&self) -> &N;
    fn set_node(&mut self, node: N);
    fn na(&self) -> i32;
    fn max_score(&self) -> i32;
    fn max_pos_a(&self) -> i32;
    fn max_pos_b(&self) -> i32;
    fn is_fork(&self) -> i32;
    fn set_is_fork(&mut self, is_fork: i32);
}

impl<N: Clone> GuidedBranch<N> for Branch<N> {
    fn node(&self) -> &N {
        &self.node
    }

    fn set_node(&mut self, node: N) {
        self.node = node;
    }

    fn na(&self) -> i32 {
        self.na
    }

    fn max_score(&self) -> i32 {
        self.max_score
    }

    fn max_pos_a(&self) -> i32 {
        self.max_pos_a
    }

    fn max_pos_b(&self) -> i32 {
        self.max_pos_b
    }

    fn is_fork(&self) -> i32 {
        self.is_fork
    }

    fn set_is_fork(&mut self, is_fork: i32) {
        self.is_fork = is_fork;
    }
}

impl<N: Clone> GuidedBranch<N> for BranchFs<N> {
    fn node(&self) -> &N {
        &self.node
    }

    fn set_node(&mut self, node: N) {
        self.node = node;
    }

    fn na(&self) -> i32 {
        self.na
    }

    fn max_score(&self) -> i32 {
        self.max_score
    }

    fn max_pos_a(&self) -> i32 {
        self.max_pos_a
    }

    fn max_pos_b(&self) -> i32 {
        self.max_pos_b
    }

    fn is_fork(&self) -> i32 {
        self.is_fork
    }

    fn set_is_fork(&mut self, is_fork: i32) {
        self.is_fork = is_fork;
    }
}

/// Shared branch-stack state for C++ `CGuidedPath`.
#[derive(Clone, Debug)]
pub struct GuidedPath<B, N = SortedNode> {
    pub branch: B,
    pub assembled_seq: Vec<PathBaseKmer<N>>,
    pub target_extension: String,
    pub position_on_target: i32,
    pub forks: Vec<(B, i32)>,
    pub edges: Vec<Successor<N>>,
    pub fork_count: i32,
    pub aligned_fork_count: i32,
    pub path_end: bool,
    pub num: i32,
    pub starting_shift: i32,
    pub initial_penalty: i32,
    pub initial_not_aligned: i32,
    pub negative_limit: i32,
    pub protect_ends: bool,
    pub anchor_frac: f64,
    pub rho: i32,
    pub sigma: i32,
    pub dropoff: i32,
    pub is_prot: bool,
    pub initial_node: String,
    pub secondary_kmer_threshold: i32,
    pub kmer_len: usize,
}

impl<B, N> GuidedPath<B, N>
where
    B: GuidedBranch<N>,
    N: Clone + GuidedNode,
{
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        branch: B,
        target_extension: String,
        position_on_target: i32,
        initial_penalty: i32,
        initial_not_aligned: i32,
        protect_ends: bool,
        anchor_frac: f64,
        rho: i32,
        sigma: i32,
        dropoff: i32,
        initial_node: String,
        secondary_kmer_threshold: i32,
        kmer_len: usize,
    ) -> Self {
        Self {
            branch,
            assembled_seq: Vec::new(),
            target_extension,
            position_on_target,
            forks: Vec::new(),
            edges: Vec::new(),
            fork_count: 0,
            aligned_fork_count: 0,
            path_end: false,
            num: 0,
            starting_shift: 0,
            initial_penalty,
            initial_not_aligned,
            negative_limit: 0,
            protect_ends,
            anchor_frac,
            rho,
            sigma,
            dropoff,
            is_prot: false,
            initial_node,
            secondary_kmer_threshold,
            kmer_len,
        }
    }

    /// Port of the shared part of C++ `CGuidedPath::ProcessNextEdge`.
    ///
    /// The concrete nucleotide/protein/frameshift `AddOneBase` implementations
    /// are translated in SAUTE-004/005/006 and supplied here as `add_one_base`.
    pub fn process_next_edge_with<A, S>(&mut self, mut add_one_base: A, mut successors: S) -> bool
    where
        A: FnMut(&mut Self, &Successor<N>) -> bool,
        S: FnMut(&Self) -> (Vec<Successor<N>>, i32),
    {
        if self.edges.is_empty() {
            return false;
        }

        self.num += 1;

        if self.path_end {
            self.delete_last_branch();
        }

        let Some(edge) = self.edges.last().cloned() else {
            return false;
        };

        self.branch.set_node(edge.node.clone());
        self.path_end = !add_one_base(self, &edge)
            || self.branch.max_pos_b() == self.target_extension.len() as i32 - 1;
        self.edges.pop();
        self.branch.set_is_fork(GUIDED_NO_FORK);

        let (neighbors, fork_info) = successors(self);
        if neighbors.is_empty() {
            self.path_end = true;
        } else {
            self.branch.set_is_fork(self.branch.is_fork() | fork_info);
        }

        if self.path_end {
            return true;
        }

        for neighbor in neighbors.iter().rev() {
            self.edges.push(neighbor.clone());
        }
        if neighbors.len() > 1 {
            let fcount = neighbors.len() as i32 - 1;
            self.forks.push((self.branch.clone(), fcount));
            self.fork_count += 1;
            if self.not_aligned() < self.kmer_len as i32 {
                self.aligned_fork_count += 1;
            }
        }

        true
    }

    /// Port of `CGuidedPath::DeleteNotAlignedForks`.
    pub fn delete_not_aligned_forks(&mut self, starting_shift: i32) {
        while self
            .forks
            .last()
            .is_some_and(|(branch, _)| branch.na() > starting_shift)
        {
            let neighbors_num = self.forks.last().map(|(_, n)| *n).unwrap_or(0);
            for _ in 0..neighbors_num {
                self.edges.pop();
            }
            self.forks.pop();
        }

        self.restore_top_fork_or_clear();
    }

    /// Port of `CGuidedPath::DeleteLastBranch`.
    pub fn delete_last_branch(&mut self) {
        if self.edges.is_empty() {
            return;
        }

        if !self.path_end {
            let mut neighbors_num = 1;
            if self
                .forks
                .last()
                .is_some_and(|(branch, _)| branch.na() == self.branch.na())
            {
                neighbors_num += self.forks.last().map(|(_, n)| *n).unwrap_or(0);
                self.forks.pop();
            }
            for _ in 0..neighbors_num {
                self.edges.pop();
            }
        }

        self.restore_top_fork_or_clear();
    }

    fn restore_top_fork_or_clear(&mut self) {
        if let Some((branch, remaining)) = self.forks.last_mut() {
            self.path_end = false;
            self.branch = branch.clone();
            let branch_na = self.branch.na().max(0) as usize;
            self.assembled_seq.truncate(branch_na);
            self.starting_shift = self.branch.na();
            *remaining -= 1;
            if *remaining == 0 {
                self.forks.pop();
            }
        } else {
            self.assembled_seq.clear();
        }
    }

    /// Port of `CGuidedPath::GetBestPart`.
    pub fn get_best_part(&self) -> PathChunk {
        let mut chunk = PathChunk {
            score: self.branch.max_score(),
            target_len: self.branch.max_pos_b() + 1,
            starting_shift: self.starting_shift,
            not_aligned: if self.branch.max_score() == 0 {
                self.initial_not_aligned
            } else {
                0
            },
            seq: Vec::new(),
        };
        let end = (self.branch.max_pos_a() + 1)
            .max(0)
            .min(self.assembled_seq.len() as i32) as usize;
        chunk.seq.extend(
            self.assembled_seq[..end]
                .iter()
                .map(|base_kmer| base_kmer.base.clone()),
        );
        chunk
    }

    /// Port of `CGuidedPath::GetLastSegment`.
    pub fn get_last_segment(&self) -> PathChunk {
        let mut not_aligned = self.branch.na() - 1 - self.branch.max_pos_a();
        if self.branch.max_score() == 0 {
            not_aligned += self.initial_not_aligned;
        }
        let start = self
            .starting_shift
            .max(0)
            .min(self.assembled_seq.len() as i32) as usize;
        PathChunk {
            score: self.branch.max_score(),
            target_len: self.branch.max_pos_b() + 1,
            starting_shift: self.starting_shift,
            not_aligned,
            seq: self.assembled_seq[start..]
                .iter()
                .map(|base_kmer| base_kmer.base.clone())
                .collect(),
        }
    }

    /// Port of `CGuidedPath::SolidKmer`.
    pub fn solid_kmer(&self) -> bool {
        self.branch.node().is_valid()
            && self.branch.na() >= self.kmer_len as i32
            && ((self.branch.na() - 1 - self.branch.max_pos_a()) as f64)
                < self.anchor_frac * self.kmer_len as f64
    }

    pub fn starting_shift(&self) -> i32 {
        self.starting_shift
    }

    pub fn get_max_pos(&self) -> i32 {
        self.branch.max_pos_b()
    }

    pub fn last_step_node(&self) -> &N {
        self.branch.node()
    }

    pub fn assembled_seq_length(&self) -> i32 {
        self.assembled_seq.len() as i32
    }

    pub fn not_aligned(&self) -> i32 {
        let mut not_aligned = self.branch.na() - 1 - self.branch.max_pos_a();
        if self.branch.max_score() == 0 {
            not_aligned += self.initial_not_aligned;
        }
        not_aligned
    }

    pub fn assembled_seq(&self) -> &[PathBaseKmer<N>] {
        &self.assembled_seq
    }

    pub fn path_end(&self) -> bool {
        self.path_end
    }

    pub fn num(&self) -> i32 {
        self.num
    }

    pub fn fork_count(&self) -> i32 {
        self.fork_count
    }

    pub fn aligned_fork_count(&self) -> i32 {
        self.aligned_fork_count
    }
}

/// Nucleotide specialization of C++ `CGuidedPathNA`.
#[derive(Clone, Debug)]
pub struct GuidedPathNa<N = SortedNode> {
    pub core: GuidedPath<Branch<N>, N>,
    pub delta: [[i8; 256]; 256],
}

impl<N> GuidedPathNa<N>
where
    N: Clone + GuidedNode,
{
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_successors<S>(
        initial_node: N,
        initial_penalty: i32,
        initial_not_aligned: i32,
        protect_ends: bool,
        target_extension: String,
        position_on_target: i32,
        delta: [[i8; 256]; 256],
        gapopen: i32,
        gapextend: i32,
        dropoff: i32,
        anchor_frac: f64,
        secondary_kmer_threshold: i32,
        initial_node_seq: String,
        kmer_len: usize,
        mut initial_successors: S,
    ) -> Self
    where
        S: FnMut(&GuidedPath<Branch<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let bignegative = i32::MIN / 2;
        let nb = target_extension.len();
        let mut sm = vec![bignegative; nb + 1];
        let gapb = vec![bignegative; nb + 1];
        let mut j_max = nb as i32 - 1;

        sm[0] = 0;
        if nb >= 1 {
            sm[1] = -gapopen - gapextend;
            let mut i = 2usize;
            while i <= nb && sm[i - 1] - gapextend > -2 * dropoff {
                sm[i] = sm[i - 1] - gapextend;
                j_max = (nb as i32 - 1).min(i as i32);
                i += 1;
            }
        }

        let branch = Branch::new(
            initial_node,
            sm,
            gapb,
            0,
            0,
            -1,
            -1,
            0,
            j_max,
            GUIDED_NO_FORK,
        );
        let mut core = GuidedPath::new(
            branch,
            target_extension,
            position_on_target,
            initial_penalty,
            initial_not_aligned,
            protect_ends,
            anchor_frac,
            gapopen,
            gapextend,
            dropoff,
            initial_node_seq,
            secondary_kmer_threshold,
            kmer_len,
        );
        core.negative_limit = (delta[b'A' as usize][b'C' as usize] as i32 * kmer_len as i32)
            .min(-gapopen - gapextend * kmer_len as i32);

        if core.branch.node.is_valid() {
            let (neighbors, fork_info) = initial_successors(&core);
            if !neighbors.is_empty() {
                core.branch.is_fork |= fork_info;
            }
            for neighbor in neighbors.iter() {
                core.edges.push(neighbor.clone());
            }
            if neighbors.len() > 1 {
                let fcount = neighbors.len() as i32 - 1;
                core.forks.push((core.branch.clone(), fcount));
                core.fork_count += 1;
                core.aligned_fork_count += 1;
            }
        }
        core.path_end = core.edges.is_empty();

        Self { core, delta }
    }

    pub fn process_next_edge_with<S>(&mut self, successors: S) -> bool
    where
        S: FnMut(&GuidedPath<Branch<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let delta = self.delta;
        self.core
            .process_next_edge_with(|core, edge| core.add_one_base_na(edge, &delta), successors)
    }

    pub fn add_one_base(&mut self, edge: &Successor<N>) -> bool {
        self.core.add_one_base_na(edge, &self.delta)
    }

    pub fn update_score(&mut self) -> bool {
        self.core.update_score_na(&self.delta)
    }
}

/// Protein specialization of C++ `CGuidedPathAA`.
#[derive(Clone, Debug)]
pub struct GuidedPathAa<N = SortedNode> {
    pub core: GuidedPath<Branch<N>, N>,
    pub delta: [[i8; 256]; 256],
    pub genetic_code: crate::genetic_code::GeneticCode,
    pub forward: bool,
}

impl<N> GuidedPathAa<N>
where
    N: Clone + GuidedNode,
{
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_successors<S>(
        initial_node: N,
        initial_penalty: i32,
        initial_not_aligned: i32,
        protect_ends: bool,
        target_extension: String,
        position_on_target: i32,
        delta: [[i8; 256]; 256],
        gapopen: i32,
        gapextend: i32,
        dropoff: i32,
        anchor_frac: f64,
        genetic_code: crate::genetic_code::GeneticCode,
        forward: bool,
        secondary_kmer_threshold: i32,
        initial_node_seq: String,
        kmer_len: usize,
        mut initial_successors: S,
    ) -> Self
    where
        S: FnMut(&GuidedPath<Branch<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let bignegative = i32::MIN / 2;
        let nb = target_extension.len();
        let mut sm = vec![bignegative; nb + 1];
        let gapb = vec![bignegative; nb + 1];

        sm[0] = 0;
        if nb >= 1 {
            sm[1] = -gapopen - gapextend;
            for i in 2..=nb {
                sm[i] = sm[i - 1] - gapextend;
            }
        }

        let branch = Branch::new(
            initial_node,
            sm,
            gapb,
            0,
            0,
            -1,
            -1,
            0,
            nb as i32 - 1,
            GUIDED_NO_FORK,
        );
        let mut core = GuidedPath::new(
            branch,
            target_extension,
            position_on_target,
            initial_penalty,
            initial_not_aligned,
            protect_ends,
            anchor_frac,
            gapopen,
            gapextend,
            dropoff,
            initial_node_seq,
            secondary_kmer_threshold,
            kmer_len,
        );
        core.is_prot = true;
        let min_element = delta
            .iter()
            .enumerate()
            .flat_map(|(i, row)| row[..i].iter())
            .copied()
            .min()
            .unwrap_or(i8::MAX) as i32;
        core.negative_limit =
            (min_element * kmer_len as i32).min(-gapopen - gapextend * kmer_len as i32);

        if core.branch.node.is_valid() {
            let (neighbors, fork_info) = initial_successors(&core);
            if !neighbors.is_empty() {
                core.branch.is_fork |= fork_info;
            }
            for neighbor in neighbors.iter() {
                core.edges.push(neighbor.clone());
            }
            if neighbors.len() > 1 {
                let fcount = neighbors.len() as i32 - 1;
                core.forks.push((core.branch.clone(), fcount));
                core.fork_count += 1;
                core.aligned_fork_count += 1;
            }
        }
        core.path_end = core.edges.is_empty();

        Self {
            core,
            delta,
            genetic_code,
            forward,
        }
    }

    pub fn process_next_edge_with<S>(&mut self, successors: S) -> bool
    where
        S: FnMut(&GuidedPath<Branch<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let delta = self.delta;
        let genetic_code = self.genetic_code.clone();
        let forward = self.forward;
        self.core.process_next_edge_with(
            |core, edge| core.add_one_base_aa(edge, &delta, &genetic_code, forward),
            successors,
        )
    }

    pub fn add_one_base(&mut self, edge: &Successor<N>) -> bool {
        self.core
            .add_one_base_aa(edge, &self.delta, &self.genetic_code, self.forward)
    }

    pub fn update_score(&mut self) -> bool {
        self.core
            .update_score_aa(&self.delta, &self.genetic_code, self.forward)
    }
}

/// Frameshift-aware protein specialization of C++ `CGuidedPathFS`.
#[derive(Clone, Debug)]
pub struct GuidedPathFs<N = SortedNode> {
    pub core: GuidedPath<BranchFs<N>, N>,
    pub delta: [[i8; 256]; 256],
    pub rho_fs: i32,
    pub genetic_code: crate::genetic_code::GeneticCode,
    pub forward: bool,
}

impl<N> GuidedPathFs<N>
where
    N: Clone + GuidedNode,
{
    #[allow(clippy::too_many_arguments)]
    pub fn new_with_successors<S>(
        initial_node: N,
        initial_penalty: i32,
        initial_not_aligned: i32,
        protect_ends: bool,
        target_extension: String,
        position_on_target: i32,
        delta: [[i8; 256]; 256],
        gapopen: i32,
        gapextend: i32,
        fsopen: i32,
        dropoff: i32,
        anchor_frac: f64,
        genetic_code: crate::genetic_code::GeneticCode,
        forward: bool,
        secondary_kmer_threshold: i32,
        initial_node_seq: String,
        kmer_len: usize,
        mut initial_successors: S,
    ) -> Self
    where
        S: FnMut(&GuidedPath<BranchFs<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let bignegative = i32::MIN / 2;
        let nb = target_extension.len();
        let mut s: [Vec<i32>; 4] = std::array::from_fn(|_| vec![bignegative; nb + 1]);
        let mut gapb: [Vec<i32>; 4] = std::array::from_fn(|_| vec![bignegative; nb + 1]);

        s[3][0] = -initial_penalty;
        if nb >= 1 {
            s[3][1] = s[3][0] - gapopen - gapextend;
            for i in 2..=nb {
                s[3][i] = s[3][i - 1] - gapextend;
            }
        }

        s[2][0] = -initial_penalty - fsopen - gapextend;
        if nb >= 1 {
            s[2][1] = s[2][0] - gapopen - gapextend;
            for i in 2..=nb {
                s[2][i] = s[2][i - 1] - gapextend;
            }
        }
        gapb[2] = s[2].clone();

        s[1][0] = -initial_penalty - fsopen - gapextend;
        if nb >= 1 {
            s[1][1] = s[1][0] - gapopen - gapextend;
            for i in 2..=nb {
                s[1][i] = s[1][i - 1] - gapextend;
            }
        }
        gapb[1] = s[1].clone();

        let branch = BranchFs::new(initial_node, s, gapb, 0, 0, -1, -1, GUIDED_NO_FORK);
        let mut core = GuidedPath::new(
            branch,
            target_extension,
            position_on_target,
            initial_penalty,
            initial_not_aligned,
            protect_ends,
            anchor_frac,
            gapopen,
            gapextend,
            dropoff,
            initial_node_seq,
            secondary_kmer_threshold,
            kmer_len,
        );
        core.is_prot = true;
        let min_element = delta
            .iter()
            .enumerate()
            .flat_map(|(i, row)| row[..i].iter())
            .copied()
            .min()
            .unwrap_or(i8::MAX) as i32;
        core.negative_limit =
            (min_element * kmer_len as i32).min(-gapopen - gapextend * kmer_len as i32);

        if core.branch.node.is_valid() {
            let (neighbors, fork_info) = initial_successors(&core);
            if !neighbors.is_empty() {
                core.branch.is_fork |= fork_info;
            }
            for neighbor in neighbors.iter() {
                core.edges.push(neighbor.clone());
            }
            if neighbors.len() > 1 {
                let fcount = neighbors.len() as i32 - 1;
                core.forks.push((core.branch.clone(), fcount));
                core.fork_count += 1;
                core.aligned_fork_count += 1;
            }
        }
        core.path_end = core.edges.is_empty();

        Self {
            core,
            delta,
            rho_fs: fsopen,
            genetic_code,
            forward,
        }
    }

    pub fn process_next_edge_with<S>(&mut self, successors: S) -> bool
    where
        S: FnMut(&GuidedPath<BranchFs<N>, N>) -> (Vec<Successor<N>>, i32),
    {
        let delta = self.delta;
        let genetic_code = self.genetic_code.clone();
        let forward = self.forward;
        let rho_fs = self.rho_fs;
        self.core.process_next_edge_with(
            |core, edge| core.add_one_base_fs(edge, &delta, rho_fs, &genetic_code, forward),
            successors,
        )
    }

    pub fn add_one_base(&mut self, edge: &Successor<N>) -> bool {
        self.core.add_one_base_fs(
            edge,
            &self.delta,
            self.rho_fs,
            &self.genetic_code,
            self.forward,
        )
    }

    pub fn update_score(&mut self) -> bool {
        self.core
            .update_score_fs(&self.delta, self.rho_fs, &self.genetic_code, self.forward)
    }
}

impl<N> GuidedPath<Branch<N>, N>
where
    N: Clone + GuidedNode,
{
    fn add_one_base_na(&mut self, edge: &Successor<N>, delta: &[[i8; 256]; 256]) -> bool {
        self.assembled_seq.push(PathBaseKmer {
            base: PathBase {
                fork: self.branch.is_fork,
                nt: edge.nt,
            },
            node: edge.node.clone(),
        });
        self.branch.na += 1;
        self.update_score_na(delta)
    }

    fn update_score_na(&mut self, delta: &[[i8; 256]; 256]) -> bool {
        let bignegative = i32::MIN / 2;
        let nb = self.target_extension.len() as i32;
        let rs = self.rho + self.sigma;
        let mut next_jmax = -1;
        let mut next_jmin = nb;
        let mut s = vec![bignegative; (nb + 1).max(0) as usize];

        if -self.rho - self.branch.na * self.sigma > self.branch.max_score - 2 * self.dropoff {
            next_jmin = 0;
            s[0] = -self.rho - self.branch.na * self.sigma;
        }

        let mut gapa = bignegative;
        let ai = self.assembled_seq[(self.branch.na - 1) as usize].base.nt as usize;
        let matrix = &delta[ai];
        let mut smax = s[self.branch.j_min.max(0) as usize];
        let target = self.target_extension.as_bytes();

        for j in self.branch.j_min..=self.branch.j_max {
            let j_usize = j as usize;
            let ss = self.branch.sm[j_usize] + matrix[target[j_usize] as usize] as i32;

            gapa -= self.sigma;
            if s[j_usize] - rs > gapa {
                gapa = s[j_usize] - rs;
            }

            let j_shifted = (j + 1) as usize;
            self.branch.gapb[j_shifted] -= self.sigma;
            if self.branch.sm[j_shifted] - rs > self.branch.gapb[j_shifted] {
                self.branch.gapb[j_shifted] = self.branch.sm[j_shifted] - rs;
            }

            if gapa > self.branch.gapb[j_shifted] {
                if ss >= gapa {
                    s[j_shifted] = ss;
                    if ss - self.initial_penalty > self.branch.max_score {
                        self.branch.max_score = ss - self.initial_penalty;
                        self.branch.max_pos_a = self.branch.na - 1;
                        self.branch.max_pos_b = j;
                    }
                } else {
                    s[j_shifted] = gapa;
                }
            } else if ss >= self.branch.gapb[j_shifted] {
                s[j_shifted] = ss;
                if ss - self.initial_penalty > self.branch.max_score {
                    self.branch.max_score = ss - self.initial_penalty;
                    self.branch.max_pos_a = self.branch.na - 1;
                    self.branch.max_pos_b = j;
                }
            } else {
                s[j_shifted] = self.branch.gapb[j_shifted];
            }

            if s[j_shifted] > self.branch.max_score - 2 * self.dropoff {
                next_jmin = next_jmin.min(j);
                next_jmax = (nb - 1).min(j + 1);
            }
            smax = smax.max(s[j_shifted]);
        }

        self.branch.sm = s;
        for l in (next_jmax + 1)..=self.branch.j_max {
            let idx = (l + 1) as usize;
            self.branch.gapb[idx] = bignegative;
            self.branch.sm[idx] = bignegative;
        }
        self.branch.j_min = next_jmin;
        self.branch.j_max = next_jmax;

        smax - self.initial_penalty >= self.branch.max_score - self.dropoff
            && self.branch.j_max >= self.branch.j_min
            && smax - self.initial_penalty > self.negative_limit
    }

    fn add_one_base_aa(
        &mut self,
        edge: &Successor<N>,
        delta: &[[i8; 256]; 256],
        genetic_code: &crate::genetic_code::GeneticCode,
        forward: bool,
    ) -> bool {
        self.assembled_seq.push(PathBaseKmer {
            base: PathBase {
                fork: self.branch.is_fork,
                nt: edge.nt,
            },
            node: edge.node.clone(),
        });
        self.branch.na += 1;
        if self.branch.na % 3 != 0 {
            true
        } else {
            self.update_score_aa(delta, genetic_code, forward)
        }
    }

    fn update_score_aa(
        &mut self,
        delta: &[[i8; 256]; 256],
        genetic_code: &crate::genetic_code::GeneticCode,
        forward: bool,
    ) -> bool {
        let bignegative = i32::MIN / 2;
        let nb = self.target_extension.len();
        let rs = self.rho + self.sigma;
        let mut s = vec![bignegative; nb + 1];
        s[0] = -self.rho - self.branch.na * self.sigma;

        let codon = self.current_codon(forward);
        let ai = genetic_code.translate_codon(&codon) as usize;
        let matrix = &delta[ai];
        let mut gapa = bignegative;
        let mut smax = s[0];
        let target = self.target_extension.as_bytes();

        for j in 0..nb {
            let mut ss = self.branch.sm[j] + matrix[target[j] as usize] as i32;
            if !forward
                && j == nb - 1
                && target[j].to_ascii_uppercase() == b'M'
                && genetic_code.is_start(&codon)
            {
                ss = self.branch.sm[j] + delta[b'M' as usize][b'M' as usize] as i32;
            }

            gapa -= self.sigma;
            if s[j] - rs > gapa {
                gapa = s[j] - rs;
            }

            let j_shifted = j + 1;
            self.branch.gapb[j_shifted] -= self.sigma;
            if self.branch.sm[j_shifted] - rs > self.branch.gapb[j_shifted] {
                self.branch.gapb[j_shifted] = self.branch.sm[j_shifted] - rs;
            }

            if gapa > self.branch.gapb[j_shifted] {
                if ss >= gapa {
                    s[j_shifted] = ss;
                    if ss - self.initial_penalty > self.branch.max_score {
                        self.branch.max_score = ss - self.initial_penalty;
                        self.branch.max_pos_a = self.branch.na - 1;
                        self.branch.max_pos_b = j as i32;
                    }
                } else {
                    s[j_shifted] = gapa;
                }
            } else if ss >= self.branch.gapb[j_shifted] {
                s[j_shifted] = ss;
                if ss - self.initial_penalty > self.branch.max_score {
                    self.branch.max_score = ss - self.initial_penalty;
                    self.branch.max_pos_a = self.branch.na - 1;
                    self.branch.max_pos_b = j as i32;
                }
            } else {
                s[j_shifted] = self.branch.gapb[j_shifted];
            }

            smax = smax.max(s[j_shifted]);
        }

        self.branch.sm = s;

        smax - self.initial_penalty >= self.branch.max_score - self.dropoff
            && smax - self.initial_penalty > self.negative_limit
    }

    fn current_codon(&self, forward: bool) -> String {
        let na = self.branch.na as usize;
        let mut codon = String::with_capacity(3);
        if forward {
            codon.push(self.assembled_seq[na - 3].base.nt);
            codon.push(self.assembled_seq[na - 2].base.nt);
            codon.push(self.assembled_seq[na - 1].base.nt);
        } else {
            codon.push(crate::model::complement(self.assembled_seq[na - 1].base.nt));
            codon.push(crate::model::complement(self.assembled_seq[na - 2].base.nt));
            codon.push(crate::model::complement(self.assembled_seq[na - 3].base.nt));
        }
        codon
    }
}

impl<N> GuidedPath<BranchFs<N>, N>
where
    N: Clone + GuidedNode,
{
    fn add_one_base_fs(
        &mut self,
        edge: &Successor<N>,
        delta: &[[i8; 256]; 256],
        rho_fs: i32,
        genetic_code: &crate::genetic_code::GeneticCode,
        forward: bool,
    ) -> bool {
        self.assembled_seq.push(PathBaseKmer {
            base: PathBase {
                fork: self.branch.is_fork,
                nt: edge.nt,
            },
            node: edge.node.clone(),
        });
        self.branch.na += 1;
        if self.branch.na < 3 {
            true
        } else {
            self.update_score_fs(delta, rho_fs, genetic_code, forward)
        }
    }

    fn update_score_fs(
        &mut self,
        delta: &[[i8; 256]; 256],
        rho_fs: i32,
        genetic_code: &crate::genetic_code::GeneticCode,
        forward: bool,
    ) -> bool {
        let bignegative = i32::MIN / 2;
        let nb = self.target_extension.len();
        let rs = self.rho + self.sigma;
        let rsfs = rho_fs + self.sigma;

        let sm1 = self.branch.s[1].clone();
        let sm2 = self.branch.s[2].clone();
        let sm3 = self.branch.s[3].clone();
        let gapbm3 = self.branch.gapb[3].clone();

        self.branch.s[0][0] = if self.branch.na % 3 != 0 {
            -rho_fs - self.sigma
        } else {
            -self.rho
        } - (self.branch.na / 3) * self.sigma;

        let codon = self.current_codon(forward);
        let ai = genetic_code.translate_codon(&codon) as usize;
        let matrix = &delta[ai];
        let mut smax = self.branch.s[0][0];
        let mut gapa = bignegative;
        let target = self.target_extension.as_bytes();

        for j in 0..nb {
            let mut ss = sm3[j] + matrix[target[j] as usize] as i32;
            if !forward
                && j == nb - 1
                && target[j].to_ascii_uppercase() == b'M'
                && genetic_code.is_start(&codon)
            {
                ss = sm3[j] + delta[b'M' as usize][b'M' as usize] as i32;
            }

            gapa -= self.sigma;
            if self.branch.s[0][j] - rs > gapa {
                gapa = self.branch.s[0][j] - rs;
            }
            if sm2[j] - rsfs > gapa {
                gapa = sm2[j] - rsfs;
            }
            if sm1[j] - rsfs > gapa {
                gapa = sm1[j] - rsfs;
            }

            let j_shifted = j + 1;
            let mut gapbj = gapbm3[j_shifted] - self.sigma;
            if sm3[j_shifted] - rs > gapbj {
                gapbj = sm3[j_shifted] - rs;
            }
            if sm1[j_shifted] - rsfs > gapbj {
                gapbj = sm1[j_shifted] - rsfs;
            }
            if sm2[j_shifted] - rsfs > gapbj {
                gapbj = sm2[j_shifted] - rsfs;
            }
            self.branch.gapb[0][j_shifted] = gapbj;

            self.branch.s[0][j_shifted] = gapa;
            if gapbj > self.branch.s[0][j_shifted] {
                self.branch.s[0][j_shifted] = gapbj;
            }
            if ss >= self.branch.s[0][j_shifted] {
                self.branch.s[0][j_shifted] = ss;
                if ss > self.branch.max_score {
                    self.branch.max_score = ss;
                    self.branch.max_pos_a = self.branch.na - 1;
                    self.branch.max_pos_b = j as i32;
                }
            }

            smax = smax.max(self.branch.s[0][j_shifted]);
        }

        self.branch.rotate();

        smax >= self.branch.max_score - self.dropoff && smax > self.negative_limit
    }

    fn current_codon(&self, forward: bool) -> String {
        let na = self.branch.na as usize;
        let mut codon = String::with_capacity(3);
        if forward {
            codon.push(self.assembled_seq[na - 3].base.nt);
            codon.push(self.assembled_seq[na - 2].base.nt);
            codon.push(self.assembled_seq[na - 1].base.nt);
        } else {
            codon.push(crate::model::complement(self.assembled_seq[na - 1].base.nt));
            codon.push(crate::model::complement(self.assembled_seq[na - 2].base.nt));
            codon.push(crate::model::complement(self.assembled_seq[na - 3].base.nt));
        }
        codon
    }
}

/// DP state for a branch in guided extension.
///
/// This simplified state is inspired by C++ `SBranch` from
/// `guidedpath_naa.hpp`, but does not implement full branch rewind/delete or
/// AA/frameshift path semantics.
#[derive(Clone)]
struct BranchState {
    /// Best scores in previous a-row
    sm: Vec<i32>,
    /// Best score with b-gap (insertion in assembled sequence)
    gapb: Vec<i32>,
    /// Number of assembled bases
    na: i32,
    /// Maximum alignment score seen so far
    max_score: i32,
    /// Position in assembled seq where max score was achieved
    max_pos_a: i32,
    /// Position in target where max score was achieved
    max_pos_b: i32,
    /// Left bound of active band in target
    j_min: i32,
    /// Right bound of active band in target
    j_max: i32,
}

impl BranchState {
    fn new(target_len: usize, gap_open: i32, gap_extend: i32) -> Self {
        let big_neg = i32::MIN / 2;
        let nb = target_len;
        let mut sm = vec![big_neg; nb + 1];
        let mut gapb = vec![big_neg; nb + 1];

        // Initialize first row: gap penalties for aligning empty assembled seq
        sm[0] = 0;
        for j in 1..=nb {
            sm[j] = -gap_open - j as i32 * gap_extend;
            gapb[j] = big_neg;
        }

        BranchState {
            sm,
            gapb,
            na: 0,
            max_score: 0,
            max_pos_a: -1,
            max_pos_b: -1,
            j_min: 0,
            j_max: (nb as i32) - 1,
        }
    }

    /// Update the DP score after adding one base to the assembled sequence.
    /// Returns false if the score has dropped below the acceptable threshold.
    fn update_score(
        &mut self,
        assembled_base: u8,
        target: &[u8],
        match_score: i32,
        mismatch: i32,
        gap_open: i32,
        gap_extend: i32,
        dropoff: i32,
    ) -> bool {
        let big_neg = i32::MIN / 2;
        let nb = target.len() as i32;
        let rs = gap_open + gap_extend;
        let mut next_j_max: i32 = -1;
        let mut next_j_min: i32 = nb;

        let mut s = vec![big_neg; (nb + 1) as usize];

        // Score for gap in target (all bases are insertions in assembled)
        if -gap_open - self.na * gap_extend > self.max_score - 2 * dropoff {
            next_j_min = 0;
            s[0] = -gap_open - self.na * gap_extend;
        }

        let mut gap_a = big_neg;
        let mut s_max = s[0];

        for j in self.j_min..=self.j_max {
            let j_idx = j as usize;
            // Match/mismatch score
            let delta = if assembled_base == target[j_idx] {
                match_score
            } else {
                mismatch
            };
            let ss = self.sm[j_idx] + delta;

            // Gap in assembled sequence (insertion in target)
            gap_a -= gap_extend;
            if s[j_idx] - rs > gap_a {
                gap_a = s[j_idx] - rs;
            }

            // Gap in target (insertion in assembled)
            let j1 = (j + 1) as usize;
            self.gapb[j1] -= gap_extend;
            if self.sm[j1] - rs > self.gapb[j1] {
                self.gapb[j1] = self.sm[j1] - rs;
            }

            // Pick best of match, gap_a, gap_b
            s[j1] = if gap_a > self.gapb[j1] {
                if ss >= gap_a {
                    if ss > self.max_score {
                        self.max_score = ss;
                        self.max_pos_a = self.na - 1;
                        self.max_pos_b = j;
                    }
                    ss
                } else {
                    gap_a
                }
            } else if ss >= self.gapb[j1] {
                if ss > self.max_score {
                    self.max_score = ss;
                    self.max_pos_a = self.na - 1;
                    self.max_pos_b = j;
                }
                ss
            } else {
                self.gapb[j1]
            };

            // Track active band
            if s[j1] > self.max_score - 2 * dropoff {
                next_j_min = next_j_min.min(j);
                next_j_max = (nb - 1).min(j + 1);
            }

            s_max = s_max.max(s[j1]);
        }

        // Swap score rows
        self.sm = s;

        // Update band bounds
        self.j_min = next_j_min;
        // Clear scores outside new band
        for l in (next_j_max + 1)..=self.j_max {
            let idx = (l + 1) as usize;
            if idx < self.gapb.len() {
                self.gapb[idx] = big_neg;
                self.sm[idx] = big_neg;
            }
        }
        self.j_max = next_j_max;

        // Continue if: best current score is within dropoff of max, band is valid
        s_max >= self.max_score - dropoff && self.j_max >= self.j_min
    }
}

/// Extend from a seed k-mer guided by a target sequence.
///
/// The extension uses dynamic programming to maintain alignment with the target.
/// At each fork, it follows the branch with the best alignment score.
/// Extension stops when:
/// - Score drops below (best_score - dropoff)
/// - Dead end in graph
/// - Maximum length reached
/// - Target end reached
pub fn guided_extend_right(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    target: &[u8], // target sequence to align against (from seed position onward)
    kmer_len: usize,
    params: &GuidedParams,
) -> GuidedExtensionResult {
    if target.is_empty() {
        return GuidedExtensionResult {
            sequence: Vec::new(),
            best_score: 0,
            target_pos: 0,
            reached_target_end: true,
        };
    }

    let max_kmer = Kmer::from_chars(kmer_len, std::iter::repeat_n('G', kmer_len));
    let bin2nt = [b'A', b'C', b'T', b'G'];
    let bin2char = ['A', 'C', 'T', 'G'];

    let mut sequence = Vec::new();
    let mut current = *start_kmer;

    // Initialize DP state for banded alignment against target
    let mut branch = BranchState::new(
        target.len(),
        params.gap_open.unsigned_abs() as i32,
        params.gap_extend.unsigned_abs() as i32,
    );

    for _step in 0..params.max_len {
        // Find successors
        let shifted = (current.shl(2)) & max_kmer;
        let mut successors: Vec<(Kmer, u32, u64)> = Vec::new();

        for nt in 0..4u64 {
            let next = shifted + nt;
            let rnext = next.revcomp(kmer_len);
            let canonical = if next < rnext { next } else { rnext };
            let idx = kmers.find(&canonical);
            if idx < kmers.size() {
                let count = (kmers.get_count(idx) & 0xFFFFFFFF) as u32;
                if count >= params.low_count as u32 {
                    successors.push((next, count, nt));
                }
            }
        }

        if successors.is_empty() {
            break;
        }

        // Filter by abundance
        if successors.len() > 1 {
            successors.sort_by(|a, b| b.1.cmp(&a.1));
            let total: u32 = successors.iter().map(|s| s.1).sum();
            let threshold = (params.fraction * total as f64) as u32;
            successors.retain(|s| s.1 > threshold);
        }

        if successors.is_empty() {
            break;
        }

        // Try each successor: pick the one that gives the best DP score
        let mut best_suc_idx = 0;
        let mut best_branch_score = i32::MIN;

        for (i, &(_, count, nt)) in successors.iter().enumerate() {
            let base = bin2nt[nt as usize];
            // Simulate scoring this base
            let mut test_branch = branch.clone();
            test_branch.na += 1;
            let go = params.gap_open.unsigned_abs() as i32;
            let ge = params.gap_extend.unsigned_abs() as i32;
            let ok = test_branch.update_score(
                base,
                target,
                params.match_score,
                params.mismatch,
                go,
                ge,
                params.dropoff,
            );
            if ok {
                // Score = DP score + abundance bonus
                let score = test_branch.max_score + (count.min(50) as i32);
                if score > best_branch_score {
                    best_branch_score = score;
                    best_suc_idx = i;
                }
            }
        }

        // Apply the chosen successor
        let chosen = successors[best_suc_idx];
        let chosen_base = bin2nt[chosen.2 as usize];

        branch.na += 1;
        let go = params.gap_open.unsigned_abs() as i32;
        let ge = params.gap_extend.unsigned_abs() as i32;
        let ok = branch.update_score(
            chosen_base,
            target,
            params.match_score,
            params.mismatch,
            go,
            ge,
            params.dropoff,
        );

        if !ok {
            break; // Score dropped below threshold
        }

        sequence.push(bin2char[chosen.2 as usize]);
        current = chosen.0;

        // Check if we reached the end of the target
        if branch.max_pos_b >= target.len() as i32 - 1 {
            return GuidedExtensionResult {
                sequence,
                best_score: branch.max_score,
                target_pos: (branch.max_pos_b + 1) as usize,
                reached_target_end: true,
            };
        }
    }

    GuidedExtensionResult {
        sequence,
        best_score: branch.max_score,
        target_pos: (branch.max_pos_b + 1).max(0) as usize,
        reached_target_end: branch.max_pos_b >= target.len() as i32 - 1,
    }
}

/// Extend guided by a protein target using codon scoring.
/// Every 3 bases in the assembled sequence form a codon, which is translated
/// and scored against the protein target using the BLOSUM62 matrix.
pub fn guided_extend_right_protein(
    kmers: &KmerCount,
    start_kmer: &Kmer,
    protein_target: &[u8], // protein sequence (amino acids)
    kmer_len: usize,
    params: &GuidedParams,
    genetic_code: &crate::genetic_code::GeneticCode,
) -> GuidedExtensionResult {
    if protein_target.is_empty() {
        return GuidedExtensionResult {
            sequence: Vec::new(),
            best_score: 0,
            target_pos: 0,
            reached_target_end: true,
        };
    }

    let max_kmer = Kmer::from_chars(kmer_len, std::iter::repeat_n('G', kmer_len));
    let bin2nt = [b'A', b'C', b'T', b'G'];
    let bin2char = ['A', 'C', 'T', 'G'];

    let mut sequence = Vec::new();
    let mut current = *start_kmer;
    let mut best_score: i32 = 0;
    let mut codon_buf: Vec<u8> = Vec::new();
    let mut target_pos: usize = 0;

    for _step in 0..params.max_len {
        if target_pos >= protein_target.len() {
            return GuidedExtensionResult {
                sequence,
                best_score,
                target_pos,
                reached_target_end: true,
            };
        }

        let shifted = (current.shl(2)) & max_kmer;
        let mut successors: Vec<(Kmer, u32, u64)> = Vec::new();
        for nt in 0..4u64 {
            let next = shifted + nt;
            let rnext = next.revcomp(kmer_len);
            let canonical = if next < rnext { next } else { rnext };
            let idx = kmers.find(&canonical);
            if idx < kmers.size() {
                let count = (kmers.get_count(idx) & 0xFFFFFFFF) as u32;
                if count >= params.low_count as u32 {
                    successors.push((next, count, nt));
                }
            }
        }

        if successors.is_empty() {
            break;
        }

        if successors.len() > 1 {
            successors.sort_by(|a, b| b.1.cmp(&a.1));
            let total: u32 = successors.iter().map(|s| s.1).sum();
            let threshold = (params.fraction * total as f64) as u32;
            successors.retain(|s| s.1 > threshold);
        }

        if successors.is_empty() {
            break;
        }

        // Score based on codon completion using BLOSUM62
        let blosum = crate::glb_align::SMatrix::new_blosum62();
        let mut best_suc_idx = 0;
        let mut best_suc_score = i32::MIN;

        for (i, &(_, count, nt)) in successors.iter().enumerate() {
            let base = bin2nt[nt as usize];
            let mut test_codon = codon_buf.clone();
            test_codon.push(base);

            let score = if test_codon.len() == 3 && target_pos < protein_target.len() {
                // Translate codon and score against target using BLOSUM62
                let codon_str: String = test_codon.iter().map(|&b| b as char).collect();
                let aa = genetic_code.translate_codon(&codon_str);
                let target_aa = protein_target[target_pos];
                if aa == '*' {
                    -10 // heavy penalty for stop codon
                } else {
                    // Use BLOSUM62 score
                    blosum.matrix[aa as usize][target_aa as usize] as i32
                }
            } else {
                0
            };

            let total_score = score + (count.min(50) as i32);
            if total_score > best_suc_score {
                best_suc_score = total_score;
                best_suc_idx = i;
            }
        }

        let chosen = successors[best_suc_idx];
        let chosen_base = bin2nt[chosen.2 as usize];

        codon_buf.push(chosen_base);
        if codon_buf.len() == 3 {
            let codon_str: String = codon_buf.iter().map(|&b| b as char).collect();
            let aa = genetic_code.translate_codon(&codon_str);
            if target_pos < protein_target.len() {
                let target_aa = protein_target[target_pos];
                // Use BLOSUM62 score for alignment tracking
                let blosum = crate::glb_align::SMatrix::new_blosum62();
                best_score += blosum.matrix[aa as usize][target_aa as usize] as i32;
            }
            target_pos += 1;
            codon_buf.clear();

            if aa == '*' {
                break;
            }
        }

        // Check dropoff
        if best_score < -params.dropoff {
            break;
        }

        sequence.push(bin2char[chosen.2 as usize]);
        current = chosen.0;
    }

    GuidedExtensionResult {
        sequence,
        best_score,
        target_pos,
        reached_target_end: target_pos >= protein_target.len(),
    }
}

/// Extend guided by target with secondary graph fallback.
/// When the primary graph (longer k-mer) hits a dead end, falls back to
/// the secondary graph (shorter k-mer) to bridge the gap.
pub fn guided_extend_with_fallback(
    primary_kmers: &KmerCount,
    secondary_kmers: Option<&KmerCount>,
    start_kmer: &Kmer,
    target: &[u8],
    primary_kmer_len: usize,
    secondary_kmer_len: usize,
    params: &GuidedParams,
) -> GuidedExtensionResult {
    // Try primary extension first
    let mut result =
        guided_extend_right(primary_kmers, start_kmer, target, primary_kmer_len, params);

    // If we didn't reach the end and have a secondary graph, try fallback
    if !result.reached_target_end && result.target_pos < target.len() {
        if let Some(sec_kmers) = secondary_kmers {
            if secondary_kmer_len < primary_kmer_len && !result.sequence.is_empty() {
                // Build the last secondary_kmer_len bases of the current extension
                let ext_str: String = result.sequence.iter().collect();
                if ext_str.len() >= secondary_kmer_len {
                    let last_kmer_str = &ext_str[ext_str.len() - secondary_kmer_len..];
                    let sec_kmer = Kmer::from_kmer_str(last_kmer_str);

                    // Extend in secondary graph from where we stopped
                    let remaining_target = &target[result.target_pos..];
                    let sec_result = guided_extend_right(
                        sec_kmers,
                        &sec_kmer,
                        remaining_target,
                        secondary_kmer_len,
                        params,
                    );

                    if !sec_result.sequence.is_empty() {
                        result.sequence.extend(&sec_result.sequence);
                        result.target_pos += sec_result.target_pos;
                        result.best_score = result.best_score.max(sec_result.best_score);
                        result.reached_target_end = sec_result.reached_target_end;
                    }
                }
            }
        }
    }

    result
}

/// Find seed k-mers: k-mers that appear in both the graph and the target sequence.
/// Returns (kmer, position_in_target, graph_index) for each seed.
pub fn find_target_seeds(
    target: &str,
    kmers: &KmerCount,
    kmer_len: usize,
) -> Vec<(Kmer, usize, usize)> {
    let mut seeds = Vec::new();
    if target.len() < kmer_len {
        return seeds;
    }

    for pos in 0..=target.len() - kmer_len {
        let kmer_str = &target[pos..pos + kmer_len];
        // Skip k-mers with ambiguous bases
        if !kmer_str.bytes().all(|b| b"ACGTacgt".contains(&b)) {
            continue;
        }

        let kmer = Kmer::from_kmer_str(&kmer_str.to_uppercase());
        let rkmer = kmer.revcomp(kmer_len);
        let canonical = if kmer < rkmer { kmer } else { rkmer };
        let idx = kmers.find(&canonical);

        if idx < kmers.size() {
            let count = (kmers.get_count(idx) & 0xFFFFFFFF) as u32;
            if count >= 2 {
                seeds.push((kmer, pos, idx));
            }
        }
    }

    seeds
}

/// Assemble a target-guided contig from a single target sequence.
/// 1. Find seed k-mers matching the target
/// 2. Pick the best seed (highest abundance, middle of target)
/// 3. Extend left and right guided by the target
/// Returns the assembled sequence or None if no seeds found.
pub fn assemble_guided_contig(
    target: &str,
    kmers: &KmerCount,
    kmer_len: usize,
    params: &GuidedParams,
) -> Option<String> {
    let seeds = find_target_seeds(target, kmers, kmer_len);
    if seeds.is_empty() {
        return None;
    }

    // Pick best seed: prefer middle of target, high abundance
    let target_mid = target.len() / 2;
    let best_seed = seeds.iter().max_by_key(|(_, pos, idx)| {
        let count = (kmers.get_count(*idx) & 0xFFFFFFFF) as u32;
        let distance_from_mid = (target_mid as i64 - *pos as i64).unsigned_abs() as u32;
        // Prefer high count and proximity to middle
        (count as u64) * 1000 / (distance_from_mid as u64 + 1)
    })?;

    let (seed_kmer, seed_pos, _) = *best_seed;
    let seed_str = seed_kmer.to_kmer_string(kmer_len);

    // Extend right: use target from seed_pos + kmer_len onward
    let right_target = if seed_pos + kmer_len < target.len() {
        target[seed_pos + kmer_len..].as_bytes()
    } else {
        &[]
    };
    let right_ext = guided_extend_right(kmers, &seed_kmer, right_target, kmer_len, params);

    // Extend left: reverse complement seed, use reversed target before seed
    let rc_seed = seed_kmer.revcomp(kmer_len);
    let left_target_str: String = target[..seed_pos]
        .chars()
        .rev()
        .map(crate::model::complement)
        .collect();
    let left_ext = guided_extend_right(
        kmers,
        &rc_seed,
        left_target_str.as_bytes(),
        kmer_len,
        params,
    );

    // Combine: rev_comp(left_ext) + seed + right_ext
    let left_seq: String = left_ext
        .sequence
        .iter()
        .rev()
        .map(|&c| crate::model::complement(c))
        .collect();

    let right_seq: String = right_ext.sequence.iter().collect();

    let full = format!("{}{}{}", left_seq, seed_str, right_seq);

    if full.len() >= kmer_len {
        Some(full)
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reads_getter::ReadsGetter;
    use crate::sorted_counter;

    #[test]
    fn test_find_target_seeds() {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        let rg = ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false).unwrap();
        let reads = rg.reads().to_vec();

        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 21, 2, 32);
        sorted_counter::get_branches(&mut kmers, 21);

        // Use first read as "target" — get it via string iterator on the unpaired holder
        let si = reads[0][1].string_iter();
        if si.at_end() {
            return;
        } // no unpaired reads
        let read = si.get();

        let seeds = find_target_seeds(&read, &kmers, 21);
        assert!(
            !seeds.is_empty(),
            "Should find seeds in graph matching a read"
        );
    }

    #[test]
    fn test_guided_assembly() {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        let rg = ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false).unwrap();
        let reads = rg.reads().to_vec();

        let mut kmers = sorted_counter::count_kmers_sorted(&reads, 21, 2, 32);
        sorted_counter::get_branches(&mut kmers, 21);
        kmers.build_hash_index();

        // Use first read as "target"
        let si = reads[0][1].string_iter();
        if si.at_end() {
            return;
        }
        let read = si.get();

        let params = GuidedParams::default();
        let result = assemble_guided_contig(&read, &kmers, 21, &params);
        assert!(result.is_some(), "Should assemble a guided contig");
        let contig = result.unwrap();
        assert!(
            contig.len() >= 21,
            "Guided contig should be at least kmer_len: got {}",
            contig.len()
        );
    }

    #[test]
    fn test_branch_state_dp() {
        let target = b"ACGTACGT";
        let mut branch = BranchState::new(target.len(), 3, 1);

        // Add matching bases — score should increase
        branch.na += 1;
        let ok1 = branch.update_score(b'A', target, 1, -1, 3, 1, 50);
        assert!(ok1, "First match should continue");

        branch.na += 1;
        let ok2 = branch.update_score(b'C', target, 1, -1, 3, 1, 50);
        assert!(ok2, "Second match should continue");
        assert!(
            branch.max_score > 0,
            "Score should be positive after matches"
        );
    }

    #[test]
    fn test_guided_path_ported_struct_defaults() {
        let base = PathBase::default();
        assert_eq!(base.fork, GUIDED_NO_FORK);
        assert_eq!(base.nt, '\0');

        let base_c = PathBase::new('C');
        assert_eq!(base_c.fork, GUIDED_NO_FORK);
        assert_eq!(base_c.nt, 'C');

        let chunk = PathChunk::default();
        assert_eq!(chunk.score, i32::MIN);
        assert_eq!(chunk.target_len, 0);
        assert_eq!(chunk.starting_shift, 0);
        assert_eq!(chunk.not_aligned, 0);
        assert!(chunk.seq.is_empty());
    }

    #[test]
    fn test_guided_path_branch_fields_are_snake_case_ports() {
        let node = SortedNode::from_index(3, false);
        let branch = Branch::new(
            node,
            vec![1, 2],
            vec![3, 4],
            5,
            6,
            7,
            8,
            9,
            10,
            GUIDED_RIGHT_FORK | GUIDED_SECONDARY_KMER,
        );

        assert_eq!(branch.sm, vec![1, 2]);
        assert_eq!(branch.gapb, vec![3, 4]);
        assert_eq!(branch.node, node);
        assert_eq!(branch.na, 5);
        assert_eq!(branch.max_score, 6);
        assert_eq!(branch.max_pos_a, 7);
        assert_eq!(branch.max_pos_b, 8);
        assert_eq!(branch.j_min, 9);
        assert_eq!(branch.j_max, 10);
        assert_eq!(branch.is_fork, GUIDED_RIGHT_FORK | GUIDED_SECONDARY_KMER);
    }

    #[test]
    fn test_guided_path_branch_fs_rotate_matches_cpp_order() {
        let node = SortedNode::invalid();
        let mut branch = BranchFs::new(
            node,
            [vec![0], vec![1], vec![2], vec![3]],
            [vec![10], vec![11], vec![12], vec![13]],
            14,
            15,
            16,
            17,
            GUIDED_LEFT_FORK,
        );

        branch.rotate();

        assert_eq!(branch.s, [vec![3], vec![0], vec![1], vec![2]]);
        assert_eq!(branch.gapb, [vec![13], vec![10], vec![11], vec![12]]);
        assert_eq!(branch.node, node);
        assert_eq!(branch.na, 14);
        assert_eq!(branch.max_score, 15);
        assert_eq!(branch.max_pos_a, 16);
        assert_eq!(branch.max_pos_b, 17);
        assert_eq!(branch.is_fork, GUIDED_LEFT_FORK);
    }

    #[test]
    fn test_guided_path_base_kmer_stores_base_and_node() {
        let node = SortedNode::from_index(1, true);
        let item = PathBaseKmer::new('G', node);
        assert_eq!(item.base.nt, 'G');
        assert_eq!(item.base.fork, GUIDED_NO_FORK);
        assert_eq!(item.node, node);
    }

    fn test_guided_path_core() -> GuidedPath<Branch> {
        let node = SortedNode::from_index(0, false);
        let branch = Branch::new(
            node,
            vec![0, 1, 2],
            vec![3, 4, 5],
            4,
            9,
            2,
            1,
            0,
            2,
            GUIDED_LEFT_FORK,
        );
        let mut path = GuidedPath::new(
            branch,
            "ACGT".to_string(),
            10,
            0,
            7,
            false,
            0.5,
            11,
            1,
            50,
            "ACG".to_string(),
            1,
            3,
        );
        for (nt, idx) in [('A', 0), ('C', 1), ('G', 2), ('T', 3)] {
            path.assembled_seq
                .push(PathBaseKmer::new(nt, SortedNode::from_index(idx, false)));
        }
        path
    }

    #[test]
    fn test_guided_path_get_best_part_matches_cpp_boundaries() {
        let path = test_guided_path_core();
        let chunk = path.get_best_part();

        assert_eq!(chunk.score, 9);
        assert_eq!(chunk.target_len, 2);
        assert_eq!(chunk.starting_shift, 0);
        assert_eq!(chunk.not_aligned, 0);
        assert_eq!(
            chunk.seq.iter().map(|base| base.nt).collect::<String>(),
            "ACG"
        );
    }

    #[test]
    fn test_guided_path_get_last_segment_uses_starting_shift() {
        let mut path = test_guided_path_core();
        path.starting_shift = 1;
        let chunk = path.get_last_segment();

        assert_eq!(chunk.score, 9);
        assert_eq!(chunk.target_len, 2);
        assert_eq!(chunk.starting_shift, 1);
        assert_eq!(chunk.not_aligned, 1);
        assert_eq!(
            chunk.seq.iter().map(|base| base.nt).collect::<String>(),
            "CGT"
        );
    }

    #[test]
    fn test_guided_path_solid_kmer_uses_cpp_fractional_anchor_threshold() {
        let mut path = test_guided_path_core();
        path.kmer_len = 21;
        path.anchor_frac = 0.25;
        path.branch.na = 21;

        path.branch.max_pos_a = 15;
        assert!(path.solid_kmer());

        path.branch.max_pos_a = 14;
        assert!(!path.solid_kmer());
    }

    #[test]
    fn test_guided_path_zero_score_not_aligned_includes_initial() {
        let mut path = test_guided_path_core();
        path.branch.max_score = 0;
        path.branch.max_pos_a = -1;
        path.branch.max_pos_b = -1;

        assert_eq!(path.not_aligned(), 11);
        let best = path.get_best_part();
        assert_eq!(best.not_aligned, 7);
        assert!(best.seq.is_empty());
    }

    #[test]
    fn test_guided_path_delete_last_branch_restores_top_fork() {
        let mut path = test_guided_path_core();
        let restore_node = SortedNode::from_index(5, false);
        let restore_branch = Branch::new(
            restore_node,
            vec![8],
            vec![9],
            2,
            5,
            1,
            1,
            0,
            1,
            GUIDED_RIGHT_FORK,
        );
        path.branch.na = 3;
        path.forks.push((restore_branch.clone(), 2));
        path.edges.push(Successor {
            node: restore_node,
            nt: 'A',
        });
        path.edges.push(Successor {
            node: restore_node,
            nt: 'C',
        });
        path.path_end = true;

        path.delete_last_branch();

        assert_eq!(path.branch, restore_branch);
        assert_eq!(path.assembled_seq.len(), 2);
        assert_eq!(path.starting_shift, 2);
        assert!(!path.path_end);
        assert_eq!(path.forks.last().map(|(_, count)| *count), Some(1));
    }

    #[test]
    fn test_guided_path_delete_not_aligned_forks_drops_late_forks() {
        let mut path = test_guided_path_core();
        let node = SortedNode::from_index(5, false);
        let early = Branch::new(node, vec![], vec![], 1, 3, 0, 0, 0, 0, 0);
        let late = Branch::new(node, vec![], vec![], 4, 4, 1, 1, 0, 0, 0);
        path.forks.push((early.clone(), 1));
        path.forks.push((late, 2));
        path.edges.push(Successor { node, nt: 'A' });
        path.edges.push(Successor { node, nt: 'C' });
        path.edges.push(Successor { node, nt: 'G' });

        path.delete_not_aligned_forks(2);

        assert_eq!(path.branch, early);
        assert_eq!(path.starting_shift, 1);
        assert_eq!(path.assembled_seq.len(), 1);
        assert_eq!(path.edges.len(), 1);
        assert!(path.forks.is_empty());
    }

    #[test]
    fn test_guided_path_process_next_edge_with_adds_neighbors_and_counts_fork() {
        let node = SortedNode::from_index(0, false);
        let mut path = test_guided_path_core();
        path.branch.max_pos_b = 0;
        path.branch.max_pos_a = 0;
        path.branch.na = 1;
        path.edges.clear();
        path.edges.push(Successor { node, nt: 'A' });

        let processed = path.process_next_edge_with(
            |path, edge| {
                path.branch.na += 1;
                path.branch.max_pos_a += 1;
                path.assembled_seq
                    .push(PathBaseKmer::new(edge.nt, edge.node));
                true
            },
            |_| {
                (
                    vec![Successor { node, nt: 'C' }, Successor { node, nt: 'G' }],
                    GUIDED_RIGHT_FORK,
                )
            },
        );

        assert!(processed);
        assert_eq!(path.num(), 1);
        assert_eq!(path.fork_count(), 1);
        assert_eq!(path.aligned_fork_count(), 1);
        assert_eq!(path.edges.len(), 2);
        assert_eq!(path.forks.len(), 1);
        assert_eq!(path.branch.is_fork, GUIDED_RIGHT_FORK);
    }

    fn dna_delta(match_score: i8, mismatch: i8) -> [[i8; 256]; 256] {
        let mut delta = [[mismatch; 256]; 256];
        for nt in b"ACGT" {
            delta[*nt as usize][*nt as usize] = match_score;
        }
        delta
    }

    #[test]
    fn test_guided_path_na_constructor_matches_cpp_initial_row() {
        let initial = SortedNode::from_index(2, false);
        let next_a = SortedNode::from_index(3, false);
        let next_c = SortedNode::from_index(4, false);
        let path = GuidedPathNa::new_with_successors(
            initial,
            0,
            0,
            false,
            "ACGTA".to_string(),
            7,
            dna_delta(1, -2),
            5,
            3,
            100,
            0.5,
            1,
            "AAAAA".to_string(),
            5,
            |_| {
                (
                    vec![
                        Successor {
                            node: next_a,
                            nt: 'A',
                        },
                        Successor {
                            node: next_c,
                            nt: 'C',
                        },
                    ],
                    GUIDED_RIGHT_FORK,
                )
            },
        );

        assert_eq!(path.core.branch.sm, vec![0, -8, -11, -14, -17, -20]);
        assert_eq!(path.core.branch.gapb, vec![i32::MIN / 2; 6]);
        assert_eq!(path.core.branch.j_min, 0);
        assert_eq!(path.core.branch.j_max, 4);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.max_pos_a, -1);
        assert_eq!(path.core.branch.max_pos_b, -1);
        assert_eq!(path.core.branch.na, 0);
        assert_eq!(path.core.branch.node, initial);
        assert_eq!(path.core.branch.is_fork, GUIDED_RIGHT_FORK);
        assert_eq!(path.core.edges.len(), 2);
        assert_eq!(path.core.edges.last().map(|edge| edge.nt), Some('C'));
        assert_eq!(path.core.forks.len(), 1);
        assert_eq!(path.core.fork_count, 1);
        assert_eq!(path.core.aligned_fork_count, 1);
        assert!(!path.core.path_end);
        assert_eq!(path.core.negative_limit, -20);
    }

    #[test]
    fn test_guided_path_na_add_one_base_updates_score_like_cpp() {
        let initial = SortedNode::from_index(2, false);
        let next = SortedNode::from_index(3, false);
        let mut path = GuidedPathNa::new_with_successors(
            initial,
            0,
            0,
            false,
            "AC".to_string(),
            0,
            dna_delta(1, -2),
            5,
            3,
            50,
            0.5,
            1,
            "AA".to_string(),
            2,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );
        let ok = path.add_one_base(&Successor {
            node: next,
            nt: 'A',
        });

        assert!(ok);
        assert_eq!(path.core.assembled_seq.len(), 1);
        assert_eq!(path.core.assembled_seq[0].base.nt, 'A');
        assert_eq!(path.core.assembled_seq[0].base.fork, GUIDED_NO_FORK);
        assert_eq!(path.core.assembled_seq[0].node, next);
        assert_eq!(path.core.branch.na, 1);
        assert_eq!(path.core.branch.max_score, 1);
        assert_eq!(path.core.branch.max_pos_a, 0);
        assert_eq!(path.core.branch.max_pos_b, 0);
        assert_eq!(path.core.branch.j_min, 0);
        assert_eq!(path.core.branch.j_max, 1);
        assert_eq!(path.core.branch.sm, vec![-8, 1, -7]);
    }

    #[test]
    fn test_guided_path_na_initial_penalty_gates_max_score() {
        let initial = SortedNode::from_index(2, false);
        let next = SortedNode::from_index(3, false);
        let mut path = GuidedPathNa::new_with_successors(
            initial,
            2,
            0,
            false,
            "AC".to_string(),
            0,
            dna_delta(1, -2),
            5,
            3,
            50,
            0.5,
            1,
            "AA".to_string(),
            2,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );

        assert!(path.add_one_base(&Successor {
            node: next,
            nt: 'A',
        }));
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.max_pos_a, -1);
        assert_eq!(path.core.branch.max_pos_b, -1);
    }

    fn protein_delta(default_score: i8) -> [[i8; 256]; 256] {
        let mut delta = [[default_score; 256]; 256];
        for aa in b"ARNDCQEGHILKMFPSTWYVBZX*" {
            delta[*aa as usize][*aa as usize] = 6;
        }
        delta
    }

    #[test]
    fn test_guided_path_aa_constructor_matches_cpp_initial_row() {
        let initial = SortedNode::from_index(2, false);
        let next_a = SortedNode::from_index(3, false);
        let next_c = SortedNode::from_index(4, false);
        let path = GuidedPathAa::new_with_successors(
            initial,
            0,
            0,
            false,
            "MK".to_string(),
            3,
            protein_delta(-4),
            5,
            3,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            true,
            1,
            "AAAAAA".to_string(),
            3,
            |_| {
                (
                    vec![
                        Successor {
                            node: next_a,
                            nt: 'A',
                        },
                        Successor {
                            node: next_c,
                            nt: 'C',
                        },
                    ],
                    GUIDED_RIGHT_FORK,
                )
            },
        );

        assert_eq!(path.core.branch.sm, vec![0, -8, -11]);
        assert_eq!(path.core.branch.gapb, vec![i32::MIN / 2; 3]);
        assert_eq!(path.core.branch.j_min, 0);
        assert_eq!(path.core.branch.j_max, 1);
        assert!(path.core.is_prot);
        assert_eq!(path.core.negative_limit, -14);
        assert_eq!(path.core.branch.is_fork, GUIDED_RIGHT_FORK);
        assert_eq!(path.core.edges.len(), 2);
        assert_eq!(path.core.fork_count, 1);
        assert_eq!(path.core.aligned_fork_count, 1);
        assert!(!path.core.path_end);
    }

    #[test]
    fn test_guided_path_aa_scores_only_after_complete_codon() {
        let node = SortedNode::from_index(3, false);
        let mut path = GuidedPathAa::new_with_successors(
            SortedNode::from_index(2, false),
            0,
            0,
            false,
            "M".to_string(),
            0,
            protein_delta(-4),
            5,
            3,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            true,
            1,
            "AAA".to_string(),
            3,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );

        assert!(path.add_one_base(&Successor { node, nt: 'A' }));
        assert_eq!(path.core.branch.na, 1);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.sm, vec![0, -8]);

        assert!(path.add_one_base(&Successor { node, nt: 'T' }));
        assert_eq!(path.core.branch.na, 2);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.sm, vec![0, -8]);

        assert!(path.add_one_base(&Successor { node, nt: 'G' }));
        assert_eq!(path.core.branch.na, 3);
        assert_eq!(path.core.branch.max_score, 6);
        assert_eq!(path.core.branch.max_pos_a, 2);
        assert_eq!(path.core.branch.max_pos_b, 0);
        assert_eq!(path.core.branch.sm, vec![-14, 6]);
    }

    #[test]
    fn test_guided_path_aa_reverse_terminal_start_scores_as_methionine() {
        let node = SortedNode::from_index(3, false);
        let mut delta = protein_delta(-7);
        delta[b'M' as usize][b'M' as usize] = 9;
        delta[b'L' as usize][b'M' as usize] = -7;
        let mut path = GuidedPathAa::new_with_successors(
            SortedNode::from_index(2, false),
            0,
            0,
            false,
            "M".to_string(),
            0,
            delta,
            5,
            3,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            false,
            1,
            "CAA".to_string(),
            3,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );

        assert!(path.add_one_base(&Successor { node, nt: 'C' }));
        assert!(path.add_one_base(&Successor { node, nt: 'A' }));
        assert!(path.add_one_base(&Successor { node, nt: 'A' }));

        assert_eq!(path.core.current_codon(false), "TTG");
        assert_eq!(path.core.branch.max_score, 9);
        assert_eq!(path.core.branch.max_pos_a, 2);
        assert_eq!(path.core.branch.max_pos_b, 0);
        assert_eq!(path.core.branch.sm, vec![-14, 9]);
    }

    #[test]
    fn test_guided_path_fs_constructor_matches_cpp_initial_rows() {
        let initial = SortedNode::from_index(2, false);
        let next_a = SortedNode::from_index(3, false);
        let next_c = SortedNode::from_index(4, false);
        let path = GuidedPathFs::new_with_successors(
            initial,
            0,
            0,
            false,
            "MK".to_string(),
            3,
            protein_delta(-4),
            5,
            3,
            7,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            true,
            1,
            "AAAAAA".to_string(),
            3,
            |_| {
                (
                    vec![
                        Successor {
                            node: next_a,
                            nt: 'A',
                        },
                        Successor {
                            node: next_c,
                            nt: 'C',
                        },
                    ],
                    GUIDED_RIGHT_FORK,
                )
            },
        );

        assert_eq!(path.core.branch.s[3], vec![0, -8, -11]);
        assert_eq!(path.core.branch.s[2], vec![-10, -18, -21]);
        assert_eq!(path.core.branch.s[1], vec![-10, -18, -21]);
        assert_eq!(path.core.branch.s[0], vec![i32::MIN / 2; 3]);
        assert_eq!(path.core.branch.gapb[2], path.core.branch.s[2]);
        assert_eq!(path.core.branch.gapb[1], path.core.branch.s[1]);
        assert_eq!(path.core.branch.gapb[0], vec![i32::MIN / 2; 3]);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.max_pos_a, -1);
        assert_eq!(path.core.branch.max_pos_b, -1);
        assert_eq!(path.core.branch.na, 0);
        assert!(path.core.is_prot);
        assert_eq!(path.core.negative_limit, -14);
        assert_eq!(path.rho_fs, 7);
        assert_eq!(path.core.branch.is_fork, GUIDED_RIGHT_FORK);
        assert_eq!(path.core.edges.len(), 2);
        assert_eq!(path.core.fork_count, 1);
        assert_eq!(path.core.aligned_fork_count, 1);
        assert!(!path.core.path_end);
    }

    #[test]
    fn test_guided_path_fs_first_complete_codon_scores_and_rotates() {
        let node = SortedNode::from_index(3, false);
        let mut path = GuidedPathFs::new_with_successors(
            SortedNode::from_index(2, false),
            0,
            0,
            false,
            "M".to_string(),
            0,
            protein_delta(-4),
            5,
            3,
            7,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            true,
            1,
            "AAA".to_string(),
            3,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );

        assert!(path.add_one_base(&Successor { node, nt: 'A' }));
        assert_eq!(path.core.branch.na, 1);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.s[3], vec![0, -8]);

        assert!(path.add_one_base(&Successor { node, nt: 'T' }));
        assert_eq!(path.core.branch.na, 2);
        assert_eq!(path.core.branch.max_score, 0);
        assert_eq!(path.core.branch.s[3], vec![0, -8]);

        assert!(path.add_one_base(&Successor { node, nt: 'G' }));
        assert_eq!(path.core.branch.na, 3);
        assert_eq!(path.core.branch.max_score, 6);
        assert_eq!(path.core.branch.max_pos_a, 2);
        assert_eq!(path.core.branch.max_pos_b, 0);
        assert_eq!(path.core.branch.s[0], vec![0, -8]);
        assert_eq!(path.core.branch.s[1], vec![-8, 6]);
        assert_eq!(path.core.branch.s[2], vec![-10, -18]);
        assert_eq!(path.core.branch.s[3], vec![-10, -18]);
        assert_eq!(path.core.branch.gapb[1], vec![i32::MIN / 2, -16]);
    }

    #[test]
    fn test_guided_path_fs_reverse_terminal_start_scores_as_methionine() {
        let node = SortedNode::from_index(3, false);
        let mut delta = protein_delta(-7);
        delta[b'M' as usize][b'M' as usize] = 9;
        delta[b'L' as usize][b'M' as usize] = -7;
        let mut path = GuidedPathFs::new_with_successors(
            SortedNode::from_index(2, false),
            0,
            0,
            false,
            "M".to_string(),
            0,
            delta,
            5,
            3,
            7,
            50,
            0.5,
            crate::genetic_code::GeneticCode::new(1).unwrap(),
            false,
            1,
            "CAA".to_string(),
            3,
            |_| (Vec::new(), GUIDED_NO_FORK),
        );

        assert!(path.add_one_base(&Successor { node, nt: 'C' }));
        assert!(path.add_one_base(&Successor { node, nt: 'A' }));
        assert!(path.add_one_base(&Successor { node, nt: 'A' }));

        assert_eq!(path.core.current_codon(false), "TTG");
        assert_eq!(path.core.branch.max_score, 9);
        assert_eq!(path.core.branch.max_pos_a, 2);
        assert_eq!(path.core.branch.max_pos_b, 0);
        assert_eq!(path.core.branch.s[1], vec![-8, 9]);
    }

    #[test]
    fn test_branch_state_dropoff() {
        let target = b"AAAAAAAAAA";
        let mut branch = BranchState::new(target.len(), 3, 1);

        // Add 5 matching bases
        for _ in 0..5 {
            branch.na += 1;
            branch.update_score(b'A', target, 1, -1, 3, 1, 3);
        }
        let score_after_matches = branch.max_score;
        assert!(score_after_matches > 0);

        // Add many mismatches — should eventually fail
        let mut failed = false;
        for _ in 0..20 {
            branch.na += 1;
            if !branch.update_score(b'T', target, 1, -1, 3, 1, 3) {
                failed = true;
                break;
            }
        }
        assert!(
            failed,
            "Should fail after enough mismatches with small dropoff"
        );
    }

    #[test]
    fn test_guided_extend_empty_target() {
        let kmers = KmerCount::new(21);
        let kmer = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let params = GuidedParams::default();
        let result = guided_extend_right(&kmers, &kmer, &[], 21, &params);
        assert!(result.reached_target_end);
        assert!(result.sequence.is_empty());
    }
}
