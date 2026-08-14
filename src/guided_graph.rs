//! Simplified guided-graph helper for target-guided assembly experiments.
//!
//! This module models a smaller segment graph inspired by SKESA's
//! `CGuidedGraph`, but it does not implement full upstream SAUTE graph
//! construction, cleanup, scoring, or GFA/variant output parity; see DEV-017 in
//! `TRANSLATION_AUDIT_PLAN.md`.

use std::collections::{BTreeSet, HashMap};
use std::hash::{BuildHasher, Hash};

use crate::gfa::{GfaGraph, GfaSegment};
use crate::guided_path::{
    PathBase as GuidedPathBase, PathBaseKmer, PathChunk, GUIDED_LEFT_FORK, GUIDED_RIGHT_FORK,
    GUIDED_SECONDARY_KMER,
};
use crate::kmer::{Kmer, KmerN};
use crate::model::complement;

/// A base in a path through the graph
#[derive(Clone, Debug)]
pub struct PathBase {
    pub base: char,
    pub fork: i32,
}

impl PathBase {
    pub fn new(base: char) -> Self {
        Self { base, fork: 0 }
    }
}

impl From<GuidedPathBase> for PathBase {
    fn from(base: GuidedPathBase) -> Self {
        Self {
            base: base.nt,
            fork: base.fork,
        }
    }
}

/// A segment in the guided graph
#[derive(Clone, Debug)]
pub struct SeqSegment {
    /// DNA sequence of this segment
    pub seq: Vec<PathBase>,
    /// Left connections: position -> list of (segment_id, position) pairs
    pub left_connections: HashMap<i32, Vec<(usize, i32)>>,
    /// Right connections: position -> list of (segment_id, position) pairs
    pub right_connections: HashMap<i32, Vec<(usize, i32)>>,
    /// Number of bases at left end that are not aligned to target
    pub not_aligned_left: i32,
    /// Number of bases at right end that are not aligned to target
    pub not_aligned_right: i32,
}

impl SeqSegment {
    pub fn new(seq: Vec<PathBase>, not_aligned_left: i32, not_aligned_right: i32) -> Self {
        SeqSegment {
            seq,
            left_connections: HashMap::new(),
            right_connections: HashMap::new(),
            not_aligned_left,
            not_aligned_right,
        }
    }

    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    /// Get the sequence as a string
    pub fn sequence_string(&self) -> String {
        self.seq.iter().map(|b| b.base).collect()
    }
}

/// An anchor: a k-mer at a known position on the target
#[derive(Clone, Debug, Hash, PartialEq, Eq)]
pub struct Anchor<K = NodeKey> {
    /// Canonical k-mer key
    pub kmer_key: K,
    /// Position on the target (right end of k-mer)
    pub target_pos: i32,
}

/// Inline guided-graph node key.
///
/// C++ stores guided graph hooks keyed by `Node` / `LargeInt<N>`. This wrapper
/// keeps the Rust key inline for the supported SKESA precision range instead
/// of allocating a `Vec<u64>` for every anchor and not-aligned hook.
#[derive(Clone, Copy, Debug, Hash, PartialEq, Eq)]
pub struct NodeKey {
    words: [u64; 16],
    len: usize,
}

impl NodeKey {
    pub fn from_kmer(kmer: &Kmer) -> Self {
        let words = kmer.as_words();
        debug_assert!(words.len() <= 16);
        let mut key = Self {
            words: [0; 16],
            len: words.len(),
        };
        key.words[..words.len()].copy_from_slice(words);
        key
    }

    pub fn from_kmer_n<const N: usize>(kmer: &KmerN<N>) -> Self {
        debug_assert!(N <= 16);
        let mut key = Self {
            words: [0; 16],
            len: N,
        };
        key.words[..N].copy_from_slice(kmer.as_words());
        key
    }

    pub(crate) fn to_kmer_n<const N: usize>(&self) -> Option<KmerN<N>> {
        (self.len == N).then(|| KmerN::from_words(&self.words[..self.len]))
    }

    #[cfg(test)]
    fn from_words(words: &[u64]) -> Self {
        debug_assert!(words.len() <= 16);
        let mut key = Self {
            words: [0; 16],
            len: words.len(),
        };
        key.words[..words.len()].copy_from_slice(words);
        key
    }
}

/// The guided graph: manages segments, connections, and anchors
pub struct GuidedGraph<K = NodeKey> {
    /// All segments in the graph
    segments: Vec<SeqSegment>,
    /// K-mer length for the assembly
    kmer_len: usize,
    /// Secondary graph k-mer length used by SAUTE fork propagation.
    secondary_kmer_len: usize,
    /// Left anchors: anchor -> (segment_id, position)
    left_anchors: HashMap<Anchor<K>, (usize, i32)>,
    /// Right anchors: anchor -> (segment_id, position)
    right_anchors: HashMap<Anchor<K>, (usize, i32)>,
    /// Not-aligned entry points: node_key -> list of (segment_id, position)
    not_aligned: HashMap<K, Vec<(usize, i32)>>,
    /// Current assembly chain: (segment_id, bases_used, cumulative_len)
    last_segments: Vec<(usize, usize, usize)>,
    /// Current assembly chain by segment: bases used from segment and cumulative length.
    last_chain: HashMap<usize, (usize, usize)>,
    /// Target sequence for this assembly
    target: String,
}

impl GuidedGraph<NodeKey> {
    pub fn new(kmer_len: usize) -> Self {
        Self::new_for_key_with_secondary_kmer_len(kmer_len, kmer_len)
    }

    pub fn new_with_secondary_kmer_len(kmer_len: usize, secondary_kmer_len: usize) -> Self {
        Self::new_for_key_with_secondary_kmer_len(kmer_len, secondary_kmer_len)
    }

    pub(crate) fn try_clone_with_kmer_n<const N: usize>(&self) -> Option<GuidedGraph<KmerN<N>>> {
        Some(GuidedGraph {
            segments: self.segments.clone(),
            kmer_len: self.kmer_len,
            secondary_kmer_len: self.secondary_kmer_len,
            left_anchors: node_key_anchor_map_to_kmer_n(&self.left_anchors)?,
            right_anchors: node_key_anchor_map_to_kmer_n(&self.right_anchors)?,
            not_aligned: node_key_hook_map_to_kmer_n(&self.not_aligned)?,
            last_segments: self.last_segments.clone(),
            last_chain: self.last_chain.clone(),
            target: self.target.clone(),
        })
    }

    pub(crate) fn replace_from_kmer_n<const N: usize>(&mut self, graph: GuidedGraph<KmerN<N>>) {
        *self = graph.into_node_key_graph();
    }
}

fn node_key_anchor_map_to_kmer_n<const N: usize>(
    source: &HashMap<Anchor<NodeKey>, (usize, i32)>,
) -> Option<HashMap<Anchor<KmerN<N>>, (usize, i32)>> {
    let mut converted = HashMap::with_capacity(source.len());
    for (anchor, pos) in source {
        converted.insert(
            Anchor {
                kmer_key: anchor.kmer_key.to_kmer_n()?,
                target_pos: anchor.target_pos,
            },
            *pos,
        );
    }
    Some(converted)
}

fn node_key_hook_map_to_kmer_n<const N: usize>(
    source: &HashMap<NodeKey, Vec<(usize, i32)>>,
) -> Option<HashMap<KmerN<N>, Vec<(usize, i32)>>> {
    let mut converted = HashMap::with_capacity(source.len());
    for (node_key, hooks) in source {
        converted.insert(node_key.to_kmer_n()?, hooks.clone());
    }
    Some(converted)
}

impl<const N: usize> GuidedGraph<KmerN<N>> {
    pub(crate) fn into_node_key_graph(self) -> GuidedGraph<NodeKey> {
        GuidedGraph {
            segments: self.segments,
            kmer_len: self.kmer_len,
            secondary_kmer_len: self.secondary_kmer_len,
            left_anchors: kmer_n_anchor_map_to_node_key(self.left_anchors),
            right_anchors: kmer_n_anchor_map_to_node_key(self.right_anchors),
            not_aligned: kmer_n_hook_map_to_node_key(self.not_aligned),
            last_segments: self.last_segments,
            last_chain: self.last_chain,
            target: self.target,
        }
    }
}

fn kmer_n_anchor_map_to_node_key<const N: usize>(
    source: HashMap<Anchor<KmerN<N>>, (usize, i32)>,
) -> HashMap<Anchor<NodeKey>, (usize, i32)> {
    source
        .into_iter()
        .map(|(anchor, pos)| {
            (
                Anchor {
                    kmer_key: NodeKey::from_kmer_n(&anchor.kmer_key),
                    target_pos: anchor.target_pos,
                },
                pos,
            )
        })
        .collect()
}

fn kmer_n_hook_map_to_node_key<const N: usize>(
    source: HashMap<KmerN<N>, Vec<(usize, i32)>>,
) -> HashMap<NodeKey, Vec<(usize, i32)>> {
    source
        .into_iter()
        .map(|(node_key, hooks)| (NodeKey::from_kmer_n(&node_key), hooks))
        .collect()
}

impl<K> GuidedGraph<K>
where
    K: Clone + Eq + Hash,
{
    pub fn new_for_key(kmer_len: usize) -> Self {
        Self::new_for_key_with_secondary_kmer_len(kmer_len, kmer_len)
    }

    pub fn new_for_key_with_secondary_kmer_len(kmer_len: usize, secondary_kmer_len: usize) -> Self {
        GuidedGraph {
            segments: Vec::new(),
            kmer_len,
            secondary_kmer_len,
            left_anchors: HashMap::new(),
            right_anchors: HashMap::new(),
            not_aligned: HashMap::new(),
            last_segments: Vec::new(),
            last_chain: HashMap::new(),
            target: String::new(),
        }
    }

    /// Start a new assembly from an initial k-mer
    pub fn start_new_assembly(
        &mut self,
        init_kmer: &str,
        not_aligned_left: i32,
        not_aligned_right: i32,
    ) {
        self.last_segments.clear();
        self.last_chain.clear();
        self.not_aligned.clear();

        let seq: Vec<PathBase> = init_kmer.chars().map(PathBase::new).collect();
        self.add_segment_with_shift(
            seq,
            -(self.kmer_len as i32),
            not_aligned_left,
            not_aligned_right,
        );
    }

    /// Add a new segment to the graph
    #[cfg(test)]
    fn add_segment(
        &mut self,
        seq: Vec<PathBase>,
        not_aligned_left: i32,
        not_aligned_right: i32,
    ) -> usize {
        self.add_segment_with_shift(seq, 0, not_aligned_left, not_aligned_right)
    }

    fn add_segment_with_shift(
        &mut self,
        seq: Vec<PathBase>,
        starting_shift: i32,
        not_aligned_left: i32,
        not_aligned_right: i32,
    ) -> usize {
        let id = self.segments.len();
        let seg_len = seq.len();
        self.segments
            .push(SeqSegment::new(seq, not_aligned_left, not_aligned_right));
        self.push_last_segment(
            id,
            seg_len,
            (starting_shift + seg_len as i32).max(0) as usize,
        );
        id
    }

    /// Compatibility helper for adding plain bases to the right end.
    pub fn add_right_bases(&mut self, bases: &[char], not_aligned_right: i32) {
        if bases.is_empty() {
            return;
        }

        let chunk = PathChunk {
            starting_shift: self
                .last_segments
                .last()
                .map(|(_, _, len)| *len)
                .unwrap_or(0) as i32,
            not_aligned: not_aligned_right,
            seq: bases.iter().copied().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };
        self.add_right_segment(chunk, &HashMap::new(), &HashMap::new(), None);
    }

    /// Compatibility helper for adding plain bases to the left end.
    pub fn add_left_bases(&mut self, bases: &[char], not_aligned_left: i32) {
        if bases.is_empty() {
            return;
        }

        let chunk = PathChunk {
            starting_shift: self
                .last_segments
                .last()
                .map(|(_, _, len)| *len)
                .unwrap_or(0) as i32,
            not_aligned: not_aligned_left,
            seq: bases.iter().copied().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };
        self.add_left_segment(chunk, &HashMap::new(), &HashMap::new(), None);
    }

    /// Port of `CGuidedGraph::AddLeftSegment`.
    pub fn add_left_segment<SA, SN>(
        &mut self,
        mut chunk: PathChunk,
        left_anchors: &HashMap<Anchor<K>, i32, SA>,
        left_not_aligned: &HashMap<K, i32, SN>,
        hook: Option<(usize, i32)>,
    ) where
        SA: BuildHasher,
        SN: BuildHasher,
    {
        if chunk.seq.is_empty() || self.last_segments.is_empty() {
            return;
        }

        chunk.seq.reverse();
        for base in &mut chunk.seq {
            base.nt = complement(base.nt);
        }
        let segment: Vec<PathBase> = chunk.seq.iter().cloned().map(PathBase::from).collect();
        let starting_shift = chunk.starting_shift;
        let not_aligned = chunk.not_aligned;
        let (prev_segment_id, shift, _) = *self.last_segments.last().unwrap();
        let shift = shift as i32;

        let fork_flags: Vec<i32> = segment.iter().map(|base| base.fork).collect();
        let new_segment_id = self.add_segment_with_shift(segment, starting_shift, not_aligned, 0);
        let plen = self.segments[prev_segment_id].len() as i32;
        let nlen = self.segments[new_segment_id].len() as i32;
        let prev_pos = plen - shift;
        self.push_connection(prev_segment_id, false, prev_pos, (new_segment_id, nlen - 1));
        self.push_connection(new_segment_id, true, nlen - 1, (prev_segment_id, prev_pos));

        self.propagate_left_segment_forks(new_segment_id, &fork_flags);

        if let Some((next_segment_id, kmer_end)) = hook {
            if next_segment_id < self.segments.len() {
                let inherited = self.segments[next_segment_id]
                    .left_connections
                    .get(&kmer_end)
                    .cloned()
                    .unwrap_or_default();
                for &(conn_seg_id, conn_pos) in &inherited {
                    self.push_connection(conn_seg_id, true, conn_pos, (new_segment_id, 0));
                }
                self.segments[new_segment_id]
                    .left_connections
                    .insert(0, inherited);
                if kmer_end > 0 {
                    self.push_connection(new_segment_id, false, 0, (next_segment_id, kmer_end - 1));
                    self.push_connection(next_segment_id, true, kmer_end - 1, (new_segment_id, 0));
                }
            }
        }

        for (anchor, offset) in left_anchors {
            self.left_anchors
                .entry(anchor.clone())
                .or_insert((new_segment_id, nlen - 1 - *offset));
        }
        for (node_key, offset) in left_not_aligned {
            self.add_not_aligned_hook(node_key.clone(), new_segment_id, nlen - 1 - *offset);
        }
    }

    /// Port of `CGuidedGraph::AddRightSegment`.
    pub fn add_right_segment<SA, SN>(
        &mut self,
        chunk: PathChunk,
        right_anchors: &HashMap<Anchor<K>, i32, SA>,
        right_not_aligned: &HashMap<K, i32, SN>,
        hook: Option<(usize, i32)>,
    ) where
        SA: BuildHasher,
        SN: BuildHasher,
    {
        if chunk.seq.is_empty() || self.last_segments.is_empty() {
            return;
        }

        let segment: Vec<PathBase> = chunk.seq.iter().cloned().map(PathBase::from).collect();
        let starting_shift = chunk.starting_shift;
        let not_aligned = chunk.not_aligned;
        let (prev_segment_id, shift, _) = *self.last_segments.last().unwrap();
        let shift = shift as i32;

        let fork_flags: Vec<i32> = segment.iter().map(|base| base.fork).collect();
        let new_segment_id = self.add_segment_with_shift(segment, starting_shift, 0, not_aligned);
        let nlen = self.segments[new_segment_id].len() as i32;
        let prev_pos = shift - 1;
        self.push_connection(prev_segment_id, true, prev_pos, (new_segment_id, 0));
        self.push_connection(new_segment_id, false, 0, (prev_segment_id, prev_pos));

        self.propagate_right_segment_forks(new_segment_id, &fork_flags);

        if let Some((next_segment_id, kmer_end)) = hook {
            if next_segment_id < self.segments.len() {
                let inherited = self.segments[next_segment_id]
                    .right_connections
                    .get(&kmer_end)
                    .cloned()
                    .unwrap_or_default();
                for &(conn_seg_id, conn_pos) in &inherited {
                    self.push_connection(conn_seg_id, false, conn_pos, (new_segment_id, nlen - 1));
                }
                self.segments[new_segment_id]
                    .right_connections
                    .insert(nlen - 1, inherited);
                if kmer_end < self.segments[next_segment_id].len() as i32 - 1 {
                    self.push_connection(
                        new_segment_id,
                        true,
                        nlen - 1,
                        (next_segment_id, kmer_end + 1),
                    );
                    self.push_connection(
                        next_segment_id,
                        false,
                        kmer_end + 1,
                        (new_segment_id, nlen - 1),
                    );
                }
            }
        }

        for (anchor, offset) in right_anchors {
            self.right_anchors
                .entry(anchor.clone())
                .or_insert((new_segment_id, *offset));
        }
        for (node_key, offset) in right_not_aligned {
            self.add_not_aligned_hook(node_key.clone(), new_segment_id, *offset);
        }
    }

    /// Register a left anchor at a known target position
    pub fn add_left_anchor(&mut self, kmer_key: K, target_pos: i32, seg_id: usize, seg_pos: i32) {
        let anchor = Anchor {
            kmer_key,
            target_pos,
        };
        self.left_anchors.insert(anchor, (seg_id, seg_pos));
    }

    /// Register a right anchor
    pub fn add_right_anchor(&mut self, kmer_key: K, target_pos: i32, seg_id: usize, seg_pos: i32) {
        let anchor = Anchor {
            kmer_key,
            target_pos,
        };
        self.right_anchors.insert(anchor, (seg_id, seg_pos));
    }

    /// Register a not-aligned hook for a graph node.
    ///
    /// Upstream stores these hooks from `AddLeftSegment`/`AddRightSegment`
    /// using `emplace_front`; inserting at the front preserves newest-first
    /// lookup order for the `Known*NotAligned` checks.
    pub fn add_not_aligned_hook(&mut self, node_key: K, seg_id: usize, seg_pos: i32) {
        self.not_aligned
            .entry(node_key)
            .or_default()
            .insert(0, (seg_id, seg_pos));
    }

    /// Check if a left anchor exists at a given k-mer and position
    pub fn known_left_anchor(&self, kmer_key: K, target_pos: i32) -> Option<&(usize, i32)> {
        let anchor = Anchor {
            kmer_key,
            target_pos,
        };
        let ancp = self.left_anchors.get(&anchor)?;
        let seg_len = self.segments.get(ancp.0)?.len();
        match self.last_chain.get(&ancp.0) {
            Some((bases_used, _)) if *bases_used >= seg_len.saturating_sub(ancp.1 as usize) => None,
            _ => Some(ancp),
        }
    }

    /// Check if a right anchor exists
    pub fn known_right_anchor(&self, kmer_key: K, target_pos: i32) -> Option<&(usize, i32)> {
        let anchor = Anchor {
            kmer_key,
            target_pos,
        };
        let ancp = match self.right_anchors.get(&anchor) {
            Some(ancp) => ancp,
            None => return None,
        };
        match self.last_chain.get(&ancp.0) {
            Some((bases_used, _)) if bases_used.saturating_sub(1) >= ancp.1 as usize => None,
            _ => Some(ancp),
        }
    }

    /// Port of `CGuidedGraph::KnownRightNotAligned`.
    pub fn known_right_not_aligned<N>(
        &self,
        node_key: K,
        chunk_len: i32,
        starting_shift: i32,
        assembled_seq: &[PathBaseKmer<N>],
    ) -> Option<(usize, i32)> {
        if chunk_len == assembled_seq.len() as i32 {
            return None;
        }
        let hooks = self.not_aligned.get(&node_key)?;
        let mismatch_fraction = 0.2;
        for &hook in hooks {
            let (seg_id, match_pos) = hook;
            let Some(&(bases_used, cumulative_len)) = self.last_chain.get(&seg_id) else {
                continue;
            };
            let fork_pos = bases_used as i32 - 1;
            let template_len = match_pos - fork_pos;
            let chain_len = starting_shift + chunk_len - cumulative_len as i32;
            if template_len < 0 || chain_len < 0 {
                return None;
            }
            let mut diff = (template_len - chain_len).abs();
            let max_p = template_len.min(chain_len);
            for p in (self.kmer_len as i32 + 1)..=max_p {
                if (diff as f64) > mismatch_fraction * chain_len as f64 {
                    break;
                }
                let Some(assembled_idx) = assembled_seq.len().checked_sub(p as usize) else {
                    return None;
                };
                let Some(assembled_base) = assembled_seq.get(assembled_idx) else {
                    return None;
                };
                let seg_pos = match_pos + 1 - p;
                let Some(segment_base) = self
                    .segments
                    .get(seg_id)
                    .and_then(|seg| seg.seq.get(seg_pos as usize))
                else {
                    return None;
                };
                if assembled_base.base.nt != segment_base.base {
                    diff += 1;
                }
            }
            return (diff as f64 <= mismatch_fraction * chain_len as f64).then_some(hook);
        }
        None
    }

    /// Port of `CGuidedGraph::KnownLeftNotAligned`.
    pub fn known_left_not_aligned<N>(
        &self,
        node_key: K,
        chunk_len: i32,
        starting_shift: i32,
        assembled_seq: &[PathBaseKmer<N>],
    ) -> Option<(usize, i32)> {
        if chunk_len == assembled_seq.len() as i32 {
            return None;
        }
        let hooks = self.not_aligned.get(&node_key)?;
        let mismatch_fraction = 0.2;
        for &hook in hooks {
            let (seg_id, match_pos) = hook;
            let Some(&(bases_used, cumulative_len)) = self.last_chain.get(&seg_id) else {
                continue;
            };
            let Some(segment) = self.segments.get(seg_id) else {
                return None;
            };
            let fork_pos = segment.len() as i32 - bases_used as i32;
            let template_len = fork_pos - match_pos + 1;
            let chain_len = starting_shift + chunk_len - cumulative_len as i32;
            if template_len < 0 || chain_len < 0 {
                return None;
            }
            let mut diff = (template_len - chain_len).abs();
            let max_p = template_len.min(chain_len);
            for p in (self.kmer_len as i32 + 1)..=max_p {
                if (diff as f64) > mismatch_fraction * chain_len as f64 {
                    break;
                }
                let Some(assembled_idx) = assembled_seq.len().checked_sub(p as usize) else {
                    return None;
                };
                let Some(assembled_base) = assembled_seq.get(assembled_idx) else {
                    return None;
                };
                let seg_pos = match_pos + p - 1;
                let Some(segment_base) = segment.seq.get(seg_pos as usize) else {
                    return None;
                };
                if complement(assembled_base.base.nt) != segment_base.base {
                    diff += 1;
                }
            }
            return (diff as f64 <= mismatch_fraction * chain_len as f64).then_some(hook);
        }
        None
    }

    /// Port of `CGuidedGraph::CleanBranch`.
    pub fn clean_branch(&mut self) {
        self.last_segments.truncate(1);
        self.last_chain.clear();
    }

    /// Port of `CGuidedGraph::RewindLeftBranch`.
    pub fn rewind_left_branch(&mut self, starting_shift: i32, anchor_frac: f64) {
        while self.last_segments.len() > 1 {
            let prev_cumulative = self.last_segments[self.last_segments.len() - 2].2 as i32;
            if prev_cumulative < starting_shift {
                break;
            }
            let Some((seg_id, _, _)) = self.last_segments.pop() else {
                break;
            };
            self.last_chain.remove(&seg_id);

            if self.should_remove_left_dangling(seg_id, anchor_frac) {
                self.detach_left_dangling_segment(seg_id);
            }
        }
        self.truncate_last_segment_to_shift(starting_shift);
    }

    /// Port of `CGuidedGraph::RewindRightBranch`.
    pub fn rewind_right_branch(&mut self, starting_shift: i32, anchor_frac: f64) {
        while self.last_segments.len() > 1 {
            let prev_cumulative = self.last_segments[self.last_segments.len() - 2].2 as i32;
            if prev_cumulative < starting_shift {
                break;
            }
            let Some((seg_id, _, _)) = self.last_segments.pop() else {
                break;
            };
            self.last_chain.remove(&seg_id);

            if self.should_remove_right_dangling(seg_id, anchor_frac) {
                self.detach_right_dangling_segment(seg_id);
            }
        }
        self.truncate_last_segment_to_shift(starting_shift);
    }

    /// Port of `CGuidedGraph::StepRight`.
    pub fn step_right(&self, pos: (usize, i32)) -> Option<(usize, i32)> {
        let (seg_id, mut p) = pos;
        let seg = self.segments.get(seg_id)?;
        p += 1;
        if p < seg.len() as i32 {
            return Some((seg_id, p));
        }
        let (_, conns) = seg.right_connections.iter().max_by_key(|(pos, _)| *pos)?;
        conns.first().copied()
    }

    /// Port of `CGuidedGraph::StepLeft`.
    pub fn step_left(&self, pos: (usize, i32)) -> Option<(usize, i32)> {
        let (seg_id, mut p) = pos;
        let seg = self.segments.get(seg_id)?;
        p -= 1;
        if p >= 0 {
            return Some((seg_id, p));
        }
        let (_, conns) = seg.left_connections.iter().min_by_key(|(pos, _)| *pos)?;
        conns.first().copied()
    }

    /// Port of `CGuidedGraph::RemoveNotAlignedSegments`.
    pub fn remove_not_aligned_segments(&mut self, anchor_frac: f64) {
        self.last_segments.clear();
        self.last_chain.clear();
        self.not_aligned.clear();

        let mut remove = vec![false; self.segments.len()];
        let mut not_aligned_rights: Vec<usize> = self
            .segments
            .iter()
            .enumerate()
            .filter_map(|(idx, _)| {
                self.should_remove_right_dangling(idx, anchor_frac)
                    .then_some(idx)
            })
            .collect();
        let mut not_aligned_lefts: Vec<usize> = self
            .segments
            .iter()
            .enumerate()
            .filter_map(|(idx, _)| {
                self.should_remove_left_dangling(idx, anchor_frac)
                    .then_some(idx)
            })
            .collect();

        while let Some(seg_id) = not_aligned_rights.pop() {
            if remove[seg_id] || !self.should_remove_right_dangling(seg_id, anchor_frac) {
                continue;
            }
            let left_connections = std::mem::take(&mut self.segments[seg_id].left_connections);
            for (ipos, partners) in left_connections {
                for (partner_id, partner_pos) in partners {
                    self.remove_connection(partner_id, true, partner_pos, (seg_id, ipos));
                    if partner_id < self.segments.len()
                        && !remove[partner_id]
                        && self.should_remove_right_dangling(partner_id, anchor_frac)
                    {
                        not_aligned_rights.push(partner_id);
                    }
                }
            }
            remove[seg_id] = true;
        }

        while let Some(seg_id) = not_aligned_lefts.pop() {
            if remove[seg_id] || !self.should_remove_left_dangling(seg_id, anchor_frac) {
                continue;
            }
            let right_connections = std::mem::take(&mut self.segments[seg_id].right_connections);
            for (ipos, partners) in right_connections {
                for (partner_id, partner_pos) in partners {
                    self.remove_connection(partner_id, false, partner_pos, (seg_id, ipos));
                    if partner_id < self.segments.len()
                        && !remove[partner_id]
                        && self.should_remove_left_dangling(partner_id, anchor_frac)
                    {
                        not_aligned_lefts.push(partner_id);
                    }
                }
            }
            remove[seg_id] = true;
        }

        self.compact_removed_segments(&remove);
    }

    /// Port of `CGuidedGraph::GetGFAGraph`.
    pub fn get_gfa_graph(&self) -> GfaGraph {
        #[derive(Clone)]
        struct SplitSegment {
            seq: Vec<PathBase>,
            left_connections: HashMap<i32, Vec<(usize, i32)>>,
            right_connections: HashMap<i32, Vec<(usize, i32)>>,
            not_aligned_left: i32,
            not_aligned_right: i32,
        }

        let mut segments: Vec<SplitSegment> = Vec::new();
        let mut link_map: HashMap<(usize, i32), (usize, i32)> = HashMap::new();

        for (orig_id, orig_seg) in self.segments.iter().enumerate().rev() {
            if orig_seg.is_empty() {
                continue;
            }
            let mut break_points = BTreeSet::new();
            for &pos in orig_seg.left_connections.keys() {
                if pos > 0 {
                    break_points.insert(pos - 1);
                }
            }
            for &pos in orig_seg.right_connections.keys() {
                if pos < orig_seg.len() as i32 - 1 {
                    break_points.insert(pos);
                }
            }

            let mut left = 0_i32;
            let mut ranges = Vec::new();
            for right in break_points {
                ranges.push((left, right));
                left = right + 1;
            }
            ranges.push((left, orig_seg.len() as i32 - 1));

            for (left, right) in ranges {
                if right < left {
                    continue;
                }
                let len = (right - left + 1) as usize;
                let mut seg = SplitSegment {
                    seq: orig_seg.seq[left as usize..left as usize + len].to_vec(),
                    left_connections: HashMap::new(),
                    right_connections: HashMap::new(),
                    not_aligned_left: if left == 0 {
                        orig_seg.not_aligned_left
                    } else {
                        0
                    },
                    not_aligned_right: if right == orig_seg.len() as i32 - 1 {
                        orig_seg.not_aligned_right
                    } else {
                        0
                    },
                };

                if let Some(conns) = orig_seg.left_connections.get(&left) {
                    seg.left_connections.insert(0, conns.clone());
                }
                if let Some(conns) = orig_seg.right_connections.get(&right) {
                    seg.right_connections.insert(len as i32 - 1, conns.clone());
                }

                if left > 0 {
                    let prev_idx = segments.len() - 1;
                    let prev_right = segments[prev_idx].seq.len() as i32 - 1;
                    segments[prev_idx]
                        .right_connections
                        .entry(prev_right)
                        .or_default()
                        .insert(0, (orig_id, left));
                    seg.left_connections
                        .entry(0)
                        .or_default()
                        .insert(0, (orig_id, left - 1));
                }

                let split_idx = segments.len();
                link_map.insert((orig_id, left), (split_idx, 0));
                link_map.insert((orig_id, right), (split_idx, len as i32 - 1));
                segments.push(seg);
            }
        }

        let mut gfa = GfaGraph::new_with_target(self.target.clone(), self.kmer_len);
        let gfa_segments: Vec<_> = segments
            .iter()
            .map(|seg| {
                let mut gfa_seg = GfaSegment::new(seg.seq.iter().map(|base| base.base).collect());
                gfa_seg.forks = seg.seq.iter().map(|base| base.fork).collect();
                gfa_seg.left_len = seg.not_aligned_left;
                gfa_seg.right_len = seg.not_aligned_right;
                gfa.push_segment_back(gfa_seg)
            })
            .collect();

        for (idx, seg) in segments.iter().enumerate() {
            if let Some((_, conns)) = seg.left_connections.iter().min_by_key(|(pos, _)| *pos) {
                for conn in conns {
                    if let Some(&(mapped_idx, _)) = link_map.get(conn) {
                        gfa_segments[idx]
                            .lock()
                            .expect("GFA segment mutex poisoned")
                            .left_connections
                            .push_front(std::sync::Arc::downgrade(&gfa_segments[mapped_idx]));
                    }
                }
            }
            if let Some((_, conns)) = seg.right_connections.iter().min_by_key(|(pos, _)| *pos) {
                for conn in conns {
                    if let Some(&(mapped_idx, _)) = link_map.get(conn) {
                        gfa_segments[idx]
                            .lock()
                            .expect("GFA segment mutex poisoned")
                            .right_connections
                            .push_front(std::sync::Arc::downgrade(&gfa_segments[mapped_idx]));
                    }
                }
            }
        }

        Self::propagate_gfa_not_aligned(&mut gfa);
        Self::clear_gfa_not_aligned_with_aligned_connections(&mut gfa);
        Self::clip_gfa_not_aligned(&mut gfa);
        for seg in &mut gfa.segments {
            let mut seg = seg.lock().expect("GFA segment mutex poisoned");
            seg.left_len = 0;
            seg.right_len = 0;
        }
        gfa
    }

    /// Get all non-empty segments as sequences
    pub fn get_segments(&self) -> Vec<String> {
        self.segments
            .iter()
            .filter(|s| !s.is_empty())
            .map(|s| s.sequence_string())
            .collect()
    }

    /// Number of non-empty segments
    pub fn segment_count(&self) -> usize {
        self.segments.iter().filter(|s| !s.is_empty()).count()
    }

    /// Total bases in all segments
    pub fn total_bases(&self) -> usize {
        self.segments.iter().map(|s| s.len()).sum()
    }

    /// Port of `CGuidedGraph::Total`.
    pub fn total(&self) -> usize {
        self.total_bases()
    }

    pub fn size(&self) -> usize {
        self.segments.len()
    }

    pub fn secondary_kmer_len(&self) -> usize {
        self.secondary_kmer_len
    }

    /// Get the assembled chain as a single sequence
    pub fn chain_sequence(&self) -> String {
        let mut result = String::new();
        for &(seg_id, _, _) in &self.last_segments {
            if seg_id < self.segments.len() {
                result.push_str(&self.segments[seg_id].sequence_string());
            }
        }
        result
    }

    /// Set the target sequence
    pub fn set_target(&mut self, target: &str) {
        self.target = target.to_string();
    }

    /// Get target reference
    pub fn target(&self) -> &str {
        &self.target
    }

    fn push_last_segment(&mut self, seg_id: usize, bases_used: usize, cumulative_len: usize) {
        self.last_segments
            .push((seg_id, bases_used, cumulative_len));
        self.last_chain.insert(seg_id, (bases_used, cumulative_len));
    }

    fn truncate_last_segment_to_shift(&mut self, starting_shift: i32) {
        if self.last_segments.len() <= 1 {
            return;
        }
        let prev_cumulative = self.last_segments[self.last_segments.len() - 2].2 as i32;
        let len_in_seg = starting_shift - prev_cumulative;
        if len_in_seg <= 0 {
            return;
        }
        let last_idx = self.last_segments.len() - 1;
        let seg_id = self.last_segments[last_idx].0;
        self.last_segments[last_idx].1 = len_in_seg as usize;
        self.last_segments[last_idx].2 = starting_shift as usize;
        self.last_chain
            .insert(seg_id, (len_in_seg as usize, starting_shift as usize));
    }

    fn push_connection(&mut self, seg_id: usize, right_side: bool, pos: i32, target: (usize, i32)) {
        let Some(seg) = self.segments.get_mut(seg_id) else {
            return;
        };
        let connections = if right_side {
            &mut seg.right_connections
        } else {
            &mut seg.left_connections
        };
        connections.entry(pos).or_default().insert(0, target);
    }

    fn or_fork(&mut self, pos: Option<(usize, i32)>, fork: i32) {
        if fork == 0 {
            return;
        }
        let Some((seg_id, seg_pos)) = pos else {
            return;
        };
        let Some(base) = self
            .segments
            .get_mut(seg_id)
            .and_then(|seg| seg.seq.get_mut(seg_pos as usize))
        else {
            return;
        };
        base.fork |= fork;
    }

    fn propagate_left_segment_forks(&mut self, new_segment_id: usize, fork_flags: &[i32]) {
        let mut left_fork = self.step_right((new_segment_id, 0));
        let mut right_fork = Some((new_segment_id, 0));
        let mut right_fork_secondary = Some((new_segment_id, 0));
        for _ in 0..self.kmer_len.saturating_sub(1) {
            right_fork = right_fork.and_then(|pos| self.step_right(pos));
        }
        for _ in 0..self.kmer_len.saturating_sub(1) {
            right_fork_secondary = right_fork_secondary.and_then(|pos| self.step_right(pos));
        }

        for &fork in fork_flags {
            if fork & GUIDED_RIGHT_FORK != 0 {
                self.or_fork(left_fork, GUIDED_LEFT_FORK);
            }
            if fork & GUIDED_LEFT_FORK != 0 {
                let target = if fork & GUIDED_SECONDARY_KMER != 0 {
                    right_fork_secondary
                } else {
                    right_fork
                };
                self.or_fork(target, GUIDED_RIGHT_FORK);
            }
            left_fork = left_fork.and_then(|pos| self.step_right(pos));
            right_fork = right_fork.and_then(|pos| self.step_right(pos));
            right_fork_secondary = right_fork_secondary.and_then(|pos| self.step_right(pos));
        }
    }

    fn propagate_right_segment_forks(&mut self, new_segment_id: usize, fork_flags: &[i32]) {
        let nlen = self.segments[new_segment_id].len() as i32;
        let mut right_fork = self.step_left((new_segment_id, nlen - 1));
        let mut left_fork = Some((new_segment_id, nlen - 1));
        let mut left_fork_secondary = Some((new_segment_id, nlen - 1));
        for _ in 0..self.kmer_len.saturating_sub(1) {
            left_fork = left_fork.and_then(|pos| self.step_left(pos));
        }
        for _ in 0..self.secondary_kmer_len.saturating_sub(1) {
            left_fork_secondary = left_fork_secondary.and_then(|pos| self.step_left(pos));
        }

        for &fork in fork_flags.iter().rev() {
            let left_target = if fork & GUIDED_SECONDARY_KMER != 0 {
                left_fork_secondary
            } else {
                left_fork
            };
            self.or_fork(left_target, fork & GUIDED_LEFT_FORK);
            self.or_fork(right_fork, fork & GUIDED_RIGHT_FORK);
            left_fork = left_fork.and_then(|pos| self.step_left(pos));
            left_fork_secondary = left_fork_secondary.and_then(|pos| self.step_left(pos));
            right_fork = right_fork.and_then(|pos| self.step_left(pos));
        }
    }

    fn should_remove_left_dangling(&self, seg_id: usize, anchor_frac: f64) -> bool {
        let Some(seg) = self.segments.get(seg_id) else {
            return false;
        };
        !seg.is_empty()
            && seg.not_aligned_left > seg.len() as i32 + (anchor_frac * self.kmer_len as f64) as i32
            && seg.left_connections.is_empty()
    }

    fn should_remove_right_dangling(&self, seg_id: usize, anchor_frac: f64) -> bool {
        let Some(seg) = self.segments.get(seg_id) else {
            return false;
        };
        !seg.is_empty()
            && seg.not_aligned_right
                > seg.len() as i32 + (anchor_frac * self.kmer_len as f64) as i32
            && seg.right_connections.is_empty()
    }

    fn detach_left_dangling_segment(&mut self, seg_id: usize) {
        let right_conns = std::mem::take(&mut self.segments[seg_id].right_connections);
        for (ipos, partners) in right_conns {
            for (partner_id, partner_pos) in partners {
                self.remove_connection(partner_id, false, partner_pos, (seg_id, ipos));
            }
        }
        self.clear_removed_segment(seg_id);
    }

    fn detach_right_dangling_segment(&mut self, seg_id: usize) {
        let left_conns = std::mem::take(&mut self.segments[seg_id].left_connections);
        for (ipos, partners) in left_conns {
            for (partner_id, partner_pos) in partners {
                self.remove_connection(partner_id, true, partner_pos, (seg_id, ipos));
            }
        }
        self.clear_removed_segment(seg_id);
    }

    fn remove_connection(
        &mut self,
        seg_id: usize,
        right_side: bool,
        pos: i32,
        target: (usize, i32),
    ) {
        let Some(seg) = self.segments.get_mut(seg_id) else {
            return;
        };
        let connections = if right_side {
            &mut seg.right_connections
        } else {
            &mut seg.left_connections
        };
        let Some(conns) = connections.get_mut(&pos) else {
            return;
        };
        conns.retain(|&conn| conn != target);
        if conns.is_empty() {
            connections.remove(&pos);
        }
    }

    fn clear_removed_segment(&mut self, seg_id: usize) {
        if let Some(seg) = self.segments.get_mut(seg_id) {
            seg.left_connections.clear();
            seg.right_connections.clear();
            seg.seq.clear();
        }
        self.last_chain.remove(&seg_id);
        self.remove_not_aligned_hooks_for_segment(seg_id);
    }

    fn remove_not_aligned_hooks_for_segment(&mut self, seg_id: usize) {
        self.not_aligned.retain(|_, hooks| {
            hooks.retain(|&(hook_seg_id, _)| hook_seg_id != seg_id);
            !hooks.is_empty()
        });
    }

    fn compact_removed_segments(&mut self, remove: &[bool]) {
        if !remove.iter().any(|&removed| removed) {
            return;
        }

        let mut remap = vec![None; self.segments.len()];
        let mut old_segments = std::mem::take(&mut self.segments);
        let mut segments =
            Vec::with_capacity(old_segments.len() - remove.iter().filter(|&&r| r).count());
        for (old_idx, segment) in old_segments.drain(..).enumerate() {
            if !remove[old_idx] {
                remap[old_idx] = Some(segments.len());
                segments.push(segment);
            }
        }

        for segment in &mut segments {
            Self::remap_connections(&mut segment.left_connections, &remap);
            Self::remap_connections(&mut segment.right_connections, &remap);
        }
        self.segments = segments;

        Self::remap_anchor_map(&mut self.left_anchors, &remap);
        Self::remap_anchor_map(&mut self.right_anchors, &remap);
        self.not_aligned.retain(|_, hooks| {
            for hook in hooks.iter_mut() {
                let Some(new_idx) = remap.get(hook.0).copied().flatten() else {
                    hook.0 = usize::MAX;
                    continue;
                };
                hook.0 = new_idx;
            }
            hooks.retain(|&(seg_id, _)| seg_id != usize::MAX);
            !hooks.is_empty()
        });

        self.last_segments = self
            .last_segments
            .iter()
            .filter_map(|&(seg_id, bases_used, cumulative_len)| {
                remap
                    .get(seg_id)
                    .copied()
                    .flatten()
                    .map(|new_id| (new_id, bases_used, cumulative_len))
            })
            .collect();
        self.last_chain = self
            .last_chain
            .iter()
            .filter_map(|(&seg_id, &chain)| {
                remap
                    .get(seg_id)
                    .copied()
                    .flatten()
                    .map(|new_id| (new_id, chain))
            })
            .collect();
    }

    fn remap_connections(
        connections: &mut HashMap<i32, Vec<(usize, i32)>>,
        remap: &[Option<usize>],
    ) {
        connections.retain(|_, targets| {
            let mut remapped = Vec::with_capacity(targets.len());
            for &(seg_id, pos) in targets.iter() {
                if let Some(Some(new_id)) = remap.get(seg_id) {
                    remapped.push((*new_id, pos));
                }
            }
            *targets = remapped;
            !targets.is_empty()
        });
    }

    fn remap_anchor_map(anchors: &mut HashMap<Anchor<K>, (usize, i32)>, remap: &[Option<usize>]) {
        anchors.retain(|_, value| {
            if let Some(Some(new_id)) = remap.get(value.0) {
                value.0 = *new_id;
                true
            } else {
                false
            }
        });
    }

    fn propagate_gfa_not_aligned(gfa: &mut GfaGraph) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            let segments = gfa.segments.iter().cloned().collect::<Vec<_>>();
            for segment in segments {
                let len = segment.lock().expect("GFA segment mutex poisoned").len() as i32;
                let left_len = segment.lock().expect("GFA segment mutex poisoned").left_len;
                if left_len > len {
                    let propagated = left_len - len;
                    let right_connections = segment
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .right_connections
                        .iter()
                        .cloned()
                        .collect::<Vec<_>>();
                    for conn in right_connections {
                        if let Some(target) = conn.upgrade() {
                            let mut target = target.lock().expect("GFA segment mutex poisoned");
                            target.left_len = propagated;
                            if target.left_len > target.len() as i32 {
                                keep_doing = true;
                            }
                        }
                    }
                    segment.lock().expect("GFA segment mutex poisoned").left_len = len;
                }
                let right_len = segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .right_len;
                if right_len > len {
                    let propagated = right_len - len;
                    let left_connections = segment
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .left_connections
                        .iter()
                        .cloned()
                        .collect::<Vec<_>>();
                    for conn in left_connections {
                        if let Some(target) = conn.upgrade() {
                            let mut target = target.lock().expect("GFA segment mutex poisoned");
                            target.right_len = propagated;
                            if target.right_len > target.len() as i32 {
                                keep_doing = true;
                            }
                        }
                    }
                    segment
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .right_len = len;
                }
            }
        }
    }

    fn clear_gfa_not_aligned_with_aligned_connections(gfa: &mut GfaGraph) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            let segments = gfa.segments.iter().cloned().collect::<Vec<_>>();
            for segment in segments {
                if segment.lock().expect("GFA segment mutex poisoned").left_len > 0 {
                    let left_connections = segment
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .left_connections
                        .iter()
                        .cloned()
                        .collect::<Vec<_>>();
                    let clear = left_connections.iter().any(|conn| {
                        conn.upgrade().is_some_and(|seg| {
                            let seg = seg.lock().expect("GFA segment mutex poisoned");
                            seg.left_len < seg.len() as i32
                        })
                    });
                    if clear {
                        segment.lock().expect("GFA segment mutex poisoned").left_len = 0;
                        keep_doing = true;
                    }
                }
                if segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .right_len
                    > 0
                {
                    let right_connections = segment
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .right_connections
                        .iter()
                        .cloned()
                        .collect::<Vec<_>>();
                    let clear = right_connections.iter().any(|conn| {
                        conn.upgrade().is_some_and(|seg| {
                            let seg = seg.lock().expect("GFA segment mutex poisoned");
                            seg.right_len < seg.len() as i32
                        })
                    });
                    if clear {
                        segment
                            .lock()
                            .expect("GFA segment mutex poisoned")
                            .right_len = 0;
                        keep_doing = true;
                    }
                }
            }
        }
    }

    fn clip_gfa_not_aligned(gfa: &mut GfaGraph) {
        let mut remove = Vec::new();
        let segments = gfa.segments.iter().cloned().collect::<Vec<_>>();
        for segment in segments {
            let mut seg = segment.lock().expect("GFA segment mutex poisoned");
            let len = seg.len() as i32;
            if seg.left_len >= len || seg.right_len >= len {
                drop(seg);
                remove.push(segment);
            } else if seg.left_len > 0 {
                seg.left_connections.clear();
                let clip = seg.left_len as usize;
                seg.seq.drain(0..clip);
                seg.forks.drain(0..clip);
            } else if seg.right_len > 0 {
                seg.right_connections.clear();
                let keep_len = seg.seq.len() - seg.right_len as usize;
                seg.seq.truncate(keep_len);
                seg.forks.truncate(keep_len);
            }
        }
        for segment in remove {
            gfa.remove_segment(&segment);
        }
    }
}

/// Trim groups in the simplified guided graph by removing poorly-supported
/// segments.
///
/// This is a reduced helper inspired by the upstream cleanup step, not a
/// complete `CGuidedGraph::TrimGroups` / scoring / GFA-output port.
pub fn trim_groups<K>(graph: &mut GuidedGraph<K>, uniformity: f64, min_len: usize)
where
    K: Clone + Eq + Hash,
{
    graph.remove_not_aligned_segments(uniformity);

    // Remove segments shorter than min_len that have no connections
    let to_remove: Vec<usize> = graph
        .segments
        .iter()
        .enumerate()
        .filter(|(_, s)| {
            s.len() < min_len
                && s.left_connections.is_empty()
                && s.right_connections.is_empty()
                && !s.is_empty()
        })
        .map(|(i, _)| i)
        .collect();

    for id in to_remove {
        graph.segments[id].seq.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db_graph::SortedNode;

    fn assembled_path(seq: &str) -> Vec<PathBaseKmer<SortedNode>> {
        seq.chars()
            .enumerate()
            .map(|(idx, nt)| PathBaseKmer::new(nt, SortedNode::from_index(idx, false)))
            .collect()
    }

    #[test]
    fn test_node_key_preserves_word_length_in_identity() {
        let one_word = NodeKey::from_words(&[7]);
        let same_one_word = NodeKey::from_words(&[7]);
        let same_prefix_two_words = NodeKey::from_words(&[7, 0]);

        assert_eq!(one_word, same_one_word);
        assert_ne!(one_word, same_prefix_two_words);
    }

    #[test]
    fn test_guided_graph_node_key_bridge_roundtrips_compact_keys() {
        let mut graph = GuidedGraph::new_with_secondary_kmer_len(4, 7);
        graph.set_target("target1");
        graph.start_new_assembly("AAAA", 0, 0);
        let anchor_key = NodeKey::from_kmer_n(&KmerN::<1>::from_kmer_str("AAAC"));
        let hook_key = NodeKey::from_kmer_n(&KmerN::<1>::from_kmer_str("AACC"));
        graph.add_right_anchor(anchor_key, 3, 0, 1);
        graph.add_not_aligned_hook(hook_key, 0, 2);

        let compact = graph.try_clone_with_kmer_n::<1>().unwrap();
        assert_eq!(compact.target(), "target1");
        assert_eq!(compact.segment_count(), graph.segment_count());
        assert!(compact.right_anchors.contains_key(&Anchor {
            kmer_key: KmerN::<1>::from_kmer_str("AAAC"),
            target_pos: 3,
        }));
        assert_eq!(
            compact.not_aligned.get(&KmerN::<1>::from_kmer_str("AACC")),
            Some(&vec![(0, 2)])
        );

        let restored = compact.into_node_key_graph();
        assert_eq!(restored.target(), "target1");
        assert!(restored.right_anchors.contains_key(&Anchor {
            kmer_key: anchor_key,
            target_pos: 3,
        }));
        assert_eq!(restored.not_aligned.get(&hook_key), Some(&vec![(0, 2)]));

        assert!(graph.try_clone_with_kmer_n::<2>().is_none());
    }

    #[test]
    fn test_guided_graph_basic() {
        let mut graph = GuidedGraph::new(21);
        graph.start_new_assembly("ACGTACGTACGTACGTACGTA", 0, 0);
        assert_eq!(graph.segment_count(), 1);
        assert_eq!(graph.total_bases(), 21);
    }

    #[test]
    fn test_add_right_segment() {
        let mut graph = GuidedGraph::new(21);
        graph.start_new_assembly("ACGTACGTACGTACGTACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G', 'T', 'A'], 0);
        assert_eq!(graph.segment_count(), 2);
        assert_eq!(graph.total_bases(), 25);
    }

    #[test]
    fn test_add_left_segment() {
        let mut graph = GuidedGraph::new(21);
        graph.start_new_assembly("ACGTACGTACGTACGTACGTA", 0, 0);
        graph.add_left_bases(&['T', 'T', 'G', 'G'], 0);
        assert_eq!(graph.segment_count(), 2);
    }

    #[test]
    fn test_add_right_segment_registers_anchors_hooks_and_connections() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        let anchor = Anchor {
            kmer_key: NodeKey::from_words(&[1]),
            target_pos: 12,
        };
        let mut anchors = HashMap::new();
        anchors.insert(anchor.clone(), 2);
        let mut not_aligned = HashMap::new();
        not_aligned.insert(NodeKey::from_words(&[9]), 1);
        let chunk = PathChunk {
            starting_shift: 0,
            not_aligned: 3,
            seq: "CGT".chars().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };

        graph.add_right_segment(chunk, &anchors, &not_aligned, None);

        assert_eq!(graph.segments[1].sequence_string(), "CGT");
        assert_eq!(graph.segments[1].not_aligned_right, 3);
        assert_eq!(
            graph.segments[0].right_connections.get(&4),
            Some(&vec![(1, 0)])
        );
        assert_eq!(
            graph.segments[1].left_connections.get(&0),
            Some(&vec![(0, 4)])
        );
        assert_eq!(graph.right_anchors.get(&anchor), Some(&(1, 2)));
        assert_eq!(
            graph.not_aligned.get(&NodeKey::from_words(&[9])),
            Some(&vec![(1, 1)])
        );
    }

    #[test]
    fn test_add_left_segment_reverse_complements_and_registers_offsets() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        let anchor = Anchor {
            kmer_key: NodeKey::from_words(&[2]),
            target_pos: 3,
        };
        let mut anchors = HashMap::new();
        anchors.insert(anchor.clone(), 1);
        let mut not_aligned = HashMap::new();
        not_aligned.insert(NodeKey::from_words(&[8]), 0);
        let chunk = PathChunk {
            starting_shift: 0,
            not_aligned: 2,
            seq: "AAG".chars().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };

        graph.add_left_segment(chunk, &anchors, &not_aligned, None);

        assert_eq!(graph.segments[1].sequence_string(), "CTT");
        assert_eq!(graph.segments[1].not_aligned_left, 2);
        assert_eq!(
            graph.segments[0].left_connections.get(&0),
            Some(&vec![(1, 2)])
        );
        assert_eq!(
            graph.segments[1].right_connections.get(&2),
            Some(&vec![(0, 0)])
        );
        assert_eq!(graph.left_anchors.get(&anchor), Some(&(1, 1)));
        assert_eq!(
            graph.not_aligned.get(&NodeKey::from_words(&[8])),
            Some(&vec![(1, 2)])
        );
    }

    #[test]
    fn test_add_right_segment_hook_remainder_has_reciprocal_link() {
        let mut graph = GuidedGraph::new(3);
        graph.start_new_assembly("AAA", 0, 0);
        let next_id = graph.add_segment("CCCC".chars().map(PathBase::new).collect(), 0, 0);
        let chunk = PathChunk {
            seq: "GG".chars().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };

        graph.add_right_segment(chunk, &HashMap::new(), &HashMap::new(), Some((next_id, 1)));

        let new_id = 2;
        assert_eq!(
            graph.segments[new_id].right_connections.get(&1),
            Some(&vec![(next_id, 2)])
        );
        assert_eq!(
            graph.segments[next_id].left_connections.get(&2),
            Some(&vec![(new_id, 1)])
        );
    }

    #[test]
    fn test_add_left_segment_hook_remainder_has_reciprocal_link() {
        let mut graph = GuidedGraph::new(3);
        graph.start_new_assembly("AAA", 0, 0);
        let next_id = graph.add_segment("CCCC".chars().map(PathBase::new).collect(), 0, 0);
        let chunk = PathChunk {
            seq: "GG".chars().map(GuidedPathBase::new).collect(),
            ..PathChunk::default()
        };

        graph.add_left_segment(chunk, &HashMap::new(), &HashMap::new(), Some((next_id, 2)));

        let new_id = 2;
        assert_eq!(
            graph.segments[new_id].left_connections.get(&0),
            Some(&vec![(next_id, 1)])
        );
        assert_eq!(
            graph.segments[next_id].right_connections.get(&1),
            Some(&vec![(new_id, 0)])
        );
    }

    #[test]
    fn test_add_right_segment_propagates_fork_offsets() {
        let mut graph = GuidedGraph::new_with_secondary_kmer_len(3, 2);
        graph.start_new_assembly("ACG", 0, 0);
        let mut bases: Vec<GuidedPathBase> = "TTA".chars().map(GuidedPathBase::new).collect();
        bases[2].fork = GUIDED_LEFT_FORK | GUIDED_SECONDARY_KMER;
        bases[1].fork = GUIDED_RIGHT_FORK;
        let chunk = PathChunk {
            starting_shift: 0,
            seq: bases,
            ..PathChunk::default()
        };

        graph.add_right_segment(chunk, &HashMap::new(), &HashMap::new(), None);

        assert_ne!(graph.segments[1].seq[1].fork & GUIDED_LEFT_FORK, 0);
        assert_ne!(graph.segments[1].seq[0].fork & GUIDED_RIGHT_FORK, 0);
    }

    #[test]
    fn test_add_left_segment_propagates_secondary_fork_offsets_like_cpp() {
        let mut graph = GuidedGraph::new_with_secondary_kmer_len(3, 2);
        graph.start_new_assembly("ACG", 0, 0);
        let mut bases: Vec<GuidedPathBase> = "TTA".chars().map(GuidedPathBase::new).collect();
        bases[2].fork = GUIDED_LEFT_FORK | GUIDED_SECONDARY_KMER;
        let chunk = PathChunk {
            starting_shift: 0,
            seq: bases,
            ..PathChunk::default()
        };

        graph.add_left_segment(chunk, &HashMap::new(), &HashMap::new(), None);

        assert_eq!(graph.segments[0].seq[1].fork & GUIDED_RIGHT_FORK, 0);
        assert_eq!(graph.segments[1].seq[1].fork & GUIDED_RIGHT_FORK, 0);
        assert_ne!(graph.segments[1].seq[2].fork & GUIDED_RIGHT_FORK, 0);
    }

    #[test]
    fn test_anchors() {
        let mut graph = GuidedGraph::new(21);
        graph.start_new_assembly("ACGTACGTACGTACGTACGTA", 0, 0);

        let key = NodeKey::from_words(&[12345u64]);
        graph.add_left_anchor(key, 100, 0, 0);
        graph.last_chain.clear();
        assert!(graph.known_left_anchor(key, 100).is_some());
        assert!(graph.known_left_anchor(key, 200).is_none());
    }

    #[test]
    fn test_known_right_anchor_rejects_loop_in_last_chain() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        let key = NodeKey::from_words(&[7u64]);
        graph.add_right_anchor(key, 10, 0, 2);

        assert!(
            graph.known_right_anchor(key, 10).is_none(),
            "C++ rejects a right anchor already included in the active chain"
        );

        graph.last_chain.clear();
        assert_eq!(graph.known_right_anchor(key, 10), Some(&(0, 2)));
    }

    #[test]
    fn test_known_left_anchor_rejects_loop_in_last_chain() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        let key = NodeKey::from_words(&[11u64]);
        graph.add_left_anchor(key, 10, 0, 1);

        assert!(
            graph.known_left_anchor(key, 10).is_none(),
            "C++ rejects a left anchor already included in the active chain"
        );

        graph.last_chain.clear();
        assert_eq!(graph.known_left_anchor(key, 10), Some(&(0, 1)));
    }

    #[test]
    fn test_step_right_and_left_follow_segment_connections() {
        let mut graph = GuidedGraph::new_with_secondary_kmer_len(5, 3);
        graph.start_new_assembly("ACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G'], 0);

        assert_eq!(graph.secondary_kmer_len(), 3);
        assert_eq!(graph.step_right((0, 3)), Some((0, 4)));
        assert_eq!(graph.step_right((0, 4)), Some((1, 0)));
        assert_eq!(graph.step_left((1, 1)), Some((1, 0)));
        assert_eq!(graph.step_left((1, 0)), Some((0, 4)));
        assert_eq!(graph.total(), 7);
        assert_eq!(graph.size(), 2);
    }

    #[test]
    fn test_clean_branch_keeps_seed_segment_and_clears_active_chain() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G'], 0);

        assert_eq!(graph.last_segments.len(), 2);
        assert!(!graph.last_chain.is_empty());

        graph.clean_branch();

        assert_eq!(graph.last_segments.len(), 1);
        assert!(graph.last_chain.is_empty());
        assert_eq!(graph.chain_sequence(), "ACGTA");
    }

    #[test]
    fn test_clean_branch_preserves_segments_and_reopens_anchor_lookup() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G'], 0);
        let key = NodeKey::from_words(&[91_u64]);
        graph.add_right_anchor(key, 42, 1, 1);

        assert_eq!(graph.known_right_anchor(key, 42), None);

        graph.clean_branch();

        assert_eq!(graph.segments.len(), 2);
        assert_eq!(graph.segments[1].sequence_string(), "CG");
        assert_eq!(graph.step_right((0, 4)), Some((1, 0)));
        assert_eq!(graph.known_right_anchor(key, 42), Some(&(1, 1)));
    }

    #[test]
    fn test_rewind_right_branch_truncates_active_segment_bookkeeping() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G', 'T'], 0);

        graph.rewind_right_branch(2, 1.0);

        assert_eq!(graph.last_segments, vec![(0, 5, 0), (1, 2, 2)]);
        assert_eq!(graph.last_chain.get(&1), Some(&(2, 2)));
    }

    #[test]
    fn test_rewind_right_branch_removes_dangling_unaligned_segment() {
        let mut graph = GuidedGraph::new(5);
        graph.start_new_assembly("ACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G'], 20);
        let key = NodeKey::from_words(&[29_u64]);
        graph.add_not_aligned_hook(key, 1, 1);

        graph.rewind_right_branch(0, 1.0);

        assert!(graph.segments[1].is_empty());
        assert_eq!(graph.step_right((0, 4)), None);
        assert!(!graph.not_aligned.contains_key(&key));
        assert_eq!(graph.last_segments, vec![(0, 5, 0)]);
    }

    #[test]
    fn test_rewind_left_branch_removes_dangling_unaligned_segment() {
        let mut graph = GuidedGraph::new(5);
        let seed_id = graph.add_segment(
            "ACGTA".chars().map(|base| PathBase::new(base)).collect(),
            0,
            0,
        );
        let branch_id = graph.add_segment(
            "TT".chars().map(|base| PathBase::new(base)).collect(),
            20,
            0,
        );
        graph.segments[branch_id]
            .right_connections
            .entry(1)
            .or_default()
            .push((seed_id, 0));
        graph.segments[seed_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((branch_id, 1));
        graph.last_segments = vec![(seed_id, 5, 5), (branch_id, 2, 7)];
        graph.last_chain.insert(seed_id, (5, 5));
        graph.last_chain.insert(branch_id, (2, 7));
        let key = NodeKey::from_words(&[31_u64]);
        graph.add_not_aligned_hook(key, branch_id, 0);

        graph.rewind_left_branch(5, 1.0);

        assert!(graph.segments[branch_id].is_empty());
        assert_eq!(graph.step_left((seed_id, 0)), None);
        assert!(!graph.not_aligned.contains_key(&key));
        assert_eq!(graph.last_segments, vec![(seed_id, 5, 5)]);
    }

    #[test]
    fn test_get_gfa_graph_splits_segments_and_remaps_links() {
        let mut graph = GuidedGraph::new(3);
        let left_id = graph.add_segment(
            "AACCG".chars().map(|base| PathBase::new(base)).collect(),
            0,
            0,
        );
        let right_id = graph.add_segment(
            "GTT".chars().map(|base| PathBase::new(base)).collect(),
            0,
            0,
        );
        graph.segments[left_id]
            .right_connections
            .entry(1)
            .or_default()
            .push((right_id, 0));
        graph.segments[right_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((left_id, 1));

        let gfa = graph.get_gfa_graph();
        let seqs: Vec<String> = gfa
            .segments
            .iter()
            .map(|seg| {
                seg.lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
            })
            .collect();

        assert_eq!(seqs, vec!["GTT", "AA", "CCG"]);
        let segments: Vec<_> = gfa.segments.iter().cloned().collect();
        assert!(segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(std::sync::Weak::upgrade)
            .any(|segment| std::sync::Arc::ptr_eq(&segment, &segments[1])));
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(std::sync::Weak::upgrade)
            .any(|segment| std::sync::Arc::ptr_eq(&segment, &segments[0])));
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(std::sync::Weak::upgrade)
            .any(|segment| std::sync::Arc::ptr_eq(&segment, &segments[2])));
        assert!(segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(std::sync::Weak::upgrade)
            .any(|segment| std::sync::Arc::ptr_eq(&segment, &segments[1])));
    }

    #[test]
    fn test_get_gfa_graph_clips_not_aligned_right_end() {
        let mut graph = GuidedGraph::new(3);
        graph.add_segment(
            "AACCG".chars().map(|base| PathBase::new(base)).collect(),
            0,
            2,
        );

        let gfa = graph.get_gfa_graph();

        assert_eq!(gfa.segments.len(), 1);
        let segment = gfa.segments.front().expect("GFA segment");
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "AAC");
        assert_eq!(segment.right_len, 0);
        assert!(segment.right_connections.is_empty());
    }

    #[test]
    fn test_get_gfa_graph_drops_fully_not_aligned_segment_and_links() {
        let mut graph = GuidedGraph::new(3);
        let kept_id = graph.add_segment(
            "AACCG".chars().map(|base| PathBase::new(base)).collect(),
            0,
            0,
        );
        let drop_id =
            graph.add_segment("TT".chars().map(|base| PathBase::new(base)).collect(), 3, 0);
        graph.segments[kept_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((drop_id, 1));
        graph.segments[drop_id]
            .right_connections
            .entry(1)
            .or_default()
            .push((kept_id, 0));

        let gfa = graph.get_gfa_graph();

        assert_eq!(gfa.segments.len(), 1);
        let segment = gfa.segments.front().expect("GFA segment");
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "ACCG");
        assert!(segment.left_connections.is_empty());
    }

    #[test]
    fn test_known_right_not_aligned_matches_active_chain_hook() {
        let mut graph = GuidedGraph::new(2);
        graph.start_new_assembly("AACCGGT", 0, 0);
        let key = NodeKey::from_words(&[13_u64]);
        graph.add_not_aligned_hook(key, 0, 6);
        graph.last_chain.insert(0, (2, 2));
        let assembled = assembled_path("CCGAA");

        assert_eq!(
            graph.known_right_not_aligned(key, 7, 0, &assembled),
            Some((0, 6))
        );
        assert_eq!(
            graph.known_right_not_aligned(key, assembled.len() as i32, 2, &assembled),
            None,
            "C++ does not use not-aligned hooks for the initial sequence"
        );
    }

    #[test]
    fn test_known_right_not_aligned_rejects_mismatch_outside_tolerance() {
        let mut graph = GuidedGraph::new(2);
        graph.start_new_assembly("AACCGGT", 0, 0);
        let key = NodeKey::from_words(&[17_u64]);
        graph.add_not_aligned_hook(key, 0, 6);
        graph.last_chain.insert(0, (2, 2));
        let assembled = assembled_path("TTTCT");

        assert_eq!(graph.known_right_not_aligned(key, 7, 0, &assembled), None);
    }

    #[test]
    fn test_known_left_not_aligned_matches_reverse_complement_hook() {
        let mut graph = GuidedGraph::new(2);
        graph.start_new_assembly("ACCGGTT", 0, 0);
        let key = NodeKey::from_words(&[19_u64]);
        graph.add_not_aligned_hook(key, 0, 0);
        graph.last_chain.insert(0, (2, 2));
        let assembled = assembled_path("ACGGAA");

        assert_eq!(
            graph.known_left_not_aligned(key, 8, 0, &assembled),
            Some((0, 0))
        );
    }

    #[test]
    fn test_known_left_not_aligned_checks_only_active_chain_hook() {
        let mut graph = GuidedGraph::new(2);
        graph.start_new_assembly("ACCGGTT", 0, 0);
        let key = NodeKey::from_words(&[23_u64]);
        graph.add_not_aligned_hook(key, 0, 0);
        graph.last_chain.clear();
        let assembled = assembled_path("AACCG");

        assert_eq!(graph.known_left_not_aligned(key, 7, 2, &assembled), None);
    }

    #[test]
    fn test_remove_not_aligned() {
        let mut graph = GuidedGraph::new(21);

        // Add a well-aligned segment
        let seq1: Vec<PathBase> = "ACGTACGTACGTACGTACGTA"
            .chars()
            .map(|c| PathBase::new(c))
            .collect();
        graph.segments.push(SeqSegment::new(seq1, 0, 0));

        // Add a poorly-aligned segment (not_aligned_right >> len)
        let seq2: Vec<PathBase> = "TTTT".chars().map(|c| PathBase::new(c)).collect();
        graph.segments.push(SeqSegment::new(seq2, 0, 100));

        assert_eq!(graph.segment_count(), 2);
        graph.remove_not_aligned_segments(1.0);
        assert_eq!(
            graph.segment_count(),
            1,
            "Poorly aligned segment should be removed"
        );
    }

    #[test]
    fn test_remove_not_aligned_segments_cascades_right_dangling_removal() {
        let mut graph = GuidedGraph::new(3);
        let keep_id = graph.add_segment("AAA".chars().map(PathBase::new).collect(), 0, 0);
        let mid_id = graph.add_segment("CC".chars().map(PathBase::new).collect(), 0, 10);
        let drop_id = graph.add_segment("GG".chars().map(PathBase::new).collect(), 0, 10);
        graph.segments[keep_id]
            .right_connections
            .entry(2)
            .or_default()
            .push((mid_id, 0));
        graph.segments[mid_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((keep_id, 2));
        graph.segments[mid_id]
            .right_connections
            .entry(1)
            .or_default()
            .push((drop_id, 0));
        graph.segments[drop_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((mid_id, 1));
        graph.last_segments = vec![(keep_id, 3, 3), (mid_id, 2, 5)];
        graph.last_chain.insert(keep_id, (3, 3));
        graph.last_chain.insert(mid_id, (2, 5));
        graph.add_not_aligned_hook(NodeKey::from_words(&[44]), mid_id, 1);

        graph.remove_not_aligned_segments(0.25);

        assert_eq!(graph.get_segments(), vec!["AAA"]);
        assert!(graph.segments[0].right_connections.is_empty());
        assert!(graph.last_segments.is_empty());
        assert!(graph.last_chain.is_empty());
        assert!(graph.not_aligned.is_empty());
    }

    #[test]
    fn test_remove_not_aligned_segments_remaps_surviving_anchors_after_left_drop() {
        let mut graph = GuidedGraph::new(3);
        let drop_id = graph.add_segment("TT".chars().map(PathBase::new).collect(), 10, 0);
        let keep_id = graph.add_segment("AAC".chars().map(PathBase::new).collect(), 0, 0);
        graph.segments[drop_id]
            .right_connections
            .entry(1)
            .or_default()
            .push((keep_id, 0));
        graph.segments[keep_id]
            .left_connections
            .entry(0)
            .or_default()
            .push((drop_id, 1));
        let survivor_anchor = Anchor {
            kmer_key: NodeKey::from_words(&[55]),
            target_pos: 7,
        };
        let deleted_anchor = Anchor {
            kmer_key: NodeKey::from_words(&[66]),
            target_pos: 8,
        };
        graph
            .right_anchors
            .insert(survivor_anchor.clone(), (keep_id, 1));
        graph
            .left_anchors
            .insert(deleted_anchor.clone(), (drop_id, 0));

        graph.remove_not_aligned_segments(0.25);

        assert_eq!(graph.get_segments(), vec!["AAC"]);
        assert!(graph.segments[0].left_connections.is_empty());
        assert_eq!(graph.right_anchors.get(&survivor_anchor), Some(&(0, 1)));
        assert!(!graph.left_anchors.contains_key(&deleted_anchor));
    }

    #[test]
    fn test_chain_sequence() {
        let mut graph = GuidedGraph::new(21);
        graph.start_new_assembly("ACGTACGTACGTACGTACGTA", 0, 0);
        graph.add_right_bases(&['C', 'G', 'T', 'A'], 0);
        let chain = graph.chain_sequence();
        assert_eq!(chain, "ACGTACGTACGTACGTACGTACGTA");
    }
}
