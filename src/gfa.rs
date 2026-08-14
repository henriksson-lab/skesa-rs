//! Basic assembly-contig GFA 1.0 output.
//!
//! This module writes simple GFA segment/link records for assembled contigs. It
//! is not a 1-to-1 port of upstream `GFAGraph::PrintGFA`, and it is not the
//! connector-specific GFA/CSV output from `gfa_connector.cpp`; see DEV-008 in
//! `TRANSLATION_AUDIT_PLAN.md`.
use crate::contig::ContigSequence;
use crate::counter::KmerCount;
use crate::db_graph::DBGraph;
use crate::genetic_code::GeneticCode;
use crate::glb_align::entropy_str;
use crate::graph_digger::get_reversible_node_successors_f_n;
use crate::kmer::{precision_for_kmer, Kmer, KmerN, KmerNHashMap};
use crate::model::{complement, to_ambiguous_iupac, BIN2NT};
use crate::read_holder::ReadHolder;
use crate::reads_getter::ReadPair;
use rayon::prelude::*;
use std::borrow::Cow;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
use std::io::Write;

const GRAPH_CLEANER_SELECTED_READS_SHIFT: u64 = 11;
const GRAPH_CLEANER_SELECTED_READS_MASK: u64 = (1u64 << GRAPH_CLEANER_SELECTED_READS_SHIFT) - 1;
const GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH: usize =
    1usize << (GRAPH_CLEANER_SELECTED_READS_SHIFT as usize - 1);

pub const GFA_NO_FORK: i32 = 0;
pub const GFA_LEFT_FORK: i32 = 1;
pub const GFA_RIGHT_FORK: i32 = 2;
pub const GFA_LEFT_BRANCH: i32 = 4;
pub const GFA_RIGHT_BRANCH: i32 = 8;
pub const GFA_SECONDARY_KMER: i32 = 16;

fn reverse_complement_string(sequence: &str) -> String {
    sequence.chars().rev().map(complement).collect()
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GfaKmerEvidence {
    words: [u64; 16],
    len: usize,
}

impl GfaKmerEvidence {
    pub fn from_kmer(node: Kmer) -> Self {
        let words = node.as_words();
        debug_assert!(words.len() <= 16);
        let mut evidence = Self {
            words: [0; 16],
            len: words.len(),
        };
        evidence.words[..words.len()].copy_from_slice(words);
        evidence
    }

    pub fn from_kmer_n<const N: usize>(node: KmerN<N>) -> Self {
        let mut evidence = Self {
            words: [0; 16],
            len: N,
        };
        evidence.words[..N].copy_from_slice(node.as_words());
        evidence
    }

    pub fn from_str(kmer: &str) -> Self {
        Self::from_kmer(Kmer::from_kmer_str(kmer))
    }

    pub fn to_kmer(&self, kmer_len: usize) -> Kmer {
        debug_assert_eq!(precision_for_kmer(kmer_len), self.len);
        let mut kmer = Kmer::zero(kmer_len);
        kmer.copy_words_from(self.active_words());
        kmer
    }

    pub fn to_kmer_n<const N: usize>(&self) -> Option<KmerN<N>> {
        (self.len == N).then(|| KmerN::from_words(self.active_words()))
    }

    pub fn revcomp(self, kmer_len: usize) -> Self {
        Self::from_kmer(self.to_kmer(kmer_len).revcomp(kmer_len))
    }

    pub fn to_kmer_string(&self, kmer_len: usize) -> String {
        self.to_kmer(kmer_len).to_kmer_string(kmer_len)
    }

    fn active_words(&self) -> &[u64] {
        &self.words[..self.len]
    }

    fn oahash(&self) -> u64 {
        if self.len == 1 {
            crate::large_int::oahash64(self.words[0])
        } else if self.len == 2 {
            crate::large_int::oahash64(self.words[1]) ^ crate::large_int::oahash64(self.words[0])
        } else {
            self.active_words()
                .iter()
                .fold(0u64, |hash, word| hash ^ crate::large_int::oahash64(*word))
        }
    }
}

impl PartialOrd for GfaKmerEvidence {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for GfaKmerEvidence {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.len * 64)
            .cmp(&(other.len * 64))
            .then_with(|| self.active_words().cmp(other.active_words()))
    }
}

impl std::hash::Hash for GfaKmerEvidence {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        state.write_u64(self.oahash());
    }
}

impl From<&str> for GfaKmerEvidence {
    fn from(kmer: &str) -> Self {
        Self::from_str(kmer)
    }
}

impl From<String> for GfaKmerEvidence {
    fn from(kmer: String) -> Self {
        Self::from_str(&kmer)
    }
}

impl PartialEq<&str> for GfaKmerEvidence {
    fn eq(&self, other: &&str) -> bool {
        self.to_kmer_string(other.len()) == *other
    }
}

impl PartialEq<GfaKmerEvidence> for &str {
    fn eq(&self, other: &GfaKmerEvidence) -> bool {
        other == self
    }
}

impl PartialEq<String> for GfaKmerEvidence {
    fn eq(&self, other: &String) -> bool {
        self.to_kmer_string(other.len()) == *other
    }
}

impl PartialEq<GfaKmerEvidence> for String {
    fn eq(&self, other: &GfaKmerEvidence) -> bool {
        other == self
    }
}

/// Segment in a SAUTE-style in-memory GFA graph.
#[derive(Clone, Debug)]
pub struct GfaSegment {
    pub seq: Vec<char>,
    pub forks: Vec<i32>,
    pub left_kmers: Vec<Vec<GfaKmerEvidence>>,
    pub right_kmers: Vec<Vec<GfaKmerEvidence>>,
    pub left_connections: Vec<usize>,
    pub right_connections: Vec<usize>,
    pub left_len: i32,
    pub right_len: i32,
    pub group: i32,
    pub frame: i32,
    pub kmer_count: usize,
    pub left_kmer_count: usize,
    pub right_kmer_count: usize,
    pub num: i32,
    pub copy_of: Option<usize>,
    pub left_check: bool,
    pub right_check: bool,
    pub marked_for_erase: bool,
    pub cyclical: bool,
}

impl GfaSegment {
    pub fn new(seq: Vec<char>) -> Self {
        let forks = vec![GFA_NO_FORK; seq.len()];
        let left_kmers = vec![Vec::new(); seq.len()];
        let right_kmers = vec![Vec::new(); seq.len()];
        Self {
            seq,
            forks,
            left_kmers,
            right_kmers,
            left_connections: Vec::new(),
            right_connections: Vec::new(),
            left_len: 0,
            right_len: 0,
            group: 0,
            frame: -1,
            kmer_count: 0,
            left_kmer_count: 0,
            right_kmer_count: 0,
            num: 0,
            copy_of: None,
            left_check: false,
            right_check: false,
            marked_for_erase: false,
            cyclical: false,
        }
    }

    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    pub fn sequence_string(&self) -> String {
        self.seq.iter().collect()
    }

    pub fn ensure_forks_len(&mut self) {
        self.forks.resize(self.seq.len(), GFA_NO_FORK);
    }

    pub fn ensure_kmer_evidence_len(&mut self) {
        self.left_kmers.resize_with(self.seq.len(), Vec::new);
        self.right_kmers.resize_with(self.seq.len(), Vec::new);
    }

    pub fn clear_kmer_evidence(&mut self) {
        self.left_kmers = vec![Vec::new(); self.seq.len()];
        self.right_kmers = vec![Vec::new(); self.seq.len()];
    }

    fn pop_front_base_row(&mut self) -> Option<char> {
        if self.seq.is_empty() {
            return None;
        }
        if self.left_kmers.len() != self.seq.len() || self.right_kmers.len() != self.seq.len() {
            self.ensure_kmer_evidence_len();
        }
        if self.forks.len() != self.seq.len() {
            self.ensure_forks_len();
        }
        self.left_kmers.remove(0);
        self.right_kmers.remove(0);
        self.forks.remove(0);
        Some(self.seq.remove(0))
    }

    fn pop_back_base_row(&mut self) -> Option<char> {
        if self.seq.is_empty() {
            return None;
        }
        if self.left_kmers.len() != self.seq.len() || self.right_kmers.len() != self.seq.len() {
            self.ensure_kmer_evidence_len();
        }
        if self.forks.len() != self.seq.len() {
            self.ensure_forks_len();
        }
        self.left_kmers.pop();
        self.right_kmers.pop();
        self.forks.pop();
        self.seq.pop()
    }

    pub fn hash(&self, self_idx: usize) -> usize {
        self.copy_of.unwrap_or(self_idx)
    }

    pub fn left_single(&self) -> bool {
        self.left_connections.len() == 1
    }

    pub fn left_fork(&self) -> bool {
        self.left_connections.len() > 1
    }

    pub fn left_connections_num(&self) -> i32 {
        self.left_connections.len() as i32
    }

    pub fn right_single(&self) -> bool {
        self.right_connections.len() == 1
    }

    pub fn right_fork(&self) -> bool {
        self.right_connections.len() > 1
    }

    pub fn right_connections_num(&self) -> i32 {
        self.right_connections.len() as i32
    }

    pub fn reverse_complement(&mut self, kmer_len: usize) {
        self.seq = self
            .seq
            .iter()
            .rev()
            .map(|&base| complement(base))
            .collect();
        self.forks.reverse();
        self.left_kmers.reverse();
        self.right_kmers.reverse();
        for kmer_list in &mut self.left_kmers {
            for kmer in kmer_list {
                *kmer = kmer.revcomp(kmer_len);
            }
        }
        for kmer_list in &mut self.right_kmers {
            for kmer in kmer_list {
                *kmer = kmer.revcomp(kmer_len);
            }
        }
        std::mem::swap(&mut self.left_kmers, &mut self.right_kmers);
        std::mem::swap(&mut self.left_connections, &mut self.right_connections);
        std::mem::swap(&mut self.left_kmer_count, &mut self.right_kmer_count);
        std::mem::swap(&mut self.left_len, &mut self.right_len);
        std::mem::swap(&mut self.left_check, &mut self.right_check);
    }
}

impl PartialEq for GfaSegment {
    fn eq(&self, other: &Self) -> bool {
        self.seq == other.seq
    }

    fn ne(&self, other: &Self) -> bool {
        self.seq != other.seq
    }
}

impl Eq for GfaSegment {}

impl PartialOrd for GfaSegment {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for GfaSegment {
    fn cmp(&self, other: &Self) -> Ordering {
        self.seq.cmp(&other.seq)
    }
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GfaPosition {
    pub segment: usize,
    pub pos: i32,
}

impl GfaPosition {
    pub fn new(segment: usize, pos: i32) -> Self {
        Self { segment, pos }
    }
}

#[derive(Clone, Debug)]
pub struct GfaPath {
    pub segments: Vec<usize>,
    pub left: i32,
    pub right: i32,
    pub current_pos: GfaPosition,
    pub current_seg: usize,
    pub len: i32,
}

pub type GfaCopyInfo = BTreeMap<usize, (Vec<usize>, Vec<usize>)>;

impl GfaPath {
    pub fn new(segments: Vec<usize>, left: i32, right: i32, len: i32) -> Self {
        let current_pos = segments
            .first()
            .map(|&segment| GfaPosition::new(segment, left))
            .unwrap_or_default();
        Self {
            segments,
            left,
            right,
            current_pos,
            current_seg: 0,
            len,
        }
    }

    pub fn current_position(&self) -> Option<GfaPosition> {
        if self.segments.is_empty()
            || (self.current_seg == 0 && self.current_pos.pos < self.left)
            || (self.current_seg == self.segments.len() - 1 && self.current_pos.pos > self.right)
        {
            None
        } else {
            Some(self.current_pos)
        }
    }

    pub fn step_right(&mut self, graph: &GfaGraph) -> Option<GfaPosition> {
        self.current_position()?;
        self.current_pos.pos += 1;
        if self.current_seg < self.segments.len().saturating_sub(1) {
            let segment_len = graph
                .segments
                .get(self.current_pos.segment)
                .map(|segment| segment.len() as i32)?;
            if self.current_pos.pos == segment_len {
                self.current_seg += 1;
                self.current_pos.segment = self.segments[self.current_seg];
                self.current_pos.pos = 0;
            }
        }
        self.current_position()
    }

    pub fn step_left(&mut self, graph: &GfaGraph) -> Option<GfaPosition> {
        self.current_position()?;
        self.current_pos.pos -= 1;
        if self.current_pos.pos < 0 && self.current_seg > 0 {
            self.current_seg -= 1;
            self.current_pos.segment = self.segments[self.current_seg];
            self.current_pos.pos = graph
                .segments
                .get(self.current_pos.segment)
                .map(|segment| segment.len() as i32 - 1)?;
        }
        self.current_position()
    }

    pub fn jump_to_right_end(&mut self) -> Option<GfaPosition> {
        if self.segments.is_empty() {
            return None;
        }
        self.current_seg = self.segments.len() - 1;
        self.current_pos.segment = *self.segments.last().unwrap();
        self.current_pos.pos = self.right;
        self.current_position()
    }

    pub fn jump_to_left_end(&mut self) -> Option<GfaPosition> {
        if self.segments.is_empty() {
            return None;
        }
        self.current_seg = 0;
        self.current_pos.segment = self.segments[0];
        self.current_pos.pos = self.left;
        self.current_position()
    }

    pub fn sequence(&self, graph: &GfaGraph) -> String {
        let mut seq = String::new();
        for (path_idx, &segment_idx) in self.segments.iter().enumerate() {
            let Some(segment) = graph.segments.get(segment_idx) else {
                continue;
            };
            let left = if path_idx == 0 {
                self.left.max(0) as usize
            } else {
                0
            };
            let right = if path_idx == self.segments.len() - 1 {
                self.right
            } else {
                segment.len() as i32 - 1
            };
            if right < left as i32 {
                continue;
            }
            for pos in left..=right as usize {
                if let Some(base) = segment.seq.get(pos) {
                    seq.push(*base);
                }
            }
        }
        seq
    }

    pub fn length(&self) -> i32 {
        self.len
    }

    pub fn left_end(&self) -> Option<GfaPosition> {
        self.segments
            .first()
            .map(|&segment| GfaPosition::new(segment, self.left))
    }

    pub fn right_end(&self) -> Option<GfaPosition> {
        self.segments
            .last()
            .map(|&segment| GfaPosition::new(segment, self.right))
    }

    pub fn clip_right(&mut self, graph: &GfaGraph, mut clip: i32) {
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            if self.right + 1 <= clip {
                clip -= self.right + 1;
                self.segments.pop();
                if self.segments.is_empty() {
                    self.right = -1;
                    self.current_seg = 0;
                    self.current_pos = GfaPosition::default();
                    break;
                }
                let last = *self.segments.last().unwrap();
                self.right = graph
                    .segments
                    .get(last)
                    .map(|segment| segment.len() as i32 - 1)
                    .unwrap_or(-1);
                if self.current_seg == self.segments.len() {
                    self.current_seg = self.segments.len() - 1;
                    self.current_pos.segment = last;
                    self.current_pos.pos = self.right;
                }
            } else {
                self.right -= clip;
                clip = 0;
                if self.current_seg == self.segments.len() - 1 {
                    self.current_pos.pos = self.current_pos.pos.min(self.right);
                }
            }
        }
    }

    pub fn clip_left(&mut self, graph: &GfaGraph, mut clip: i32) {
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            let first = self.segments[0];
            let slen = graph
                .segments
                .get(first)
                .map(|segment| segment.len() as i32 - self.left)
                .unwrap_or(0);
            if slen <= clip {
                clip -= slen;
                self.segments.remove(0);
                self.left = 0;
                if self.segments.is_empty() {
                    self.right = -1;
                    self.current_seg = 0;
                    self.current_pos = GfaPosition::default();
                    break;
                }
                if self.current_seg == 0 {
                    self.current_pos.segment = self.segments[0];
                    self.current_pos.pos = 0;
                } else {
                    self.current_seg -= 1;
                }
            } else {
                self.left += clip;
                clip = 0;
                if self.current_seg == 0 {
                    self.current_pos.pos = self.current_pos.pos.max(self.left);
                }
            }
        }
    }

    pub fn intact_path(&self, graph: &GfaGraph) -> bool {
        self.segments.windows(2).all(|pair| {
            graph
                .segments
                .get(pair[0])
                .is_some_and(|segment| segment.right_connections.contains(&pair[1]))
        })
    }

    pub fn hash(&self, graph: &GfaGraph) -> usize {
        self.segments.iter().fold(0_usize, |hash, &segment_idx| {
            hash ^ graph
                .segments
                .get(segment_idx)
                .map(|segment| segment.hash(segment_idx))
                .unwrap_or(segment_idx)
        })
    }

    pub fn equivalent(&self, other: &Self, graph: &GfaGraph) -> bool {
        self.len == other.len
            && self.left == other.left
            && self.right == other.right
            && self.segments.len() == other.segments.len()
            && self
                .segments
                .iter()
                .zip(&other.segments)
                .all(|(&left, &right)| {
                    let left_key = graph
                        .segments
                        .get(left)
                        .map(|segment| segment.hash(left))
                        .unwrap_or(left);
                    let right_key = graph
                        .segments
                        .get(right)
                        .map(|segment| segment.hash(right))
                        .unwrap_or(right);
                    left_key == right_key
                })
    }
}

/// SAUTE-style in-memory GFA graph produced by `GuidedGraph::get_gfa_graph`.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct GfaGraph {
    pub segments: Vec<GfaSegment>,
    pub target: String,
    pub k_signature: Vec<usize>,
    pub kmer_len: usize,
    pub score: usize,
    pub id: i32,
    pub sentinel: u8,
    pub size: usize,
    pub is_aa: bool,
    pub max_num: i32,
}

impl GfaGraph {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn new_with_target(target: String, kmer_len: usize) -> Self {
        Self {
            target,
            kmer_len,
            ..Self::default()
        }
    }

    pub fn len(&self) -> usize {
        self.segments.len()
    }

    pub fn is_empty(&self) -> bool {
        self.segments.is_empty()
    }

    /// Port of `GFAGraph::ReverseComplement`.
    pub fn reverse_complement(&mut self) {
        for segment in &mut self.segments {
            segment.reverse_complement(self.kmer_len);
        }
    }

    pub fn k_signature(&self) -> &[usize] {
        &self.k_signature
    }

    pub fn k_signature_mut(&mut self) -> &mut Vec<usize> {
        &mut self.k_signature
    }

    pub fn score(&self) -> usize {
        self.score
    }

    pub fn score_mut(&mut self) -> &mut usize {
        &mut self.score
    }

    pub fn sentinel(&self) -> u8 {
        self.sentinel
    }

    pub fn sentinel_mut(&mut self) -> &mut u8 {
        &mut self.sentinel
    }

    pub fn id_mut(&mut self) -> &mut i32 {
        &mut self.id
    }

    pub fn size(&mut self) -> &mut usize {
        &mut self.size
    }

    pub fn max_num(&self) -> i32 {
        self.max_num
    }

    /// Port of `GFAGraph::SegId`.
    pub fn seg_id(&self, segment: &GfaSegment) -> String {
        format!("{}:{}:{}", self.target, segment.group, segment.num)
    }

    /// Port of `GFAGraph::PrintGFA`.
    pub fn print_gfa<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        for segment in &self.segments {
            let coverage = if self.is_aa {
                Self::format_gfa_coverage(segment.kmer_count as f64 / 3.0)
            } else {
                segment.kmer_count.to_string()
            };
            writeln!(
                out,
                "S\t{}\t{}\tKC:i:{}",
                self.seg_id(segment),
                segment.sequence_string(),
                coverage
            )?;
        }
        for segment in &self.segments {
            let left_id = self.seg_id(segment);
            for &right_idx in &segment.right_connections {
                let Some(right) = self.segments.get(right_idx) else {
                    continue;
                };
                writeln!(out, "L\t{}\t+\t{}\t+\t0M", left_id, self.seg_id(right))?;
            }
        }
        Ok(())
    }

    /// Port of `GFAGraph::PrintAllVariants`.
    pub fn print_all_variants<W: Write>(
        &self,
        out: &mut W,
        max_variants: usize,
        seqs: &mut BTreeSet<String>,
    ) -> std::io::Result<()> {
        if max_variants == 0 || self.segments.is_empty() {
            return Ok(());
        }

        let max_stack = 2 * max_variants;
        let seg_scores = self.variant_path_scores(max_stack);
        let mut ordered_lefts: BTreeMap<(usize, i32), Vec<usize>> = BTreeMap::new();
        for (idx, segment) in self.segments.iter().enumerate() {
            if segment.left_connections.is_empty() {
                for score in &seg_scores[idx] {
                    ordered_lefts.entry(*score).or_default().push(idx);
                }
            }
        }
        while ordered_lefts.len() > max_stack {
            let Some(first) = ordered_lefts.keys().next().copied() else {
                break;
            };
            ordered_lefts.remove(&first);
        }

        let mut remaining_segments = Vec::new();
        for (score, lefts) in ordered_lefts {
            for segment_idx in lefts {
                remaining_segments.push((segment_idx, score, None));
            }
        }

        let mut total = 0_usize;
        let mut path = Vec::new();
        let mut path_score = (0_usize, 0_i32);
        while let Some((seg_idx, score, left_idx)) = remaining_segments.pop() {
            if total >= max_variants || seg_idx >= self.segments.len() {
                break;
            }
            match left_idx {
                Some(left_idx) => {
                    while path.last().copied() != Some(left_idx) {
                        if path.pop().is_none() {
                            break;
                        }
                    }
                }
                None => {
                    path.clear();
                    path_score = score;
                }
            }
            path.push(seg_idx);

            if self.segments[seg_idx].right_connections.is_empty() {
                let seq = self.sequence_for_segments(&path);
                if seqs.insert(seq.clone()) {
                    total += 1;
                    write!(
                        out,
                        ">{}:{}:{}:{}",
                        self.target, self.segments[0].group, total, path_score.0
                    )?;
                    for &idx in &path {
                        if let Some(segment) = self.segments.get(idx) {
                            write!(out, " {}", segment.num)?;
                        }
                    }
                    writeln!(out, "\n{}", seq)?;
                }
            } else {
                let remaining_score = (
                    score.0.saturating_sub(self.segments[seg_idx].kmer_count),
                    score.1 - self.segments[seg_idx].len() as i32,
                );
                for &right_idx in &self.segments[seg_idx].right_connections {
                    if right_idx < seg_scores.len()
                        && seg_scores[right_idx].contains(&remaining_score)
                    {
                        remaining_segments.push((right_idx, remaining_score, Some(seg_idx)));
                    }
                }
            }
        }
        Ok(())
    }

    /// Port of `GFAGraph::PrintAllTranslatedVariants`.
    pub fn print_all_translated_variants<W: Write>(
        &self,
        out: &mut W,
        max_variants: usize,
        genetic_code: &GeneticCode,
    ) -> std::io::Result<()> {
        if max_variants == 0 || self.segments.is_empty() {
            return Ok(());
        }

        let max_stack = 2 * max_variants;
        let seg_scores = self.variant_path_scores(max_stack);
        let mut ordered_lefts: BTreeMap<(usize, i32), Vec<usize>> = BTreeMap::new();
        for (idx, segment) in self.segments.iter().enumerate() {
            if segment.left_connections.is_empty() {
                for score in &seg_scores[idx] {
                    ordered_lefts.entry(*score).or_default().push(idx);
                }
            }
        }
        while ordered_lefts.len() > max_variants {
            let Some(first) = ordered_lefts.keys().next().copied() else {
                break;
            };
            ordered_lefts.remove(&first);
        }

        let mut remaining_segments = Vec::new();
        for (score, lefts) in ordered_lefts {
            for segment_idx in lefts {
                remaining_segments.push((segment_idx, score, None));
            }
        }

        let mut total = 0_usize;
        let mut path = Vec::new();
        let mut path_score = (0_usize, 0_i32);
        let mut seqs = BTreeSet::new();
        while let Some((seg_idx, score, left_idx)) = remaining_segments.pop() {
            if total >= max_variants || seg_idx >= self.segments.len() {
                break;
            }
            match left_idx {
                Some(left_idx) => {
                    while path.last().copied() != Some(left_idx) {
                        if path.pop().is_none() {
                            break;
                        }
                    }
                }
                None => {
                    path.clear();
                    path_score = score;
                }
            }
            path.push(seg_idx);

            if self.segments[seg_idx].right_connections.is_empty() {
                let nuc_seq = self.sequence_for_segments(&path);
                let seq = genetic_code.translate(&nuc_seq, false);
                if seqs.insert(seq.clone()) {
                    total += 1;
                    write!(
                        out,
                        ">{}:{}:{}:{}",
                        self.target, self.segments[0].group, total, path_score.0
                    )?;
                    for &idx in &path {
                        if let Some(segment) = self.segments.get(idx) {
                            write!(out, " {}", segment.num)?;
                        }
                    }
                    writeln!(out, "\n{}", seq)?;
                }
            } else {
                let remaining_score = (
                    score.0.saturating_sub(self.segments[seg_idx].kmer_count),
                    score.1 - self.segments[seg_idx].len() as i32,
                );
                for &right_idx in &self.segments[seg_idx].right_connections {
                    if right_idx < seg_scores.len()
                        && seg_scores[right_idx].contains(&remaining_score)
                    {
                        remaining_segments.push((right_idx, remaining_score, Some(seg_idx)));
                    }
                }
            }
        }
        Ok(())
    }

    /// Port of `GFAGraph::PrintSelectedVariants`.
    pub fn print_selected_variants<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        if self.segments.is_empty() {
            return Ok(());
        }

        let mut variants: BTreeMap<String, (i32, i32, usize)> = BTreeMap::new();
        let mut included_segments = BTreeSet::new();
        let mut included_edges: BTreeMap<(usize, usize), (usize, i32)> = BTreeMap::new();

        for idx in 0..self.segments.len() {
            if !included_segments.insert(idx) {
                continue;
            }
            let Some(path) = self.expand_to_max(idx) else {
                continue;
            };
            let score = self.selected_segment_score(idx);
            variants.insert(
                path.sequence(self),
                (self.segments[idx].num, self.segments[idx].num, score.0),
            );
            included_segments.extend(path.segments.iter().copied());
            for edge in path.segments.windows(2) {
                let edge = (edge[0], edge[1]);
                Self::max_assign_score(included_edges.entry(edge).or_default(), score);
            }
        }

        for left_idx in 0..self.segments.len() {
            for &right_idx in &self.segments[left_idx].right_connections {
                if right_idx >= self.segments.len() {
                    continue;
                }
                let edge = (left_idx, right_idx);
                let score = (
                    self.segments[left_idx].left_kmer_count
                        + self.segments[left_idx].kmer_count
                        + self.segments[right_idx].kmer_count
                        + self.segments[right_idx].right_kmer_count,
                    self.segments[left_idx].left_len
                        + self.segments[left_idx].len() as i32
                        + self.segments[right_idx].len() as i32
                        + self.segments[right_idx].right_len,
                );
                if included_edges.get(&edge).copied().unwrap_or_default() < score {
                    included_edges.insert(edge, score);
                    let Some(path) = self.expand_edge_to_max(left_idx, right_idx) else {
                        continue;
                    };
                    variants.insert(
                        path.sequence(self),
                        (
                            self.segments[left_idx].num,
                            self.segments[right_idx].num,
                            score.0,
                        ),
                    );
                    for new_edge in path.segments.windows(2) {
                        let new_edge = (new_edge[0], new_edge[1]);
                        Self::max_assign_score(included_edges.entry(new_edge).or_default(), score);
                    }
                }
            }
        }

        for (sequence, (left_num, right_num, score)) in variants {
            writeln!(
                out,
                ">Contig_{}:{}:{}:{}:{}\n{}",
                self.target, self.segments[0].group, left_num, right_num, score, sequence
            )?;
        }
        Ok(())
    }

    /// Port of `GFAGraph::IsSubGraphOf`.
    ///
    /// Upstream checks only the sorted k-signature deque. The Rust graph keeps
    /// opaque hash-table indices as `usize` values and preserves the same
    /// sorted-signature subset semantics, including duplicate counts.
    pub fn is_subgraph_of(&self, other: &Self) -> bool {
        if self.k_signature.len() > other.k_signature.len() {
            return false;
        }

        let mut left = 0;
        let mut right = 0;
        while left < self.k_signature.len() && right < other.k_signature.len() {
            match self.k_signature[left].cmp(&other.k_signature[right]) {
                Ordering::Equal => {
                    left += 1;
                    right += 1;
                }
                Ordering::Greater => right += 1,
                Ordering::Less => return false,
            }
        }
        left == self.k_signature.len()
    }

    /// Port of `RecalculateCopyInfo`.
    ///
    /// C++ tracks `GFASegment` copies by list iterator. Rust uses stable segment
    /// indices at this stage of path cleanup, so the copy-info table maps an
    /// original segment index to `(checked_copies, not_checked_copies)`.
    pub fn recalculate_copy_info(&mut self, copies: &mut GfaCopyInfo, erased: &BTreeSet<usize>) {
        let keys: Vec<usize> = copies.keys().copied().collect();
        for key in keys {
            let Some((checked, not_checked)) = copies.get_mut(&key) else {
                continue;
            };

            checked.retain(|idx| !erased.contains(idx));
            not_checked.retain(|idx| !erased.contains(idx));

            if checked.is_empty() && not_checked.is_empty() {
                copies.remove(&key);
                continue;
            }

            if !erased.contains(&key) {
                continue;
            }

            let new_key = if checked.is_empty() {
                not_checked.remove(0)
            } else {
                checked.remove(0)
            };

            if let Some(segment) = self.segments.get_mut(new_key) {
                segment.copy_of = None;
            }
            for &idx in checked.iter().chain(not_checked.iter()) {
                if let Some(segment) = self.segments.get_mut(idx) {
                    segment.copy_of = Some(new_key);
                }
            }

            let mut moved = copies.remove(&key).unwrap_or_default();
            if !moved.0.is_empty() || !moved.1.is_empty() {
                let replacement = copies.entry(new_key).or_default();
                replacement.0.append(&mut moved.0);
                replacement.1.append(&mut moved.1);
            }
        }
    }

    /// Port of `GFAGraph::SplitInletsBeforeClip`.
    ///
    /// The path includes the first base after the future clip. Upstream splits
    /// off any copied subpath behind an internal inlet before `RemovePath`
    /// clips the original path. Rust preserves the same graph effect with
    /// stable segment indices instead of list iterators.
    pub fn split_inlets_before_clip(
        &mut self,
        path: &GfaPath,
        toright: bool,
        copies: &mut GfaCopyInfo,
    ) {
        let segn = path.segments.len();
        if segn < 3 {
            return;
        }

        let mut copy_info = BTreeMap::new();
        if toright {
            let Some(left_inlet) = (1..segn - 1).find(|&idx| {
                path.segments[idx] < self.segments.len()
                    && self.segments[path.segments[idx]].left_fork()
            }) else {
                return;
            };

            for i in left_inlet..segn - 1 {
                let iorig = path.segments[i];
                if iorig >= self.segments.len() {
                    return;
                }
                let copy_idx = self.push_segment_back(self.segments[iorig].clone());
                if self.segments[copy_idx].copy_of.is_none() {
                    self.segments[copy_idx].copy_of = Some(iorig);
                }
                let copy_of = self.segments[copy_idx].copy_of.unwrap_or(iorig);
                if self.segments[copy_idx].left_check && self.segments[copy_idx].right_check {
                    copies.entry(copy_of).or_default().1.push(copy_idx);
                } else {
                    copies.entry(copy_of).or_default().0.push(copy_idx);
                }
                copy_info.insert(iorig, copy_idx);
            }

            let first_copy = copy_info[&path.segments[left_inlet]];
            let previous = path.segments[left_inlet - 1];
            self.segments[first_copy]
                .left_connections
                .retain(|&idx| idx != previous);

            for i in left_inlet..segn - 1 {
                let iorig = path.segments[i];
                let iprev_orig = path.segments[i - 1];
                let icpy = copy_info[&iorig];

                let left_connections = std::mem::take(&mut self.segments[icpy].left_connections);
                let mut rewritten_left = Vec::new();
                for lc in left_connections {
                    if lc >= self.segments.len() {
                        continue;
                    }
                    if lc != iprev_orig {
                        self.unlink_segments(lc, iorig);
                    }
                    if let Some(&lc_copy) = copy_info.get(&lc) {
                        if lc != iprev_orig {
                            Self::prepend_unique(&mut self.segments[lc].right_connections, icpy);
                            rewritten_left.push(lc);
                            Self::prepend_unique(&mut rewritten_left, lc_copy);
                        } else {
                            rewritten_left.push(lc_copy);
                        }
                    } else {
                        Self::prepend_unique(&mut self.segments[lc].right_connections, icpy);
                        rewritten_left.push(lc);
                    }
                }
                self.segments[icpy].left_connections = rewritten_left;

                let right_connections = std::mem::take(&mut self.segments[icpy].right_connections);
                let mut rewritten_right = Vec::new();
                for rc in right_connections {
                    if rc >= self.segments.len() {
                        continue;
                    }
                    if let Some(&rc_copy) = copy_info.get(&rc) {
                        rewritten_right.push(rc_copy);
                    } else {
                        Self::prepend_unique(&mut self.segments[rc].left_connections, icpy);
                        rewritten_right.push(rc);
                    }
                }
                self.segments[icpy].right_connections = rewritten_right;
            }
        } else {
            let Some(right_inlet) = (1..segn - 1).rev().find(|&idx| {
                path.segments[idx] < self.segments.len()
                    && self.segments[path.segments[idx]].right_fork()
            }) else {
                return;
            };

            for i in 1..=right_inlet {
                let iorig = path.segments[i];
                if iorig >= self.segments.len() {
                    return;
                }
                let copy_idx = self.push_segment_back(self.segments[iorig].clone());
                if self.segments[copy_idx].copy_of.is_none() {
                    self.segments[copy_idx].copy_of = Some(iorig);
                }
                let copy_of = self.segments[copy_idx].copy_of.unwrap_or(iorig);
                if self.segments[copy_idx].left_check && self.segments[copy_idx].right_check {
                    copies.entry(copy_of).or_default().1.push(copy_idx);
                } else {
                    copies.entry(copy_of).or_default().0.push(copy_idx);
                }
                copy_info.insert(iorig, copy_idx);
            }

            let inlet_copy = copy_info[&path.segments[right_inlet]];
            let next = path.segments[right_inlet + 1];
            self.segments[inlet_copy]
                .right_connections
                .retain(|&idx| idx != next);

            for i in 1..=right_inlet {
                let iorig = path.segments[i];
                let inext_orig = path.segments[i + 1];
                let icpy = copy_info[&iorig];

                let right_connections = std::mem::take(&mut self.segments[icpy].right_connections);
                let mut rewritten_right = Vec::new();
                for rc in right_connections {
                    if rc >= self.segments.len() {
                        continue;
                    }
                    if rc != inext_orig {
                        self.unlink_segments(iorig, rc);
                    }
                    if let Some(&rc_copy) = copy_info.get(&rc) {
                        if rc != inext_orig {
                            Self::prepend_unique(&mut self.segments[rc].left_connections, icpy);
                            rewritten_right.push(rc);
                            Self::prepend_unique(&mut rewritten_right, rc_copy);
                        } else {
                            rewritten_right.push(rc_copy);
                        }
                    } else {
                        Self::prepend_unique(&mut self.segments[rc].left_connections, icpy);
                        rewritten_right.push(rc);
                    }
                }
                self.segments[icpy].right_connections = rewritten_right;

                let left_connections = std::mem::take(&mut self.segments[icpy].left_connections);
                let mut rewritten_left = Vec::new();
                for lc in left_connections {
                    if lc >= self.segments.len() {
                        continue;
                    }
                    if let Some(&lc_copy) = copy_info.get(&lc) {
                        rewritten_left.push(lc_copy);
                    } else {
                        Self::prepend_unique(&mut self.segments[lc].right_connections, icpy);
                        rewritten_left.push(lc);
                    }
                }
                self.segments[icpy].left_connections = rewritten_left;
            }
        }
    }

    /// Port of `GFAGraph::RemovePath`.
    pub fn remove_path(&mut self, path: &mut GfaPath, toright: bool, copies: &mut GfaCopyInfo) {
        let segn = path.segments.len();
        if segn < 2 {
            return;
        }

        let mut erased = BTreeSet::new();
        self.split_inlets_before_clip(path, toright, copies);

        if toright {
            let mut clip = path.right + 1;
            for j in (1..segn - 1).rev() {
                let seg_idx = path.segments[j];
                if seg_idx >= self.segments.len() {
                    continue;
                }
                if self.segments[seg_idx].right_connections.len() < 2 {
                    erased.insert(seg_idx);
                    clip += self.segments[seg_idx].len() as i32;
                } else {
                    break;
                }
            }

            self.unlink_segments(path.segments[segn - 2], path.segments[segn - 1]);
            path.clip_right(self, clip);
        } else {
            let Some(first_idx) = path.segments.first().copied() else {
                return;
            };
            if first_idx >= self.segments.len() {
                return;
            }
            let mut clip = self.segments[first_idx].len() as i32 - path.left;
            for j in 1..segn - 1 {
                let seg_idx = path.segments[j];
                if seg_idx >= self.segments.len() {
                    continue;
                }
                if self.segments[seg_idx].left_connections.len() < 2 {
                    erased.insert(seg_idx);
                    clip += self.segments[seg_idx].len() as i32;
                } else {
                    break;
                }
            }

            self.unlink_segments(path.segments[0], path.segments[1]);
            path.clip_left(self, clip);
        }

        for seg_idx in erased {
            if seg_idx >= self.segments.len() || self.segments[seg_idx].marked_for_erase {
                continue;
            }
            self.remove_links_to_segment(seg_idx);
            self.segments[seg_idx].left_connections.clear();
            self.segments[seg_idx].right_connections.clear();
            self.segments[seg_idx].marked_for_erase = true;
        }
    }

    /// Port of `GFAGraph::ExpandEdgeToMax`.
    pub fn expand_edge_to_max(&self, left_idx: usize, right_idx: usize) -> Option<GfaPath> {
        if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
            return None;
        }

        let mut segments = vec![left_idx, right_idx];
        let mut len = self.segments[left_idx].len() as i32 + self.segments[right_idx].len() as i32;

        while let Some(&last_idx) = segments.last() {
            let Some(next_idx) = self.best_right_connection(last_idx) else {
                break;
            };
            segments.push(next_idx);
            len += self.segments[next_idx].len() as i32;
        }

        while let Some(&first_idx) = segments.first() {
            let Some(prev_idx) = self.best_left_connection(first_idx) else {
                break;
            };
            segments.insert(0, prev_idx);
            len += self.segments[prev_idx].len() as i32;
        }

        let right = segments
            .last()
            .and_then(|idx| self.segments.get(*idx))
            .map(|segment| segment.len() as i32 - 1)
            .unwrap_or(-1);
        Some(GfaPath::new(segments, 0, right, len))
    }

    /// Port of `GFAGraph::ExpandToMax`.
    pub fn expand_to_max(&self, start_idx: usize) -> Option<GfaPath> {
        if start_idx >= self.segments.len() {
            return None;
        }

        let mut segments = vec![start_idx];
        let mut len = self.segments[start_idx].len() as i32;

        while let Some(&last_idx) = segments.last() {
            let Some(next_idx) = self.best_right_connection(last_idx) else {
                break;
            };
            segments.push(next_idx);
            len += self.segments[next_idx].len() as i32;
        }

        while let Some(&first_idx) = segments.first() {
            let Some(prev_idx) = self.best_left_connection(first_idx) else {
                break;
            };
            segments.insert(0, prev_idx);
            len += self.segments[prev_idx].len() as i32;
        }

        let right = segments
            .last()
            .and_then(|idx| self.segments.get(*idx))
            .map(|segment| segment.len() as i32 - 1)
            .unwrap_or(-1);
        Some(GfaPath::new(segments, 0, right, len))
    }

    /// Port of `GFAGraph::ExpandToFork`.
    pub fn expand_to_fork(&self, start_idx: usize, toright: bool, maxp: usize) -> Vec<GfaPath> {
        if start_idx >= self.segments.len() {
            return Vec::new();
        }

        let mut expansion = vec![GfaPath::new(
            vec![start_idx],
            0,
            self.segments[start_idx].len() as i32 - 1,
            self.segments[start_idx].len() as i32,
        )];
        let mut total = 1_usize;

        if toright {
            let mut keep_doing = true;
            while keep_doing && total <= maxp {
                keep_doing = false;
                let mut idx = 0;
                while idx < expansion.len() {
                    let Some(&last_idx) = expansion[idx].segments.last() else {
                        idx += 1;
                        continue;
                    };
                    if last_idx >= self.segments.len() || self.segments[last_idx].left_fork() {
                        idx += 1;
                        continue;
                    }
                    let connection_count = self.segments[last_idx].right_connections.len();
                    for conn_pos in 0..connection_count {
                        let next_idx = self.segments[last_idx].right_connections[conn_pos];
                        if next_idx >= self.segments.len() {
                            continue;
                        }
                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push(next_idx);
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push(next_idx);
                        }
                    }
                    idx += 1;
                }
            }
        } else {
            let mut keep_doing = true;
            while keep_doing && total <= maxp {
                keep_doing = false;
                let mut idx = 0;
                while idx < expansion.len() {
                    let Some(&first_idx) = expansion[idx].segments.first() else {
                        idx += 1;
                        continue;
                    };
                    if first_idx >= self.segments.len() || self.segments[first_idx].right_fork() {
                        idx += 1;
                        continue;
                    }
                    let connection_count = self.segments[first_idx].left_connections.len();
                    for conn_pos in 0..connection_count {
                        let next_idx = self.segments[first_idx].left_connections[conn_pos];
                        if next_idx >= self.segments.len() {
                            continue;
                        }
                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.insert(0, next_idx);
                            cloned.current_seg += 1;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.insert(0, next_idx);
                            expansion[idx].current_seg += 1;
                        }
                    }
                    idx += 1;
                }
            }
        }

        let mut result = Vec::new();
        for mut path in expansion {
            if toright {
                let Some(&last_idx) = path.segments.last() else {
                    continue;
                };
                if last_idx >= self.segments.len() || !self.segments[last_idx].left_fork() {
                    continue;
                }
                path.current_pos.pos = 0;
                path.current_seg = 0;
            } else {
                let Some(&first_idx) = path.segments.first() else {
                    continue;
                };
                if first_idx >= self.segments.len() || !self.segments[first_idx].right_fork() {
                    continue;
                }
                path.current_seg = path.segments.len() - 1;
                path.current_pos.pos = path
                    .segments
                    .last()
                    .and_then(|idx| self.segments.get(*idx))
                    .map(|segment| segment.len() as i32 - 1)
                    .unwrap_or(-1);
            }
            path.current_pos.segment = start_idx;
            path.left = 0;
            path.right = path
                .segments
                .last()
                .and_then(|idx| self.segments.get(*idx))
                .map(|segment| segment.len() as i32 - 1)
                .unwrap_or(-1);
            path.len = path
                .segments
                .iter()
                .filter_map(|idx| self.segments.get(*idx))
                .map(|segment| segment.len() as i32)
                .sum();
            result.push(path);
        }
        result
    }

    /// Port of `GFAGraph::Expand`.
    pub fn expand(
        &self,
        start_idx: usize,
        start_pos: i32,
        to_left: i32,
        to_right: i32,
        maxp: usize,
        repeat_check: bool,
    ) -> Vec<GfaPath> {
        if start_idx >= self.segments.len() {
            return Vec::new();
        }

        let start_len = self.segments[start_idx].len() as i32;
        let mut expansion = vec![GfaPath::new(
            vec![start_idx],
            (start_pos - to_left).max(0),
            (start_pos + to_right).min(start_len - 1),
            0,
        )];
        expansion[0].current_pos = GfaPosition::new(start_idx, start_pos);
        expansion[0].current_seg = 0;
        let mut total = 1_usize;

        let mut keep_doing = true;
        expansion[0].len = expansion[0].right - start_pos;
        while keep_doing && total <= maxp {
            keep_doing = false;
            let mut idx = 0;
            while idx < expansion.len() {
                if expansion[idx].len < to_right {
                    let Some(&last_idx) = expansion[idx].segments.last() else {
                        idx += 1;
                        continue;
                    };
                    if last_idx >= self.segments.len() {
                        idx += 1;
                        continue;
                    }
                    if repeat_check
                        && self.segments[last_idx].cyclical
                        && self.segments[last_idx].right_fork()
                    {
                        idx += 1;
                        continue;
                    }
                    let connection_count = self.segments[last_idx].right_connections.len();
                    for conn_pos in 0..connection_count {
                        let next_idx = self.segments[last_idx].right_connections[conn_pos];
                        if next_idx >= self.segments.len() {
                            continue;
                        }
                        if repeat_check
                            && self.segments[next_idx].cyclical
                            && expansion[idx].segments.contains(&next_idx)
                        {
                            continue;
                        }

                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push(next_idx);
                            cloned.right = (to_right - cloned.len - 1)
                                .min(self.segments[next_idx].len() as i32 - 1);
                            cloned.len += cloned.right + 1;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push(next_idx);
                            expansion[idx].right = (to_right - expansion[idx].len - 1)
                                .min(self.segments[next_idx].len() as i32 - 1);
                            expansion[idx].len += expansion[idx].right + 1;
                        }
                    }
                }
                idx += 1;
            }
        }

        keep_doing = true;
        let base_left = expansion.first().map(|path| path.left).unwrap_or(0);
        for path in &mut expansion {
            path.len = start_pos - base_left;
        }

        while keep_doing && total <= maxp {
            keep_doing = false;
            let mut idx = 0;
            while idx < expansion.len() {
                if expansion[idx].len < to_left {
                    let Some(&first_idx) = expansion[idx].segments.first() else {
                        idx += 1;
                        continue;
                    };
                    if first_idx >= self.segments.len() {
                        idx += 1;
                        continue;
                    }
                    if repeat_check
                        && self.segments[first_idx].cyclical
                        && self.segments[first_idx].left_fork()
                    {
                        idx += 1;
                        continue;
                    }
                    let connection_count = self.segments[first_idx].left_connections.len();
                    for conn_pos in 0..connection_count {
                        let next_idx = self.segments[first_idx].left_connections[conn_pos];
                        if next_idx >= self.segments.len() {
                            continue;
                        }
                        if repeat_check
                            && self.segments[next_idx].cyclical
                            && expansion[idx].segments.contains(&next_idx)
                        {
                            continue;
                        }

                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.insert(0, next_idx);
                            cloned.current_seg += 1;
                            cloned.left = (self.segments[next_idx].len() as i32
                                - (to_left - cloned.len))
                                .max(0);
                            cloned.len += self.segments[next_idx].len() as i32 - cloned.left;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.insert(0, next_idx);
                            expansion[idx].current_seg += 1;
                            expansion[idx].left = (self.segments[next_idx].len() as i32
                                - (to_left - expansion[idx].len))
                                .max(0);
                            expansion[idx].len +=
                                self.segments[next_idx].len() as i32 - expansion[idx].left;
                        }
                    }
                }
                idx += 1;
            }
        }

        for path in &mut expansion {
            path.len = self.path_length(path);
        }

        expansion
    }

    /// First-pass port of `GFAGraph::ExtendToFirstFork`.
    ///
    /// The upstream method aggressively extends terminal graph ends through
    /// unambiguous reversible de Bruijn graph successors and adds links when
    /// independently extended ends collide. This Rust port covers terminal
    /// k-mers contained within one segment; path-spanning terminal k-mers are
    /// still tracked by the fixture-level SAUTE parity rows.
    pub fn extend_to_first_fork(
        &mut self,
        graph: &KmerCount,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
    ) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.extend_to_first_fork_n::<N>(graph, fraction, min_count, is_stranded)
        });
    }

    fn extend_to_first_fork_n<const N: usize>(
        &mut self,
        graph: &KmerCount,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
    ) {
        if self.kmer_len == 0 || self.segments.is_empty() {
            return;
        }
        let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(self.kmer_len));
        let mut core_nodes: KmerNHashMap<N, ()> = KmerNHashMap::default();
        for segment in &self.segments {
            for kmers in segment.left_kmers.iter().chain(segment.right_kmers.iter()) {
                for kmer in kmers {
                    if let Some(kmer) = kmer.to_kmer_n::<N>() {
                        core_nodes.insert(kmer, ());
                    }
                }
            }
        }

        let mut right_extension_nodes: KmerNHashMap<N, (usize, usize)> = KmerNHashMap::default();
        let mut left_extension_nodes: KmerNHashMap<N, (usize, usize)> = KmerNHashMap::default();
        let mut right_connections: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();
        let mut left_connections: HashMap<usize, Vec<(usize, usize)>> = HashMap::new();

        let initial_len = self.segments.len();
        for seg_idx in 0..initial_len {
            if seg_idx >= self.segments.len() {
                continue;
            }
            if self.segments[seg_idx].right_connections.is_empty() {
                self.extend_right_to_first_fork(
                    seg_idx,
                    graph,
                    &max_kmer,
                    fraction,
                    min_count,
                    is_stranded,
                    &core_nodes,
                    &left_extension_nodes,
                    &mut right_extension_nodes,
                    &mut right_connections,
                );
            }
            if seg_idx < self.segments.len() && self.segments[seg_idx].left_connections.is_empty() {
                self.extend_left_to_first_fork(
                    seg_idx,
                    graph,
                    &max_kmer,
                    fraction,
                    min_count,
                    is_stranded,
                    &core_nodes,
                    &right_extension_nodes,
                    &mut left_extension_nodes,
                    &mut left_connections,
                );
            }
        }

        if right_connections.is_empty() && left_connections.is_empty() {
            return;
        }

        for (existing_idx, mut inlets) in right_connections {
            inlets.sort_by(|a, b| b.1.cmp(&a.1));
            let mut idx = 0;
            while idx < inlets.len() {
                let pos = inlets[idx].1;
                let suffix_idx = if existing_idx < self.segments.len()
                    && pos + 1 < self.segments[existing_idx].len()
                {
                    self.split_right_suffix_push(existing_idx, pos + 1)
                        .unwrap_or(existing_idx)
                } else {
                    existing_idx
                };
                while idx < inlets.len() && inlets[idx].1 == pos {
                    self.link_segments(inlets[idx].0, suffix_idx);
                    idx += 1;
                }
            }
        }

        for (existing_idx, mut inlets) in left_connections {
            inlets.sort_by(|a, b| b.1.cmp(&a.1));
            let mut idx = 0;
            while idx < inlets.len() {
                let rpos = inlets[idx].1;
                let prefix_idx = if existing_idx < self.segments.len()
                    && rpos + 1 < self.segments[existing_idx].len()
                {
                    let pos = self.segments[existing_idx].len() - rpos - 1;
                    self.split_left_prefix_push(existing_idx, pos)
                        .unwrap_or(existing_idx)
                } else {
                    existing_idx
                };
                while idx < inlets.len() && inlets[idx].1 == rpos {
                    self.link_segments(prefix_idx, inlets[idx].0);
                    idx += 1;
                }
            }
        }
        self.dedup_connections();
    }

    /// Port of `GFAGraph::RemoveRedundantPaths`.
    pub fn remove_redundant_paths(&mut self, maxp: usize) {
        for start_idx in 0..self.segments.len() {
            if self.segments[start_idx].left_connections.is_empty() {
                let direct_paths = self.expand_to_fork(start_idx, true, maxp);
                for dpath in direct_paths {
                    let dnum = dpath.segments.len();
                    if dnum < 2 {
                        continue;
                    }
                    let len = dpath.length();
                    let Some(&back_idx) = dpath.segments.last() else {
                        continue;
                    };
                    if back_idx >= self.segments.len() {
                        continue;
                    }
                    let reverse_paths = self.expand(
                        back_idx,
                        self.segments[back_idx].len() as i32 - 1,
                        len - 1,
                        0,
                        maxp,
                        false,
                    );
                    for rpath in reverse_paths {
                        let rnum = rpath.segments.len();
                        if len != rpath.length()
                            || rnum < 2
                            || rpath.segments[rnum - 2] == dpath.segments[dnum - 2]
                        {
                            continue;
                        }
                        if dpath.sequence(self) == rpath.sequence(self) {
                            for i in (0..=(dnum - 2)).rev() {
                                self.unlink_segments(dpath.segments[i], dpath.segments[i + 1]);
                                if !self.segments[dpath.segments[i]]
                                    .right_connections
                                    .is_empty()
                                {
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            if self.segments[start_idx].right_connections.is_empty() {
                let direct_paths = self.expand_to_fork(start_idx, false, maxp);
                for dpath in direct_paths {
                    if dpath.segments.len() < 2 {
                        continue;
                    }
                    let len = dpath.length();
                    let Some(&front_idx) = dpath.segments.first() else {
                        continue;
                    };
                    if front_idx >= self.segments.len() {
                        continue;
                    }
                    let reverse_paths = self.expand(front_idx, 0, 0, len - 1, maxp, false);
                    for rpath in reverse_paths {
                        if len != rpath.length()
                            || rpath.segments.len() < 2
                            || rpath.segments[1] == dpath.segments[1]
                        {
                            continue;
                        }
                        if dpath.sequence(self) == rpath.sequence(self) {
                            for i in 1..dpath.segments.len() {
                                self.unlink_segments(dpath.segments[i - 1], dpath.segments[i]);
                                if !self.segments[dpath.segments[i]].left_connections.is_empty() {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    fn path_length(&self, path: &GfaPath) -> i32 {
        if path.segments.is_empty() {
            return 0;
        }
        if path.segments.len() == 1 {
            return path.right - path.left + 1;
        }
        let first_len = path
            .segments
            .first()
            .and_then(|idx| self.segments.get(*idx))
            .map(|segment| segment.len() as i32 - path.left)
            .unwrap_or(0);
        let mut len = first_len + path.right + 1;
        for idx in path.segments.iter().skip(1).take(path.segments.len() - 2) {
            len += self
                .segments
                .get(*idx)
                .map(|segment| segment.len() as i32)
                .unwrap_or(0);
        }
        len
    }

    fn best_right_connection(&self, idx: usize) -> Option<usize> {
        let connections = self.segments.get(idx)?.right_connections.clone();
        connections
            .into_iter()
            .filter(|idx| *idx < self.segments.len())
            .max_by(|&left_idx, &right_idx| self.compare_right_candidates(left_idx, right_idx))
    }

    fn best_left_connection(&self, idx: usize) -> Option<usize> {
        let connections = self.segments.get(idx)?.left_connections.clone();
        connections
            .into_iter()
            .filter(|idx| *idx < self.segments.len())
            .max_by(|&left_idx, &right_idx| self.compare_left_candidates(left_idx, right_idx))
    }

    fn compare_right_candidates(&self, left_idx: usize, right_idx: usize) -> Ordering {
        let left = &self.segments[left_idx];
        let right = &self.segments[right_idx];
        (left.right_kmer_count + left.kmer_count)
            .cmp(&(right.right_kmer_count + right.kmer_count))
            .then_with(|| {
                (left.right_len + left.len() as i32).cmp(&(right.right_len + right.len() as i32))
            })
            .then_with(|| right.seq.cmp(&left.seq))
    }

    fn compare_left_candidates(&self, left_idx: usize, right_idx: usize) -> Ordering {
        let left = &self.segments[left_idx];
        let right = &self.segments[right_idx];
        (left.left_kmer_count + left.kmer_count)
            .cmp(&(right.left_kmer_count + right.kmer_count))
            .then_with(|| {
                (left.left_len + left.len() as i32).cmp(&(right.left_len + right.len() as i32))
            })
            .then_with(|| right.seq.cmp(&left.seq))
    }

    fn prepend_unique(connections: &mut Vec<usize>, idx: usize) {
        if !connections.contains(&idx) {
            connections.insert(0, idx);
        }
    }

    fn format_gfa_coverage(value: f64) -> String {
        if value.fract() == 0.0 {
            return format!("{value:.0}");
        }
        let mut formatted = format!("{value:.6}");
        while formatted.contains('.') && formatted.ends_with('0') {
            formatted.pop();
        }
        if formatted.ends_with('.') {
            formatted.pop();
        }
        formatted
    }

    fn sequence_for_segments(&self, path: &[usize]) -> String {
        let mut sequence = String::new();
        for &idx in path {
            if let Some(segment) = self.segments.get(idx) {
                sequence.push_str(&segment.sequence_string());
            }
        }
        sequence
    }

    fn variant_path_scores(&self, max_stack: usize) -> Vec<BTreeSet<(usize, i32)>> {
        let mut seg_scores = vec![BTreeSet::new(); self.segments.len()];
        let mut current_segs = Vec::new();
        for (idx, segment) in self.segments.iter().enumerate() {
            if segment.right_connections.is_empty() {
                current_segs.push(idx);
                seg_scores[idx].insert((segment.kmer_count, segment.len() as i32));
            }
        }

        while !current_segs.is_empty() {
            let mut next_step_segs = Vec::new();
            while let Some(right_idx) = current_segs.pop() {
                if right_idx >= self.segments.len() {
                    continue;
                }
                let right_scores = seg_scores[right_idx].clone();
                for &left_idx in &self.segments[right_idx].left_connections {
                    if left_idx >= self.segments.len() {
                        continue;
                    }
                    let old_size = seg_scores[left_idx].len();
                    let old_min = seg_scores[left_idx].iter().next().copied();
                    for score in &right_scores {
                        seg_scores[left_idx].insert((
                            score.0 + self.segments[left_idx].kmer_count,
                            score.1 + self.segments[left_idx].len() as i32,
                        ));
                    }
                    while seg_scores[left_idx].len() > max_stack {
                        let Some(first) = seg_scores[left_idx].iter().next().copied() else {
                            break;
                        };
                        seg_scores[left_idx].remove(&first);
                    }
                    if seg_scores[left_idx].len() > old_size
                        || old_min.is_some_and(|min_score| {
                            seg_scores[left_idx]
                                .iter()
                                .next()
                                .is_some_and(|new_min| *new_min > min_score)
                        })
                    {
                        next_step_segs.push(left_idx);
                    }
                }
            }
            current_segs = next_step_segs;
        }
        seg_scores
    }

    fn selected_segment_score(&self, idx: usize) -> (usize, i32) {
        let segment = &self.segments[idx];
        (
            segment.left_kmer_count + segment.kmer_count + segment.right_kmer_count,
            segment.left_len + segment.len() as i32 + segment.right_len,
        )
    }

    fn max_assign_score(score: &mut (usize, i32), candidate: (usize, i32)) {
        if *score < candidate {
            *score = candidate;
        }
    }

    pub fn remove_links_to_segment(&mut self, removed_idx: usize) {
        for seg in &mut self.segments {
            seg.left_connections.retain(|&idx| idx != removed_idx);
            seg.right_connections.retain(|&idx| idx != removed_idx);
        }
    }

    pub fn check_connections(&self) -> bool {
        for (idx, segment) in self.segments.iter().enumerate() {
            for &right_idx in &segment.right_connections {
                let Some(right) = self.segments.get(right_idx) else {
                    return false;
                };
                if right
                    .left_connections
                    .iter()
                    .filter(|&&left| left == idx)
                    .count()
                    != 1
                {
                    return false;
                }
            }
            for &left_idx in &segment.left_connections {
                let Some(left) = self.segments.get(left_idx) else {
                    return false;
                };
                if left
                    .right_connections
                    .iter()
                    .filter(|&&right| right == idx)
                    .count()
                    != 1
                {
                    return false;
                }
            }
        }

        true
    }

    pub fn link_segments(&mut self, left_idx: usize, right_idx: usize) {
        if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
            return;
        }
        if !self.segments[left_idx]
            .right_connections
            .contains(&right_idx)
        {
            self.segments[left_idx]
                .right_connections
                .insert(0, right_idx);
            self.segments[right_idx]
                .left_connections
                .insert(0, left_idx);
        }
    }

    pub fn unlink_segments(&mut self, left_idx: usize, right_idx: usize) {
        if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
            return;
        }
        self.segments[left_idx]
            .right_connections
            .retain(|&idx| idx != right_idx);
        self.segments[right_idx]
            .left_connections
            .retain(|&idx| idx != left_idx);
    }

    pub fn transfer_right_links(&mut self, from_idx: usize, to_idx: usize) {
        if from_idx >= self.segments.len() || to_idx >= self.segments.len() {
            return;
        }
        let right_connections = std::mem::take(&mut self.segments[from_idx].right_connections);
        for right_idx in right_connections {
            if right_idx >= self.segments.len() {
                continue;
            }
            self.segments[right_idx]
                .left_connections
                .retain(|&idx| idx != from_idx);
            self.link_segments(to_idx, right_idx);
        }
    }

    pub fn transfer_left_links(&mut self, from_idx: usize, to_idx: usize) {
        if from_idx >= self.segments.len() || to_idx >= self.segments.len() {
            return;
        }
        let left_connections = std::mem::take(&mut self.segments[from_idx].left_connections);
        for left_idx in left_connections {
            if left_idx >= self.segments.len() {
                continue;
            }
            self.segments[left_idx]
                .right_connections
                .retain(|&idx| idx != from_idx);
            self.link_segments(left_idx, to_idx);
        }
    }

    pub fn remove_segment(&mut self, idx: usize) -> Option<GfaSegment> {
        if idx >= self.segments.len() {
            return None;
        }
        let removed = self.segments[idx].clone();
        self.remove_segments(&BTreeSet::from([idx]));
        Some(removed)
    }

    fn remove_segment_in_place(&mut self, idx: usize) {
        if idx < self.segments.len() {
            self.remove_segments(&BTreeSet::from([idx]));
        }
    }

    pub fn push_segment_back(&mut self, mut segment: GfaSegment) -> usize {
        self.max_num += 1;
        segment.num = self.max_num;
        self.segments.push(segment);
        self.segments.len() - 1
    }

    pub fn push_segment_front(&mut self, mut segment: GfaSegment) -> usize {
        self.max_num += 1;
        segment.num = self.max_num;
        Self::shift_segment_indices_right(&mut segment.left_connections);
        Self::shift_segment_indices_right(&mut segment.right_connections);
        if let Some(copy_of) = &mut segment.copy_of {
            *copy_of += 1;
        }

        for existing in &mut self.segments {
            Self::shift_segment_indices_right(&mut existing.left_connections);
            Self::shift_segment_indices_right(&mut existing.right_connections);
            if let Some(copy_of) = &mut existing.copy_of {
                *copy_of += 1;
            }
        }
        self.segments.insert(0, segment);
        0
    }

    fn shift_segment_indices_right(indices: &mut [usize]) {
        for idx in indices {
            *idx += 1;
        }
    }

    fn shift_segment_index_set_right(indices: &mut BTreeSet<usize>) {
        *indices = indices.iter().map(|idx| idx + 1).collect();
    }

    fn push_segment_front_tracking(
        &mut self,
        segment: GfaSegment,
        remove: &mut BTreeSet<usize>,
        tracked_indices: &mut [&mut usize],
    ) -> usize {
        Self::shift_segment_index_set_right(remove);
        for idx in tracked_indices {
            **idx += 1;
        }
        self.push_segment_front(segment)
    }

    /// Port of `GFAGraph::CutToChunks`.
    pub fn cut_to_chunks(&mut self) {
        for segment in &mut self.segments {
            segment.ensure_forks_len();
        }

        for idx in 0..self.segments.len() {
            if self.segments[idx]
                .forks
                .last()
                .is_some_and(|fork| fork & GFA_RIGHT_FORK != 0)
            {
                let right_connections = self.segments[idx].right_connections.clone();
                for right in right_connections {
                    if let Some(segment) = self.segments.get_mut(right) {
                        segment.ensure_forks_len();
                        if let Some(first) = segment.forks.first_mut() {
                            *first |= GFA_RIGHT_BRANCH;
                        }
                    }
                }
            }

            if self.segments[idx]
                .forks
                .first()
                .is_some_and(|fork| fork & GFA_LEFT_FORK != 0)
            {
                let left_connections = self.segments[idx].left_connections.clone();
                for left in left_connections {
                    if let Some(segment) = self.segments.get_mut(left) {
                        segment.ensure_forks_len();
                        if let Some(last) = segment.forks.last_mut() {
                            *last |= GFA_LEFT_BRANCH;
                        }
                    }
                }
            }
        }

        let mut idx = 0;
        while idx < self.segments.len() {
            self.segments[idx].ensure_forks_len();
            let mut pos = 0;
            while pos < self.segments[idx].len() {
                if pos > 0 && (self.segments[idx].forks[pos] & GFA_LEFT_FORK) != 0 {
                    idx = self.split_prefix_to_front(idx, pos, GFA_LEFT_BRANCH, GFA_NO_FORK);
                    pos = 0;
                    continue;
                }
                if pos + 1 < self.segments[idx].len()
                    && (self.segments[idx].forks[pos] & GFA_RIGHT_FORK) != 0
                {
                    idx = self.split_prefix_to_front(idx, pos + 1, GFA_NO_FORK, GFA_RIGHT_BRANCH);
                    pos = 0;
                    continue;
                }
                pos += 1;
            }
            idx += 1;
        }
    }

    fn split_prefix_to_front(
        &mut self,
        idx: usize,
        len: usize,
        prefix_last_flag: i32,
        remaining_first_flag: i32,
    ) -> usize {
        if idx >= self.segments.len() || len == 0 || len >= self.segments[idx].len() {
            return idx;
        }
        self.segments[idx].ensure_kmer_evidence_len();
        let prefix_seq: Vec<char> = self.segments[idx].seq.drain(0..len).collect();
        let mut prefix_forks: Vec<i32> = self.segments[idx].forks.drain(0..len).collect();
        if prefix_last_flag != GFA_NO_FORK {
            if let Some(last) = prefix_forks.last_mut() {
                *last |= prefix_last_flag;
            }
        }

        let group = self.segments[idx].group;
        let cyclical = self.segments[idx].cyclical;
        let frame = self.segments[idx].frame;
        let prefix_left_kmers: Vec<Vec<GfaKmerEvidence>> =
            self.segments[idx].left_kmers.drain(0..len).collect();
        let prefix_right_kmers: Vec<Vec<GfaKmerEvidence>> =
            self.segments[idx].right_kmers.drain(0..len).collect();
        if remaining_first_flag != GFA_NO_FORK {
            if let Some(first) = self.segments[idx].forks.first_mut() {
                *first |= remaining_first_flag;
            }
        }

        let mut prefix = GfaSegment::new(prefix_seq);
        prefix.forks = prefix_forks;
        prefix.left_kmers = prefix_left_kmers;
        prefix.right_kmers = prefix_right_kmers;
        prefix.group = group;
        prefix.cyclical = cyclical;
        if frame >= 0 {
            prefix.frame = frame;
            self.segments[idx].frame = (frame + len as i32) % 3;
        }

        self.push_segment_front(prefix);
        let original_idx = idx + 1;
        self.transfer_left_links(original_idx, 0);
        self.link_segments(0, original_idx);
        original_idx
    }

    /// Port of `GFAGraph::CalculateChainLength` for the simplified
    /// vector-backed GFA representation.
    pub fn calculate_chain_length(&mut self) {
        let mut left_frontier = Vec::new();
        let mut right_frontier = Vec::new();
        for (idx, segment) in self.segments.iter_mut().enumerate() {
            if segment.left_connections.is_empty() {
                left_frontier.push(idx);
            }
            if segment.right_connections.is_empty() {
                right_frontier.push(idx);
            }
            segment.left_len = 0;
            segment.right_len = 0;
        }

        while !left_frontier.is_empty() {
            let mut next = Vec::new();
            for idx in left_frontier.drain(..) {
                if idx >= self.segments.len() {
                    continue;
                }
                let next_len = self.segments[idx].left_len + self.segments[idx].len() as i32;
                let right_connections = self.segments[idx].right_connections.clone();
                for connected in right_connections {
                    if let Some(segment) = self.segments.get_mut(connected) {
                        if next_len > segment.left_len {
                            segment.left_len = next_len;
                            next.push(connected);
                        }
                    }
                }
            }
            left_frontier = next;
        }

        while !right_frontier.is_empty() {
            let mut next = Vec::new();
            for idx in right_frontier.drain(..) {
                if idx >= self.segments.len() {
                    continue;
                }
                let next_len = self.segments[idx].right_len + self.segments[idx].len() as i32;
                let left_connections = self.segments[idx].left_connections.clone();
                for connected in left_connections {
                    if let Some(segment) = self.segments.get_mut(connected) {
                        if next_len > segment.right_len {
                            segment.right_len = next_len;
                            next.push(connected);
                        }
                    }
                }
            }
            right_frontier = next;
        }
    }

    /// Port of `GFAGraph::GenerateKmers`.
    pub fn generate_kmers<G: DBGraph>(&mut self, dbg_graph: &G) {
        let kmer_len = dbg_graph.kmer_len();
        let mut k_signature = BTreeSet::new();
        for segment in &mut self.segments {
            segment.clear_kmer_evidence();
        }

        for seg_idx in 0..self.segments.len() {
            let seq_len = self.segments[seg_idx].len();
            let sequence = self.segments[seg_idx].sequence_string();

            if seq_len >= kmer_len {
                for lpos in 0..=seq_len - kmer_len {
                    let kmer = Kmer::from_kmer_str(&sequence[lpos..lpos + kmer_len]);
                    if self.kmer_has_abundance(dbg_graph, &kmer) {
                        self.add_left_kmer_evidence(seg_idx, lpos, kmer, &mut k_signature);
                        self.add_right_kmer_evidence(
                            seg_idx,
                            lpos + kmer_len - 1,
                            kmer,
                            &mut k_signature,
                        );
                    }
                }
            }

            if !self.segments[seg_idx].left_connections.is_empty() {
                let local_len = (kmer_len - 1).min(seq_len);
                let paths = self.expand(
                    seg_idx,
                    0,
                    kmer_len as i32 - 1,
                    local_len as i32 - 1,
                    usize::MAX,
                    false,
                );
                for path in paths {
                    if path.length() < kmer_len as i32 {
                        continue;
                    }
                    let path_sequence = path.sequence(self);
                    let mut rpos = local_len as i32 - 1;
                    for start in (0..=path_sequence.len() - kmer_len).rev() {
                        let kmer = Kmer::from_kmer_str(&path_sequence[start..start + kmer_len]);
                        if rpos >= 0 && self.kmer_has_abundance(dbg_graph, &kmer) {
                            self.add_right_kmer_evidence(
                                seg_idx,
                                rpos as usize,
                                kmer,
                                &mut k_signature,
                            );
                        }
                        rpos -= 1;
                    }
                }
            }

            if !self.segments[seg_idx].right_connections.is_empty() {
                let local_len = (kmer_len - 1).min(seq_len);
                let paths = self.expand(
                    seg_idx,
                    seq_len as i32 - 1,
                    local_len as i32 - 1,
                    kmer_len as i32 - 1,
                    usize::MAX,
                    false,
                );
                for path in paths {
                    if path.length() < kmer_len as i32 {
                        continue;
                    }
                    let path_sequence = path.sequence(self);
                    let mut lpos =
                        seq_len as i32 - local_len as i32 + path.length() - kmer_len as i32;
                    for start in (0..=path_sequence.len() - kmer_len).rev() {
                        let kmer = Kmer::from_kmer_str(&path_sequence[start..start + kmer_len]);
                        if lpos >= 0 && self.kmer_has_abundance(dbg_graph, &kmer) {
                            self.add_left_kmer_evidence(
                                seg_idx,
                                lpos as usize,
                                kmer,
                                &mut k_signature,
                            );
                        }
                        lpos -= 1;
                    }
                }
            }
        }

        self.k_signature = k_signature
            .iter()
            .map(|kmer| kmer.oahash() as usize)
            .collect();
        self.calculate_segment_coverage(dbg_graph);
        self.enumerate_segments();
    }

    /// Port of `GFAGraph::GenerateKmersAndScores`.
    pub fn generate_kmers_and_scores<G: DBGraph>(&mut self, dbg_graph: &G) {
        self.generate_kmers(dbg_graph);
        self.calculate_chain_length();
        self.calculate_coverage_and_enumerate_segments();
    }

    fn kmer_has_abundance<G: DBGraph>(&self, dbg_graph: &G, kmer: &Kmer) -> bool {
        let node = dbg_graph.get_node(kmer);
        dbg_graph.abundance(&node) > 0
    }

    fn add_left_kmer_evidence(
        &mut self,
        seg_idx: usize,
        pos: usize,
        kmer: Kmer,
        k_signature: &mut BTreeSet<GfaKmerEvidence>,
    ) {
        let Some(segment) = self.segments.get_mut(seg_idx) else {
            return;
        };
        segment.ensure_kmer_evidence_len();
        let Some(kmers) = segment.left_kmers.get_mut(pos) else {
            return;
        };
        let evidence = GfaKmerEvidence::from_kmer(kmer);
        if !kmers.iter().any(|existing| *existing == evidence) {
            kmers.insert(0, evidence);
            kmers.sort();
            kmers.dedup();
            k_signature.insert(evidence);
        }
    }

    fn add_right_kmer_evidence(
        &mut self,
        seg_idx: usize,
        pos: usize,
        kmer: Kmer,
        k_signature: &mut BTreeSet<GfaKmerEvidence>,
    ) {
        let Some(segment) = self.segments.get_mut(seg_idx) else {
            return;
        };
        segment.ensure_kmer_evidence_len();
        let Some(kmers) = segment.right_kmers.get_mut(pos) else {
            return;
        };
        let evidence = GfaKmerEvidence::from_kmer(kmer);
        if !kmers.iter().any(|existing| *existing == evidence) {
            kmers.insert(0, evidence);
            kmers.sort();
            kmers.dedup();
            k_signature.insert(evidence);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn extend_right_to_first_fork<const N: usize>(
        &mut self,
        seg_idx: usize,
        graph: &KmerCount,
        max_kmer: &KmerN<N>,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
        core_nodes: &KmerNHashMap<N, ()>,
        left_extension_nodes: &KmerNHashMap<N, (usize, usize)>,
        right_extension_nodes: &mut KmerNHashMap<N, (usize, usize)>,
        right_connections: &mut HashMap<usize, Vec<(usize, usize)>>,
    ) {
        let Some(mut node) = self.terminal_right_kmer_n::<N>(seg_idx) else {
            return;
        };
        loop {
            let successors = get_reversible_node_successors_f_n(
                graph,
                &node,
                self.kmer_len,
                max_kmer,
                fraction,
                min_count,
                is_stranded,
                true,
                true,
            );
            if successors.len() != 1 {
                break;
            }
            let successor = &successors[0];
            node = successor.kmer;
            let node_key = node;
            if core_nodes.contains_key(&node_key) || left_extension_nodes.contains_key(&node_key) {
                break;
            }
            let pos = self.segments[seg_idx].len();
            if let Some(&(existing_idx, existing_pos)) = right_extension_nodes.get(&node_key) {
                if existing_idx == seg_idx {
                    break;
                }
                self.push_right_extension_base_n(seg_idx, BIN2NT[successor.nt as usize], node);
                if existing_idx < self.segments.len()
                    && existing_pos < self.segments[existing_idx].len().saturating_sub(1)
                {
                    right_connections
                        .entry(existing_idx)
                        .or_default()
                        .push((seg_idx, existing_pos));
                }
                break;
            }
            right_extension_nodes.insert(node_key, (seg_idx, pos));
            self.push_right_extension_base_n(seg_idx, BIN2NT[successor.nt as usize], node);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn extend_left_to_first_fork<const N: usize>(
        &mut self,
        seg_idx: usize,
        graph: &KmerCount,
        max_kmer: &KmerN<N>,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
        core_nodes: &KmerNHashMap<N, ()>,
        right_extension_nodes: &KmerNHashMap<N, (usize, usize)>,
        left_extension_nodes: &mut KmerNHashMap<N, (usize, usize)>,
        left_connections: &mut HashMap<usize, Vec<(usize, usize)>>,
    ) {
        let Some(node) = self.terminal_left_kmer_n::<N>(seg_idx) else {
            return;
        };
        let mut rev_node = node.revcomp(self.kmer_len);
        loop {
            let successors = get_reversible_node_successors_f_n(
                graph,
                &rev_node,
                self.kmer_len,
                max_kmer,
                fraction,
                min_count,
                is_stranded,
                true,
                true,
            );
            if successors.len() != 1 {
                break;
            }
            let successor = &successors[0];
            rev_node = successor.kmer;
            let node = rev_node.revcomp(self.kmer_len);
            let node_key = node;
            if core_nodes.contains_key(&node_key) || right_extension_nodes.contains_key(&node_key) {
                break;
            }
            let pos_from_right = self.segments[seg_idx].len();
            if let Some(&(existing_idx, existing_pos)) = left_extension_nodes.get(&node_key) {
                if existing_idx == seg_idx {
                    break;
                }
                self.push_left_extension_base_n(
                    seg_idx,
                    complement(BIN2NT[successor.nt as usize]),
                    node,
                );
                if existing_idx < self.segments.len()
                    && existing_pos < self.segments[existing_idx].len().saturating_sub(1)
                {
                    left_connections
                        .entry(existing_idx)
                        .or_default()
                        .push((seg_idx, existing_pos));
                }
                break;
            }
            left_extension_nodes.insert(node_key, (seg_idx, pos_from_right));
            self.push_left_extension_base_n(
                seg_idx,
                complement(BIN2NT[successor.nt as usize]),
                node,
            );
        }
    }

    fn terminal_right_kmer_n<const N: usize>(&self, seg_idx: usize) -> Option<KmerN<N>> {
        let segment = self.segments.get(seg_idx)?;
        if segment.len() >= self.kmer_len {
            let kmer: String = segment.seq[segment.len() - self.kmer_len..]
                .iter()
                .collect();
            return Some(KmerN::<N>::from_kmer_str(&kmer));
        }
        let paths = self.expand(
            seg_idx,
            segment.len() as i32 - 1,
            self.kmer_len.saturating_sub(1) as i32,
            0,
            usize::MAX,
            false,
        );
        if paths.len() != 1 || paths[0].length().max(0) as usize != self.kmer_len {
            return None;
        }
        Some(KmerN::<N>::from_kmer_str(&paths[0].sequence(self)))
    }

    fn terminal_left_kmer_n<const N: usize>(&self, seg_idx: usize) -> Option<KmerN<N>> {
        let segment = self.segments.get(seg_idx)?;
        if segment.len() >= self.kmer_len {
            let kmer: String = segment.seq[..self.kmer_len].iter().collect();
            return Some(KmerN::<N>::from_kmer_str(&kmer));
        }
        let paths = self.expand(
            seg_idx,
            0,
            0,
            self.kmer_len.saturating_sub(1) as i32,
            usize::MAX,
            false,
        );
        if paths.len() != 1 || paths[0].length().max(0) as usize != self.kmer_len {
            return None;
        }
        Some(KmerN::<N>::from_kmer_str(&paths[0].sequence(self)))
    }

    fn push_right_extension_base_n<const N: usize>(
        &mut self,
        seg_idx: usize,
        nt: char,
        node: KmerN<N>,
    ) {
        let Some(segment) = self.segments.get_mut(seg_idx) else {
            return;
        };
        segment.seq.push(nt);
        segment.forks.push(GFA_NO_FORK);
        segment.left_kmers.push(Vec::new());
        segment
            .right_kmers
            .push(vec![GfaKmerEvidence::from_kmer_n(node)]);
        segment.kmer_count += 1;
    }

    fn push_left_extension_base_n<const N: usize>(
        &mut self,
        seg_idx: usize,
        nt: char,
        node: KmerN<N>,
    ) {
        let Some(segment) = self.segments.get_mut(seg_idx) else {
            return;
        };
        segment.seq.insert(0, nt);
        segment.forks.insert(0, GFA_NO_FORK);
        segment
            .left_kmers
            .insert(0, vec![GfaKmerEvidence::from_kmer_n(node)]);
        segment.right_kmers.insert(0, Vec::new());
        segment.kmer_count += 1;
        if segment.frame >= 0 {
            segment.frame = (segment.frame + 2) % 3;
        }
    }

    fn split_right_suffix_push(&mut self, idx: usize, suffix_start: usize) -> Option<usize> {
        if idx >= self.segments.len()
            || suffix_start == 0
            || suffix_start >= self.segments[idx].len()
        {
            return None;
        }
        let suffix_idx = self.segments.len();
        let (mut suffix, old_right) = {
            let segment = &mut self.segments[idx];
            segment.ensure_kmer_evidence_len();
            let suffix_seq = segment.seq.split_off(suffix_start);
            let suffix_forks = segment.forks.split_off(suffix_start);
            let suffix_left_kmers = segment.left_kmers.split_off(suffix_start);
            let suffix_right_kmers = segment.right_kmers.split_off(suffix_start);
            let old_right = std::mem::take(&mut segment.right_connections);
            let mut suffix = GfaSegment::new(suffix_seq);
            suffix.forks = suffix_forks;
            suffix.left_kmers = suffix_left_kmers;
            suffix.right_kmers = suffix_right_kmers;
            suffix.group = segment.group;
            suffix.cyclical = segment.cyclical;
            suffix.frame = if segment.frame >= 0 {
                (segment.frame + suffix_start as i32) % 3
            } else {
                -1
            };
            (suffix, old_right)
        };
        for &right_idx in &old_right {
            if right_idx >= self.segments.len() {
                continue;
            }
            for left in &mut self.segments[right_idx].left_connections {
                if *left == idx {
                    *left = suffix_idx;
                }
            }
        }
        suffix.right_connections = old_right;
        self.segments.push(suffix);
        self.link_segments(idx, suffix_idx);
        Some(suffix_idx)
    }

    fn split_left_prefix_push(&mut self, idx: usize, prefix_len: usize) -> Option<usize> {
        if idx >= self.segments.len() || prefix_len == 0 || prefix_len >= self.segments[idx].len() {
            return None;
        }
        let prefix_idx = self.segments.len();
        let (mut prefix, old_left) = {
            let segment = &mut self.segments[idx];
            segment.ensure_kmer_evidence_len();
            let prefix_seq: Vec<char> = segment.seq.drain(0..prefix_len).collect();
            let prefix_forks: Vec<i32> = segment.forks.drain(0..prefix_len).collect();
            let prefix_left_kmers: Vec<Vec<GfaKmerEvidence>> =
                segment.left_kmers.drain(0..prefix_len).collect();
            let prefix_right_kmers: Vec<Vec<GfaKmerEvidence>> =
                segment.right_kmers.drain(0..prefix_len).collect();
            let old_left = std::mem::take(&mut segment.left_connections);
            let mut prefix = GfaSegment::new(prefix_seq);
            prefix.forks = prefix_forks;
            prefix.left_kmers = prefix_left_kmers;
            prefix.right_kmers = prefix_right_kmers;
            prefix.group = segment.group;
            prefix.cyclical = segment.cyclical;
            prefix.frame = segment.frame;
            if segment.frame >= 0 {
                segment.frame = (segment.frame + prefix_len as i32) % 3;
            }
            (prefix, old_left)
        };
        for &left_idx in &old_left {
            if left_idx >= self.segments.len() {
                continue;
            }
            for right in &mut self.segments[left_idx].right_connections {
                if *right == idx {
                    *right = prefix_idx;
                }
            }
        }
        prefix.left_connections = old_left;
        self.segments.push(prefix);
        self.link_segments(prefix_idx, idx);
        Some(prefix_idx)
    }

    fn move_left_prefix_segment(
        &mut self,
        idx: usize,
        prefix_len: usize,
        group: i32,
    ) -> Option<GfaSegment> {
        if idx >= self.segments.len() || prefix_len == 0 || prefix_len >= self.segments[idx].len() {
            return None;
        }
        let segment = &mut self.segments[idx];
        segment.ensure_kmer_evidence_len();
        let prefix_seq: Vec<char> = segment.seq.drain(0..prefix_len).collect();
        let prefix_forks: Vec<i32> = segment.forks.drain(0..prefix_len).collect();
        let prefix_left_kmers: Vec<Vec<GfaKmerEvidence>> =
            segment.left_kmers.drain(0..prefix_len).collect();
        let prefix_right_kmers: Vec<Vec<GfaKmerEvidence>> =
            segment.right_kmers.drain(0..prefix_len).collect();
        let mut prefix = GfaSegment::new(prefix_seq);
        prefix.forks = prefix_forks;
        prefix.left_kmers = prefix_left_kmers;
        prefix.right_kmers = prefix_right_kmers;
        prefix.group = group;
        prefix.cyclical = segment.cyclical;
        prefix.frame = segment.frame;
        if segment.frame >= 0 {
            segment.frame = (segment.frame + prefix_len as i32) % 3;
        }
        Some(prefix)
    }

    fn move_right_suffix_segment(
        &mut self,
        idx: usize,
        suffix_start: usize,
        group: i32,
    ) -> Option<GfaSegment> {
        if idx >= self.segments.len()
            || suffix_start == 0
            || suffix_start >= self.segments[idx].len()
        {
            return None;
        }
        let segment = &mut self.segments[idx];
        segment.ensure_kmer_evidence_len();
        let suffix_seq = segment.seq.split_off(suffix_start);
        let suffix_forks = segment.forks.split_off(suffix_start);
        let suffix_left_kmers = segment.left_kmers.split_off(suffix_start);
        let suffix_right_kmers = segment.right_kmers.split_off(suffix_start);
        let mut suffix = GfaSegment::new(suffix_seq);
        suffix.forks = suffix_forks;
        suffix.left_kmers = suffix_left_kmers;
        suffix.right_kmers = suffix_right_kmers;
        suffix.group = group;
        suffix.cyclical = segment.cyclical;
        if segment.frame >= 0 {
            suffix.frame = (segment.frame + suffix_start as i32) % 3;
        }
        Some(suffix)
    }

    fn calculate_segment_coverage<G: DBGraph>(&mut self, dbg_graph: &G) {
        for idx in 0..self.segments.len() {
            let mut counts = Vec::new();
            self.segments[idx].ensure_kmer_evidence_len();
            for pos in 0..self.segments[idx].len() {
                let left_count: usize = self.segments[idx].left_kmers[pos]
                    .iter()
                    .map(|kmer| self.kmer_abundance(dbg_graph, kmer))
                    .sum();
                let right_count: usize = self.segments[idx].right_kmers[pos]
                    .iter()
                    .map(|kmer| self.kmer_abundance(dbg_graph, kmer))
                    .sum();
                counts.push(left_count.max(right_count));
            }
            counts.sort_unstable();
            let last_chunk = counts.len() / 20;
            let split = counts.len().saturating_sub(last_chunk);
            let count1: usize = counts[..split].iter().sum();
            let count2: usize = counts[split..].iter().sum();
            self.segments[idx].kmer_count = if count2 >= count1 {
                count1
            } else {
                count1 + count2
            };
        }
    }

    fn kmer_abundance<G: DBGraph>(&self, dbg_graph: &G, kmer: &GfaKmerEvidence) -> usize {
        let runtime_kmer = kmer.to_kmer(self.kmer_len);
        let node = dbg_graph.get_node(&runtime_kmer);
        dbg_graph.abundance(&node).max(0) as usize
    }

    fn merge_kmer_lists(into: &mut Vec<GfaKmerEvidence>, from: &[GfaKmerEvidence]) {
        into.extend(from.iter().copied());
        into.sort();
        into.dedup();
    }

    fn merge_kmer_lists_from(into: &mut Vec<GfaKmerEvidence>, from: &mut Vec<GfaKmerEvidence>) {
        into.append(from);
        into.sort();
        into.dedup();
    }

    fn prepend_kmer_list_from(into: &mut Vec<GfaKmerEvidence>, from: &mut Vec<GfaKmerEvidence>) {
        if from.is_empty() {
            return;
        }
        from.append(into);
        std::mem::swap(into, from);
    }

    /// Port of `GFAGraph::CalculateCoverageAndEnumerateSegments`.
    pub fn calculate_coverage_and_enumerate_segments(&mut self) {
        let mut left_frontier = Vec::new();
        let mut right_frontier = Vec::new();
        for (idx, segment) in self.segments.iter_mut().enumerate() {
            if segment.left_connections.is_empty() {
                left_frontier.push(idx);
            }
            if segment.right_connections.is_empty() {
                right_frontier.push(idx);
            }
            segment.left_kmer_count = 0;
            segment.right_kmer_count = 0;
        }

        while !left_frontier.is_empty() {
            let mut next = Vec::new();
            for idx in left_frontier.drain(..) {
                if idx >= self.segments.len() {
                    continue;
                }
                let next_count = self.segments[idx].left_kmer_count + self.segments[idx].kmer_count;
                let right_connections = self.segments[idx].right_connections.clone();
                for connected in right_connections {
                    if let Some(segment) = self.segments.get_mut(connected) {
                        if next_count > segment.left_kmer_count {
                            segment.left_kmer_count = next_count;
                            next.push(connected);
                        }
                    }
                }
            }
            left_frontier = next;
        }

        while !right_frontier.is_empty() {
            let mut next = Vec::new();
            for idx in right_frontier.drain(..) {
                if idx >= self.segments.len() {
                    continue;
                }
                let next_count =
                    self.segments[idx].right_kmer_count + self.segments[idx].kmer_count;
                let left_connections = self.segments[idx].left_connections.clone();
                for connected in left_connections {
                    if let Some(segment) = self.segments.get_mut(connected) {
                        if next_count > segment.right_kmer_count {
                            segment.right_kmer_count = next_count;
                            next.push(connected);
                        }
                    }
                }
            }
            right_frontier = next;
        }

        self.enumerate_segments();
    }

    pub fn enumerate_segments(&mut self) {
        self.max_num = 0;
        for segment in &mut self.segments {
            self.max_num += 1;
            segment.num = self.max_num;
        }
        self.size = self.max_num as usize;
    }

    /// Port of `GFAGraph::AssignGroupNumber`.
    pub fn assign_group_number(&mut self) -> i32 {
        for segment in &mut self.segments {
            segment.group = 0;
        }

        let mut group = 0_i32;
        for idx in 0..self.segments.len() {
            if self.segments[idx].group > 0 {
                continue;
            }
            group += 1;
            self.segments[idx].group = group;
            let mut links = Vec::new();
            links.extend(self.segments[idx].left_connections.clone());
            links.extend(self.segments[idx].right_connections.clone());
            while let Some(link) = links.pop() {
                if link >= self.segments.len() || self.segments[link].group != 0 {
                    continue;
                }
                self.segments[link].group = group;
                links.extend(self.segments[link].left_connections.clone());
                links.extend(self.segments[link].right_connections.clone());
            }
        }

        group
    }

    /// Port of `GFAGraph::TrimGroups` over the simplified segment storage.
    pub fn trim_groups(&mut self, fraction: f64, min_len: usize) {
        let mut group_len: BTreeMap<i32, i32> = BTreeMap::new();
        for segment in &self.segments {
            let seg_len = segment.left_len + segment.len() as i32 + segment.right_len;
            group_len
                .entry(segment.group)
                .and_modify(|current| *current = (*current).max(seg_len))
                .or_insert(seg_len);
        }

        let mut remove = BTreeSet::new();
        for (idx, segment) in self.segments.iter().enumerate() {
            let graph_len = *group_len.get(&segment.group).unwrap_or(&0);
            let seg_len = segment.left_len + segment.len() as i32 + segment.right_len;
            if seg_len < min_len as i32 || (seg_len as f64) < fraction * graph_len as f64 {
                remove.insert(idx);
            }
        }
        self.remove_segments(&remove);
    }

    /// Port of `GFAGraph::RemoveShortChains`.
    pub fn remove_short_chains(&mut self, min_len: i32, mark_only: bool) -> i32 {
        let mut max_len = 0_i32;
        let mut remove = BTreeSet::new();
        for idx in 0..self.segments.len() {
            let chain_len = self.segments[idx].left_len
                + self.segments[idx].len() as i32
                + self.segments[idx].right_len;
            max_len = max_len.max(chain_len);
            if chain_len >= min_len {
                continue;
            }

            if mark_only {
                if !self.segments[idx].marked_for_erase {
                    self.segments[idx].marked_for_erase = true;
                    self.remove_links_to_segment(idx);
                    self.segments[idx].left_connections.clear();
                    self.segments[idx].right_connections.clear();
                }
            } else {
                remove.insert(idx);
            }
        }

        self.remove_segments(&remove);
        max_len
    }

    /// Port of `GFAGraph::MergeRedundantLinks`.
    pub fn merge_redundant_links(&mut self) {
        self.merge_forks();
        self.dedup_connections();
        self.calculate_chain_length();
    }

    fn dedup_connections(&mut self) {
        for segment in &mut self.segments {
            Self::dedup_connection_list(&mut segment.left_connections);
            Self::dedup_connection_list(&mut segment.right_connections);
        }
    }

    fn dedup_connection_list(connections: &mut Vec<usize>) {
        let mut seen = BTreeSet::new();
        connections.retain(|idx| seen.insert(*idx));
    }

    /// Port of `GFAGraph::MergeRedundantDuplicates`.
    pub fn merge_redundant_duplicates(&mut self) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            for iseg_idx in 0..self.segments.len() {
                if self.segments[iseg_idx].right_connections.len() > 1 {
                    let right_connections = self.segments[iseg_idx].right_connections.clone();
                    for (pos, &is_idx) in right_connections.iter().enumerate() {
                        if is_idx == iseg_idx || is_idx >= self.segments.len() {
                            continue;
                        }
                        let mut ilc = self.segments[is_idx].left_connections.clone();
                        ilc.sort_unstable();
                        for &js_idx in right_connections.iter().skip(pos + 1) {
                            if js_idx == iseg_idx || js_idx >= self.segments.len() {
                                continue;
                            }
                            if self.segments[is_idx].right_check
                                != self.segments[js_idx].right_check
                            {
                                continue;
                            }
                            if !self.are_copies_of_same(is_idx, js_idx) {
                                continue;
                            }
                            let mut jlc = self.segments[js_idx].left_connections.clone();
                            jlc.sort_unstable();
                            if ilc != jlc {
                                continue;
                            }

                            keep_doing = true;
                            self.segments[js_idx].marked_for_erase = true;
                            self.transfer_right_links(js_idx, is_idx);
                            self.remove_links_to_segment(js_idx);
                            self.segments[js_idx].left_connections.clear();
                        }
                    }
                }

                if self.segments[iseg_idx].left_connections.len() > 1 {
                    let left_connections = self.segments[iseg_idx].left_connections.clone();
                    for (pos, &is_idx) in left_connections.iter().enumerate() {
                        if is_idx == iseg_idx || is_idx >= self.segments.len() {
                            continue;
                        }
                        let mut irc = self.segments[is_idx].right_connections.clone();
                        irc.sort_unstable();
                        for &js_idx in left_connections.iter().skip(pos + 1) {
                            if js_idx == iseg_idx || js_idx >= self.segments.len() {
                                continue;
                            }
                            if self.segments[is_idx].left_check != self.segments[js_idx].left_check
                            {
                                continue;
                            }
                            if !self.are_copies_of_same(is_idx, js_idx) {
                                continue;
                            }
                            let mut jrc = self.segments[js_idx].right_connections.clone();
                            jrc.sort_unstable();
                            if irc != jrc {
                                continue;
                            }

                            keep_doing = true;
                            self.segments[js_idx].marked_for_erase = true;
                            self.transfer_left_links(js_idx, is_idx);
                            self.remove_links_to_segment(js_idx);
                            self.segments[js_idx].right_connections.clear();
                        }
                    }
                }
            }
        }
    }

    /// Port of `GFAGraph::MergeForks` for vector-backed GFA storage.
    pub fn merge_forks(&mut self) {
        self.merge_simple_links();

        loop {
            let mut changed = false;
            while self.merge_one_fork_pass() {
                changed = true;
            }
            self.merge_simple_links();
            if !changed {
                break;
            }
        }

        self.merge_simple_links();
    }

    fn merge_one_fork_pass(&mut self) -> bool {
        for seg_idx in 0..self.segments.len() {
            if self.remove_one_redundant_left_suffix(seg_idx)
                || self.merge_one_left_fork_overlap(seg_idx)
                || self.remove_one_redundant_right_prefix(seg_idx)
                || self.merge_one_right_fork_overlap(seg_idx)
            {
                return true;
            }
        }
        false
    }

    fn remove_one_redundant_left_suffix(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || !self.segments[seg_idx].left_fork() {
            return false;
        }
        let left_connections = self.segments[seg_idx].left_connections.clone();
        for &is_idx in &left_connections {
            if is_idx >= self.segments.len()
                || !self.segments[is_idx].left_connections.is_empty()
                || self.segments[is_idx].right_fork()
            {
                continue;
            }
            for &js_idx in &left_connections {
                if js_idx == is_idx
                    || js_idx >= self.segments.len()
                    || self.segments[js_idx].len() < self.segments[is_idx].len()
                {
                    continue;
                }
                if Self::is_suffix(&self.segments[is_idx].seq, &self.segments[js_idx].seq) {
                    self.remove_segment_in_place(is_idx);
                    return true;
                }
            }
        }
        false
    }

    fn merge_one_left_fork_overlap(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || !self.segments[seg_idx].left_fork() {
            return false;
        }
        let left_connections = self.segments[seg_idx].left_connections.clone();
        for (pos, &is_idx) in left_connections.iter().enumerate() {
            if is_idx == seg_idx || is_idx >= self.segments.len() {
                continue;
            }
            let mut irc = self.segments[is_idx].right_connections.clone();
            irc.sort_unstable();
            for &js_idx in left_connections.iter().skip(pos + 1) {
                if js_idx == seg_idx || js_idx == is_idx || js_idx >= self.segments.len() {
                    continue;
                }
                let mut jrc = self.segments[js_idx].right_connections.clone();
                jrc.sort_unstable();
                if irc != jrc {
                    continue;
                }

                let matches =
                    Self::common_suffix_len(&self.segments[is_idx].seq, &self.segments[js_idx].seq);
                if matches == 0 {
                    continue;
                }

                let ilen = self.segments[is_idx].len();
                let jlen = self.segments[js_idx].len();
                if ilen > matches {
                    let prefix_len = ilen - matches;
                    let newi = self
                        .move_left_prefix_segment(is_idx, prefix_len, self.segments[seg_idx].group)
                        .expect("left fork overlap prefix is non-empty and shorter than segment");
                    let newi_idx = self.push_segment_back(newi);
                    self.transfer_left_links(is_idx, newi_idx);
                    self.link_segments(newi_idx, is_idx);
                }

                if jlen > matches {
                    let prefix_len = jlen - matches;
                    let newj = self
                        .move_left_prefix_segment(js_idx, prefix_len, self.segments[seg_idx].group)
                        .expect("left fork overlap prefix is non-empty and shorter than segment");
                    if self.segments[js_idx].cyclical {
                        self.segments[is_idx].cyclical = true;
                    }
                    let newj_idx = self.push_segment_back(newj);
                    self.transfer_left_links(js_idx, newj_idx);
                    self.link_segments(newj_idx, is_idx);
                } else {
                    if self.segments[js_idx].cyclical {
                        self.segments[is_idx].cyclical = true;
                    }
                    self.transfer_left_links(js_idx, is_idx);
                }
                self.merge_fork_metadata(is_idx, js_idx);
                self.remove_segment_in_place(js_idx);
                return true;
            }
        }
        false
    }

    fn remove_one_redundant_right_prefix(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || !self.segments[seg_idx].right_fork() {
            return false;
        }
        let right_connections = self.segments[seg_idx].right_connections.clone();
        for &is_idx in &right_connections {
            if is_idx >= self.segments.len()
                || !self.segments[is_idx].right_connections.is_empty()
                || self.segments[is_idx].left_fork()
            {
                continue;
            }
            for &js_idx in &right_connections {
                if js_idx == is_idx
                    || js_idx >= self.segments.len()
                    || self.segments[js_idx].len() < self.segments[is_idx].len()
                {
                    continue;
                }
                if Self::is_prefix(&self.segments[is_idx].seq, &self.segments[js_idx].seq) {
                    self.remove_segment_in_place(is_idx);
                    return true;
                }
            }
        }
        false
    }

    fn merge_one_right_fork_overlap(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || !self.segments[seg_idx].right_fork() {
            return false;
        }
        let right_connections = self.segments[seg_idx].right_connections.clone();
        for (pos, &is_idx) in right_connections.iter().enumerate() {
            if is_idx == seg_idx || is_idx >= self.segments.len() {
                continue;
            }
            let mut ilc = self.segments[is_idx].left_connections.clone();
            ilc.sort_unstable();
            for &js_idx in right_connections.iter().skip(pos + 1) {
                if js_idx == seg_idx || js_idx == is_idx || js_idx >= self.segments.len() {
                    continue;
                }
                let mut jlc = self.segments[js_idx].left_connections.clone();
                jlc.sort_unstable();
                if ilc != jlc {
                    continue;
                }

                let matches =
                    Self::common_prefix_len(&self.segments[is_idx].seq, &self.segments[js_idx].seq);
                if matches == 0 {
                    continue;
                }

                let ilen = self.segments[is_idx].len();
                let jlen = self.segments[js_idx].len();
                if ilen > matches {
                    let newi = self
                        .move_right_suffix_segment(is_idx, matches, self.segments[seg_idx].group)
                        .expect("right fork overlap suffix is non-empty and shorter than segment");
                    let newi_idx = self.push_segment_back(newi);
                    self.transfer_right_links(is_idx, newi_idx);
                    self.link_segments(is_idx, newi_idx);
                }

                if jlen > matches {
                    let newj = self
                        .move_right_suffix_segment(js_idx, matches, self.segments[seg_idx].group)
                        .expect("right fork overlap suffix is non-empty and shorter than segment");
                    if self.segments[js_idx].cyclical {
                        self.segments[is_idx].cyclical = true;
                    }
                    let newj_idx = self.push_segment_back(newj);
                    self.transfer_right_links(js_idx, newj_idx);
                    self.link_segments(is_idx, newj_idx);
                } else {
                    if self.segments[js_idx].cyclical {
                        self.segments[is_idx].cyclical = true;
                    }
                    self.transfer_right_links(js_idx, is_idx);
                }
                self.merge_fork_metadata(is_idx, js_idx);
                self.remove_segment_in_place(js_idx);
                return true;
            }
        }
        false
    }

    fn merge_fork_metadata(&mut self, into_idx: usize, from_idx: usize) {
        if into_idx >= self.segments.len() || from_idx >= self.segments.len() {
            return;
        }
        let len = self.segments[into_idx]
            .forks
            .len()
            .min(self.segments[from_idx].forks.len());
        for pos in 0..len {
            self.segments[into_idx].forks[pos] |= self.segments[from_idx].forks[pos];
        }
        self.segments[into_idx].ensure_kmer_evidence_len();
        self.segments[from_idx].ensure_kmer_evidence_len();
        let kmer_len = self.segments[into_idx]
            .left_kmers
            .len()
            .min(self.segments[from_idx].left_kmers.len());
        for pos in 0..kmer_len {
            let mut left_from = std::mem::take(&mut self.segments[from_idx].left_kmers[pos]);
            let mut right_from = std::mem::take(&mut self.segments[from_idx].right_kmers[pos]);
            Self::merge_kmer_lists_from(
                &mut self.segments[into_idx].left_kmers[pos],
                &mut left_from,
            );
            Self::merge_kmer_lists_from(
                &mut self.segments[into_idx].right_kmers[pos],
                &mut right_from,
            );
        }
        self.segments[into_idx].kmer_count = self.segments[into_idx]
            .kmer_count
            .max(self.segments[from_idx].kmer_count);
        self.segments[into_idx].left_kmer_count = self.segments[into_idx]
            .left_kmer_count
            .max(self.segments[from_idx].left_kmer_count);
        self.segments[into_idx].right_kmer_count = self.segments[into_idx]
            .right_kmer_count
            .max(self.segments[from_idx].right_kmer_count);
    }

    fn common_suffix_len(left: &[char], right: &[char]) -> usize {
        left.iter()
            .rev()
            .zip(right.iter().rev())
            .take_while(|(l, r)| l == r)
            .count()
    }

    fn common_prefix_len(left: &[char], right: &[char]) -> usize {
        left.iter()
            .zip(right.iter())
            .take_while(|(l, r)| l == r)
            .count()
    }

    fn is_suffix(short: &[char], long: &[char]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .rev()
                .zip(long.iter().rev())
                .all(|(left, right)| left == right)
    }

    fn is_prefix(short: &[char], long: &[char]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .zip(long.iter())
                .all(|(left, right)| left == right)
    }

    /// Port of `GFAGraph::SnpsToAmbig` for vector-backed GFA storage.
    pub fn snps_to_ambig(&mut self) {
        while self.snps_to_ambig_one_premerge_pass() {}
        self.merge_forks();
        while self.collapse_one_single_base_snp_bubble() {}
    }

    fn snps_to_ambig_one_premerge_pass(&mut self) -> bool {
        for seg_idx in 0..self.segments.len() {
            if self.snps_to_ambig_one_left_branch(seg_idx)
                || self.snps_to_ambig_one_right_branch(seg_idx)
            {
                return true;
            }
        }
        false
    }

    fn snps_to_ambig_one_left_branch(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || self.segments[seg_idx].left_connections.len() != 2 {
            return false;
        }
        let left_connections = self.segments[seg_idx].left_connections.clone();
        for &is_idx in &left_connections {
            if is_idx >= self.segments.len()
                || !self.segments[is_idx].left_connections.is_empty()
                || !self.segments[is_idx].right_single()
            {
                return false;
            }
            for &js_idx in &left_connections {
                if js_idx == is_idx
                    || js_idx >= self.segments.len()
                    || self.segments[js_idx].len() < self.segments[is_idx].len()
                {
                    continue;
                }
                if self.segments[js_idx].len() == 1
                    || self.segments[is_idx].len() == 1
                    || Self::suffix_after_last_matches(
                        &self.segments[is_idx].seq,
                        &self.segments[js_idx].seq,
                    )
                {
                    let merged = Self::ambiguous_pair(
                        *self.segments[is_idx].seq.last().unwrap(),
                        *self.segments[js_idx].seq.last().unwrap(),
                    );
                    let jlast = self.segments[js_idx].len() - 1;
                    self.segments[js_idx].seq[jlast] = merged;
                    self.segments[js_idx].kmer_count = self.segments[js_idx]
                        .kmer_count
                        .max(self.segments[is_idx].kmer_count);
                    self.merge_fork_metadata(js_idx, is_idx);
                    self.remove_segment_in_place(is_idx);
                    return true;
                }
            }
        }
        false
    }

    fn snps_to_ambig_one_right_branch(&mut self, seg_idx: usize) -> bool {
        if seg_idx >= self.segments.len() || self.segments[seg_idx].right_connections.len() != 2 {
            return false;
        }
        let right_connections = self.segments[seg_idx].right_connections.clone();
        for &is_idx in &right_connections {
            if is_idx >= self.segments.len()
                || !self.segments[is_idx].right_connections.is_empty()
                || !self.segments[is_idx].left_single()
            {
                return false;
            }
            for &js_idx in &right_connections {
                if js_idx == is_idx
                    || js_idx >= self.segments.len()
                    || self.segments[js_idx].len() < self.segments[is_idx].len()
                {
                    continue;
                }
                if self.segments[js_idx].len() == 1
                    || self.segments[is_idx].len() == 1
                    || Self::prefix_after_first_matches(
                        &self.segments[is_idx].seq,
                        &self.segments[js_idx].seq,
                    )
                {
                    self.segments[js_idx].seq[0] = Self::ambiguous_pair(
                        self.segments[is_idx].seq[0],
                        self.segments[js_idx].seq[0],
                    );
                    self.segments[js_idx].kmer_count = self.segments[js_idx]
                        .kmer_count
                        .max(self.segments[is_idx].kmer_count);
                    self.merge_fork_metadata(js_idx, is_idx);
                    self.remove_segment_in_place(is_idx);
                    return true;
                }
            }
        }
        false
    }

    fn collapse_one_single_base_snp_bubble(&mut self) -> bool {
        for seg_idx in 0..self.segments.len() {
            let Some(inext_idx) = self
                .segments
                .get(seg_idx)
                .and_then(|segment| segment.right_connections.first().copied())
                .and_then(|first_right| {
                    self.segments
                        .get(first_right)
                        .and_then(|segment| segment.right_connections.first().copied())
                })
            else {
                continue;
            };
            if inext_idx >= self.segments.len() || inext_idx == seg_idx {
                continue;
            }
            let right_connection_count = self.segments[seg_idx].right_connections.len();
            if right_connection_count == 0
                || right_connection_count != self.segments[inext_idx].left_connections.len()
            {
                continue;
            }
            let mut ambig = Vec::new();
            let mut kcount = 0_usize;
            let mut is_snp = true;
            let mut ambiguous_left_kmers = Vec::new();
            let mut ambiguous_right_kmers = Vec::new();
            for right_pos in 0..right_connection_count {
                let rc_idx = self.segments[seg_idx].right_connections[right_pos];
                if rc_idx >= self.segments.len()
                    || !self.segments[rc_idx].left_single()
                    || !self.segments[rc_idx].right_single()
                    || self.segments[rc_idx].len() != 1
                    || self.segments[rc_idx].right_connections[0] != inext_idx
                {
                    is_snp = false;
                    break;
                }
                ambig.push(self.segments[rc_idx].seq[0]);
                self.segments[rc_idx].ensure_kmer_evidence_len();
                Self::merge_kmer_lists(
                    &mut ambiguous_left_kmers,
                    &self.segments[rc_idx].left_kmers[0],
                );
                Self::merge_kmer_lists(
                    &mut ambiguous_right_kmers,
                    &self.segments[rc_idx].right_kmers[0],
                );
                kcount = kcount.max(self.segments[rc_idx].kmer_count);
            }
            if !is_snp {
                continue;
            }

            let ambiguous = Self::ambiguous_chars(ambig);
            let right_connections = std::mem::take(&mut self.segments[seg_idx].right_connections);
            self.segments[inext_idx].ensure_kmer_evidence_len();
            let inext_seq = std::mem::take(&mut self.segments[inext_idx].seq);
            let inext_forks = std::mem::take(&mut self.segments[inext_idx].forks);
            let inext_left_kmers = std::mem::take(&mut self.segments[inext_idx].left_kmers);
            let inext_right_kmers = std::mem::take(&mut self.segments[inext_idx].right_kmers);
            let inext_right_connections =
                std::mem::take(&mut self.segments[inext_idx].right_connections);
            let inext_kmer_count = self.segments[inext_idx].kmer_count;
            let inext_right_kmer_count = self.segments[inext_idx].right_kmer_count;
            let inext_right_len = self.segments[inext_idx].right_len;

            self.segments[seg_idx].ensure_kmer_evidence_len();
            self.segments[seg_idx].seq.push(ambiguous);
            self.segments[seg_idx].forks.push(GFA_NO_FORK);
            self.segments[seg_idx].left_kmers.push(ambiguous_left_kmers);
            self.segments[seg_idx]
                .right_kmers
                .push(ambiguous_right_kmers);
            self.segments[seg_idx].seq.extend(inext_seq);
            self.segments[seg_idx].forks.extend(inext_forks);
            self.segments[seg_idx].left_kmers.extend(inext_left_kmers);
            self.segments[seg_idx].right_kmers.extend(inext_right_kmers);
            self.segments[seg_idx].kmer_count += kcount + inext_kmer_count;
            self.segments[seg_idx].right_kmer_count = inext_right_kmer_count;
            self.segments[seg_idx].right_len = inext_right_len;
            for &right_idx in &inext_right_connections {
                if right_idx < self.segments.len() {
                    for link in &mut self.segments[right_idx].left_connections {
                        if *link == inext_idx {
                            *link = seg_idx;
                        }
                    }
                }
            }
            self.segments[seg_idx].right_connections = inext_right_connections;
            let mut remove = BTreeSet::new();
            remove.insert(inext_idx);
            for rc_idx in right_connections {
                remove.insert(rc_idx);
            }
            self.remove_segments(&remove);
            return true;
        }
        false
    }

    fn ambiguous_pair(left: char, right: char) -> char {
        Self::ambiguous_chars([left, right])
    }

    fn ambiguous_chars(chars: impl IntoIterator<Item = char>) -> char {
        let mut chars: Vec<char> = chars.into_iter().collect();
        chars.sort_unstable();
        chars.dedup();
        let key: String = chars.iter().collect();
        to_ambiguous_iupac(&key)
    }

    fn suffix_after_last_matches(short: &[char], long: &[char]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .rev()
                .skip(1)
                .zip(long.iter().rev().skip(1))
                .all(|(left, right)| left == right)
    }

    fn prefix_after_first_matches(short: &[char], long: &[char]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .skip(1)
                .zip(long.iter().skip(1))
                .all(|(left, right)| left == right)
    }

    /// Port of `GFAGraph::RemoveSinglReadSnps`.
    pub fn remove_singl_read_snps<G: DBGraph>(&mut self, dbg_graph: &G) -> i32 {
        let kmer_len = dbg_graph.kmer_len() as i32;
        let expand = 150_i32;
        let mut removed = 0_i32;
        let mut segments_to_erase = BTreeSet::new();

        for seg_idx in 0..self.segments.len() {
            if segments_to_erase.contains(&seg_idx) || seg_idx >= self.segments.len() {
                continue;
            }
            let seg_len = self.segments[seg_idx].len() as i32;
            if seg_len < kmer_len - 1 || !self.segments[seg_idx].right_fork() {
                continue;
            }

            let mut paths = self.expand(
                seg_idx,
                seg_len - 1,
                kmer_len - 2,
                expand - kmer_len + 1,
                usize::MAX,
                false,
            );
            if paths.is_empty() {
                continue;
            }
            let path_num = paths.len() as i32;
            let mut segments_path_count: BTreeMap<usize, i32> = BTreeMap::new();
            for path in &paths {
                for &segment in &path.segments {
                    if segment != seg_idx
                        && self
                            .segments
                            .get(segment)
                            .map(|segment| segment.len() as i32 >= kmer_len - 1)
                            .unwrap_or(false)
                    {
                        *segments_path_count.entry(segment).or_insert(0) += 1;
                    }
                }
            }
            let Some(inext_idx) = paths[0].segments.iter().copied().find(|&segment| {
                segment != seg_idx && segments_path_count.get(&segment) == Some(&path_num)
            }) else {
                continue;
            };

            let mut all_segments = BTreeSet::new();
            for path in &mut paths {
                if path.segments.last().copied() == Some(inext_idx) && path.right < kmer_len - 2 {
                    path.len += kmer_len - 2 - path.right;
                    path.right = kmer_len - 1;
                } else {
                    let mut len = 2 * (kmer_len - 1);
                    for &segment in path.segments.iter().skip(1) {
                        if segment == inext_idx {
                            break;
                        }
                        len += self
                            .segments
                            .get(segment)
                            .map(|segment| segment.len() as i32)
                            .unwrap_or(0);
                    }
                    path.clip_right(self, path.length() - len);
                }
                all_segments.extend(path.segments.iter().copied());
            }

            let mut goes_outside = false;
            for path in &paths {
                for &segment in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    let Some(gfa_segment) = self.segments.get(segment) else {
                        continue;
                    };
                    if gfa_segment
                        .left_connections
                        .iter()
                        .any(|left| !all_segments.contains(left))
                    {
                        goes_outside = true;
                        break;
                    }
                }
                if goes_outside {
                    break;
                }
            }
            if goes_outside {
                continue;
            }

            let mut segments_to_keep = BTreeSet::new();
            let mut paths_to_erase = Vec::new();
            for path in &paths {
                if self.path_has_low_coverage_kmer(dbg_graph, path, kmer_len as usize) {
                    paths_to_erase.push(path);
                } else {
                    segments_to_keep.extend(path.segments.iter().copied());
                }
            }

            if segments_to_keep.is_empty() || paths_to_erase.is_empty() {
                continue;
            }

            for path in paths_to_erase {
                for &segment in &path.segments {
                    if !segments_to_keep.contains(&segment) {
                        segments_to_erase.insert(segment);
                    }
                }
                if path.segments.len() == 2 {
                    removed += 1;
                    self.unlink_segments(seg_idx, inext_idx);
                }
            }
        }

        removed += segments_to_erase.len() as i32;
        self.remove_segments(&segments_to_erase);
        if removed > 0 {
            self.merge_forks();
        }
        removed
    }

    fn path_has_low_coverage_kmer<G: DBGraph>(
        &self,
        dbg_graph: &G,
        path: &GfaPath,
        kmer_len: usize,
    ) -> bool {
        let sequence = path.sequence(self);
        let chars: Vec<char> = sequence.chars().collect();
        if chars.len() < kmer_len {
            return true;
        }
        chars.windows(kmer_len).any(|window| {
            let kmer_string: String = window.iter().collect();
            let node = dbg_graph.get_node(&Kmer::from_kmer_str(&kmer_string));
            dbg_graph.abundance(&node) < 2
        })
    }

    /// Port of `GFAGraph::RemoveHomopolymerIndels`.
    pub fn remove_homopolymer_indels<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        threshold: f64,
        min_poly_len: i32,
    ) -> i32 {
        let kmer_len = dbg_graph.kmer_len() as i32;
        let mut removed = 0_i32;
        let mut segments_to_erase = BTreeSet::new();

        for seg_idx in 0..self.segments.len() {
            if seg_idx >= self.segments.len() {
                continue;
            }
            if self.segments[seg_idx].left_fork() {
                removed += self.remove_homopolymer_indels_left(
                    dbg_graph,
                    seg_idx,
                    kmer_len,
                    threshold,
                    min_poly_len,
                    &mut segments_to_erase,
                );
            }

            if seg_idx >= self.segments.len() {
                continue;
            }
            if self.segments[seg_idx].right_fork() {
                removed += self.remove_homopolymer_indels_right(
                    dbg_graph,
                    seg_idx,
                    kmer_len,
                    threshold,
                    min_poly_len,
                    &mut segments_to_erase,
                );
            }
        }

        self.remove_segments(&segments_to_erase);
        if removed > 0 {
            self.merge_forks();
        }
        removed
    }

    fn remove_homopolymer_indels_left<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        seg_idx: usize,
        kmer_len: i32,
        threshold: f64,
        min_poly_len: i32,
        segments_to_erase: &mut BTreeSet<usize>,
    ) -> i32 {
        let paths = self.expand(seg_idx, 0, kmer_len - 1, 0, usize::MAX, false);
        let Some(inext_idx) = paths
            .first()
            .and_then(|path| path.segments.first())
            .copied()
        else {
            return 0;
        };
        let mut max_insert = 0_i32;
        let mut min_insert = i32::MAX;
        for path in &paths {
            if path.length() != kmer_len || path.segments.first().copied() != Some(inext_idx) {
                return 0;
            }
            let first_chunk = self
                .segments
                .get(inext_idx)
                .map(|segment| segment.len() as i32 - path.left)
                .unwrap_or(0);
            let insert = kmer_len - first_chunk - 1;
            max_insert = max_insert.max(insert);
            min_insert = min_insert.min(insert);
        }
        if min_insert >= max_insert || inext_idx >= self.segments.len() {
            return 0;
        }

        let Some(&c) = self.segments[inext_idx].seq.last() else {
            return 0;
        };
        let poly_len = self.left_homopolymer_len(paths.clone(), c, kmer_len);
        if poly_len < max_insert.max(min_poly_len) || poly_len >= kmer_len - 1 {
            return 0;
        }
        self.remove_low_abundance_indel_paths(
            dbg_graph,
            paths,
            threshold,
            true,
            inext_idx,
            seg_idx,
            segments_to_erase,
        )
    }

    fn remove_homopolymer_indels_right<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        seg_idx: usize,
        kmer_len: i32,
        threshold: f64,
        min_poly_len: i32,
        segments_to_erase: &mut BTreeSet<usize>,
    ) -> i32 {
        let seg_len = self.segments[seg_idx].len() as i32;
        let paths = self.expand(seg_idx, seg_len - 1, 0, kmer_len - 1, usize::MAX, false);
        let Some(inext_idx) = paths.first().and_then(|path| path.segments.last()).copied() else {
            return 0;
        };
        let mut max_insert = 0_i32;
        let mut min_insert = i32::MAX;
        for path in &paths {
            if path.length() != kmer_len || path.segments.last().copied() != Some(inext_idx) {
                return 0;
            }
            let last_chunk = path.right + 1;
            let insert = kmer_len - last_chunk - 1;
            max_insert = max_insert.max(insert);
            min_insert = min_insert.min(insert);
        }
        if min_insert >= max_insert || inext_idx >= self.segments.len() {
            return 0;
        }

        let Some(&c) = self.segments[inext_idx].seq.first() else {
            return 0;
        };
        let poly_len = self.right_homopolymer_len(paths.clone(), c, kmer_len);
        if poly_len < max_insert.max(min_poly_len) || poly_len >= kmer_len - 1 {
            return 0;
        }
        self.remove_low_abundance_indel_paths(
            dbg_graph,
            paths,
            threshold,
            false,
            seg_idx,
            inext_idx,
            segments_to_erase,
        )
    }

    fn left_homopolymer_len(&self, mut paths: Vec<GfaPath>, c: char, kmer_len: i32) -> i32 {
        let mut poly_len = 0_i32;
        while poly_len < kmer_len - 1 {
            let mut all_same = true;
            for path in &mut paths {
                let Some(pos) = path.step_left(self) else {
                    all_same = false;
                    break;
                };
                if self.segments[pos.segment].seq[pos.pos as usize] != c {
                    all_same = false;
                    break;
                }
            }
            if all_same {
                poly_len += 1;
            } else {
                break;
            }
        }
        poly_len
    }

    fn right_homopolymer_len(&self, mut paths: Vec<GfaPath>, c: char, kmer_len: i32) -> i32 {
        let mut poly_len = 0_i32;
        while poly_len < kmer_len - 1 {
            let mut all_same = true;
            for path in &mut paths {
                let Some(pos) = path.step_right(self) else {
                    all_same = false;
                    break;
                };
                if self.segments[pos.segment].seq[pos.pos as usize] != c {
                    all_same = false;
                    break;
                }
            }
            if all_same {
                poly_len += 1;
            } else {
                break;
            }
        }
        poly_len
    }

    fn remove_low_abundance_indel_paths<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        paths: Vec<GfaPath>,
        threshold: f64,
        _left_side: bool,
        unlink_left: usize,
        unlink_right: usize,
        segments_to_erase: &mut BTreeSet<usize>,
    ) -> i32 {
        let mut count_path: Vec<(i32, GfaPath)> = paths
            .into_iter()
            .map(|path| {
                let sequence = path.sequence(self);
                let node = dbg_graph.get_node(&Kmer::from_kmer_str(&sequence));
                (dbg_graph.abundance(&node), path)
            })
            .collect();
        count_path.sort_by_key(|(count, _)| *count);
        let Some((lowest, _)) = count_path.first() else {
            return 0;
        };
        let Some((highest, _)) = count_path.last() else {
            return 0;
        };
        let highest = *highest;
        if (*lowest as f64) >= threshold * (highest as f64) {
            return 0;
        }

        let mut removed = 0_i32;
        for (count, path) in count_path {
            if (count as f64) < threshold * (highest as f64) {
                removed += 1;
                for &segment in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    segments_to_erase.insert(segment);
                }
                if path.segments.len() == 2 {
                    self.unlink_segments(unlink_left, unlink_right);
                }
            } else {
                for &segment in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    segments_to_erase.remove(&segment);
                }
            }
        }
        removed
    }

    fn are_copies_of_same(&self, left_idx: usize, right_idx: usize) -> bool {
        if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
            return false;
        }
        match (
            self.segments[left_idx].copy_of,
            self.segments[right_idx].copy_of,
        ) {
            (Some(left_copy), Some(right_copy)) if left_copy == right_copy => true,
            (Some(copy), _) if copy == right_idx => true,
            (_, Some(copy)) if copy == left_idx => true,
            _ => false,
        }
    }

    /// Port of `GFAGraph::MergeSimpleLinks` for stable-index GFA storage.
    pub fn merge_simple_links(&mut self) {
        loop {
            let mut merged = false;
            for idx in 0..self.segments.len() {
                if self.segments[idx].left_connections.len() == 1 {
                    let left_idx = self.segments[idx].left_connections[0];
                    if left_idx != idx
                        && left_idx < self.segments.len()
                        && self.segments[left_idx].right_connections.len() == 1
                        && self.segments[left_idx].right_connections[0] == idx
                    {
                        self.segments[idx].ensure_kmer_evidence_len();
                        self.segments[left_idx].ensure_kmer_evidence_len();
                        let right_links = std::mem::take(&mut self.segments[idx].right_connections);
                        let appended = std::mem::take(&mut self.segments[idx].seq);
                        let appended_forks = std::mem::take(&mut self.segments[idx].forks);
                        let appended_left_kmers =
                            std::mem::take(&mut self.segments[idx].left_kmers);
                        let appended_right_kmers =
                            std::mem::take(&mut self.segments[idx].right_kmers);
                        self.segments[left_idx].seq.extend(appended);
                        self.segments[left_idx].forks.extend(appended_forks);
                        self.segments[left_idx]
                            .left_kmers
                            .extend(appended_left_kmers);
                        self.segments[left_idx]
                            .right_kmers
                            .extend(appended_right_kmers);
                        for &right in &right_links {
                            if let Some(segment) = self.segments.get_mut(right) {
                                for link in &mut segment.left_connections {
                                    if *link == idx {
                                        *link = left_idx;
                                    }
                                }
                            }
                        }
                        self.segments[left_idx].right_connections = right_links;
                        let mut remove = BTreeSet::new();
                        remove.insert(idx);
                        self.remove_segments(&remove);
                        merged = true;
                        break;
                    }
                }

                if self.segments[idx].right_connections.len() == 1 {
                    let right_idx = self.segments[idx].right_connections[0];
                    if right_idx != idx
                        && right_idx < self.segments.len()
                        && self.segments[right_idx].left_connections.len() == 1
                        && self.segments[right_idx].left_connections[0] == idx
                    {
                        self.segments[idx].ensure_kmer_evidence_len();
                        self.segments[right_idx].ensure_kmer_evidence_len();
                        let left_links = std::mem::take(&mut self.segments[idx].left_connections);
                        let mut prepended = std::mem::take(&mut self.segments[idx].seq);
                        prepended.extend(std::mem::take(&mut self.segments[right_idx].seq));
                        let mut prepended_forks = std::mem::take(&mut self.segments[idx].forks);
                        prepended_forks.extend(std::mem::take(&mut self.segments[right_idx].forks));
                        let mut prepended_left_kmers =
                            std::mem::take(&mut self.segments[idx].left_kmers);
                        prepended_left_kmers
                            .extend(std::mem::take(&mut self.segments[right_idx].left_kmers));
                        let mut prepended_right_kmers =
                            std::mem::take(&mut self.segments[idx].right_kmers);
                        prepended_right_kmers
                            .extend(std::mem::take(&mut self.segments[right_idx].right_kmers));
                        self.segments[right_idx].seq = prepended;
                        self.segments[right_idx].forks = prepended_forks;
                        self.segments[right_idx].left_kmers = prepended_left_kmers;
                        self.segments[right_idx].right_kmers = prepended_right_kmers;
                        self.segments[right_idx].frame = self.segments[idx].frame;
                        for &left in &left_links {
                            if let Some(segment) = self.segments.get_mut(left) {
                                for link in &mut segment.right_connections {
                                    if *link == idx {
                                        *link = right_idx;
                                    }
                                }
                            }
                        }
                        self.segments[right_idx].left_connections = left_links;
                        let mut remove = BTreeSet::new();
                        remove.insert(idx);
                        self.remove_segments(&remove);
                        merged = true;
                        break;
                    }
                }
            }
            if !merged {
                break;
            }
        }
    }

    /// Port of `GFAGraph::ClipToCodons` for terminal codon-boundary clipping.
    pub fn clip_to_codons(&mut self) -> Result<(), String> {
        loop {
            let mut remove = BTreeSet::new();
            for idx in 0..self.segments.len() {
                if self.segments[idx].frame < 0 {
                    return Err("Unknown frame".to_string());
                }

                if self.segments[idx].left_connections.is_empty() && self.segments[idx].frame > 0 {
                    let lclip = (3 - self.segments[idx].frame) as usize;
                    if self.segments[idx].len() > lclip {
                        self.segments[idx].seq.drain(0..lclip);
                        self.segments[idx].forks.drain(0..lclip);
                        self.segments[idx].frame = 0;
                    } else {
                        remove.insert(idx);
                        continue;
                    }
                }

                let right_remainder =
                    (self.segments[idx].frame as usize + self.segments[idx].len()) % 3;
                if self.segments[idx].right_connections.is_empty() && right_remainder > 0 {
                    if self.segments[idx].len() > right_remainder {
                        let new_len = self.segments[idx].len() - right_remainder;
                        self.segments[idx].seq.truncate(new_len);
                        self.segments[idx].forks.truncate(new_len);
                    } else {
                        remove.insert(idx);
                    }
                }
            }

            if remove.is_empty() {
                break;
            }
            self.remove_segments(&remove);
        }
        self.merge_redundant_links();
        Ok(())
    }

    /// Port of `GFAGraph::TranslateToAA`.
    pub fn translate_to_aa<G: DBGraph>(&mut self, genetic_code: &GeneticCode, dbg_graph: &G) {
        if self.is_aa {
            return;
        }

        let mut remove = BTreeSet::new();
        let initial_len = self.segments.len();
        let mut idx = 0;
        let mut original_remaining = initial_len;
        while original_remaining > 0 {
            if idx >= self.segments.len() || remove.contains(&idx) {
                original_remaining -= 1;
                idx += 1;
                continue;
            }
            let seg_len = self.segments[idx].len();
            let frame = self.segments[idx].frame;
            self.segments[idx].frame = -1;

            let reset_frame = self.segments[idx].frame;
            if self.segments[idx].left_fork() && reset_frame > 0 {
                let shift = (3 - reset_frame) as usize;
                if seg_len > shift || self.segments[idx].right_connections.is_empty() {
                    let delta_len = shift.min(seg_len);
                    let delta_seq = self.segments[idx].seq[..delta_len].to_vec();
                    let left_connections = self.segments[idx].left_connections.clone();
                    let mut front_insertions = 0;
                    for left_idx in left_connections {
                        let mut left_idx = left_idx + front_insertions;
                        if left_idx >= self.segments.len() {
                            continue;
                        }
                        let mut new_segment = GfaSegment::new(delta_seq.clone());
                        new_segment.group = self.segments[idx].group;
                        let new_idx = self.push_segment_front_tracking(
                            new_segment,
                            &mut remove,
                            &mut [&mut idx, &mut left_idx],
                        );
                        front_insertions += 1;
                        self.unlink_segments(left_idx, idx);
                        self.link_segments(left_idx, new_idx);
                        self.link_segments(new_idx, idx);
                    }
                } else {
                    let left_connections = self.segments[idx].left_connections.clone();
                    let right_connections = self.segments[idx].right_connections.clone();
                    let mut front_insertions = 0;
                    for left_idx in left_connections {
                        for right_idx in right_connections.iter().copied() {
                            let mut left_idx = left_idx + front_insertions;
                            let mut right_idx = right_idx + front_insertions;
                            if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
                                continue;
                            }
                            let mut new_segment = self.segments[idx].clone();
                            new_segment.left_connections.clear();
                            new_segment.right_connections.clear();
                            let new_idx = self.push_segment_front_tracking(
                                new_segment,
                                &mut remove,
                                &mut [&mut idx, &mut left_idx, &mut right_idx],
                            );
                            front_insertions += 1;
                            self.link_segments(left_idx, new_idx);
                            self.link_segments(new_idx, right_idx);
                        }
                    }
                }

                if seg_len > shift {
                    self.segments[idx].seq.drain(0..shift);
                    self.segments[idx].forks.drain(0..shift);
                    self.segments[idx].left_kmers.drain(0..shift);
                    self.segments[idx].right_kmers.drain(0..shift);
                } else {
                    remove.insert(idx);
                    original_remaining -= 1;
                    idx += 1;
                    continue;
                }
            }

            let seg_len = self.segments[idx].len();
            let right_shift = ((frame.max(0) as usize) + seg_len) % 3;
            if self.segments[idx].right_fork() && right_shift > 0 {
                if seg_len > right_shift || self.segments[idx].left_connections.is_empty() {
                    let delta_seq = self.segments[idx].seq[seg_len - right_shift..].to_vec();
                    let right_connections = self.segments[idx].right_connections.clone();
                    let mut front_insertions = 0;
                    for right_idx in right_connections {
                        let mut right_idx = right_idx + front_insertions;
                        if right_idx >= self.segments.len() {
                            continue;
                        }
                        let mut new_segment = GfaSegment::new(delta_seq.clone());
                        new_segment.group = self.segments[idx].group;
                        let new_idx = self.push_segment_front_tracking(
                            new_segment,
                            &mut remove,
                            &mut [&mut idx, &mut right_idx],
                        );
                        front_insertions += 1;
                        self.unlink_segments(idx, right_idx);
                        self.link_segments(new_idx, right_idx);
                        self.link_segments(idx, new_idx);
                    }
                } else {
                    let left_connections = self.segments[idx].left_connections.clone();
                    let right_connections = self.segments[idx].right_connections.clone();
                    let mut front_insertions = 0;
                    for left_idx in left_connections {
                        for right_idx in right_connections.iter().copied() {
                            let mut left_idx = left_idx + front_insertions;
                            let mut right_idx = right_idx + front_insertions;
                            if left_idx >= self.segments.len() || right_idx >= self.segments.len() {
                                continue;
                            }
                            let mut new_segment = self.segments[idx].clone();
                            new_segment.left_connections.clear();
                            new_segment.right_connections.clear();
                            let new_idx = self.push_segment_front_tracking(
                                new_segment,
                                &mut remove,
                                &mut [&mut idx, &mut left_idx, &mut right_idx],
                            );
                            front_insertions += 1;
                            self.link_segments(left_idx, new_idx);
                            self.link_segments(new_idx, right_idx);
                        }
                    }
                }

                if seg_len > right_shift {
                    self.segments[idx].seq.truncate(seg_len - right_shift);
                    self.segments[idx].forks.truncate(seg_len - right_shift);
                    self.segments[idx]
                        .left_kmers
                        .truncate(seg_len - right_shift);
                    self.segments[idx]
                        .right_kmers
                        .truncate(seg_len - right_shift);
                } else {
                    remove.insert(idx);
                }
            }
            original_remaining -= 1;
            idx += 1;
        }
        self.remove_segments(&remove);
        self.merge_simple_links();
        self.generate_kmers(dbg_graph);

        for segment in &mut self.segments {
            let nuc_seq: String = segment.seq.iter().collect();
            let prot_seq: Vec<char> = genetic_code.translate(&nuc_seq, false).chars().collect();
            let mut left_kmers = vec![Vec::new(); prot_seq.len()];
            let mut right_kmers = vec![Vec::new(); prot_seq.len()];
            for p in 0..prot_seq.len() {
                for frame in 0..3 {
                    let nucp = 3 * p + frame;
                    if nucp >= segment.left_kmers.len() || nucp >= segment.right_kmers.len() {
                        continue;
                    }
                    Self::prepend_kmer_list_from(&mut left_kmers[p], &mut segment.left_kmers[nucp]);
                    Self::prepend_kmer_list_from(
                        &mut right_kmers[p],
                        &mut segment.right_kmers[nucp],
                    );
                }
            }
            segment.seq = prot_seq;
            segment.forks = vec![GFA_NO_FORK; segment.seq.len()];
            segment.left_kmers = left_kmers;
            segment.right_kmers = right_kmers;
        }
        self.kmer_len /= 3;
        self.is_aa = true;
        self.merge_redundant_links();
        self.calculate_segment_coverage(dbg_graph);
        self.calculate_coverage_and_enumerate_segments();
    }

    /// Port of `GFAGraph::SplitGroups` for vector-backed segments.
    pub fn split_groups(&self) -> Vec<GfaGraph> {
        self.clone().split_groups_into()
    }

    /// Consuming variant of `split_groups`, closer to C++ `SplitGroups()`
    /// which destroys the source graph and splices segment list nodes into the
    /// destination collection.
    pub fn split_groups_into(self) -> Vec<GfaGraph> {
        let GfaGraph {
            segments,
            target,
            k_signature,
            kmer_len,
            score,
            id,
            sentinel,
            size,
            is_aa,
            max_num,
        } = self;

        let mut groups: HashMap<i32, Vec<(usize, GfaSegment)>> = HashMap::new();
        let mut group_order = Vec::new();
        for (idx, segment) in segments.into_iter().enumerate() {
            if !groups.contains_key(&segment.group) {
                group_order.push(segment.group);
            }
            groups
                .entry(segment.group)
                .or_default()
                .push((idx, segment));
        }

        let mut result = Vec::new();
        let mut target = Some(target);
        let mut k_signature = Some(k_signature);
        for (group_position, group) in group_order.iter().rev().enumerate() {
            let Some(entries) = groups.remove(group) else {
                continue;
            };
            let index_map: BTreeMap<usize, usize> = entries
                .iter()
                .enumerate()
                .map(|(new_idx, (old_idx, _))| (*old_idx, new_idx))
                .collect();
            let is_last_group = group_position + 1 == group_order.len();
            let graph_target = if is_last_group {
                target.take().unwrap_or_default()
            } else {
                target.as_ref().cloned().unwrap_or_default()
            };
            let graph_k_signature = if is_last_group {
                k_signature.take().unwrap_or_default()
            } else {
                k_signature.as_ref().cloned().unwrap_or_default()
            };
            let segments = entries
                .into_iter()
                .map(|(_, mut segment)| {
                    segment.left_connections = segment
                        .left_connections
                        .into_iter()
                        .filter_map(|idx| index_map.get(&idx).copied())
                        .collect();
                    segment.right_connections = segment
                        .right_connections
                        .into_iter()
                        .filter_map(|idx| index_map.get(&idx).copied())
                        .collect();
                    segment
                })
                .collect::<Vec<_>>();
            let graph_size = segments.len();
            let mut graph = GfaGraph {
                segments,
                target: graph_target,
                k_signature: graph_k_signature,
                kmer_len,
                score,
                id,
                sentinel,
                size,
                is_aa,
                max_num,
            };
            graph.size = graph_size;
            result.push(graph);
        }

        result
    }

    /// Port of `GFAGraph::ScoreGraph` over the best left-end path available in
    /// the simplified graph.
    pub fn score_graph(&mut self, target_words: &HashSet<u32>, word_size: usize) {
        self.score = 0;
        if word_size == 0 || self.segments.is_empty() {
            return;
        }
        let Some(best_idx) = self
            .segments
            .iter()
            .enumerate()
            .filter(|(_, segment)| segment.left_connections.is_empty())
            .max_by_key(|(_, segment)| segment.kmer_count + segment.right_kmer_count)
            .map(|(idx, _)| idx)
        else {
            return;
        };
        let consensus: String = self.segments[best_idx].sequence_string();
        if consensus.len() < word_size {
            return;
        }
        for p in 0..=consensus.len() - word_size {
            let seed = &consensus[p..p + word_size];
            if seed.chars().any(|c| !matches!(c, 'A' | 'C' | 'G' | 'T')) {
                continue;
            }
            let word = seed.chars().fold(0_u32, |word, c| {
                (word << 2)
                    + match c {
                        'A' => 0,
                        'C' => 1,
                        'T' => 2,
                        'G' => 3,
                        _ => 0,
                    }
            });
            self.score += usize::from(target_words.contains(&word));
        }
    }

    /// Port of `GFAGraph::NumberOfVariants`.
    pub fn number_of_variants(&self) -> VarNum {
        let mut total = VarNum::zero();
        let mut counts: BTreeMap<usize, VarNum> = BTreeMap::new();
        for (idx, segment) in self.segments.iter().enumerate() {
            if segment.left_connections.is_empty() {
                counts.insert(idx, VarNum::new(1));
            }
        }

        while !counts.is_empty() {
            let mut new_counts: BTreeMap<usize, VarNum> = BTreeMap::new();
            for (idx, count) in counts {
                let Some(segment) = self.segments.get(idx) else {
                    continue;
                };
                for &right in &segment.right_connections {
                    new_counts
                        .entry(right)
                        .or_insert_with(VarNum::zero)
                        .add_assign(&count);
                }
                if segment.right_connections.is_empty() {
                    total.add_assign(&count);
                }
            }
            counts = new_counts;
        }

        total
    }

    /// Port of `GFAGraph::LeftBranchSegments`.
    pub fn left_branch_segments(&self, start_idx: usize) -> BTreeSet<usize> {
        if start_idx >= self.segments.len() {
            return BTreeSet::new();
        }

        let mut branch = BTreeSet::from([start_idx]);
        let mut inlets = BTreeSet::new();
        let mut stack = vec![start_idx];
        while let Some(idx) = stack.pop() {
            let Some(segment) = self.segments.get(idx) else {
                continue;
            };
            for &connected in &segment.left_connections {
                if connected >= self.segments.len() {
                    continue;
                }
                if branch.insert(connected) {
                    stack.push(connected);
                    for &inlet in &self.segments[connected].right_connections {
                        inlets.insert(inlet);
                    }
                }
            }
        }

        if inlets.iter().any(|idx| !branch.contains(idx)) {
            BTreeSet::new()
        } else {
            branch
        }
    }

    /// Port of `GFAGraph::RightBranchSegments`.
    pub fn right_branch_segments(&self, start_idx: usize) -> BTreeSet<usize> {
        if start_idx >= self.segments.len() {
            return BTreeSet::new();
        }

        let mut branch = BTreeSet::from([start_idx]);
        let mut inlets = BTreeSet::new();
        let mut stack = vec![start_idx];
        while let Some(idx) = stack.pop() {
            let Some(segment) = self.segments.get(idx) else {
                continue;
            };
            for &connected in &segment.right_connections {
                if connected >= self.segments.len() {
                    continue;
                }
                if branch.insert(connected) {
                    stack.push(connected);
                    for &inlet in &self.segments[connected].left_connections {
                        inlets.insert(inlet);
                    }
                }
            }
        }

        if inlets.iter().any(|idx| !branch.contains(idx)) {
            BTreeSet::new()
        } else {
            branch
        }
    }

    /// Port of `GFAGraph::RemoveHair`.
    pub fn remove_hair<G: DBGraph>(&mut self, dbg_graph: &G, eps: f64) -> bool {
        self.remove_hair_with_successors(dbg_graph, eps, |_kmer, _left_side| Vec::new())
    }

    /// `RemoveHair` with an explicit reversible-successor callback for the
    /// secondary graph evidence check.
    pub fn remove_hair_with_successors<G, F>(
        &mut self,
        dbg_graph: &G,
        eps: f64,
        mut reversible_successors: F,
    ) -> bool
    where
        G: DBGraph,
        F: FnMut(&str, bool) -> Vec<char>,
    {
        self.generate_kmers_and_scores(dbg_graph);
        let secondary_kmer_len = dbg_graph.kmer_len() as i32;
        let mut some_deleted = false;
        let mut segments_to_remove = BTreeSet::new();
        let mut links_to_unlink = Vec::new();

        for seg_idx in 0..self.segments.len() {
            if seg_idx >= self.segments.len() {
                continue;
            }
            for jseg_idx in self.segments[seg_idx].left_connections.clone() {
                if jseg_idx >= self.segments.len() {
                    continue;
                }
                let jcount =
                    self.segments[jseg_idx].kmer_count + self.segments[jseg_idx].left_kmer_count;
                let jlen = self.segments[jseg_idx].len() as i32 + self.segments[jseg_idx].left_len;
                let low_count = eps * self.segments[seg_idx].left_kmer_count as f64 > jcount as f64;
                let short_len = jlen <= self.kmer_len as i32 && jlen > secondary_kmer_len;
                if !low_count && !short_len {
                    continue;
                }
                let branch = self.left_branch_segments(jseg_idx);
                if branch.is_empty() {
                    continue;
                }
                let deleted = low_count
                    || self.left_hair_has_no_secondary_support(
                        jseg_idx,
                        secondary_kmer_len,
                        &mut reversible_successors,
                    );
                if deleted {
                    some_deleted = true;
                    if self.segments[jseg_idx].right_fork() {
                        links_to_unlink.push((jseg_idx, seg_idx));
                    } else {
                        segments_to_remove.extend(branch);
                    }
                }
            }

            for jseg_idx in self.segments[seg_idx].right_connections.clone() {
                if jseg_idx >= self.segments.len() {
                    continue;
                }
                let jcount =
                    self.segments[jseg_idx].kmer_count + self.segments[jseg_idx].right_kmer_count;
                let jlen = self.segments[jseg_idx].len() as i32 + self.segments[jseg_idx].right_len;
                let low_count =
                    eps * self.segments[seg_idx].right_kmer_count as f64 > jcount as f64;
                let short_len = jlen <= self.kmer_len as i32 && jlen > secondary_kmer_len;
                if !low_count && !short_len {
                    continue;
                }
                let branch = self.right_branch_segments(jseg_idx);
                if branch.is_empty() {
                    continue;
                }
                let deleted = low_count
                    || self.right_hair_has_no_secondary_support(
                        jseg_idx,
                        secondary_kmer_len,
                        &mut reversible_successors,
                    );
                if deleted {
                    some_deleted = true;
                    if self.segments[jseg_idx].left_fork() {
                        links_to_unlink.push((seg_idx, jseg_idx));
                    } else {
                        segments_to_remove.extend(branch);
                    }
                }
            }
        }

        for (left, right) in links_to_unlink {
            self.unlink_segments(left, right);
        }
        self.remove_segments(&segments_to_remove);
        some_deleted
    }

    fn left_hair_has_no_secondary_support<F>(
        &mut self,
        seg_idx: usize,
        secondary_kmer_len: i32,
        reversible_successors: &mut F,
    ) -> bool
    where
        F: FnMut(&str, bool) -> Vec<char>,
    {
        if seg_idx >= self.segments.len() || self.segments[seg_idx].is_empty() {
            return false;
        }
        let c = *self.segments[seg_idx].seq.last().unwrap();
        let paths = self.expand(
            seg_idx,
            self.segments[seg_idx].len() as i32 - 1,
            secondary_kmer_len,
            0,
            usize::MAX,
            false,
        );
        for path in paths {
            if path.length() != secondary_kmer_len + 1 {
                return false;
            }
            let Some(left_end) = path.left_end() else {
                return false;
            };
            if left_end.segment >= self.segments.len() || left_end.pos < 0 {
                return false;
            }
            self.segments[left_end.segment].ensure_kmer_evidence_len();
            let pos = left_end.pos as usize;
            let Some(kmers) = self.segments[left_end.segment].left_kmers.get(pos) else {
                return false;
            };
            for kmer in kmers {
                let kmer_seq = kmer.to_kmer_string(secondary_kmer_len as usize);
                if reversible_successors(&kmer_seq, true).contains(&c) {
                    return false;
                }
            }
        }
        true
    }

    fn right_hair_has_no_secondary_support<F>(
        &mut self,
        seg_idx: usize,
        secondary_kmer_len: i32,
        reversible_successors: &mut F,
    ) -> bool
    where
        F: FnMut(&str, bool) -> Vec<char>,
    {
        if seg_idx >= self.segments.len() || self.segments[seg_idx].is_empty() {
            return false;
        }
        let c = self.segments[seg_idx].seq[0];
        let paths = self.expand(seg_idx, 0, 0, secondary_kmer_len, usize::MAX, false);
        for path in paths {
            if path.length() != secondary_kmer_len + 1 {
                return false;
            }
            let Some(right_end) = path.right_end() else {
                return false;
            };
            if right_end.segment >= self.segments.len() || right_end.pos < 0 {
                return false;
            }
            self.segments[right_end.segment].ensure_kmer_evidence_len();
            let pos = right_end.pos as usize;
            let Some(kmers) = self.segments[right_end.segment].right_kmers.get(pos) else {
                return false;
            };
            for kmer in kmers {
                let kmer_seq = kmer.to_kmer_string(secondary_kmer_len as usize);
                let rc = reverse_complement_string(&kmer_seq);
                let expected = complement(c);
                if reversible_successors(&rc, false).contains(&expected) {
                    return false;
                }
            }
        }
        true
    }

    /// Port of `GFAGraph::CollapsFreeEnds`.
    pub fn collaps_free_ends(&mut self) -> i32 {
        if self.kmer_len == 0 {
            return 0;
        }

        let mut collapsed = 0_i32;
        let left_pass_len = self.segments.len();
        for idx in 0..left_pass_len {
            if idx >= self.segments.len()
                || !self.segments[idx].left_connections.is_empty()
                || self.segments[idx].len() < self.kmer_len
            {
                continue;
            }

            let prefix: Vec<char> = self.segments[idx].seq[..self.kmer_len].to_vec();
            let mut ends = Vec::new();
            for other in idx + 1..left_pass_len {
                if other >= self.segments.len()
                    || !self.segments[other].left_connections.is_empty()
                    || self.segments[other].len() < self.kmer_len
                {
                    continue;
                }
                if self.segments[other].seq[..self.kmer_len] == prefix[..] {
                    ends.push(other);
                }
            }
            if ends.is_empty() {
                continue;
            }

            collapsed += 1;
            let mut new_segment = GfaSegment::new(vec![self.segments[idx].seq[0]]);
            new_segment.group = self.segments[idx].group;
            let new_idx = self.segments.len();
            self.segments.push(new_segment);
            ends.push(idx);
            for end in ends {
                if self.segments[end].pop_front_base_row().is_some() {
                    self.link_segments(new_idx, end);
                }
            }
        }

        let right_pass_len = self.segments.len();
        for idx in 0..right_pass_len {
            if idx >= self.segments.len()
                || !self.segments[idx].right_connections.is_empty()
                || self.segments[idx].len() < self.kmer_len
            {
                continue;
            }

            let len = self.segments[idx].len();
            let suffix: Vec<char> = self.segments[idx].seq[len - self.kmer_len..].to_vec();
            let mut ends = Vec::new();
            for other in idx + 1..right_pass_len {
                if other >= self.segments.len()
                    || !self.segments[other].right_connections.is_empty()
                    || self.segments[other].len() < self.kmer_len
                {
                    continue;
                }
                let other_len = self.segments[other].len();
                if self.segments[other].seq[other_len - self.kmer_len..] == suffix[..] {
                    ends.push(other);
                }
            }
            if ends.is_empty() {
                continue;
            }

            collapsed += 1;
            let mut new_segment = GfaSegment::new(vec![self.segments[idx].seq[len - 1]]);
            new_segment.group = self.segments[idx].group;
            let new_idx = self.segments.len();
            self.segments.push(new_segment);
            ends.push(idx);
            for end in ends {
                if self.segments[end].pop_back_base_row().is_some() {
                    self.link_segments(end, new_idx);
                }
            }
        }

        collapsed
    }

    fn remove_segments(&mut self, remove: &BTreeSet<usize>) {
        self.remove_segments_with_mapping(remove);
    }

    fn remove_segments_with_mapping(&mut self, remove: &BTreeSet<usize>) -> Vec<Option<usize>> {
        let mut old_to_new = vec![None; self.segments.len()];
        if remove.is_empty() {
            for (idx, mapped) in old_to_new.iter_mut().enumerate() {
                *mapped = Some(idx);
            }
            return old_to_new;
        }
        let mut old_segments = std::mem::take(&mut self.segments);
        let mut kept = Vec::with_capacity(old_segments.len().saturating_sub(remove.len()));
        for (old_idx, segment) in old_segments.drain(..).enumerate() {
            if remove.contains(&old_idx) {
                continue;
            }
            old_to_new[old_idx] = Some(kept.len());
            kept.push(segment);
        }
        for segment in &mut kept {
            segment.left_connections = segment
                .left_connections
                .iter()
                .filter_map(|idx| old_to_new.get(*idx).and_then(|mapped| *mapped))
                .collect();
            segment.right_connections = segment
                .right_connections
                .iter()
                .filter_map(|idx| old_to_new.get(*idx).and_then(|mapped| *mapped))
                .collect();
            segment.copy_of = segment
                .copy_of
                .and_then(|idx| old_to_new.get(idx).and_then(|mapped| *mapped));
        }
        self.segments = kept;
        old_to_new
    }

    fn remap_copy_info(copies: &mut GfaCopyInfo, old_to_new: &[Option<usize>]) {
        let mut remapped = GfaCopyInfo::new();
        for (&old_key, (not_checked, checked)) in copies.iter() {
            let Some(new_key) = old_to_new.get(old_key).and_then(|mapped| *mapped) else {
                continue;
            };
            let entry = remapped.entry(new_key).or_default();
            entry.0.extend(
                not_checked
                    .iter()
                    .filter_map(|idx| old_to_new.get(*idx).and_then(|mapped| *mapped)),
            );
            entry.1.extend(
                checked
                    .iter()
                    .filter_map(|idx| old_to_new.get(*idx).and_then(|mapped| *mapped)),
            );
            entry.0.sort_unstable();
            entry.0.dedup();
            entry.1.sort_unstable();
            entry.1.dedup();
        }
        *copies = remapped;
    }

    /// Port of `GFAGraph::ReduceGraph` for vector-backed segment storage.
    pub fn reduce_graph(
        &mut self,
        min_len: i32,
        copies: &mut GfaCopyInfo,
        next_idx: usize,
    ) -> usize {
        self.merge_redundant_duplicates();
        if min_len > 0 {
            self.calculate_chain_length();
            self.remove_short_chains(min_len, true);
        }

        let erased = self
            .segments
            .iter()
            .enumerate()
            .filter_map(|(idx, segment)| segment.marked_for_erase.then_some(idx))
            .collect::<BTreeSet<_>>();
        self.recalculate_copy_info(copies, &erased);
        let old_to_new = self.remove_segments_with_mapping(&erased);
        let next_idx = (next_idx..old_to_new.len())
            .find_map(|idx| old_to_new[idx])
            .unwrap_or(self.segments.len());
        Self::remap_copy_info(copies, &old_to_new);
        next_idx
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GraphCleanerSelectedRead {
    pub holder: usize,
    pub side: usize,
    pub read: usize,
    pub read_len: usize,
    pub pair_type: u8,
}

#[derive(Clone, Debug)]
pub struct GraphCleanerBlockedIndex<T> {
    block_size: usize,
    storage: Vec<Vec<T>>,
    len: usize,
}

impl<T> GraphCleanerBlockedIndex<T> {
    pub fn new(block_size: usize) -> Self {
        Self {
            block_size,
            storage: Vec::new(),
            len: 0,
        }
    }

    pub fn reset(&mut self, block_size: usize) {
        self.storage.clear();
        self.block_size = block_size;
        self.len = 0;
    }

    pub fn push(&mut self, value: T) -> usize {
        let index = self.len;
        if self
            .storage
            .last()
            .is_none_or(|block| block.len() == self.block_size)
        {
            self.storage.push(Vec::with_capacity(self.block_size));
        }
        self.storage.last_mut().unwrap().push(value);
        self.len += 1;
        index
    }

    pub fn get(&self, index: usize) -> Option<&T> {
        if self.block_size == 0 {
            return None;
        }
        self.storage
            .get(index / self.block_size)
            .and_then(|block| block.get(index % self.block_size))
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn block_count(&self) -> usize {
        self.storage.len()
    }
}

impl<T> Default for GraphCleanerBlockedIndex<T> {
    fn default() -> Self {
        Self::new(1000)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
pub struct GraphCleanerDecodedReadIndex {
    pub reversed: bool,
    pub pos: usize,
    pub selected_read_index: usize,
    pub holder: usize,
    pub side: usize,
    pub read: usize,
    pub sequence: String,
    pub pair_type: u8,
    pub mate_sequence: Option<String>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct GraphCleanerReadPos {
    // C++ stores a third `SAtomic<uint8_t>` tuple member as a per-entry lock
    // because worker threads push directly into the deques. Rust workers collect
    // `GraphCleanerPendingReadHit`s locally and the owner thread appends here.
    pub hits: Vec<u64>,
    pub terminal_hits: Vec<u64>,
}

#[derive(Clone, Debug)]
pub enum GraphCleanerKmerMap<V> {
    Words1(KmerNHashMap<1, V>),
    Words2(KmerNHashMap<2, V>),
    Words3(KmerNHashMap<3, V>),
    Words4(KmerNHashMap<4, V>),
    Words5(KmerNHashMap<5, V>),
    Words6(KmerNHashMap<6, V>),
    Words7(KmerNHashMap<7, V>),
    Words8(KmerNHashMap<8, V>),
    Words9(KmerNHashMap<9, V>),
    Words10(KmerNHashMap<10, V>),
    Words11(KmerNHashMap<11, V>),
    Words12(KmerNHashMap<12, V>),
    Words13(KmerNHashMap<13, V>),
    Words14(KmerNHashMap<14, V>),
    Words15(KmerNHashMap<15, V>),
    Words16(KmerNHashMap<16, V>),
}

impl<V> GraphCleanerKmerMap<V> {
    pub fn new(kmer_len: usize) -> Self {
        crate::dispatch_kmer_precision!(kmer_len, |N| { Self::new_n::<N>() })
    }

    fn new_n<const N: usize>() -> Self {
        macro_rules! map_variant {
            ($($n:literal => $variant:ident),+ $(,)?) => {
                match N {
                    $($n => Self::$variant(KmerNHashMap::default()),)+
                    _ => unreachable!("unsupported dispatched kmer precision {}", N),
                }
            };
        }
        map_variant!(
            1 => Words1,
            2 => Words2,
            3 => Words3,
            4 => Words4,
            5 => Words5,
            6 => Words6,
            7 => Words7,
            8 => Words8,
            9 => Words9,
            10 => Words10,
            11 => Words11,
            12 => Words12,
            13 => Words13,
            14 => Words14,
            15 => Words15,
            16 => Words16,
        )
    }

    pub fn clear(&mut self) {
        match self {
            Self::Words1(map) => map.clear(),
            Self::Words2(map) => map.clear(),
            Self::Words3(map) => map.clear(),
            Self::Words4(map) => map.clear(),
            Self::Words5(map) => map.clear(),
            Self::Words6(map) => map.clear(),
            Self::Words7(map) => map.clear(),
            Self::Words8(map) => map.clear(),
            Self::Words9(map) => map.clear(),
            Self::Words10(map) => map.clear(),
            Self::Words11(map) => map.clear(),
            Self::Words12(map) => map.clear(),
            Self::Words13(map) => map.clear(),
            Self::Words14(map) => map.clear(),
            Self::Words15(map) => map.clear(),
            Self::Words16(map) => map.clear(),
        }
    }

    pub fn get(&self, kmer: &Kmer) -> Option<&V> {
        macro_rules! get {
            ($map:expr, $n:literal) => {
                $map.get(&KmerN::<$n>::from_runtime(kmer))
            };
        }
        match self {
            Self::Words1(map) => get!(map, 1),
            Self::Words2(map) => get!(map, 2),
            Self::Words3(map) => get!(map, 3),
            Self::Words4(map) => get!(map, 4),
            Self::Words5(map) => get!(map, 5),
            Self::Words6(map) => get!(map, 6),
            Self::Words7(map) => get!(map, 7),
            Self::Words8(map) => get!(map, 8),
            Self::Words9(map) => get!(map, 9),
            Self::Words10(map) => get!(map, 10),
            Self::Words11(map) => get!(map, 11),
            Self::Words12(map) => get!(map, 12),
            Self::Words13(map) => get!(map, 13),
            Self::Words14(map) => get!(map, 14),
            Self::Words15(map) => get!(map, 15),
            Self::Words16(map) => get!(map, 16),
        }
    }

    pub fn get_mut(&mut self, kmer: &Kmer) -> Option<&mut V> {
        macro_rules! get_mut {
            ($map:expr, $n:literal) => {
                $map.get_mut(&KmerN::<$n>::from_runtime(kmer))
            };
        }
        match self {
            Self::Words1(map) => get_mut!(map, 1),
            Self::Words2(map) => get_mut!(map, 2),
            Self::Words3(map) => get_mut!(map, 3),
            Self::Words4(map) => get_mut!(map, 4),
            Self::Words5(map) => get_mut!(map, 5),
            Self::Words6(map) => get_mut!(map, 6),
            Self::Words7(map) => get_mut!(map, 7),
            Self::Words8(map) => get_mut!(map, 8),
            Self::Words9(map) => get_mut!(map, 9),
            Self::Words10(map) => get_mut!(map, 10),
            Self::Words11(map) => get_mut!(map, 11),
            Self::Words12(map) => get_mut!(map, 12),
            Self::Words13(map) => get_mut!(map, 13),
            Self::Words14(map) => get_mut!(map, 14),
            Self::Words15(map) => get_mut!(map, 15),
            Self::Words16(map) => get_mut!(map, 16),
        }
    }

    pub fn contains_key(&self, kmer: &Kmer) -> bool {
        self.get(kmer).is_some()
    }

    fn contains_compact(&self, kmer: &GraphCleanerKmerKey) -> bool {
        self.get_compact(kmer).is_some()
    }

    fn get_compact(&self, kmer: &GraphCleanerKmerKey) -> Option<&V> {
        macro_rules! get {
            ($map:expr, $n:literal) => {{
                debug_assert_eq!(kmer.len, $n);
                $map.get(&KmerN::<$n>::from_words(kmer.active_words()))
            }};
        }
        match self {
            Self::Words1(map) => get!(map, 1),
            Self::Words2(map) => get!(map, 2),
            Self::Words3(map) => get!(map, 3),
            Self::Words4(map) => get!(map, 4),
            Self::Words5(map) => get!(map, 5),
            Self::Words6(map) => get!(map, 6),
            Self::Words7(map) => get!(map, 7),
            Self::Words8(map) => get!(map, 8),
            Self::Words9(map) => get!(map, 9),
            Self::Words10(map) => get!(map, 10),
            Self::Words11(map) => get!(map, 11),
            Self::Words12(map) => get!(map, 12),
            Self::Words13(map) => get!(map, 13),
            Self::Words14(map) => get!(map, 14),
            Self::Words15(map) => get!(map, 15),
            Self::Words16(map) => get!(map, 16),
        }
    }

    fn get_mut_compact(&mut self, kmer: &GraphCleanerKmerKey) -> Option<&mut V> {
        macro_rules! get_mut {
            ($map:expr, $n:literal) => {{
                debug_assert_eq!(kmer.len, $n);
                $map.get_mut(&KmerN::<$n>::from_words(kmer.active_words()))
            }};
        }
        match self {
            Self::Words1(map) => get_mut!(map, 1),
            Self::Words2(map) => get_mut!(map, 2),
            Self::Words3(map) => get_mut!(map, 3),
            Self::Words4(map) => get_mut!(map, 4),
            Self::Words5(map) => get_mut!(map, 5),
            Self::Words6(map) => get_mut!(map, 6),
            Self::Words7(map) => get_mut!(map, 7),
            Self::Words8(map) => get_mut!(map, 8),
            Self::Words9(map) => get_mut!(map, 9),
            Self::Words10(map) => get_mut!(map, 10),
            Self::Words11(map) => get_mut!(map, 11),
            Self::Words12(map) => get_mut!(map, 12),
            Self::Words13(map) => get_mut!(map, 13),
            Self::Words14(map) => get_mut!(map, 14),
            Self::Words15(map) => get_mut!(map, 15),
            Self::Words16(map) => get_mut!(map, 16),
        }
    }

    pub fn entry_or_default(&mut self, kmer: Kmer) -> &mut V
    where
        V: Default,
    {
        macro_rules! entry_or_default {
            ($map:expr, $n:literal) => {
                $map.entry(KmerN::<$n>::from_runtime(&kmer)).or_default()
            };
        }
        match self {
            Self::Words1(map) => entry_or_default!(map, 1),
            Self::Words2(map) => entry_or_default!(map, 2),
            Self::Words3(map) => entry_or_default!(map, 3),
            Self::Words4(map) => entry_or_default!(map, 4),
            Self::Words5(map) => entry_or_default!(map, 5),
            Self::Words6(map) => entry_or_default!(map, 6),
            Self::Words7(map) => entry_or_default!(map, 7),
            Self::Words8(map) => entry_or_default!(map, 8),
            Self::Words9(map) => entry_or_default!(map, 9),
            Self::Words10(map) => entry_or_default!(map, 10),
            Self::Words11(map) => entry_or_default!(map, 11),
            Self::Words12(map) => entry_or_default!(map, 12),
            Self::Words13(map) => entry_or_default!(map, 13),
            Self::Words14(map) => entry_or_default!(map, 14),
            Self::Words15(map) => entry_or_default!(map, 15),
            Self::Words16(map) => entry_or_default!(map, 16),
        }
    }

    fn entry_or_default_compact(&mut self, kmer: GraphCleanerKmerKey) -> &mut V
    where
        V: Default,
    {
        macro_rules! entry_or_default {
            ($map:expr, $n:literal) => {{
                debug_assert_eq!(kmer.len, $n);
                $map.entry(KmerN::<$n>::from_words(kmer.active_words()))
                    .or_default()
            }};
        }
        match self {
            Self::Words1(map) => entry_or_default!(map, 1),
            Self::Words2(map) => entry_or_default!(map, 2),
            Self::Words3(map) => entry_or_default!(map, 3),
            Self::Words4(map) => entry_or_default!(map, 4),
            Self::Words5(map) => entry_or_default!(map, 5),
            Self::Words6(map) => entry_or_default!(map, 6),
            Self::Words7(map) => entry_or_default!(map, 7),
            Self::Words8(map) => entry_or_default!(map, 8),
            Self::Words9(map) => entry_or_default!(map, 9),
            Self::Words10(map) => entry_or_default!(map, 10),
            Self::Words11(map) => entry_or_default!(map, 11),
            Self::Words12(map) => entry_or_default!(map, 12),
            Self::Words13(map) => entry_or_default!(map, 13),
            Self::Words14(map) => entry_or_default!(map, 14),
            Self::Words15(map) => entry_or_default!(map, 15),
            Self::Words16(map) => entry_or_default!(map, 16),
        }
    }

    pub fn entry_update_or_insert<F>(&mut self, kmer: Kmer, update: F, default: V)
    where
        F: FnOnce(&mut V),
    {
        macro_rules! update_or_insert {
            ($map:expr, $n:literal) => {
                $map.entry(KmerN::<$n>::from_runtime(&kmer))
                    .and_modify(update)
                    .or_insert(default)
            };
        }
        match self {
            Self::Words1(map) => {
                let _ = update_or_insert!(map, 1);
            }
            Self::Words2(map) => {
                let _ = update_or_insert!(map, 2);
            }
            Self::Words3(map) => {
                let _ = update_or_insert!(map, 3);
            }
            Self::Words4(map) => {
                let _ = update_or_insert!(map, 4);
            }
            Self::Words5(map) => {
                let _ = update_or_insert!(map, 5);
            }
            Self::Words6(map) => {
                let _ = update_or_insert!(map, 6);
            }
            Self::Words7(map) => {
                let _ = update_or_insert!(map, 7);
            }
            Self::Words8(map) => {
                let _ = update_or_insert!(map, 8);
            }
            Self::Words9(map) => {
                let _ = update_or_insert!(map, 9);
            }
            Self::Words10(map) => {
                let _ = update_or_insert!(map, 10);
            }
            Self::Words11(map) => {
                let _ = update_or_insert!(map, 11);
            }
            Self::Words12(map) => {
                let _ = update_or_insert!(map, 12);
            }
            Self::Words13(map) => {
                let _ = update_or_insert!(map, 13);
            }
            Self::Words14(map) => {
                let _ = update_or_insert!(map, 14);
            }
            Self::Words15(map) => {
                let _ = update_or_insert!(map, 15);
            }
            Self::Words16(map) => {
                let _ = update_or_insert!(map, 16);
            }
        }
    }

    fn entry_update_or_insert_compact<F>(
        &mut self,
        kmer: GraphCleanerKmerKey,
        update: F,
        default: V,
    ) where
        F: FnOnce(&mut V),
    {
        macro_rules! update_or_insert {
            ($map:expr, $n:literal) => {{
                debug_assert_eq!(kmer.len, $n);
                $map.entry(KmerN::<$n>::from_words(kmer.active_words()))
                    .and_modify(update)
                    .or_insert(default)
            }};
        }
        match self {
            Self::Words1(map) => {
                let _ = update_or_insert!(map, 1);
            }
            Self::Words2(map) => {
                let _ = update_or_insert!(map, 2);
            }
            Self::Words3(map) => {
                let _ = update_or_insert!(map, 3);
            }
            Self::Words4(map) => {
                let _ = update_or_insert!(map, 4);
            }
            Self::Words5(map) => {
                let _ = update_or_insert!(map, 5);
            }
            Self::Words6(map) => {
                let _ = update_or_insert!(map, 6);
            }
            Self::Words7(map) => {
                let _ = update_or_insert!(map, 7);
            }
            Self::Words8(map) => {
                let _ = update_or_insert!(map, 8);
            }
            Self::Words9(map) => {
                let _ = update_or_insert!(map, 9);
            }
            Self::Words10(map) => {
                let _ = update_or_insert!(map, 10);
            }
            Self::Words11(map) => {
                let _ = update_or_insert!(map, 11);
            }
            Self::Words12(map) => {
                let _ = update_or_insert!(map, 12);
            }
            Self::Words13(map) => {
                let _ = update_or_insert!(map, 13);
            }
            Self::Words14(map) => {
                let _ = update_or_insert!(map, 14);
            }
            Self::Words15(map) => {
                let _ = update_or_insert!(map, 15);
            }
            Self::Words16(map) => {
                let _ = update_or_insert!(map, 16);
            }
        }
    }
}

impl GraphCleanerKmerMap<GraphCleanerReadPos> {
    fn occupied_read_pos_count(&self) -> usize {
        macro_rules! count {
            ($map:expr) => {
                $map.values()
                    .filter(|read_pos| !read_pos.hits.is_empty())
                    .count()
            };
        }
        match self {
            Self::Words1(map) => count!(map),
            Self::Words2(map) => count!(map),
            Self::Words3(map) => count!(map),
            Self::Words4(map) => count!(map),
            Self::Words5(map) => count!(map),
            Self::Words6(map) => count!(map),
            Self::Words7(map) => count!(map),
            Self::Words8(map) => count!(map),
            Self::Words9(map) => count!(map),
            Self::Words10(map) => count!(map),
            Self::Words11(map) => count!(map),
            Self::Words12(map) => count!(map),
            Self::Words13(map) => count!(map),
            Self::Words14(map) => count!(map),
            Self::Words15(map) => count!(map),
            Self::Words16(map) => count!(map),
        }
    }
}

impl<V> std::ops::Index<&Kmer> for GraphCleanerKmerMap<V> {
    type Output = V;

    fn index(&self, index: &Kmer) -> &Self::Output {
        self.get(index).expect("kmer key not found")
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum GraphCleanerReadSupport {
    Supported,
    NotSupported,
    LowCoverage,
}

#[derive(Clone, Debug)]
struct GraphCleanerPendingReadHit {
    kmer: GraphCleanerKmerKey,
    local_selected_index: usize,
    pos: usize,
    reversed: bool,
    terminal: bool,
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct GraphCleanerKmerKey {
    words: [u64; 16],
    len: usize,
}

impl GraphCleanerKmerKey {
    fn from_kmer_n<const N: usize>(kmer: KmerN<N>) -> Self {
        let mut key = Self {
            words: [0; 16],
            len: N,
        };
        key.words[..N].copy_from_slice(kmer.as_words());
        key
    }

    fn active_words(&self) -> &[u64] {
        &self.words[..self.len]
    }
}

#[derive(Clone, Debug, Default)]
struct GraphCleanerIndexJobResult {
    selected_reads: Vec<GraphCleanerSelectedRead>,
    hits: Vec<GraphCleanerPendingReadHit>,
}

#[derive(Clone, Debug)]
pub struct GraphCleaner {
    pub kmer_len: usize,
    pub entropy_level: f64,
    pub no_reads: bool,
    pub no_pairs: bool,
    pub read_length: usize,
    pub insert_length: usize,
    pub insert_min: usize,
    pub insert_max: usize,
    pub graph_colors: GraphCleanerKmerMap<u8>,
    pub read_colors: Vec<[Vec<u8>; 2]>,
    pub read_pos: GraphCleanerKmerMap<GraphCleanerReadPos>,
    selected_read_blocks: GraphCleanerBlockedIndex<GraphCleanerSelectedRead>,
    pub kmers_in_assembly: usize,
}

impl GraphCleaner {
    /// First-pass port of `GraphCleaner` construction through read indexing.
    ///
    /// This does not yet run upstream `AlignReads`; it translates the
    /// bottom-up prefiltering state used by the later read/pair support checks:
    /// read-length estimation, graph color assignment, graph-kmer hash setup,
    /// read color selection, and read-position indexing.
    pub fn new(
        graphs: &mut [GfaGraph],
        raw_reads: &mut [ReadPair],
        kmer_len: usize,
        entropy_level: f64,
        no_reads: bool,
        no_pairs: bool,
        ncores: usize,
    ) -> Self {
        let mut cleaner = Self {
            kmer_len,
            entropy_level,
            no_reads,
            no_pairs,
            read_length: 0,
            insert_length: 0,
            insert_min: 0,
            insert_max: 0,
            graph_colors: GraphCleanerKmerMap::new(kmer_len),
            read_colors: Vec::new(),
            read_pos: GraphCleanerKmerMap::new(kmer_len),
            selected_read_blocks: GraphCleanerBlockedIndex::new(1000),
            kmers_in_assembly: 0,
        };
        if no_reads && no_pairs {
            return cleaner;
        }
        cleaner.estimate_reads(raw_reads);
        cleaner.color_kmers(graphs, ncores);
        cleaner.init_kmer_hash(graphs);
        cleaner.clip_reads(raw_reads);
        cleaner.index_reads(raw_reads, graphs.first().map(|g| g.id).unwrap_or_default());
        cleaner
    }

    /// Port of `GraphCleaner::EstimateReads` without mate-connection sampling.
    pub fn estimate_reads(&mut self, raw_reads: &[ReadPair]) {
        let mut total_seq = 0usize;
        let mut total_reads = 0usize;
        let mut paired_lengths = Vec::new();
        for reads in raw_reads {
            total_seq += reads[0].total_seq() + reads[1].total_seq();
            total_reads += reads[0].read_num() + reads[1].read_num();
            paired_lengths.extend(
                reads[0]
                    .read_lengths()
                    .iter()
                    .copied()
                    .map(|len| len as usize),
            );
        }
        self.read_length = if total_reads > 0 {
            ((total_seq as f64 / total_reads as f64) + 0.5).floor() as usize
        } else {
            0
        };

        paired_lengths.sort_unstable();
        self.insert_length = nxx_from_lengths(&paired_lengths, 0.50);
        self.insert_max = nxx_from_lengths(&paired_lengths, 0.15);
        self.insert_min = nxx_from_lengths(&paired_lengths, 0.85);
    }

    /// Port of `GraphCleaner::ColorKmers` using an external k-mer color map.
    pub fn color_kmers(&mut self, graphs: &mut [GfaGraph], ncores: usize) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.color_kmers_n::<N>(graphs, ncores)
        })
    }

    fn color_kmers_n<const N: usize>(&mut self, graphs: &mut [GfaGraph], ncores: usize) {
        let total_graphs = graphs.len();
        let graph_chunks = 8usize;
        let graph_chunk_size = (2 * ncores.max(1)).max(total_graphs / graph_chunks + 1);
        self.graph_colors.clear();

        for (idx, graph) in graphs.iter_mut().enumerate() {
            graph.id = (idx / graph_chunk_size) as i32;
            graph.sentinel = 0;
        }
        let graph_colors = graphs
            .par_iter()
            .map(|graph| {
                let color = 1u8.checked_shl(graph.id.max(0) as u32).unwrap_or(0);
                graph_evidence_kmers_n::<N>(graph)
                    .into_iter()
                    .map(move |kmer| (GraphCleanerKmerKey::from_kmer_n(kmer), color))
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for chunk in graph_colors {
            for (kmer, color) in chunk {
                if color == 0 {
                    continue;
                }
                self.graph_colors.entry_update_or_insert_compact(
                    kmer,
                    |existing| *existing |= color,
                    color,
                );
            }
        }
        for graph in graphs {
            graph.sentinel = 0;
        }
    }

    /// Port of `GraphCleaner::ColorKmersJob` over typed GFA k-mer evidence.
    pub fn color_kmers_job(&mut self, graph: &GfaGraph) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| { self.color_kmers_job_n::<N>(graph) })
    }

    fn color_kmers_job_n<const N: usize>(&mut self, graph: &GfaGraph) {
        let color = 1u8.checked_shl(graph.id.max(0) as u32).unwrap_or(0);
        if color == 0 {
            return;
        }
        for kmer in graph_evidence_kmers_n::<N>(graph) {
            self.graph_colors.entry_update_or_insert_compact(
                GraphCleanerKmerKey::from_kmer_n(kmer),
                |existing| *existing |= color,
                color,
            );
        }
    }

    /// Port of `GraphCleaner::InitKmerHash`.
    pub fn init_kmer_hash(&mut self, graphs: &[GfaGraph]) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| { self.init_kmer_hash_n::<N>(graphs) })
    }

    fn init_kmer_hash_n<const N: usize>(&mut self, graphs: &[GfaGraph]) {
        self.read_pos.clear();
        let graph_kmers = graphs
            .par_iter()
            .map(|graph| {
                graph_evidence_kmers_n::<N>(graph)
                    .into_iter()
                    .filter_map(|kmer| {
                        let kmer_seq = kmer.to_kmer_string(self.kmer_len);
                        (entropy_str(&kmer_seq) > self.entropy_level).then_some(kmer)
                    })
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        for chunk in graph_kmers {
            for kmer in chunk {
                self.read_pos
                    .entry_or_default_compact(GraphCleanerKmerKey::from_kmer_n(kmer));
                self.read_pos
                    .entry_or_default_compact(GraphCleanerKmerKey::from_kmer_n(
                        kmer.revcomp(self.kmer_len),
                    ));
            }
        }
    }

    /// Port of `GraphCleaner::KmerHashJob` over one GFA graph.
    pub fn kmer_hash_job(&mut self, graph: &GfaGraph) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| { self.kmer_hash_job_n::<N>(graph) })
    }

    fn kmer_hash_job_n<const N: usize>(&mut self, graph: &GfaGraph) {
        for kmer in graph_evidence_kmers_n::<N>(graph) {
            let kmer_seq = kmer.to_kmer_string(self.kmer_len);
            if entropy_str(&kmer_seq) <= self.entropy_level {
                continue;
            }
            self.read_pos
                .entry_or_default_compact(GraphCleanerKmerKey::from_kmer_n(kmer));
            self.read_pos
                .entry_or_default_compact(GraphCleanerKmerKey::from_kmer_n(
                    kmer.revcomp(self.kmer_len),
                ));
        }
    }

    fn read_pos_for_sequence(&self, sequence: &str) -> Option<&GraphCleanerReadPos> {
        if sequence.len() != self.kmer_len {
            return None;
        }
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.read_pos_for_sequence_n::<N>(sequence)
        })
    }

    fn read_pos_for_sequence_n<const N: usize>(
        &self,
        sequence: &str,
    ) -> Option<&GraphCleanerReadPos> {
        let kmer = KmerN::<N>::from_ascii_bytes(sequence.as_bytes());
        let key = GraphCleanerKmerKey::from_kmer_n(kmer);
        self.read_pos.get_compact(&key)
    }

    /// Port of `GraphCleaner::ClipReads`.
    pub fn clip_reads(&mut self, raw_reads: &mut [ReadPair]) {
        self.read_colors = raw_reads
            .par_iter_mut()
            .map(|reads| {
                let mut colors = [Vec::new(), Vec::new()];
                self.clip_reads_job(reads, &mut colors);
                colors
            })
            .collect();
    }

    /// Port of `GraphCleaner::ClipReadsJob`.
    pub fn clip_reads_job(&self, reads: &mut ReadPair, colors: &mut [Vec<u8>; 2]) {
        let mut clipped_paired = ReadHolder::new(true);
        let mut clipped_unpaired = ReadHolder::new(false);

        let mut paired_iter = reads[0].string_iter();
        while !paired_iter.at_end() {
            let first = paired_iter.clone();
            paired_iter.advance();
            if paired_iter.at_end() {
                break;
            }
            let second = paired_iter.clone();
            paired_iter.advance();

            let (clip1, color1) = self.check_and_clip_read_lite(&first.get());
            let (clip2, color2) = self.check_and_clip_read_lite(&second.get());
            if color1 != 0 || color2 != 0 {
                clipped_paired.push_back_str(&clip1);
                colors[0].push(color1);
                clipped_paired.push_back_str(&clip2);
                colors[0].push(color2);
            }
        }

        let mut unpaired_iter = reads[1].string_iter();
        while !unpaired_iter.at_end() {
            let read = unpaired_iter.clone();
            unpaired_iter.advance();
            let (clip, color) = self.check_and_clip_read_lite(&read.get());
            if color != 0 {
                clipped_unpaired.push_back_str(&clip);
                colors[1].push(color);
            }
        }

        reads[0].swap(&mut clipped_paired);
        reads[1].swap(&mut clipped_unpaired);
    }

    /// Port of `GraphCleaner::IndexReads`.
    pub fn index_reads(&mut self, clipped_reads: &[ReadPair], graph_id: i32) -> usize {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.index_reads_n::<N>(clipped_reads, graph_id)
        })
    }

    fn index_reads_n<const N: usize>(
        &mut self,
        clipped_reads: &[ReadPair],
        graph_id: i32,
    ) -> usize {
        let color = 1u8.checked_shl(graph_id.max(0) as u32).unwrap_or(0);
        self.selected_read_blocks.reset(1000);
        self.kmers_in_assembly = 0;

        let indexed = clipped_reads
            .par_iter()
            .enumerate()
            .map(|(holder_idx, clipped_reads)| {
                let empty = [Vec::new(), Vec::new()];
                let colors = self.read_colors.get(holder_idx).unwrap_or(&empty);
                self.collect_index_reads_job_n::<N>(holder_idx, clipped_reads, colors, color)
            })
            .collect::<Vec<_>>();

        let mut selected_offset = 0usize;
        for job in indexed {
            for selected_read in &job.selected_reads {
                self.selected_read_blocks.push(selected_read.clone());
            }
            for pending in job.hits {
                let global_selected_index = selected_offset + pending.local_selected_index;
                let Some(encoded_index) =
                    Self::encode_read_index(pending.reversed, pending.pos, global_selected_index)
                else {
                    continue;
                };
                if let Some(read_pos) = self.read_pos.get_mut_compact(&pending.kmer) {
                    read_pos.hits.push(encoded_index);
                    if pending.terminal {
                        read_pos.terminal_hits.push(encoded_index);
                    }
                }
            }
            selected_offset += job.selected_reads.len();
        }
        self.kmers_in_assembly = self.read_pos.occupied_read_pos_count();
        selected_offset
    }

    /// Port of `GraphCleaner::IndexReadsJob`.
    pub fn index_reads_job(
        &mut self,
        holder_idx: usize,
        clipped_reads: &ReadPair,
        colors: &[Vec<u8>; 2],
        color: u8,
    ) -> usize {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.index_reads_job_n::<N>(holder_idx, clipped_reads, colors, color)
        })
    }

    fn index_reads_job_n<const N: usize>(
        &mut self,
        holder_idx: usize,
        clipped_reads: &ReadPair,
        colors: &[Vec<u8>; 2],
        color: u8,
    ) -> usize {
        let mut total_reads = 0usize;
        for side in 0..2 {
            let mut iter = clipped_reads[side].string_iter();
            let mut read_idx = 0usize;
            while !iter.at_end() {
                let read = iter.clone();
                iter.advance();
                if colors
                    .get(side)
                    .and_then(|side_colors| side_colors.get(read_idx))
                    .map(|read_color| read_color & color == 0)
                    .unwrap_or(true)
                {
                    read_idx += 1;
                    continue;
                }
                let read_seq = read.get();
                if read.read_len() > GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH {
                    panic!("Read longer {}", GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH);
                }
                let selected_index = self.selected_read_blocks.len();
                if read.read_len() >= self.kmer_len
                    && self.index_one_read_n::<N>(
                        selected_index,
                        holder_idx,
                        side,
                        read_idx,
                        &read_seq,
                        read.pair_type(),
                    )
                {
                    let selected_read = GraphCleanerSelectedRead {
                        holder: holder_idx,
                        side,
                        read: read_idx,
                        read_len: read.read_len(),
                        pair_type: read.pair_type(),
                    };
                    self.selected_read_blocks.push(selected_read);
                    total_reads += 1;
                }
                read_idx += 1;
            }
        }
        total_reads
    }

    /// First-pass port of `GraphCleaner::LengthSupportedByReads`.
    pub fn length_supported_by_reads(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let slen = path.length().max(0) as usize;
        let mut counts = graph_cleaner_read_counts(graph, path, to_right);
        if counts.len() < 2 {
            return (GraphCleanerReadSupport::Supported, slen);
        }

        let seq = path.sequence(graph);
        let compare_seq = if to_right {
            seq.clone()
        } else {
            reverse_complement_string(&seq)
        };
        let extra_len = (not_aligned_len / 2).min(self.kmer_len.saturating_sub(2));
        let Some((seed, shift)) =
            graph_cleaner_read_support_seed(graph, path, &seq, to_right, self.kmer_len, extra_len)
        else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                *counts.keys().next().unwrap_or(&slen),
            );
        };
        let Some(read_pos) = self.read_pos_for_sequence(&seed) else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                *counts.keys().next().unwrap_or(&slen),
            );
        };

        let mut hits: Vec<(usize, usize, bool, &GraphCleanerSelectedRead)> = read_pos
            .hits
            .iter()
            .filter_map(|hit| {
                let (reversed, pos, selected) = self.decode_hit(hit)?;
                let read_len = selected.read_len;
                let possible_extend = read_len.checked_sub(pos + shift)?;
                Some((possible_extend, read_len, reversed, selected))
            })
            .collect();
        hits.sort_by(|left, right| right.0.cmp(&left.0));

        for (possible_extend, read_len, reversed, selected) in hits {
            let Some(first_len) = counts.keys().next().copied() else {
                return (GraphCleanerReadSupport::Supported, slen);
            };
            if possible_extend < first_len {
                break;
            }

            let mut left_clip = read_len.saturating_sub(possible_extend);
            let mut right_clip = possible_extend.saturating_sub(slen);
            if reversed {
                std::mem::swap(&mut left_clip, &mut right_clip);
            }
            let Some(selected_sequence) = self.selected_sequence(clipped_reads, selected) else {
                continue;
            };
            if left_clip + right_clip > selected_sequence.len() {
                continue;
            }
            let read_seq = if reversed {
                Cow::Owned(reverse_complement_string(&selected_sequence))
            } else {
                Cow::Borrowed(selected_sequence.as_str())
            };
            let right_bound = read_seq.len().saturating_sub(right_clip);
            if left_clip > right_bound {
                continue;
            }
            let clipped = &read_seq[left_clip..right_bound];
            let extend = clipped.len().min(common_prefix_len(
                clipped.as_bytes(),
                compare_seq.as_bytes(),
            ));

            let keys: Vec<usize> = counts.keys().copied().collect();
            for (idx, count_len) in keys.iter().copied().enumerate() {
                if count_len > extend {
                    break;
                }
                let next_len = keys.get(idx + 1).copied();
                let Some((aligned, not_aligned)) = counts.get_mut(&count_len) else {
                    continue;
                };
                if count_len == extend {
                    if possible_extend.saturating_sub(extend) > not_aligned_len {
                        *not_aligned += 1;
                    }
                } else {
                    let lim =
                        next_len.map_or(slen.saturating_sub(1), |next| next.saturating_sub(1));
                    if extend > lim.min(count_len + extra_len) {
                        *aligned += 1;
                    }
                }
            }
            counts.retain(|_, (aligned, _)| *aligned < aligned_count);
            if counts.is_empty() {
                return (GraphCleanerReadSupport::Supported, slen);
            }
        }

        for (len, (_, not_aligned)) in &counts {
            if *not_aligned >= not_aligned_count {
                return (GraphCleanerReadSupport::NotSupported, *len);
            }
        }
        (
            GraphCleanerReadSupport::LowCoverage,
            *counts.keys().next().unwrap_or(&slen),
        )
    }

    /// First-pass port of `GraphCleaner::LengthSupportedByPairs`.
    pub fn length_supported_by_pairs(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let slen = path.length().max(0) as usize;
        let base_counts = graph_cleaner_read_counts(graph, path, to_right);
        let extra_len = (not_aligned_len / 2).min(self.kmer_len.saturating_sub(2));
        let mut counts = BTreeMap::new();
        let keys: Vec<usize> = base_counts.keys().copied().collect();
        for (idx, len) in keys.iter().copied().enumerate() {
            let next_len = keys.get(idx + 1).copied();
            let lim = next_len.map_or(slen.saturating_sub(1), |next| next.saturating_sub(1));
            counts.insert(len, (0usize, 0usize, lim.min(len + extra_len)));
        }
        if counts.len() < 2 {
            return (GraphCleanerReadSupport::Supported, slen);
        }

        let seq = path.sequence(graph);
        let compare_seq = if to_right {
            seq.clone()
        } else {
            reverse_complement_string(&seq)
        };
        let starting_kmers = crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            graph_cleaner_pair_starting_kmers_n::<N>(
                graph,
                path,
                &seq,
                to_right,
                self.kmer_len,
                extra_len,
            )
        });
        if starting_kmers.is_empty() {
            return (
                GraphCleanerReadSupport::LowCoverage,
                *counts.keys().next().unwrap_or(&slen),
            );
        }

        let klen_mate = 21usize;
        let mut hits = Vec::new();
        for (shift, key, terminal_only) in starting_kmers {
            let Some(read_pos) = self.read_pos.get_compact(&key) else {
                continue;
            };
            let read_hits = if terminal_only {
                &read_pos.terminal_hits
            } else {
                &read_pos.hits
            };
            for hit in read_hits {
                let Some((reversed, pos, selected)) = self.decode_hit(hit) else {
                    continue;
                };
                let rpos = pos + shift;
                let read_len = selected.read_len;
                let Some(base_extend) = read_len.checked_sub(rpos) else {
                    continue;
                };
                let mut pushed_mate = false;
                if !reversed {
                    if let Some(mate) = self.selected_mate_sequence(clipped_reads, selected) {
                        if mate.len() >= klen_mate {
                            let mate_seed =
                                reverse_complement_string(&mate[mate.len() - klen_mate..]);
                            for pos in find_all_subseq_positions(&compare_seq, &mate_seed) {
                                let mate_extend = pos + mate.len();
                                if mate_extend > base_extend {
                                    hits.push((
                                        mate_extend,
                                        rpos,
                                        read_len,
                                        reversed,
                                        true,
                                        selected,
                                    ));
                                    pushed_mate = true;
                                }
                            }
                        }
                    }
                }
                if !pushed_mate {
                    hits.push((base_extend, rpos, read_len, reversed, false, selected));
                }
            }
        }
        hits.sort_by(|left, right| right.0.cmp(&left.0));

        for (possible_extend, first_clip, read_len, reversed, mate_exists, selected) in hits {
            let Some(first_len) = counts.keys().next().copied() else {
                return (GraphCleanerReadSupport::Supported, slen);
            };
            if possible_extend < first_len {
                break;
            }

            let mut left_clip = first_clip;
            let mut right_clip = read_len.saturating_sub(left_clip + slen);
            let remaining_len = read_len.saturating_sub(left_clip);
            if reversed {
                std::mem::swap(&mut left_clip, &mut right_clip);
            }
            let Some(selected_sequence) = self.selected_sequence(clipped_reads, selected) else {
                continue;
            };
            if left_clip + right_clip > selected_sequence.len() {
                continue;
            }
            let read_seq = if reversed {
                Cow::Owned(reverse_complement_string(&selected_sequence))
            } else {
                Cow::Borrowed(selected_sequence.as_str())
            };
            let right_bound = read_seq.len().saturating_sub(right_clip);
            if left_clip > right_bound {
                continue;
            }
            let clipped = &read_seq[left_clip..right_bound];
            let extend = clipped.len().min(common_prefix_len(
                clipped.as_bytes(),
                compare_seq.as_bytes(),
            ));

            let keys: Vec<usize> = counts.keys().copied().collect();
            for count_len in keys {
                if count_len > extend {
                    break;
                }
                let Some((aligned, not_aligned, lim)) = counts.get_mut(&count_len) else {
                    continue;
                };
                if count_len == extend {
                    if remaining_len.saturating_sub(extend) > not_aligned_len {
                        *not_aligned += 1;
                    }
                } else if extend > *lim {
                    *aligned += 1;
                }
            }
            counts.retain(|_, (aligned, _, _)| *aligned < aligned_count);
            if counts.is_empty() {
                return (GraphCleanerReadSupport::Supported, slen);
            }

            if extend < clipped.len() || !mate_exists || reversed {
                continue;
            }
            let Some(mate) = self.selected_mate_sequence(clipped_reads, selected) else {
                continue;
            };
            let mleft = possible_extend.saturating_sub(mate.len());
            let mate_rc = reverse_complement_string(&mate);
            let mate_prefix = compare_seq.get(mleft..).unwrap_or_default();
            let mextend = mleft + common_prefix_len(mate_rc.as_bytes(), mate_prefix.as_bytes());

            let keys: Vec<usize> = counts.keys().copied().collect();
            for count_len in keys {
                if count_len <= mleft + 1 || count_len > mextend {
                    continue;
                }
                let Some((aligned, not_aligned, lim)) = counts.get_mut(&count_len) else {
                    continue;
                };
                if count_len == mextend {
                    if possible_extend.saturating_sub(mextend) > not_aligned_len {
                        *not_aligned += 1;
                    }
                } else if mextend > *lim {
                    *aligned += 1;
                }
            }
            counts.retain(|_, (aligned, _, _)| *aligned < aligned_count);
            if counts.is_empty() {
                return (GraphCleanerReadSupport::Supported, slen);
            }
        }

        for (len, (_, not_aligned, _)) in &counts {
            if *not_aligned >= not_aligned_count {
                return (GraphCleanerReadSupport::NotSupported, *len);
            }
        }
        (
            GraphCleanerReadSupport::LowCoverage,
            *counts.keys().next().unwrap_or(&slen),
        )
    }

    /// First-pass port of `GraphCleaner::AlignReads`.
    pub fn align_reads(
        &self,
        clipped_reads: &[ReadPair],
        collection: Vec<GfaGraph>,
        target_min_lens: &BTreeMap<String, usize>,
        maxp: usize,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> Vec<GfaGraph> {
        let mut indexed_results = collection
            .into_par_iter()
            .enumerate()
            .map(|(idx, graph)| {
                let min_len = target_min_lens
                    .get(&graph.target)
                    .copied()
                    .unwrap_or_default();
                let graphs = self.align_reads_job(
                    clipped_reads,
                    graph,
                    min_len,
                    maxp,
                    not_aligned_len,
                    not_aligned_count,
                    aligned_count,
                );
                (idx, graphs)
            })
            .collect::<Vec<_>>();
        indexed_results.sort_by_key(|(idx, _)| *idx);

        let mut results = Vec::new();
        for (_, mut graphs) in indexed_results {
            results.append(&mut graphs);
        }
        let mut target_groups = BTreeMap::<String, i32>::new();
        for graph in &mut results {
            graph.enumerate_segments();
            let group = target_groups.entry(graph.target.clone()).or_default();
            *group += 1;
            for segment in &mut graph.segments {
                segment.group = *group;
            }
        }
        results
    }

    /// First-pass colored-graph cleanup loop from the `GraphCleaner` constructor.
    pub fn align_colored_graphs(
        &mut self,
        graphs: Vec<GfaGraph>,
        clipped_reads: &[ReadPair],
        target_min_lens: &BTreeMap<String, usize>,
        maxp: usize,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> Vec<GfaGraph> {
        let mut by_color = BTreeMap::<i32, Vec<GfaGraph>>::new();
        for graph in graphs {
            by_color.entry(graph.id).or_default().push(graph);
        }

        let mut filtered = Vec::new();
        for (graph_id, chunk) in by_color {
            self.init_kmer_hash(&chunk);
            self.index_reads(clipped_reads, graph_id);
            filtered.extend(self.align_reads(
                clipped_reads,
                chunk,
                target_min_lens,
                maxp,
                not_aligned_len,
                not_aligned_count,
                aligned_count,
            ));
        }
        filtered
    }

    /// First-pass port of `GraphCleaner::AlignReadsJob`.
    pub fn align_reads_job(
        &self,
        clipped_reads: &[ReadPair],
        mut graph: GfaGraph,
        min_len: usize,
        maxp: usize,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> Vec<GfaGraph> {
        self.align_reads_same_pair_bubble_pass(&mut graph, maxp);
        graph.cut_to_chunks();
        let mut graph_copy = graph.clone();
        let initial_gsize = graph.segments.len().max(1);
        let mut last_gsize = initial_gsize;
        let mut copies = GfaCopyInfo::new();
        let mut read_interrupted = false;
        if !self.no_reads {
            let interrupted = self.align_reads_support_pass(
                clipped_reads,
                &mut graph,
                false,
                self.read_length.max(self.kmer_len),
                min_len.min(i32::MAX as usize) as i32,
                maxp,
                not_aligned_len,
                not_aligned_count,
                aligned_count,
                &mut copies,
                initial_gsize,
                &mut last_gsize,
            );
            if !interrupted {
                graph.reduce_graph(
                    min_len.min(i32::MAX as usize) as i32,
                    &mut copies,
                    graph.segments.len(),
                );
                last_gsize = graph.segments.len();
            } else {
                read_interrupted = true;
                graph = graph_copy;
            }
        }
        if !read_interrupted && !self.no_pairs && self.insert_length > 0 {
            graph_copy = graph.clone();
            for segment in &mut graph.segments {
                segment.left_check = false;
                segment.right_check = false;
            }
            for (not_checked, checked) in copies.values_mut() {
                not_checked.append(checked);
            }
            let interrupted = self.align_reads_support_pass(
                clipped_reads,
                &mut graph,
                true,
                self.insert_max.max(self.read_length).max(self.kmer_len),
                min_len.min(i32::MAX as usize) as i32,
                maxp,
                not_aligned_len,
                not_aligned_count,
                aligned_count,
                &mut copies,
                initial_gsize,
                &mut last_gsize,
            );
            if !interrupted {
                graph.reduce_graph(
                    min_len.min(i32::MAX as usize) as i32,
                    &mut copies,
                    graph.segments.len(),
                );
            } else {
                graph = graph_copy;
            }
        }
        graph.remove_redundant_paths(maxp);
        graph.merge_forks();
        graph.assign_group_number();
        graph.split_groups_into()
    }

    fn align_reads_same_pair_bubble_pass(&self, graph: &mut GfaGraph, maxp: usize) {
        let mut idx = 0usize;
        while idx < graph.segments.len() {
            if graph.segments[idx].marked_for_erase {
                idx += 1;
                continue;
            }
            self.align_reads_same_pair_right(graph, idx, maxp);
            if idx < graph.segments.len() && !graph.segments[idx].marked_for_erase {
                self.align_reads_same_pair_left(graph, idx, maxp);
            }
            idx += 1;
        }
    }

    fn align_reads_same_pair_right(&self, graph: &mut GfaGraph, idx: usize, maxp: usize) {
        if idx >= graph.segments.len()
            || graph.segments[idx].right_connections_num() != 2
            || graph.segments[idx]
                .forks
                .last()
                .is_none_or(|fork| fork & GFA_RIGHT_FORK == 0)
        {
            return;
        }

        let seglen = graph.segments[idx].len();
        let mut shift = self.align_reads_right_homopolymer_shift(graph, idx);
        let mut paths = graph.expand(
            idx,
            seglen as i32 - 1,
            shift as i32,
            self.kmer_len.saturating_sub(1 + shift) as i32,
            maxp,
            false,
        );
        let minpath = paths
            .iter()
            .map(|path| path.length().max(0) as usize)
            .min()
            .unwrap_or(usize::MAX);
        if minpath < self.kmer_len && seglen.saturating_sub(shift + 1) >= self.kmer_len - minpath {
            shift += self.kmer_len - minpath;
            paths = graph.expand(
                idx,
                seglen as i32 - 1,
                shift as i32,
                self.kmer_len.saturating_sub(1 + shift) as i32,
                maxp,
                false,
            );
        }
        self.remove_unique_same_pair_path(graph, paths, true, |graph, path| {
            path.segments
                .iter()
                .copied()
                .skip(1)
                .take(path.segments.len().saturating_sub(2))
                .all(|seg_idx| {
                    graph
                        .segments
                        .get(seg_idx)
                        .is_some_and(|seg| seg.left_connections_num() == 1)
                })
        });
    }

    fn align_reads_same_pair_left(&self, graph: &mut GfaGraph, idx: usize, maxp: usize) {
        if idx >= graph.segments.len()
            || graph.segments[idx].left_connections_num() != 2
            || graph.segments[idx]
                .forks
                .first()
                .is_none_or(|fork| fork & GFA_LEFT_FORK == 0)
        {
            return;
        }

        let mut shift = self.align_reads_left_homopolymer_shift(graph, idx);
        let mut paths = graph.expand(
            idx,
            0,
            self.kmer_len.saturating_sub(1 + shift) as i32,
            shift as i32,
            maxp,
            false,
        );
        let seglen = graph.segments[idx].len();
        let minpath = paths
            .iter()
            .map(|path| path.length().max(0) as usize)
            .min()
            .unwrap_or(usize::MAX);
        if minpath < self.kmer_len && seglen.saturating_sub(shift + 1) >= self.kmer_len - minpath {
            shift += self.kmer_len - minpath;
            paths = graph.expand(
                idx,
                0,
                self.kmer_len.saturating_sub(1 + shift) as i32,
                shift as i32,
                maxp,
                false,
            );
        }
        self.remove_unique_same_pair_path(graph, paths, false, |graph, path| {
            path.segments
                .iter()
                .copied()
                .skip(1)
                .take(path.segments.len().saturating_sub(2))
                .all(|seg_idx| {
                    graph
                        .segments
                        .get(seg_idx)
                        .is_some_and(|seg| seg.right_connections_num() == 1)
                })
        });
    }

    fn align_reads_right_homopolymer_shift(&self, graph: &GfaGraph, idx: usize) -> usize {
        let Some(segment) = graph.segments.get(idx) else {
            return 0;
        };
        let seglen = segment.len();
        if seglen <= 1 {
            return 0;
        }
        let Some(&lastc) = segment.seq.last() else {
            return 0;
        };
        if !segment.right_connections.iter().any(|conn| {
            graph
                .segments
                .get(*conn)
                .and_then(|right| right.seq.first())
                .is_some_and(|base| *base == lastc)
        }) {
            return 0;
        }
        let mut shift = 0usize;
        while shift + 1 < seglen.min(self.kmer_len.saturating_sub(1))
            && segment.seq[seglen - 2 - shift] == lastc
        {
            shift += 1;
        }
        shift
    }

    fn align_reads_left_homopolymer_shift(&self, graph: &GfaGraph, idx: usize) -> usize {
        let Some(segment) = graph.segments.get(idx) else {
            return 0;
        };
        let seglen = segment.len();
        if seglen <= 1 {
            return 0;
        }
        let Some(&firstc) = segment.seq.first() else {
            return 0;
        };
        if !segment.left_connections.iter().any(|conn| {
            graph
                .segments
                .get(*conn)
                .and_then(|left| left.seq.last())
                .is_some_and(|base| *base == firstc)
        }) {
            return 0;
        }
        let mut shift = 0usize;
        while shift + 1 < seglen.min(self.kmer_len.saturating_sub(1))
            && segment.seq[shift + 1] == firstc
        {
            shift += 1;
        }
        shift
    }

    fn remove_unique_same_pair_path<F>(
        &self,
        graph: &mut GfaGraph,
        paths: Vec<GfaPath>,
        to_right: bool,
        simple_chain: F,
    ) where
        F: Fn(&GfaGraph, &GfaPath) -> bool,
    {
        if paths.len() != 2
            || paths
                .iter()
                .any(|path| path.length().max(0) as usize != self.kmer_len)
        {
            return;
        }
        let same_pair = paths
            .iter()
            .map(|path| self.path_kmer_has_exact_mate_pair(path.sequence(graph)))
            .collect::<Vec<_>>();
        let remove_idx = match (same_pair[0], same_pair[1]) {
            (true, false) => 0,
            (false, true) => 1,
            _ => return,
        };
        let path = &paths[remove_idx];
        if !simple_chain(graph, path) {
            return;
        }
        if path.segments.len() > 2 {
            let remove = path
                .segments
                .iter()
                .copied()
                .skip(1)
                .take(path.segments.len() - 2)
                .collect::<BTreeSet<_>>();
            graph.remove_segments(&remove);
        } else if to_right {
            if let (Some(&left), Some(&right)) = (path.segments.first(), path.segments.last()) {
                graph.unlink_segments(left, right);
            }
        } else if let (Some(&left), Some(&right)) = (path.segments.first(), path.segments.last()) {
            graph.unlink_segments(left, right);
        }
    }

    fn path_kmer_has_exact_mate_pair(&self, sequence: String) -> bool {
        if sequence.len() != self.kmer_len {
            return false;
        }
        let Some(read_pos) = self.read_pos_for_sequence(&sequence) else {
            return false;
        };
        read_pos.hits.len() == 2 && self.hits_are_mates(&read_pos.hits[0], &read_pos.hits[1])
    }

    fn hits_are_mates(&self, left: &u64, right: &u64) -> bool {
        let Some(left_read) = self.selected_read_for_hit(left) else {
            return false;
        };
        let Some(right_read) = self.selected_read_for_hit(right) else {
            return false;
        };
        left_read.holder == right_read.holder
            && left_read.side == right_read.side
            && left_read.pair_type != 0
            && right_read.pair_type != 0
            && left_read.read ^ 1 == right_read.read
    }

    #[allow(clippy::too_many_arguments)]
    fn align_reads_support_pass(
        &self,
        clipped_reads: &[ReadPair],
        graph: &mut GfaGraph,
        use_pairs: bool,
        extend: usize,
        min_len: i32,
        maxp: usize,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
        copies: &mut GfaCopyInfo,
        initial_gsize: usize,
        last_gsize: &mut usize,
    ) -> bool {
        let cutoff_for_break = 15usize;
        let mut idx = 0usize;
        while idx < graph.segments.len() {
            if graph.segments[idx].marked_for_erase
                || (graph.segments[idx].left_check && graph.segments[idx].right_check)
            {
                idx += 1;
                continue;
            }
            let (copy_key, segments) = Self::align_reads_copy_group(graph, copies, idx);
            for to_right in [false, true] {
                let mut accepted = BTreeSet::new();
                let mut not_supported = BTreeMap::<String, usize>::new();
                for seg_idx in segments.iter().copied() {
                    if seg_idx >= graph.segments.len() || graph.segments[seg_idx].marked_for_erase {
                        continue;
                    }
                    if to_right {
                        graph.segments[seg_idx].right_check = graph.segments[seg_idx]
                            .forks
                            .last()
                            .is_none_or(|fork| fork & GFA_LEFT_BRANCH == 0);
                    } else {
                        graph.segments[seg_idx].left_check = graph.segments[seg_idx]
                            .forks
                            .first()
                            .is_none_or(|fork| fork & GFA_RIGHT_BRANCH == 0);
                    }

                    loop {
                        let check = if to_right {
                            graph.segments[seg_idx].right_check
                        } else {
                            graph.segments[seg_idx].left_check
                        };
                        if check {
                            break;
                        }
                        if to_right {
                            graph.segments[seg_idx].right_check = true;
                        } else {
                            graph.segments[seg_idx].left_check = true;
                        }
                        let start_pos = if to_right {
                            graph.segments[seg_idx].len() as i32 - 1
                        } else {
                            0
                        };
                        let paths = graph.expand(
                            seg_idx,
                            start_pos,
                            if to_right { 0 } else { extend as i32 },
                            if to_right { extend as i32 } else { 0 },
                            maxp,
                            true,
                        );
                        let mut retry_not_intact = false;
                        let mut removed_path = false;
                        for mut path in paths {
                            let path_len = path.length().max(0) as usize;
                            if path_len < self.kmer_len || !path.intact_path(graph) {
                                if !path.intact_path(graph) {
                                    retry_not_intact = true;
                                }
                                continue;
                            }
                            let key = path.sequence(graph);
                            if accepted.contains(&key) {
                                continue;
                            }
                            let max_extend = if let Some(len) = not_supported.get(&key).copied() {
                                Some(len)
                            } else {
                                let rslt = if use_pairs {
                                    self.length_supported_by_pairs(
                                        clipped_reads,
                                        graph,
                                        &path,
                                        to_right,
                                        not_aligned_len,
                                        not_aligned_count,
                                        aligned_count,
                                    )
                                } else {
                                    self.length_supported_by_reads(
                                        clipped_reads,
                                        graph,
                                        &path,
                                        to_right,
                                        not_aligned_len,
                                        not_aligned_count,
                                        aligned_count,
                                    )
                                };
                                if rslt.0 == GraphCleanerReadSupport::NotSupported {
                                    not_supported.insert(key.clone(), rslt.1);
                                    Some(rslt.1)
                                } else {
                                    accepted.insert(key);
                                    None
                                }
                            };
                            if let Some(max_extend) = max_extend {
                                let clip = path_len.saturating_sub(max_extend + 1);
                                if clip > 0 {
                                    if to_right {
                                        path.clip_right(graph, clip as i32);
                                    } else {
                                        path.clip_left(graph, clip as i32);
                                    }
                                }
                                graph.remove_path(&mut path, to_right, copies);
                                removed_path = true;
                                accepted.insert(path.sequence(graph));
                            }
                        }
                        if retry_not_intact && removed_path && seg_idx < graph.segments.len() {
                            if to_right {
                                graph.segments[seg_idx].right_check = false;
                            } else {
                                graph.segments[seg_idx].left_check = false;
                            }
                        }
                    }
                }
            }
            if let Some(copy_key) = copy_key {
                Self::align_reads_mark_copies_checked(copies, copy_key, &segments);
            }
            let next_idx = idx + 1;
            if graph.segments.len() > 2 * (*last_gsize).max(1) {
                idx = graph.reduce_graph(min_len, copies, next_idx);
                *last_gsize = graph.segments.len();
            } else {
                idx = next_idx;
            }
            if graph.segments.len() > cutoff_for_break * initial_gsize.max(1) {
                return true;
            }
        }
        false
    }

    fn align_reads_copy_group(
        graph: &GfaGraph,
        copies: &GfaCopyInfo,
        idx: usize,
    ) -> (Option<usize>, Vec<usize>) {
        let Some(segment) = graph.segments.get(idx) else {
            return (None, Vec::new());
        };
        let copy_key = segment
            .copy_of
            .filter(|key| copies.contains_key(key))
            .or_else(|| copies.contains_key(&idx).then_some(idx));
        let Some(copy_key) = copy_key else {
            return (None, vec![idx]);
        };

        let mut segments = Vec::new();
        if copy_key < graph.segments.len() && !graph.segments[copy_key].marked_for_erase {
            segments.push(copy_key);
        }
        if let Some((not_checked, _checked)) = copies.get(&copy_key) {
            for &copy_idx in not_checked {
                if copy_idx < graph.segments.len()
                    && !graph.segments[copy_idx].marked_for_erase
                    && !segments.contains(&copy_idx)
                {
                    segments.push(copy_idx);
                }
            }
        }
        (Some(copy_key), segments)
    }

    fn align_reads_mark_copies_checked(
        copies: &mut GfaCopyInfo,
        copy_key: usize,
        processed: &[usize],
    ) {
        let Some((not_checked, checked)) = copies.get_mut(&copy_key) else {
            return;
        };
        let processed = processed
            .iter()
            .copied()
            .filter(|idx| *idx != copy_key)
            .collect::<BTreeSet<_>>();
        let mut newly_checked = Vec::new();
        not_checked.retain(|idx| {
            if processed.contains(idx) {
                newly_checked.push(*idx);
                false
            } else {
                true
            }
        });
        for idx in newly_checked {
            if !checked.contains(&idx) {
                checked.push(idx);
            }
        }
    }

    fn index_one_read_n<const N: usize>(
        &mut self,
        selected_index: usize,
        holder_idx: usize,
        side: usize,
        read_idx: usize,
        read: &str,
        pair_type: u8,
    ) -> bool {
        let mut included = false;
        let rlen = read.len();
        for start in 0..=rlen - self.kmer_len {
            let pos = start;
            let kmer = KmerN::<N>::from_ascii_bytes(&read.as_bytes()[start..start + self.kmer_len]);
            let terminal = pos == rlen - self.kmer_len;
            if self.push_read_hit_n::<N>(
                kmer,
                selected_index,
                holder_idx,
                side,
                read_idx,
                pos,
                rlen,
                read,
                pair_type,
                false,
                terminal,
            ) {
                included = true;
            }
            let rc = kmer.revcomp(self.kmer_len);
            if self.push_read_hit_n::<N>(
                rc,
                selected_index,
                holder_idx,
                side,
                read_idx,
                rlen - self.kmer_len - pos,
                rlen,
                read,
                pair_type,
                true,
                false,
            ) {
                included = true;
            }
        }
        included
    }

    fn collect_index_reads_job_n<const N: usize>(
        &self,
        holder_idx: usize,
        clipped_reads: &ReadPair,
        colors: &[Vec<u8>; 2],
        color: u8,
    ) -> GraphCleanerIndexJobResult {
        let mut result = GraphCleanerIndexJobResult::default();
        for side in 0..2 {
            let mut iter = clipped_reads[side].string_iter();
            let mut read_idx = 0usize;
            while !iter.at_end() {
                let read = iter.clone();
                iter.advance();
                if colors
                    .get(side)
                    .and_then(|side_colors| side_colors.get(read_idx))
                    .map(|read_color| read_color & color == 0)
                    .unwrap_or(true)
                {
                    read_idx += 1;
                    continue;
                }
                let read_seq = read.get();
                if read.read_len() > GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH {
                    panic!("Read longer {}", GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH);
                }
                if read.read_len() >= self.kmer_len {
                    let local_selected_index = result.selected_reads.len();
                    let hits = self.collect_one_read_hits_n::<N>(
                        local_selected_index,
                        holder_idx,
                        side,
                        read_idx,
                        &read_seq,
                        read.pair_type(),
                    );
                    if !hits.is_empty() {
                        result.selected_reads.push(GraphCleanerSelectedRead {
                            holder: holder_idx,
                            side,
                            read: read_idx,
                            read_len: read.read_len(),
                            pair_type: read.pair_type(),
                        });
                        result.hits.extend(hits);
                    }
                }
                read_idx += 1;
            }
        }
        result
    }

    fn collect_one_read_hits_n<const N: usize>(
        &self,
        local_selected_index: usize,
        holder_idx: usize,
        side: usize,
        read_idx: usize,
        read: &str,
        pair_type: u8,
    ) -> Vec<GraphCleanerPendingReadHit> {
        let mut hits = Vec::new();
        let rlen = read.len();
        for start in 0..=rlen - self.kmer_len {
            let pos = start;
            let kmer = KmerN::<N>::from_ascii_bytes(&read.as_bytes()[start..start + self.kmer_len]);
            let terminal = pos == rlen - self.kmer_len;
            self.collect_read_hit_n::<N>(
                &mut hits,
                kmer,
                local_selected_index,
                holder_idx,
                side,
                read_idx,
                pos,
                rlen,
                read,
                pair_type,
                false,
                terminal,
            );
            self.collect_read_hit_n::<N>(
                &mut hits,
                kmer.revcomp(self.kmer_len),
                local_selected_index,
                holder_idx,
                side,
                read_idx,
                rlen - self.kmer_len - pos,
                rlen,
                read,
                pair_type,
                true,
                false,
            );
        }
        hits
    }

    #[allow(clippy::too_many_arguments)]
    fn collect_read_hit_n<const N: usize>(
        &self,
        hits: &mut Vec<GraphCleanerPendingReadHit>,
        kmer: KmerN<N>,
        local_selected_index: usize,
        _holder: usize,
        _side: usize,
        _read: usize,
        pos: usize,
        _read_len: usize,
        _sequence: &str,
        _pair_type: u8,
        reversed: bool,
        terminal: bool,
    ) {
        let key = GraphCleanerKmerKey::from_kmer_n(kmer);
        if !self.read_pos.contains_compact(&key) {
            return;
        }
        hits.push(GraphCleanerPendingReadHit {
            kmer: key,
            local_selected_index,
            pos,
            reversed,
            terminal,
        });
    }

    #[allow(clippy::too_many_arguments)]
    fn push_read_hit_n<const N: usize>(
        &mut self,
        kmer: KmerN<N>,
        selected_index: usize,
        _holder: usize,
        _side: usize,
        _read: usize,
        pos: usize,
        _read_len: usize,
        _sequence: &str,
        _pair_type: u8,
        reversed: bool,
        terminal: bool,
    ) -> bool {
        let key = GraphCleanerKmerKey::from_kmer_n(kmer);
        let Some(read_pos) = self.read_pos.get_mut_compact(&key) else {
            return false;
        };
        if read_pos.hits.is_empty() {
            self.kmers_in_assembly += 1;
        }
        let Some(encoded_index) = Self::encode_read_index(reversed, pos, selected_index) else {
            return false;
        };
        read_pos.hits.push(encoded_index);
        if terminal {
            read_pos.terminal_hits.push(encoded_index);
        }
        true
    }

    pub fn encode_read_index(
        reversed: bool,
        pos: usize,
        selected_read_index: usize,
    ) -> Option<u64> {
        if pos >= GRAPH_CLEANER_MAX_ALLOWED_READ_LENGTH {
            return None;
        }
        let dir = u64::from(reversed);
        Some(
            dir | ((pos as u64) << 1)
                | ((selected_read_index as u64) << GRAPH_CLEANER_SELECTED_READS_SHIFT),
        )
    }

    /// Deprecated compatibility wrapper. Coordinate-only selected reads require
    /// `index_to_read_with_reads` to reconstruct sequence text.
    #[deprecated(note = "use index_to_read_with_reads with the same clipped ReadPair slice")]
    pub fn index_to_read(&self, index: u64) -> Option<GraphCleanerDecodedReadIndex> {
        self.index_to_read_with_reads(index, &[])
    }

    /// Decode an upstream-style packed read hit and reconstruct read text from
    /// the same post-clip read holders that were used by `index_reads`.
    /// Selected-read blocks store coordinates only.
    pub fn index_to_read_with_reads(
        &self,
        index: u64,
        clipped_reads: &[ReadPair],
    ) -> Option<GraphCleanerDecodedReadIndex> {
        let reversed = index & 1 != 0;
        let pos = ((index & GRAPH_CLEANER_SELECTED_READS_MASK) >> 1) as usize;
        let selected_read_index = (index >> GRAPH_CLEANER_SELECTED_READS_SHIFT) as usize;
        let selected = self.selected_read_blocks.get(selected_read_index)?;
        let sequence = self.selected_sequence(clipped_reads, selected)?;
        let mate_sequence = self.selected_mate_sequence(clipped_reads, selected);
        Some(GraphCleanerDecodedReadIndex {
            reversed,
            pos,
            selected_read_index,
            holder: selected.holder,
            side: selected.side,
            read: selected.read,
            sequence,
            pair_type: selected.pair_type,
            mate_sequence,
        })
    }

    fn decode_hit(&self, hit: &u64) -> Option<(bool, usize, &GraphCleanerSelectedRead)> {
        let reversed = *hit & 1 != 0;
        let pos = ((*hit & GRAPH_CLEANER_SELECTED_READS_MASK) >> 1) as usize;
        let selected_read_index = (*hit >> GRAPH_CLEANER_SELECTED_READS_SHIFT) as usize;
        let selected = self.selected_read_blocks.get(selected_read_index)?;
        Some((reversed, pos, selected))
    }

    fn selected_read_for_hit(&self, hit: &u64) -> Option<&GraphCleanerSelectedRead> {
        self.decode_hit(hit).map(|(_, _, selected)| selected)
    }

    fn selected_sequence(
        &self,
        clipped_reads: &[ReadPair],
        selected: &GraphCleanerSelectedRead,
    ) -> Option<String> {
        let holder = clipped_reads.get(selected.holder)?;
        let read_holder = holder.get(selected.side)?;
        let iter = read_holder.string_iter_at(selected.read);
        if iter.at_end()
            || iter.read_len() != selected.read_len
            || iter.pair_type() != selected.pair_type
        {
            return None;
        }
        Some(iter.get())
    }

    fn selected_mate_sequence(
        &self,
        clipped_reads: &[ReadPair],
        selected: &GraphCleanerSelectedRead,
    ) -> Option<String> {
        if selected.pair_type == 0 {
            return None;
        }
        let holder = clipped_reads.get(selected.holder)?;
        let read_holder = holder.get(selected.side)?;
        let mate = read_holder.string_iter_at(selected.read ^ 1);
        (!mate.at_end()).then(|| mate.get())
    }

    pub fn check_and_clip_read_lite(&self, read: &str) -> (String, u8) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            self.check_and_clip_read_lite_n::<N>(read)
        })
    }

    fn check_and_clip_read_lite_n<const N: usize>(&self, read: &str) -> (String, u8) {
        if read.len() < self.kmer_len {
            return (String::new(), 0);
        }
        let mut bases = vec![false; read.len()];
        for start in 0..=read.len() - self.kmer_len {
            let kmer = KmerN::<N>::from_ascii_bytes(&read.as_bytes()[start..start + self.kmer_len]);
            let direct = GraphCleanerKmerKey::from_kmer_n(kmer);
            let revcomp = GraphCleanerKmerKey::from_kmer_n(kmer.revcomp(self.kmer_len));
            if self.graph_colors.contains_compact(&direct)
                || self.graph_colors.contains_compact(&revcomp)
            {
                for base in &mut bases[start..start + self.kmer_len] {
                    *base = true;
                }
            }
        }

        let mut best_left = 0usize;
        let mut best_len = 0usize;
        let mut pos = 0usize;
        while pos < bases.len() {
            while pos < bases.len() && !bases[pos] {
                pos += 1;
            }
            let current_left = pos;
            let mut current_len = 0usize;
            while pos < bases.len() && bases[pos] {
                pos += 1;
                current_len += 1;
            }
            if current_len > best_len {
                best_left = current_left;
                best_len = current_len;
            }
        }

        if best_len < self.kmer_len {
            return (String::new(), 0);
        }
        let clipped = read[best_left..best_left + best_len].to_string();
        let mut color = 0u8;
        for start in best_left..=best_left + best_len - self.kmer_len {
            let kmer = KmerN::<N>::from_ascii_bytes(&read.as_bytes()[start..start + self.kmer_len]);
            let direct = GraphCleanerKmerKey::from_kmer_n(kmer);
            if let Some(kmer_color) = self.graph_colors.get_compact(&direct) {
                color |= *kmer_color;
            }
            let revcomp = GraphCleanerKmerKey::from_kmer_n(kmer.revcomp(self.kmer_len));
            if let Some(kmer_color) = self.graph_colors.get_compact(&revcomp) {
                color |= *kmer_color;
            }
        }
        (clipped, color)
    }
}

fn graph_evidence_kmers_n<const N: usize>(graph: &GfaGraph) -> BTreeSet<KmerN<N>> {
    let mut kmers = BTreeSet::new();
    for segment in &graph.segments {
        for side_kmers in segment.left_kmers.iter().chain(segment.right_kmers.iter()) {
            for kmer in side_kmers {
                if let Some(kmer) = kmer.to_kmer_n::<N>() {
                    kmers.insert(kmer);
                }
            }
        }
    }
    kmers
}

fn nxx_from_lengths(lengths: &[usize], xx: f64) -> usize {
    if lengths.is_empty() {
        return 0;
    }
    let total: usize = lengths.iter().sum();
    let threshold = xx * total as f64;
    let mut acc = 0usize;
    for &len in lengths.iter().rev() {
        if acc as f64 >= threshold {
            return len;
        }
        acc += len;
    }
    lengths[0]
}

fn graph_cleaner_read_counts(
    graph: &GfaGraph,
    path: &GfaPath,
    to_right: bool,
) -> BTreeMap<usize, (usize, usize)> {
    let mut counts = BTreeMap::new();
    if path.segments.is_empty() {
        return counts;
    }
    if to_right {
        let Some(first) = graph.segments.get(path.segments[0]) else {
            return counts;
        };
        let mut len = first.len().saturating_sub(path.left.max(0) as usize);
        counts.insert(len, (0, 0));
        for &seg_idx in path
            .segments
            .iter()
            .take(path.segments.len().saturating_sub(1))
            .skip(1)
        {
            let Some(segment) = graph.segments.get(seg_idx) else {
                continue;
            };
            len += segment.len();
            if segment
                .forks
                .last()
                .is_some_and(|fork| fork & GFA_RIGHT_FORK != 0)
            {
                counts.insert(len, (0, 0));
            }
        }
    } else {
        let mut len = (path.right + 1).max(0) as usize;
        counts.insert(len, (0, 0));
        for &seg_idx in path
            .segments
            .iter()
            .rev()
            .skip(1)
            .take(path.segments.len().saturating_sub(2))
        {
            let Some(segment) = graph.segments.get(seg_idx) else {
                continue;
            };
            len += segment.len();
            if segment
                .forks
                .first()
                .is_some_and(|fork| fork & GFA_LEFT_FORK != 0)
            {
                counts.insert(len, (0, 0));
            }
        }
    }
    counts
}

fn graph_cleaner_read_support_seed(
    graph: &GfaGraph,
    path: &GfaPath,
    seq: &str,
    to_right: bool,
    kmer_len: usize,
    extra_len: usize,
) -> Option<(String, usize)> {
    if seq.len() < kmer_len || path.segments.is_empty() {
        return None;
    }
    if to_right {
        let first = graph.segments.get(path.segments[0])?;
        let shift = extra_len.min(first.len().saturating_sub(1));
        let mut seed = String::new();
        for pos in first.len().saturating_sub(shift + 1)..first.len().saturating_sub(1) {
            seed.push(*first.seq.get(pos)?);
        }
        seed.push_str(seq.get(0..kmer_len - shift)?);
        Some((seed, shift))
    } else {
        let last = graph.segments.get(*path.segments.last()?)?;
        let shift = extra_len.min(last.len().saturating_sub(1));
        let mut seed = seq
            .get(seq.len().saturating_sub(kmer_len - shift)..)?
            .to_string();
        for pos in 1..shift + 1 {
            seed.push(*last.seq.get(pos)?);
        }
        Some((reverse_complement_string(&seed), shift))
    }
}

#[cfg(test)]
fn graph_cleaner_pair_starting_kmers(
    graph: &GfaGraph,
    path: &GfaPath,
    seq: &str,
    to_right: bool,
    kmer_len: usize,
    extra_len: usize,
) -> Vec<(usize, String, bool)> {
    crate::dispatch_kmer_precision!(kmer_len, |N| {
        graph_cleaner_pair_starting_kmers_n::<N>(graph, path, seq, to_right, kmer_len, extra_len)
            .into_iter()
            .map(|(shift, key, terminal_only)| {
                let kmer = KmerN::<N>::from_words(key.active_words());
                (shift, kmer.to_kmer_string(kmer_len), terminal_only)
            })
            .collect()
    })
}

fn graph_cleaner_pair_starting_kmers_n<const N: usize>(
    graph: &GfaGraph,
    path: &GfaPath,
    seq: &str,
    to_right: bool,
    kmer_len: usize,
    extra_len: usize,
) -> Vec<(usize, GraphCleanerKmerKey, bool)> {
    if seq.len() < kmer_len || path.segments.is_empty() {
        return Vec::new();
    }

    let mut starting = Vec::new();
    if let Some((seed, shift)) =
        graph_cleaner_read_support_seed(graph, path, seq, to_right, kmer_len, extra_len)
    {
        starting.push((
            shift,
            GraphCleanerKmerKey::from_kmer_n(KmerN::<N>::from_ascii_bytes(seed.as_bytes())),
            false,
        ));
    }

    if to_right {
        let Some(&first_idx) = path.segments.first() else {
            return Vec::new();
        };
        let Some(first) = graph.segments.get(first_idx) else {
            return Vec::new();
        };
        let ex_shift = extra_len.min(first.len().saturating_sub(1));
        let Some(rend) = seq.get(1..kmer_len.saturating_sub(ex_shift)) else {
            return Vec::new();
        };
        for extra_path in graph.expand(
            first_idx,
            first.len() as i32 - 1,
            kmer_len.saturating_sub(2) as i32,
            0,
            usize::MAX,
            false,
        ) {
            let start_path = extra_path.sequence(graph) + rend;
            for (offset, kmer) in kmers_with_shift_n::<N>(&start_path, kmer_len)
                .into_iter()
                .enumerate()
            {
                let shift = ex_shift + offset;
                starting.push((
                    shift,
                    GraphCleanerKmerKey::from_kmer_n(kmer),
                    shift != ex_shift,
                ));
            }
        }
    } else {
        let Some(&last_idx) = path.segments.last() else {
            return Vec::new();
        };
        let Some(last) = graph.segments.get(last_idx) else {
            return Vec::new();
        };
        let ex_shift = extra_len.min(last.len().saturating_sub(1));
        let Some(rend_seq) = seq.get(seq.len().saturating_sub(kmer_len.saturating_sub(ex_shift))..)
        else {
            return Vec::new();
        };
        let rend = reverse_complement_string(rend_seq);
        for extra_path in graph.expand(
            last_idx,
            0,
            0,
            kmer_len.saturating_sub(2) as i32,
            usize::MAX,
            false,
        ) {
            let mut start_path = reverse_complement_string(&extra_path.sequence(graph));
            start_path.push_str(&rend);
            for (offset, kmer) in kmers_with_shift_n::<N>(&start_path, kmer_len)
                .into_iter()
                .enumerate()
            {
                let shift = ex_shift + offset;
                starting.push((
                    shift,
                    GraphCleanerKmerKey::from_kmer_n(kmer),
                    shift != ex_shift,
                ));
            }
        }
    }

    starting.sort_by(|left, right| (left.0, left.1).cmp(&(right.0, right.1)));
    starting.dedup_by(|left, right| left.0 == right.0 && left.1 == right.1);
    starting
}

fn kmers_with_shift_n<const N: usize>(seq: &str, kmer_len: usize) -> Vec<KmerN<N>> {
    if seq.len() < kmer_len {
        return Vec::new();
    }
    (0..=seq.len() - kmer_len)
        .rev()
        .map(|start| KmerN::<N>::from_ascii_bytes(&seq.as_bytes()[start..start + kmer_len]))
        .collect()
}

fn common_prefix_len(left: &[u8], right: &[u8]) -> usize {
    left.iter()
        .zip(right.iter())
        .take_while(|(left, right)| left == right)
        .count()
}

fn find_all_subseq_positions(sequence: &str, needle: &str) -> Vec<usize> {
    if needle.is_empty() || needle.len() > sequence.len() {
        return Vec::new();
    }
    sequence
        .as_bytes()
        .windows(needle.len())
        .enumerate()
        .filter_map(|(idx, window)| (window == needle.as_bytes()).then_some(idx))
        .collect()
}

/// Write an assembly in GFA 1.0 format.
/// Each contig becomes a segment (S line).
/// Overlapping contigs get link (L line) records.
pub fn write_gfa<W: Write>(
    out: &mut W,
    contigs: &[ContigSequence],
    min_contig: usize,
) -> std::io::Result<()> {
    writeln!(out, "H\tVN:Z:1.0")?;

    let mut seg_num = 0;
    let mut segments: Vec<(usize, String)> = Vec::new();

    for contig in contigs {
        if contig.len_min() < min_contig {
            continue;
        }
        seg_num += 1;
        let seq = contig.primary_sequence();
        let len = seq.len();
        writeln!(out, "S\tContig_{}\t{}\tLN:i:{}", seg_num, seq, len)?;
        segments.push((seg_num, seq));
    }

    // Detect overlaps between segments and output links
    // Check forward-forward, forward-RC, and RC-forward orientations
    let rc_segments: Vec<String> = segments
        .iter()
        .map(|(_, seq)| seq.chars().rev().map(crate::model::complement).collect())
        .collect();

    for i in 0..segments.len() {
        for j in 0..segments.len() {
            if i == j {
                continue;
            }
            let (id_a, ref seq_a) = segments[i];
            let (id_b, ref seq_b) = segments[j];

            // Check: suffix of A+ matches prefix of B+
            let max_overlap = seq_a.len().min(seq_b.len()).min(1000);
            for overlap in (20..=max_overlap).rev() {
                if seq_a.ends_with(&seq_b[..overlap]) {
                    writeln!(
                        out,
                        "L\tContig_{}\t+\tContig_{}\t+\t{}M",
                        id_a, id_b, overlap
                    )?;
                    break;
                }
            }

            // Check: suffix of A+ matches prefix of B- (reverse complement)
            if i < j {
                // avoid duplicate RC checks
                let rc_b = &rc_segments[j];
                for overlap in (20..=max_overlap).rev() {
                    if seq_a.ends_with(&rc_b[..overlap]) {
                        writeln!(
                            out,
                            "L\tContig_{}\t+\tContig_{}\t-\t{}M",
                            id_a, id_b, overlap
                        )?;
                        break;
                    }
                }
            }
        }
    }

    Ok(())
}

/// Unlimited-precision counter matching SKESA's SVarNum.
/// Used for counting graph paths.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct VarNum {
    data: Vec<u32>,
}

impl VarNum {
    pub fn new(n: u32) -> Self {
        VarNum { data: vec![n] }
    }

    pub fn zero() -> Self {
        VarNum { data: vec![0] }
    }

    pub fn add_assign(&mut self, other: &VarNum) {
        let mut overflow: u64 = 0;
        for i in 0..other.data.len().max(self.data.len()) {
            if i == self.data.len() {
                self.data.push(0);
            }
            overflow += self.data[i] as u64;
            if i < other.data.len() {
                overflow += other.data[i] as u64;
            }
            self.data[i] = overflow as u32;
            overflow >>= 32;
        }
        if overflow > 0 {
            self.data.push(overflow as u32);
        }
    }
}

impl Default for VarNum {
    fn default() -> Self {
        Self::zero()
    }
}

impl PartialOrd for VarNum {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for VarNum {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        let n = self.data.len();
        let m = other.data.len();
        // Find effective lengths (ignore trailing zeros)
        let eff_n = self.data.iter().rposition(|&x| x != 0).map_or(1, |p| p + 1);
        let eff_m = other
            .data
            .iter()
            .rposition(|&x| x != 0)
            .map_or(1, |p| p + 1);
        if eff_n != eff_m {
            return eff_n.cmp(&eff_m);
        }
        for i in (0..eff_n).rev() {
            let a = if i < n { self.data[i] } else { 0 };
            let b = if i < m { other.data[i] } else { 0 };
            if a != b {
                return a.cmp(&b);
            }
        }
        std::cmp::Ordering::Equal
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db_graph::Successor;
    use crate::histogram::Bins;
    use std::collections::HashMap;

    fn gfa_kmer_count(kmer_len: usize, entries: &[(&str, u64)]) -> KmerCount {
        let mut kmers = KmerCount::new(kmer_len);
        for (kmer, count) in entries {
            kmers.push_back(&Kmer::from_kmer_str(kmer), *count);
        }
        kmers.sort_and_uniq_serial(1);
        crate::sorted_counter::get_branches(&mut kmers, kmer_len);
        kmers
    }

    fn graph_with_right_kmers(target: &str, sequence: &str, kmers: &[(&str, usize)]) -> GfaGraph {
        let mut graph = GfaGraph::new_with_target(target.to_string(), kmers[0].0.len());
        let mut segment = GfaSegment::new(sequence.chars().collect());
        for (kmer, pos) in kmers {
            segment.right_kmers[*pos].push(GfaKmerEvidence::from(*kmer));
        }
        graph.push_segment_back(segment);
        graph
    }

    fn graph_cleaner_support_graph() -> (GfaGraph, GfaPath) {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut left = GfaSegment::new("ACG".chars().collect());
        left.right_kmers[2].push(GfaKmerEvidence::from("ACG"));
        let mut middle = GfaSegment::new("TAC".chars().collect());
        middle.forks[2] = GFA_RIGHT_FORK;
        middle.right_kmers[2].push(GfaKmerEvidence::from("TAC"));
        let mut right = GfaSegment::new("GTA".chars().collect());
        right.right_kmers[2].push(GfaKmerEvidence::from("GTA"));
        graph.push_segment_back(left);
        graph.push_segment_back(middle);
        graph.push_segment_back(right);
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        let path = GfaPath::new(vec![0, 1, 2], 0, 2, 9);
        (graph, path)
    }

    fn graph_cleaner_long_pair_graph() -> (GfaGraph, GfaPath) {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut left = GfaSegment::new("ACG".chars().collect());
        left.right_kmers[2].push(GfaKmerEvidence::from("ACG"));
        let mut middle = GfaSegment::new("TACGTACGTACGTACGTACGTACGTAC".chars().collect());
        let middle_last = middle.len() - 1;
        middle.forks[middle_last] = GFA_RIGHT_FORK;
        middle.right_kmers[middle_last].push(GfaKmerEvidence::from("TAC"));
        let mut right = GfaSegment::new("GTACGTACGTACGTACGTACGTAC".chars().collect());
        let right_last = right.len() - 1;
        right.right_kmers[right_last].push(GfaKmerEvidence::from("TAC"));
        graph.push_segment_back(left);
        graph.push_segment_back(middle);
        graph.push_segment_back(right);
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        let len = graph.segments.iter().map(GfaSegment::len).sum::<usize>() as i32;
        let path = GfaPath::new(vec![0, 1, 2], 0, graph.segments[2].len() as i32 - 1, len);
        (graph, path)
    }

    fn graph_cleaner_same_pair_right_bubble_graph() -> GfaGraph {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut start = GfaSegment::new("AA".chars().collect());
        start.forks[1] = GFA_RIGHT_FORK;
        start.right_kmers[1].push(GfaKmerEvidence::from("AAA"));
        let mut same_pair_branch = GfaSegment::new("CG".chars().collect());
        same_pair_branch.right_kmers[1].push(GfaKmerEvidence::from("ACG"));
        let mut ordinary_branch = GfaSegment::new("TT".chars().collect());
        ordinary_branch.right_kmers[1].push(GfaKmerEvidence::from("ATT"));
        graph.push_segment_back(start);
        graph.push_segment_back(same_pair_branch);
        graph.push_segment_back(ordinary_branch);
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph
    }

    fn graph_cleaner_same_pair_left_bubble_graph() -> GfaGraph {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut same_pair_branch = GfaSegment::new("CG".chars().collect());
        same_pair_branch.left_kmers[0].push(GfaKmerEvidence::from("CGA"));
        let mut ordinary_branch = GfaSegment::new("TT".chars().collect());
        ordinary_branch.left_kmers[0].push(GfaKmerEvidence::from("TTA"));
        let mut end = GfaSegment::new("AA".chars().collect());
        end.forks[0] = GFA_LEFT_FORK;
        end.left_kmers[0].push(GfaKmerEvidence::from("AAA"));
        graph.push_segment_back(same_pair_branch);
        graph.push_segment_back(ordinary_branch);
        graph.push_segment_back(end);
        graph.link_segments(0, 2);
        graph.link_segments(1, 2);
        graph
    }

    #[test]
    fn test_graph_cleaner_prefilter_colors_and_indexes_reads() {
        let mut graphs = vec![graph_with_right_kmers(
            "target1",
            "ACGT",
            &[("ACG", 2), ("CGT", 3)],
        )];
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("ACGTT");
        unpaired.push_back_str("TTTTT");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];

        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);

        assert_eq!(cleaner.read_length, 5);
        assert_eq!(graphs[0].id, 0);
        assert_eq!(graphs[0].sentinel, 0);
        assert_eq!(cleaner.graph_colors[&Kmer::from_kmer_str("ACG")], 1);
        assert_eq!(cleaner.graph_colors[&Kmer::from_kmer_str("CGT")], 1);
        assert_eq!(reads[0][1].read_num(), 1);
        assert_eq!(reads[0][1].string_iter().get(), "ACGT");
        assert_eq!(cleaner.read_colors[0][1], vec![1]);
        assert_eq!(cleaner.selected_read_blocks.len(), 1);
        assert!(cleaner.kmers_in_assembly >= 2);

        let acg_hits = &cleaner.read_pos[&Kmer::from_kmer_str("ACG")];
        assert!(acg_hits.hits.iter().any(|hit| {
            cleaner
                .index_to_read_with_reads(*hit, &reads)
                .is_some_and(|decoded| {
                    !decoded.reversed && decoded.pos == 0 && decoded.side == 1 && decoded.read == 0
                })
        }));
        let forward = acg_hits
            .hits
            .iter()
            .find_map(|hit| {
                cleaner
                    .index_to_read_with_reads(*hit, &reads)
                    .filter(|decoded| !decoded.reversed)
            })
            .expect("forward hit decodes");
        assert_eq!(forward.pos, 0);
        assert!(!forward.reversed);
        assert_eq!(forward.side, 1);
        assert_eq!(forward.read, 0);
        assert_eq!(forward.sequence, "ACGT");

        let cgt_rc_hits = &cleaner.read_pos[&Kmer::from_kmer_str("ACG").revcomp(3)];
        let reverse = cgt_rc_hits
            .hits
            .iter()
            .find_map(|hit| {
                cleaner
                    .index_to_read_with_reads(*hit, &reads)
                    .filter(|decoded| decoded.reversed)
            })
            .expect("reverse hit decodes");
        assert!(reverse.reversed);
        assert_eq!(reverse.pos, 1);
        assert_eq!(reverse.sequence, "ACGT");
    }

    #[test]
    fn test_graph_cleaner_prefilter_uses_precision_two_kmer_maps() {
        let kmer = "ACGTACGTACGTACGTACGTACGTACGTACGTA";
        let reverse_kmer = Kmer::from_kmer_str(kmer).revcomp(33).to_kmer_string(33);
        let read = format!("{kmer}T");
        let mut graphs = vec![graph_with_right_kmers("target1", &read, &[(kmer, 32)])];
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str(&read);
        unpaired.push_back_str(&reverse_kmer);
        let mut reads = vec![[ReadHolder::new(true), unpaired]];

        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 33, 0.0, false, true, 1);
        let key = Kmer::from_kmer_str(kmer);
        assert_eq!(cleaner.graph_colors[&key], 1);

        let hits = &cleaner.read_pos[&key];
        let forward = hits
            .hits
            .iter()
            .find_map(|hit| {
                cleaner
                    .index_to_read_with_reads(*hit, &reads)
                    .filter(|decoded| !decoded.reversed)
            })
            .expect("precision-2 forward hit decodes");
        assert_eq!(forward.pos, 0);
        assert_eq!(forward.sequence, kmer);

        let reverse_key = key.revcomp(33);
        let reverse_hits = &cleaner.read_pos[&reverse_key];
        let reverse_forward = reverse_hits
            .hits
            .iter()
            .find_map(|hit| {
                cleaner
                    .index_to_read_with_reads(*hit, &reads)
                    .filter(|decoded| !decoded.reversed && decoded.sequence == reverse_kmer)
            })
            .expect("precision-2 reverse-complement read hit decodes");
        assert_eq!(reverse_forward.pos, 0);

        let (clipped, color) = cleaner.check_and_clip_read_lite(&reverse_kmer);
        assert_eq!(clipped, reverse_kmer);
        assert_eq!(color, 1);
    }

    #[test]
    fn test_graph_cleaner_selected_read_index_crosses_block_boundary() {
        let mut graphs = vec![graph_with_right_kmers("target1", "AAA", &[("AAA", 2)])];
        let mut unpaired = ReadHolder::new(false);
        for _ in 0..1002 {
            unpaired.push_back_str("AAA");
        }
        let mut reads = vec![[ReadHolder::new(true), unpaired]];

        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);
        let encoded = GraphCleaner::encode_read_index(false, 0, 1001).unwrap();
        let decoded = cleaner
            .index_to_read_with_reads(encoded, &reads)
            .expect("blocked index decodes second block");

        assert_eq!(cleaner.selected_read_blocks.len(), 1002);
        assert_eq!(cleaner.selected_read_blocks.block_count(), 2);
        assert_eq!(decoded.selected_read_index, 1001);
        assert_eq!(decoded.read, 1001);
        assert_eq!(decoded.sequence, "AAA");
    }

    #[test]
    fn test_graph_cleaner_index_to_read_requires_matching_clipped_reads() {
        let mut graphs = vec![graph_with_right_kmers("target1", "AAA", &[("AAA", 2)])];
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("AAA");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];

        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);
        let encoded = GraphCleaner::encode_read_index(false, 0, 0).unwrap();

        #[allow(deprecated)]
        let legacy_decode = cleaner.index_to_read(encoded);
        assert!(legacy_decode.is_none());
        assert_eq!(
            cleaner
                .index_to_read_with_reads(encoded, &reads)
                .map(|decoded| decoded.sequence),
            Some("AAA".to_string())
        );

        let mut wrong_unpaired = ReadHolder::new(false);
        wrong_unpaired.push_back_str("AAAA");
        let wrong_reads = vec![[ReadHolder::new(true), wrong_unpaired]];

        assert!(cleaner
            .index_to_read_with_reads(encoded, &wrong_reads)
            .is_none());
    }

    #[test]
    fn test_graph_cleaner_parallel_index_reads_preserves_holder_order() {
        let mut graphs = vec![graph_with_right_kmers(
            "target1",
            "AAACCC",
            &[("AAA", 2), ("CCC", 2)],
        )];
        let mut holder0 = ReadHolder::new(false);
        holder0.push_back_str("AAA");
        let mut holder1 = ReadHolder::new(false);
        holder1.push_back_str("CCC");
        let mut reads = vec![
            [ReadHolder::new(true), holder0],
            [ReadHolder::new(true), holder1],
        ];

        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 4);

        assert_eq!(cleaner.selected_read_blocks.len(), 2);
        assert_eq!(
            cleaner.selected_read_blocks.get(0).map(|selected| (
                selected.holder,
                selected.side,
                selected.read
            )),
            Some((0, 1, 0))
        );
        assert_eq!(
            cleaner.selected_read_blocks.get(1).map(|selected| (
                selected.holder,
                selected.side,
                selected.read
            )),
            Some((1, 1, 0))
        );

        let aaa_hit = cleaner.read_pos[&Kmer::from_kmer_str("AAA")]
            .hits
            .iter()
            .find(|hit| {
                cleaner
                    .index_to_read_with_reads(**hit, &reads)
                    .is_some_and(|decoded| !decoded.reversed && decoded.sequence == "AAA")
            })
            .expect("AAA forward hit");
        let ccc_hit = cleaner.read_pos[&Kmer::from_kmer_str("CCC")]
            .hits
            .iter()
            .find(|hit| {
                cleaner
                    .index_to_read_with_reads(**hit, &reads)
                    .is_some_and(|decoded| !decoded.reversed && decoded.sequence == "CCC")
            })
            .expect("CCC forward hit");
        let aaa_decoded = cleaner.index_to_read_with_reads(*aaa_hit, &reads).unwrap();
        let ccc_decoded = cleaner.index_to_read_with_reads(*ccc_hit, &reads).unwrap();

        assert_eq!(aaa_decoded.selected_read_index, 0);
        assert_eq!(aaa_decoded.holder, 0);
        assert_eq!(aaa_decoded.sequence, "AAA");
        assert_eq!(ccc_decoded.selected_read_index, 1);
        assert_eq!(ccc_decoded.holder, 1);
        assert_eq!(ccc_decoded.sequence, "CCC");
    }

    #[test]
    fn test_graph_cleaner_color_chunks_and_keeps_colored_pairs() {
        let mut graphs = vec![
            graph_with_right_kmers("target1", "ACG", &[("ACG", 2)]),
            graph_with_right_kmers("target2", "TTA", &[("TTA", 2)]),
            graph_with_right_kmers("target3", "GGA", &[("GGA", 2)]),
        ];
        let mut paired = ReadHolder::new(true);
        paired.push_back_str("ACGAA");
        paired.push_back_str("CCCCC");
        paired.push_back_str("TTACC");
        paired.push_back_str("GGGGG");
        let mut reads = vec![[paired, ReadHolder::new(false)]];

        let mut cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, false, 1);

        assert_eq!(
            graphs.iter().map(|graph| graph.id).collect::<Vec<_>>(),
            vec![0, 0, 1]
        );
        assert_eq!(cleaner.graph_colors[&Kmer::from_kmer_str("ACG")], 1);
        assert_eq!(cleaner.graph_colors[&Kmer::from_kmer_str("TTA")], 1);
        assert_eq!(cleaner.graph_colors[&Kmer::from_kmer_str("GGA")], 2);
        assert_eq!(reads[0][0].read_num(), 4);
        assert_eq!(cleaner.read_colors[0][0], vec![1, 0, 1, 0]);

        let indexed = cleaner.index_reads(&reads, 1);
        assert_eq!(indexed, 0);
        assert_eq!(cleaner.selected_read_blocks.len(), 0);
    }

    #[test]
    fn test_graph_cleaner_check_and_clip_read_lite_keeps_longest_colored_span() {
        let mut graphs = vec![graph_with_right_kmers(
            "target1",
            "ACGTAC",
            &[("ACG", 2), ("CGT", 3), ("TAC", 5)],
        )];
        let mut reads = Vec::<ReadPair>::new();
        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);

        assert_eq!(
            cleaner.check_and_clip_read_lite("TTACGTNNNTACGG"),
            ("TACGT".to_string(), 1)
        );
        assert_eq!(cleaner.check_and_clip_read_lite("TTTT"), (String::new(), 0));
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_accepts_crossing_read() {
        let (mut graph, path) = graph_cleaner_support_graph();
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("ACGTACGTA");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::Supported, 9)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_uses_precision_two_seed_lookup() {
        let first = "ACGT".repeat(9)[..33].to_string();
        let middle = "CGTA".repeat(9)[..33].to_string();
        let right = "GTAC".repeat(9)[..33].to_string();
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 33);
        let mut left_segment = GfaSegment::new(first.chars().collect());
        left_segment.right_kmers[32].push(GfaKmerEvidence::from(first.as_str()));
        let mut middle_segment = GfaSegment::new(middle.chars().collect());
        middle_segment.forks[32] = GFA_RIGHT_FORK;
        middle_segment.right_kmers[32].push(GfaKmerEvidence::from(middle.as_str()));
        let mut right_segment = GfaSegment::new(right.chars().collect());
        right_segment.right_kmers[32].push(GfaKmerEvidence::from(right.as_str()));
        graph.push_segment_back(left_segment);
        graph.push_segment_back(middle_segment);
        graph.push_segment_back(right_segment);
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        let path = GfaPath::new(vec![0, 1, 2], 0, 32, 99);
        let read = path.sequence(&graph);
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str(&read);
        let mut reads = vec![[ReadHolder::new(true), unpaired]];

        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            33,
            0.0,
            false,
            true,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::Supported, 99)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_detects_not_aligned_tail() {
        let (mut graph, path) = graph_cleaner_support_graph();
        graph.segments[2].right_kmers[2].push(GfaKmerEvidence::from("CCC"));
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("ACGCCCC");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, &path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 3)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_reports_low_coverage() {
        let (mut graph, path) = graph_cleaner_support_graph();
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("TTTTTTT");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::LowCoverage, 3)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_pairs_uses_mate_to_cross_later_fork() {
        let (mut graph, path) = graph_cleaner_long_pair_graph();
        let path_seq = path.sequence(&graph);
        let mate_start = 28;
        let mate = reverse_complement_string(&path_seq[mate_start..]);
        let mut paired = ReadHolder::new(true);
        paired.push_back_str(&path_seq[..24]);
        paired.push_back_str(&mate);
        let mut reads = vec![[paired, ReadHolder::new(false)]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            3,
            0.0,
            false,
            false,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::LowCoverage, 30)
        );
        assert_eq!(
            cleaner.length_supported_by_pairs(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::Supported, path.length() as usize)
        );
    }

    #[test]
    fn test_graph_cleaner_pair_starting_kmers_marks_shifted_seeds_terminal_only() {
        let (mut graph, path) = graph_cleaner_support_graph();
        let prefix = GfaSegment::new("GA".chars().collect());
        graph.push_segment_back(prefix);
        graph.link_segments(3, 0);
        let path_seq = path.sequence(&graph);

        let starting = graph_cleaner_pair_starting_kmers(&graph, &path, &path_seq, true, 5, 1);

        assert!(starting
            .iter()
            .any(|(shift, seed, terminal_only)| *shift == 1 && seed == "CACGT" && !terminal_only));
        assert!(starting
            .iter()
            .any(|(shift, seed, terminal_only)| *shift == 1 && seed == "CGCGT" && !terminal_only));
        assert!(starting
            .iter()
            .any(|(shift, _seed, terminal_only)| *shift > 1 && *terminal_only));
    }

    #[test]
    fn test_graph_cleaner_kmers_with_shift_precision_two_keeps_reverse_window_order() {
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTAC";
        let kmers = kmers_with_shift_n::<2>(seq, 33)
            .into_iter()
            .map(|kmer| kmer.to_kmer_string(33))
            .collect::<Vec<_>>();

        assert_eq!(kmers, vec![seq[1..34].to_string(), seq[0..33].to_string(),]);
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_pairs_falls_back_to_first_mate_tail() {
        let (mut graph, path) = graph_cleaner_long_pair_graph();
        let right_last = graph.segments[2].len() - 1;
        graph.segments[2].right_kmers[right_last].push(GfaKmerEvidence::from("CCC"));
        let mut paired = ReadHolder::new(true);
        paired.push_back_str("ACGCCCCCCCCCCCCCCCCCCCCCCCC");
        paired.push_back_str("CCCCCCCCCCCCCCCCCCCCCC");
        let mut reads = vec![[paired, ReadHolder::new(false)]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            3,
            0.0,
            false,
            false,
            1,
        );

        assert_eq!(
            cleaner.length_supported_by_pairs(&reads, &graph, &path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 3)
        );
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_prunes_unsupported_tail() {
        let (mut graph, _) = graph_cleaner_support_graph();
        graph.segments[0].forks[2] = GFA_LEFT_BRANCH;
        graph.segments[2].right_kmers[2].push(GfaKmerEvidence::from("CCC"));
        let mut graph_for_cleaner = graph.clone();
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("GTACCCC");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );
        let mut copies = GfaCopyInfo::new();
        let paths = graph.expand(0, 2, 0, 9, 20, true);
        assert_eq!(
            paths
                .iter()
                .map(|path| path.sequence(&graph))
                .collect::<Vec<_>>(),
            vec!["GTACGTA".to_string()]
        );
        let unsupported_path = paths
            .iter()
            .find(|path| path.sequence(&graph) == "GTACGTA")
            .expect("expected rightward support path");
        assert_eq!(
            cleaner.length_supported_by_reads(&reads, &graph, unsupported_path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 4)
        );

        let initial_gsize = graph.segments.len();
        let mut last_gsize = initial_gsize;
        let interrupted = cleaner.align_reads_support_pass(
            &reads,
            &mut graph,
            false,
            9,
            0,
            20,
            1,
            1,
            1,
            &mut copies,
            initial_gsize,
            &mut last_gsize,
        );

        assert!(!interrupted);
        assert!(!GfaPath::new(vec![0, 1, 2], 0, 2, 9).intact_path(&graph));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_reuses_not_supported_sequence_cache() {
        let (mut graph, _) = graph_cleaner_support_graph();
        graph.segments[0].forks[2] = GFA_LEFT_BRANCH;
        graph.segments[2].right_kmers[2].push(GfaKmerEvidence::from("CCC"));
        let mut dup_mid_segment = graph.segments[1].clone();
        dup_mid_segment.left_connections.clear();
        dup_mid_segment.right_connections.clear();
        let mut dup_right_segment = graph.segments[2].clone();
        dup_right_segment.left_connections.clear();
        dup_right_segment.right_connections.clear();
        let dup_mid = graph.push_segment_back(dup_mid_segment);
        let dup_right = graph.push_segment_back(dup_right_segment);
        graph.link_segments(0, dup_mid);
        graph.link_segments(dup_mid, dup_right);

        let paths = graph.expand(0, 2, 0, 9, 20, true);
        assert_eq!(
            paths
                .iter()
                .map(|path| path.sequence(&graph))
                .collect::<Vec<_>>(),
            vec!["GTACGTA".to_string(), "GTACGTA".to_string()]
        );

        let mut graph_for_cleaner = graph.clone();
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("GTACCCC");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );
        let mut copies = GfaCopyInfo::new();
        let initial_gsize = graph.segments.len();
        let mut last_gsize = initial_gsize;

        let interrupted = cleaner.align_reads_support_pass(
            &reads,
            &mut graph,
            false,
            9,
            0,
            20,
            1,
            1,
            1,
            &mut copies,
            initial_gsize,
            &mut last_gsize,
        );

        assert!(!interrupted);
        assert!(!GfaPath::new(vec![0, 1, 2], 0, 2, 9).intact_path(&graph));
        assert!(!GfaPath::new(vec![0, dup_mid, dup_right], 0, 2, 9).intact_path(&graph));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_keeps_supported_tail() {
        let (mut graph, _) = graph_cleaner_support_graph();
        graph.segments[0].forks[2] = GFA_LEFT_BRANCH;
        let mut graph_for_cleaner = graph.clone();
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("ACGTACGTA");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );
        let mut copies = GfaCopyInfo::new();

        let initial_gsize = graph.segments.len();
        let mut last_gsize = initial_gsize;
        let interrupted = cleaner.align_reads_support_pass(
            &reads,
            &mut graph,
            false,
            9,
            0,
            20,
            1,
            1,
            1,
            &mut copies,
            initial_gsize,
            &mut last_gsize,
        );

        assert!(!interrupted);
        assert!(!graph.segments[1].marked_for_erase);
        assert!(graph.segments[1].right_connections.contains(&2));
        assert!(graph.segments[2].left_connections.contains(&1));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_promotes_unchecked_copies() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        graph.push_segment_back(GfaSegment::new("ACG".chars().collect()));
        graph.push_segment_back(GfaSegment::new("ACG".chars().collect()));
        graph.segments[1].copy_of = Some(0);
        let mut graph_for_cleaner = graph.clone();
        let mut reads = Vec::<ReadPair>::new();
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );
        let mut copies = GfaCopyInfo::from([(0, (vec![1], Vec::new()))]);

        let initial_gsize = graph.segments.len();
        let mut last_gsize = initial_gsize;
        let interrupted = cleaner.align_reads_support_pass(
            &reads,
            &mut graph,
            false,
            3,
            0,
            20,
            1,
            1,
            1,
            &mut copies,
            initial_gsize,
            &mut last_gsize,
        );

        assert!(!interrupted);
        assert_eq!(copies, GfaCopyInfo::from([(0, (Vec::new(), vec![1]))]));
        assert!(graph.segments[0].left_check && graph.segments[0].right_check);
        assert!(graph.segments[1].left_check && graph.segments[1].right_check);
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_reduces_when_graph_doubles() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        for base in ["A", "C", "G", "T"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[2].marked_for_erase = true;
        let mut graph_for_cleaner = graph.clone();
        let mut reads = Vec::<ReadPair>::new();
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );
        let mut copies = GfaCopyInfo::new();
        let mut last_gsize = 1usize;

        let interrupted = cleaner.align_reads_support_pass(
            &reads,
            &mut graph,
            false,
            3,
            0,
            20,
            1,
            1,
            1,
            &mut copies,
            4,
            &mut last_gsize,
        );

        assert!(!interrupted);
        assert_eq!(last_gsize, 3);
        assert_eq!(
            graph
                .segments
                .iter()
                .map(GfaSegment::sequence_string)
                .collect::<Vec<_>>(),
            vec!["A", "C", "T"]
        );
    }

    #[test]
    fn test_graph_cleaner_align_reads_job_uses_target_min_len_for_reduce_graph() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        graph.push_segment_back(GfaSegment::new("ACGT".chars().collect()));
        let mut graph_for_cleaner = graph.clone();
        let mut reads = Vec::<ReadPair>::new();
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            true,
            1,
        );

        let filtered = cleaner.align_reads_job(&reads, graph, 3, 20, 1, 1, 1);

        assert_eq!(filtered.len(), 1);
        assert_eq!(filtered[0].segments.len(), 1);
        assert_eq!(filtered[0].segments[0].sequence_string(), "ACGT");
    }

    #[test]
    fn test_graph_cleaner_align_reads_same_pair_bubble_prunes_pair_only_path() {
        let mut graph = graph_cleaner_same_pair_right_bubble_graph();
        let mut graph_for_cleaner = graph.clone();
        let mut paired = ReadHolder::new(true);
        paired.push_back_str("ACG");
        paired.push_back_str("ACG");
        let mut reads = vec![[paired, ReadHolder::new(false)]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            false,
            1,
        );

        assert!(cleaner.path_kmer_has_exact_mate_pair("ACG".to_string()));
        assert!(!cleaner.path_kmer_has_exact_mate_pair("ATT".to_string()));

        cleaner.align_reads_same_pair_bubble_pass(&mut graph, 20);

        assert!(!graph.segments[0].right_connections.contains(&1));
        assert!(!graph.segments[1].left_connections.contains(&0));
        assert!(graph.segments[0].right_connections.contains(&2));
        assert!(graph.segments[2].left_connections.contains(&0));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_graph_cleaner_exact_mate_pair_uses_precision_two_lookup() {
        let kmer = "ACGTACGTACGTACGTACGTACGTACGTACGTA";
        let mut graph = graph_with_right_kmers("target1", kmer, &[(kmer, 32)]);
        let mut paired = ReadHolder::new(true);
        paired.push_back_str(kmer);
        paired.push_back_str(kmer);
        let mut reads = vec![[paired, ReadHolder::new(false)]];

        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph),
            &mut reads,
            33,
            0.0,
            false,
            false,
            1,
        );

        assert!(cleaner.path_kmer_has_exact_mate_pair(kmer.to_string()));
        assert!(
            !cleaner.path_kmer_has_exact_mate_pair("CGTACGTACGTACGTACGTACGTACGTACGTAC".to_string())
        );
    }

    #[test]
    fn test_graph_cleaner_align_reads_same_pair_bubble_prunes_left_pair_only_path() {
        let mut graph = graph_cleaner_same_pair_left_bubble_graph();
        let mut graph_for_cleaner = graph.clone();
        let mut paired = ReadHolder::new(true);
        paired.push_back_str("CGA");
        paired.push_back_str("CGA");
        let mut reads = vec![[paired, ReadHolder::new(false)]];
        let cleaner = GraphCleaner::new(
            std::slice::from_mut(&mut graph_for_cleaner),
            &mut reads,
            3,
            0.0,
            false,
            false,
            1,
        );

        assert!(cleaner.path_kmer_has_exact_mate_pair("CGA".to_string()));
        assert!(!cleaner.path_kmer_has_exact_mate_pair("TTA".to_string()));

        cleaner.align_reads_same_pair_bubble_pass(&mut graph, 20);

        assert!(!graph.segments[0].right_connections.contains(&2));
        assert!(!graph.segments[2].left_connections.contains(&0));
        assert!(graph.segments[1].right_connections.contains(&2));
        assert!(graph.segments[2].left_connections.contains(&1));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_graph_cleaner_align_colored_graphs_reindexes_each_color_chunk() {
        let graph0 = graph_with_right_kmers("target0", "ACG", &[("ACG", 2)]);
        let graph1 = graph_with_right_kmers("target1", "CCC", &[("CCC", 2)]);
        let graph2 = graph_with_right_kmers("target2", "TTA", &[("TTA", 2)]);
        let mut graphs = vec![graph0.clone(), graph1.clone(), graph2.clone()];
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("ACGAA");
        unpaired.push_back_str("TTACC");
        let mut reads = vec![[ReadHolder::new(true), unpaired]];
        let mut cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);

        let filtered = cleaner.align_colored_graphs(graphs, &reads, &BTreeMap::new(), 20, 1, 1, 1);

        assert_eq!(filtered.len(), 3);
        assert_eq!(filtered[0].target, "target0");
        assert_eq!(filtered[1].target, "target1");
        assert_eq!(filtered[2].target, "target2");
        assert!(cleaner
            .read_pos
            .get(&Kmer::from_kmer_str("TTA"))
            .is_some_and(|pos| pos.hits.iter().any(|hit| cleaner
                .index_to_read_with_reads(*hit, &reads)
                .is_some_and(|decoded| decoded.sequence == "TTA"))));
        assert_eq!(cleaner.selected_read_blocks.len(), 1);
        assert_eq!(
            cleaner.selected_read_blocks.get(0).map(|selected| (
                selected.holder,
                selected.side,
                selected.read
            )),
            Some((0, 1, 1))
        );
    }

    #[test]
    fn test_graph_cleaner_align_colored_graphs_runs_same_pair_pruning() {
        let mut graphs = vec![graph_cleaner_same_pair_right_bubble_graph()];
        let mut paired = ReadHolder::new(true);
        paired.push_back_str("ACG");
        paired.push_back_str("ACG");
        let mut unpaired = ReadHolder::new(false);
        unpaired.push_back_str("AATT");
        let mut reads = vec![[paired, unpaired]];
        let mut cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, false, 1);

        let filtered = cleaner.align_colored_graphs(graphs, &reads, &BTreeMap::new(), 20, 1, 1, 1);

        assert_eq!(filtered.len(), 2);
        for graph in &filtered {
            for (idx, segment) in graph.segments.iter().enumerate() {
                if segment.sequence_string() == "AA" {
                    assert!(!segment.right_connections.iter().any(|right| {
                        graph
                            .segments
                            .get(*right)
                            .is_some_and(|seg| seg.sequence_string() == "CG")
                    }));
                    assert!(graph
                        .segments
                        .get(idx)
                        .is_some_and(|seg| seg.sequence_string() == "AA"));
                }
            }
            assert!(graph.check_connections());
        }
    }

    #[derive(Default)]
    struct FakeDbGraph {
        kmer_len: usize,
        counts: HashMap<String, i32>,
        bins: Bins,
    }

    impl FakeDbGraph {
        fn new(kmer_len: usize, counts: impl IntoIterator<Item = (&'static str, i32)>) -> Self {
            Self {
                kmer_len,
                counts: counts
                    .into_iter()
                    .map(|(sequence, count)| (sequence.to_string(), count))
                    .collect(),
                bins: Vec::new(),
            }
        }
    }

    impl DBGraph for FakeDbGraph {
        type Node = String;

        fn get_node(&self, kmer: &Kmer) -> Self::Node {
            kmer.to_kmer_string(self.kmer_len)
        }

        fn abundance(&self, node: &Self::Node) -> i32 {
            *self.counts.get(node).unwrap_or(&0)
        }

        fn get_node_kmer(&self, node: &Self::Node) -> Kmer {
            Kmer::from_kmer_str(node)
        }

        fn get_node_seq(&self, node: &Self::Node) -> String {
            node.clone()
        }

        fn get_node_successors(&self, _node: &Self::Node) -> Vec<Successor<Self::Node>> {
            Vec::new()
        }

        fn kmer_len(&self) -> usize {
            self.kmer_len
        }

        fn graph_size(&self) -> usize {
            self.counts.len()
        }

        fn graph_is_stranded(&self) -> bool {
            false
        }

        fn get_bins(&self) -> &Bins {
            &self.bins
        }

        fn average_count(&self) -> f64 {
            0.0
        }
    }

    #[test]
    fn test_write_gfa_basic() {
        let mut c1 = ContigSequence::new();
        c1.insert_new_chunk_with("ACGTACGTACGTACGTACGTACGT".chars().collect());
        let mut c2 = ContigSequence::new();
        c2.insert_new_chunk_with("TTTTTTTTTTTTTTTTTTTTTTTT".chars().collect());

        let mut output = Vec::new();
        write_gfa(&mut output, &[c1, c2], 10).unwrap();
        let result = String::from_utf8(output).unwrap();

        assert!(result.contains("H\tVN:Z:1.0"));
        assert!(result.contains("S\tContig_1"));
        assert!(result.contains("S\tContig_2"));
    }

    #[test]
    fn test_gfa_segment_comparison_uses_sequence_only() {
        let mut left = GfaSegment::new("ACG".chars().collect());
        let mut right = GfaSegment::new("ACG".chars().collect());
        left.left_connections = vec![1];
        left.kmer_count = 10;
        right.right_connections = vec![2, 3];
        right.kmer_count = 1;

        assert_eq!(left, right);

        right.seq = "ACT".chars().collect();
        assert!(left < right);
    }

    #[test]
    fn test_gfa_segment_connection_helpers_and_hash_key() {
        let mut segment = GfaSegment::new("A".chars().collect());
        assert_eq!(segment.left_connections_num(), 0);
        assert!(!segment.left_single());
        assert!(!segment.left_fork());
        segment.left_connections = vec![3];
        assert!(segment.left_single());
        segment.left_connections.push(4);
        assert!(segment.left_fork());
        assert_eq!(segment.left_connections_num(), 2);

        segment.right_connections = vec![5, 6];
        assert!(segment.right_fork());
        assert!(!segment.right_single());
        assert_eq!(segment.right_connections_num(), 2);
        assert_eq!(segment.hash(7), 7);
        segment.copy_of = Some(2);
        assert_eq!(segment.hash(7), 2);
    }

    #[test]
    fn test_gfa_kmer_evidence_precision_two_roundtrips_inline_words() {
        let kmer_len = 33;
        let first = format!("{}C", "A".repeat(kmer_len - 1));
        let second = format!("{}G", "A".repeat(kmer_len - 1));
        let evidence = GfaKmerEvidence::from(first.clone());

        assert_eq!(evidence.to_kmer_string(kmer_len), first);
        assert_eq!(
            evidence.to_kmer(kmer_len),
            Kmer::from_kmer_str(&first),
            "inline GFA evidence must reconstruct the runtime API key exactly"
        );
        assert_eq!(
            evidence.to_kmer_n::<2>(),
            Some(KmerN::<2>::from_kmer_str(&first)),
            "precision-2 evidence should convert directly to compact KmerN"
        );
        assert_eq!(
            GfaKmerEvidence::from_kmer_n(KmerN::<2>::from_kmer_str(&first)),
            evidence,
            "compact precision-2 evidence construction should avoid runtime Kmer roundtrip"
        );
        assert_eq!(evidence.to_kmer_n::<1>(), None);

        let mut evidence_list = vec![GfaKmerEvidence::from(second), evidence];
        evidence_list.sort();
        assert_eq!(evidence_list[0].to_kmer_string(kmer_len), first);
    }

    #[test]
    fn test_gfa_segment_reverse_complement_swaps_sides() {
        let mut segment = GfaSegment::new("AAGT".chars().collect());
        segment.left_connections = vec![1, 2];
        segment.right_connections = vec![3];
        segment.left_kmer_count = 4;
        segment.right_kmer_count = 5;
        segment.left_len = 6;
        segment.right_len = 7;
        segment.left_check = true;
        segment.right_check = false;

        segment.reverse_complement(3);

        assert_eq!(segment.sequence_string(), "ACTT");
        assert_eq!(segment.left_connections, vec![3]);
        assert_eq!(segment.right_connections, vec![1, 2]);
        assert_eq!(segment.left_kmer_count, 5);
        assert_eq!(segment.right_kmer_count, 4);
        assert_eq!(segment.left_len, 7);
        assert_eq!(segment.right_len, 6);
        assert!(!segment.left_check);
        assert!(segment.right_check);
    }

    #[test]
    fn test_gfa_segment_pop_base_rows_moves_evidence_with_base() {
        let mut segment = GfaSegment::new("ACG".chars().collect());
        segment.forks = vec![1, 2, 3];
        segment.left_kmers = vec![
            vec![GfaKmerEvidence::from("AAA")],
            vec![GfaKmerEvidence::from("CCC")],
            vec![],
        ];
        segment.right_kmers = vec![
            vec![],
            vec![GfaKmerEvidence::from("CGG")],
            vec![GfaKmerEvidence::from("GGG")],
        ];

        assert_eq!(segment.pop_front_base_row(), Some('A'));
        assert_eq!(segment.sequence_string(), "CG");
        assert_eq!(segment.forks, vec![2, 3]);
        assert_eq!(segment.left_kmers, vec![vec!["CCC".to_string()], vec![]]);
        assert_eq!(
            segment.right_kmers,
            vec![vec!["CGG".to_string()], vec!["GGG".to_string()]]
        );

        assert_eq!(segment.pop_back_base_row(), Some('G'));
        assert_eq!(segment.sequence_string(), "C");
        assert_eq!(segment.forks, vec![2]);
        assert_eq!(segment.left_kmers, vec![vec!["CCC".to_string()]]);
        assert_eq!(segment.right_kmers, vec![vec!["CGG".to_string()]]);
    }

    #[test]
    fn test_gfa_path_walks_across_segments_and_reports_ends() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("AAC".chars().collect()));
        graph.segments.push(GfaSegment::new("GT".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("TTA".chars().collect()));
        let mut path = GfaPath::new(vec![0, 1, 2], 1, 1, 6);

        assert_eq!(path.current_position(), Some(GfaPosition::new(0, 1)));
        assert_eq!(path.sequence(&graph), "ACGTTT");
        assert_eq!(path.length(), 6);
        assert_eq!(path.left_end(), Some(GfaPosition::new(0, 1)));
        assert_eq!(path.right_end(), Some(GfaPosition::new(2, 1)));

        assert_eq!(path.step_right(&graph), Some(GfaPosition::new(0, 2)));
        assert_eq!(path.step_right(&graph), Some(GfaPosition::new(1, 0)));
        assert_eq!(path.jump_to_right_end(), Some(GfaPosition::new(2, 1)));
        assert_eq!(path.step_right(&graph), None);
        assert_eq!(path.jump_to_left_end(), Some(GfaPosition::new(0, 1)));
        assert_eq!(path.step_left(&graph), None);
    }

    #[test]
    fn test_gfa_path_clip_right_and_left_update_current_position() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("AAC".chars().collect()));
        graph.segments.push(GfaSegment::new("GT".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("TTA".chars().collect()));
        let mut path = GfaPath::new(vec![0, 1, 2], 1, 2, 7);

        path.jump_to_right_end();
        path.clip_right(&graph, 4);
        assert_eq!(path.segments, vec![0, 1]);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 3);
        assert_eq!(path.current_position(), Some(GfaPosition::new(1, 0)));
        assert_eq!(path.sequence(&graph), "ACG");

        path.jump_to_left_end();
        path.clip_left(&graph, 2);
        assert_eq!(path.segments, vec![1]);
        assert_eq!(path.left, 0);
        assert_eq!(path.length(), 1);
        assert_eq!(path.current_position(), Some(GfaPosition::new(1, 0)));
        assert_eq!(path.sequence(&graph), "G");
    }

    #[test]
    fn test_gfa_path_intact_and_copy_aware_equivalence() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[2].copy_of = Some(1);

        let path = GfaPath::new(vec![0, 1], 0, 0, 2);
        assert!(path.intact_path(&graph));
        assert!(!GfaPath::new(vec![0, 2], 0, 0, 2).intact_path(&graph));

        let copy_path = GfaPath::new(vec![0, 2], 0, 0, 2);
        assert!(path.equivalent(&copy_path, &graph));
        assert_eq!(path.hash(&graph), copy_path.hash(&graph));
    }

    #[test]
    fn test_gfa_graph_accessors_and_k_signature_subset() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 21);
        assert_eq!(graph.target, "target1");
        assert_eq!(graph.kmer_len, 21);

        graph.k_signature_mut().extend([2, 5, 5, 9]);
        *graph.score_mut() = 7;
        *graph.id_mut() = 11;
        *graph.sentinel_mut() = 1;
        *graph.size() = 3;
        graph.max_num = 42;

        assert_eq!(graph.k_signature(), &[2, 5, 5, 9]);
        assert_eq!(graph.score(), 7);
        assert_eq!(graph.id, 11);
        assert_eq!(graph.sentinel(), 1);
        assert_eq!(graph.size, 3);
        assert_eq!(graph.max_num(), 42);

        let mut other = GfaGraph::new();
        other.k_signature = vec![1, 2, 5, 5, 9, 10];
        assert!(graph.is_subgraph_of(&other));

        other.k_signature = vec![1, 2, 5, 9, 10];
        assert!(!graph.is_subgraph_of(&other));
    }

    #[test]
    fn test_gfa_graph_reverse_complement_reverses_each_segment_only() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("ACG".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("TTA".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[0].forks[0] = GFA_LEFT_FORK;

        graph.reverse_complement();

        assert_eq!(graph.segments[0].sequence_string(), "CGT");
        assert_eq!(graph.segments[1].sequence_string(), "TAA");
        assert_eq!(graph.segments[0].left_connections, vec![1]);
        assert_eq!(graph.segments[1].right_connections, vec![0]);
        assert_eq!(graph.segments[0].forks[2], GFA_LEFT_FORK);
    }

    #[test]
    fn test_gfa_recalculate_copy_info_drops_erased_copies_and_empty_entries() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[1].copy_of = Some(0);
        graph.segments[2].copy_of = Some(0);
        graph.segments[3].copy_of = Some(0);

        let mut copies = GfaCopyInfo::from([(0, (vec![1, 2], vec![3]))]);
        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([2, 3]));

        assert_eq!(copies, GfaCopyInfo::from([(0, (vec![1], vec![]))]));
        assert_eq!(graph.segments[1].copy_of, Some(0));

        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([1]));

        assert!(copies.is_empty());
    }

    #[test]
    fn test_gfa_recalculate_copy_info_promotes_surviving_copy_when_original_erased() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[1].copy_of = Some(0);
        graph.segments[2].copy_of = Some(0);
        graph.segments[3].copy_of = Some(0);

        let mut copies = GfaCopyInfo::from([(0, (vec![1], vec![2, 3]))]);
        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([0]));

        assert_eq!(copies, GfaCopyInfo::from([(1, (vec![], vec![2, 3]))]));
        assert_eq!(graph.segments[1].copy_of, None);
        assert_eq!(graph.segments[2].copy_of, Some(1));
        assert_eq!(graph.segments[3].copy_of, Some(1));
    }

    #[test]
    fn test_gfa_reduce_graph_removes_marked_segments_and_remaps_copies_and_cursor() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 3);
        graph.segments[2].copy_of = Some(1);
        graph.segments[3].copy_of = Some(1);
        graph.segments[0].marked_for_erase = true;
        let mut copies = GfaCopyInfo::from([(1, (vec![2], vec![3]))]);

        let next = graph.reduce_graph(0, &mut copies, 2);

        assert_eq!(next, 1);
        assert_eq!(
            graph
                .segments
                .iter()
                .map(GfaSegment::sequence_string)
                .collect::<Vec<_>>(),
            vec!["C", "G", "T"]
        );
        assert_eq!(graph.segments[1].copy_of, Some(0));
        assert_eq!(graph.segments[2].copy_of, Some(0));
        assert_eq!(copies, GfaCopyInfo::from([(0, (vec![1], vec![2]))]));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_split_inlets_before_clip_to_right_copies_left_inlet_subpath() {
        let mut graph = GfaGraph::new();
        for base in ["A", "B", "C", "D", "X"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 3);
        graph.link_segments(4, 1);
        let path = GfaPath::new(vec![0, 1, 2, 3], 0, 0, 4);
        let mut copies = GfaCopyInfo::new();

        graph.split_inlets_before_clip(&path, true, &mut copies);

        assert_eq!(graph.segments.len(), 7);
        assert_eq!(graph.segments[5].sequence_string(), "B");
        assert_eq!(graph.segments[6].sequence_string(), "C");
        assert_eq!(graph.segments[5].copy_of, Some(1));
        assert_eq!(graph.segments[6].copy_of, Some(2));
        assert_eq!(
            copies,
            GfaCopyInfo::from([(1, (vec![5], vec![])), (2, (vec![6], vec![]))])
        );

        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[1].left_connections, vec![0]);
        assert_eq!(graph.segments[4].right_connections, vec![5]);
        assert_eq!(graph.segments[5].left_connections, vec![4]);
        assert_eq!(graph.segments[5].right_connections, vec![6]);
        assert_eq!(graph.segments[6].left_connections, vec![5]);
        assert_eq!(graph.segments[6].right_connections, vec![3]);
        assert!(graph.segments[3].left_connections.contains(&2));
        assert!(graph.segments[3].left_connections.contains(&6));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_split_inlets_before_clip_to_left_copies_right_inlet_subpath() {
        let mut graph = GfaGraph::new();
        for base in ["A", "B", "C", "D", "X"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 3);
        graph.link_segments(2, 4);
        let path = GfaPath::new(vec![0, 1, 2, 3], 0, 0, 4);
        let mut copies = GfaCopyInfo::new();

        graph.split_inlets_before_clip(&path, false, &mut copies);

        assert_eq!(graph.segments.len(), 7);
        assert_eq!(graph.segments[5].sequence_string(), "B");
        assert_eq!(graph.segments[6].sequence_string(), "C");
        assert_eq!(graph.segments[5].copy_of, Some(1));
        assert_eq!(graph.segments[6].copy_of, Some(2));
        assert_eq!(
            copies,
            GfaCopyInfo::from([(1, (vec![5], vec![])), (2, (vec![6], vec![]))])
        );

        assert!(graph.segments[0].right_connections.contains(&1));
        assert!(graph.segments[0].right_connections.contains(&5));
        assert_eq!(graph.segments[5].left_connections, vec![0]);
        assert_eq!(graph.segments[5].right_connections, vec![6]);
        assert_eq!(graph.segments[6].left_connections, vec![5]);
        assert_eq!(graph.segments[6].right_connections, vec![4]);
        assert_eq!(graph.segments[4].left_connections, vec![6]);
        assert_eq!(graph.segments[2].right_connections, vec![3]);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_path_to_right_marks_simple_internal_tail() {
        let mut graph = GfaGraph::new();
        for base in ["A", "B", "C", "D"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 3);
        let mut path = GfaPath::new(vec![0, 1, 2, 3], 0, 0, 4);
        let mut copies = GfaCopyInfo::new();

        graph.remove_path(&mut path, true, &mut copies);

        assert_eq!(path.segments, vec![0]);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 1);
        assert!(graph.segments[1].marked_for_erase);
        assert!(graph.segments[2].marked_for_erase);
        assert!(graph.segments[1].left_connections.is_empty());
        assert!(graph.segments[1].right_connections.is_empty());
        assert!(graph.segments[2].left_connections.is_empty());
        assert!(graph.segments[2].right_connections.is_empty());
        assert!(graph.segments[0].right_connections.is_empty());
        assert!(graph.segments[3].left_connections.is_empty());
        assert!(copies.is_empty());
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_path_to_left_marks_simple_internal_head() {
        let mut graph = GfaGraph::new();
        for base in ["A", "B", "C", "D"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 3);
        let mut path = GfaPath::new(vec![0, 1, 2, 3], 0, 0, 4);
        path.jump_to_right_end();
        let mut copies = GfaCopyInfo::new();

        graph.remove_path(&mut path, false, &mut copies);

        assert_eq!(path.segments, vec![3]);
        assert_eq!(path.left, 0);
        assert_eq!(path.length(), 1);
        assert!(graph.segments[1].marked_for_erase);
        assert!(graph.segments[2].marked_for_erase);
        assert!(graph.segments[0].right_connections.is_empty());
        assert!(graph.segments[3].left_connections.is_empty());
        assert!(copies.is_empty());
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_expand_to_max_uses_cpp_right_and_left_tie_breaks() {
        let mut graph = GfaGraph::new();
        for base in ["S", "B", "A", "L", "AA", "T"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 5);
        graph.link_segments(2, 5);
        graph.link_segments(3, 0);
        graph.link_segments(4, 0);

        graph.segments[1].kmer_count = 4;
        graph.segments[1].right_kmer_count = 1;
        graph.segments[1].right_len = 10;
        graph.segments[2].kmer_count = 5;
        graph.segments[2].right_kmer_count = 1;
        graph.segments[2].right_len = 1;

        graph.segments[3].kmer_count = 3;
        graph.segments[3].left_kmer_count = 2;
        graph.segments[3].left_len = 1;
        graph.segments[4].kmer_count = 3;
        graph.segments[4].left_kmer_count = 2;
        graph.segments[4].left_len = 4;

        let path = graph.expand_to_max(0).unwrap();

        assert_eq!(path.segments, vec![4, 0, 2, 5]);
        assert_eq!(path.sequence(&graph), "AASAT");
        assert_eq!(path.left, 0);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 5);
        assert_eq!(path.current_position(), Some(GfaPosition::new(4, 0)));
    }

    #[test]
    fn test_gfa_expand_edge_to_max_starts_with_edge_and_prefers_lexical_tie() {
        let mut graph = GfaGraph::new();
        for base in ["L", "R", "C", "A"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(1, 3);
        graph.segments[2].kmer_count = 7;
        graph.segments[3].kmer_count = 7;

        let path = graph.expand_edge_to_max(0, 1).unwrap();

        assert_eq!(path.segments, vec![0, 1, 3]);
        assert_eq!(path.sequence(&graph), "LRA");
        assert_eq!(path.length(), 3);
        assert_eq!(path.current_position(), Some(GfaPosition::new(0, 0)));
    }

    #[test]
    fn test_gfa_expand_to_fork_right_keeps_paths_ending_at_left_forks() {
        let mut graph = GfaGraph::new();
        for base in ["S", "A", "B", "F", "D"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 4);
        graph.link_segments(4, 3);
        graph.link_segments(2, 3);
        graph.link_segments(1, 4);

        let mut paths = graph.expand_to_fork(0, true, 20);
        paths.sort_by_key(|path| path.sequence(&graph));

        assert_eq!(paths.len(), 4);
        assert_eq!(
            paths
                .iter()
                .map(|path| path.sequence(&graph))
                .collect::<Vec<_>>(),
            vec!["SAD", "SAF", "SBD", "SBF"]
        );
        for path in paths {
            assert_eq!(path.current_position(), Some(GfaPosition::new(0, 0)));
            assert_eq!(path.left, 0);
            assert_eq!(path.right, 0);
            assert_eq!(path.length() as usize, path.sequence(&graph).len());
            assert!(graph.segments[*path.segments.last().unwrap()].left_fork());
        }
    }

    #[test]
    fn test_gfa_expand_to_fork_left_keeps_paths_starting_at_right_forks() {
        let mut graph = GfaGraph::new();
        for base in ["F", "A", "B", "S", "D"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        graph.link_segments(0, 4);
        graph.link_segments(4, 2);
        graph.link_segments(4, 3);

        let mut paths = graph.expand_to_fork(3, false, 20);
        paths.sort_by_key(|path| path.sequence(&graph));

        assert_eq!(paths.len(), 4);
        assert_eq!(
            paths
                .iter()
                .map(|path| path.sequence(&graph))
                .collect::<Vec<_>>(),
            vec!["DBS", "DS", "FAS", "FBS"]
        );
        for path in paths {
            assert_eq!(path.current_position(), Some(GfaPosition::new(3, 0)));
            assert_eq!(path.left, 0);
            assert_eq!(path.right, 0);
            assert_eq!(path.length() as usize, path.sequence(&graph).len());
            assert!(graph.segments[path.segments[0]].right_fork());
        }
    }

    #[test]
    fn test_gfa_expand_bounds_left_and_right_over_branching_paths() {
        let mut graph = GfaGraph::new();
        for base in ["ABCDE", "FGH", "IJKL", "XY", "ZQ"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(3, 0);
        graph.link_segments(4, 0);

        let mut paths = graph.expand(0, 2, 4, 5, usize::MAX, false);
        paths.sort_by_key(|path| path.sequence(&graph));

        assert_eq!(
            paths
                .iter()
                .map(|path| path.sequence(&graph))
                .collect::<Vec<_>>(),
            vec!["XYABCDEFGH", "XYABCDEIJK", "ZQABCDEFGH", "ZQABCDEIJK"]
        );
        let first_path = paths
            .iter()
            .find(|path| path.segments == vec![3, 0, 1])
            .expect("left and right expanded path");
        assert_eq!(first_path.left, 0);
        assert_eq!(first_path.right, 2);
        assert_eq!(first_path.current_position(), Some(GfaPosition::new(0, 2)));
    }

    #[test]
    fn test_gfa_expand_repeat_check_skips_full_cyclical_cycle() {
        let mut graph = GfaGraph::new();
        for base in ["A", "B", "C"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(1, 2);
        graph.link_segments(2, 1);
        for segment in &mut graph.segments {
            segment.cyclical = true;
        }

        let without_check = graph.expand(0, 0, 0, 5, usize::MAX, false);
        let with_check = graph.expand(0, 0, 0, 5, usize::MAX, true);

        assert!(without_check
            .iter()
            .any(|path| path.segments == vec![0, 1, 2, 1, 2, 1]));
        assert_eq!(with_check.len(), 1);
        assert_eq!(with_check[0].segments, vec![0, 1, 2]);
        assert_eq!(with_check[0].sequence(&graph), "ABC");
    }

    #[test]
    fn test_gfa_remove_redundant_paths_from_left_end_unlinks_duplicate_route() {
        let mut graph = GfaGraph::new();
        for base in ["S", "A", "A", "T"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);

        graph.remove_redundant_paths(20);

        assert_eq!(graph.segments[3].left_connections.len(), 1);
        assert_eq!(graph.segments[0].right_connections.len(), 1);
        let survivor = graph.segments[3].left_connections[0];
        assert!(survivor == 1 || survivor == 2);
        let removed = if survivor == 1 { 2 } else { 1 };
        assert_eq!(graph.segments[0].right_connections[0], survivor);
        assert!(!graph.segments[0].right_connections.contains(&removed));
        assert!(!graph.segments[removed].right_connections.contains(&3));
    }

    #[test]
    fn test_gfa_remove_redundant_paths_from_right_end_unlinks_duplicate_route() {
        let mut graph = GfaGraph::new();
        for base in ["F", "A", "A", "E"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);

        graph.remove_redundant_paths(20);

        assert_eq!(graph.segments[0].right_connections.len(), 1);
        assert_eq!(graph.segments[3].left_connections.len(), 1);
        let survivor = graph.segments[0].right_connections[0];
        assert!(survivor == 1 || survivor == 2);
        let removed = if survivor == 1 { 2 } else { 1 };
        assert_eq!(graph.segments[3].left_connections[0], survivor);
        assert!(!graph.segments[3].left_connections.contains(&removed));
        assert!(!graph.segments[removed].left_connections.contains(&0));
    }

    #[test]
    fn test_gfa_cut_to_chunks_splits_internal_right_fork() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("L".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("ABCD".chars().collect()));
        graph.segments.push(GfaSegment::new("R".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[1].forks[1] = GFA_RIGHT_FORK;

        graph.cut_to_chunks();

        assert_eq!(graph.segments[0].sequence_string(), "AB");
        assert_eq!(graph.segments[2].sequence_string(), "CD");
        assert_eq!(graph.segments[1].right_connections, vec![0]);
        assert_eq!(graph.segments[0].left_connections, vec![1]);
        assert_eq!(graph.segments[0].right_connections, vec![2]);
        assert_eq!(graph.segments[2].left_connections, vec![0]);
        assert_eq!(graph.segments[2].right_connections, vec![3]);
        assert_eq!(graph.segments[3].left_connections, vec![2]);
        assert_ne!(graph.segments[2].forks[0] & GFA_RIGHT_BRANCH, 0);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_normalizes_missing_kmer_evidence_before_split() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("L".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("ABCD".chars().collect()));
        graph.segments.push(GfaSegment::new("R".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[1].forks[1] = GFA_RIGHT_FORK;
        graph.segments[1].left_kmers.clear();
        graph.segments[1].right_kmers.clear();

        graph.cut_to_chunks();

        assert_eq!(graph.segments[0].sequence_string(), "AB");
        assert_eq!(graph.segments[2].sequence_string(), "CD");
        assert_eq!(graph.segments[0].left_kmers.len(), 2);
        assert_eq!(graph.segments[2].right_kmers.len(), 2);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_splits_internal_left_fork() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("L".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("ABCD".chars().collect()));
        graph.segments.push(GfaSegment::new("R".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[1].forks[2] = GFA_LEFT_FORK;

        graph.cut_to_chunks();

        assert_eq!(graph.segments[0].sequence_string(), "AB");
        assert_eq!(graph.segments[2].sequence_string(), "CD");
        assert_eq!(graph.segments[1].right_connections, vec![0]);
        assert_eq!(graph.segments[0].left_connections, vec![1]);
        assert_eq!(graph.segments[0].right_connections, vec![2]);
        assert_eq!(graph.segments[2].left_connections, vec![0]);
        assert_ne!(graph.segments[0].forks[1] & GFA_LEFT_BRANCH, 0);
        assert_ne!(graph.segments[2].forks[0] & GFA_LEFT_FORK, 0);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_propagates_terminal_branch_flags() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("AA".chars().collect()));
        graph.segments.push(GfaSegment::new("CC".chars().collect()));
        graph.segments.push(GfaSegment::new("GG".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[1].forks[0] = GFA_LEFT_FORK;
        graph.segments[1].forks[1] = GFA_RIGHT_FORK;

        graph.cut_to_chunks();

        assert_ne!(graph.segments[0].forks[1] & GFA_LEFT_BRANCH, 0);
        assert_ne!(graph.segments[2].forks[0] & GFA_RIGHT_BRANCH, 0);
        assert_eq!(graph.segments.len(), 3);
    }

    #[test]
    fn test_gfa_chain_lengths_and_group_split() {
        let mut graph = GfaGraph {
            target: "target1".to_string(),
            kmer_len: 3,
            ..GfaGraph::new()
        };
        graph.segments.push(GfaSegment::new(vec!['A', 'C', 'G']));
        graph.segments.push(GfaSegment::new(vec!['G', 'T']));
        graph
            .segments
            .push(GfaSegment::new(vec!['T', 'T', 'T', 'T']));
        graph.segments[0].right_connections = vec![1, 1];
        graph.segments[1].left_connections = vec![0, 0];

        graph.merge_redundant_links();
        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[1].left_connections, vec![0]);
        assert_eq!(graph.segments[1].left_len, 3);
        assert_eq!(graph.segments[0].right_len, 2);

        assert_eq!(graph.assign_group_number(), 2);
        assert_eq!(graph.segments[0].group, graph.segments[1].group);
        assert_ne!(graph.segments[0].group, graph.segments[2].group);

        let groups = graph.split_groups();
        assert_eq!(groups.len(), 2);
        assert!(groups.iter().any(|group| group.segments.len() == 2));
        assert!(groups.iter().any(|group| group.segments.len() == 1));
    }

    #[test]
    fn test_gfa_split_groups_into_moves_segments_and_uses_cpp_group_order() {
        let mut graph = GfaGraph {
            target: "target1".to_string(),
            kmer_len: 3,
            k_signature: vec![11, 22],
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("AAA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("CCC".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("AAT".chars().collect()));
        graph.segments[0].group = 1;
        graph.segments[1].group = 2;
        graph.segments[2].group = 1;
        graph.segments[0].right_connections = vec![2, 1];
        graph.segments[2].left_connections = vec![0];
        graph.size = graph.segments.len();

        let groups = graph.split_groups_into();

        assert_eq!(groups.len(), 2);
        assert_eq!(
            groups
                .iter()
                .map(|group| group.segments[0].sequence_string())
                .collect::<Vec<_>>(),
            vec!["CCC", "AAA"],
            "C++ SplitGroups emplace_fronts newly discovered groups"
        );
        assert_eq!(groups[1].segments.len(), 2);
        assert_eq!(groups[1].segments[0].right_connections, vec![1]);
        assert_eq!(groups[1].segments[1].left_connections, vec![0]);
        assert_eq!(groups[1].target, "target1");
        assert_eq!(groups[1].k_signature, vec![11, 22]);
    }

    #[test]
    fn test_gfa_trim_groups_and_score_graph() {
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("ACGT".chars().collect()));
        graph.segments.push(GfaSegment::new("AA".chars().collect()));
        graph.assign_group_number();
        graph.calculate_chain_length();

        graph.trim_groups(0.0, 3);

        assert_eq!(graph.segments.len(), 1);
        let words = HashSet::from([encode_test_word("AC"), encode_test_word("CG")]);
        graph.score_graph(&words, 2);
        assert_eq!(graph.score, 2);
    }

    #[test]
    fn test_gfa_remove_short_chains_marks_and_detaches() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("AA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("CCCC".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];

        assert_eq!(graph.remove_short_chains(3, true), 4);

        assert!(graph.segments[0].marked_for_erase);
        assert!(graph.segments[0].right_connections.is_empty());
        assert!(graph.segments[1].left_connections.is_empty());
        assert!(!graph.segments[1].marked_for_erase);
    }

    #[test]
    fn test_gfa_remove_short_chains_removes_and_remaps() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("AA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("CCCC".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];

        assert_eq!(graph.remove_short_chains(3, false), 4);

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "CCCC");
        assert!(graph.segments[0].left_connections.is_empty());
    }

    #[test]
    fn test_gfa_check_connections_requires_single_reciprocal_links() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("A".chars().collect()));
        graph.segments.push(GfaSegment::new("C".chars().collect()));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        assert!(graph.check_connections());

        graph.segments[1].left_connections.push(0);
        assert!(!graph.check_connections());

        graph.segments[1].left_connections = vec![0];
        graph.segments[0].right_connections = vec![2];
        assert!(!graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_segment_detaches_and_remaps_links_and_copy() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];
        graph.segments[2].copy_of = Some(1);

        let removed = graph.remove_segment(0).unwrap();

        assert_eq!(removed.sequence_string(), "A");
        assert_eq!(graph.segments.len(), 2);
        assert!(graph.segments[0].left_connections.is_empty());
        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[1].left_connections, vec![0]);
        assert_eq!(graph.segments[1].copy_of, Some(0));
    }

    #[test]
    fn test_gfa_push_segment_back_assigns_increasing_numbers() {
        let mut graph = GfaGraph::new();
        let first_idx = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let second_idx = graph.push_segment_back(GfaSegment::new("C".chars().collect()));

        assert_eq!(first_idx, 0);
        assert_eq!(second_idx, 1);
        assert_eq!(graph.max_num, 2);
        assert_eq!(graph.segments[0].num, 1);
        assert_eq!(graph.segments[1].num, 2);
    }

    #[test]
    fn test_gfa_push_segment_front_remaps_existing_indices() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C"] {
            graph.push_segment_back(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].copy_of = Some(0);

        let mut inserted = GfaSegment::new("T".chars().collect());
        inserted.right_connections = vec![0];
        inserted.copy_of = Some(1);
        let inserted_idx = graph.push_segment_front(inserted);

        assert_eq!(inserted_idx, 0);
        assert_eq!(graph.max_num, 3);
        assert_eq!(graph.segments[0].num, 3);
        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[0].copy_of, Some(2));
        assert_eq!(graph.segments[1].right_connections, vec![2]);
        assert_eq!(graph.segments[2].left_connections, vec![1]);
        assert_eq!(graph.segments[2].copy_of, Some(1));
    }

    #[test]
    fn test_gfa_extend_to_first_fork_extends_unambiguous_right_end() {
        let kmers = gfa_kmer_count(3, &[("AAA", 5), ("AAT", 5), ("ATC", 5)]);
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut segment = GfaSegment::new("AAA".chars().collect());
        segment.right_kmers[2].push(GfaKmerEvidence::from("AAA"));
        graph.push_segment_back(segment);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        assert_eq!(graph.segments[0].sequence_string(), "AAATC");
        assert_eq!(graph.segments[0].right_kmers[3], vec!["AAT"]);
        assert_eq!(graph.segments[0].right_kmers[4], vec!["ATC"]);
        assert!(graph.segments[0].right_connections.is_empty());
    }

    #[test]
    fn test_gfa_extend_to_first_fork_precision_two_uses_compact_successors() {
        let kmer_len = 33;
        let start = "A".repeat(kmer_len);
        let next = format!("{}C", "A".repeat(kmer_len - 1));
        let final_kmer = format!("{}CG", "A".repeat(kmer_len - 2));
        let kmers = gfa_kmer_count(kmer_len, &[(&start, 5), (&next, 5), (&final_kmer, 5)]);
        let mut graph = GfaGraph::new_with_target("target1".to_string(), kmer_len);
        let mut segment = GfaSegment::new(start.chars().collect());
        segment.right_kmers[kmer_len - 1].push(GfaKmerEvidence::from(start.clone()));
        graph.push_segment_back(segment);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        assert_eq!(graph.segments[0].sequence_string(), format!("{}CG", start));
        assert_eq!(
            graph.segments[0].right_kmers[kmer_len],
            vec![GfaKmerEvidence::from(next)]
        );
        assert_eq!(
            graph.segments[0].right_kmers[kmer_len + 1],
            vec![GfaKmerEvidence::from(final_kmer)]
        );
    }

    #[test]
    fn test_gfa_extend_to_first_fork_uses_path_spanning_right_terminal_kmer() {
        let kmers = gfa_kmer_count(3, &[("AAA", 5), ("AAT", 5), ("ATC", 5)]);
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut left = GfaSegment::new("AA".chars().collect());
        left.right_kmers[1].push(GfaKmerEvidence::from("AAA"));
        let mut terminal = GfaSegment::new("A".chars().collect());
        terminal.right_kmers[0].push(GfaKmerEvidence::from("AAA"));
        graph.push_segment_back(left);
        graph.push_segment_back(terminal);
        graph.link_segments(0, 1);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        assert_eq!(graph.segments[0].sequence_string(), "AA");
        assert_eq!(graph.segments[1].sequence_string(), "ATC");
        assert_eq!(graph.segments[1].right_kmers[1], vec!["AAT"]);
        assert_eq!(graph.segments[1].right_kmers[2], vec!["ATC"]);
        assert!(graph.segments[1].right_connections.is_empty());
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_extend_to_first_fork_splits_and_links_right_collision() {
        let kmers = gfa_kmer_count(3, &[("AAA", 5), ("AAT", 5), ("ATC", 5)]);
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut first = GfaSegment::new("AAA".chars().collect());
        first.right_kmers[2].push(GfaKmerEvidence::from("AAA"));
        let mut second = GfaSegment::new("AAA".chars().collect());
        second.right_kmers[2].push(GfaKmerEvidence::from("AAA"));
        graph.push_segment_back(first);
        graph.push_segment_back(second);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        assert_eq!(graph.segments[0].sequence_string(), "AAAT");
        assert_eq!(graph.segments[1].sequence_string(), "AAAT");
        assert_eq!(graph.segments[2].sequence_string(), "C");
        assert!(graph.segments[0].right_connections.contains(&2));
        assert!(graph.segments[1].right_connections.contains(&2));
        assert!(graph.segments[2].left_connections.contains(&0));
        assert!(graph.segments[2].left_connections.contains(&1));
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_right_fork() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1, 2];
        graph.segments[1].left_connections = vec![0];
        graph.segments[2].left_connections = vec![0];
        graph.segments[1].right_connections = vec![3];
        graph.segments[2].right_connections = vec![3];
        graph.segments[3].left_connections = vec![1, 2];
        graph.segments[2].copy_of = Some(1);

        graph.merge_redundant_duplicates();

        assert!(graph.segments[2].marked_for_erase);
        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[1].right_connections, vec![3]);
        assert!(graph.segments[2].left_connections.is_empty());
        assert!(graph.segments[2].right_connections.is_empty());
        assert_eq!(graph.segments[3].left_connections, vec![1]);
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_left_fork() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T", "A"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1];
        graph.segments[4].right_connections = vec![2];
        graph.segments[1].left_connections = vec![0];
        graph.segments[2].left_connections = vec![4];
        graph.segments[1].right_connections = vec![3];
        graph.segments[2].right_connections = vec![3];
        graph.segments[3].left_connections = vec![1, 2];
        graph.segments[2].copy_of = Some(1);

        graph.merge_redundant_duplicates();

        assert!(graph.segments[2].marked_for_erase);
        assert_eq!(graph.segments[0].right_connections, vec![1]);
        assert_eq!(graph.segments[1].left_connections, vec![4, 0]);
        assert!(graph.segments[2].left_connections.is_empty());
        assert!(graph.segments[2].right_connections.is_empty());
        assert_eq!(graph.segments[3].left_connections, vec![1]);
        assert_eq!(graph.segments[4].right_connections, vec![1]);
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_keeps_mixed_check_status() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1, 2];
        graph.segments[1].left_connections = vec![0];
        graph.segments[2].left_connections = vec![0];
        graph.segments[2].copy_of = Some(1);
        graph.segments[2].right_check = true;

        graph.merge_redundant_duplicates();

        assert!(!graph.segments[2].marked_for_erase);
        assert_eq!(graph.segments[0].right_connections, vec![1, 2]);
    }

    #[test]
    fn test_gfa_remove_segments_remaps_copy_of() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[2].copy_of = Some(1);

        graph.remove_segments(&BTreeSet::from([0]));
        assert_eq!(graph.segments[1].copy_of, Some(0));

        graph.remove_segments(&BTreeSet::from([0]));
        assert_eq!(graph.segments[0].copy_of, None);
    }

    #[test]
    fn test_gfa_remove_segments_moves_survivor_evidence_rows() {
        let mut graph = GfaGraph::new();
        for seq in ["AA", "CC", "GG"] {
            graph.segments.push(GfaSegment::new(seq.chars().collect()));
        }
        graph.segments[0].left_kmers[0].push(GfaKmerEvidence::from("AAA"));
        graph.segments[2].right_kmers[1].push(GfaKmerEvidence::from("GGG"));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];
        graph.segments[1].right_connections = vec![2];
        graph.segments[2].left_connections = vec![1];

        graph.remove_segments(&BTreeSet::from([1]));

        assert_eq!(graph.segments.len(), 2);
        assert_eq!(graph.segments[0].left_kmers[0], vec!["AAA"]);
        assert_eq!(graph.segments[1].right_kmers[1], vec!["GGG"]);
        assert!(graph.segments[0].right_connections.is_empty());
        assert!(graph.segments[1].left_connections.is_empty());
    }

    #[test]
    fn test_gfa_merge_simple_links() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("ATG".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("GCT".chars().collect()));
        graph.segments[0].left_kmers[0].push(GfaKmerEvidence::from("ATG"));
        graph.segments[1].right_kmers[2].push(GfaKmerEvidence::from("GCT"));
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];

        graph.merge_simple_links();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "ATGGCT");
        assert_eq!(graph.segments[0].left_kmers[0], vec!["ATG"]);
        assert_eq!(graph.segments[0].right_kmers[5], vec!["GCT"]);
    }

    #[test]
    fn test_gfa_merge_simple_links_left_branch_moves_evidence_rows() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("TT".chars().collect()));
        graph.segments.push(GfaSegment::new("GG".chars().collect()));
        graph.segments[0].left_connections = vec![1];
        graph.segments[1].right_connections = vec![0];
        graph.segments[1].left_kmers[0].push(GfaKmerEvidence::from("GGG"));
        graph.segments[0].right_kmers[1].push(GfaKmerEvidence::from("TTT"));

        graph.merge_simple_links();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "GGTT");
        assert_eq!(graph.segments[0].left_kmers[0], vec!["GGG"]);
        assert_eq!(graph.segments[0].right_kmers[3], vec!["TTT"]);
    }

    #[test]
    fn test_gfa_merge_forks_removes_redundant_left_suffix_and_collapses() {
        let mut graph = GfaGraph::new();
        for seq in ["TA", "A", "S"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 2);
        graph.link_segments(1, 2);

        graph.merge_forks();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "TAS");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_forks_removes_redundant_right_prefix_and_collapses() {
        let mut graph = GfaGraph::new();
        for seq in ["S", "A", "AT"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);

        graph.merge_forks();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "SAT");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_forks_splits_shared_right_prefix() {
        let mut graph = GfaGraph::new();
        for seq in ["S", "ABC", "ABD", "X"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);

        graph.merge_forks();
        let mut seqs: Vec<String> = graph
            .segments
            .iter()
            .map(|segment| segment.sequence_string())
            .collect();
        seqs.sort();

        assert_eq!(seqs, vec!["C", "D", "SAB", "X"]);
        assert!(graph.check_connections());
        let shared_idx = graph
            .segments
            .iter()
            .position(|segment| segment.sequence_string() == "SAB")
            .unwrap();
        assert_eq!(graph.segments[shared_idx].right_connections.len(), 2);
    }

    #[test]
    fn test_gfa_snps_to_ambig_merges_right_branch_snp() {
        let mut graph = GfaGraph::new();
        for seq in ["S", "AC", "TC"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.segments[1].kmer_count = 3;
        graph.segments[2].kmer_count = 7;
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);

        graph.snps_to_ambig();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "SWC");
        assert_eq!(graph.segments[0].kmer_count, 7);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_snps_to_ambig_merges_left_branch_snp() {
        let mut graph = GfaGraph::new();
        for seq in ["CA", "CG", "S"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 2);
        graph.link_segments(1, 2);

        graph.snps_to_ambig();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "CRS");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_snps_to_ambig_collapses_single_base_snp_bubble() {
        let mut graph = GfaGraph::new();
        for seq in ["S", "A", "C", "E"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.segments[1].kmer_count = 2;
        graph.segments[2].kmer_count = 5;
        graph.segments[3].kmer_count = 11;
        graph.segments[1].left_kmers[0].push(GfaKmerEvidence::from("AAA"));
        graph.segments[2].left_kmers[0].push(GfaKmerEvidence::from("CCC"));
        graph.segments[1].right_kmers[0].push(GfaKmerEvidence::from("AAG"));
        graph.segments[2].right_kmers[0].push(GfaKmerEvidence::from("CCG"));
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);

        graph.snps_to_ambig();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "SME");
        assert_eq!(graph.segments[0].kmer_count, 16);
        assert_eq!(graph.segments[0].left_kmers[1], vec!["AAA", "CCC"]);
        assert_eq!(graph.segments[0].right_kmers[1], vec!["AAG", "CCG"]);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_singl_read_snps_removes_low_coverage_local_blob() {
        let mut graph = GfaGraph::new();
        for seq in ["AT", "C", "G", "TA"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        let dbg = FakeDbGraph::new(
            3,
            [
                ("ATC", 1),
                ("TCT", 1),
                ("CTA", 1),
                ("ATG", 3),
                ("TGT", 3),
                ("GTA", 3),
            ],
        );

        let removed = graph.remove_singl_read_snps(&dbg);

        assert_eq!(removed, 1);
        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "ATGTA");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_singl_read_snps_keeps_blob_with_outside_inlet() {
        let mut graph = GfaGraph::new();
        for seq in ["AT", "C", "G", "TA", "X"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        graph.link_segments(4, 1);
        let dbg = FakeDbGraph::new(
            3,
            [
                ("ATC", 1),
                ("TCT", 1),
                ("CTA", 1),
                ("ATG", 3),
                ("TGT", 3),
                ("GTA", 3),
            ],
        );

        let removed = graph.remove_singl_read_snps(&dbg);

        assert_eq!(removed, 0);
        assert_eq!(graph.segments.len(), 5);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_removes_low_count_right_branch() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        for seq in ["AAA", "C", "TTT"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        let dbg = FakeDbGraph::new(
            3,
            [
                ("AAA", 10),
                ("AAT", 10),
                ("ATT", 10),
                ("TTT", 10),
                ("AAC", 1),
            ],
        );

        let removed = graph.remove_hair(&dbg, 0.5);

        assert!(removed);
        let seqs: Vec<String> = graph
            .segments
            .iter()
            .map(|segment| segment.sequence_string())
            .collect();
        assert_eq!(seqs, vec!["AAA", "TTT"]);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_removes_short_right_branch_without_secondary_support() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        for seq in ["GGG", "CAAA"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        let dbg = FakeDbGraph::new(3, [("GGC", 5), ("GCA", 5), ("CAA", 5), ("AAA", 5)]);

        let removed = graph.remove_hair_with_successors(&dbg, 0.01, |_kmer, _left| Vec::new());

        assert!(removed);
        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "GGG");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_keeps_short_right_branch_with_secondary_support() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        for seq in ["GGG", "CAAA"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        let dbg = FakeDbGraph::new(3, [("GGC", 5), ("GCA", 5), ("CAA", 5), ("AAA", 5)]);

        let removed = graph.remove_hair_with_successors(&dbg, 0.01, |kmer, left_side| {
            if !left_side && kmer == "TTT" {
                vec!['G']
            } else {
                Vec::new()
            }
        });

        assert!(!removed);
        assert_eq!(graph.segments.len(), 2);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_generate_kmers_records_internal_and_boundary_evidence() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 3);
        for seq in ["AA", "CGT"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        let dbg = FakeDbGraph::new(3, [("AAC", 2), ("ACG", 3), ("CGT", 5)]);

        graph.generate_kmers(&dbg);

        assert_eq!(graph.segments[0].left_kmers[0], vec!["AAC"]);
        assert_eq!(graph.segments[0].left_kmers[1], vec!["ACG"]);
        assert_eq!(graph.segments[1].right_kmers[0], vec!["AAC"]);
        assert_eq!(graph.segments[1].right_kmers[1], vec!["ACG"]);
        assert_eq!(graph.segments[1].left_kmers[0], vec!["CGT"]);
        assert_eq!(graph.segments[1].right_kmers[2], vec!["CGT"]);
        assert_eq!(graph.segments[0].kmer_count, 5);
        assert_eq!(graph.segments[1].kmer_count, 13);
        assert_eq!(graph.k_signature.len(), 3);
        assert_eq!(graph.size, 2);
        assert_eq!(graph.max_num, 2);
    }

    #[test]
    fn test_gfa_generate_kmers_and_scores_propagates_side_coverage() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 3);
        for seq in ["AA", "CGT"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        let dbg = FakeDbGraph::new(3, [("AAC", 2), ("ACG", 3), ("CGT", 5)]);

        graph.generate_kmers_and_scores(&dbg);

        assert_eq!(graph.segments[0].left_kmer_count, 0);
        assert_eq!(graph.segments[0].right_kmer_count, 13);
        assert_eq!(graph.segments[1].left_kmer_count, 5);
        assert_eq!(graph.segments[1].right_kmer_count, 0);
        assert_eq!(graph.segments[0].right_len, 3);
        assert_eq!(graph.segments[1].left_len, 2);
    }

    #[test]
    fn test_gfa_remove_homopolymer_indels_removes_low_right_insertion() {
        let mut graph = GfaGraph::new();
        for seq in ["T", "A", "AAAC"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 2);
        let dbg = FakeDbGraph::new(5, [("TAAAC", 10), ("TAAAA", 1)]);

        let removed = graph.remove_homopolymer_indels(&dbg, 0.5, 2);

        assert_eq!(removed, 1);
        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "TAAAC");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_homopolymer_indels_removes_low_left_insertion() {
        let mut graph = GfaGraph::new();
        for seq in ["CAAA", "A", "T"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 2);
        let dbg = FakeDbGraph::new(5, [("CAAAT", 10), ("AAAAT", 1)]);

        let removed = graph.remove_homopolymer_indels(&dbg, 0.5, 2);

        assert_eq!(removed, 1);
        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "CAAAT");
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_clip_to_codons_clips_terminal_segments() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("AATGGCTT".chars().collect()));
        graph.segments[0].frame = 2;

        graph.clip_to_codons().unwrap();

        assert_eq!(graph.segments[0].sequence_string(), "ATGGCT");
        assert_eq!(graph.segments[0].frame, 0);
    }

    #[test]
    fn test_gfa_clip_to_codons_removes_short_terminal_segments() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("AA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("ATG".chars().collect()));
        graph.segments[0].frame = 1;
        graph.segments[1].frame = 0;
        graph.segments[0].right_connections = vec![1];
        graph.segments[1].left_connections = vec![0];

        graph.clip_to_codons().unwrap();

        assert_eq!(graph.segments.len(), 1);
        assert_eq!(graph.segments[0].sequence_string(), "ATG");
        assert!(graph.segments[0].left_connections.is_empty());
    }

    #[test]
    fn test_gfa_clip_to_codons_rejects_unknown_frame() {
        let mut graph = GfaGraph::new();
        graph
            .segments
            .push(GfaSegment::new("ATG".chars().collect()));

        assert_eq!(graph.clip_to_codons(), Err("Unknown frame".to_string()));
    }

    #[test]
    fn test_gfa_number_of_variants_counts_terminal_paths() {
        let mut graph = GfaGraph::new();
        graph.segments.push(GfaSegment::new("A".chars().collect()));
        graph.segments.push(GfaSegment::new("C".chars().collect()));
        graph.segments.push(GfaSegment::new("G".chars().collect()));
        graph.segments[0].right_connections = vec![1, 2];
        graph.segments[1].left_connections = vec![0];
        graph.segments[2].left_connections = vec![0];

        assert_eq!(graph.number_of_variants(), VarNum::new(2));
    }

    #[test]
    fn test_gfa_left_branch_segments_requires_closed_inlets() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[2].left_connections = vec![0, 1];
        graph.segments[0].right_connections = vec![2];
        graph.segments[1].right_connections = vec![2];

        assert_eq!(
            graph.left_branch_segments(2),
            BTreeSet::from([0_usize, 1, 2])
        );

        graph.segments[1].right_connections.push(3);
        assert!(graph.left_branch_segments(2).is_empty());
    }

    #[test]
    fn test_gfa_right_branch_segments_requires_closed_inlets() {
        let mut graph = GfaGraph::new();
        for base in ["A", "C", "G", "T"] {
            graph.segments.push(GfaSegment::new(base.chars().collect()));
        }
        graph.segments[0].right_connections = vec![1, 2];
        graph.segments[1].left_connections = vec![0];
        graph.segments[2].left_connections = vec![0];

        assert_eq!(
            graph.right_branch_segments(0),
            BTreeSet::from([0_usize, 1, 2])
        );

        graph.segments[2].left_connections.push(3);
        assert!(graph.right_branch_segments(0).is_empty());
    }

    #[test]
    fn test_gfa_collaps_free_ends_collapses_left_prefix() {
        let mut graph = GfaGraph {
            kmer_len: 2,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("AAC".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("AAG".chars().collect()));
        graph.segments[0].group = 7;
        graph.segments[1].group = 7;

        assert_eq!(graph.collaps_free_ends(), 1);

        assert_eq!(graph.segments[0].sequence_string(), "AC");
        assert_eq!(graph.segments[1].sequence_string(), "AG");
        assert_eq!(graph.segments[2].sequence_string(), "A");
        assert_eq!(graph.segments[2].group, 7);
        assert_eq!(graph.segments[2].right_connections, vec![0, 1]);
        assert_eq!(graph.segments[0].left_connections, vec![2]);
        assert_eq!(graph.segments[1].left_connections, vec![2]);
    }

    #[test]
    fn test_gfa_collaps_free_ends_collapses_right_suffix() {
        let mut graph = GfaGraph {
            kmer_len: 2,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("CAA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("GAA".chars().collect()));
        graph.segments[0].group = 5;
        graph.segments[1].group = 5;

        assert_eq!(graph.collaps_free_ends(), 1);

        assert_eq!(graph.segments[0].sequence_string(), "CA");
        assert_eq!(graph.segments[1].sequence_string(), "GA");
        assert_eq!(graph.segments[2].sequence_string(), "A");
        assert_eq!(graph.segments[2].group, 5);
        assert_eq!(graph.segments[0].right_connections, vec![2]);
        assert_eq!(graph.segments[1].right_connections, vec![2]);
        assert_eq!(graph.segments[2].left_connections, vec![0, 1]);
    }

    #[test]
    fn test_gfa_translate_to_aa_matches_cpp_left_fork_frame_reset() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("ATG", 2), ("TGG", 3), ("GGC", 5), ("GCT", 7)]);
        let mut graph = GfaGraph {
            kmer_len: 9,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("AATGGCTT".chars().collect()));
        graph.segments[0].frame = 2;
        graph.segments[0].left_connections = vec![1, 2];

        graph.translate_to_aa(&code, &dbg);

        assert!(graph.is_aa);
        assert_eq!(graph.kmer_len, 3);
        // C++ resets m_frame before testing the left-fork frame condition, so
        // this path is translated without first clipping the left overhang.
        assert_eq!(graph.segments[0].sequence_string(), "NG");
        assert_eq!(graph.segments[0].frame, -1);
    }

    #[test]
    fn test_gfa_translate_to_aa_right_fork_uses_cpp_front_insertion_order() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("AAA", 5), ("AAT", 3), ("TCC", 2), ("TGG", 2)]);
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        for seq in ["AAAT", "CCC", "GGG"] {
            graph.push_segment_back(GfaSegment::new(seq.chars().collect()));
        }
        graph.segments[0].frame = 0;
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);

        graph.translate_to_aa(&code, &dbg);

        let sequences: Vec<String> = graph
            .segments
            .iter()
            .map(GfaSegment::sequence_string)
            .collect();
        assert_eq!(sequences, vec!["K", "S", "W"]);
        assert_eq!(graph.segments[0].right_connections, vec![1, 2]);
        assert_eq!(graph.segments[1].left_connections, vec![0]);
        assert_eq!(graph.segments[2].left_connections, vec![0]);
    }

    #[test]
    fn test_gfa_translate_to_aa_folds_nucleotide_kmer_evidence() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("ATG", 2), ("TGG", 3), ("GGC", 5), ("GCT", 7)]);
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("ATGGCT".chars().collect()));

        graph.translate_to_aa(&code, &dbg);

        assert!(graph.is_aa);
        assert_eq!(graph.kmer_len, 1);
        assert_eq!(graph.segments[0].sequence_string(), "MA");
        assert_eq!(graph.segments[0].left_kmers[0], vec!["GGC", "TGG", "ATG"]);
        assert_eq!(graph.segments[0].right_kmers[0], vec!["ATG"]);
        assert_eq!(graph.segments[0].left_kmers[1], vec!["GCT"]);
        assert_eq!(graph.segments[0].right_kmers[1], vec!["GCT", "GGC", "TGG"]);
        assert_eq!(graph.segments[0].kmer_count, 25);
        assert_eq!(graph.segments[0].left_kmer_count, 0);
        assert_eq!(graph.segments[0].right_kmer_count, 0);
    }

    #[test]
    fn test_gfa_translate_to_aa_preserves_duplicate_nucleotide_evidence() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("AAA", 2)]);
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        graph
            .segments
            .push(GfaSegment::new("AAAAAA".chars().collect()));

        graph.translate_to_aa(&code, &dbg);

        assert_eq!(graph.segments[0].sequence_string(), "KK");
        assert_eq!(graph.segments[0].left_kmers[0], vec!["AAA", "AAA", "AAA"]);
        assert_eq!(graph.segments[0].right_kmers[1], vec!["AAA", "AAA", "AAA"]);
    }

    #[test]
    fn test_gfa_print_gfa_uses_saute_segment_ids_and_links() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        graph
            .segments
            .push(GfaSegment::new("AAA".chars().collect()));
        graph
            .segments
            .push(GfaSegment::new("CCC".chars().collect()));
        graph.segments[0].group = 7;
        graph.segments[0].num = 11;
        graph.segments[0].kmer_count = 12;
        graph.segments[1].group = 7;
        graph.segments[1].num = 12;
        graph.segments[1].kmer_count = 9;
        graph.link_segments(0, 1);

        let mut out = Vec::new();
        graph.print_gfa(&mut out).unwrap();
        let out = String::from_utf8(out).unwrap();

        assert_eq!(
            out,
            "S\ttarget1:7:11\tAAA\tKC:i:12\nS\ttarget1:7:12\tCCC\tKC:i:9\nL\ttarget1:7:11\t+\ttarget1:7:12\t+\t0M\n"
        );
    }

    #[test]
    fn test_gfa_print_all_variants_outputs_top_paths() {
        let graph = branching_variant_graph();
        let mut seen = BTreeSet::new();
        let mut out = Vec::new();

        graph.print_all_variants(&mut out, 4, &mut seen).unwrap();
        let out = String::from_utf8(out).unwrap();

        assert!(out.contains(">target1:3:1:17 1 2 4\nAAACCCGGG\n"));
        assert!(out.contains(">target1:3:2:14 1 3 4\nAAATTTGGG\n"));
        assert_eq!(
            seen,
            BTreeSet::from(["AAACCCGGG".to_string(), "AAATTTGGG".to_string()])
        );
    }

    #[test]
    fn test_gfa_print_all_variants_respects_cpp_score_stack_limit() {
        let graph = ranked_variant_graph();
        let mut seen = BTreeSet::new();
        let mut out = Vec::new();

        graph.print_all_variants(&mut out, 2, &mut seen).unwrap();
        let out = String::from_utf8(out).unwrap();

        assert_eq!(
            out,
            ">target1:3:1:12 1 2 5\nAAACCCATA\n>target1:3:2:8 1 3 5\nAAATTTATA\n"
        );
        assert_eq!(
            seen,
            BTreeSet::from(["AAACCCATA".to_string(), "AAATTTATA".to_string()])
        );
        assert!(!out.contains("AAAGGGATA"));
    }

    #[test]
    fn test_gfa_print_all_translated_variants_translates_paths() {
        let code = GeneticCode::new(1).unwrap();
        let graph = branching_variant_graph();
        let mut out = Vec::new();

        graph
            .print_all_translated_variants(&mut out, 4, &code)
            .unwrap();
        let out = String::from_utf8(out).unwrap();

        assert!(out.contains(">target1:3:1:17 1 2 4\nKPG\n"));
        assert!(out.contains(">target1:3:2:14 1 3 4\nKFG\n"));
    }

    #[test]
    fn test_gfa_print_all_translated_variants_deduplicates_proteins() {
        let code = GeneticCode::new(1).unwrap();
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        for (seq, num, count) in [
            ("AAA", 1, 5_usize),
            ("GCT", 2, 8_usize),
            ("GCC", 3, 6_usize),
            ("GGG", 4, 4_usize),
        ] {
            let mut segment = GfaSegment::new(seq.chars().collect());
            segment.group = 3;
            segment.num = num;
            segment.kmer_count = count;
            graph.segments.push(segment);
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        let mut out = Vec::new();

        graph
            .print_all_translated_variants(&mut out, 4, &code)
            .unwrap();
        let out = String::from_utf8(out).unwrap();

        assert_eq!(out.matches("\nKAG\n").count(), 1);
    }

    #[test]
    fn test_gfa_print_selected_variants_uses_expanded_best_paths() {
        let graph = branching_variant_graph();
        let mut out = Vec::new();

        graph.print_selected_variants(&mut out).unwrap();
        let out = String::from_utf8(out).unwrap();

        assert!(out.contains(">Contig_target1:3:1:2:20\nAAACCCGGG\n"));
        assert!(out.contains(">Contig_target1:3:1:3:17\nAAATTTGGG\n"));
    }

    #[test]
    fn test_gfa_print_selected_variants_adds_higher_scoring_edge_paths() {
        let graph = selected_variant_edge_graph();
        let mut out = Vec::new();

        graph.print_selected_variants(&mut out).unwrap();
        let out = String::from_utf8(out).unwrap();

        assert_eq!(
            out,
            ">Contig_target1:3:1:2:13\nAAACCCGGG\n>Contig_target1:3:1:3:9\nAAATTTGGG\n>Contig_target1:3:5:3:14\nATATTTGGG\n"
        );
    }

    fn branching_variant_graph() -> GfaGraph {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        for (seq, num, count) in [
            ("AAA", 1, 5_usize),
            ("CCC", 2, 8_usize),
            ("TTT", 3, 5_usize),
            ("GGG", 4, 4_usize),
        ] {
            let mut segment = GfaSegment::new(seq.chars().collect());
            segment.group = 3;
            segment.num = num;
            segment.kmer_count = count;
            graph.segments.push(segment);
        }
        graph.segments[0].left_kmer_count = 7;
        graph.segments[3].right_kmer_count = 7;
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        graph
    }

    fn selected_variant_edge_graph() -> GfaGraph {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        for (seq, num, count) in [
            ("AAA", 1, 5_usize),
            ("CCC", 2, 8_usize),
            ("TTT", 3, 4_usize),
            ("GGG", 4, 1_usize),
            ("ATA", 5, 10_usize),
        ] {
            let mut segment = GfaSegment::new(seq.chars().collect());
            segment.group = 3;
            segment.num = num;
            segment.kmer_count = count;
            graph.segments.push(segment);
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(1, 3);
        graph.link_segments(2, 3);
        graph.link_segments(4, 2);
        graph
    }

    fn ranked_variant_graph() -> GfaGraph {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        for (seq, num, count) in [
            ("AAA", 1, 1_usize),
            ("CCC", 2, 10_usize),
            ("TTT", 3, 6_usize),
            ("GGG", 4, 2_usize),
            ("ATA", 5, 1_usize),
        ] {
            let mut segment = GfaSegment::new(seq.chars().collect());
            segment.group = 3;
            segment.num = num;
            segment.kmer_count = count;
            graph.segments.push(segment);
        }
        graph.link_segments(0, 1);
        graph.link_segments(0, 2);
        graph.link_segments(0, 3);
        graph.link_segments(1, 4);
        graph.link_segments(2, 4);
        graph.link_segments(3, 4);
        graph
    }

    fn encode_test_word(seed: &str) -> u32 {
        seed.chars().fold(0_u32, |word, c| {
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

    #[test]
    fn test_write_gfa_forward_overlap_link() {
        let mut c1 = ContigSequence::new();
        c1.insert_new_chunk_with("GGGGAAAAAAAAAAAAAAAAAAAA".chars().collect());
        let mut c2 = ContigSequence::new();
        c2.insert_new_chunk_with("AAAAAAAAAAAAAAAAAAAATTTT".chars().collect());

        let mut output = Vec::new();
        write_gfa(&mut output, &[c1, c2], 1).unwrap();
        let result = String::from_utf8(output).unwrap();
        assert!(
            result.contains(
                "L	Contig_1	+	Contig_2	+	20M
"
            ),
            "{result}"
        );
    }

    #[test]
    fn test_write_gfa_reverse_complement_overlap_link() {
        let mut c1 = ContigSequence::new();
        c1.insert_new_chunk_with("GGGGAAAAAAAAAAAAAAAAAAAA".chars().collect());
        let mut c2 = ContigSequence::new();
        c2.insert_new_chunk_with("CCCCTTTTTTTTTTTTTTTTTTTT".chars().collect());

        let mut output = Vec::new();
        write_gfa(&mut output, &[c1, c2], 1).unwrap();
        let result = String::from_utf8(output).unwrap();
        assert!(
            result.contains(
                "L	Contig_1	+	Contig_2	-	20M
"
            ),
            "{result}"
        );
    }

    #[test]
    fn test_varnum_addition() {
        let mut a = VarNum::new(u32::MAX);
        let b = VarNum::new(1);
        a.add_assign(&b);
        assert_eq!(a.data, vec![0, 1]); // overflow to next word
    }

    #[test]
    fn test_varnum_ordering() {
        assert!(VarNum::new(5) > VarNum::new(3));
        assert!(VarNum::new(0) < VarNum::new(1));
        let mut big = VarNum::new(0);
        big.data = vec![0, 1]; // 2^32
        assert!(big > VarNum::new(u32::MAX));
    }
}
