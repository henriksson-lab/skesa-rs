//! GFA graphs, read-backed graph cleaning, and GFA 1.0 output.
pub mod connector;

use crate::contig::ContigSequence;
use crate::counter::KmerCount;
use crate::db_graph::DBGraph;
use crate::genetic_code::GeneticCode;
use crate::glb_align::entropy_str;
use crate::graph_digger::get_reversible_node_successors_f_n;
use crate::kmer::{precision_for_kmer, Kmer, KmerN, KmerNHashMap};
use crate::model::{complement, to_ambiguous_iupac, BIN2NT};
use crate::output::StdioOutput;
use crate::paired_reads;
use crate::read_holder::{ReadHolder, StringIterator};
use crate::reads_getter::ReadPair;
use rayon::prelude::*;
use std::cmp::Ordering;
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet, LinkedList, VecDeque};
use std::io::Write;
use std::ops::Range;
use std::sync::{Arc, Mutex, OnceLock, Weak};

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

pub type GfaSegmentRef = Arc<Mutex<GfaSegment>>;
pub type GfaSegmentWeakRef = Weak<Mutex<GfaSegment>>;
pub type GfaBase = u8;

#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash, Ord, PartialOrd)]
pub struct GfaSegmentId {
    pub index: usize,
    pub generation: u32,
}

fn reverse_complement_string(sequence: &str) -> String {
    sequence.chars().rev().map(complement).collect()
}

fn gfa_base(base: char) -> GfaBase {
    base as u8
}

fn gfa_base_char(base: GfaBase) -> char {
    base as char
}

fn complement_gfa_base(base: GfaBase) -> GfaBase {
    gfa_base(complement(gfa_base_char(base)))
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum GfaKmerEvidence {
    Words1(u64),
    Words2([u64; 2]),
    Words3([u64; 3]),
    Words4([u64; 4]),
    Large(Box<[u64]>),
}

impl GfaKmerEvidence {
    pub fn from_kmer(node: Kmer) -> Self {
        Self::from_words(node.as_words())
    }

    pub fn from_kmer_n<const N: usize>(node: KmerN<N>) -> Self {
        Self::from_words(node.as_words())
    }

    pub fn from_str(kmer: &str) -> Self {
        Self::from_kmer(Kmer::from_kmer_str(kmer))
    }

    pub fn to_kmer(&self, kmer_len: usize) -> Kmer {
        debug_assert_eq!(precision_for_kmer(kmer_len), self.len());
        let mut kmer = Kmer::zero(kmer_len);
        kmer.copy_words_from(self.active_words());
        kmer
    }

    pub fn to_kmer_n<const N: usize>(&self) -> Option<KmerN<N>> {
        (self.len() == N).then(|| KmerN::from_words(self.active_words()))
    }

    pub fn revcomp(&self, kmer_len: usize) -> Self {
        Self::from_kmer(self.to_kmer(kmer_len).revcomp(kmer_len))
    }

    pub fn to_kmer_string(&self, kmer_len: usize) -> String {
        self.to_kmer(kmer_len).to_kmer_string(kmer_len)
    }

    fn from_words(words: &[u64]) -> Self {
        match words.len() {
            0 => Self::Large(Box::new([])),
            1 => Self::Words1(words[0]),
            2 => {
                let mut out = [0; 2];
                out.copy_from_slice(words);
                Self::Words2(out)
            }
            3 => {
                let mut out = [0; 3];
                out.copy_from_slice(words);
                Self::Words3(out)
            }
            4 => {
                let mut out = [0; 4];
                out.copy_from_slice(words);
                Self::Words4(out)
            }
            _ => Self::Large(words.into()),
        }
    }

    fn len(&self) -> usize {
        match self {
            Self::Words1(_) => 1,
            Self::Words2(_) => 2,
            Self::Words3(_) => 3,
            Self::Words4(_) => 4,
            Self::Large(words) => words.len(),
        }
    }

    fn active_words(&self) -> &[u64] {
        match self {
            Self::Words1(word) => std::slice::from_ref(word),
            Self::Words2(words) => words,
            Self::Words3(words) => words,
            Self::Words4(words) => words,
            Self::Large(words) => words,
        }
    }

    fn oahash(&self) -> u64 {
        if self.len() == 1 {
            crate::large_int::oahash64(self.active_words()[0])
        } else if self.len() == 2 {
            let words = self.active_words();
            crate::large_int::oahash64(words[1]) ^ crate::large_int::oahash64(words[0])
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
        (self.len() * 64)
            .cmp(&(other.len() * 64))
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

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub enum GfaKmerRow {
    #[default]
    Empty,
    Words1(Vec<KmerN<1>>),
    Words2(Vec<KmerN<2>>),
    Words3(Vec<KmerN<3>>),
    Words4(Vec<KmerN<4>>),
    Words5(Vec<KmerN<5>>),
    Words6(Vec<KmerN<6>>),
    Words7(Vec<KmerN<7>>),
    Words8(Vec<KmerN<8>>),
    Words9(Vec<KmerN<9>>),
    Words10(Vec<KmerN<10>>),
    Words11(Vec<KmerN<11>>),
    Words12(Vec<KmerN<12>>),
    Words13(Vec<KmerN<13>>),
    Words14(Vec<KmerN<14>>),
    Words15(Vec<KmerN<15>>),
    Words16(Vec<KmerN<16>>),
}

impl GfaKmerRow {
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    pub fn len(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::Words1(row) => row.len(),
            Self::Words2(row) => row.len(),
            Self::Words3(row) => row.len(),
            Self::Words4(row) => row.len(),
            Self::Words5(row) => row.len(),
            Self::Words6(row) => row.len(),
            Self::Words7(row) => row.len(),
            Self::Words8(row) => row.len(),
            Self::Words9(row) => row.len(),
            Self::Words10(row) => row.len(),
            Self::Words11(row) => row.len(),
            Self::Words12(row) => row.len(),
            Self::Words13(row) => row.len(),
            Self::Words14(row) => row.len(),
            Self::Words15(row) => row.len(),
            Self::Words16(row) => row.len(),
        }
    }

    fn capacity(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::Words1(row) => row.capacity(),
            Self::Words2(row) => row.capacity(),
            Self::Words3(row) => row.capacity(),
            Self::Words4(row) => row.capacity(),
            Self::Words5(row) => row.capacity(),
            Self::Words6(row) => row.capacity(),
            Self::Words7(row) => row.capacity(),
            Self::Words8(row) => row.capacity(),
            Self::Words9(row) => row.capacity(),
            Self::Words10(row) => row.capacity(),
            Self::Words11(row) => row.capacity(),
            Self::Words12(row) => row.capacity(),
            Self::Words13(row) => row.capacity(),
            Self::Words14(row) => row.capacity(),
            Self::Words15(row) => row.capacity(),
            Self::Words16(row) => row.capacity(),
        }
    }

    fn element_size(&self) -> usize {
        match self {
            Self::Empty => 0,
            Self::Words1(_) => std::mem::size_of::<KmerN<1>>(),
            Self::Words2(_) => std::mem::size_of::<KmerN<2>>(),
            Self::Words3(_) => std::mem::size_of::<KmerN<3>>(),
            Self::Words4(_) => std::mem::size_of::<KmerN<4>>(),
            Self::Words5(_) => std::mem::size_of::<KmerN<5>>(),
            Self::Words6(_) => std::mem::size_of::<KmerN<6>>(),
            Self::Words7(_) => std::mem::size_of::<KmerN<7>>(),
            Self::Words8(_) => std::mem::size_of::<KmerN<8>>(),
            Self::Words9(_) => std::mem::size_of::<KmerN<9>>(),
            Self::Words10(_) => std::mem::size_of::<KmerN<10>>(),
            Self::Words11(_) => std::mem::size_of::<KmerN<11>>(),
            Self::Words12(_) => std::mem::size_of::<KmerN<12>>(),
            Self::Words13(_) => std::mem::size_of::<KmerN<13>>(),
            Self::Words14(_) => std::mem::size_of::<KmerN<14>>(),
            Self::Words15(_) => std::mem::size_of::<KmerN<15>>(),
            Self::Words16(_) => std::mem::size_of::<KmerN<16>>(),
        }
    }

    fn capacity_bytes(&self) -> usize {
        self.capacity() * self.element_size()
    }

    pub fn push(&mut self, evidence: GfaKmerEvidence) {
        match evidence.len() {
            1 => self.push_n(KmerN::<1>::from_words(evidence.active_words())),
            2 => self.push_n(KmerN::<2>::from_words(evidence.active_words())),
            3 => self.push_n(KmerN::<3>::from_words(evidence.active_words())),
            4 => self.push_n(KmerN::<4>::from_words(evidence.active_words())),
            5 => self.push_n(KmerN::<5>::from_words(evidence.active_words())),
            6 => self.push_n(KmerN::<6>::from_words(evidence.active_words())),
            7 => self.push_n(KmerN::<7>::from_words(evidence.active_words())),
            8 => self.push_n(KmerN::<8>::from_words(evidence.active_words())),
            9 => self.push_n(KmerN::<9>::from_words(evidence.active_words())),
            10 => self.push_n(KmerN::<10>::from_words(evidence.active_words())),
            11 => self.push_n(KmerN::<11>::from_words(evidence.active_words())),
            12 => self.push_n(KmerN::<12>::from_words(evidence.active_words())),
            13 => self.push_n(KmerN::<13>::from_words(evidence.active_words())),
            14 => self.push_n(KmerN::<14>::from_words(evidence.active_words())),
            15 => self.push_n(KmerN::<15>::from_words(evidence.active_words())),
            16 => self.push_n(KmerN::<16>::from_words(evidence.active_words())),
            _ => unreachable!("unsupported GFA evidence precision {}", evidence.len()),
        }
    }

    fn push_n<const N: usize>(&mut self, kmer: KmerN<N>) {
        macro_rules! push {
            ($n:literal, $variant:ident) => {{
                if matches!(self, Self::Empty) {
                    *self = Self::$variant(Vec::new());
                }
                let Self::$variant(row) = self else {
                    unreachable!("mixed GFA evidence precision in one row")
                };
                row.push(KmerN::<$n>::from_words(kmer.as_words()));
            }};
        }
        match N {
            1 => push!(1, Words1),
            2 => push!(2, Words2),
            3 => push!(3, Words3),
            4 => push!(4, Words4),
            5 => push!(5, Words5),
            6 => push!(6, Words6),
            7 => push!(7, Words7),
            8 => push!(8, Words8),
            9 => push!(9, Words9),
            10 => push!(10, Words10),
            11 => push!(11, Words11),
            12 => push!(12, Words12),
            13 => push!(13, Words13),
            14 => push!(14, Words14),
            15 => push!(15, Words15),
            16 => push!(16, Words16),
            _ => unreachable!("unsupported GFA evidence precision {}", N),
        }
    }

    fn push_front_n<const N: usize>(&mut self, kmer: KmerN<N>) {
        macro_rules! push_front {
            ($n:literal, $variant:ident) => {{
                if matches!(self, Self::Empty) {
                    *self = Self::$variant(Vec::new());
                }
                let Self::$variant(row) = self else {
                    unreachable!("mixed GFA evidence precision in one row")
                };
                row.insert(0, KmerN::<$n>::from_words(kmer.as_words()));
            }};
        }
        match N {
            1 => push_front!(1, Words1),
            2 => push_front!(2, Words2),
            3 => push_front!(3, Words3),
            4 => push_front!(4, Words4),
            5 => push_front!(5, Words5),
            6 => push_front!(6, Words6),
            7 => push_front!(7, Words7),
            8 => push_front!(8, Words8),
            9 => push_front!(9, Words9),
            10 => push_front!(10, Words10),
            11 => push_front!(11, Words11),
            12 => push_front!(12, Words12),
            13 => push_front!(13, Words13),
            14 => push_front!(14, Words14),
            15 => push_front!(15, Words15),
            16 => push_front!(16, Words16),
            _ => unreachable!("unsupported GFA evidence precision {}", N),
        }
    }

    fn insert_front_n<const N: usize>(&mut self, kmer: KmerN<N>) -> bool {
        if self.contains_n(&kmer) {
            return false;
        }
        self.push_front_n(kmer);
        self.sort_dedup();
        true
    }

    fn contains_n<const N: usize>(&self, kmer: &KmerN<N>) -> bool {
        macro_rules! contains {
            ($n:literal, $variant:ident) => {{
                let key = KmerN::<$n>::from_words(kmer.as_words());
                match self {
                    Self::Empty => false,
                    Self::$variant(row) => row.iter().any(|stored| stored == &key),
                    _ => unreachable!("mixed GFA evidence precision in one row"),
                }
            }};
        }
        match N {
            1 => contains!(1, Words1),
            2 => contains!(2, Words2),
            3 => contains!(3, Words3),
            4 => contains!(4, Words4),
            5 => contains!(5, Words5),
            6 => contains!(6, Words6),
            7 => contains!(7, Words7),
            8 => contains!(8, Words8),
            9 => contains!(9, Words9),
            10 => contains!(10, Words10),
            11 => contains!(11, Words11),
            12 => contains!(12, Words12),
            13 => contains!(13, Words13),
            14 => contains!(14, Words14),
            15 => contains!(15, Words15),
            16 => contains!(16, Words16),
            _ => unreachable!("unsupported GFA evidence precision {}", N),
        }
    }

    fn sort_dedup(&mut self) {
        match self {
            Self::Empty => {}
            Self::Words1(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words2(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words3(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words4(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words5(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words6(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words7(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words8(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words9(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words10(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words11(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words12(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words13(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words14(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words15(row) => {
                row.sort();
                row.dedup();
            }
            Self::Words16(row) => {
                row.sort();
                row.dedup();
            }
        }
    }

    fn merge_from(&mut self, from: &mut Self) {
        if from.is_empty() {
            return;
        }
        if self.is_empty() {
            *self = std::mem::take(from);
            self.sort_dedup();
            return;
        }
        macro_rules! merge {
            ($into:expr, $from:expr) => {{
                $into.append($from);
                $into.sort();
                $into.dedup();
            }};
        }
        match (self, from) {
            (Self::Words1(into), Self::Words1(from)) => merge!(into, from),
            (Self::Words2(into), Self::Words2(from)) => merge!(into, from),
            (Self::Words3(into), Self::Words3(from)) => merge!(into, from),
            (Self::Words4(into), Self::Words4(from)) => merge!(into, from),
            (Self::Words5(into), Self::Words5(from)) => merge!(into, from),
            (Self::Words6(into), Self::Words6(from)) => merge!(into, from),
            (Self::Words7(into), Self::Words7(from)) => merge!(into, from),
            (Self::Words8(into), Self::Words8(from)) => merge!(into, from),
            (Self::Words9(into), Self::Words9(from)) => merge!(into, from),
            (Self::Words10(into), Self::Words10(from)) => merge!(into, from),
            (Self::Words11(into), Self::Words11(from)) => merge!(into, from),
            (Self::Words12(into), Self::Words12(from)) => merge!(into, from),
            (Self::Words13(into), Self::Words13(from)) => merge!(into, from),
            (Self::Words14(into), Self::Words14(from)) => merge!(into, from),
            (Self::Words15(into), Self::Words15(from)) => merge!(into, from),
            (Self::Words16(into), Self::Words16(from)) => merge!(into, from),
            (_, Self::Empty) => {}
            (Self::Empty, _) => unreachable!("empty receiver handled before merge"),
            _ => unreachable!("mixed GFA evidence precision in one row"),
        }
    }

    fn prepend_from(&mut self, from: &mut Self) {
        if from.is_empty() {
            return;
        }
        if self.is_empty() {
            *self = std::mem::take(from);
            return;
        }
        macro_rules! prepend {
            ($into:expr, $from:expr) => {{
                $from.append($into);
                std::mem::swap($into, $from);
            }};
        }
        match (self, from) {
            (Self::Words1(into), Self::Words1(from)) => prepend!(into, from),
            (Self::Words2(into), Self::Words2(from)) => prepend!(into, from),
            (Self::Words3(into), Self::Words3(from)) => prepend!(into, from),
            (Self::Words4(into), Self::Words4(from)) => prepend!(into, from),
            (Self::Words5(into), Self::Words5(from)) => prepend!(into, from),
            (Self::Words6(into), Self::Words6(from)) => prepend!(into, from),
            (Self::Words7(into), Self::Words7(from)) => prepend!(into, from),
            (Self::Words8(into), Self::Words8(from)) => prepend!(into, from),
            (Self::Words9(into), Self::Words9(from)) => prepend!(into, from),
            (Self::Words10(into), Self::Words10(from)) => prepend!(into, from),
            (Self::Words11(into), Self::Words11(from)) => prepend!(into, from),
            (Self::Words12(into), Self::Words12(from)) => prepend!(into, from),
            (Self::Words13(into), Self::Words13(from)) => prepend!(into, from),
            (Self::Words14(into), Self::Words14(from)) => prepend!(into, from),
            (Self::Words15(into), Self::Words15(from)) => prepend!(into, from),
            (Self::Words16(into), Self::Words16(from)) => prepend!(into, from),
            (_, Self::Empty) => {}
            (Self::Empty, _) => unreachable!("empty receiver handled before prepend"),
            _ => unreachable!("mixed GFA evidence precision in one row"),
        }
    }

    fn abundance_sum_n<G: DBGraph, const N: usize>(&self, dbg_graph: &G) -> usize {
        macro_rules! sum {
            ($n:literal, $variant:ident) => {{
                let Self::$variant(row) = self else {
                    return 0;
                };
                row.iter()
                    .map(|kmer| {
                        let node = dbg_graph.get_node_n(&KmerN::<$n>::from_words(kmer.as_words()));
                        dbg_graph.abundance(&node).max(0) as usize
                    })
                    .sum()
            }};
        }
        match N {
            1 => sum!(1, Words1),
            2 => sum!(2, Words2),
            3 => sum!(3, Words3),
            4 => sum!(4, Words4),
            5 => sum!(5, Words5),
            6 => sum!(6, Words6),
            7 => sum!(7, Words7),
            8 => sum!(8, Words8),
            9 => sum!(9, Words9),
            10 => sum!(10, Words10),
            11 => sum!(11, Words11),
            12 => sum!(12, Words12),
            13 => sum!(13, Words13),
            14 => sum!(14, Words14),
            15 => sum!(15, Words15),
            16 => sum!(16, Words16),
            _ => unreachable!("unsupported GFA evidence precision {}", N),
        }
    }

    fn revcomp(&mut self, kmer_len: usize) {
        macro_rules! revcomp {
            ($row:expr) => {
                for kmer in $row {
                    *kmer = kmer.revcomp(kmer_len);
                }
            };
        }
        match self {
            Self::Empty => {}
            Self::Words1(row) => revcomp!(row),
            Self::Words2(row) => revcomp!(row),
            Self::Words3(row) => revcomp!(row),
            Self::Words4(row) => revcomp!(row),
            Self::Words5(row) => revcomp!(row),
            Self::Words6(row) => revcomp!(row),
            Self::Words7(row) => revcomp!(row),
            Self::Words8(row) => revcomp!(row),
            Self::Words9(row) => revcomp!(row),
            Self::Words10(row) => revcomp!(row),
            Self::Words11(row) => revcomp!(row),
            Self::Words12(row) => revcomp!(row),
            Self::Words13(row) => revcomp!(row),
            Self::Words14(row) => revcomp!(row),
            Self::Words15(row) => revcomp!(row),
            Self::Words16(row) => revcomp!(row),
        }
    }

    fn to_evidence_vec(&self) -> Vec<GfaKmerEvidence> {
        macro_rules! collect {
            ($row:expr) => {
                $row.iter()
                    .copied()
                    .map(GfaKmerEvidence::from_kmer_n)
                    .collect()
            };
        }
        match self {
            Self::Empty => Vec::new(),
            Self::Words1(row) => collect!(row),
            Self::Words2(row) => collect!(row),
            Self::Words3(row) => collect!(row),
            Self::Words4(row) => collect!(row),
            Self::Words5(row) => collect!(row),
            Self::Words6(row) => collect!(row),
            Self::Words7(row) => collect!(row),
            Self::Words8(row) => collect!(row),
            Self::Words9(row) => collect!(row),
            Self::Words10(row) => collect!(row),
            Self::Words11(row) => collect!(row),
            Self::Words12(row) => collect!(row),
            Self::Words13(row) => collect!(row),
            Self::Words14(row) => collect!(row),
            Self::Words15(row) => collect!(row),
            Self::Words16(row) => collect!(row),
        }
    }
}

impl IntoIterator for GfaKmerRow {
    type Item = GfaKmerEvidence;
    type IntoIter = std::vec::IntoIter<GfaKmerEvidence>;

    fn into_iter(self) -> Self::IntoIter {
        self.to_evidence_vec().into_iter()
    }
}

impl<'a> IntoIterator for &'a GfaKmerRow {
    type Item = GfaKmerEvidence;
    type IntoIter = std::vec::IntoIter<GfaKmerEvidence>;

    fn into_iter(self) -> Self::IntoIter {
        self.to_evidence_vec().into_iter()
    }
}

impl PartialEq<Vec<GfaKmerEvidence>> for GfaKmerRow {
    fn eq(&self, other: &Vec<GfaKmerEvidence>) -> bool {
        self.to_evidence_vec() == *other
    }
}

impl PartialEq<Vec<&str>> for GfaKmerRow {
    fn eq(&self, other: &Vec<&str>) -> bool {
        let expected: Vec<String> = other.iter().map(|word| (*word).to_string()).collect();
        self == &expected
    }
}

impl PartialEq<Vec<String>> for GfaKmerRow {
    fn eq(&self, other: &Vec<String>) -> bool {
        self.len() == other.len()
            && self
                .to_evidence_vec()
                .iter()
                .zip(other)
                .all(|(left, right)| left == right)
    }
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
pub struct GfaKmerRows(Vec<GfaKmerRow>);

impl GfaKmerRows {
    fn new(len: usize) -> Self {
        Self(vec![GfaKmerRow::default(); len])
    }

    #[cfg(test)]
    fn from_evidence_rows(rows: Vec<Vec<GfaKmerEvidence>>) -> Self {
        Self(
            rows.into_iter()
                .map(|row| {
                    let mut out = GfaKmerRow::default();
                    for kmer in row {
                        out.push(kmer);
                    }
                    out
                })
                .collect(),
        )
    }

    fn len(&self) -> usize {
        self.0.len()
    }

    fn capacity(&self) -> usize {
        self.0.capacity()
    }

    fn entries_len(&self) -> usize {
        self.0.iter().map(GfaKmerRow::len).sum()
    }

    fn entries_capacity(&self) -> usize {
        self.0.iter().map(GfaKmerRow::capacity).sum()
    }

    fn capacity_bytes(&self) -> usize {
        self.0.capacity() * std::mem::size_of::<GfaKmerRow>()
            + self.0.iter().map(GfaKmerRow::capacity_bytes).sum::<usize>()
    }

    fn resize_with_empty(&mut self, len: usize) {
        self.0.resize_with(len, GfaKmerRow::default);
    }

    fn reverse(&mut self) {
        self.0.reverse();
    }

    fn remove(&mut self, index: usize) -> GfaKmerRow {
        self.0.remove(index)
    }

    fn pop(&mut self) -> Option<GfaKmerRow> {
        self.0.pop()
    }

    fn push_empty(&mut self) {
        self.0.push(GfaKmerRow::default());
    }

    fn push(&mut self, row: GfaKmerRow) {
        self.0.push(row);
    }

    fn insert(&mut self, index: usize, row: GfaKmerRow) {
        self.0.insert(index, row);
    }

    fn split_off(&mut self, at: usize) -> Self {
        Self(self.0.split_off(at))
    }

    fn drain_prefix(&mut self, end: usize) -> Self {
        Self(self.0.drain(0..end).collect())
    }

    fn drain(&mut self, range: std::ops::Range<usize>) {
        self.0.drain(range);
    }

    pub fn clear(&mut self) {
        self.0.clear();
    }

    fn truncate(&mut self, len: usize) {
        self.0.truncate(len);
    }

    fn extend(&mut self, other: Self) {
        self.0.extend(other.0);
    }

    pub fn iter(&self) -> std::slice::Iter<'_, GfaKmerRow> {
        self.0.iter()
    }

    fn iter_mut(&mut self) -> std::slice::IterMut<'_, GfaKmerRow> {
        self.0.iter_mut()
    }

    fn get(&self, index: usize) -> Option<&GfaKmerRow> {
        self.0.get(index)
    }

    fn get_mut(&mut self, index: usize) -> Option<&mut GfaKmerRow> {
        self.0.get_mut(index)
    }
}

impl PartialEq<Vec<Vec<GfaKmerEvidence>>> for GfaKmerRows {
    fn eq(&self, other: &Vec<Vec<GfaKmerEvidence>>) -> bool {
        self.0.len() == other.len() && self.0.iter().zip(other).all(|(left, right)| left == right)
    }
}

impl PartialEq<Vec<Vec<String>>> for GfaKmerRows {
    fn eq(&self, other: &Vec<Vec<String>>) -> bool {
        self.0.len() == other.len() && self.0.iter().zip(other).all(|(left, right)| left == right)
    }
}

impl std::ops::Index<usize> for GfaKmerRows {
    type Output = GfaKmerRow;

    fn index(&self, index: usize) -> &Self::Output {
        &self.0[index]
    }
}

impl std::ops::IndexMut<usize> for GfaKmerRows {
    fn index_mut(&mut self, index: usize) -> &mut Self::Output {
        &mut self.0[index]
    }
}

/// Segment in a SAUTE-style in-memory GFA graph.
#[derive(Clone, Debug)]
pub struct GfaSegment {
    pub seq: Vec<GfaBase>,
    pub forks: Vec<i32>,
    pub left_kmers: GfaKmerRows,
    pub right_kmers: GfaKmerRows,
    pub left_connections: LinkedList<GfaSegmentWeakRef>,
    pub right_connections: LinkedList<GfaSegmentWeakRef>,
    pub left_len: i32,
    pub right_len: i32,
    pub group: i32,
    pub frame: i32,
    pub kmer_count: usize,
    pub left_kmer_count: usize,
    pub right_kmer_count: usize,
    pub num: i32,
    pub copy_of: Option<GfaSegmentWeakRef>,
    pub left_check: bool,
    pub right_check: bool,
    pub marked_for_erase: bool,
    pub cyclical: bool,
    graph_id: Option<GfaSegmentId>,
}

impl GfaSegment {
    pub fn new(seq: Vec<char>) -> Self {
        Self::from_bases(seq.into_iter().map(gfa_base).collect())
    }

    fn from_bases(seq: Vec<GfaBase>) -> Self {
        let forks = vec![GFA_NO_FORK; seq.len()];
        let left_kmers = GfaKmerRows::new(seq.len());
        let right_kmers = GfaKmerRows::new(seq.len());
        Self {
            seq,
            forks,
            left_kmers,
            right_kmers,
            left_connections: LinkedList::new(),
            right_connections: LinkedList::new(),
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
            graph_id: None,
        }
    }

    pub fn len(&self) -> usize {
        self.seq.len()
    }

    pub fn is_empty(&self) -> bool {
        self.seq.is_empty()
    }

    pub fn sequence_string(&self) -> String {
        self.seq.iter().map(|base| gfa_base_char(*base)).collect()
    }

    pub fn ensure_forks_len(&mut self) {
        self.forks.resize(self.seq.len(), GFA_NO_FORK);
    }

    pub fn ensure_kmer_evidence_len(&mut self) {
        self.left_kmers.resize_with_empty(self.seq.len());
        self.right_kmers.resize_with_empty(self.seq.len());
    }

    pub fn clear_kmer_evidence(&mut self) {
        self.left_kmers = GfaKmerRows::new(self.seq.len());
        self.right_kmers = GfaKmerRows::new(self.seq.len());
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
        Some(gfa_base_char(self.seq.remove(0)))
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
        self.seq.pop().map(gfa_base_char)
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
            .map(|&base| complement_gfa_base(base))
            .collect();
        self.forks.reverse();
        self.left_kmers.reverse();
        self.right_kmers.reverse();
        for kmer_list in self.left_kmers.iter_mut() {
            kmer_list.revcomp(kmer_len);
        }
        for kmer_list in self.right_kmers.iter_mut() {
            kmer_list.revcomp(kmer_len);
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

#[derive(Clone, Debug, Default)]
pub struct GfaPosition {
    pub segment: Option<GfaSegmentRef>,
    pub pos: i32,
}

impl GfaPosition {
    pub fn new(segment: GfaSegmentRef, pos: i32) -> Self {
        Self {
            segment: Some(segment),
            pos,
        }
    }
}

impl PartialEq for GfaPosition {
    fn eq(&self, other: &Self) -> bool {
        self.pos == other.pos
            && match (&self.segment, &other.segment) {
                (Some(left), Some(right)) => Arc::ptr_eq(left, right),
                (None, None) => true,
                _ => false,
            }
    }
}

impl Eq for GfaPosition {}

#[derive(Clone, Debug)]
pub struct GfaPath {
    pub segments: VecDeque<GfaSegmentRef>,
    pub left: i32,
    pub right: i32,
    pub current_pos: GfaPosition,
    pub current_seg: usize,
    pub len: i32,
}

#[derive(Clone, Debug)]
pub struct GfaIdPath {
    pub segments: VecDeque<GfaSegmentId>,
    pub left: i32,
    pub right: i32,
    pub current_pos: i32,
    pub current_seg: usize,
    pub len: i32,
}

impl GfaIdPath {
    pub fn length(&self) -> i32 {
        self.len
    }

    fn path_key(&self, graph: &GfaGraph) -> Option<GfaPathKey> {
        let mut segments = Vec::with_capacity(self.segments.len());
        for segment_id in &self.segments {
            if !graph.segment_is_live(*segment_id) {
                return None;
            }
            segments.push(
                graph.segment_slots[segment_id.index]
                    .copy_of
                    .unwrap_or(*segment_id),
            );
        }
        Some(GfaPathKey {
            len: self.len,
            left: self.left,
            right: self.right,
            segments,
        })
    }

    pub fn intact_path(&self, graph: &GfaGraph) -> bool {
        self.segments
            .iter()
            .zip(self.segments.iter().skip(1))
            .all(|(left, right)| {
                graph.segment_is_live(*left)
                    && graph.segment_is_live(*right)
                    && graph.segment_slots[left.index]
                        .right_connections
                        .iter()
                        .any(|connection| *connection == *right)
            })
    }

    pub fn current_position(&self) -> Option<(GfaSegmentId, i32)> {
        if self.segments.is_empty()
            || (self.current_seg == 0 && self.current_pos < self.left)
            || (self.current_seg == self.segments.len() - 1 && self.current_pos > self.right)
        {
            None
        } else {
            Some((self.segments[self.current_seg], self.current_pos))
        }
    }

    pub fn step_right(&mut self, graph: &GfaGraph) -> Option<(GfaSegmentId, i32)> {
        self.current_position()?;
        self.current_pos += 1;
        if self.current_seg < self.segments.len().saturating_sub(1) {
            let segment_id = self.segments[self.current_seg];
            let segment_len = graph.segment_len_i32(segment_id).unwrap_or(0);
            if self.current_pos == segment_len {
                self.current_seg += 1;
                self.current_pos = 0;
            }
        }
        self.current_position()
    }

    pub fn step_left(&mut self, graph: &GfaGraph) -> Option<(GfaSegmentId, i32)> {
        self.current_position()?;
        self.current_pos -= 1;
        if self.current_pos < 0 && self.current_seg > 0 {
            self.current_seg -= 1;
            let segment_id = self.segments[self.current_seg];
            self.current_pos = graph.segment_len_i32(segment_id).unwrap_or(0) - 1;
        }
        self.current_position()
    }

    pub fn clip_right(&mut self, graph: &GfaGraph, mut clip: i32) {
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            if self.right < clip {
                clip -= self.right + 1;
                self.segments.pop_back();
                if self.segments.is_empty() {
                    self.right = -1;
                    self.current_seg = 0;
                    self.current_pos = 0;
                    break;
                }
                let last = *self.segments.back().unwrap();
                self.right = graph.segment_len_i32(last).unwrap_or(0) - 1;
                if self.current_seg == self.segments.len() {
                    self.current_seg = self.segments.len() - 1;
                    self.current_pos = self.current_pos.min(self.right);
                }
            } else {
                self.right -= clip;
                clip = 0;
                if self.current_seg == self.segments.len() - 1 {
                    self.current_pos = self.current_pos.min(self.right);
                }
            }
        }
    }

    pub fn clip_left(&mut self, graph: &GfaGraph, mut clip: i32) {
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            let first = self.segments[0];
            let first_len = graph.segment_len_i32(first).unwrap_or(0);
            if first_len - self.left <= clip {
                clip -= first_len - self.left;
                self.segments.pop_front();
                if self.segments.is_empty() {
                    self.left = 0;
                    self.current_seg = 0;
                    self.current_pos = 0;
                    break;
                }
                self.left = 0;
                if self.current_seg == 0 {
                    self.current_pos = 0;
                } else {
                    self.current_seg -= 1;
                }
            } else {
                self.left += clip;
                clip = 0;
                if self.current_seg == 0 {
                    self.current_pos = self.current_pos.max(self.left);
                }
            }
        }
    }
}

pub type GfaCopyInfo = HashMap<GfaSegmentId, (Vec<GfaSegmentId>, Vec<GfaSegmentId>)>;

#[derive(Clone, Debug)]
struct GfaSegmentSlot {
    segment: GfaSegment,
    compat_segment_ref: OnceLock<GfaSegmentRef>,
    seq_len: usize,
    cyclical: bool,
    group: i32,
    frame: i32,
    left_len: i32,
    right_len: i32,
    kmer_count: usize,
    left_kmer_count: usize,
    right_kmer_count: usize,
    num: i32,
    left_check: bool,
    right_check: bool,
    marked_for_erase: bool,
    generation: u32,
    live: bool,
    prev: Option<GfaSegmentId>,
    next: Option<GfaSegmentId>,
    left_connections: LinkedList<GfaSegmentId>,
    right_connections: LinkedList<GfaSegmentId>,
    copy_of: Option<GfaSegmentId>,
}

impl GfaSegmentSlot {
    fn new(mut segment: GfaSegment, generation: u32) -> Self {
        segment.graph_id = None;
        let (
            seq_len,
            cyclical,
            group,
            frame,
            left_len,
            right_len,
            kmer_count,
            left_kmer_count,
            right_kmer_count,
            num,
            left_check,
            right_check,
            marked_for_erase,
        ) = {
            (
                segment.len(),
                segment.cyclical,
                segment.group,
                segment.frame,
                segment.left_len,
                segment.right_len,
                segment.kmer_count,
                segment.left_kmer_count,
                segment.right_kmer_count,
                segment.num,
                segment.left_check,
                segment.right_check,
                segment.marked_for_erase,
            )
        };
        Self {
            segment,
            compat_segment_ref: OnceLock::new(),
            seq_len,
            cyclical,
            group,
            frame,
            left_len,
            right_len,
            kmer_count,
            left_kmer_count,
            right_kmer_count,
            num,
            left_check,
            right_check,
            marked_for_erase,
            generation,
            live: true,
            prev: None,
            next: None,
            left_connections: LinkedList::new(),
            right_connections: LinkedList::new(),
            copy_of: None,
        }
    }

    #[cfg(test)]
    fn from_ref(segment: &GfaSegmentRef, generation: u32) -> Self {
        let payload = segment.lock().expect("GFA segment mutex poisoned").clone();
        let slot = Self::new(payload, generation);
        slot.compat_segment_ref
            .set(Arc::clone(segment))
            .expect("fresh GFA compatibility projection");
        slot
    }

    fn refresh_payload_cache(&mut self) {
        self.seq_len = self.segment.len();
        self.cyclical = self.segment.cyclical;
        self.group = self.segment.group;
        self.frame = self.segment.frame;
        self.left_len = self.segment.left_len;
        self.right_len = self.segment.right_len;
        self.kmer_count = self.segment.kmer_count;
        self.left_kmer_count = self.segment.left_kmer_count;
        self.right_kmer_count = self.segment.right_kmer_count;
        self.num = self.segment.num;
        self.left_check = self.segment.left_check;
        self.right_check = self.segment.right_check;
        self.marked_for_erase = self.segment.marked_for_erase;
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd)]
struct GfaPathKey {
    len: i32,
    left: i32,
    right: i32,
    segments: Vec<GfaSegmentId>,
}

impl GfaPath {
    pub fn new(segments: VecDeque<GfaSegmentRef>, left: i32, right: i32, len: i32) -> Self {
        let current_pos = segments
            .front()
            .map(|segment| GfaPosition::new(Arc::clone(segment), left))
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
            Some(self.current_pos.clone())
        }
    }

    pub fn step_right(&mut self, graph: &GfaGraph) -> Option<GfaPosition> {
        let _ = graph;
        self.current_position()?;
        self.current_pos.pos += 1;
        if self.current_seg < self.segments.len().saturating_sub(1) {
            let segment = self.current_pos.segment.as_ref()?;
            let segment_len = segment.lock().expect("GFA segment mutex poisoned").len() as i32;
            if self.current_pos.pos == segment_len {
                self.current_seg += 1;
                self.current_pos.segment = Some(Arc::clone(&self.segments[self.current_seg]));
                self.current_pos.pos = 0;
            }
        }
        self.current_position()
    }

    pub fn step_left(&mut self, graph: &GfaGraph) -> Option<GfaPosition> {
        let _ = graph;
        self.current_position()?;
        self.current_pos.pos -= 1;
        if self.current_pos.pos < 0 && self.current_seg > 0 {
            self.current_seg -= 1;
            let segment = Arc::clone(&self.segments[self.current_seg]);
            self.current_pos.pos =
                segment.lock().expect("GFA segment mutex poisoned").len() as i32 - 1;
            self.current_pos.segment = Some(segment);
        }
        self.current_position()
    }

    pub fn jump_to_right_end(&mut self) -> Option<GfaPosition> {
        if self.segments.is_empty() {
            return None;
        }
        self.current_seg = self.segments.len() - 1;
        self.current_pos.segment = self.segments.back().map(Arc::clone);
        self.current_pos.pos = self.right;
        self.current_position()
    }

    pub fn jump_to_left_end(&mut self) -> Option<GfaPosition> {
        if self.segments.is_empty() {
            return None;
        }
        self.current_seg = 0;
        self.current_pos.segment = self.segments.front().map(Arc::clone);
        self.current_pos.pos = self.left;
        self.current_position()
    }

    pub fn sequence(&self, graph: &GfaGraph) -> String {
        let mut seq = String::new();
        for (path_idx, segment) in self.segments.iter().enumerate() {
            let registered_segment = graph.gfa_segment_id(segment);
            let slot = registered_segment.and_then(|segment_id| {
                graph
                    .segment_slots
                    .get(segment_id.index)
                    .filter(|slot| slot.live && slot.generation == segment_id.generation)
            });
            let fallback_segment;
            let segment = if let Some(slot) = slot {
                &slot.segment
            } else {
                fallback_segment = segment.lock().expect("GFA segment mutex poisoned");
                &fallback_segment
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
                    seq.push(gfa_base_char(*base));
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
            .front()
            .map(|segment| GfaPosition::new(Arc::clone(segment), self.left))
    }

    pub fn right_end(&self) -> Option<GfaPosition> {
        self.segments
            .back()
            .map(|segment| GfaPosition::new(Arc::clone(segment), self.right))
    }

    pub fn clip_right(&mut self, graph: &GfaGraph, mut clip: i32) {
        let _ = graph;
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            if self.right < clip {
                clip -= self.right + 1;
                self.segments.pop_back();
                if self.segments.is_empty() {
                    self.right = -1;
                    self.current_seg = 0;
                    self.current_pos = GfaPosition::default();
                    break;
                }
                let last = Arc::clone(self.segments.back().unwrap());
                self.right = last.lock().expect("GFA segment mutex poisoned").len() as i32 - 1;
                if self.current_seg == self.segments.len() {
                    self.current_seg = self.segments.len() - 1;
                    self.current_pos.segment = Some(last);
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
        let _ = graph;
        self.len -= clip;
        while clip > 0 && !self.segments.is_empty() {
            let first = Arc::clone(&self.segments[0]);
            let slen = first.lock().expect("GFA segment mutex poisoned").len() as i32 - self.left;
            if slen <= clip {
                clip -= slen;
                self.segments.pop_front();
                self.left = 0;
                if self.segments.is_empty() {
                    self.right = -1;
                    self.current_seg = 0;
                    self.current_pos = GfaPosition::default();
                    break;
                }
                if self.current_seg == 0 {
                    self.current_pos.segment = Some(Arc::clone(&self.segments[0]));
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
        self.segments
            .iter()
            .zip(self.segments.iter().skip(1))
            .all(|(left, right)| {
                let Some(left_id) = graph.gfa_segment_id(left) else {
                    return false;
                };
                let Some(right_id) = graph.gfa_segment_id(right) else {
                    return false;
                };
                graph.segment_slots[left_id.index]
                    .right_connections
                    .iter()
                    .any(|connection| *connection == right_id)
            })
    }

    pub fn hash(&self, graph: &GfaGraph) -> usize {
        self.segments.iter().fold(0_usize, |hash, segment| {
            let Some(segment_id) = graph.gfa_segment_id(segment) else {
                return hash ^ (Arc::as_ptr(segment) as usize);
            };
            let canonical = graph.segment_slots[segment_id.index]
                .copy_of
                .unwrap_or(segment_id);
            hash ^ canonical.index ^ ((canonical.generation as usize) << 32)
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
                .all(|(left, right)| {
                    let Some(left_id) = graph.gfa_segment_id(left) else {
                        return Arc::ptr_eq(left, right);
                    };
                    let Some(right_id) = graph.gfa_segment_id(right) else {
                        return Arc::ptr_eq(left, right);
                    };
                    graph.segment_slots[left_id.index]
                        .copy_of
                        .unwrap_or(left_id)
                        == graph.segment_slots[right_id.index]
                            .copy_of
                            .unwrap_or(right_id)
                })
    }
}

/// SAUTE-style in-memory GFA graph produced by `GuidedGraph::get_gfa_graph`.
#[derive(Debug, Default)]
pub struct GfaGraph {
    #[cfg(test)]
    pub(crate) segments: LinkedList<GfaSegmentRef>,
    segment_slots: Vec<GfaSegmentSlot>,
    segment_free: Vec<usize>,
    segment_head: Option<GfaSegmentId>,
    segment_tail: Option<GfaSegmentId>,
    pub(crate) target: String,
    pub(crate) k_signature: Vec<usize>,
    pub(crate) kmer_len: usize,
    pub(crate) score: usize,
    pub(crate) id: i32,
    pub(crate) sentinel: u8,
    pub(crate) size: usize,
    pub(crate) is_aa: bool,
    pub(crate) max_num: i32,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct GfaGraphStorageStats {
    pub graphs: usize,
    pub live_segments: usize,
    pub segment_slots_len: usize,
    pub segment_slots_capacity: usize,
    pub segment_free_len: usize,
    pub bases_len: usize,
    pub bases_capacity: usize,
    pub forks_len: usize,
    pub forks_capacity: usize,
    pub evidence_rows_len: usize,
    pub evidence_rows_capacity: usize,
    pub evidence_entries_len: usize,
    pub evidence_entries_capacity: usize,
    pub left_connections: usize,
    pub right_connections: usize,
    pub compat_refs: usize,
    pub estimated_bytes: usize,
}

impl GfaGraphStorageStats {
    pub fn add_assign(&mut self, other: Self) {
        self.graphs += other.graphs;
        self.live_segments += other.live_segments;
        self.segment_slots_len += other.segment_slots_len;
        self.segment_slots_capacity += other.segment_slots_capacity;
        self.segment_free_len += other.segment_free_len;
        self.bases_len += other.bases_len;
        self.bases_capacity += other.bases_capacity;
        self.forks_len += other.forks_len;
        self.forks_capacity += other.forks_capacity;
        self.evidence_rows_len += other.evidence_rows_len;
        self.evidence_rows_capacity += other.evidence_rows_capacity;
        self.evidence_entries_len += other.evidence_entries_len;
        self.evidence_entries_capacity += other.evidence_entries_capacity;
        self.left_connections += other.left_connections;
        self.right_connections += other.right_connections;
        self.compat_refs += other.compat_refs;
        self.estimated_bytes += other.estimated_bytes;
    }
}

impl Clone for GfaGraph {
    fn clone(&self) -> Self {
        let mut old_to_new: HashMap<GfaSegmentId, GfaSegmentId> = HashMap::new();
        let ordered_ids = self.segment_ids_in_order();

        let mut graph = Self {
            #[cfg(test)]
            segments: LinkedList::new(),
            segment_slots: Vec::new(),
            segment_free: Vec::new(),
            segment_head: None,
            segment_tail: None,
            target: self.target.clone(),
            k_signature: self.k_signature.clone(),
            kmer_len: self.kmer_len,
            score: self.score,
            id: self.id,
            sentinel: self.sentinel,
            size: self.size,
            is_aa: self.is_aa,
            max_num: self.max_num,
        };
        let mut max_num = self.max_num;

        for segment_id in &ordered_ids {
            let slot = self
                .segment_slots
                .get(segment_id.index)
                .filter(|slot| slot.live && slot.generation == segment_id.generation)
                .expect("GFA segment id missing during graph clone");
            let mut segment_copy = slot.segment.clone();
            segment_copy.left_connections.clear();
            segment_copy.right_connections.clear();
            segment_copy.copy_of = None;
            max_num += 1;
            segment_copy.num = max_num;
            let new_id = graph.register_segment_back(segment_copy);
            #[cfg(test)]
            graph.segments.push_back(
                graph
                    .gfa_segment_by_id(new_id)
                    .expect("GFA segment id missing during graph clone projection"),
            );
            old_to_new.insert(*segment_id, new_id);
        }

        graph.max_num = max_num;
        for original_id in &ordered_ids {
            let Some(new_id) = old_to_new.get(original_id).copied() else {
                continue;
            };
            let slot = &self.segment_slots[original_id.index];
            graph.segment_slots[new_id.index].left_connections = slot
                .left_connections
                .iter()
                .filter_map(|connection| old_to_new.get(connection).copied())
                .collect();
            graph.segment_slots[new_id.index].right_connections = slot
                .right_connections
                .iter()
                .filter_map(|connection| old_to_new.get(connection).copied())
                .collect();
            graph.segment_slots[new_id.index].copy_of = slot
                .copy_of
                .and_then(|copy_of| old_to_new.get(&copy_of).copied());
        }
        graph.sync_segment_ref_links_from_ids_many(graph.segment_ids_in_order());
        debug_assert!(graph.check_segment_arena());
        debug_assert!(graph.check_segment_id_links());

        graph
    }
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
        self.segment_ids_in_order().len()
    }

    pub fn is_empty(&self) -> bool {
        self.segment_head.is_none()
    }

    pub fn target(&self) -> &str {
        &self.target
    }

    pub fn kmer_len(&self) -> usize {
        self.kmer_len
    }

    pub fn id(&self) -> i32 {
        self.id
    }

    pub fn is_aa(&self) -> bool {
        self.is_aa
    }

    pub fn storage_stats(&self) -> GfaGraphStorageStats {
        let mut stats = GfaGraphStorageStats {
            graphs: 1,
            segment_slots_len: self.segment_slots.len(),
            segment_slots_capacity: self.segment_slots.capacity(),
            segment_free_len: self.segment_free.len(),
            estimated_bytes: self.segment_slots.capacity() * std::mem::size_of::<GfaSegmentSlot>()
                + self.segment_free.capacity() * std::mem::size_of::<usize>()
                + self.target.capacity()
                + self.k_signature.capacity() * std::mem::size_of::<usize>(),
            ..GfaGraphStorageStats::default()
        };
        for slot in &self.segment_slots {
            if !slot.live {
                continue;
            }
            stats.live_segments += 1;
            stats.bases_len += slot.segment.seq.len();
            stats.bases_capacity += slot.segment.seq.capacity();
            stats.forks_len += slot.segment.forks.len();
            stats.forks_capacity += slot.segment.forks.capacity();
            stats.evidence_rows_len +=
                slot.segment.left_kmers.len() + slot.segment.right_kmers.len();
            stats.evidence_rows_capacity +=
                slot.segment.left_kmers.capacity() + slot.segment.right_kmers.capacity();
            stats.evidence_entries_len +=
                slot.segment.left_kmers.entries_len() + slot.segment.right_kmers.entries_len();
            stats.evidence_entries_capacity += slot.segment.left_kmers.entries_capacity()
                + slot.segment.right_kmers.entries_capacity();
            stats.left_connections += slot.left_connections.len();
            stats.right_connections += slot.right_connections.len();
            stats.compat_refs += usize::from(slot.compat_segment_ref.get().is_some());
            stats.estimated_bytes += slot.segment.seq.capacity() * std::mem::size_of::<GfaBase>()
                + slot.segment.forks.capacity() * std::mem::size_of::<i32>()
                + slot.segment.left_kmers.capacity_bytes()
                + slot.segment.right_kmers.capacity_bytes();
        }
        stats
    }

    pub fn segment_refs_in_order(&self) -> Vec<GfaSegmentRef> {
        let ids = self.segment_ids_in_order();
        let refs = ids
            .iter()
            .filter_map(|id| self.gfa_segment_ref_by_id(*id))
            .collect::<Vec<_>>();
        for id in ids {
            self.sync_segment_ref_payload_from_slot_force(id);
            self.sync_segment_ref_links_from_ids_force(id);
        }
        refs
    }

    pub(crate) fn set_frames_from_left_len_mod3(&mut self) {
        let ids = self.segment_ids_in_order();
        for segment_id in ids.iter().copied() {
            {
                let slot = &mut self.segment_slots[segment_id.index];
                slot.frame = slot.left_len.rem_euclid(3);
                slot.segment.frame = slot.frame;
            }
        }
        for segment_id in ids {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    pub(crate) fn set_group_for_all_segments(&mut self, group: i32) {
        let ids = self.segment_ids_in_order();
        for segment_id in ids.iter().copied() {
            {
                let slot = &mut self.segment_slots[segment_id.index];
                slot.group = group;
                slot.segment.group = group;
            }
        }
        for segment_id in ids {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    pub(crate) fn sequence_signature(&self) -> Vec<Vec<GfaBase>> {
        self.segment_ids_in_order()
            .into_iter()
            .filter_map(|segment_id| self.segment_slots.get(segment_id.index))
            .filter(|slot| slot.live)
            .map(|slot| slot.segment.seq.clone())
            .collect()
    }

    pub(crate) fn connection_sequence_signature(
        &self,
    ) -> Vec<(usize, Vec<Vec<GfaBase>>, usize, Vec<Vec<GfaBase>>)> {
        self.segment_ids_in_order()
            .into_iter()
            .filter_map(|segment_id| {
                let right_ids = self.right_connection_ids(segment_id)?;
                let left_ids = self.left_connection_ids(segment_id)?;
                let right = right_ids
                    .iter()
                    .filter_map(|right_id| self.segment_slots.get(right_id.index))
                    .filter(|slot| slot.live)
                    .map(|slot| slot.segment.seq.clone())
                    .collect();
                let left = left_ids
                    .iter()
                    .filter_map(|left_id| self.segment_slots.get(left_id.index))
                    .filter(|slot| slot.live)
                    .map(|slot| slot.segment.seq.clone())
                    .collect();
                Some((right_ids.len(), right, left_ids.len(), left))
            })
            .collect()
    }

    pub(crate) fn clear_not_aligned_lengths(&mut self) {
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            slot.left_len = 0;
            slot.right_len = 0;
            slot.segment.left_len = 0;
            slot.segment.right_len = 0;
        }
        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    pub(crate) fn propagate_not_aligned_lengths(&mut self) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            for segment_id in self.segment_ids_in_order() {
                let Some(slot) = self.segment_slots.get(segment_id.index) else {
                    continue;
                };
                if !slot.live || slot.generation != segment_id.generation {
                    continue;
                }
                let len = slot.seq_len as i32;
                let left_len = slot.left_len;
                if left_len > len {
                    let propagated = left_len - len;
                    let right_connections = self
                        .right_connection_ids(segment_id)
                        .map(|connections| connections.iter().copied().collect::<Vec<_>>())
                        .unwrap_or_default();
                    for target_id in right_connections {
                        let Some(target) = self.segment_slots.get_mut(target_id.index) else {
                            continue;
                        };
                        if !target.live || target.generation != target_id.generation {
                            continue;
                        }
                        target.left_len = propagated;
                        target.segment.left_len = propagated;
                        if target.left_len > target.seq_len as i32 {
                            keep_doing = true;
                        }
                    }
                    let slot = &mut self.segment_slots[segment_id.index];
                    slot.left_len = len;
                    slot.segment.left_len = len;
                }
                let right_len = self.segment_slots[segment_id.index].right_len;
                if right_len > len {
                    let propagated = right_len - len;
                    let left_connections = self
                        .left_connection_ids(segment_id)
                        .map(|connections| connections.iter().copied().collect::<Vec<_>>())
                        .unwrap_or_default();
                    for target_id in left_connections {
                        let Some(target) = self.segment_slots.get_mut(target_id.index) else {
                            continue;
                        };
                        if !target.live || target.generation != target_id.generation {
                            continue;
                        }
                        target.right_len = propagated;
                        target.segment.right_len = propagated;
                        if target.right_len > target.seq_len as i32 {
                            keep_doing = true;
                        }
                    }
                    let slot = &mut self.segment_slots[segment_id.index];
                    slot.right_len = len;
                    slot.segment.right_len = len;
                }
            }
        }
        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    pub(crate) fn clear_not_aligned_with_aligned_connections(&mut self) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            for segment_id in self.segment_ids_in_order() {
                let Some(slot) = self.segment_slots.get(segment_id.index) else {
                    continue;
                };
                if !slot.live || slot.generation != segment_id.generation {
                    continue;
                }
                if slot.left_len > 0 {
                    let left_connections = self
                        .left_connection_ids(segment_id)
                        .map(|connections| connections.iter().copied().collect::<Vec<_>>())
                        .unwrap_or_default();
                    let clear = left_connections.iter().any(|left_id| {
                        self.segment_slots.get(left_id.index).is_some_and(|seg| {
                            seg.live
                                && seg.generation == left_id.generation
                                && seg.left_len < seg.seq_len as i32
                        })
                    });
                    if clear {
                        let slot = &mut self.segment_slots[segment_id.index];
                        slot.left_len = 0;
                        slot.segment.left_len = 0;
                        keep_doing = true;
                    }
                }
                if self.segment_slots[segment_id.index].right_len > 0 {
                    let right_connections = self
                        .right_connection_ids(segment_id)
                        .map(|connections| connections.iter().copied().collect::<Vec<_>>())
                        .unwrap_or_default();
                    let clear = right_connections.iter().any(|right_id| {
                        self.segment_slots.get(right_id.index).is_some_and(|seg| {
                            seg.live
                                && seg.generation == right_id.generation
                                && seg.right_len < seg.seq_len as i32
                        })
                    });
                    if clear {
                        let slot = &mut self.segment_slots[segment_id.index];
                        slot.right_len = 0;
                        slot.segment.right_len = 0;
                        keep_doing = true;
                    }
                }
            }
        }
        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    pub(crate) fn clip_not_aligned_segments(&mut self) {
        let mut remove = Vec::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let len = slot.seq_len as i32;
            if slot.left_len >= len || slot.right_len >= len {
                remove.push(segment_id);
            } else if slot.left_len > 0 {
                let clip = slot.left_len as usize;
                slot.segment.seq.drain(0..clip);
                slot.segment.forks.drain(0..clip);
                slot.seq_len = slot.segment.len();
                slot.left_len = slot.segment.left_len;
                self.clear_left_connections_id(segment_id);
            } else if slot.right_len > 0 {
                let keep_len = slot.segment.seq.len() - slot.right_len as usize;
                slot.segment.seq.truncate(keep_len);
                slot.segment.forks.truncate(keep_len);
                slot.seq_len = slot.segment.len();
                slot.right_len = slot.segment.right_len;
                self.clear_right_connections_id(segment_id);
            }
        }
        for segment_id in remove {
            self.remove_segment_id(segment_id);
        }
    }

    /// Port of `GFAGraph::ReverseComplement`.
    pub fn reverse_complement(&mut self) {
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            slot.segment.reverse_complement(self.kmer_len);
            std::mem::swap(&mut slot.left_connections, &mut slot.right_connections);
            slot.seq_len = slot.segment.len();
            slot.left_len = slot.segment.left_len;
            slot.right_len = slot.segment.right_len;
            slot.left_kmer_count = slot.segment.left_kmer_count;
            slot.right_kmer_count = slot.segment.right_kmer_count;
            slot.left_check = slot.segment.left_check;
            slot.right_check = slot.segment.right_check;
        }
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
        debug_assert!(self.check_segment_id_links());
        debug_assert!(self.check_connections());
    }

    pub fn k_signature(&self) -> &[usize] {
        &self.k_signature
    }

    pub fn score(&self) -> usize {
        self.score
    }

    pub fn sentinel(&self) -> u8 {
        self.sentinel
    }

    pub fn max_num(&self) -> i32 {
        self.max_num
    }

    pub fn gfa_segment_id(&self, segment: &GfaSegmentRef) -> Option<GfaSegmentId> {
        if let Ok(segment_guard) = segment.try_lock() {
            if let Some(id) = segment_guard
                .graph_id
                .filter(|id| self.segment_is_live(*id))
            {
                return Some(id);
            }
        }
        let ptr = Arc::as_ptr(segment) as usize;
        self.segment_ids_in_order().into_iter().find(|id| {
            self.segment_slots
                .get(id.index)
                .filter(|slot| slot.live && slot.generation == id.generation)
                .and_then(|slot| slot.compat_segment_ref.get())
                .is_some_and(|stored| Arc::as_ptr(stored) as usize == ptr)
        })
    }

    pub fn gfa_segment_by_id(&self, id: GfaSegmentId) -> Option<GfaSegmentRef> {
        let segment = self.gfa_segment_ref_by_id(id)?;
        self.sync_segment_ref_payload_from_slot_force(id);
        self.sync_segment_ref_links_from_ids_force(id);
        Some(segment)
    }

    pub(crate) fn gfa_segment_ref_by_id(&self, id: GfaSegmentId) -> Option<GfaSegmentRef> {
        let slot = self
            .segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)?;
        Some(Arc::clone(slot.compat_segment_ref.get_or_init(|| {
            let mut segment = slot.segment.clone();
            segment.graph_id = Some(id);
            Arc::new(Mutex::new(segment))
        })))
    }

    fn existing_gfa_segment_ref_by_id(&self, id: GfaSegmentId) -> Option<GfaSegmentRef> {
        let slot = self
            .segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)?;
        slot.compat_segment_ref.get().map(Arc::clone)
    }

    fn segment_id_from_weak(&self, segment: &GfaSegmentWeakRef) -> Option<GfaSegmentId> {
        segment
            .upgrade()
            .and_then(|segment| self.gfa_segment_id(&segment))
    }

    fn connection_ids_from_weak_list(
        &self,
        connections: &LinkedList<GfaSegmentWeakRef>,
    ) -> LinkedList<GfaSegmentId> {
        connections
            .iter()
            .filter_map(|connection| self.segment_id_from_weak(connection))
            .collect()
    }

    fn slot_connection_contains(connections: &LinkedList<GfaSegmentId>, id: GfaSegmentId) -> bool {
        connections.iter().any(|connection| *connection == id)
    }

    fn slot_connection_push_front_unique(
        connections: &mut LinkedList<GfaSegmentId>,
        id: GfaSegmentId,
    ) {
        if !Self::slot_connection_contains(connections, id) {
            connections.push_front(id);
        }
    }

    fn slot_connection_remove(connections: &mut LinkedList<GfaSegmentId>, id: GfaSegmentId) {
        let old = std::mem::take(connections);
        for connection in old {
            if connection != id {
                connections.push_back(connection);
            }
        }
    }

    fn live_left_connection_after(
        &self,
        segment: GfaSegmentId,
        after: Option<GfaSegmentId>,
    ) -> Option<GfaSegmentId> {
        let connections = &self.segment_slots[segment.index].left_connections;
        let mut found_after = after.is_none();
        for connection in connections {
            if !self.segment_is_live(*connection) {
                continue;
            }
            if found_after {
                return Some(*connection);
            }
            if Some(*connection) == after {
                found_after = true;
            }
        }
        None
    }

    fn live_right_connection_after(
        &self,
        segment: GfaSegmentId,
        after: Option<GfaSegmentId>,
    ) -> Option<GfaSegmentId> {
        let connections = &self.segment_slots[segment.index].right_connections;
        let mut found_after = after.is_none();
        for connection in connections {
            if !self.segment_is_live(*connection) {
                continue;
            }
            if found_after {
                return Some(*connection);
            }
            if Some(*connection) == after {
                found_after = true;
            }
        }
        None
    }

    fn check_segment_arena(&self) -> bool {
        #[cfg(test)]
        {
            let live_count = self.segment_slots.iter().filter(|slot| slot.live).count();
            if live_count != self.segments.len() {
                return false;
            }
        }

        #[cfg(test)]
        let list_ptrs = self
            .segments
            .iter()
            .map(|segment| Arc::as_ptr(segment) as usize)
            .collect::<Vec<_>>();

        #[cfg(test)]
        let mut arena_ptrs = Vec::new();
        let mut seen = HashSet::new();
        let mut previous = None;
        let mut current = self.segment_head;
        while let Some(id) = current {
            if !seen.insert(id) {
                return false;
            }
            let Some(slot) = self.segment_slots.get(id.index) else {
                return false;
            };
            if !slot.live || slot.generation != id.generation || slot.prev != previous {
                return false;
            }
            #[cfg(test)]
            {
                let Some(segment) = slot.compat_segment_ref.get() else {
                    return false;
                };
                let ptr = Arc::as_ptr(segment) as usize;
                if let Ok(segment_guard) = segment.try_lock() {
                    if segment_guard.graph_id != Some(id) {
                        return false;
                    }
                }
                arena_ptrs.push(ptr);
            }
            #[cfg(not(test))]
            {
                if slot.segment.graph_id != Some(id) {
                    return false;
                }
            }
            previous = Some(id);
            current = slot.next;
        }
        #[cfg(test)]
        {
            previous == self.segment_tail && arena_ptrs == list_ptrs
        }
        #[cfg(not(test))]
        {
            previous == self.segment_tail
        }
    }

    #[cfg(test)]
    fn rebuild_segment_id_links_from_refs(&mut self) {
        let live_ids = self.segment_ids_in_order();
        for id in live_ids {
            self.sync_segment_id_links_from_refs(id);
        }
    }

    #[cfg(test)]
    fn sync_segment_id_links_from_refs(&mut self, id: GfaSegmentId) {
        let Some(segment) = self.gfa_segment_ref_by_id(id) else {
            return;
        };
        let (left_connections, right_connections, copy_of) = {
            let segment = segment.lock().expect("GFA segment mutex poisoned");
            (
                self.connection_ids_from_weak_list(&segment.left_connections),
                self.connection_ids_from_weak_list(&segment.right_connections),
                segment
                    .copy_of
                    .as_ref()
                    .and_then(|copy_of| self.segment_id_from_weak(copy_of)),
            )
        };
        let slot = &mut self.segment_slots[id.index];
        slot.left_connections = left_connections;
        slot.right_connections = right_connections;
        slot.copy_of = copy_of;
    }

    fn sync_segment_id_links_from_slot_payload(&mut self, id: GfaSegmentId) {
        let Some(slot) = self
            .segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
        else {
            return;
        };
        let left_connections = self.connection_ids_from_weak_list(&slot.segment.left_connections);
        let right_connections = self.connection_ids_from_weak_list(&slot.segment.right_connections);
        let copy_of = slot
            .segment
            .copy_of
            .as_ref()
            .and_then(|copy_of| self.segment_id_from_weak(copy_of));
        let slot = &mut self.segment_slots[id.index];
        slot.left_connections = left_connections;
        slot.right_connections = right_connections;
        slot.copy_of = copy_of;
    }

    fn segment_ref_has_external_owner(&self, id: GfaSegmentId) -> bool {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .and_then(|slot| slot.compat_segment_ref.get())
            .is_some_and(|segment_ref| Arc::strong_count(segment_ref) > 1)
    }

    fn sync_segment_ref_links_from_ids(&self, id: GfaSegmentId) {
        if !self.segment_ref_has_external_owner(id) {
            return;
        }
        self.sync_segment_ref_links_from_ids_force(id);
    }

    fn sync_segment_ref_links_from_ids_force(&self, id: GfaSegmentId) {
        let (left_connections, right_connections, copy_of) = {
            let slot = &self.segment_slots[id.index];
            (
                slot.left_connections
                    .iter()
                    .filter_map(|left_id| self.existing_gfa_segment_ref_by_id(*left_id))
                    .map(|left| Arc::downgrade(&left))
                    .collect::<LinkedList<_>>(),
                slot.right_connections
                    .iter()
                    .filter_map(|right_id| self.existing_gfa_segment_ref_by_id(*right_id))
                    .map(|right| Arc::downgrade(&right))
                    .collect::<LinkedList<_>>(),
                slot.copy_of
                    .and_then(|copy_of| self.existing_gfa_segment_ref_by_id(copy_of))
                    .map(|copy_of| Arc::downgrade(&copy_of)),
            )
        };
        if let Some(segment_ref) = self.existing_gfa_segment_ref_by_id(id) {
            let mut segment_ref = segment_ref.lock().expect("GFA segment mutex poisoned");
            segment_ref.left_connections = left_connections;
            segment_ref.right_connections = right_connections;
            segment_ref.copy_of = copy_of;
        }
    }

    fn sync_segment_ref_links_from_ids_many(&self, ids: impl IntoIterator<Item = GfaSegmentId>) {
        for id in ids {
            self.sync_segment_ref_links_from_ids(id);
        }
    }

    fn sync_segment_ref_payload_from_slot(&self, id: GfaSegmentId) {
        if !self.segment_ref_has_external_owner(id) {
            return;
        }
        self.sync_segment_ref_payload_from_slot_force(id);
    }

    fn sync_segment_ref_payload_from_slot_force(&self, id: GfaSegmentId) {
        let Some(slot) = self.segment_slots.get(id.index) else {
            return;
        };
        if !slot.live || slot.generation != id.generation {
            return;
        }
        let Some(segment_ref) = slot.compat_segment_ref.get() else {
            return;
        };
        let mut segment_ref = segment_ref.lock().expect("GFA segment mutex poisoned");
        let left_connections = std::mem::take(&mut segment_ref.left_connections);
        let right_connections = std::mem::take(&mut segment_ref.right_connections);
        let copy_of = segment_ref.copy_of.take();
        *segment_ref = slot.segment.clone();
        segment_ref.left_connections = left_connections;
        segment_ref.right_connections = right_connections;
        segment_ref.copy_of = copy_of;
    }

    #[cfg(test)]
    fn sync_segment_slot_payload_cache_from_ref(&mut self, id: GfaSegmentId) {
        let Some(segment) = self.gfa_segment_ref_by_id(id) else {
            return;
        };
        let segment_payload = { segment.lock().expect("GFA segment mutex poisoned").clone() };
        if let Some(slot) = self.segment_slots.get_mut(id.index) {
            if slot.live && slot.generation == id.generation {
                slot.segment = segment_payload;
                slot.refresh_payload_cache();
            }
        }
    }

    fn check_segment_id_links(&self) -> bool {
        for id in self.segment_ids_in_order() {
            if !self.check_segment_id_link(id) {
                return false;
            }
        }
        true
    }

    fn check_segment_id_link(&self, id: GfaSegmentId) -> bool {
        let Some(slot) = self.segment_slots.get(id.index) else {
            return false;
        };
        if !slot.live || slot.generation != id.generation {
            return false;
        }
        for left_id in &slot.left_connections {
            let Some(left_slot) = self.segment_slots.get(left_id.index) else {
                return false;
            };
            if !left_slot.live || left_slot.generation != left_id.generation {
                return false;
            }
        }
        for right_id in &slot.right_connections {
            let Some(right_slot) = self.segment_slots.get(right_id.index) else {
                return false;
            };
            if !right_slot.live || right_slot.generation != right_id.generation {
                return false;
            }
        }
        slot.copy_of
            .is_none_or(|copy_of| self.segment_is_live(copy_of))
    }

    #[cfg(test)]
    fn check_segment_ref_mirrors(&self) -> bool {
        self.segment_ids_in_order()
            .into_iter()
            .all(|id| self.check_segment_ref_mirror(id))
    }

    #[cfg(test)]
    fn check_segment_ref_mirror(&self, id: GfaSegmentId) -> bool {
        let Some(segment) = self.gfa_segment_ref_by_id(id) else {
            return false;
        };
        let slot = &self.segment_slots[id.index];
        let (left_connections, right_connections, copy_of) = {
            let segment = segment.lock().expect("GFA segment mutex poisoned");
            (
                self.connection_ids_from_weak_list(&segment.left_connections),
                self.connection_ids_from_weak_list(&segment.right_connections),
                segment
                    .copy_of
                    .as_ref()
                    .and_then(|copy_of| self.segment_id_from_weak(copy_of)),
            )
        };
        slot.left_connections == left_connections
            && slot.right_connections == right_connections
            && slot.copy_of == copy_of
    }

    fn segment_is_live(&self, id: GfaSegmentId) -> bool {
        self.segment_slots
            .get(id.index)
            .is_some_and(|slot| slot.live && slot.generation == id.generation)
    }

    fn two_live_segment_slots_mut(
        &mut self,
        left: GfaSegmentId,
        right: GfaSegmentId,
    ) -> Option<(&mut GfaSegmentSlot, &mut GfaSegmentSlot)> {
        if left.index == right.index {
            return None;
        }
        let (left_slot, right_slot) = if left.index < right.index {
            let (head, tail) = self.segment_slots.split_at_mut(right.index);
            (&mut head[left.index], &mut tail[0])
        } else {
            let (head, tail) = self.segment_slots.split_at_mut(left.index);
            (&mut tail[0], &mut head[right.index])
        };
        if !left_slot.live
            || left_slot.generation != left.generation
            || !right_slot.live
            || right_slot.generation != right.generation
        {
            return None;
        }
        Some((left_slot, right_slot))
    }

    pub fn segment_ids_in_order(&self) -> Vec<GfaSegmentId> {
        let mut ids = Vec::new();
        let mut current = self.segment_head;
        while let Some(id) = current {
            let Some(slot) = self.segment_slots.get(id.index) else {
                break;
            };
            if !slot.live || slot.generation != id.generation {
                break;
            }
            ids.push(id);
            current = slot.next;
        }
        ids
    }

    pub fn left_connection_ids(&self, id: GfaSegmentId) -> Option<&LinkedList<GfaSegmentId>> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| &slot.left_connections)
    }

    pub fn right_connection_ids(&self, id: GfaSegmentId) -> Option<&LinkedList<GfaSegmentId>> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| &slot.right_connections)
    }

    pub fn segment_len_i32(&self, id: GfaSegmentId) -> Option<i32> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.seq_len as i32)
    }

    pub fn segment_sequence_string(&self, id: GfaSegmentId) -> Option<String> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.segment.sequence_string())
    }

    pub fn segment_left_fork(&self, id: GfaSegmentId) -> Option<bool> {
        self.left_connection_ids(id)
            .map(|connections| connections.len() > 1)
    }

    pub fn segment_right_fork(&self, id: GfaSegmentId) -> Option<bool> {
        self.right_connection_ids(id)
            .map(|connections| connections.len() > 1)
    }

    pub fn segment_cyclical(&self, id: GfaSegmentId) -> Option<bool> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.cyclical)
    }

    pub fn segment_group(&self, id: GfaSegmentId) -> Option<i32> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.group)
    }

    pub fn segment_num(&self, id: GfaSegmentId) -> Option<i32> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.num)
    }

    pub fn segment_kmer_count(&self, id: GfaSegmentId) -> Option<usize> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.kmer_count)
    }

    pub fn segment_support_span(&self, id: GfaSegmentId) -> Option<i32> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.left_len + slot.seq_len as i32 + slot.right_len)
    }

    pub fn segment_total_kmer_count(&self, id: GfaSegmentId) -> Option<usize> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.left_kmer_count + slot.kmer_count + slot.right_kmer_count)
    }

    pub fn segment_marked_for_erase(&self, id: GfaSegmentId) -> Option<bool> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.marked_for_erase)
    }

    pub fn segment_left_check(&self, id: GfaSegmentId) -> Option<bool> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.left_check)
    }

    pub fn segment_right_check(&self, id: GfaSegmentId) -> Option<bool> {
        self.segment_slots
            .get(id.index)
            .filter(|slot| slot.live && slot.generation == id.generation)
            .map(|slot| slot.right_check)
    }

    fn set_segment_left_check(&mut self, id: GfaSegmentId, checked: bool) -> bool {
        let Some(slot) = self.segment_slots.get_mut(id.index) else {
            return false;
        };
        if !slot.live || slot.generation != id.generation {
            return false;
        }
        if slot.left_check == checked {
            return false;
        }
        slot.left_check = checked;
        slot.segment.left_check = checked;
        true
    }

    fn set_segment_right_check(&mut self, id: GfaSegmentId, checked: bool) -> bool {
        let Some(slot) = self.segment_slots.get_mut(id.index) else {
            return false;
        };
        if !slot.live || slot.generation != id.generation {
            return false;
        }
        if slot.right_check == checked {
            return false;
        }
        slot.right_check = checked;
        slot.segment.right_check = checked;
        true
    }

    fn set_segment_check_flags(&mut self, id: GfaSegmentId, left: bool, right: bool) -> bool {
        let left_changed = self.set_segment_left_check(id, left);
        let right_changed = self.set_segment_right_check(id, right);
        left_changed || right_changed
    }

    fn set_segment_marked_for_erase(&mut self, id: GfaSegmentId, marked: bool) -> bool {
        let Some(slot) = self.segment_slots.get_mut(id.index) else {
            return false;
        };
        if !slot.live || slot.generation != id.generation {
            return false;
        }
        if slot.marked_for_erase == marked {
            return false;
        }
        slot.marked_for_erase = marked;
        slot.segment.marked_for_erase = marked;
        true
    }

    fn set_segment_cyclical(&mut self, id: GfaSegmentId, cyclical: bool) -> bool {
        let Some(slot) = self.segment_slots.get_mut(id.index) else {
            return false;
        };
        if !slot.live || slot.generation != id.generation {
            return false;
        }
        if slot.cyclical == cyclical {
            return false;
        }
        slot.cyclical = cyclical;
        slot.segment.cyclical = cyclical;
        true
    }

    #[cfg(test)]
    fn rebuild_segment_projection_from_slots(&mut self) {
        let segments = self
            .segment_ids_in_order()
            .into_iter()
            .filter_map(|id| self.gfa_segment_ref_by_id(id))
            .collect::<LinkedList<_>>();
        self.segments = segments;
    }

    fn alloc_segment_slot(&mut self, segment: GfaSegment) -> GfaSegmentId {
        if let Some(index) = self.segment_free.pop() {
            let generation = self.segment_slots[index].generation;
            self.segment_slots[index] = GfaSegmentSlot::new(segment, generation);
            GfaSegmentId { index, generation }
        } else {
            let index = self.segment_slots.len();
            self.segment_slots.push(GfaSegmentSlot::new(segment, 0));
            GfaSegmentId {
                index,
                generation: 0,
            }
        }
    }

    fn set_segment_graph_id_for_slot(&mut self, id: GfaSegmentId, graph_id: Option<GfaSegmentId>) {
        let slot = &mut self.segment_slots[id.index];
        slot.segment.graph_id = graph_id;
        if let Some(segment_ref) = slot.compat_segment_ref.get() {
            segment_ref
                .lock()
                .expect("GFA segment mutex poisoned")
                .graph_id = graph_id;
        }
    }

    fn register_segment_back(&mut self, segment: GfaSegment) -> GfaSegmentId {
        let id = self.alloc_segment_slot(segment);
        self.set_segment_graph_id_for_slot(id, Some(id));
        let old_tail = self.segment_tail;
        self.segment_slots[id.index].prev = old_tail;
        self.segment_slots[id.index].next = None;
        if let Some(tail) = old_tail {
            self.segment_slots[tail.index].next = Some(id);
        } else {
            self.segment_head = Some(id);
        }
        self.segment_tail = Some(id);
        id
    }

    fn register_segment_front(&mut self, segment: GfaSegment) -> GfaSegmentId {
        let id = self.alloc_segment_slot(segment);
        self.set_segment_graph_id_for_slot(id, Some(id));
        let old_head = self.segment_head;
        self.segment_slots[id.index].prev = None;
        self.segment_slots[id.index].next = old_head;
        if let Some(head) = old_head {
            self.segment_slots[head.index].prev = Some(id);
        } else {
            self.segment_tail = Some(id);
        }
        self.segment_head = Some(id);
        id
    }

    fn unregister_segment_id(&mut self, id: GfaSegmentId) -> bool {
        if !self.segment_is_live(id) {
            return false;
        }
        let prev = self.segment_slots[id.index].prev;
        let next = self.segment_slots[id.index].next;
        if let Some(prev) = prev {
            self.segment_slots[prev.index].next = next;
        } else {
            self.segment_head = next;
        }
        if let Some(next) = next {
            self.segment_slots[next.index].prev = prev;
        } else {
            self.segment_tail = prev;
        }
        self.set_segment_graph_id_for_slot(id, None);
        let slot = &mut self.segment_slots[id.index];
        slot.live = false;
        slot.generation = slot.generation.wrapping_add(1);
        slot.prev = None;
        slot.next = None;
        slot.compat_segment_ref = OnceLock::new();
        slot.left_connections.clear();
        slot.right_connections.clear();
        slot.copy_of = None;
        self.segment_free.push(id.index);
        for slot in &mut self.segment_slots {
            if slot.live && slot.copy_of == Some(id) {
                slot.copy_of = None;
            }
        }
        true
    }

    #[cfg(test)]
    fn rebuild_segment_arena(&mut self) {
        let old_ids = self
            .segment_ids_in_order()
            .into_iter()
            .filter_map(|id| {
                self.gfa_segment_ref_by_id(id)
                    .map(|segment| (Arc::as_ptr(&segment) as usize, id))
            })
            .collect::<HashMap<_, _>>();
        let mut reused = HashSet::new();
        let ordered_segments: Vec<_> = self.segments.iter().cloned().collect();

        self.segment_free.clear();
        self.segment_head = None;
        self.segment_tail = None;

        for segment in ordered_segments {
            let ptr = Arc::as_ptr(&segment) as usize;
            let id = if let Some(id) = old_ids.get(&ptr).copied() {
                let mut payload = segment.lock().expect("GFA segment mutex poisoned").clone();
                payload.graph_id = Some(id);
                let slot = &mut self.segment_slots[id.index];
                slot.segment = payload;
                slot.compat_segment_ref = OnceLock::new();
                slot.compat_segment_ref
                    .set(Arc::clone(&segment))
                    .expect("rebuilt GFA compatibility projection");
                slot.live = true;
                slot.prev = self.segment_tail;
                slot.next = None;
                id
            } else {
                let index = self.segment_slots.len();
                self.segment_slots
                    .push(GfaSegmentSlot::from_ref(&segment, 0));
                let id = GfaSegmentId {
                    index,
                    generation: 0,
                };
                self.segment_slots[index].prev = self.segment_tail;
                id
            };
            if let Some(tail) = self.segment_tail {
                self.segment_slots[tail.index].next = Some(id);
            } else {
                self.segment_head = Some(id);
            }
            self.segment_tail = Some(id);
            self.segment_slots[id.index].segment.graph_id = Some(id);
            segment.lock().expect("GFA segment mutex poisoned").graph_id = Some(id);
            reused.insert(id.index);
        }

        for (index, slot) in self.segment_slots.iter_mut().enumerate() {
            if reused.contains(&index) {
                continue;
            }
            slot.segment.graph_id = None;
            if let Some(segment) = slot.compat_segment_ref.get() {
                segment.lock().expect("GFA segment mutex poisoned").graph_id = None;
            }
            if slot.live {
                slot.generation = slot.generation.wrapping_add(1);
            }
            slot.live = false;
            slot.compat_segment_ref = OnceLock::new();
            slot.prev = None;
            slot.next = None;
            slot.left_connections.clear();
            slot.right_connections.clear();
            slot.copy_of = None;
            self.segment_free.push(index);
        }
        self.rebuild_segment_id_links_from_refs();
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
    }

    /// Port of `GFAGraph::SegId`.
    pub fn seg_id(&self, segment: &GfaSegment) -> String {
        format!("{}:{}:{}", self.target, segment.group, segment.num)
    }

    fn seg_id_by_id(&self, segment: GfaSegmentId) -> Option<String> {
        Some(format!(
            "{}:{}:{}",
            self.target,
            self.segment_group(segment)?,
            self.segment_num(segment)?
        ))
    }

    /// Port of `GFAGraph::PrintGFA`.
    pub fn print_gfa<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let segment_name = self
                .seg_id_by_id(segment_id)
                .unwrap_or_else(|| self.seg_id(&slot.segment));
            let kmer_count = slot.kmer_count;
            let coverage = if self.is_aa {
                Self::format_gfa_coverage(kmer_count as f64 / 3.0)
            } else {
                Self::format_gfa_coverage(kmer_count as f64)
            };
            writeln!(
                out,
                "S\t{}\t{}\tKC:i:{}",
                segment_name,
                slot.segment.sequence_string(),
                coverage
            )?;
        }
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let right_connections = slot.right_connections.iter().copied().collect::<Vec<_>>();
            let left_id = self
                .seg_id_by_id(segment_id)
                .unwrap_or_else(|| self.seg_id(&slot.segment));
            for right_id in right_connections {
                let Some(right_slot) = self.segment_slots.get(right_id.index) else {
                    continue;
                };
                if !right_slot.live || right_slot.generation != right_id.generation {
                    continue;
                }
                let right_name = self
                    .seg_id_by_id(right_id)
                    .unwrap_or_else(|| self.seg_id(&right_slot.segment));
                writeln!(out, "L\t{}\t+\t{}\t+\t0M", left_id, right_name)?;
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
        if max_variants == 0 || self.is_empty() {
            return Ok(());
        }

        let max_stack = 2 * max_variants;
        let mut seg_scores: HashMap<GfaSegmentId, BTreeSet<(usize, i32)>> = HashMap::new();
        let mut current_segs = Vec::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_slots[segment_id.index]
                .right_connections
                .is_empty()
            {
                let Some(kmer_count) = self.segment_kmer_count(segment_id) else {
                    continue;
                };
                let Some(segment_len) = self.segment_len_i32(segment_id) else {
                    continue;
                };
                current_segs.push(segment_id);
                seg_scores
                    .entry(segment_id)
                    .or_default()
                    .insert((kmer_count, segment_len));
            }
        }
        while !current_segs.is_empty() {
            let mut next_step_segs = Vec::new();
            while let Some(rseg_id) = current_segs.pop() {
                let rscores = seg_scores.get(&rseg_id).cloned().unwrap_or_default();
                let left_connections = self.segment_slots[rseg_id.index]
                    .left_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for lseg_id in left_connections {
                    let Some(lseg_kmer_count) = self.segment_kmer_count(lseg_id) else {
                        continue;
                    };
                    let Some(lseg_len) = self.segment_len_i32(lseg_id) else {
                        continue;
                    };
                    let lscores = seg_scores.entry(lseg_id).or_default();
                    let old_len = lscores.len();
                    let min_score = lscores.iter().next().copied();
                    for score in &rscores {
                        lscores.insert((score.0 + lseg_kmer_count, score.1 + lseg_len));
                    }
                    while lscores.len() > max_stack {
                        let Some(first) = lscores.iter().next().copied() else {
                            break;
                        };
                        lscores.remove(&first);
                    }
                    if lscores.len() > old_len
                        || min_score.is_some_and(|min_score| {
                            lscores
                                .iter()
                                .next()
                                .is_some_and(|new_min| *new_min > min_score)
                        })
                    {
                        next_step_segs.push(lseg_id);
                    }
                }
            }
            current_segs = next_step_segs;
        }

        let mut ordered_lefts: BTreeMap<(usize, i32), Vec<GfaSegmentId>> = BTreeMap::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_slots[segment_id.index]
                .left_connections
                .is_empty()
            {
                if let Some(scores) = seg_scores.get(&segment_id) {
                    for score in scores {
                        ordered_lefts.entry(*score).or_default().push(segment_id);
                    }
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
            for segment in lefts {
                remaining_segments.push((segment, score, None));
            }
        }

        let mut total = 0_usize;
        let mut path: Vec<GfaSegmentId> = Vec::new();
        let mut path_score = (0_usize, 0_i32);
        while let Some((segment, score, left_segment)) = remaining_segments.pop() {
            if total >= max_variants {
                break;
            }
            match left_segment {
                Some(left_segment) => {
                    while path
                        .last()
                        .is_some_and(|path_segment| *path_segment != left_segment)
                    {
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
            path.push(segment);

            if self.segment_slots[segment.index]
                .right_connections
                .is_empty()
            {
                let mut seq = String::new();
                for path_segment_id in &path {
                    let Some(path_segment) = self.segment_slots.get(path_segment_id.index) else {
                        continue;
                    };
                    if !path_segment.live || path_segment.generation != path_segment_id.generation {
                        continue;
                    }
                    seq.push_str(&path_segment.segment.sequence_string());
                }
                if seqs.insert(seq.clone()) {
                    total += 1;
                    let group = self
                        .segment_head
                        .and_then(|segment_id| self.segment_group(segment_id))
                        .unwrap_or_default();
                    write!(out, ">{}:{}:{}:{}", self.target, group, total, path_score.0)?;
                    for path_segment in &path {
                        let Some(num) = self.segment_num(*path_segment) else {
                            continue;
                        };
                        write!(out, " {}", num)?;
                    }
                    writeln!(out, "\n{}", seq)?;
                }
            } else {
                let Some(kmer_count) = self.segment_kmer_count(segment) else {
                    continue;
                };
                let Some(segment_len) = self.segment_len_i32(segment) else {
                    continue;
                };
                let remaining_score = (score.0.saturating_sub(kmer_count), score.1 - segment_len);
                let right_connections = self.segment_slots[segment.index]
                    .right_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for right in right_connections {
                    if seg_scores
                        .get(&right)
                        .is_some_and(|scores| scores.contains(&remaining_score))
                    {
                        remaining_segments.push((right, remaining_score, Some(segment)));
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
        if max_variants == 0 || self.is_empty() {
            return Ok(());
        }

        let max_stack = 2 * max_variants;
        let mut seg_scores: HashMap<GfaSegmentId, BTreeSet<(usize, i32)>> = HashMap::new();
        let mut current_segs = Vec::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_slots[segment_id.index]
                .right_connections
                .is_empty()
            {
                let Some(kmer_count) = self.segment_kmer_count(segment_id) else {
                    continue;
                };
                let Some(segment_len) = self.segment_len_i32(segment_id) else {
                    continue;
                };
                current_segs.push(segment_id);
                seg_scores
                    .entry(segment_id)
                    .or_default()
                    .insert((kmer_count, segment_len));
            }
        }
        while !current_segs.is_empty() {
            let mut next_step_segs = Vec::new();
            while let Some(rseg_id) = current_segs.pop() {
                let rscores = seg_scores.get(&rseg_id).cloned().unwrap_or_default();
                let left_connections = self.segment_slots[rseg_id.index]
                    .left_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for lseg_id in left_connections {
                    let Some(lseg_kmer_count) = self.segment_kmer_count(lseg_id) else {
                        continue;
                    };
                    let Some(lseg_len) = self.segment_len_i32(lseg_id) else {
                        continue;
                    };
                    let lscores = seg_scores.entry(lseg_id).or_default();
                    let old_len = lscores.len();
                    let min_score = lscores.iter().next().copied();
                    for score in &rscores {
                        lscores.insert((score.0 + lseg_kmer_count, score.1 + lseg_len));
                    }
                    while lscores.len() > max_stack {
                        let Some(first) = lscores.iter().next().copied() else {
                            break;
                        };
                        lscores.remove(&first);
                    }
                    if lscores.len() > old_len
                        || min_score.is_some_and(|min_score| {
                            lscores
                                .iter()
                                .next()
                                .is_some_and(|new_min| *new_min > min_score)
                        })
                    {
                        next_step_segs.push(lseg_id);
                    }
                }
            }
            current_segs = next_step_segs;
        }

        let mut ordered_lefts: BTreeMap<(usize, i32), Vec<GfaSegmentId>> = BTreeMap::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_slots[segment_id.index]
                .left_connections
                .is_empty()
            {
                if let Some(scores) = seg_scores.get(&segment_id) {
                    for score in scores {
                        ordered_lefts.entry(*score).or_default().push(segment_id);
                    }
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
            for segment in lefts {
                remaining_segments.push((segment, score, None));
            }
        }

        let mut total = 0_usize;
        let mut path: Vec<GfaSegmentId> = Vec::new();
        let mut path_score = (0_usize, 0_i32);
        let mut seqs = BTreeSet::new();
        while let Some((segment, score, left_segment)) = remaining_segments.pop() {
            if total >= max_variants {
                break;
            }
            match left_segment {
                Some(left_segment) => {
                    while path
                        .last()
                        .is_some_and(|path_segment| *path_segment != left_segment)
                    {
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
            path.push(segment);

            if self.segment_slots[segment.index]
                .right_connections
                .is_empty()
            {
                let mut nuc_seq = String::new();
                for path_segment_id in &path {
                    let Some(path_segment) = self.segment_slots.get(path_segment_id.index) else {
                        continue;
                    };
                    if !path_segment.live || path_segment.generation != path_segment_id.generation {
                        continue;
                    }
                    nuc_seq.push_str(&path_segment.segment.sequence_string());
                }
                let seq = genetic_code.translate(&nuc_seq, false);
                if seqs.insert(seq.clone()) {
                    total += 1;
                    let group = self
                        .segment_head
                        .and_then(|segment_id| self.segment_group(segment_id))
                        .unwrap_or_default();
                    write!(out, ">{}:{}:{}:{}", self.target, group, total, path_score.0)?;
                    for path_segment in &path {
                        let Some(num) = self.segment_num(*path_segment) else {
                            continue;
                        };
                        write!(out, " {}", num)?;
                    }
                    writeln!(out, "\n{}", seq)?;
                }
            } else {
                let Some(kmer_count) = self.segment_kmer_count(segment) else {
                    continue;
                };
                let Some(segment_len) = self.segment_len_i32(segment) else {
                    continue;
                };
                let remaining_score = (score.0.saturating_sub(kmer_count), score.1 - segment_len);
                let right_connections = self.segment_slots[segment.index]
                    .right_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for right in right_connections {
                    if seg_scores
                        .get(&right)
                        .is_some_and(|scores| scores.contains(&remaining_score))
                    {
                        remaining_segments.push((right, remaining_score, Some(segment)));
                    }
                }
            }
        }
        Ok(())
    }

    /// Port of `GFAGraph::PrintSelectedVariants`.
    pub fn print_selected_variants<W: Write>(&self, out: &mut W) -> std::io::Result<()> {
        if self.is_empty() {
            return Ok(());
        }

        let mut variants: BTreeMap<String, (i32, i32, usize)> = BTreeMap::new();
        let mut included_segments: BTreeSet<GfaSegmentId> = BTreeSet::new();
        let mut included_edges: BTreeMap<(GfaSegmentId, GfaSegmentId), (usize, i32)> =
            BTreeMap::new();

        for segment_id in self.segment_ids_in_order() {
            if !included_segments.insert(segment_id) {
                continue;
            }
            let Some(path) = self.expand_to_max_ids(segment_id) else {
                continue;
            };
            let Some(score) = self.selected_segment_score_id(segment_id) else {
                continue;
            };
            let Some(segment_num) = self.segment_num(segment_id) else {
                continue;
            };
            let Some(sequence) = self.id_path_sequence(&path) else {
                continue;
            };
            variants.insert(sequence, (segment_num, segment_num, score.0));
            included_segments.extend(path.segments.iter().copied());
            for (left, right) in path.segments.iter().zip(path.segments.iter().skip(1)) {
                Self::max_assign_score(included_edges.entry((*left, *right)).or_default(), score);
            }
        }

        for left_id in self.segment_ids_in_order() {
            let right_connections = self.segment_slots[left_id.index]
                .right_connections
                .iter()
                .copied()
                .filter(|id| self.segment_is_live(*id))
                .collect::<Vec<_>>();
            for right_id in right_connections {
                let edge = (left_id, right_id);
                let Some(score) = self.selected_edge_score_id(left_id, right_id) else {
                    continue;
                };
                if included_edges.get(&edge).copied().unwrap_or_default() < score {
                    included_edges.insert(edge, score);
                    let Some(path) = self.expand_edge_to_max_ids(left_id, right_id) else {
                        continue;
                    };
                    let Some(left_num) = self.segment_num(left_id) else {
                        continue;
                    };
                    let Some(right_num) = self.segment_num(right_id) else {
                        continue;
                    };
                    let Some(sequence) = self.id_path_sequence(&path) else {
                        continue;
                    };
                    variants.insert(sequence, (left_num, right_num, score.0));
                    for (new_left, new_right) in
                        path.segments.iter().zip(path.segments.iter().skip(1))
                    {
                        Self::max_assign_score(
                            included_edges.entry((*new_left, *new_right)).or_default(),
                            score,
                        );
                    }
                }
            }
        }

        for (sequence, (left_num, right_num, score)) in variants {
            writeln!(
                out,
                ">Contig_{}:{}:{}:{}:{}\n{}",
                self.target,
                self.segment_head
                    .and_then(|segment_id| self.segment_group(segment_id))
                    .unwrap_or_default(),
                left_num,
                right_num,
                score,
                sequence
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
    /// C++ tracks `GFASegment` copies by list iterator. Rust stores graph-order
    /// segment ids and keys the copy-info table by original segment identity:
    /// `(not_checked_copies, checked_copies)`.
    pub(crate) fn recalculate_copy_info(
        &mut self,
        copies: &mut GfaCopyInfo,
        erased: &BTreeSet<GfaSegmentId>,
    ) {
        let keys: Vec<GfaSegmentId> = copies.keys().copied().collect();
        for key in keys {
            let Some((not_checked, checked)) = copies.get_mut(&key) else {
                continue;
            };

            not_checked.retain(|segment| !erased.contains(segment));
            checked.retain(|segment| !erased.contains(segment));

            if not_checked.is_empty() && checked.is_empty() {
                copies.remove(&key);
                continue;
            }

            if !erased.contains(&key) {
                continue;
            }

            let new_key = if not_checked.is_empty() {
                checked.remove(0)
            } else {
                not_checked.remove(0)
            };

            if let Some(slot) = self.segment_slots.get_mut(new_key.index) {
                if slot.live && slot.generation == new_key.generation {
                    slot.copy_of = None;
                }
            }
            for segment in not_checked.iter().chain(checked.iter()) {
                if let Some(slot) = self.segment_slots.get_mut(segment.index) {
                    if slot.live && slot.generation == segment.generation {
                        slot.copy_of = Some(new_key);
                    }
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
    /// clips the original path.
    #[allow(dead_code)]
    pub(crate) fn split_inlets_before_clip(
        &mut self,
        path: &GfaPath,
        toright: bool,
        copies: &mut GfaCopyInfo,
    ) {
        let Some(path) = self.ref_path_to_id_path(path) else {
            return;
        };
        self.split_inlets_before_clip_id(&path, toright, copies);
    }

    fn split_inlets_before_clip_id(
        &mut self,
        path: &GfaIdPath,
        toright: bool,
        copies: &mut GfaCopyInfo,
    ) {
        let segn = path.segments.len();
        if segn < 3 {
            return;
        }

        let mut copy_info: HashMap<GfaSegmentId, GfaSegmentId> = HashMap::new();
        if toright {
            let Some(left_inlet) =
                (1..segn - 1).find(|&idx| self.segment_left_fork(path.segments[idx]) == Some(true))
            else {
                return;
            };

            for i in left_inlet..segn - 1 {
                let iorig_id = path.segments[i];
                let original_left_connections =
                    self.segment_slots[iorig_id.index].left_connections.clone();
                let original_right_connections =
                    self.segment_slots[iorig_id.index].right_connections.clone();
                let copy_id =
                    self.push_segment_back_id(self.segment_slots[iorig_id.index].segment.clone());
                self.segment_slots[copy_id.index].left_connections = original_left_connections;
                self.segment_slots[copy_id.index].right_connections = original_right_connections;
                let copy_is_checked = self.segment_left_check(iorig_id).unwrap_or(false)
                    && self.segment_right_check(iorig_id).unwrap_or(false);
                let copy_of_id = self.segment_slots[iorig_id.index]
                    .copy_of
                    .unwrap_or(iorig_id);
                self.segment_slots[copy_id.index].copy_of = Some(copy_of_id);
                if copy_is_checked {
                    copies.entry(copy_of_id).or_default().1.push(copy_id);
                } else {
                    copies.entry(copy_of_id).or_default().0.push(copy_id);
                }
                copy_info.insert(iorig_id, copy_id);
            }

            let left_inlet_id = path.segments[left_inlet];
            let first_copy_id = copy_info[&left_inlet_id];
            let previous_id = path.segments[left_inlet - 1];
            Self::slot_connection_remove(
                &mut self.segment_slots[first_copy_id.index].left_connections,
                previous_id,
            );

            for i in left_inlet..segn - 1 {
                let iorig_id = path.segments[i];
                let iprev_orig_id = path.segments[i - 1];
                let icpy_id = copy_info[&iorig_id];

                let left_connection_ids =
                    std::mem::take(&mut self.segment_slots[icpy_id.index].left_connections);
                let mut rewritten_left_ids = LinkedList::new();
                for lc_ref_id in left_connection_ids {
                    if !self.segment_is_live(lc_ref_id) {
                        continue;
                    }
                    if lc_ref_id != iprev_orig_id {
                        Self::slot_connection_remove(
                            &mut self.segment_slots[lc_ref_id.index].right_connections,
                            iorig_id,
                        );
                        Self::slot_connection_remove(
                            &mut self.segment_slots[iorig_id.index].left_connections,
                            lc_ref_id,
                        );
                    }
                    if let Some(lc_copy_id) = copy_info.get(&lc_ref_id) {
                        if lc_ref_id != iprev_orig_id {
                            rewritten_left_ids.push_back(lc_ref_id);
                            Self::slot_connection_push_front_unique(
                                &mut self.segment_slots[lc_ref_id.index].right_connections,
                                icpy_id,
                            );
                            rewritten_left_ids.push_front(*lc_copy_id);
                        } else {
                            rewritten_left_ids.push_back(*lc_copy_id);
                        }
                    } else {
                        rewritten_left_ids.push_back(lc_ref_id);
                        Self::slot_connection_push_front_unique(
                            &mut self.segment_slots[lc_ref_id.index].right_connections,
                            icpy_id,
                        );
                    }
                }
                self.segment_slots[icpy_id.index].left_connections = rewritten_left_ids;

                let right_connection_ids =
                    std::mem::take(&mut self.segment_slots[icpy_id.index].right_connections);
                let mut rewritten_right_ids = LinkedList::new();
                for rc_ref_id in right_connection_ids {
                    if !self.segment_is_live(rc_ref_id) {
                        continue;
                    };
                    if let Some(rc_copy_id) = copy_info.get(&rc_ref_id) {
                        rewritten_right_ids.push_back(*rc_copy_id);
                    } else {
                        rewritten_right_ids.push_back(rc_ref_id);
                        Self::slot_connection_push_front_unique(
                            &mut self.segment_slots[rc_ref_id.index].left_connections,
                            icpy_id,
                        );
                    }
                }
                self.segment_slots[icpy_id.index].right_connections = rewritten_right_ids;
            }
        } else {
            let Some(right_inlet) = (1..segn - 1)
                .rev()
                .find(|&idx| self.segment_right_fork(path.segments[idx]) == Some(true))
            else {
                return;
            };

            for i in 1..=right_inlet {
                let iorig_id = path.segments[i];
                let original_left_connections =
                    self.segment_slots[iorig_id.index].left_connections.clone();
                let original_right_connections =
                    self.segment_slots[iorig_id.index].right_connections.clone();
                let copy_id =
                    self.push_segment_back_id(self.segment_slots[iorig_id.index].segment.clone());
                self.segment_slots[copy_id.index].left_connections = original_left_connections;
                self.segment_slots[copy_id.index].right_connections = original_right_connections;
                let copy_is_checked = self.segment_left_check(iorig_id).unwrap_or(false)
                    && self.segment_right_check(iorig_id).unwrap_or(false);
                let copy_of_id = self.segment_slots[iorig_id.index]
                    .copy_of
                    .unwrap_or(iorig_id);
                self.segment_slots[copy_id.index].copy_of = Some(copy_of_id);
                if copy_is_checked {
                    copies.entry(copy_of_id).or_default().1.push(copy_id);
                } else {
                    copies.entry(copy_of_id).or_default().0.push(copy_id);
                }
                copy_info.insert(iorig_id, copy_id);
            }

            let right_inlet_id = path.segments[right_inlet];
            let inlet_copy_id = copy_info[&right_inlet_id];
            let next_id = path.segments[right_inlet + 1];
            Self::slot_connection_remove(
                &mut self.segment_slots[inlet_copy_id.index].right_connections,
                next_id,
            );

            for i in 1..=right_inlet {
                let iorig_id = path.segments[i];
                let inext_orig_id = path.segments[i + 1];
                let icpy_id = copy_info[&iorig_id];

                let right_connection_ids =
                    std::mem::take(&mut self.segment_slots[icpy_id.index].right_connections);
                let mut rewritten_right_ids = LinkedList::new();
                for rc_ref_id in right_connection_ids {
                    if !self.segment_is_live(rc_ref_id) {
                        continue;
                    }
                    if rc_ref_id != inext_orig_id {
                        Self::slot_connection_remove(
                            &mut self.segment_slots[iorig_id.index].right_connections,
                            rc_ref_id,
                        );
                        Self::slot_connection_remove(
                            &mut self.segment_slots[rc_ref_id.index].left_connections,
                            iorig_id,
                        );
                    }
                    if let Some(rc_copy_id) = copy_info.get(&rc_ref_id) {
                        if rc_ref_id != inext_orig_id {
                            rewritten_right_ids.push_back(rc_ref_id);
                            Self::slot_connection_push_front_unique(
                                &mut self.segment_slots[rc_ref_id.index].left_connections,
                                icpy_id,
                            );
                            rewritten_right_ids.push_front(*rc_copy_id);
                        } else {
                            rewritten_right_ids.push_back(*rc_copy_id);
                        }
                    } else {
                        rewritten_right_ids.push_back(rc_ref_id);
                        Self::slot_connection_push_front_unique(
                            &mut self.segment_slots[rc_ref_id.index].left_connections,
                            icpy_id,
                        );
                    }
                }
                self.segment_slots[icpy_id.index].right_connections = rewritten_right_ids;

                let left_connection_ids =
                    std::mem::take(&mut self.segment_slots[icpy_id.index].left_connections);
                let mut rewritten_left_ids = LinkedList::new();
                for lc_ref_id in left_connection_ids {
                    if !self.segment_is_live(lc_ref_id) {
                        continue;
                    };
                    if let Some(lc_copy_id) = copy_info.get(&lc_ref_id) {
                        rewritten_left_ids.push_back(*lc_copy_id);
                    } else {
                        rewritten_left_ids.push_back(lc_ref_id);
                        Self::slot_connection_push_front_unique(
                            &mut self.segment_slots[lc_ref_id.index].right_connections,
                            icpy_id,
                        );
                    }
                }
                self.segment_slots[icpy_id.index].left_connections = rewritten_left_ids;
            }
        }
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        debug_assert!(copy_info
            .values()
            .all(|id| self.segment_is_live(*id) && self.check_segment_id_link(*id)));
    }

    /// Port of `GFAGraph::RemovePath`.
    #[allow(dead_code)]
    pub(crate) fn remove_path(
        &mut self,
        path: &mut GfaPath,
        toright: bool,
        copies: &mut GfaCopyInfo,
    ) {
        let Some(mut id_path) = self.ref_path_to_id_path(path) else {
            return;
        };
        self.remove_id_path(&mut id_path, toright, copies);
        if let Some(path_ref) = self.id_path_to_ref_path(id_path) {
            *path = path_ref;
        }
    }

    pub(crate) fn remove_id_path(
        &mut self,
        path: &mut GfaIdPath,
        toright: bool,
        copies: &mut GfaCopyInfo,
    ) {
        let segn = path.segments.len();
        if segn < 2 {
            return;
        }

        self.split_inlets_before_clip_id(path, toright, copies);

        let mut erased = Vec::new();
        if toright {
            let mut clip = path.right + 1;
            for j in (1..segn - 1).rev() {
                let segment_id = path.segments[j];
                let Some(segment_len) = self.segment_len_i32(segment_id) else {
                    break;
                };
                let right_connection_count =
                    self.segment_slots[segment_id.index].right_connections.len();
                if right_connection_count < 2 {
                    clip += segment_len;
                    erased.push(segment_id);
                } else {
                    break;
                }
            }

            self.unlink_segment_ids(path.segments[segn - 2], path.segments[segn - 1]);
            path.clip_right(self, clip);
        } else {
            let Some(first_len) = self.segment_len_i32(path.segments[0]) else {
                return;
            };
            let mut clip = first_len - path.left;
            for j in 1..segn - 1 {
                let segment_id = path.segments[j];
                let Some(segment_len) = self.segment_len_i32(segment_id) else {
                    break;
                };
                let left_connection_count =
                    self.segment_slots[segment_id.index].left_connections.len();
                if left_connection_count < 2 {
                    clip += segment_len;
                    erased.push(segment_id);
                } else {
                    break;
                }
            }

            self.unlink_segment_ids(path.segments[0], path.segments[1]);
            path.clip_left(self, clip);
        }

        let erased_keys = erased.iter().copied().collect::<BTreeSet<_>>();
        for segment_id in erased {
            if self.segment_marked_for_erase(segment_id).unwrap_or(false) {
                continue;
            }
            self.detach_segment_links_id(segment_id);
            self.set_segment_marked_for_erase(segment_id, true);
        }
        self.recalculate_copy_info(copies, &erased_keys);
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    /// Port of `GFAGraph::ExpandEdgeToMax`.
    pub fn expand_edge_to_max(
        &self,
        left: &GfaSegmentRef,
        right: &GfaSegmentRef,
    ) -> Option<GfaPath> {
        let left_id = self.gfa_segment_id(left)?;
        let right_id = self.gfa_segment_id(right)?;
        self.id_path_to_ref_path(self.expand_edge_to_max_ids(left_id, right_id)?)
    }

    pub fn expand_edge_to_max_ids(
        &self,
        left: GfaSegmentId,
        right: GfaSegmentId,
    ) -> Option<GfaIdPath> {
        let mut segments = VecDeque::from([left, right]);

        while let Some(last) = segments.back().copied() {
            let Some(next) = self.best_right_connection_id(last) else {
                break;
            };
            segments.push_back(next);
        }

        while let Some(first) = segments.front().copied() {
            let Some(prev) = self.best_left_connection_id(first) else {
                break;
            };
            segments.push_front(prev);
        }

        let right = segments
            .back()
            .and_then(|id| self.segment_len_i32(*id))
            .map(|len| len - 1)
            .unwrap_or(-1);
        let mut path = GfaIdPath {
            segments,
            left: 0,
            right,
            current_pos: 0,
            current_seg: 0,
            len: 0,
        };
        path.len = self.id_path_total_length(&path);
        Some(path)
    }

    /// Port of `GFAGraph::ExpandToMax`.
    pub fn expand_to_max(&self, start: &GfaSegmentRef) -> Option<GfaPath> {
        let start_id = self.gfa_segment_id(start)?;
        self.id_path_to_ref_path(self.expand_to_max_ids(start_id)?)
    }

    pub fn expand_to_max_ids(&self, start: GfaSegmentId) -> Option<GfaIdPath> {
        let mut segments = VecDeque::from([start]);

        while let Some(last) = segments.back().copied() {
            let Some(next) = self.best_right_connection_id(last) else {
                break;
            };
            segments.push_back(next);
        }

        while let Some(first) = segments.front().copied() {
            let Some(prev) = self.best_left_connection_id(first) else {
                break;
            };
            segments.push_front(prev);
        }

        let right = segments
            .back()
            .and_then(|id| self.segment_len_i32(*id))
            .map(|len| len - 1)
            .unwrap_or(-1);
        let mut path = GfaIdPath {
            segments,
            left: 0,
            right,
            current_pos: 0,
            current_seg: 0,
            len: 0,
        };
        path.len = self.id_path_total_length(&path);
        Some(path)
    }

    /// Port of `GFAGraph::ExpandToFork`.
    pub fn expand_to_fork(
        &self,
        start: &GfaSegmentRef,
        toright: bool,
        maxp: usize,
    ) -> Vec<GfaPath> {
        let Some(start_id) = self.gfa_segment_id(start) else {
            return Vec::new();
        };
        self.expand_to_fork_ids(start_id, toright, maxp)
            .into_iter()
            .filter_map(|id_path| {
                let current_seg = id_path.current_seg;
                let current_pos = if toright { 0 } else { id_path.right };
                self.id_path_to_ref_path(id_path).map(|mut path| {
                    path.current_seg = current_seg;
                    path.current_pos = GfaPosition::new(Arc::clone(start), current_pos);
                    path
                })
            })
            .collect()
    }

    pub fn expand_to_fork_ids(
        &self,
        start: GfaSegmentId,
        toright: bool,
        maxp: usize,
    ) -> Vec<GfaIdPath> {
        let Some(start_len) = self.segment_len_i32(start) else {
            return Vec::new();
        };
        let mut expansion = vec![GfaIdPath {
            segments: VecDeque::from([start]),
            left: 0,
            right: start_len - 1,
            current_pos: 0,
            current_seg: 0,
            len: start_len,
        }];
        let mut total = 1_usize;

        if toright {
            let mut keep_doing = true;
            while keep_doing && total <= maxp {
                keep_doing = false;
                let mut idx = 0;
                while idx < expansion.len() {
                    let Some(last_id) = expansion[idx].segments.back().copied() else {
                        idx += 1;
                        continue;
                    };
                    let Some(last_left_fork) = self.segment_left_fork(last_id) else {
                        idx += 1;
                        continue;
                    };
                    if last_left_fork {
                        idx += 1;
                        continue;
                    }
                    let connections = self.segment_slots[last_id.index]
                        .right_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let connection_count = connections.len();
                    for (conn_pos, next_id) in connections.into_iter().enumerate() {
                        if !self.segment_is_live(next_id) {
                            continue;
                        }
                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push_back(next_id);
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push_back(next_id);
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
                    let Some(first_id) = expansion[idx].segments.front().copied() else {
                        idx += 1;
                        continue;
                    };
                    let Some(first_right_fork) = self.segment_right_fork(first_id) else {
                        idx += 1;
                        continue;
                    };
                    if first_right_fork {
                        idx += 1;
                        continue;
                    }
                    let connections = self.segment_slots[first_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let connection_count = connections.len();
                    for (conn_pos, next_id) in connections.into_iter().enumerate() {
                        if !self.segment_is_live(next_id) {
                            continue;
                        }
                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push_front(next_id);
                            cloned.current_seg += 1;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push_front(next_id);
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
                let Some(last_id) = path.segments.back().copied() else {
                    continue;
                };
                let Some(last_left_fork) = self.segment_left_fork(last_id) else {
                    continue;
                };
                if !last_left_fork {
                    continue;
                }
                path.current_seg = 0;
            } else {
                let Some(first_id) = path.segments.front().copied() else {
                    continue;
                };
                let Some(first_right_fork) = self.segment_right_fork(first_id) else {
                    continue;
                };
                if !first_right_fork {
                    continue;
                }
                path.current_seg = path.segments.len() - 1;
            }
            path.left = 0;
            path.right = path
                .segments
                .back()
                .and_then(|id| self.segment_len_i32(*id))
                .map(|len| len - 1)
                .unwrap_or(-1);
            path.len = self.id_path_total_length(&path);
            result.push(path);
        }
        result
    }

    /// Port of `GFAGraph::Expand`.
    pub fn expand(
        &self,
        start: &GfaSegmentRef,
        start_pos: i32,
        to_left: i32,
        to_right: i32,
        maxp: usize,
        repeat_check: bool,
    ) -> Vec<GfaPath> {
        let Some(start_id) = self.gfa_segment_id(start) else {
            return Vec::new();
        };
        self.expand_ids(start_id, start_pos, to_left, to_right, maxp, repeat_check)
            .into_iter()
            .filter_map(|path| {
                let current_seg = path.current_seg;
                self.id_path_to_ref_path(path).map(|mut path| {
                    path.current_seg = current_seg;
                    path.current_pos = GfaPosition::new(Arc::clone(start), start_pos);
                    path
                })
            })
            .collect()
    }

    pub fn expand_ids(
        &self,
        start: GfaSegmentId,
        start_pos: i32,
        to_left: i32,
        to_right: i32,
        maxp: usize,
        repeat_check: bool,
    ) -> Vec<GfaIdPath> {
        let Some(start_len) = self.segment_len_i32(start) else {
            return Vec::new();
        };
        let mut expansion = vec![GfaIdPath {
            segments: VecDeque::from([start]),
            left: (start_pos - to_left).max(0),
            right: (start_pos + to_right).min(start_len - 1),
            current_pos: start_pos,
            current_seg: 0,
            len: 0,
        }];
        let mut total = 1_usize;

        let mut keep_doing = true;
        expansion[0].len = expansion[0].right - start_pos;
        while keep_doing && total <= maxp {
            keep_doing = false;
            let mut idx = 0;
            while idx < expansion.len() {
                if expansion[idx].len < to_right {
                    let Some(last_id) = expansion[idx].segments.back().copied() else {
                        idx += 1;
                        continue;
                    };
                    let Some(last_cyclical) = self.segment_cyclical(last_id) else {
                        idx += 1;
                        continue;
                    };
                    if repeat_check
                        && last_cyclical
                        && self.segment_right_fork(last_id).unwrap_or(false)
                    {
                        idx += 1;
                        continue;
                    }
                    let connections = self.segment_slots[last_id.index]
                        .right_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let connection_count = connections.len();
                    for (conn_pos, next_id) in connections.into_iter().enumerate() {
                        let Some(next_len) = self.segment_len_i32(next_id) else {
                            continue;
                        };
                        if repeat_check
                            && self.segment_cyclical(next_id).unwrap_or(false)
                            && expansion[idx]
                                .segments
                                .iter()
                                .any(|segment| *segment == next_id)
                        {
                            continue;
                        }

                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push_back(next_id);
                            cloned.right = (to_right - cloned.len - 1).min(next_len - 1);
                            cloned.len += cloned.right + 1;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push_back(next_id);
                            expansion[idx].right =
                                (to_right - expansion[idx].len - 1).min(next_len - 1);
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
                    let Some(first_id) = expansion[idx].segments.front().copied() else {
                        idx += 1;
                        continue;
                    };
                    let Some(first_cyclical) = self.segment_cyclical(first_id) else {
                        idx += 1;
                        continue;
                    };
                    if repeat_check
                        && first_cyclical
                        && self.segment_left_fork(first_id).unwrap_or(false)
                    {
                        idx += 1;
                        continue;
                    }
                    let connections = self.segment_slots[first_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let connection_count = connections.len();
                    for (conn_pos, next_id) in connections.into_iter().enumerate() {
                        let Some(next_len) = self.segment_len_i32(next_id) else {
                            continue;
                        };
                        if repeat_check
                            && self.segment_cyclical(next_id).unwrap_or(false)
                            && expansion[idx]
                                .segments
                                .iter()
                                .any(|segment| *segment == next_id)
                        {
                            continue;
                        }

                        keep_doing = true;
                        if conn_pos + 1 < connection_count {
                            let mut cloned = expansion[idx].clone();
                            cloned.segments.push_front(next_id);
                            cloned.current_seg += 1;
                            cloned.left = (next_len - (to_left - cloned.len)).max(0);
                            cloned.len += next_len - cloned.left;
                            expansion.insert(0, cloned);
                            total += 1;
                            idx += 1;
                        } else {
                            expansion[idx].segments.push_front(next_id);
                            expansion[idx].current_seg += 1;
                            expansion[idx].left =
                                (next_len - (to_left - expansion[idx].len)).max(0);
                            expansion[idx].len += next_len - expansion[idx].left;
                        }
                    }
                }
                idx += 1;
            }
        }

        for path in &mut expansion {
            path.len = self.id_path_length(path);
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
    pub(crate) fn extend_to_first_fork(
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
        if self.kmer_len == 0 || self.is_empty() {
            return;
        }
        let max_kmer = KmerN::<N>::from_kmer_str(&"G".repeat(self.kmer_len));
        let mut core_nodes: KmerNHashMap<N, ()> = KmerNHashMap::default();
        for segment_id in self.segment_ids_in_order() {
            let Some(segment) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !segment.live || segment.generation != segment_id.generation {
                continue;
            }
            for kmers in segment
                .segment
                .left_kmers
                .iter()
                .chain(segment.segment.right_kmers.iter())
            {
                for kmer in kmers {
                    if let Some(kmer) = kmer.to_kmer_n::<N>() {
                        core_nodes.insert(kmer, ());
                    }
                }
            }
        }

        let mut right_extension_nodes: KmerNHashMap<N, (GfaSegmentId, usize)> =
            KmerNHashMap::default();
        let mut left_extension_nodes: KmerNHashMap<N, (GfaSegmentId, usize)> =
            KmerNHashMap::default();
        let mut right_connections: HashMap<
            GfaSegmentId,
            (GfaSegmentId, Vec<(GfaSegmentId, usize)>),
        > = HashMap::new();
        let mut left_connections: HashMap<
            GfaSegmentId,
            (GfaSegmentId, Vec<(GfaSegmentId, usize)>),
        > = HashMap::new();

        let initial_segments = self.segment_ids_in_order();
        for segment_id in initial_segments {
            if self.segment_slots[segment_id.index]
                .right_connections
                .is_empty()
            {
                self.extend_right_to_first_fork(
                    segment_id,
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
            if self.segment_slots[segment_id.index]
                .left_connections
                .is_empty()
            {
                self.extend_left_to_first_fork(
                    segment_id,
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
            for segment_id in self.segment_ids_in_order() {
                self.sync_segment_ref_payload_from_slot(segment_id);
            }
            return;
        }

        for (_, (existing, mut inlets)) in right_connections {
            inlets.sort_by(|a, b| b.1.cmp(&a.1));
            let mut idx = 0;
            while idx < inlets.len() {
                let pos = inlets[idx].1;
                let existing_len = self
                    .segment_len_i32(existing)
                    .map(|len| len.max(0) as usize)
                    .unwrap_or_default();
                let suffix_id = if pos + 1 < existing_len {
                    self.split_right_suffix_push_id(existing, pos + 1)
                        .unwrap_or(existing)
                } else {
                    existing
                };
                while idx < inlets.len() && inlets[idx].1 == pos {
                    self.link_segment_ids(inlets[idx].0, suffix_id);
                    idx += 1;
                }
            }
        }

        for (_, (existing, mut inlets)) in left_connections {
            inlets.sort_by(|a, b| b.1.cmp(&a.1));
            let mut idx = 0;
            while idx < inlets.len() {
                let rpos = inlets[idx].1;
                let existing_len = self
                    .segment_len_i32(existing)
                    .map(|len| len.max(0) as usize)
                    .unwrap_or_default();
                let prefix_id = if rpos + 1 < existing_len {
                    let pos = existing_len - rpos - 1;
                    self.split_left_prefix_push_id(existing, pos)
                        .unwrap_or(existing)
                } else {
                    existing
                };
                while idx < inlets.len() && inlets[idx].1 == rpos {
                    self.link_segment_ids(prefix_id, inlets[idx].0);
                    idx += 1;
                }
            }
        }
        self.dedup_segment_id_connections();
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    /// Port of `GFAGraph::RemoveRedundantPaths`.
    pub(crate) fn remove_redundant_paths(&mut self, maxp: usize) {
        for start_id in self.segment_ids_in_order() {
            if self.segment_slots[start_id.index]
                .left_connections
                .is_empty()
            {
                let direct_paths = self.expand_to_fork_ids(start_id, true, maxp);
                for dpath in direct_paths {
                    let dnum = dpath.segments.len();
                    if dnum < 2 {
                        continue;
                    }
                    let len = dpath.length();
                    let Some(back_id) = dpath.segments.back().copied() else {
                        continue;
                    };
                    let back_pos = self.segment_len_i32(back_id).unwrap_or(0) - 1;
                    let reverse_paths = self.expand_ids(back_id, back_pos, len - 1, 0, maxp, false);
                    for rpath in reverse_paths {
                        let rnum = rpath.segments.len();
                        if len != rpath.length()
                            || rnum < 2
                            || rpath.segments[rnum - 2] == dpath.segments[dnum - 2]
                        {
                            continue;
                        }
                        let same_sequence =
                            match (self.id_path_sequence(&dpath), self.id_path_sequence(&rpath)) {
                                (Some(dseq), Some(rseq)) => dseq == rseq,
                                _ => false,
                            };
                        if same_sequence {
                            for i in (0..=(dnum - 2)).rev() {
                                self.unlink_segment_ids(dpath.segments[i], dpath.segments[i + 1]);
                                if !self.segment_slots[dpath.segments[i].index]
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

            if self.segment_slots[start_id.index]
                .right_connections
                .is_empty()
            {
                let direct_paths = self.expand_to_fork_ids(start_id, false, maxp);
                for dpath in direct_paths {
                    if dpath.segments.len() < 2 {
                        continue;
                    }
                    let len = dpath.length();
                    let Some(front_id) = dpath.segments.front().copied() else {
                        continue;
                    };
                    let reverse_paths = self.expand_ids(front_id, 0, 0, len - 1, maxp, false);
                    for rpath in reverse_paths {
                        if len != rpath.length()
                            || rpath.segments.len() < 2
                            || rpath.segments[1] == dpath.segments[1]
                        {
                            continue;
                        }
                        let same_sequence =
                            match (self.id_path_sequence(&dpath), self.id_path_sequence(&rpath)) {
                                (Some(dseq), Some(rseq)) => dseq == rseq,
                                _ => false,
                            };
                        if same_sequence {
                            for i in 1..dpath.segments.len() {
                                self.unlink_segment_ids(dpath.segments[i - 1], dpath.segments[i]);
                                if !self.segment_slots[dpath.segments[i].index]
                                    .left_connections
                                    .is_empty()
                                {
                                    break;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    fn id_path_length(&self, path: &GfaIdPath) -> i32 {
        if path.segments.is_empty() {
            return 0;
        }
        if path.segments.len() == 1 {
            return path.right - path.left + 1;
        }
        let first_len = path
            .segments
            .front()
            .and_then(|id| self.segment_len_i32(*id))
            .map(|segment_len| segment_len - path.left)
            .unwrap_or(0);
        let mut len = first_len + path.right + 1;
        for segment_id in path.segments.iter().skip(1).take(path.segments.len() - 2) {
            if let Some(segment_len) = self.segment_len_i32(*segment_id) {
                len += segment_len;
            }
        }
        len
    }

    fn id_path_total_length(&self, path: &GfaIdPath) -> i32 {
        path.segments
            .iter()
            .filter_map(|id| self.segment_len_i32(*id))
            .sum()
    }

    fn id_path_to_ref_path(&self, path: GfaIdPath) -> Option<GfaPath> {
        let segments = path
            .segments
            .iter()
            .filter_map(|id| self.gfa_segment_ref_by_id(*id))
            .collect::<VecDeque<_>>();
        if segments.len() != path.segments.len() {
            return None;
        }
        Some(GfaPath::new(segments, path.left, path.right, path.len))
    }

    fn ref_path_to_id_path(&self, path: &GfaPath) -> Option<GfaIdPath> {
        let segments = path
            .segments
            .iter()
            .map(|segment| self.gfa_segment_id(segment))
            .collect::<Option<VecDeque<_>>>()?;
        Some(GfaIdPath {
            segments,
            left: path.left,
            right: path.right,
            current_pos: path.current_pos.pos,
            current_seg: path.current_seg,
            len: path.len,
        })
    }

    pub fn id_path_sequence(&self, path: &GfaIdPath) -> Option<String> {
        let mut seq = String::new();
        for (path_idx, segment_id) in path.segments.iter().enumerate() {
            let segment = self
                .segment_slots
                .get(segment_id.index)
                .filter(|slot| slot.live && slot.generation == segment_id.generation)?;
            let left = if path_idx == 0 {
                path.left.max(0) as usize
            } else {
                0
            };
            let right = if path_idx == path.segments.len() - 1 {
                path.right
            } else {
                segment.seq_len as i32 - 1
            };
            if right < left as i32 {
                continue;
            }
            for pos in left..=right as usize {
                if let Some(base) = segment.segment.seq.get(pos) {
                    seq.push(gfa_base_char(*base));
                }
            }
        }
        Some(seq)
    }

    fn best_right_connection_id(&self, segment: GfaSegmentId) -> Option<GfaSegmentId> {
        self.segment_slots
            .get(segment.index)?
            .right_connections
            .iter()
            .copied()
            .filter(|id| self.segment_is_live(*id))
            .max_by(|left, right| self.compare_right_candidate_ids(*left, *right))
    }

    fn best_left_connection_id(&self, segment: GfaSegmentId) -> Option<GfaSegmentId> {
        self.segment_slots
            .get(segment.index)?
            .left_connections
            .iter()
            .copied()
            .filter(|id| self.segment_is_live(*id))
            .max_by(|left, right| self.compare_left_candidate_ids(*left, *right))
    }

    fn compare_right_candidate_ids(&self, left: GfaSegmentId, right: GfaSegmentId) -> Ordering {
        let left_slot = &self.segment_slots[left.index];
        let right_slot = &self.segment_slots[right.index];
        (left_slot.right_kmer_count + left_slot.kmer_count)
            .cmp(&(right_slot.right_kmer_count + right_slot.kmer_count))
            .then_with(|| {
                (left_slot.right_len + left_slot.seq_len as i32)
                    .cmp(&(right_slot.right_len + right_slot.seq_len as i32))
            })
            .then_with(|| right_slot.segment.seq.cmp(&left_slot.segment.seq))
    }

    fn compare_left_candidate_ids(&self, left: GfaSegmentId, right: GfaSegmentId) -> Ordering {
        let left_slot = &self.segment_slots[left.index];
        let right_slot = &self.segment_slots[right.index];
        (left_slot.left_kmer_count + left_slot.kmer_count)
            .cmp(&(right_slot.left_kmer_count + right_slot.kmer_count))
            .then_with(|| {
                (left_slot.left_len + left_slot.seq_len as i32)
                    .cmp(&(right_slot.left_len + right_slot.seq_len as i32))
            })
            .then_with(|| right_slot.segment.seq.cmp(&left_slot.segment.seq))
    }

    fn format_gfa_coverage(value: f64) -> String {
        if value != 0.0 && (value.abs() >= 1.0e6 || value.abs() < 1.0e-4) {
            let formatted = format!("{value:.5e}");
            if let Some(exp_pos) = formatted.find('e') {
                let mantissa = &formatted[..exp_pos];
                let exponent = formatted[exp_pos + 1..]
                    .parse::<i32>()
                    .expect("Rust scientific exponent should parse");
                return format!("{mantissa}e{exponent:+03}");
            }
            return formatted;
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

    fn selected_segment_score_id(&self, segment: GfaSegmentId) -> Option<(usize, i32)> {
        Some((
            self.segment_total_kmer_count(segment)?,
            self.segment_support_span(segment)?,
        ))
    }

    fn selected_edge_score_id(
        &self,
        left: GfaSegmentId,
        right: GfaSegmentId,
    ) -> Option<(usize, i32)> {
        let left = self
            .segment_slots
            .get(left.index)
            .filter(|slot| slot.live && slot.generation == left.generation)?;
        let right = self
            .segment_slots
            .get(right.index)
            .filter(|slot| slot.live && slot.generation == right.generation)?;
        Some((
            left.left_kmer_count + left.kmer_count + right.kmer_count + right.right_kmer_count,
            left.left_len + left.seq_len as i32 + right.seq_len as i32 + right.right_len,
        ))
    }

    fn max_assign_score(score: &mut (usize, i32), candidate: (usize, i32)) {
        if *score < candidate {
            *score = candidate;
        }
    }

    pub(crate) fn remove_links_to_segment_id(&mut self, segment: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment) {
            return false;
        };
        let slot = &self.segment_slots[segment.index];
        let left_ids = slot.left_connections.iter().copied().collect::<Vec<_>>();
        let right_ids = slot.right_connections.iter().copied().collect::<Vec<_>>();
        for left_id in left_ids {
            if self.segment_is_live(left_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[left_id.index].right_connections,
                    segment,
                );
            }
        }
        for right_id in right_ids {
            if self.segment_is_live(right_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[right_id.index].left_connections,
                    segment,
                );
            }
        }
        debug_assert!(self.check_segment_arena());
        true
    }

    #[allow(dead_code)]
    pub(crate) fn remove_links_to_segment_ref(&mut self, segment: &GfaSegmentRef) -> bool {
        match self.gfa_segment_id(segment) {
            Some(segment_id) => {
                let mut touched = BTreeSet::from([segment_id]);
                if let Some(slot) = self.segment_slots.get(segment_id.index) {
                    touched.extend(slot.left_connections.iter().copied());
                    touched.extend(slot.right_connections.iter().copied());
                }
                let removed = self.remove_links_to_segment_id(segment_id);
                if removed {
                    self.sync_segment_ref_links_from_ids_many(touched);
                }
                removed
            }
            None => false,
        }
    }

    fn detach_segment_links_id(&mut self, segment: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment) {
            return false;
        };
        self.remove_links_to_segment_id(segment);
        self.segment_slots[segment.index].left_connections.clear();
        self.segment_slots[segment.index].right_connections.clear();
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(segment));
        true
    }

    pub fn check_connections(&self) -> bool {
        if !self.check_segment_id_links() {
            return false;
        }
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                return false;
            };
            if !slot.live || slot.generation != segment_id.generation {
                return false;
            }
            for right_id in &slot.right_connections {
                let Some(right_slot) = self.segment_slots.get(right_id.index) else {
                    return false;
                };
                if !right_slot.live
                    || right_slot.generation != right_id.generation
                    || right_slot
                        .left_connections
                        .iter()
                        .filter(|left_id| **left_id == segment_id)
                        .count()
                        != 1
                {
                    return false;
                }
            }
            for left_id in &slot.left_connections {
                let Some(left_slot) = self.segment_slots.get(left_id.index) else {
                    return false;
                };
                if !left_slot.live
                    || left_slot.generation != left_id.generation
                    || left_slot
                        .right_connections
                        .iter()
                        .filter(|right_id| **right_id == segment_id)
                        .count()
                        != 1
                {
                    return false;
                }
            }
        }

        true
    }

    pub fn link_segment_ids(&mut self, left: GfaSegmentId, right: GfaSegmentId) -> bool {
        if !self.segment_is_live(left) || !self.segment_is_live(right) {
            return false;
        };
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[left.index].right_connections,
            right,
        );
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[right.index].left_connections,
            left,
        );
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        debug_assert!(self.check_connections());
        true
    }

    pub(crate) fn push_left_connection_id_only(
        &mut self,
        segment: GfaSegmentId,
        left: GfaSegmentId,
    ) -> bool {
        if !self.segment_is_live(segment) || !self.segment_is_live(left) {
            return false;
        }
        self.segment_slots[segment.index]
            .left_connections
            .push_front(left);
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(segment));
        true
    }

    pub(crate) fn push_right_connection_id_only(
        &mut self,
        segment: GfaSegmentId,
        right: GfaSegmentId,
    ) -> bool {
        if !self.segment_is_live(segment) || !self.segment_is_live(right) {
            return false;
        }
        self.segment_slots[segment.index]
            .right_connections
            .push_front(right);
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(segment));
        true
    }

    pub fn link_segment_refs(&mut self, left: &GfaSegmentRef, right: &GfaSegmentRef) -> bool {
        match (self.gfa_segment_id(left), self.gfa_segment_id(right)) {
            (Some(left_id), Some(right_id)) => {
                let linked = self.link_segment_ids(left_id, right_id);
                if linked {
                    self.sync_segment_ref_links_from_ids_many([left_id, right_id]);
                }
                linked
            }
            _ => false,
        }
    }

    pub fn unlink_segment_ids(&mut self, left: GfaSegmentId, right: GfaSegmentId) -> bool {
        if !self.segment_is_live(left) || !self.segment_is_live(right) {
            return false;
        };
        Self::slot_connection_remove(&mut self.segment_slots[left.index].right_connections, right);
        Self::slot_connection_remove(&mut self.segment_slots[right.index].left_connections, left);
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        debug_assert!(self.check_connections());
        true
    }

    pub fn unlink_segment_refs(&mut self, left: &GfaSegmentRef, right: &GfaSegmentRef) -> bool {
        match (self.gfa_segment_id(left), self.gfa_segment_id(right)) {
            (Some(left_id), Some(right_id)) => {
                let unlinked = self.unlink_segment_ids(left_id, right_id);
                if unlinked {
                    self.sync_segment_ref_links_from_ids_many([left_id, right_id]);
                }
                unlinked
            }
            _ => false,
        }
    }

    pub(crate) fn clear_left_connections_id(&mut self, segment: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment) {
            return false;
        };
        self.segment_slots[segment.index].left_connections.clear();
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(segment));
        true
    }

    pub(crate) fn clear_right_connections_id(&mut self, segment: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment) {
            return false;
        };
        self.segment_slots[segment.index].right_connections.clear();
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(segment));
        true
    }

    pub(crate) fn transfer_right_links_ids(
        &mut self,
        from: GfaSegmentId,
        to: GfaSegmentId,
    ) -> bool {
        if !self.segment_is_live(from) || !self.segment_is_live(to) {
            return false;
        };
        let right_connections =
            std::mem::take(&mut self.segment_slots[from.index].right_connections);
        let mut touched = BTreeSet::from([from, to]);
        self.segment_slots[from.index].right_connections.clear();
        for right_id in right_connections {
            if self.segment_is_live(right_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[right_id.index].left_connections,
                    from,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[right_id.index].left_connections,
                    to,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[to.index].right_connections,
                    right_id,
                );
                touched.insert(right_id);
            }
        }
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        debug_assert!(self.check_connections());
        true
    }

    #[allow(dead_code)]
    pub(crate) fn transfer_right_links_refs(
        &mut self,
        from: &GfaSegmentRef,
        to: &GfaSegmentRef,
    ) -> bool {
        match (self.gfa_segment_id(from), self.gfa_segment_id(to)) {
            (Some(from_id), Some(to_id)) => {
                let mut touched = BTreeSet::from([from_id, to_id]);
                if let Some(slot) = self.segment_slots.get(from_id.index) {
                    touched.extend(slot.right_connections.iter().copied());
                }
                let transferred = self.transfer_right_links_ids(from_id, to_id);
                if transferred {
                    self.sync_segment_ref_links_from_ids_many(touched);
                }
                transferred
            }
            _ => false,
        }
    }

    pub(crate) fn transfer_left_links_ids(&mut self, from: GfaSegmentId, to: GfaSegmentId) -> bool {
        if !self.segment_is_live(from) || !self.segment_is_live(to) {
            return false;
        };
        let left_connections = std::mem::take(&mut self.segment_slots[from.index].left_connections);
        let mut touched = BTreeSet::from([from, to]);
        self.segment_slots[from.index].left_connections.clear();
        for left_id in left_connections {
            if self.segment_is_live(left_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[left_id.index].right_connections,
                    from,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[left_id.index].right_connections,
                    to,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[to.index].left_connections,
                    left_id,
                );
                touched.insert(left_id);
            }
        }
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        debug_assert!(self.check_connections());
        true
    }

    #[allow(dead_code)]
    pub(crate) fn transfer_left_links_refs(
        &mut self,
        from: &GfaSegmentRef,
        to: &GfaSegmentRef,
    ) -> bool {
        match (self.gfa_segment_id(from), self.gfa_segment_id(to)) {
            (Some(from_id), Some(to_id)) => {
                let mut touched = BTreeSet::from([from_id, to_id]);
                if let Some(slot) = self.segment_slots.get(from_id.index) {
                    touched.extend(slot.left_connections.iter().copied());
                }
                let transferred = self.transfer_left_links_ids(from_id, to_id);
                if transferred {
                    self.sync_segment_ref_links_from_ids_many(touched);
                }
                transferred
            }
            _ => false,
        }
    }

    pub fn remove_segment(&mut self, segment: &GfaSegmentRef) {
        if let Some(id) = self.gfa_segment_id(segment) {
            let _ = self.remove_segment_id(id);
        }
    }

    pub fn remove_segment_id(&mut self, segment: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment) {
            return false;
        };
        self.remove_links_to_segment_id(segment);
        self.unregister_segment_id(segment);
        self.size = self.size.saturating_sub(1);
        #[cfg(test)]
        self.rebuild_segment_projection_from_slots();
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_connections());
        true
    }

    pub fn push_segment_back_id(&mut self, mut segment: GfaSegment) -> GfaSegmentId {
        self.size += 1;
        self.max_num += 1;
        segment.num = self.max_num;
        let has_ref_links = !segment.left_connections.is_empty()
            || !segment.right_connections.is_empty()
            || segment.copy_of.is_some();
        let id = self.register_segment_back(segment);
        if has_ref_links {
            self.sync_segment_id_links_from_slot_payload(id);
        }
        #[cfg(test)]
        self.segments.push_back(
            self.gfa_segment_by_id(id)
                .expect("GFA segment id missing after push_segment_back_id"),
        );
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(id));
        id
    }

    pub fn push_segment_back(&mut self, segment: GfaSegment) -> GfaSegmentRef {
        let id = self.push_segment_back_id(segment);
        self.gfa_segment_by_id(id)
            .expect("GFA segment id missing after push_segment_back")
    }

    pub fn push_segment_front_id(&mut self, mut segment: GfaSegment) -> GfaSegmentId {
        self.size += 1;
        self.max_num += 1;
        segment.num = self.max_num;
        let has_ref_links = !segment.left_connections.is_empty()
            || !segment.right_connections.is_empty()
            || segment.copy_of.is_some();
        let id = self.register_segment_front(segment);
        if has_ref_links {
            self.sync_segment_id_links_from_slot_payload(id);
        }
        #[cfg(test)]
        self.segments.push_front(
            self.gfa_segment_by_id(id)
                .expect("GFA segment id missing after push_segment_front_id"),
        );
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_link(id));
        id
    }

    pub fn push_segment_front(&mut self, segment: GfaSegment) -> GfaSegmentRef {
        let id = self.push_segment_front_id(segment);
        self.gfa_segment_by_id(id)
            .expect("GFA segment id missing after push_segment_front")
    }

    /// Port of `GFAGraph::CutToChunks`.
    pub(crate) fn cut_to_chunks(&mut self) {
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            slot.segment.ensure_forks_len();
        }

        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            if slot
                .segment
                .forks
                .last()
                .is_some_and(|fork| fork & GFA_RIGHT_FORK != 0)
            {
                let right_connections = slot.right_connections.iter().copied().collect::<Vec<_>>();
                for right_id in right_connections {
                    let Some(right) = self.segment_slots.get_mut(right_id.index) else {
                        continue;
                    };
                    if !right.live || right.generation != right_id.generation {
                        continue;
                    }
                    right.segment.ensure_forks_len();
                    if let Some(first) = right.segment.forks.first_mut() {
                        *first |= GFA_RIGHT_BRANCH;
                    }
                }
            }

            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            if slot
                .segment
                .forks
                .first()
                .is_some_and(|fork| fork & GFA_LEFT_FORK != 0)
            {
                let left_connections = slot.left_connections.iter().copied().collect::<Vec<_>>();
                for left_id in left_connections {
                    let Some(left) = self.segment_slots.get_mut(left_id.index) else {
                        continue;
                    };
                    if !left.live || left.generation != left_id.generation {
                        continue;
                    }
                    left.segment.ensure_forks_len();
                    if let Some(last) = left.segment.forks.last_mut() {
                        *last |= GFA_LEFT_BRANCH;
                    }
                }
            }
        }

        let initial_segments = self.segment_ids_in_order();
        for segment_id in initial_segments {
            let mut pos = 0;
            loop {
                let (len, fork) = {
                    let Some(segment) = self.segment_slots.get_mut(segment_id.index) else {
                        break;
                    };
                    if !segment.live || segment.generation != segment_id.generation {
                        break;
                    }
                    segment.segment.ensure_forks_len();
                    if pos >= segment.segment.len() {
                        break;
                    }
                    (segment.segment.len(), segment.segment.forks[pos])
                };
                if pos > 0 && (fork & GFA_LEFT_FORK) != 0 {
                    self.split_prefix_to_front_id(segment_id, pos, GFA_LEFT_BRANCH, GFA_NO_FORK);
                    pos = 0;
                    continue;
                }
                if pos + 1 < len && (fork & GFA_RIGHT_FORK) != 0 {
                    self.split_prefix_to_front_id(
                        segment_id,
                        pos + 1,
                        GFA_NO_FORK,
                        GFA_RIGHT_BRANCH,
                    );
                    pos = 0;
                    continue;
                }
                pos += 1;
            }
        }

        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    fn split_prefix_to_front_id(
        &mut self,
        segment_id: GfaSegmentId,
        len: usize,
        prefix_last_flag: i32,
        remaining_first_flag: i32,
    ) {
        let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
            return;
        };
        if !slot.live || slot.generation != segment_id.generation {
            return;
        }
        if len == 0 || len >= slot.segment.len() {
            return;
        }
        slot.segment.ensure_kmer_evidence_len();
        let prefix_seq: Vec<GfaBase> = slot.segment.seq.drain(0..len).collect();
        let mut prefix_forks: Vec<i32> = slot.segment.forks.drain(0..len).collect();
        if prefix_last_flag != GFA_NO_FORK {
            if let Some(last) = prefix_forks.last_mut() {
                *last |= prefix_last_flag;
            }
        }

        let group = slot.segment.group;
        let cyclical = slot.segment.cyclical;
        let frame = slot.segment.frame;
        let prefix_left_kmers = slot.segment.left_kmers.drain_prefix(len);
        let prefix_right_kmers = slot.segment.right_kmers.drain_prefix(len);
        if remaining_first_flag != GFA_NO_FORK {
            if let Some(first) = slot.segment.forks.first_mut() {
                *first |= remaining_first_flag;
            }
        }

        let mut prefix = GfaSegment::from_bases(prefix_seq);
        prefix.forks = prefix_forks;
        prefix.left_kmers = prefix_left_kmers;
        prefix.right_kmers = prefix_right_kmers;
        prefix.group = group;
        prefix.cyclical = cyclical;
        if frame >= 0 {
            prefix.frame = frame;
            slot.segment.frame = (frame + len as i32) % 3;
        }
        slot.seq_len = slot.segment.len();
        slot.frame = slot.segment.frame;

        let prefix_id = self.push_segment_front_id(prefix);
        self.transfer_left_links_ids(segment_id, prefix_id);
        self.link_segment_ids(prefix_id, segment_id);
    }

    /// Port of `GFAGraph::CalculateChainLength`.
    pub(crate) fn calculate_chain_length(&mut self) {
        let mut left_frontier = Vec::new();
        let mut right_frontier = Vec::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            if slot.left_connections.is_empty() {
                left_frontier.push(segment_id);
            }
            if slot.right_connections.is_empty() {
                right_frontier.push(segment_id);
            }
            slot.left_len = 0;
            slot.right_len = 0;
            slot.segment.left_len = 0;
            slot.segment.right_len = 0;
        }

        while !left_frontier.is_empty() {
            let mut next = Vec::new();
            for current_id in left_frontier.drain(..) {
                let Some(current) = self.segment_slots.get(current_id.index) else {
                    continue;
                };
                if !current.live || current.generation != current_id.generation {
                    continue;
                }
                let next_len = current.left_len + current.seq_len as i32;
                let right_connections = current
                    .right_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for connected_id in right_connections {
                    if let Some(segment) = self.segment_slots.get_mut(connected_id.index) {
                        if !segment.live || segment.generation != connected_id.generation {
                            continue;
                        }
                        if next_len > segment.left_len {
                            segment.left_len = next_len;
                            segment.segment.left_len = next_len;
                            next.push(connected_id);
                        }
                    }
                }
            }
            left_frontier = next;
        }

        while !right_frontier.is_empty() {
            let mut next = Vec::new();
            for current_id in right_frontier.drain(..) {
                let Some(current) = self.segment_slots.get(current_id.index) else {
                    continue;
                };
                if !current.live || current.generation != current_id.generation {
                    continue;
                }
                let next_len = current.right_len + current.seq_len as i32;
                let left_connections = current.left_connections.iter().copied().collect::<Vec<_>>();
                for connected_id in left_connections {
                    if let Some(segment) = self.segment_slots.get_mut(connected_id.index) {
                        if !segment.live || segment.generation != connected_id.generation {
                            continue;
                        }
                        if next_len > segment.right_len {
                            segment.right_len = next_len;
                            segment.segment.right_len = next_len;
                            next.push(connected_id);
                        }
                    }
                }
            }
            right_frontier = next;
        }

        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    /// Port of `GFAGraph::GenerateKmers`.
    pub(crate) fn generate_kmers<G: DBGraph>(&mut self, dbg_graph: &G) {
        let kmer_len = dbg_graph.kmer_len();
        crate::dispatch_kmer_precision!(kmer_len, |N| {
            self.generate_kmers_n::<G, N>(dbg_graph, kmer_len)
        });
    }

    fn generate_kmers_n<G: DBGraph, const N: usize>(&mut self, dbg_graph: &G, kmer_len: usize) {
        let mut k_signature = BTreeSet::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            slot.segment.clear_kmer_evidence();
        }

        let segments = self.segment_ids_in_order();
        for segment_id in segments {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let seq_len = slot.segment.len();
            let sequence = slot.segment.sequence_string();

            if seq_len >= kmer_len {
                for lpos in 0..=seq_len - kmer_len {
                    let kmer =
                        KmerN::<N>::from_ascii_bytes(&sequence.as_bytes()[lpos..lpos + kmer_len]);
                    if self.kmer_has_abundance_n(dbg_graph, &kmer) {
                        self.add_left_kmer_evidence_n(segment_id, lpos, kmer, &mut k_signature);
                        self.add_right_kmer_evidence_n(
                            segment_id,
                            lpos + kmer_len - 1,
                            kmer,
                            &mut k_signature,
                        );
                    }
                }
            }

            if !self.segment_slots[segment_id.index]
                .left_connections
                .is_empty()
            {
                let local_len = (kmer_len - 1).min(seq_len);
                let paths = self.expand_ids(
                    segment_id,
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
                    let Some(path_sequence) = self.id_path_sequence(&path) else {
                        continue;
                    };
                    let mut rpos = local_len as i32 - 1;
                    for start in (0..=path_sequence.len() - kmer_len).rev() {
                        let kmer = KmerN::<N>::from_ascii_bytes(
                            &path_sequence.as_bytes()[start..start + kmer_len],
                        );
                        if rpos >= 0 && self.kmer_has_abundance_n(dbg_graph, &kmer) {
                            self.add_right_kmer_evidence_n(
                                segment_id,
                                rpos as usize,
                                kmer,
                                &mut k_signature,
                            );
                        }
                        rpos -= 1;
                    }
                }
            }

            if !self.segment_slots[segment_id.index]
                .right_connections
                .is_empty()
            {
                let local_len = (kmer_len - 1).min(seq_len);
                let paths = self.expand_ids(
                    segment_id,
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
                    let Some(path_sequence) = self.id_path_sequence(&path) else {
                        continue;
                    };
                    let mut lpos =
                        seq_len as i32 - local_len as i32 + path.length() - kmer_len as i32;
                    for start in (0..=path_sequence.len() - kmer_len).rev() {
                        let kmer = KmerN::<N>::from_ascii_bytes(
                            &path_sequence.as_bytes()[start..start + kmer_len],
                        );
                        if lpos >= 0 && self.kmer_has_abundance_n(dbg_graph, &kmer) {
                            self.add_left_kmer_evidence_n(
                                segment_id,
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
    pub(crate) fn generate_kmers_and_scores<G: DBGraph>(&mut self, dbg_graph: &G) {
        self.generate_kmers(dbg_graph);
        self.calculate_chain_length();
        self.calculate_coverage_and_enumerate_segments();
    }

    fn kmer_has_abundance_n<G: DBGraph, const N: usize>(
        &self,
        dbg_graph: &G,
        kmer: &KmerN<N>,
    ) -> bool {
        let node = dbg_graph.get_node_n(kmer);
        dbg_graph.abundance(&node) > 0
    }

    fn add_left_kmer_evidence_n<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        pos: usize,
        kmer: KmerN<N>,
        k_signature: &mut BTreeSet<GfaKmerEvidence>,
    ) {
        let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
            return;
        };
        if !slot.live || slot.generation != segment_id.generation {
            return;
        }
        slot.segment.ensure_kmer_evidence_len();
        let Some(kmers) = slot.segment.left_kmers.get_mut(pos) else {
            return;
        };
        if kmers.insert_front_n(kmer) {
            k_signature.insert(GfaKmerEvidence::from_kmer_n(kmer));
        }
    }

    fn add_right_kmer_evidence_n<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        pos: usize,
        kmer: KmerN<N>,
        k_signature: &mut BTreeSet<GfaKmerEvidence>,
    ) {
        let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
            return;
        };
        if !slot.live || slot.generation != segment_id.generation {
            return;
        }
        slot.segment.ensure_kmer_evidence_len();
        let Some(kmers) = slot.segment.right_kmers.get_mut(pos) else {
            return;
        };
        if kmers.insert_front_n(kmer) {
            k_signature.insert(GfaKmerEvidence::from_kmer_n(kmer));
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn extend_right_to_first_fork<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        graph: &KmerCount,
        max_kmer: &KmerN<N>,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
        core_nodes: &KmerNHashMap<N, ()>,
        left_extension_nodes: &KmerNHashMap<N, (GfaSegmentId, usize)>,
        right_extension_nodes: &mut KmerNHashMap<N, (GfaSegmentId, usize)>,
        right_connections: &mut HashMap<GfaSegmentId, (GfaSegmentId, Vec<(GfaSegmentId, usize)>)>,
    ) {
        let Some(mut node) = self.terminal_right_kmer_n::<N>(segment_id) else {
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
            let pos = self
                .segment_len_i32(segment_id)
                .map(|len| len.max(0) as usize)
                .unwrap_or_default();
            if let Some((existing, existing_pos)) = right_extension_nodes.get(&node_key) {
                if *existing == segment_id {
                    break;
                }
                self.push_right_extension_base_n(segment_id, BIN2NT[successor.nt as usize], node);
                let existing_len = self
                    .segment_len_i32(*existing)
                    .map(|len| len.max(0) as usize)
                    .unwrap_or_default();
                if *existing_pos < existing_len.saturating_sub(1) {
                    right_connections
                        .entry(*existing)
                        .or_insert_with(|| (*existing, Vec::new()))
                        .1
                        .push((segment_id, *existing_pos));
                }
                break;
            }
            right_extension_nodes.insert(node_key, (segment_id, pos));
            self.push_right_extension_base_n(segment_id, BIN2NT[successor.nt as usize], node);
        }
    }

    #[allow(clippy::too_many_arguments)]
    fn extend_left_to_first_fork<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        graph: &KmerCount,
        max_kmer: &KmerN<N>,
        fraction: f64,
        min_count: usize,
        is_stranded: bool,
        core_nodes: &KmerNHashMap<N, ()>,
        right_extension_nodes: &KmerNHashMap<N, (GfaSegmentId, usize)>,
        left_extension_nodes: &mut KmerNHashMap<N, (GfaSegmentId, usize)>,
        left_connections: &mut HashMap<GfaSegmentId, (GfaSegmentId, Vec<(GfaSegmentId, usize)>)>,
    ) {
        let Some(node) = self.terminal_left_kmer_n::<N>(segment_id) else {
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
            let pos_from_right = self
                .segment_len_i32(segment_id)
                .map(|len| len.max(0) as usize)
                .unwrap_or_default();
            if let Some((existing, existing_pos)) = left_extension_nodes.get(&node_key) {
                if *existing == segment_id {
                    break;
                }
                self.push_left_extension_base_n(
                    segment_id,
                    complement(BIN2NT[successor.nt as usize]),
                    node,
                );
                let existing_len = self
                    .segment_len_i32(*existing)
                    .map(|len| len.max(0) as usize)
                    .unwrap_or_default();
                if *existing_pos < existing_len.saturating_sub(1) {
                    left_connections
                        .entry(*existing)
                        .or_insert_with(|| (*existing, Vec::new()))
                        .1
                        .push((segment_id, *existing_pos));
                }
                break;
            }
            left_extension_nodes.insert(node_key, (segment_id, pos_from_right));
            self.push_left_extension_base_n(
                segment_id,
                complement(BIN2NT[successor.nt as usize]),
                node,
            );
        }
    }

    fn terminal_right_kmer_n<const N: usize>(&self, segment_id: GfaSegmentId) -> Option<KmerN<N>> {
        let segment = self.segment_slots.get(segment_id.index)?;
        if !segment.live || segment.generation != segment_id.generation {
            return None;
        }
        if segment.segment.len() >= self.kmer_len {
            let kmer: String = segment.segment.seq[segment.segment.len() - self.kmer_len..]
                .iter()
                .map(|base| gfa_base_char(*base))
                .collect();
            return Some(KmerN::<N>::from_kmer_str(&kmer));
        }
        let start_pos = segment.segment.len() as i32 - 1;
        let paths = self.expand_ids(
            segment_id,
            start_pos,
            self.kmer_len.saturating_sub(1) as i32,
            0,
            usize::MAX,
            false,
        );
        if paths.len() != 1 || paths[0].length().max(0) as usize != self.kmer_len {
            return None;
        }
        Some(KmerN::<N>::from_kmer_str(
            &self.id_path_sequence(&paths[0])?,
        ))
    }

    fn terminal_left_kmer_n<const N: usize>(&self, segment_id: GfaSegmentId) -> Option<KmerN<N>> {
        let segment = self.segment_slots.get(segment_id.index)?;
        if !segment.live || segment.generation != segment_id.generation {
            return None;
        }
        if segment.segment.len() >= self.kmer_len {
            let kmer: String = segment.segment.seq[..self.kmer_len]
                .iter()
                .map(|base| gfa_base_char(*base))
                .collect();
            return Some(KmerN::<N>::from_kmer_str(&kmer));
        }
        let paths = self.expand_ids(
            segment_id,
            0,
            0,
            self.kmer_len.saturating_sub(1) as i32,
            usize::MAX,
            false,
        );
        if paths.len() != 1 || paths[0].length().max(0) as usize != self.kmer_len {
            return None;
        }
        Some(KmerN::<N>::from_kmer_str(
            &self.id_path_sequence(&paths[0])?,
        ))
    }

    fn push_right_extension_base_n<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        nt: char,
        node: KmerN<N>,
    ) {
        let Some(segment) = self.segment_slots.get_mut(segment_id.index) else {
            return;
        };
        if !segment.live || segment.generation != segment_id.generation {
            return;
        }
        segment.segment.seq.push(gfa_base(nt));
        segment.segment.forks.push(GFA_NO_FORK);
        segment.segment.left_kmers.push_empty();
        let mut row = GfaKmerRow::default();
        row.push_n(node);
        segment.segment.right_kmers.push(row);
        segment.segment.kmer_count += 1;
        segment.seq_len = segment.segment.len();
        segment.kmer_count = segment.segment.kmer_count;
    }

    fn push_left_extension_base_n<const N: usize>(
        &mut self,
        segment_id: GfaSegmentId,
        nt: char,
        node: KmerN<N>,
    ) {
        let Some(segment) = self.segment_slots.get_mut(segment_id.index) else {
            return;
        };
        if !segment.live || segment.generation != segment_id.generation {
            return;
        }
        segment.segment.seq.insert(0, gfa_base(nt));
        segment.segment.forks.insert(0, GFA_NO_FORK);
        let mut row = GfaKmerRow::default();
        row.push_n(node);
        segment.segment.left_kmers.insert(0, row);
        segment.segment.right_kmers.insert(0, GfaKmerRow::default());
        segment.segment.kmer_count += 1;
        if segment.segment.frame >= 0 {
            segment.segment.frame = (segment.segment.frame + 2) % 3;
        }
        segment.seq_len = segment.segment.len();
        segment.kmer_count = segment.segment.kmer_count;
        segment.frame = segment.segment.frame;
    }

    fn split_right_suffix_push_id(
        &mut self,
        segment_id: GfaSegmentId,
        suffix_start: usize,
    ) -> Option<GfaSegmentId> {
        let segment_len = self.segment_len_i32(segment_id)?.max(0) as usize;
        if suffix_start == 0 || suffix_start >= segment_len {
            return None;
        }
        let old_right_ids =
            std::mem::take(&mut self.segment_slots[segment_id.index].right_connections);
        let suffix = {
            let segment = self.segment_slots.get_mut(segment_id.index)?;
            if !segment.live || segment.generation != segment_id.generation {
                return None;
            }
            segment.segment.ensure_kmer_evidence_len();
            let suffix_seq = segment.segment.seq.split_off(suffix_start);
            let suffix_forks = segment.segment.forks.split_off(suffix_start);
            let suffix_left_kmers = segment.segment.left_kmers.split_off(suffix_start);
            let suffix_right_kmers = segment.segment.right_kmers.split_off(suffix_start);
            let mut suffix = GfaSegment::from_bases(suffix_seq);
            suffix.forks = suffix_forks;
            suffix.left_kmers = suffix_left_kmers;
            suffix.right_kmers = suffix_right_kmers;
            suffix.group = segment.segment.group;
            suffix.cyclical = segment.segment.cyclical;
            suffix.frame = if segment.segment.frame >= 0 {
                (segment.segment.frame + suffix_start as i32) % 3
            } else {
                -1
            };
            segment.seq_len = segment.segment.len();
            suffix
        };
        let suffix_id = self.push_segment_back_id(suffix);
        for right_id in old_right_ids {
            if self.segment_is_live(right_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[right_id.index].left_connections,
                    segment_id,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[right_id.index].left_connections,
                    suffix_id,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[suffix_id.index].right_connections,
                    right_id,
                );
            }
        }
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[segment_id.index].right_connections,
            suffix_id,
        );
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[suffix_id.index].left_connections,
            segment_id,
        );
        debug_assert!(self.check_segment_id_links());
        Some(suffix_id)
    }

    fn split_left_prefix_push_id(
        &mut self,
        segment_id: GfaSegmentId,
        prefix_len: usize,
    ) -> Option<GfaSegmentId> {
        let segment_len = self.segment_len_i32(segment_id)?.max(0) as usize;
        if prefix_len == 0 || prefix_len >= segment_len {
            return None;
        }
        let old_left_ids =
            std::mem::take(&mut self.segment_slots[segment_id.index].left_connections);
        let prefix = {
            let segment = self.segment_slots.get_mut(segment_id.index)?;
            if !segment.live || segment.generation != segment_id.generation {
                return None;
            }
            segment.segment.ensure_kmer_evidence_len();
            let prefix_seq: Vec<GfaBase> = segment.segment.seq.drain(0..prefix_len).collect();
            let prefix_forks: Vec<i32> = segment.segment.forks.drain(0..prefix_len).collect();
            let prefix_left_kmers = segment.segment.left_kmers.drain_prefix(prefix_len);
            let prefix_right_kmers = segment.segment.right_kmers.drain_prefix(prefix_len);
            let mut prefix = GfaSegment::from_bases(prefix_seq);
            prefix.forks = prefix_forks;
            prefix.left_kmers = prefix_left_kmers;
            prefix.right_kmers = prefix_right_kmers;
            prefix.group = segment.segment.group;
            prefix.cyclical = segment.segment.cyclical;
            prefix.frame = segment.segment.frame;
            if segment.segment.frame >= 0 {
                segment.segment.frame = (segment.segment.frame + prefix_len as i32) % 3;
            }
            segment.seq_len = segment.segment.len();
            segment.frame = segment.segment.frame;
            prefix
        };
        let prefix_id = self.push_segment_back_id(prefix);
        for left_id in old_left_ids {
            if self.segment_is_live(left_id) {
                Self::slot_connection_remove(
                    &mut self.segment_slots[left_id.index].right_connections,
                    segment_id,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[left_id.index].right_connections,
                    prefix_id,
                );
                Self::slot_connection_push_front_unique(
                    &mut self.segment_slots[prefix_id.index].left_connections,
                    left_id,
                );
            }
        }
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[prefix_id.index].right_connections,
            segment_id,
        );
        Self::slot_connection_push_front_unique(
            &mut self.segment_slots[segment_id.index].left_connections,
            prefix_id,
        );
        debug_assert!(self.check_segment_id_links());
        Some(prefix_id)
    }

    fn move_left_prefix_segment_id(
        &mut self,
        segment_id: GfaSegmentId,
        prefix_len: usize,
        group: i32,
    ) -> Option<GfaSegment> {
        let segment = self.segment_slots.get_mut(segment_id.index)?;
        if !segment.live || segment.generation != segment_id.generation {
            return None;
        }
        if prefix_len == 0 || prefix_len >= segment.segment.len() {
            return None;
        }
        segment.segment.ensure_kmer_evidence_len();
        let prefix_seq: Vec<GfaBase> = segment.segment.seq.drain(0..prefix_len).collect();
        let prefix_forks: Vec<i32> = segment.segment.forks.drain(0..prefix_len).collect();
        let prefix_left_kmers = segment.segment.left_kmers.drain_prefix(prefix_len);
        let prefix_right_kmers = segment.segment.right_kmers.drain_prefix(prefix_len);
        let mut prefix = GfaSegment::from_bases(prefix_seq);
        prefix.forks = prefix_forks;
        prefix.left_kmers = prefix_left_kmers;
        prefix.right_kmers = prefix_right_kmers;
        prefix.group = group;
        prefix.cyclical = segment.segment.cyclical;
        prefix.frame = segment.segment.frame;
        if segment.segment.frame >= 0 {
            segment.segment.frame = (segment.segment.frame + prefix_len as i32) % 3;
        }
        segment.seq_len = segment.segment.len();
        segment.frame = segment.segment.frame;
        Some(prefix)
    }

    fn move_right_suffix_segment_id(
        &mut self,
        segment_id: GfaSegmentId,
        suffix_start: usize,
        group: i32,
    ) -> Option<GfaSegment> {
        let segment = self.segment_slots.get_mut(segment_id.index)?;
        if !segment.live || segment.generation != segment_id.generation {
            return None;
        }
        if suffix_start == 0 || suffix_start >= segment.segment.len() {
            return None;
        }
        segment.segment.ensure_kmer_evidence_len();
        let suffix_seq = segment.segment.seq.split_off(suffix_start);
        let suffix_forks = segment.segment.forks.split_off(suffix_start);
        let suffix_left_kmers = segment.segment.left_kmers.split_off(suffix_start);
        let suffix_right_kmers = segment.segment.right_kmers.split_off(suffix_start);
        let mut suffix = GfaSegment::from_bases(suffix_seq);
        suffix.forks = suffix_forks;
        suffix.left_kmers = suffix_left_kmers;
        suffix.right_kmers = suffix_right_kmers;
        suffix.group = group;
        suffix.cyclical = segment.segment.cyclical;
        if segment.segment.frame >= 0 {
            suffix.frame = (segment.segment.frame + suffix_start as i32) % 3;
        }
        segment.seq_len = segment.segment.len();
        Some(suffix)
    }

    fn calculate_segment_coverage<G: DBGraph>(&mut self, dbg_graph: &G) {
        let kmer_len = dbg_graph.kmer_len();
        crate::dispatch_kmer_precision!(kmer_len, |N| {
            self.calculate_segment_coverage_n::<G, N>(dbg_graph)
        });
    }

    fn calculate_segment_coverage_n<G: DBGraph, const N: usize>(&mut self, dbg_graph: &G) {
        let segments = self.segment_ids_in_order();
        for segment_id in segments {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let mut counts = Vec::new();
            slot.segment.ensure_kmer_evidence_len();
            for pos in 0..slot.segment.len() {
                let left_count = slot.segment.left_kmers[pos].abundance_sum_n::<G, N>(dbg_graph);
                let right_count = slot.segment.right_kmers[pos].abundance_sum_n::<G, N>(dbg_graph);
                counts.push(left_count.max(right_count));
            }
            counts.sort_unstable();
            let last_chunk = counts.len() / 20;
            let split = counts.len().saturating_sub(last_chunk);
            let count1: usize = counts[..split].iter().sum();
            let count2: usize = counts[split..].iter().sum();
            slot.segment.kmer_count = if count2 >= count1 {
                count1
            } else {
                count1 + count2
            };
            slot.kmer_count = slot.segment.kmer_count;
        }
        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
    }

    fn merge_kmer_lists_from(into: &mut GfaKmerRow, from: &mut GfaKmerRow) {
        into.merge_from(from);
    }

    fn prepend_kmer_list_from(into: &mut GfaKmerRow, from: &mut GfaKmerRow) {
        into.prepend_from(from);
    }

    /// Port of `GFAGraph::CalculateCoverageAndEnumerateSegments`.
    pub(crate) fn calculate_coverage_and_enumerate_segments(&mut self) {
        let mut left_frontier = Vec::new();
        let mut right_frontier = Vec::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            if slot.left_connections.is_empty() {
                left_frontier.push(segment_id);
            }
            if slot.right_connections.is_empty() {
                right_frontier.push(segment_id);
            }
            slot.left_kmer_count = 0;
            slot.right_kmer_count = 0;
            slot.segment.left_kmer_count = 0;
            slot.segment.right_kmer_count = 0;
        }

        while !left_frontier.is_empty() {
            let mut next = Vec::new();
            for current_id in left_frontier.drain(..) {
                let Some(current) = self.segment_slots.get(current_id.index) else {
                    continue;
                };
                if !current.live || current.generation != current_id.generation {
                    continue;
                }
                let next_count = current.left_kmer_count + current.kmer_count;
                let right_connections = current
                    .right_connections
                    .iter()
                    .copied()
                    .collect::<Vec<_>>();
                for connected_id in right_connections {
                    if let Some(segment) = self.segment_slots.get_mut(connected_id.index) {
                        if !segment.live || segment.generation != connected_id.generation {
                            continue;
                        }
                        if next_count > segment.left_kmer_count {
                            segment.left_kmer_count = next_count;
                            segment.segment.left_kmer_count = next_count;
                            next.push(connected_id);
                        }
                    }
                }
            }
            left_frontier = next;
        }

        while !right_frontier.is_empty() {
            let mut next = Vec::new();
            for current_id in right_frontier.drain(..) {
                let Some(current) = self.segment_slots.get(current_id.index) else {
                    continue;
                };
                if !current.live || current.generation != current_id.generation {
                    continue;
                }
                let next_count = current.right_kmer_count + current.kmer_count;
                let left_connections = current.left_connections.iter().copied().collect::<Vec<_>>();
                for connected_id in left_connections {
                    if let Some(segment) = self.segment_slots.get_mut(connected_id.index) {
                        if !segment.live || segment.generation != connected_id.generation {
                            continue;
                        }
                        if next_count > segment.right_kmer_count {
                            segment.right_kmer_count = next_count;
                            segment.segment.right_kmer_count = next_count;
                            next.push(connected_id);
                        }
                    }
                }
            }
            right_frontier = next;
        }

        self.enumerate_segments();
    }

    pub(crate) fn enumerate_segments(&mut self) {
        self.max_num = 0;
        let ids = self.segment_ids_in_order();
        for segment_id in ids.iter().copied() {
            if !self.segment_is_live(segment_id) {
                continue;
            }
            self.max_num += 1;
            let num = self.max_num;
            let slot = &mut self.segment_slots[segment_id.index];
            slot.num = num;
            slot.segment.num = num;
        }
        for segment_id in ids {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }
        self.size = self.max_num as usize;
    }

    /// Port of `GFAGraph::AssignGroupNumber`.
    pub(crate) fn assign_group_number(&mut self) -> i32 {
        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            slot.group = 0;
            slot.segment.group = 0;
        }

        let mut group = 0_i32;
        let segments = self.segment_ids_in_order();
        for segment_id in segments {
            if self.segment_group(segment_id).unwrap_or_default() > 0 {
                continue;
            }
            group += 1;
            self.segment_slots[segment_id.index].group = group;
            self.segment_slots[segment_id.index].segment.group = group;
            let mut links = self.segment_slots[segment_id.index]
                .left_connections
                .iter()
                .chain(
                    self.segment_slots[segment_id.index]
                        .right_connections
                        .iter(),
                )
                .copied()
                .collect::<Vec<_>>();
            while let Some(link_id) = links.pop() {
                if !self.segment_is_live(link_id) {
                    continue;
                }
                if self.segment_group(link_id).unwrap_or_default() != 0 {
                    continue;
                }
                self.segment_slots[link_id.index].group = group;
                self.segment_slots[link_id.index].segment.group = group;
                links.extend(
                    self.segment_slots[link_id.index]
                        .left_connections
                        .iter()
                        .chain(self.segment_slots[link_id.index].right_connections.iter())
                        .copied(),
                );
            }
        }

        for segment_id in self.segment_ids_in_order() {
            self.sync_segment_ref_payload_from_slot(segment_id);
        }

        group
    }

    /// Port of `GFAGraph::TrimGroups`.
    pub(crate) fn trim_groups(&mut self, fraction: f64, min_len: usize) {
        let mut group_len: BTreeMap<i32, i32> = BTreeMap::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(group) = self.segment_group(segment_id) else {
                continue;
            };
            let Some(seg_len) = self.segment_support_span(segment_id) else {
                continue;
            };
            group_len
                .entry(group)
                .and_modify(|current| *current = (*current).max(seg_len))
                .or_insert(seg_len);
        }

        let mut remove = BTreeSet::new();
        for segment_id in self.segment_ids_in_order() {
            let Some(group) = self.segment_group(segment_id) else {
                continue;
            };
            let graph_len = *group_len.get(&group).unwrap_or(&0);
            let Some(seg_len) = self.segment_support_span(segment_id) else {
                continue;
            };
            if seg_len < min_len as i32 || (seg_len as f64) < fraction * graph_len as f64 {
                remove.insert(segment_id);
            }
        }
        self.remove_segments_by_id(&remove);
    }

    /// Port of `GFAGraph::RemoveShortChains`.
    pub(crate) fn remove_short_chains(&mut self, min_len: i32, mark_only: bool) -> i32 {
        let mut max_len = 0_i32;
        let mut remove = BTreeSet::new();
        let segments = self.segment_ids_in_order();
        for segment_id in segments {
            let Some(chain_len) = self.segment_support_span(segment_id) else {
                continue;
            };
            max_len = max_len.max(chain_len);
            if chain_len >= min_len {
                continue;
            }

            if mark_only {
                let marked = self.set_segment_marked_for_erase(segment_id, true);
                if marked {
                    self.detach_segment_links_id(segment_id);
                    debug_assert!(self.check_segment_id_links());
                }
            } else {
                remove.insert(segment_id);
            }
        }

        self.remove_segments_by_id(&remove);
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
        max_len
    }

    /// Port of `GFAGraph::MergeRedundantLinks`.
    pub(crate) fn merge_redundant_links(&mut self) {
        self.merge_forks();
        self.calculate_chain_length();
    }

    fn dedup_segment_id_connections(&mut self) {
        for segment_id in self.segment_ids_in_order() {
            let slot = &mut self.segment_slots[segment_id.index];
            let mut seen = BTreeSet::new();
            let old_left = std::mem::take(&mut slot.left_connections);
            for connection in old_left {
                if seen.insert(connection) {
                    slot.left_connections.push_back(connection);
                }
            }
            seen.clear();
            let old_right = std::mem::take(&mut slot.right_connections);
            for connection in old_right {
                if seen.insert(connection) {
                    slot.right_connections.push_back(connection);
                }
            }
        }
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    /// Port of `GFAGraph::MergeRedundantDuplicates`.
    pub(crate) fn merge_redundant_duplicates(&mut self) {
        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            for iseg_id in self.segment_ids_in_order() {
                let right_connections: Vec<_> = self.segment_slots[iseg_id.index]
                    .right_connections
                    .iter()
                    .copied()
                    .filter(|id| self.segment_is_live(*id))
                    .collect();
                if right_connections.len() > 1 {
                    for (pos, is_id) in right_connections.iter().copied().enumerate() {
                        if is_id == iseg_id {
                            continue;
                        }
                        let mut ilc: Vec<_> = self.segment_slots[is_id.index]
                            .left_connections
                            .iter()
                            .copied()
                            .filter(|id| self.segment_is_live(*id))
                            .collect();
                        ilc.sort_unstable();
                        for js_id in right_connections.iter().copied().skip(pos + 1) {
                            if js_id == iseg_id {
                                continue;
                            }
                            let Some(is_right_check) = self.segment_right_check(is_id) else {
                                continue;
                            };
                            let Some(js_right_check) = self.segment_right_check(js_id) else {
                                continue;
                            };
                            if is_right_check != js_right_check {
                                continue;
                            }
                            if !self.are_copies_of_same_ids(is_id, js_id) {
                                continue;
                            }
                            let mut jlc: Vec<_> = self.segment_slots[js_id.index]
                                .left_connections
                                .iter()
                                .copied()
                                .filter(|id| self.segment_is_live(*id))
                                .collect();
                            jlc.sort_unstable();
                            if ilc != jlc {
                                continue;
                            }

                            keep_doing = true;
                            self.set_segment_marked_for_erase(js_id, true);
                            self.transfer_right_links_ids(js_id, is_id);
                            self.detach_segment_links_id(js_id);
                            debug_assert!(self.check_segment_id_links());
                        }
                    }
                }

                let left_connections: Vec<_> = self.segment_slots[iseg_id.index]
                    .left_connections
                    .iter()
                    .copied()
                    .filter(|id| self.segment_is_live(*id))
                    .collect();
                if left_connections.len() > 1 {
                    for (pos, is_id) in left_connections.iter().copied().enumerate() {
                        if is_id == iseg_id {
                            continue;
                        }
                        let mut irc: Vec<_> = self.segment_slots[is_id.index]
                            .right_connections
                            .iter()
                            .copied()
                            .filter(|id| self.segment_is_live(*id))
                            .collect();
                        irc.sort_unstable();
                        for js_id in left_connections.iter().copied().skip(pos + 1) {
                            if js_id == iseg_id {
                                continue;
                            }
                            let Some(is_left_check) = self.segment_left_check(is_id) else {
                                continue;
                            };
                            let Some(js_left_check) = self.segment_left_check(js_id) else {
                                continue;
                            };
                            if is_left_check != js_left_check {
                                continue;
                            }
                            if !self.are_copies_of_same_ids(is_id, js_id) {
                                continue;
                            }
                            let mut jrc: Vec<_> = self.segment_slots[js_id.index]
                                .right_connections
                                .iter()
                                .copied()
                                .filter(|id| self.segment_is_live(*id))
                                .collect();
                            jrc.sort_unstable();
                            if irc != jrc {
                                continue;
                            }

                            keep_doing = true;
                            self.set_segment_marked_for_erase(js_id, true);
                            self.transfer_left_links_ids(js_id, is_id);
                            self.detach_segment_links_id(js_id);
                            debug_assert!(self.check_segment_id_links());
                        }
                    }
                }
            }
        }
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    /// Port of `GFAGraph::MergeForks`.
    pub(crate) fn merge_forks(&mut self) {
        self.merge_simple_links();

        let mut keep_doing = true;
        while keep_doing {
            keep_doing = false;
            let mut cursor = self.segment_head;
            while let Some(current_segment_id) = cursor {
                if !self.segment_is_live(current_segment_id) {
                    break;
                }
                if self.segment_left_fork(current_segment_id) == Some(true) {
                    let mut is_cursor = self.live_left_connection_after(current_segment_id, None);
                    let mut seen_is = HashSet::new();
                    while let Some(is_id) = is_cursor {
                        if !seen_is.insert(is_id) {
                            break;
                        }
                        is_cursor =
                            self.live_left_connection_after(current_segment_id, Some(is_id));
                        if !self.segment_is_live(is_id) {
                            continue;
                        }
                        let Some(is_slot) = self.segment_slots.get(is_id.index) else {
                            continue;
                        };
                        if !is_slot.live
                            || is_slot.generation != is_id.generation
                            || !is_slot.left_connections.is_empty()
                            || self.segment_right_fork(is_id).unwrap_or(false)
                        {
                            continue;
                        }
                        let is_seq = is_slot.segment.seq.clone();
                        let mut js_cursor =
                            self.live_left_connection_after(current_segment_id, None);
                        let mut seen_js = HashSet::new();
                        while let Some(js_id) = js_cursor {
                            if !seen_js.insert(js_id) {
                                break;
                            }
                            js_cursor =
                                self.live_left_connection_after(current_segment_id, Some(js_id));
                            if js_id == is_id || !self.segment_is_live(js_id) {
                                continue;
                            }
                            let Some(js_slot) = self.segment_slots.get(js_id.index) else {
                                continue;
                            };
                            if !js_slot.live || js_slot.generation != js_id.generation {
                                continue;
                            }
                            let js_seq = js_slot.segment.seq.clone();
                            if js_seq.len() < is_seq.len() {
                                continue;
                            }
                            if Self::is_suffix(&is_seq, &js_seq) {
                                self.remove_segment_id(is_id);
                                break;
                            }
                        }
                    }
                }

                while self.segment_is_live(current_segment_id)
                    && self.segment_left_fork(current_segment_id) == Some(true)
                {
                    let group = self.segment_group(current_segment_id).unwrap_or_default();
                    let mut is_cursor = self.live_left_connection_after(current_segment_id, None);
                    let mut seen_is = HashSet::new();
                    while let Some(is_id) = is_cursor {
                        if !seen_is.insert(is_id) {
                            break;
                        }
                        is_cursor =
                            self.live_left_connection_after(current_segment_id, Some(is_id));
                        if is_id == current_segment_id || !self.segment_is_live(is_id) {
                            continue;
                        }
                        let mut irc = self.segment_slots[is_id.index]
                            .right_connections
                            .iter()
                            .copied()
                            .filter(|id| self.segment_is_live(*id))
                            .collect::<Vec<_>>();
                        irc.sort_unstable();
                        let mut js_cursor =
                            self.live_left_connection_after(current_segment_id, Some(is_id));
                        let mut seen_js = HashSet::new();
                        while let Some(js_id) = js_cursor {
                            if !seen_js.insert(js_id) {
                                break;
                            }
                            js_cursor =
                                self.live_left_connection_after(current_segment_id, Some(js_id));
                            if js_id == current_segment_id
                                || js_id == is_id
                                || !self.segment_is_live(js_id)
                            {
                                continue;
                            }
                            let mut jrc = self.segment_slots[js_id.index]
                                .right_connections
                                .iter()
                                .copied()
                                .filter(|id| self.segment_is_live(*id))
                                .collect::<Vec<_>>();
                            jrc.sort_unstable();
                            if irc != jrc {
                                continue;
                            }

                            let (is_seq, js_seq) = {
                                let Some(is) = self.segment_slots.get(is_id.index) else {
                                    continue;
                                };
                                let Some(js) = self.segment_slots.get(js_id.index) else {
                                    continue;
                                };
                                if !is.live
                                    || is.generation != is_id.generation
                                    || !js.live
                                    || js.generation != js_id.generation
                                {
                                    continue;
                                }
                                let is_seq = is.segment.seq.clone();
                                let js_seq = js.segment.seq.clone();
                                (is_seq, js_seq)
                            };
                            let matches = Self::common_suffix_len(&is_seq, &js_seq);
                            if matches == 0 {
                                continue;
                            }

                            let ilen = is_seq.len();
                            let jlen = js_seq.len();
                            if ilen > matches {
                                let prefix_len = ilen - matches;
                                let newi = self
                                    .move_left_prefix_segment_id(is_id, prefix_len, group)
                                    .expect(
                                        "left fork overlap prefix is non-empty and shorter than segment",
                                    );
                                let newi_id = self.push_segment_back_id(newi);
                                self.transfer_left_links_ids(is_id, newi_id);
                                self.link_segment_ids(newi_id, is_id);
                            }

                            if jlen > matches {
                                let prefix_len = jlen - matches;
                                let newj = self
                                    .move_left_prefix_segment_id(js_id, prefix_len, group)
                                    .expect(
                                        "left fork overlap prefix is non-empty and shorter than segment",
                                    );
                                let js_cyclical = self.segment_cyclical(js_id).unwrap_or_default();
                                if js_cyclical {
                                    self.set_segment_cyclical(is_id, true);
                                }
                                let newj_id = self.push_segment_back_id(newj);
                                self.transfer_left_links_ids(js_id, newj_id);
                                self.link_segment_ids(newj_id, is_id);
                            } else {
                                let js_cyclical = self.segment_cyclical(js_id).unwrap_or_default();
                                if js_cyclical {
                                    self.set_segment_cyclical(is_id, true);
                                }
                                self.transfer_left_links_ids(js_id, is_id);
                            }
                            self.merge_fork_metadata_id(is_id, js_id);
                            self.remove_segment_id(js_id);
                            keep_doing = true;
                        }
                    }

                    let left_single = {
                        let left_connections =
                            &self.segment_slots[current_segment_id.index].left_connections;
                        left_connections
                            .front()
                            .copied()
                            .filter(|_| left_connections.len() == 1)
                    };
                    if let Some(left_id) = left_single {
                        let left_right_single =
                            self.segment_slots[left_id.index].right_connections.len() == 1;
                        if left_right_single {
                            let Some((segment_slot, left_slot)) =
                                self.two_live_segment_slots_mut(current_segment_id, left_id)
                            else {
                                break;
                            };
                            let (
                                mut prepended,
                                mut prepended_forks,
                                mut prepended_left_kmers,
                                mut prepended_right_kmers,
                                frame,
                            ) = {
                                left_slot.segment.ensure_kmer_evidence_len();
                                (
                                    std::mem::take(&mut left_slot.segment.seq),
                                    std::mem::take(&mut left_slot.segment.forks),
                                    std::mem::take(&mut left_slot.segment.left_kmers),
                                    std::mem::take(&mut left_slot.segment.right_kmers),
                                    left_slot.segment.frame,
                                )
                            };
                            segment_slot.segment.ensure_kmer_evidence_len();
                            prepended.extend(std::mem::take(&mut segment_slot.segment.seq));
                            prepended_forks.extend(std::mem::take(&mut segment_slot.segment.forks));
                            prepended_left_kmers
                                .extend(std::mem::take(&mut segment_slot.segment.left_kmers));
                            prepended_right_kmers
                                .extend(std::mem::take(&mut segment_slot.segment.right_kmers));
                            segment_slot.segment.seq = prepended;
                            segment_slot.segment.forks = prepended_forks;
                            segment_slot.segment.left_kmers = prepended_left_kmers;
                            segment_slot.segment.right_kmers = prepended_right_kmers;
                            segment_slot.segment.frame = frame;
                            segment_slot.refresh_payload_cache();
                            left_slot.refresh_payload_cache();
                            self.transfer_left_links_ids(left_id, current_segment_id);
                            self.remove_segment_id(left_id);
                            continue;
                        }
                    }
                    break;
                }

                if self.segment_is_live(current_segment_id)
                    && self.segment_right_fork(current_segment_id) == Some(true)
                {
                    let mut is_cursor = self.live_right_connection_after(current_segment_id, None);
                    let mut seen_is = HashSet::new();
                    while let Some(is_id) = is_cursor {
                        if !seen_is.insert(is_id) {
                            break;
                        }
                        is_cursor =
                            self.live_right_connection_after(current_segment_id, Some(is_id));
                        if !self.segment_is_live(is_id) {
                            continue;
                        }
                        let Some(is_slot) = self.segment_slots.get(is_id.index) else {
                            continue;
                        };
                        if !is_slot.live
                            || is_slot.generation != is_id.generation
                            || !is_slot.right_connections.is_empty()
                            || self.segment_left_fork(is_id).unwrap_or(false)
                        {
                            continue;
                        }
                        let is_seq = is_slot.segment.seq.clone();
                        let mut js_cursor =
                            self.live_right_connection_after(current_segment_id, None);
                        let mut seen_js = HashSet::new();
                        while let Some(js_id) = js_cursor {
                            if !seen_js.insert(js_id) {
                                break;
                            }
                            js_cursor =
                                self.live_right_connection_after(current_segment_id, Some(js_id));
                            if js_id == is_id || !self.segment_is_live(js_id) {
                                continue;
                            }
                            let Some(js_slot) = self.segment_slots.get(js_id.index) else {
                                continue;
                            };
                            if !js_slot.live || js_slot.generation != js_id.generation {
                                continue;
                            }
                            let js_seq = js_slot.segment.seq.clone();
                            if js_seq.len() < is_seq.len() {
                                continue;
                            }
                            if Self::is_prefix(&is_seq, &js_seq) {
                                self.remove_segment_id(is_id);
                                break;
                            }
                        }
                    }
                }

                while self.segment_is_live(current_segment_id)
                    && self.segment_right_fork(current_segment_id) == Some(true)
                {
                    let group = self.segment_group(current_segment_id).unwrap_or_default();
                    let mut is_cursor = self.live_right_connection_after(current_segment_id, None);
                    let mut seen_is = HashSet::new();
                    while let Some(is_id) = is_cursor {
                        if !seen_is.insert(is_id) {
                            break;
                        }
                        is_cursor =
                            self.live_right_connection_after(current_segment_id, Some(is_id));
                        if is_id == current_segment_id || !self.segment_is_live(is_id) {
                            continue;
                        }
                        let mut ilc = self.segment_slots[is_id.index]
                            .left_connections
                            .iter()
                            .copied()
                            .filter(|id| self.segment_is_live(*id))
                            .collect::<Vec<_>>();
                        ilc.sort_unstable();
                        let mut js_cursor =
                            self.live_right_connection_after(current_segment_id, Some(is_id));
                        let mut seen_js = HashSet::new();
                        while let Some(js_id) = js_cursor {
                            if !seen_js.insert(js_id) {
                                break;
                            }
                            js_cursor =
                                self.live_right_connection_after(current_segment_id, Some(js_id));
                            if js_id == current_segment_id
                                || js_id == is_id
                                || !self.segment_is_live(js_id)
                            {
                                continue;
                            }
                            let mut jlc = self.segment_slots[js_id.index]
                                .left_connections
                                .iter()
                                .copied()
                                .filter(|id| self.segment_is_live(*id))
                                .collect::<Vec<_>>();
                            jlc.sort_unstable();
                            if ilc != jlc {
                                continue;
                            }

                            let (is_seq, js_seq) = {
                                let Some(is) = self.segment_slots.get(is_id.index) else {
                                    continue;
                                };
                                let Some(js) = self.segment_slots.get(js_id.index) else {
                                    continue;
                                };
                                if !is.live
                                    || is.generation != is_id.generation
                                    || !js.live
                                    || js.generation != js_id.generation
                                {
                                    continue;
                                }
                                let is_seq = is.segment.seq.clone();
                                let js_seq = js.segment.seq.clone();
                                (is_seq, js_seq)
                            };
                            let matches = Self::common_prefix_len(&is_seq, &js_seq);
                            if matches == 0 {
                                continue;
                            }

                            let ilen = is_seq.len();
                            let jlen = js_seq.len();
                            if ilen > matches {
                                let newi = self
                                    .move_right_suffix_segment_id(is_id, matches, group)
                                    .expect(
                                        "right fork overlap suffix is non-empty and shorter than segment",
                                    );
                                let newi_id = self.push_segment_back_id(newi);
                                self.transfer_right_links_ids(is_id, newi_id);
                                self.link_segment_ids(is_id, newi_id);
                            }

                            if jlen > matches {
                                let newj = self
                                    .move_right_suffix_segment_id(js_id, matches, group)
                                    .expect(
                                        "right fork overlap suffix is non-empty and shorter than segment",
                                    );
                                let js_cyclical = self.segment_cyclical(js_id).unwrap_or_default();
                                if js_cyclical {
                                    self.set_segment_cyclical(is_id, true);
                                }
                                let newj_id = self.push_segment_back_id(newj);
                                self.transfer_right_links_ids(js_id, newj_id);
                                self.link_segment_ids(is_id, newj_id);
                            } else {
                                let js_cyclical = self.segment_cyclical(js_id).unwrap_or_default();
                                if js_cyclical {
                                    self.set_segment_cyclical(is_id, true);
                                }
                                self.transfer_right_links_ids(js_id, is_id);
                            }
                            self.merge_fork_metadata_id(is_id, js_id);
                            self.remove_segment_id(js_id);
                            keep_doing = true;
                        }
                    }

                    let right_single = {
                        let right_connections =
                            &self.segment_slots[current_segment_id.index].right_connections;
                        right_connections
                            .front()
                            .copied()
                            .filter(|_| right_connections.len() == 1)
                    };
                    if let Some(right_id) = right_single {
                        let right_left_single =
                            self.segment_slots[right_id.index].left_connections.len() == 1;
                        if right_left_single {
                            let Some((segment_slot, right_slot)) =
                                self.two_live_segment_slots_mut(current_segment_id, right_id)
                            else {
                                break;
                            };
                            let (
                                appended,
                                appended_forks,
                                appended_left_kmers,
                                appended_right_kmers,
                            ) = {
                                right_slot.segment.ensure_kmer_evidence_len();
                                (
                                    std::mem::take(&mut right_slot.segment.seq),
                                    std::mem::take(&mut right_slot.segment.forks),
                                    std::mem::take(&mut right_slot.segment.left_kmers),
                                    std::mem::take(&mut right_slot.segment.right_kmers),
                                )
                            };
                            segment_slot.segment.ensure_kmer_evidence_len();
                            segment_slot.segment.seq.extend(appended);
                            segment_slot.segment.forks.extend(appended_forks);
                            segment_slot.segment.left_kmers.extend(appended_left_kmers);
                            segment_slot
                                .segment
                                .right_kmers
                                .extend(appended_right_kmers);
                            segment_slot.refresh_payload_cache();
                            right_slot.refresh_payload_cache();
                            self.transfer_right_links_ids(right_id, current_segment_id);
                            self.remove_segment_id(right_id);
                            continue;
                        }
                    }
                    break;
                }

                cursor = self
                    .segment_is_live(current_segment_id)
                    .then_some(self.segment_slots[current_segment_id.index].next)
                    .flatten();
            }

            self.merge_simple_links();
        }

        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    fn merge_fork_metadata_id(&mut self, into: GfaSegmentId, from: GfaSegmentId) -> bool {
        {
            let Some((into_slot, from_slot)) = self.two_live_segment_slots_mut(into, from) else {
                return false;
            };
            let into_segment = &mut into_slot.segment;
            let from_segment = &mut from_slot.segment;
            let len = into_segment.forks.len().min(from_segment.forks.len());
            for pos in 0..len {
                into_segment.forks[pos] |= from_segment.forks[pos];
            }
            into_segment.ensure_kmer_evidence_len();
            from_segment.ensure_kmer_evidence_len();
            let kmer_len = into_segment
                .left_kmers
                .len()
                .min(from_segment.left_kmers.len());
            for pos in 0..kmer_len {
                let mut left_from = std::mem::take(&mut from_segment.left_kmers[pos]);
                let mut right_from = std::mem::take(&mut from_segment.right_kmers[pos]);
                Self::merge_kmer_lists_from(&mut into_segment.left_kmers[pos], &mut left_from);
                Self::merge_kmer_lists_from(&mut into_segment.right_kmers[pos], &mut right_from);
            }
            into_segment.kmer_count = into_segment.kmer_count.max(from_segment.kmer_count);
            into_segment.left_kmer_count = into_segment
                .left_kmer_count
                .max(from_segment.left_kmer_count);
            into_segment.right_kmer_count = into_segment
                .right_kmer_count
                .max(from_segment.right_kmer_count);
            into_slot.refresh_payload_cache();
            from_slot.refresh_payload_cache();
        }
        true
    }

    fn common_suffix_len(left: &[GfaBase], right: &[GfaBase]) -> usize {
        left.iter()
            .rev()
            .zip(right.iter().rev())
            .take_while(|(l, r)| l == r)
            .count()
    }

    fn common_prefix_len(left: &[GfaBase], right: &[GfaBase]) -> usize {
        left.iter()
            .zip(right.iter())
            .take_while(|(l, r)| l == r)
            .count()
    }

    fn is_suffix(short: &[GfaBase], long: &[GfaBase]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .rev()
                .zip(long.iter().rev())
                .all(|(left, right)| left == right)
    }

    fn is_prefix(short: &[GfaBase], long: &[GfaBase]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .zip(long.iter())
                .all(|(left, right)| left == right)
    }

    /// Port of `GFAGraph::SnpsToAmbig`.
    pub(crate) fn snps_to_ambig(&mut self) {
        while self.snps_to_ambig_one_premerge_pass() {}
        self.merge_forks();
        while self.collapse_one_single_base_snp_bubble() {}
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    fn snps_to_ambig_one_premerge_pass(&mut self) -> bool {
        for segment_id in self.segment_ids_in_order() {
            if self.snps_to_ambig_one_left_branch_id(segment_id)
                || self.snps_to_ambig_one_right_branch_id(segment_id)
            {
                return true;
            }
        }
        false
    }

    fn snps_to_ambig_one_left_branch_id(&mut self, segment_id: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment_id) {
            return false;
        }
        let left_connections: Vec<_> = self.segment_slots[segment_id.index]
            .left_connections
            .iter()
            .copied()
            .filter(|id| self.segment_is_live(*id))
            .collect();
        if left_connections.len() != 2 {
            return false;
        }
        for is_id in &left_connections {
            if !self.segment_slots[is_id.index].left_connections.is_empty()
                || self.segment_slots[is_id.index].right_connections.len() != 1
            {
                return false;
            }
            let is_slot = &self.segment_slots[is_id.index];
            let is_seq = is_slot.segment.seq.clone();
            let is_kmer_count = is_slot.kmer_count;
            for js_id in &left_connections {
                if js_id == is_id {
                    continue;
                }
                let js_seq = self.segment_slots[js_id.index].segment.seq.clone();
                if js_seq.len() < is_seq.len() {
                    continue;
                }
                if js_seq.len() == 1
                    || is_seq.len() == 1
                    || Self::suffix_after_last_matches(&is_seq, &js_seq)
                {
                    let merged =
                        Self::ambiguous_pair(*is_seq.last().unwrap(), *js_seq.last().unwrap());
                    let js_slot = &mut self.segment_slots[js_id.index];
                    let jlast = js_slot.segment.len() - 1;
                    js_slot.segment.seq[jlast] = merged;
                    js_slot.segment.kmer_count = js_slot.segment.kmer_count.max(is_kmer_count);
                    js_slot.refresh_payload_cache();
                    self.merge_fork_metadata_id(*js_id, *is_id);
                    self.remove_segment_id(*is_id);
                    return true;
                }
            }
        }
        false
    }

    fn snps_to_ambig_one_right_branch_id(&mut self, segment_id: GfaSegmentId) -> bool {
        if !self.segment_is_live(segment_id) {
            return false;
        }
        let right_connections: Vec<_> = self.segment_slots[segment_id.index]
            .right_connections
            .iter()
            .copied()
            .filter(|id| self.segment_is_live(*id))
            .collect();
        if right_connections.len() != 2 {
            return false;
        }
        for is_id in &right_connections {
            if !self.segment_slots[is_id.index].right_connections.is_empty()
                || self.segment_slots[is_id.index].left_connections.len() != 1
            {
                return false;
            }
            let is_slot = &self.segment_slots[is_id.index];
            let is_seq = is_slot.segment.seq.clone();
            let is_kmer_count = is_slot.kmer_count;
            for js_id in &right_connections {
                if js_id == is_id {
                    continue;
                }
                let js_seq = self.segment_slots[js_id.index].segment.seq.clone();
                if js_seq.len() < is_seq.len() {
                    continue;
                }
                if js_seq.len() == 1
                    || is_seq.len() == 1
                    || Self::prefix_after_first_matches(&is_seq, &js_seq)
                {
                    let merged = Self::ambiguous_pair(is_seq[0], js_seq[0]);
                    let js_slot = &mut self.segment_slots[js_id.index];
                    js_slot.segment.seq[0] = merged;
                    js_slot.segment.kmer_count = js_slot.segment.kmer_count.max(is_kmer_count);
                    js_slot.refresh_payload_cache();
                    self.merge_fork_metadata_id(*js_id, *is_id);
                    self.remove_segment_id(*is_id);
                    return true;
                }
            }
        }
        false
    }

    fn collapse_one_single_base_snp_bubble(&mut self) -> bool {
        for segment_id in self.segment_ids_in_order() {
            let right_connections: Vec<_> = self.segment_slots[segment_id.index]
                .right_connections
                .iter()
                .copied()
                .filter(|id| self.segment_is_live(*id))
                .collect();
            let Some(first_right_id) = right_connections.first().copied() else {
                continue;
            };
            let Some(inext_id) = self.segment_slots[first_right_id.index]
                .right_connections
                .front()
                .copied()
            else {
                continue;
            };
            if !self.segment_is_live(inext_id) || inext_id == segment_id {
                continue;
            }
            let inext_left_connections = self.segment_slots[inext_id.index]
                .left_connections
                .iter()
                .filter(|id| self.segment_is_live(**id))
                .count();
            if right_connections.is_empty() || right_connections.len() != inext_left_connections {
                continue;
            }

            let mut ambig = Vec::new();
            let mut kcount = 0_usize;
            let mut is_snp = true;
            let mut ambiguous_left_kmers = GfaKmerRow::default();
            let mut ambiguous_right_kmers = GfaKmerRow::default();
            for rc_id in &right_connections {
                let rc_right = self.segment_slots[rc_id.index]
                    .right_connections
                    .front()
                    .copied();
                let rc_slot = &mut self.segment_slots[rc_id.index];
                if rc_slot.left_connections.len() != 1
                    || rc_slot.right_connections.len() != 1
                    || rc_slot.segment.len() != 1
                    || rc_right != Some(inext_id)
                {
                    is_snp = false;
                    break;
                }
                ambig.push(rc_slot.segment.seq[0]);
                rc_slot.segment.ensure_kmer_evidence_len();
                Self::merge_kmer_lists_from(
                    &mut ambiguous_left_kmers,
                    &mut rc_slot.segment.left_kmers[0],
                );
                Self::merge_kmer_lists_from(
                    &mut ambiguous_right_kmers,
                    &mut rc_slot.segment.right_kmers[0],
                );
                kcount = kcount.max(rc_slot.segment.kmer_count);
                rc_slot.refresh_payload_cache();
            }
            if !is_snp {
                continue;
            }

            let ambiguous = Self::ambiguous_chars(ambig);
            {
                let Some((segment_slot, inext_slot)) =
                    self.two_live_segment_slots_mut(segment_id, inext_id)
                else {
                    continue;
                };
                inext_slot.segment.ensure_kmer_evidence_len();
                let inext_seq = std::mem::take(&mut inext_slot.segment.seq);
                let inext_forks = std::mem::take(&mut inext_slot.segment.forks);
                let inext_left_kmers = std::mem::take(&mut inext_slot.segment.left_kmers);
                let inext_right_kmers = std::mem::take(&mut inext_slot.segment.right_kmers);
                let inext_kmer_count = inext_slot.segment.kmer_count;
                let inext_right_kmer_count = inext_slot.segment.right_kmer_count;
                let inext_right_len = inext_slot.segment.right_len;

                segment_slot.segment.ensure_kmer_evidence_len();
                segment_slot.segment.seq.push(ambiguous);
                segment_slot.segment.forks.push(GFA_NO_FORK);
                segment_slot.segment.left_kmers.push(ambiguous_left_kmers);
                segment_slot.segment.right_kmers.push(ambiguous_right_kmers);
                segment_slot.segment.seq.extend(inext_seq);
                segment_slot.segment.forks.extend(inext_forks);
                segment_slot.segment.left_kmers.extend(inext_left_kmers);
                segment_slot.segment.right_kmers.extend(inext_right_kmers);
                segment_slot.segment.kmer_count += kcount + inext_kmer_count;
                segment_slot.segment.right_kmer_count = inext_right_kmer_count;
                segment_slot.segment.right_len = inext_right_len;
                segment_slot.refresh_payload_cache();
                inext_slot.refresh_payload_cache();
            }

            for rc_id in right_connections {
                self.remove_segment_id(rc_id);
            }
            self.transfer_right_links_ids(inext_id, segment_id);
            self.remove_segment_id(inext_id);
            return true;
        }
        false
    }

    fn ambiguous_pair(left: GfaBase, right: GfaBase) -> GfaBase {
        Self::ambiguous_chars([left, right])
    }

    fn ambiguous_chars(chars: impl IntoIterator<Item = GfaBase>) -> GfaBase {
        let mut chars: Vec<GfaBase> = chars.into_iter().collect();
        chars.sort_unstable();
        chars.dedup();
        let key: String = chars.iter().map(|base| gfa_base_char(*base)).collect();
        gfa_base(to_ambiguous_iupac(&key))
    }

    fn suffix_after_last_matches(short: &[GfaBase], long: &[GfaBase]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .rev()
                .skip(1)
                .zip(long.iter().rev().skip(1))
                .all(|(left, right)| left == right)
    }

    fn prefix_after_first_matches(short: &[GfaBase], long: &[GfaBase]) -> bool {
        short.len() <= long.len()
            && short
                .iter()
                .skip(1)
                .zip(long.iter().skip(1))
                .all(|(left, right)| left == right)
    }

    /// Port of `GFAGraph::RemoveSinglReadSnps`.
    pub(crate) fn remove_singl_read_snps<G: DBGraph>(&mut self, dbg_graph: &G) -> i32 {
        let kmer_len = dbg_graph.kmer_len() as i32;
        let expand = 150_i32;
        let mut removed = 0_i32;
        let mut segments_to_erase = BTreeSet::new();

        for segment_id in self.segment_ids_in_order() {
            if segments_to_erase.contains(&segment_id) {
                continue;
            }
            let Some(seg_len) = self.segment_len_i32(segment_id) else {
                continue;
            };
            let right_fork = self.segment_right_fork(segment_id).unwrap_or(false);
            if seg_len < kmer_len - 1 || !right_fork {
                continue;
            }

            let mut paths = self.expand_ids(
                segment_id,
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
            let mut segments_path_count: BTreeMap<GfaSegmentId, i32> = BTreeMap::new();
            for path in &paths {
                for path_segment_id in &path.segments {
                    if *path_segment_id == segment_id {
                        continue;
                    }
                    if self.segment_len_i32(*path_segment_id).unwrap_or(0) >= kmer_len - 1 {
                        *segments_path_count.entry(*path_segment_id).or_insert(0) += 1;
                    }
                }
            }
            let Some(inext_id) = paths[0].segments.iter().find(|path_segment_id| {
                **path_segment_id != segment_id
                    && segments_path_count.get(path_segment_id) == Some(&path_num)
            }) else {
                continue;
            };
            let inext_id = *inext_id;

            let mut all_segments = BTreeSet::new();
            for path in &mut paths {
                if path
                    .segments
                    .back()
                    .is_some_and(|path_id| *path_id == inext_id)
                    && path.right < kmer_len - 2
                {
                    path.len += kmer_len - 2 - path.right;
                    path.right = kmer_len - 1;
                } else {
                    let mut len = 2 * (kmer_len - 1);
                    for path_segment_id in path.segments.iter().skip(1) {
                        if *path_segment_id == inext_id {
                            break;
                        }
                        len += self.segment_len_i32(*path_segment_id).unwrap_or(0);
                    }
                    path.clip_right(self, path.length() - len);
                }
                all_segments.extend(path.segments.iter().copied());
            }

            let mut goes_outside = false;
            for path in &paths {
                for path_segment_id in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    if self.segment_slots[path_segment_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .filter(|id| self.segment_is_live(*id))
                        .any(|left_id| !all_segments.contains(&left_id))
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
                if self.id_path_has_low_coverage_kmer(dbg_graph, path, kmer_len as usize) {
                    paths_to_erase.push(path);
                } else {
                    segments_to_keep.extend(path.segments.iter().copied());
                }
            }

            if segments_to_keep.is_empty() || paths_to_erase.is_empty() {
                continue;
            }

            for path in paths_to_erase {
                for path_segment_id in &path.segments {
                    if !segments_to_keep.contains(path_segment_id) {
                        segments_to_erase.insert(*path_segment_id);
                    }
                }
                if path.segments.len() == 2 {
                    removed += 1;
                    self.unlink_segment_ids(segment_id, inext_id);
                }
            }
            segments_to_erase.remove(&segment_id);
            segments_to_erase.remove(&inext_id);
        }

        removed += segments_to_erase.len() as i32;
        self.remove_segments_by_id(&segments_to_erase);
        if removed > 0 {
            self.merge_forks();
        }
        removed
    }

    fn id_path_has_low_coverage_kmer<G: DBGraph>(
        &self,
        dbg_graph: &G,
        path: &GfaIdPath,
        kmer_len: usize,
    ) -> bool {
        crate::dispatch_kmer_precision!(kmer_len, |N| {
            self.id_path_has_low_coverage_kmer_n::<G, N>(dbg_graph, path, kmer_len)
        })
    }

    fn id_path_has_low_coverage_kmer_n<G: DBGraph, const N: usize>(
        &self,
        dbg_graph: &G,
        path: &GfaIdPath,
        kmer_len: usize,
    ) -> bool {
        let Some(sequence) = self.id_path_sequence(path) else {
            return true;
        };
        if sequence.len() < kmer_len {
            return true;
        }
        sequence.as_bytes().windows(kmer_len).any(|window| {
            let kmer = KmerN::<N>::from_ascii_bytes(window);
            let node = dbg_graph.get_node_n::<N>(&kmer);
            dbg_graph.abundance(&node) < 2
        })
    }

    /// Port of `GFAGraph::RemoveHomopolymerIndels`.
    pub(crate) fn remove_homopolymer_indels<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        threshold: f64,
        min_poly_len: i32,
    ) -> i32 {
        let kmer_len = dbg_graph.kmer_len() as i32;
        let mut removed = 0_i32;
        let mut segments_to_erase = BTreeSet::new();

        for segment_id in self.segment_ids_in_order() {
            if segments_to_erase.contains(&segment_id) {
                continue;
            }
            if !self.segment_is_live(segment_id) {
                continue;
            }
            let left_fork = self.segment_left_fork(segment_id).unwrap_or(false);
            let right_fork = self.segment_right_fork(segment_id).unwrap_or(false);

            if left_fork {
                removed += self.remove_homopolymer_indels_left_id(
                    dbg_graph,
                    segment_id,
                    kmer_len,
                    threshold,
                    min_poly_len,
                    &mut segments_to_erase,
                );
            }

            if right_fork {
                removed += self.remove_homopolymer_indels_right_id(
                    dbg_graph,
                    segment_id,
                    kmer_len,
                    threshold,
                    min_poly_len,
                    &mut segments_to_erase,
                );
            }
        }

        self.remove_segments_by_id(&segments_to_erase);
        if removed > 0 {
            self.merge_forks();
        }
        removed
    }

    fn remove_homopolymer_indels_left_id<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        segment_id: GfaSegmentId,
        kmer_len: i32,
        threshold: f64,
        min_poly_len: i32,
        segments_to_erase: &mut BTreeSet<GfaSegmentId>,
    ) -> i32 {
        let paths = self.expand_ids(segment_id, 0, kmer_len - 1, 0, usize::MAX, false);
        let Some(inext) = paths
            .first()
            .and_then(|path| path.segments.front())
            .copied()
        else {
            return 0;
        };
        let mut max_insert = 0_i32;
        let mut min_insert = i32::MAX;
        for path in &paths {
            if path.length() != kmer_len || !path.segments.front().is_some_and(|id| *id == inext) {
                return 0;
            }
            let first_chunk = self
                .segment_len_i32(inext)
                .map(|segment_len| segment_len - path.left)
                .unwrap_or(0);
            let insert = kmer_len - first_chunk - 1;
            max_insert = max_insert.max(insert);
            min_insert = min_insert.min(insert);
        }
        if min_insert >= max_insert {
            return 0;
        }

        let Some(c) = self
            .segment_slots
            .get(inext.index)
            .filter(|slot| slot.live && slot.generation == inext.generation)
            .and_then(|slot| slot.segment.seq.last().copied())
        else {
            return 0;
        };
        let poly_len = self.left_homopolymer_len_ids(paths.clone(), c, kmer_len);
        if poly_len < max_insert.max(min_poly_len) || poly_len >= kmer_len - 1 {
            return 0;
        }
        self.remove_low_abundance_indel_paths_ids(
            dbg_graph,
            paths,
            threshold,
            true,
            inext,
            segment_id,
            segments_to_erase,
        )
    }

    fn remove_homopolymer_indels_right_id<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        segment_id: GfaSegmentId,
        kmer_len: i32,
        threshold: f64,
        min_poly_len: i32,
        segments_to_erase: &mut BTreeSet<GfaSegmentId>,
    ) -> i32 {
        let Some(seg_len) = self.segment_len_i32(segment_id) else {
            return 0;
        };
        let paths = self.expand_ids(segment_id, seg_len - 1, 0, kmer_len - 1, usize::MAX, false);
        let Some(inext) = paths.first().and_then(|path| path.segments.back()).copied() else {
            return 0;
        };
        let mut max_insert = 0_i32;
        let mut min_insert = i32::MAX;
        for path in &paths {
            if path.length() != kmer_len || !path.segments.back().is_some_and(|id| *id == inext) {
                return 0;
            }
            let last_chunk = path.right + 1;
            let insert = kmer_len - last_chunk - 1;
            max_insert = max_insert.max(insert);
            min_insert = min_insert.min(insert);
        }
        if min_insert >= max_insert {
            return 0;
        }

        let Some(c) = self
            .segment_slots
            .get(inext.index)
            .filter(|slot| slot.live && slot.generation == inext.generation)
            .and_then(|slot| slot.segment.seq.first().copied())
        else {
            return 0;
        };
        let poly_len = self.right_homopolymer_len_ids(paths.clone(), c, kmer_len);
        if poly_len < max_insert.max(min_poly_len) || poly_len >= kmer_len - 1 {
            return 0;
        }
        self.remove_low_abundance_indel_paths_ids(
            dbg_graph,
            paths,
            threshold,
            false,
            segment_id,
            inext,
            segments_to_erase,
        )
    }

    fn left_homopolymer_len_ids(
        &self,
        mut paths: Vec<GfaIdPath>,
        c: GfaBase,
        kmer_len: i32,
    ) -> i32 {
        let mut poly_len = 0_i32;
        while poly_len < kmer_len - 1 {
            let mut all_same = true;
            for path in &mut paths {
                let Some(pos) = path.step_left(self) else {
                    all_same = false;
                    break;
                };
                let Some(pos_segment) = self
                    .segment_slots
                    .get(pos.0.index)
                    .filter(|slot| slot.live && slot.generation == pos.0.generation)
                else {
                    all_same = false;
                    break;
                };
                if pos_segment.segment.seq[pos.1 as usize] != c {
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

    fn right_homopolymer_len_ids(
        &self,
        mut paths: Vec<GfaIdPath>,
        c: GfaBase,
        kmer_len: i32,
    ) -> i32 {
        let mut poly_len = 0_i32;
        while poly_len < kmer_len - 1 {
            let mut all_same = true;
            for path in &mut paths {
                let Some(pos) = path.step_right(self) else {
                    all_same = false;
                    break;
                };
                let Some(pos_segment) = self
                    .segment_slots
                    .get(pos.0.index)
                    .filter(|slot| slot.live && slot.generation == pos.0.generation)
                else {
                    all_same = false;
                    break;
                };
                if pos_segment.segment.seq[pos.1 as usize] != c {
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

    fn remove_low_abundance_indel_paths_ids<G: DBGraph>(
        &mut self,
        dbg_graph: &G,
        paths: Vec<GfaIdPath>,
        threshold: f64,
        _left_side: bool,
        unlink_left: GfaSegmentId,
        unlink_right: GfaSegmentId,
        segments_to_erase: &mut BTreeSet<GfaSegmentId>,
    ) -> i32 {
        let kmer_len = dbg_graph.kmer_len();
        crate::dispatch_kmer_precision!(kmer_len, |N| {
            self.remove_low_abundance_indel_paths_ids_n::<G, N>(
                dbg_graph,
                paths,
                threshold,
                _left_side,
                unlink_left,
                unlink_right,
                segments_to_erase,
            )
        })
    }

    fn remove_low_abundance_indel_paths_ids_n<G: DBGraph, const N: usize>(
        &mut self,
        dbg_graph: &G,
        paths: Vec<GfaIdPath>,
        threshold: f64,
        _left_side: bool,
        unlink_left: GfaSegmentId,
        unlink_right: GfaSegmentId,
        segments_to_erase: &mut BTreeSet<GfaSegmentId>,
    ) -> i32 {
        let mut count_path: Vec<(i32, GfaIdPath)> = paths
            .into_iter()
            .filter_map(|path| {
                let sequence = self.id_path_sequence(&path)?;
                let kmer = KmerN::<N>::from_ascii_bytes(sequence.as_bytes());
                let node = dbg_graph.get_node_n::<N>(&kmer);
                Some((dbg_graph.abundance(&node), path))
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
                for segment in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    segments_to_erase.insert(*segment);
                }
                if path.segments.len() == 2 {
                    self.unlink_segment_ids(unlink_left, unlink_right);
                }
            } else {
                for segment in path
                    .segments
                    .iter()
                    .skip(1)
                    .take(path.segments.len().saturating_sub(2))
                {
                    segments_to_erase.remove(segment);
                }
            }
        }
        removed
    }

    fn are_copies_of_same_ids(&self, left: GfaSegmentId, right: GfaSegmentId) -> bool {
        let Some(left_slot) = self.segment_slots.get(left.index) else {
            return false;
        };
        let Some(right_slot) = self.segment_slots.get(right.index) else {
            return false;
        };
        match (left_slot.copy_of, right_slot.copy_of) {
            (Some(left_copy), Some(right_copy)) if left_copy == right_copy => true,
            (Some(copy), _) if copy == right => true,
            (_, Some(copy)) if copy == left => true,
            _ => false,
        }
    }

    /// Port of `GFAGraph::MergeSimpleLinks`.
    pub(crate) fn merge_simple_links(&mut self) {
        let mut cursor = self.segment_head;
        while let Some(segment_id) = cursor {
            cursor = self.segment_slots[segment_id.index].next;
            if !self.segment_is_live(segment_id) {
                continue;
            }

            let left_connection =
                if self.segment_slots[segment_id.index].left_connections.len() == 1 {
                    self.segment_slots[segment_id.index]
                        .left_connections
                        .front()
                        .copied()
                        .filter(|id| self.segment_is_live(*id))
                } else {
                    None
                };
            if let Some(left_id) = left_connection {
                let left_right_single_to_segment =
                    self.segment_slots[left_id.index].right_connections.len() == 1
                        && self.segment_slots[left_id.index]
                            .right_connections
                            .front()
                            .is_some_and(|right_id| *right_id == segment_id);
                if left_id != segment_id && left_right_single_to_segment {
                    let (appended, appended_forks, appended_left_kmers, appended_right_kmers) = {
                        let Some(segment) = self.segment_slots.get_mut(segment_id.index) else {
                            continue;
                        };
                        if !segment.live || segment.generation != segment_id.generation {
                            continue;
                        }
                        segment.segment.ensure_kmer_evidence_len();
                        (
                            std::mem::take(&mut segment.segment.seq),
                            std::mem::take(&mut segment.segment.forks),
                            std::mem::take(&mut segment.segment.left_kmers),
                            std::mem::take(&mut segment.segment.right_kmers),
                        )
                    };
                    {
                        let Some(left) = self.segment_slots.get_mut(left_id.index) else {
                            continue;
                        };
                        if !left.live || left.generation != left_id.generation {
                            continue;
                        }
                        left.segment.ensure_kmer_evidence_len();
                        left.segment.seq.extend(appended);
                        left.segment.forks.extend(appended_forks);
                        left.segment.left_kmers.extend(appended_left_kmers);
                        left.segment.right_kmers.extend(appended_right_kmers);
                        left.seq_len = left.segment.len();
                    }
                    self.transfer_right_links_ids(segment_id, left_id);
                    self.remove_segment_id(segment_id);
                    continue;
                }
            }

            let right_connection =
                if self.segment_slots[segment_id.index].right_connections.len() == 1 {
                    self.segment_slots[segment_id.index]
                        .right_connections
                        .front()
                        .copied()
                        .filter(|id| self.segment_is_live(*id))
                } else {
                    None
                };
            if let Some(right_id) = right_connection {
                let right_left_single_to_segment =
                    self.segment_slots[right_id.index].left_connections.len() == 1
                        && self.segment_slots[right_id.index]
                            .left_connections
                            .front()
                            .is_some_and(|left_id| *left_id == segment_id);
                if right_id != segment_id && right_left_single_to_segment {
                    let (
                        mut prepended,
                        mut prepended_forks,
                        mut prepended_left_kmers,
                        mut prepended_right_kmers,
                        frame,
                    ) = {
                        let Some(segment) = self.segment_slots.get_mut(segment_id.index) else {
                            continue;
                        };
                        if !segment.live || segment.generation != segment_id.generation {
                            continue;
                        }
                        segment.segment.ensure_kmer_evidence_len();
                        (
                            std::mem::take(&mut segment.segment.seq),
                            std::mem::take(&mut segment.segment.forks),
                            std::mem::take(&mut segment.segment.left_kmers),
                            std::mem::take(&mut segment.segment.right_kmers),
                            segment.segment.frame,
                        )
                    };
                    {
                        let Some(right) = self.segment_slots.get_mut(right_id.index) else {
                            continue;
                        };
                        if !right.live || right.generation != right_id.generation {
                            continue;
                        }
                        right.segment.ensure_kmer_evidence_len();
                        prepended.extend(std::mem::take(&mut right.segment.seq));
                        prepended_forks.extend(std::mem::take(&mut right.segment.forks));
                        prepended_left_kmers.extend(std::mem::take(&mut right.segment.left_kmers));
                        prepended_right_kmers
                            .extend(std::mem::take(&mut right.segment.right_kmers));
                        right.segment.seq = prepended;
                        right.segment.forks = prepended_forks;
                        right.segment.left_kmers = prepended_left_kmers;
                        right.segment.right_kmers = prepended_right_kmers;
                        right.segment.frame = frame;
                        right.seq_len = right.segment.len();
                        right.frame = frame;
                    }
                    self.transfer_left_links_ids(segment_id, right_id);
                    self.remove_segment_id(segment_id);
                    continue;
                }
            }
        }
        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
    }

    /// Port of `GFAGraph::ClipToCodons` for terminal codon-boundary clipping.
    pub(crate) fn clip_to_codons(&mut self) -> Result<(), String> {
        loop {
            let mut remove = BTreeSet::new();
            for segment_id in self.segment_ids_in_order() {
                {
                    let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                        continue;
                    };
                    if !slot.live || slot.generation != segment_id.generation {
                        continue;
                    }
                    if slot.segment.frame < 0 {
                        return Err("Unknown frame".to_string());
                    }

                    if slot.left_connections.is_empty() && slot.segment.frame > 0 {
                        let lclip = (3 - slot.segment.frame) as usize;
                        if slot.segment.len() > lclip {
                            slot.segment.seq.drain(0..lclip);
                            slot.segment.forks.drain(0..lclip);
                            slot.segment.left_kmers.drain(0..lclip);
                            slot.segment.right_kmers.drain(0..lclip);
                            slot.segment.frame = 0;
                            slot.refresh_payload_cache();
                        } else {
                            remove.insert(segment_id);
                            continue;
                        }
                    }

                    let right_remainder = (slot.segment.frame as usize + slot.segment.len()) % 3;
                    if slot.right_connections.is_empty() && right_remainder > 0 {
                        if slot.segment.len() > right_remainder {
                            let new_len = slot.segment.len() - right_remainder;
                            slot.segment.seq.truncate(new_len);
                            slot.segment.forks.truncate(new_len);
                            slot.segment.left_kmers.truncate(new_len);
                            slot.segment.right_kmers.truncate(new_len);
                            slot.refresh_payload_cache();
                        } else {
                            remove.insert(segment_id);
                        }
                    }
                }
            }

            if remove.is_empty() {
                break;
            }
            self.remove_segments_by_id(&remove);
        }
        self.merge_redundant_links();
        Ok(())
    }

    /// Port of `GFAGraph::TranslateToAA`.
    pub(crate) fn translate_to_aa<G: DBGraph>(
        &mut self,
        genetic_code: &GeneticCode,
        dbg_graph: &G,
    ) {
        if self.is_aa {
            return;
        }

        let original_segments = self.segment_ids_in_order();
        for segment_id in original_segments {
            let (mut seg_len, frame) = {
                let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                    continue;
                };
                if !slot.live || slot.generation != segment_id.generation {
                    continue;
                }
                let seg_len = slot.segment.len();
                let frame = slot.segment.frame;
                slot.segment.frame = -1;
                slot.refresh_payload_cache();
                (seg_len, frame)
            };

            if self.segment_slots[segment_id.index].left_connections.len() > 1 && frame > 0 {
                let shift = (3 - frame) as usize;
                let right_connections_empty = self.segment_slots[segment_id.index]
                    .right_connections
                    .is_empty();
                if seg_len > shift || right_connections_empty {
                    let delta_len = shift.min(seg_len);
                    let (delta_seq, group) = {
                        let Some(slot) = self.segment_slots.get(segment_id.index) else {
                            continue;
                        };
                        if !slot.live || slot.generation != segment_id.generation {
                            continue;
                        }
                        (slot.segment.seq[..delta_len].to_vec(), slot.group)
                    };
                    let left_connections = self.segment_slots[segment_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    for left_id in left_connections {
                        let mut new_segment = GfaSegment::from_bases(delta_seq.clone());
                        new_segment.group = group;
                        let new_segment_id = self.push_segment_front_id(new_segment);
                        self.unlink_segment_ids(left_id, segment_id);
                        self.link_segment_ids(left_id, new_segment_id);
                        self.link_segment_ids(new_segment_id, segment_id);
                    }
                } else {
                    let segment_copy = {
                        let Some(slot) = self.segment_slots.get(segment_id.index) else {
                            continue;
                        };
                        if !slot.live || slot.generation != segment_id.generation {
                            continue;
                        }
                        slot.segment.clone()
                    };
                    let left_connections = self.segment_slots[segment_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let right_connections = self.segment_slots[segment_id.index]
                        .right_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    for left_id in left_connections {
                        for right_id in &right_connections {
                            let mut new_segment = segment_copy.clone();
                            new_segment.left_connections.clear();
                            new_segment.right_connections.clear();
                            let new_segment_id = self.push_segment_front_id(new_segment);
                            self.link_segment_ids(left_id, new_segment_id);
                            self.link_segment_ids(new_segment_id, *right_id);
                        }
                    }
                }

                if seg_len > shift {
                    let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                        continue;
                    };
                    if !slot.live || slot.generation != segment_id.generation {
                        continue;
                    }
                    slot.segment.seq.drain(0..shift);
                    slot.segment.forks.drain(0..shift);
                    slot.segment.left_kmers.drain(0..shift);
                    slot.segment.right_kmers.drain(0..shift);
                    seg_len -= shift;
                    slot.refresh_payload_cache();
                } else {
                    self.remove_segment_id(segment_id);
                    continue;
                }
            }

            if !self.segment_is_live(segment_id) {
                continue;
            }
            let right_shift = ((frame.max(0) as usize) + seg_len) % 3;
            if self.segment_slots[segment_id.index].right_connections.len() > 1 && right_shift > 0 {
                let left_connections_empty = self.segment_slots[segment_id.index]
                    .left_connections
                    .is_empty();
                if seg_len > right_shift || left_connections_empty {
                    let (delta_seq, group) = {
                        let Some(slot) = self.segment_slots.get(segment_id.index) else {
                            continue;
                        };
                        if !slot.live || slot.generation != segment_id.generation {
                            continue;
                        }
                        (
                            slot.segment.seq[seg_len - right_shift..].to_vec(),
                            slot.group,
                        )
                    };
                    let right_connections = self.segment_slots[segment_id.index]
                        .right_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    for right_id in right_connections {
                        let mut new_segment = GfaSegment::from_bases(delta_seq.clone());
                        new_segment.group = group;
                        let new_segment_id = self.push_segment_front_id(new_segment);
                        self.unlink_segment_ids(segment_id, right_id);
                        self.link_segment_ids(new_segment_id, right_id);
                        self.link_segment_ids(segment_id, new_segment_id);
                    }
                } else {
                    let segment_copy = {
                        let Some(slot) = self.segment_slots.get(segment_id.index) else {
                            continue;
                        };
                        if !slot.live || slot.generation != segment_id.generation {
                            continue;
                        }
                        slot.segment.clone()
                    };
                    let left_connections = self.segment_slots[segment_id.index]
                        .left_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    let right_connections = self.segment_slots[segment_id.index]
                        .right_connections
                        .iter()
                        .copied()
                        .collect::<Vec<_>>();
                    for left_id in left_connections {
                        for right_id in &right_connections {
                            let mut new_segment = segment_copy.clone();
                            new_segment.left_connections.clear();
                            new_segment.right_connections.clear();
                            let new_segment_id = self.push_segment_front_id(new_segment);
                            self.link_segment_ids(left_id, new_segment_id);
                            self.link_segment_ids(new_segment_id, *right_id);
                        }
                    }
                }

                if seg_len > right_shift {
                    let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                        continue;
                    };
                    if !slot.live || slot.generation != segment_id.generation {
                        continue;
                    }
                    slot.segment.seq.truncate(seg_len - right_shift);
                    slot.segment.forks.truncate(seg_len - right_shift);
                    slot.segment.left_kmers.truncate(seg_len - right_shift);
                    slot.segment.right_kmers.truncate(seg_len - right_shift);
                    slot.refresh_payload_cache();
                } else {
                    self.remove_segment_id(segment_id);
                }
            }
        }
        self.merge_simple_links();
        self.generate_kmers(dbg_graph);

        for segment_id in self.segment_ids_in_order() {
            let Some(slot) = self.segment_slots.get_mut(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let nuc_seq: String = slot
                .segment
                .seq
                .iter()
                .map(|base| gfa_base_char(*base))
                .collect();
            let prot_seq: Vec<char> = genetic_code.translate(&nuc_seq, false).chars().collect();
            let mut left_kmers = GfaKmerRows::new(prot_seq.len());
            let mut right_kmers = GfaKmerRows::new(prot_seq.len());
            for p in 0..prot_seq.len() {
                for frame in 0..3 {
                    let nucp = 3 * p + frame;
                    if nucp >= slot.segment.left_kmers.len()
                        || nucp >= slot.segment.right_kmers.len()
                    {
                        continue;
                    }
                    Self::prepend_kmer_list_from(
                        &mut left_kmers[p],
                        &mut slot.segment.left_kmers[nucp],
                    );
                    Self::prepend_kmer_list_from(
                        &mut right_kmers[p],
                        &mut slot.segment.right_kmers[nucp],
                    );
                }
            }
            slot.segment.seq = prot_seq.into_iter().map(gfa_base).collect();
            slot.segment.forks = vec![GFA_NO_FORK; slot.segment.seq.len()];
            slot.segment.left_kmers = left_kmers;
            slot.segment.right_kmers = right_kmers;
            slot.refresh_payload_cache();
        }
        self.kmer_len /= 3;
        self.is_aa = true;
        self.merge_redundant_links();
        self.calculate_segment_coverage(dbg_graph);
        self.calculate_coverage_and_enumerate_segments();
    }

    /// Port of `GFAGraph::SplitGroups` on a copied graph.
    pub fn split_groups(&self) -> Vec<GfaGraph> {
        self.clone().split_groups_into()
    }

    /// Consuming variant of `split_groups`, closer to C++ `SplitGroups()`
    /// which destroys the source graph and splices segment list nodes into the
    /// destination collection.
    pub(crate) fn split_groups_into(self) -> Vec<GfaGraph> {
        let target = self.target.clone();
        let kmer_len = self.kmer_len;
        let ordered_ids = self.segment_ids_in_order();
        let segment_slots = self.segment_slots;
        let mut groups: HashMap<i32, Vec<GfaSegmentId>> = HashMap::new();
        let mut group_order = Vec::new();
        for segment_id in ordered_ids {
            let Some(slot) = segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let group = slot.group;
            if !groups.contains_key(&group) {
                group_order.push(group);
            }
            groups.entry(group).or_default().push(segment_id);
        }

        let mut result = Vec::new();
        for group in group_order.iter().rev() {
            let Some(entries) = groups.remove(group) else {
                continue;
            };
            let graph_size = entries.len();
            let mut graph = GfaGraph::new_with_target(target.clone(), kmer_len);
            let mut id_map = HashMap::new();
            for old_id in &entries {
                let Some(old_slot) = segment_slots.get(old_id.index) else {
                    continue;
                };
                if !old_slot.live || old_slot.generation != old_id.generation {
                    continue;
                }
                let new_id = graph.register_segment_back(old_slot.segment.clone());
                #[cfg(test)]
                graph.segments.push_back(
                    graph
                        .gfa_segment_by_id(new_id)
                        .expect("GFA segment id missing during split_groups projection"),
                );
                id_map.insert(*old_id, new_id);
            }

            for old_id in &entries {
                let Some(new_id) = id_map.get(old_id).copied() else {
                    continue;
                };
                let old_slot = &segment_slots[old_id.index];
                graph.segment_slots[new_id.index].left_connections = old_slot
                    .left_connections
                    .iter()
                    .filter_map(|connection| id_map.get(connection).copied())
                    .collect();
                graph.segment_slots[new_id.index].right_connections = old_slot
                    .right_connections
                    .iter()
                    .filter_map(|connection| id_map.get(connection).copied())
                    .collect();
                graph.segment_slots[new_id.index].copy_of = old_slot
                    .copy_of
                    .and_then(|copy_of| id_map.get(&copy_of).copied());
            }
            graph.sync_segment_ref_links_from_ids_many(graph.segment_ids_in_order());
            graph.size = graph_size;
            debug_assert!(graph.check_segment_arena());
            debug_assert!(graph.check_segment_id_links());
            result.push(graph);
        }

        result
    }

    /// Port of `GFAGraph::ScoreGraph` over the best left-end path available in
    /// the simplified graph.
    pub(crate) fn score_graph(&mut self, target_words: &HashSet<u32>, word_size: usize) {
        self.score = 0;
        if word_size == 0 || self.is_empty() {
            return;
        }
        let Some(best_segment_id) = self
            .segment_ids_in_order()
            .into_iter()
            .filter(|segment_id| {
                self.segment_slots[segment_id.index]
                    .left_connections
                    .is_empty()
            })
            .max_by_key(|segment_id| {
                let Some(slot) = self.segment_slots.get(segment_id.index) else {
                    return 0;
                };
                if !slot.live || slot.generation != segment_id.generation {
                    return 0;
                }
                slot.kmer_count + slot.right_kmer_count
            })
        else {
            return;
        };
        let Some(best_segment) = self.segment_slots.get(best_segment_id.index) else {
            return;
        };
        if !best_segment.live || best_segment.generation != best_segment_id.generation {
            return;
        }
        let consensus = best_segment.segment.sequence_string();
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
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
        let mut total = VarNum::zero();
        let mut counts: BTreeMap<GfaSegmentId, VarNum> = BTreeMap::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_slots[segment_id.index]
                .left_connections
                .is_empty()
            {
                counts.insert(segment_id, VarNum::new(1));
            }
        }

        while !counts.is_empty() {
            let mut new_counts: BTreeMap<GfaSegmentId, VarNum> = BTreeMap::new();
            for (segment_id, count) in counts {
                if !self.segment_is_live(segment_id) {
                    continue;
                }
                let right_connections = &self.segment_slots[segment_id.index].right_connections;
                for right_id in right_connections {
                    new_counts
                        .entry(*right_id)
                        .or_insert_with(VarNum::zero)
                        .add_assign(&count);
                }
                if right_connections.is_empty() {
                    total.add_assign(&count);
                }
            }
            counts = new_counts;
        }

        total
    }

    /// Port of `GFAGraph::LeftBranchSegments`.
    pub fn left_branch_segments(&self, start: &GfaSegmentRef) -> BTreeSet<usize> {
        let Some(start_id) = self.gfa_segment_id(start) else {
            return BTreeSet::new();
        };
        self.left_branch_segment_ids(start_id)
            .into_iter()
            .filter_map(|id| self.gfa_segment_ref_by_id(id))
            .map(|segment| Arc::as_ptr(&segment) as usize)
            .collect()
    }

    pub fn left_branch_segment_ids(&self, start_id: GfaSegmentId) -> BTreeSet<GfaSegmentId> {
        let mut branch = BTreeSet::from([start_id]);
        let mut inlets = BTreeSet::new();
        let mut stack = vec![start_id];
        while let Some(segment_id) = stack.pop() {
            let left_connections = self.segment_slots[segment_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>();
            for connected_id in left_connections {
                if branch.insert(connected_id) {
                    stack.push(connected_id);
                    inlets.extend(
                        self.segment_slots[connected_id.index]
                            .right_connections
                            .iter()
                            .copied(),
                    );
                }
            }
        }

        if inlets.iter().any(|id| !branch.contains(id)) {
            BTreeSet::new()
        } else {
            branch
        }
    }

    /// Port of `GFAGraph::RightBranchSegments`.
    pub fn right_branch_segments(&self, start: &GfaSegmentRef) -> BTreeSet<usize> {
        let Some(start_id) = self.gfa_segment_id(start) else {
            return BTreeSet::new();
        };
        self.right_branch_segment_ids(start_id)
            .into_iter()
            .filter_map(|id| self.gfa_segment_ref_by_id(id))
            .map(|segment| Arc::as_ptr(&segment) as usize)
            .collect()
    }

    pub fn right_branch_segment_ids(&self, start_id: GfaSegmentId) -> BTreeSet<GfaSegmentId> {
        let mut branch = BTreeSet::from([start_id]);
        let mut inlets = BTreeSet::new();
        let mut stack = vec![start_id];
        while let Some(segment_id) = stack.pop() {
            let right_connections = self.segment_slots[segment_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>();
            for connected_id in right_connections {
                if branch.insert(connected_id) {
                    stack.push(connected_id);
                    inlets.extend(
                        self.segment_slots[connected_id.index]
                            .left_connections
                            .iter()
                            .copied(),
                    );
                }
            }
        }

        if inlets.iter().any(|id| !branch.contains(id)) {
            BTreeSet::new()
        } else {
            branch
        }
    }

    /// Port of `GFAGraph::RemoveHair`.
    pub(crate) fn remove_hair<G: DBGraph>(&mut self, dbg_graph: &G, eps: f64) -> bool {
        self.remove_hair_with_successors(dbg_graph, eps, |_kmer, _left_side| Vec::new())
    }

    /// `RemoveHair` with an explicit reversible-successor callback for the
    /// secondary graph evidence check.
    pub(crate) fn remove_hair_with_successors<G, F>(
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

        let segments = self.segment_ids_in_order();
        for segment_id in segments {
            let Some(slot) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !slot.live || slot.generation != segment_id.generation {
                continue;
            }
            let (
                left_connections,
                right_connections,
                segment_left_kmer_count,
                segment_right_kmer_count,
            ) = (
                slot.left_connections.iter().copied().collect::<Vec<_>>(),
                slot.right_connections.iter().copied().collect::<Vec<_>>(),
                slot.left_kmer_count,
                slot.right_kmer_count,
            );
            for jseg_id in left_connections {
                let Some(jseg_slot) = self.segment_slots.get(jseg_id.index) else {
                    continue;
                };
                if !jseg_slot.live || jseg_slot.generation != jseg_id.generation {
                    continue;
                }
                let jcount = jseg_slot.kmer_count + jseg_slot.left_kmer_count;
                let jlen = jseg_slot.seq_len as i32 + jseg_slot.left_len;
                let jseg_right_fork = self.segment_right_fork(jseg_id).unwrap_or(false);
                let low_count = eps * segment_left_kmer_count as f64 > jcount as f64;
                let short_len = jlen <= self.kmer_len as i32 && jlen > secondary_kmer_len;
                if !low_count && !short_len {
                    continue;
                }
                let branch = self.left_branch_segment_ids(jseg_id);
                if branch.is_empty() {
                    continue;
                }
                let deleted = low_count
                    || self.left_hair_has_no_secondary_support(
                        jseg_id,
                        secondary_kmer_len,
                        &mut reversible_successors,
                    );
                if deleted {
                    some_deleted = true;
                    if jseg_right_fork {
                        links_to_unlink.push((jseg_id, segment_id));
                    } else {
                        segments_to_remove.extend(branch);
                    }
                }
            }

            for jseg_id in right_connections {
                let Some(jseg_slot) = self.segment_slots.get(jseg_id.index) else {
                    continue;
                };
                if !jseg_slot.live || jseg_slot.generation != jseg_id.generation {
                    continue;
                }
                let jcount = jseg_slot.kmer_count + jseg_slot.right_kmer_count;
                let jlen = jseg_slot.seq_len as i32 + jseg_slot.right_len;
                let jseg_left_fork = self.segment_left_fork(jseg_id).unwrap_or(false);
                let low_count = eps * segment_right_kmer_count as f64 > jcount as f64;
                let short_len = jlen <= self.kmer_len as i32 && jlen > secondary_kmer_len;
                if !low_count && !short_len {
                    continue;
                }
                let branch = self.right_branch_segment_ids(jseg_id);
                if branch.is_empty() {
                    continue;
                }
                let deleted = low_count
                    || self.right_hair_has_no_secondary_support(
                        jseg_id,
                        secondary_kmer_len,
                        &mut reversible_successors,
                    );
                if deleted {
                    some_deleted = true;
                    if jseg_left_fork {
                        links_to_unlink.push((segment_id, jseg_id));
                    } else {
                        segments_to_remove.extend(branch);
                    }
                }
            }
        }

        for (left, right) in links_to_unlink {
            self.unlink_segment_ids(left, right);
        }
        self.remove_segments_by_id(&segments_to_remove);
        some_deleted
    }

    fn left_hair_has_no_secondary_support<F>(
        &mut self,
        segment_id: GfaSegmentId,
        secondary_kmer_len: i32,
        reversible_successors: &mut F,
    ) -> bool
    where
        F: FnMut(&str, bool) -> Vec<char>,
    {
        let Some(slot) = self.segment_slots.get(segment_id.index) else {
            return false;
        };
        if !slot.live || slot.generation != segment_id.generation || slot.segment.is_empty() {
            return false;
        }
        let c = *slot.segment.seq.last().unwrap();
        let segment_len = slot.seq_len as i32;
        let paths = self.expand_ids(
            segment_id,
            segment_len - 1,
            secondary_kmer_len,
            0,
            usize::MAX,
            false,
        );
        for path in paths {
            if path.length() != secondary_kmer_len + 1 {
                return false;
            }
            let Some(left_segment_id) = path.segments.front().copied() else {
                return false;
            };
            if path.left < 0 {
                return false;
            }
            let pos = path.left as usize;
            let kmers = {
                let Some(left_segment) = self.segment_slots.get_mut(left_segment_id.index) else {
                    return false;
                };
                if !left_segment.live || left_segment.generation != left_segment_id.generation {
                    return false;
                }
                left_segment.segment.ensure_kmer_evidence_len();
                let Some(kmers) = left_segment.segment.left_kmers.get(pos) else {
                    return false;
                };
                kmers.clone()
            };
            for kmer in kmers {
                let kmer_seq = kmer.to_kmer_string(secondary_kmer_len as usize);
                if reversible_successors(&kmer_seq, true).contains(&gfa_base_char(c)) {
                    return false;
                }
            }
        }
        true
    }

    fn right_hair_has_no_secondary_support<F>(
        &mut self,
        segment_id: GfaSegmentId,
        secondary_kmer_len: i32,
        reversible_successors: &mut F,
    ) -> bool
    where
        F: FnMut(&str, bool) -> Vec<char>,
    {
        let Some(slot) = self.segment_slots.get(segment_id.index) else {
            return false;
        };
        if !slot.live || slot.generation != segment_id.generation || slot.segment.is_empty() {
            return false;
        }
        let c = slot.segment.seq[0];
        let paths = self.expand_ids(segment_id, 0, 0, secondary_kmer_len, usize::MAX, false);
        for path in paths {
            if path.length() != secondary_kmer_len + 1 {
                return false;
            }
            let Some(right_segment_id) = path.segments.back().copied() else {
                return false;
            };
            if path.right < 0 {
                return false;
            }
            let pos = path.right as usize;
            let kmers = {
                let Some(right_segment) = self.segment_slots.get_mut(right_segment_id.index) else {
                    return false;
                };
                if !right_segment.live || right_segment.generation != right_segment_id.generation {
                    return false;
                }
                right_segment.segment.ensure_kmer_evidence_len();
                let Some(kmers) = right_segment.segment.right_kmers.get(pos) else {
                    return false;
                };
                kmers.clone()
            };
            for kmer in kmers {
                let kmer_seq = kmer.to_kmer_string(secondary_kmer_len as usize);
                let rc = reverse_complement_string(&kmer_seq);
                let expected = complement(gfa_base_char(c));
                if reversible_successors(&rc, false).contains(&expected) {
                    return false;
                }
            }
        }
        true
    }

    /// Port of `GFAGraph::CollapsFreeEnds`.
    pub(crate) fn collaps_free_ends(&mut self) -> i32 {
        if self.kmer_len == 0 {
            return 0;
        }

        let mut collapsed = 0_i32;
        let left_pass_segments = self.segment_ids_in_order();
        for (idx, segment_id) in left_pass_segments.iter().copied().enumerate() {
            let Some(segment) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !segment.live
                || segment.generation != segment_id.generation
                || !segment.left_connections.is_empty()
                || segment.seq_len < self.kmer_len
            {
                continue;
            }
            let prefix: Vec<GfaBase> = segment.segment.seq[..self.kmer_len].to_vec();
            let first_base = segment.segment.seq[0];
            let group = segment.group;

            let mut ends = Vec::new();
            for other_id in left_pass_segments.iter().copied().skip(idx + 1) {
                let Some(other) = self.segment_slots.get(other_id.index) else {
                    continue;
                };
                if !other.live
                    || other.generation != other_id.generation
                    || !other.left_connections.is_empty()
                    || other.seq_len < self.kmer_len
                {
                    continue;
                }
                if other.segment.seq[..self.kmer_len] == prefix[..] {
                    ends.push(other_id);
                }
            }
            if ends.is_empty() {
                continue;
            }

            collapsed += 1;
            let mut new_segment = GfaSegment::from_bases(vec![first_base]);
            new_segment.group = group;
            let new_segment_id = self.push_segment_back_id(new_segment);
            ends.push(segment_id);
            for end_id in ends {
                let Some(end) = self.segment_slots.get_mut(end_id.index) else {
                    continue;
                };
                if !end.live || end.generation != end_id.generation {
                    continue;
                }
                if end.segment.pop_front_base_row().is_some() {
                    end.refresh_payload_cache();
                    self.link_segment_ids(new_segment_id, end_id);
                }
            }
        }

        let right_pass_segments = self.segment_ids_in_order();
        for (idx, segment_id) in right_pass_segments.iter().copied().enumerate() {
            let Some(segment) = self.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !segment.live
                || segment.generation != segment_id.generation
                || !segment.right_connections.is_empty()
                || segment.seq_len < self.kmer_len
            {
                continue;
            }
            let len = segment.seq_len;
            let suffix: Vec<GfaBase> = segment.segment.seq[len - self.kmer_len..].to_vec();
            let last_base = segment.segment.seq[len - 1];
            let group = segment.group;
            let mut ends = Vec::new();
            for other_id in right_pass_segments.iter().copied().skip(idx + 1) {
                let Some(other) = self.segment_slots.get(other_id.index) else {
                    continue;
                };
                if !other.live
                    || other.generation != other_id.generation
                    || !other.right_connections.is_empty()
                    || other.seq_len < self.kmer_len
                {
                    continue;
                }
                let other_len = other.seq_len;
                if other.segment.seq[other_len - self.kmer_len..] == suffix[..] {
                    ends.push(other_id);
                }
            }
            if ends.is_empty() {
                continue;
            }

            collapsed += 1;
            let mut new_segment = GfaSegment::from_bases(vec![last_base]);
            new_segment.group = group;
            let new_segment_id = self.push_segment_back_id(new_segment);
            ends.push(segment_id);
            for end_id in ends {
                let Some(end) = self.segment_slots.get_mut(end_id.index) else {
                    continue;
                };
                if !end.live || end.generation != end_id.generation {
                    continue;
                }
                if end.segment.pop_back_base_row().is_some() {
                    end.refresh_payload_cache();
                    self.link_segment_ids(end_id, new_segment_id);
                }
            }
        }

        let ids = self.segment_ids_in_order();
        for segment_id in &ids {
            self.sync_segment_ref_payload_from_slot(*segment_id);
        }
        self.sync_segment_ref_links_from_ids_many(ids);
        debug_assert!(self.check_segment_id_links());
        collapsed
    }

    fn remove_segments_by_id(&mut self, remove: &BTreeSet<GfaSegmentId>) {
        if remove.is_empty() {
            return;
        }

        let remove = remove.iter().copied().collect::<Vec<_>>();
        for segment_id in remove {
            let _ = self.remove_segment_id(segment_id);
        }
        debug_assert!(self.check_segment_arena());
        debug_assert!(self.check_segment_id_links());
    }

    /// Port of `GFAGraph::ReduceGraph`.
    pub(crate) fn reduce_graph(&mut self, min_len: i32, copies: &mut GfaCopyInfo) {
        self.merge_redundant_duplicates();
        if min_len > 0 {
            self.calculate_chain_length();
            self.remove_short_chains(min_len, true);
        }

        let mut erased_keys = BTreeSet::new();
        let mut erased_ids = BTreeSet::new();
        for segment_id in self.segment_ids_in_order() {
            if self.segment_marked_for_erase(segment_id).unwrap_or(false) {
                erased_keys.insert(segment_id);
                erased_ids.insert(segment_id);
            }
        }
        self.recalculate_copy_info(copies, &erased_keys);
        self.remove_segments_by_id(&erased_ids);
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(dead_code)]
pub(crate) struct GraphCleanerSelectedRead {
    pub(crate) holder: usize,
    pub(crate) side: usize,
    pub(crate) read: usize,
    pub(crate) read_len: usize,
    pub(crate) pair_type: u8,
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) struct GraphCleanerBlockedIndex<T> {
    block_size: usize,
    storage: Vec<Vec<T>>,
    len: usize,
}

#[allow(dead_code)]
impl<T> GraphCleanerBlockedIndex<T> {
    pub(crate) fn new(block_size: usize) -> Self {
        Self {
            block_size,
            storage: Vec::new(),
            len: 0,
        }
    }

    pub(crate) fn reset(&mut self, block_size: usize) {
        self.storage.clear();
        self.block_size = block_size;
        self.len = 0;
    }

    pub(crate) fn push(&mut self, value: T) -> usize {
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

    pub(crate) fn get(&self, index: usize) -> Option<&T> {
        if self.block_size == 0 {
            return None;
        }
        self.storage
            .get(index / self.block_size)
            .and_then(|block| block.get(index % self.block_size))
    }

    pub(crate) fn len(&self) -> usize {
        self.len
    }

    pub(crate) fn block_count(&self) -> usize {
        self.storage.len()
    }
}

impl<T> Default for GraphCleanerBlockedIndex<T> {
    fn default() -> Self {
        Self::new(1000)
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
#[allow(dead_code)]
pub(crate) struct GraphCleanerDecodedReadIndex {
    pub(crate) reversed: bool,
    pub(crate) pos: usize,
    pub(crate) selected_read_index: usize,
    pub(crate) holder: usize,
    pub(crate) side: usize,
    pub(crate) read: usize,
    pub(crate) sequence: String,
    pub(crate) pair_type: u8,
    pub(crate) mate_sequence: Option<String>,
}

#[derive(Clone, Debug, Default, Eq, PartialEq)]
#[allow(dead_code)]
pub(crate) struct GraphCleanerReadPos {
    // C++ stores a third `SAtomic<uint8_t>` tuple member as a per-entry lock
    // because worker threads push directly into the deques. Rust workers collect
    // `GraphCleanerPendingReadHit`s locally and the owner thread appends here.
    pub(crate) hits: Vec<u64>,
    pub(crate) terminal_hits: Vec<u64>,
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) enum GraphCleanerKmerMap<V> {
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

#[allow(dead_code)]
impl<V> GraphCleanerKmerMap<V> {
    pub(crate) fn new(kmer_len: usize) -> Self {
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

    pub(crate) fn clear(&mut self) {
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

    pub(crate) fn get(&self, kmer: &Kmer) -> Option<&V> {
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

    pub(crate) fn get_mut(&mut self, kmer: &Kmer) -> Option<&mut V> {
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

    pub(crate) fn contains_key(&self, kmer: &Kmer) -> bool {
        self.get(kmer).is_some()
    }

    fn contains_compact(&self, kmer: &GraphCleanerKmerKey) -> bool {
        self.get_compact(kmer).is_some()
    }

    #[inline(always)]
    fn contains_n<const N: usize>(&self, kmer: &KmerN<N>) -> bool {
        self.get_n(kmer).is_some()
    }

    #[inline(always)]
    fn get_n<const N: usize>(&self, kmer: &KmerN<N>) -> Option<&V> {
        match self {
            Self::Words1(map) => {
                debug_assert_eq!(N, 1);
                map.get(&KmerN::<1>::from_words(kmer.as_words()))
            }
            Self::Words2(map) => {
                debug_assert_eq!(N, 2);
                map.get(&KmerN::<2>::from_words(kmer.as_words()))
            }
            Self::Words3(map) => {
                debug_assert_eq!(N, 3);
                map.get(&KmerN::<3>::from_words(kmer.as_words()))
            }
            Self::Words4(map) => {
                debug_assert_eq!(N, 4);
                map.get(&KmerN::<4>::from_words(kmer.as_words()))
            }
            Self::Words5(map) => {
                debug_assert_eq!(N, 5);
                map.get(&KmerN::<5>::from_words(kmer.as_words()))
            }
            Self::Words6(map) => {
                debug_assert_eq!(N, 6);
                map.get(&KmerN::<6>::from_words(kmer.as_words()))
            }
            Self::Words7(map) => {
                debug_assert_eq!(N, 7);
                map.get(&KmerN::<7>::from_words(kmer.as_words()))
            }
            Self::Words8(map) => {
                debug_assert_eq!(N, 8);
                map.get(&KmerN::<8>::from_words(kmer.as_words()))
            }
            Self::Words9(map) => {
                debug_assert_eq!(N, 9);
                map.get(&KmerN::<9>::from_words(kmer.as_words()))
            }
            Self::Words10(map) => {
                debug_assert_eq!(N, 10);
                map.get(&KmerN::<10>::from_words(kmer.as_words()))
            }
            Self::Words11(map) => {
                debug_assert_eq!(N, 11);
                map.get(&KmerN::<11>::from_words(kmer.as_words()))
            }
            Self::Words12(map) => {
                debug_assert_eq!(N, 12);
                map.get(&KmerN::<12>::from_words(kmer.as_words()))
            }
            Self::Words13(map) => {
                debug_assert_eq!(N, 13);
                map.get(&KmerN::<13>::from_words(kmer.as_words()))
            }
            Self::Words14(map) => {
                debug_assert_eq!(N, 14);
                map.get(&KmerN::<14>::from_words(kmer.as_words()))
            }
            Self::Words15(map) => {
                debug_assert_eq!(N, 15);
                map.get(&KmerN::<15>::from_words(kmer.as_words()))
            }
            Self::Words16(map) => {
                debug_assert_eq!(N, 16);
                map.get(&KmerN::<16>::from_words(kmer.as_words()))
            }
        }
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

    fn entry_or_default_n<const N: usize>(&mut self, kmer: KmerN<N>) -> &mut V
    where
        V: Default,
    {
        match self {
            Self::Words1(map) => {
                debug_assert_eq!(N, 1);
                map.entry(KmerN::<1>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words2(map) => {
                debug_assert_eq!(N, 2);
                map.entry(KmerN::<2>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words3(map) => {
                debug_assert_eq!(N, 3);
                map.entry(KmerN::<3>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words4(map) => {
                debug_assert_eq!(N, 4);
                map.entry(KmerN::<4>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words5(map) => {
                debug_assert_eq!(N, 5);
                map.entry(KmerN::<5>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words6(map) => {
                debug_assert_eq!(N, 6);
                map.entry(KmerN::<6>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words7(map) => {
                debug_assert_eq!(N, 7);
                map.entry(KmerN::<7>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words8(map) => {
                debug_assert_eq!(N, 8);
                map.entry(KmerN::<8>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words9(map) => {
                debug_assert_eq!(N, 9);
                map.entry(KmerN::<9>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words10(map) => {
                debug_assert_eq!(N, 10);
                map.entry(KmerN::<10>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words11(map) => {
                debug_assert_eq!(N, 11);
                map.entry(KmerN::<11>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words12(map) => {
                debug_assert_eq!(N, 12);
                map.entry(KmerN::<12>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words13(map) => {
                debug_assert_eq!(N, 13);
                map.entry(KmerN::<13>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words14(map) => {
                debug_assert_eq!(N, 14);
                map.entry(KmerN::<14>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words15(map) => {
                debug_assert_eq!(N, 15);
                map.entry(KmerN::<15>::from_words(kmer.as_words()))
                    .or_default()
            }
            Self::Words16(map) => {
                debug_assert_eq!(N, 16);
                map.entry(KmerN::<16>::from_words(kmer.as_words()))
                    .or_default()
            }
        }
    }

    pub(crate) fn entry_or_default(&mut self, kmer: Kmer) -> &mut V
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

    pub(crate) fn entry_update_or_insert<F>(&mut self, kmer: Kmer, update: F, default: V)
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

const GRAPH_CLEANER_BUCKET_BLOCK: usize = 8;

#[derive(Clone, Debug)]
struct GraphCleanerBlockedBucket<const N: usize> {
    cells: [Option<(KmerN<N>, GraphCleanerReadPos)>; GRAPH_CLEANER_BUCKET_BLOCK],
    extra: Vec<(KmerN<N>, GraphCleanerReadPos)>,
}

impl<const N: usize> GraphCleanerBlockedBucket<N> {
    fn new() -> Self {
        Self {
            cells: std::array::from_fn(|_| None),
            extra: Vec::new(),
        }
    }

    fn get(&self, key: &KmerN<N>, hint: usize) -> Option<&GraphCleanerReadPos> {
        self.cell_pos(key, hint)
            .and_then(|pos| self.cells[pos].as_ref().map(|(_, value)| value))
            .or_else(|| {
                self.extra
                    .iter()
                    .rev()
                    .find(|(stored, _)| stored == key)
                    .map(|(_, value)| value)
            })
    }

    fn get_mut(&mut self, key: &KmerN<N>, hint: usize) -> Option<&mut GraphCleanerReadPos> {
        if let Some(pos) = self.cell_pos(key, hint) {
            return self.cells[pos].as_mut().map(|(_, value)| value);
        }
        self.extra
            .iter_mut()
            .rev()
            .find(|(stored, _)| stored == key)
            .map(|(_, value)| value)
    }

    fn entry_or_default(&mut self, key: KmerN<N>, hint: usize) -> &mut GraphCleanerReadPos {
        if let Some(pos) = self.cell_pos(&key, hint) {
            return self.cells[pos].as_mut().map(|(_, value)| value).unwrap();
        }
        if let Some(pos) = self.extra.iter().position(|(stored, _)| stored == &key) {
            return &mut self.extra[pos].1;
        }
        if let Some(pos) = self.empty_cell_pos(hint) {
            self.cells[pos] = Some((key, GraphCleanerReadPos::default()));
            return self.cells[pos].as_mut().map(|(_, value)| value).unwrap();
        }
        self.extra.push((key, GraphCleanerReadPos::default()));
        &mut self.extra.last_mut().unwrap().1
    }

    fn cell_pos(&self, key: &KmerN<N>, hint: usize) -> Option<usize> {
        if let Some((stored, _)) = self.cells[hint].as_ref() {
            if stored == key {
                return Some(hint);
            }
        } else {
            return None;
        }
        for shift in 0..GRAPH_CLEANER_BUCKET_BLOCK {
            if shift == hint {
                continue;
            }
            match self.cells[shift].as_ref() {
                None => return None,
                Some((stored, _)) if stored == key => return Some(shift),
                Some(_) => {}
            }
        }
        None
    }

    fn empty_cell_pos(&self, hint: usize) -> Option<usize> {
        if self.cells[hint].is_none() {
            return Some(hint);
        }
        (0..GRAPH_CLEANER_BUCKET_BLOCK).find(|&shift| shift != hint && self.cells[shift].is_none())
    }

    fn occupied_read_pos_count(&self) -> usize {
        self.cells
            .iter()
            .flatten()
            .filter(|(_, read_pos)| !read_pos.hits.is_empty())
            .count()
            + self
                .extra
                .iter()
                .filter(|(_, read_pos)| !read_pos.hits.is_empty())
                .count()
    }

    fn total_hit_count(&self) -> usize {
        self.cells
            .iter()
            .flatten()
            .map(|(_, read_pos)| read_pos.hits.len())
            .sum::<usize>()
            + self
                .extra
                .iter()
                .map(|(_, read_pos)| read_pos.hits.len())
                .sum::<usize>()
    }
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) struct GraphCleanerBlockedReadPosMap<const N: usize> {
    buckets: Vec<GraphCleanerBlockedBucket<N>>,
}

#[allow(dead_code)]
impl<const N: usize> GraphCleanerBlockedReadPosMap<N> {
    fn new() -> Self {
        Self {
            buckets: vec![GraphCleanerBlockedBucket::new()],
        }
    }

    fn reset_cells(&mut self, cells: usize) {
        let bucket_count = cells.div_ceil(GRAPH_CLEANER_BUCKET_BLOCK).max(1);
        self.buckets.clear();
        self.buckets
            .resize_with(bucket_count, GraphCleanerBlockedBucket::new);
    }

    fn clear(&mut self) {
        for bucket in &mut self.buckets {
            *bucket = GraphCleanerBlockedBucket::new();
        }
    }

    fn get(&self, key: &KmerN<N>) -> Option<&GraphCleanerReadPos> {
        let (bucket, hint) = self.bucket_pos(key);
        self.buckets[bucket].get(key, hint)
    }

    fn get_mut(&mut self, key: &KmerN<N>) -> Option<&mut GraphCleanerReadPos> {
        let (bucket, hint) = self.bucket_pos(key);
        self.buckets[bucket].get_mut(key, hint)
    }

    fn entry_or_default(&mut self, key: KmerN<N>) -> &mut GraphCleanerReadPos {
        let (bucket, hint) = self.bucket_pos(&key);
        self.buckets[bucket].entry_or_default(key, hint)
    }

    fn occupied_read_pos_count(&self) -> usize {
        self.buckets
            .iter()
            .map(GraphCleanerBlockedBucket::occupied_read_pos_count)
            .sum()
    }

    fn total_hit_count(&self) -> usize {
        self.buckets
            .iter()
            .map(GraphCleanerBlockedBucket::total_hit_count)
            .sum()
    }

    fn bucket_pos(&self, key: &KmerN<N>) -> (usize, usize) {
        let bucket_span = self.buckets.len() * GRAPH_CLEANER_BUCKET_BLOCK;
        let pos = key.oahash() as usize % bucket_span;
        (
            pos / GRAPH_CLEANER_BUCKET_BLOCK,
            pos % GRAPH_CLEANER_BUCKET_BLOCK,
        )
    }
}

#[derive(Clone, Debug)]
#[allow(dead_code)]
pub(crate) enum GraphCleanerReadPosMap {
    Words1(GraphCleanerBlockedReadPosMap<1>),
    Words2(GraphCleanerBlockedReadPosMap<2>),
    Words3(GraphCleanerBlockedReadPosMap<3>),
    Words4(GraphCleanerBlockedReadPosMap<4>),
    Words5(GraphCleanerBlockedReadPosMap<5>),
    Words6(GraphCleanerBlockedReadPosMap<6>),
    Words7(GraphCleanerBlockedReadPosMap<7>),
    Words8(GraphCleanerBlockedReadPosMap<8>),
    Words9(GraphCleanerBlockedReadPosMap<9>),
    Words10(GraphCleanerBlockedReadPosMap<10>),
    Words11(GraphCleanerBlockedReadPosMap<11>),
    Words12(GraphCleanerBlockedReadPosMap<12>),
    Words13(GraphCleanerBlockedReadPosMap<13>),
    Words14(GraphCleanerBlockedReadPosMap<14>),
    Words15(GraphCleanerBlockedReadPosMap<15>),
    Words16(GraphCleanerBlockedReadPosMap<16>),
}

#[allow(dead_code)]
impl GraphCleanerReadPosMap {
    pub(crate) fn new(kmer_len: usize) -> Self {
        crate::dispatch_kmer_precision!(kmer_len, |N| { Self::new_n::<N>() })
    }

    fn new_n<const N: usize>() -> Self {
        macro_rules! map_variant {
            ($($n:literal => $variant:ident),+ $(,)?) => {
                match N {
                    $($n => Self::$variant(GraphCleanerBlockedReadPosMap::new()),)+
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

    fn reset_cells(&mut self, cells: usize) {
        match self {
            Self::Words1(map) => map.reset_cells(cells),
            Self::Words2(map) => map.reset_cells(cells),
            Self::Words3(map) => map.reset_cells(cells),
            Self::Words4(map) => map.reset_cells(cells),
            Self::Words5(map) => map.reset_cells(cells),
            Self::Words6(map) => map.reset_cells(cells),
            Self::Words7(map) => map.reset_cells(cells),
            Self::Words8(map) => map.reset_cells(cells),
            Self::Words9(map) => map.reset_cells(cells),
            Self::Words10(map) => map.reset_cells(cells),
            Self::Words11(map) => map.reset_cells(cells),
            Self::Words12(map) => map.reset_cells(cells),
            Self::Words13(map) => map.reset_cells(cells),
            Self::Words14(map) => map.reset_cells(cells),
            Self::Words15(map) => map.reset_cells(cells),
            Self::Words16(map) => map.reset_cells(cells),
        }
    }

    pub(crate) fn clear(&mut self) {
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

    pub(crate) fn get(&self, kmer: &Kmer) -> Option<&GraphCleanerReadPos> {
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

    fn get_compact(&self, kmer: &GraphCleanerKmerKey) -> Option<&GraphCleanerReadPos> {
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

    fn contains_n<const N: usize>(&self, kmer: &KmerN<N>) -> bool {
        self.get_n(kmer).is_some()
    }

    fn get_n<const N: usize>(&self, kmer: &KmerN<N>) -> Option<&GraphCleanerReadPos> {
        macro_rules! get {
            ($n:literal, $variant:ident) => {{
                let key = KmerN::<$n>::from_words(kmer.as_words());
                let Self::$variant(map) = self else {
                    unreachable!("read_pos precision variant mismatch")
                };
                map.get(&key)
            }};
        }
        match N {
            1 => get!(1, Words1),
            2 => get!(2, Words2),
            3 => get!(3, Words3),
            4 => get!(4, Words4),
            5 => get!(5, Words5),
            6 => get!(6, Words6),
            7 => get!(7, Words7),
            8 => get!(8, Words8),
            9 => get!(9, Words9),
            10 => get!(10, Words10),
            11 => get!(11, Words11),
            12 => get!(12, Words12),
            13 => get!(13, Words13),
            14 => get!(14, Words14),
            15 => get!(15, Words15),
            16 => get!(16, Words16),
            _ => unreachable!("unsupported dispatched kmer precision {}", N),
        }
    }

    fn get_mut_n<const N: usize>(&mut self, kmer: &KmerN<N>) -> Option<&mut GraphCleanerReadPos> {
        macro_rules! get_mut {
            ($n:literal, $variant:ident) => {{
                let key = KmerN::<$n>::from_words(kmer.as_words());
                let Self::$variant(map) = self else {
                    unreachable!("read_pos precision variant mismatch")
                };
                map.get_mut(&key)
            }};
        }
        match N {
            1 => get_mut!(1, Words1),
            2 => get_mut!(2, Words2),
            3 => get_mut!(3, Words3),
            4 => get_mut!(4, Words4),
            5 => get_mut!(5, Words5),
            6 => get_mut!(6, Words6),
            7 => get_mut!(7, Words7),
            8 => get_mut!(8, Words8),
            9 => get_mut!(9, Words9),
            10 => get_mut!(10, Words10),
            11 => get_mut!(11, Words11),
            12 => get_mut!(12, Words12),
            13 => get_mut!(13, Words13),
            14 => get_mut!(14, Words14),
            15 => get_mut!(15, Words15),
            16 => get_mut!(16, Words16),
            _ => unreachable!("unsupported dispatched kmer precision {}", N),
        }
    }

    fn entry_or_default_compact(&mut self, kmer: GraphCleanerKmerKey) -> &mut GraphCleanerReadPos {
        macro_rules! entry_or_default {
            ($map:expr, $n:literal) => {{
                debug_assert_eq!(kmer.len, $n);
                $map.entry_or_default(KmerN::<$n>::from_words(kmer.active_words()))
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

    fn occupied_read_pos_count(&self) -> usize {
        match self {
            Self::Words1(map) => map.occupied_read_pos_count(),
            Self::Words2(map) => map.occupied_read_pos_count(),
            Self::Words3(map) => map.occupied_read_pos_count(),
            Self::Words4(map) => map.occupied_read_pos_count(),
            Self::Words5(map) => map.occupied_read_pos_count(),
            Self::Words6(map) => map.occupied_read_pos_count(),
            Self::Words7(map) => map.occupied_read_pos_count(),
            Self::Words8(map) => map.occupied_read_pos_count(),
            Self::Words9(map) => map.occupied_read_pos_count(),
            Self::Words10(map) => map.occupied_read_pos_count(),
            Self::Words11(map) => map.occupied_read_pos_count(),
            Self::Words12(map) => map.occupied_read_pos_count(),
            Self::Words13(map) => map.occupied_read_pos_count(),
            Self::Words14(map) => map.occupied_read_pos_count(),
            Self::Words15(map) => map.occupied_read_pos_count(),
            Self::Words16(map) => map.occupied_read_pos_count(),
        }
    }

    fn total_hit_count(&self) -> usize {
        match self {
            Self::Words1(map) => map.total_hit_count(),
            Self::Words2(map) => map.total_hit_count(),
            Self::Words3(map) => map.total_hit_count(),
            Self::Words4(map) => map.total_hit_count(),
            Self::Words5(map) => map.total_hit_count(),
            Self::Words6(map) => map.total_hit_count(),
            Self::Words7(map) => map.total_hit_count(),
            Self::Words8(map) => map.total_hit_count(),
            Self::Words9(map) => map.total_hit_count(),
            Self::Words10(map) => map.total_hit_count(),
            Self::Words11(map) => map.total_hit_count(),
            Self::Words12(map) => map.total_hit_count(),
            Self::Words13(map) => map.total_hit_count(),
            Self::Words14(map) => map.total_hit_count(),
            Self::Words15(map) => map.total_hit_count(),
            Self::Words16(map) => map.total_hit_count(),
        }
    }
}

impl std::ops::Index<&Kmer> for GraphCleanerReadPosMap {
    type Output = GraphCleanerReadPos;

    fn index(&self, index: &Kmer) -> &Self::Output {
        self.get(index).expect("kmer key not found")
    }
}

impl<V> std::ops::Index<&Kmer> for GraphCleanerKmerMap<V> {
    type Output = V;

    fn index(&self, index: &Kmer) -> &Self::Output {
        self.get(index).expect("kmer key not found")
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum GraphCleanerReadSupport {
    Supported,
    NotSupported,
    LowCoverage,
}

#[derive(Clone, Debug)]
struct GraphCleanerPendingReadHit<const N: usize> {
    kmer: KmerN<N>,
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
struct GraphCleanerIndexJobResult<const N: usize> {
    selected_reads: Vec<GraphCleanerSelectedRead>,
    hits: Vec<GraphCleanerPendingReadHit<N>>,
}

#[derive(Clone)]
#[allow(dead_code)]
pub(crate) struct GraphCleaner<'a> {
    pub(crate) kmer_len: usize,
    pub(crate) entropy_level: f64,
    pub(crate) no_reads: bool,
    pub(crate) no_pairs: bool,
    pub(crate) spider_ends: Option<&'a BTreeSet<Kmer>>,
    graph: Option<&'a KmerCount>,
    graph_kmers: Option<GraphCleanerKmerMap<()>>,
    pub(crate) read_length: usize,
    pub(crate) insert_length: usize,
    pub(crate) insert_min: usize,
    pub(crate) insert_max: usize,
    pub(crate) graph_colors: GraphCleanerKmerMap<u8>,
    pub(crate) read_colors: Vec<[Vec<u8>; 2]>,
    pub(crate) read_pos: GraphCleanerReadPosMap,
    selected_read_blocks: GraphCleanerBlockedIndex<GraphCleanerSelectedRead>,
    pub(crate) kmers_in_assembly: usize,
}

#[allow(dead_code)]
impl<'a> GraphCleaner<'a> {
    /// First-pass port of `GraphCleaner` construction through read indexing.
    ///
    /// This does not yet run upstream `AlignReads`; it translates the
    /// bottom-up prefiltering state used by the later read/pair support checks:
    /// read-length estimation, graph color assignment, graph-kmer hash setup,
    /// read color selection, and read-position indexing.
    pub(crate) fn new(
        graphs: &mut [GfaGraph],
        raw_reads: &mut [ReadPair],
        kmer_len: usize,
        entropy_level: f64,
        no_reads: bool,
        no_pairs: bool,
        ncores: usize,
    ) -> Self {
        let mut cleaner = Self::new_empty(kmer_len, entropy_level, no_reads, no_pairs, None);
        if no_reads && no_pairs {
            return cleaner;
        }
        cleaner.estimate_reads_from_raw_lengths(raw_reads);
        cleaner.color_kmers(graphs, ncores);
        cleaner.init_kmer_hash(graphs);
        cleaner.clip_reads(raw_reads);
        cleaner.index_reads(raw_reads, graphs.first().map(|g| g.id).unwrap_or_default());
        cleaner
    }

    pub(crate) fn new_with_graph(
        graphs: &mut [GfaGraph],
        graph: &'a KmerCount,
        raw_reads: &mut [ReadPair],
        kmer_len: usize,
        fraction: f64,
        entropy_level: f64,
        no_reads: bool,
        no_pairs: bool,
        ncores: usize,
    ) -> Self {
        let mut cleaner = Self::new_empty(kmer_len, entropy_level, no_reads, no_pairs, Some(graph));
        if no_reads && no_pairs {
            return cleaner;
        }
        cleaner.estimate_reads(raw_reads, graph, fraction, ncores);
        if !graph.has_graph_index() {
            cleaner.init_graph_kmers(graph);
        }
        cleaner.color_kmers(graphs, ncores);
        cleaner.init_kmer_hash(graphs);
        cleaner.clip_reads(raw_reads);
        cleaner.index_reads(raw_reads, graphs.first().map(|g| g.id).unwrap_or_default());
        cleaner
    }

    fn new_empty(
        kmer_len: usize,
        entropy_level: f64,
        no_reads: bool,
        no_pairs: bool,
        graph: Option<&'a KmerCount>,
    ) -> Self {
        Self {
            kmer_len,
            entropy_level,
            no_reads,
            no_pairs,
            spider_ends: None,
            graph,
            graph_kmers: None,
            read_length: 0,
            insert_length: 0,
            insert_min: 0,
            insert_max: 0,
            graph_colors: GraphCleanerKmerMap::new(kmer_len),
            read_colors: Vec::new(),
            read_pos: GraphCleanerReadPosMap::new(kmer_len),
            selected_read_blocks: GraphCleanerBlockedIndex::new(1000),
            kmers_in_assembly: 0,
        }
    }

    /// Port of `GraphCleaner::EstimateReads` without mate-connection sampling.
    pub(crate) fn estimate_reads(
        &mut self,
        raw_reads: &[ReadPair],
        graph: &KmerCount,
        fraction: f64,
        ncores: usize,
    ) {
        let mut total_seq = 0usize;
        let mut total_reads = 0usize;
        let mut mates = 0usize;
        for reads in raw_reads {
            total_seq += reads[0].total_seq() + reads[1].total_seq();
            total_reads += reads[0].read_num() + reads[1].read_num();
            mates += reads[0].read_num();
        }
        self.read_length = if total_reads > 0 {
            ((total_seq as f64 / total_reads as f64) + 0.5).floor() as usize
        } else {
            0
        };

        if mates > 0 {
            let connected = paired_reads::connect_pairs_full_with_output(
                &sample_mate_pairs_for_insert_estimate(raw_reads, 10_000, ncores),
                graph,
                self.kmer_len,
                2000,
                fraction,
                0,
                false,
                &StdioOutput,
            )
            .connected;
            let mut connected_lengths = connected
                .read_lengths()
                .iter()
                .copied()
                .map(|len| len as usize)
                .collect::<Vec<_>>();
            connected_lengths.sort_unstable();
            self.insert_length = nxx_from_lengths(&connected_lengths, 0.50);
            self.insert_max = nxx_from_lengths(&connected_lengths, 0.15);
            self.insert_min = nxx_from_lengths(&connected_lengths, 0.85);
        }
        crate::rss_probe::log_values(
            "graph_cleaner_estimate_reads",
            &[
                ("read_length", self.read_length),
                ("insert_max", self.insert_max),
                ("insert_length", self.insert_length),
                ("insert_min", self.insert_min),
            ],
        );
    }

    fn init_graph_kmers(&mut self, graph: &KmerCount) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            let mut graph_kmers = GraphCleanerKmerMap::new_n::<N>();
            for index in 0..graph.size() {
                let (kmer, _) = graph.get_kmer_count_n::<N>(index);
                let _ = graph_kmers.entry_or_default_n(kmer);
            }
            self.graph_kmers = Some(graph_kmers);
        });
    }

    fn estimate_reads_from_raw_lengths(&mut self, raw_reads: &[ReadPair]) {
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
    pub(crate) fn color_kmers(&mut self, graphs: &mut [GfaGraph], ncores: usize) {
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
    pub(crate) fn color_kmers_job(&mut self, graph: &GfaGraph) {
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
    pub(crate) fn init_kmer_hash(&mut self, graphs: &[GfaGraph]) {
        crate::dispatch_kmer_precision!(self.kmer_len, |N| { self.init_kmer_hash_n::<N>(graphs) })
    }

    fn init_kmer_hash_n<const N: usize>(&mut self, graphs: &[GfaGraph]) {
        let mut retained_kmers = 0usize;
        for graph in graphs {
            for kmer in graph_evidence_kmers_n::<N>(graph) {
                let kmer_seq = kmer.to_kmer_string(self.kmer_len);
                if entropy_str(&kmer_seq) > self.entropy_level {
                    retained_kmers += 2;
                }
            }
        }
        self.read_pos.reset_cells(5 * retained_kmers.max(1));
        for graph in graphs {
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
    }

    /// Port of `GraphCleaner::KmerHashJob` over one GFA graph.
    pub(crate) fn kmer_hash_job(&mut self, graph: &GfaGraph) {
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
    pub(crate) fn clip_reads(&mut self, raw_reads: &mut [ReadPair]) {
        let total_reads: usize = raw_reads
            .iter()
            .map(|reads| reads[0].read_num() + reads[1].read_num())
            .sum();
        let total_seq: usize = raw_reads
            .iter()
            .map(|reads| reads[0].total_seq() + reads[1].total_seq())
            .sum();
        self.read_colors = raw_reads
            .par_iter_mut()
            .map(|reads| {
                let mut colors = [Vec::new(), Vec::new()];
                self.clip_reads_job(reads, &mut colors);
                colors
            })
            .collect();
        let total_reads_after: usize = raw_reads
            .iter()
            .map(|reads| reads[0].read_num() + reads[1].read_num())
            .sum();
        let total_seq_after: usize = raw_reads
            .iter()
            .map(|reads| reads[0].total_seq() + reads[1].total_seq())
            .sum();
        crate::rss_probe::log_values(
            "graph_cleaner_clip_reads",
            &[
                ("raw_reads", total_reads),
                ("raw_sequence", total_seq),
                ("reads_after_clip", total_reads_after),
                ("sequence_after_clip", total_seq_after),
            ],
        );
    }

    /// Port of `GraphCleaner::ClipReadsJob`.
    pub(crate) fn clip_reads_job(&self, reads: &mut ReadPair, colors: &mut [Vec<u8>; 2]) {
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

            let (clip1, color1) = self.clip_packed_read(&first);
            let (clip2, color2) = self.clip_packed_read(&second);
            if color1 != 0 || color2 != 0 {
                clipped_paired.push_read_range(&first, clip1);
                colors[0].push(color1);
                clipped_paired.push_read_range(&second, clip2);
                colors[0].push(color2);
            }
        }

        let mut unpaired_iter = reads[1].string_iter();
        while !unpaired_iter.at_end() {
            let read = unpaired_iter.clone();
            unpaired_iter.advance();
            let (clip, color) = self.clip_packed_read(&read);
            if color != 0 {
                clipped_unpaired.push_read_range(&read, clip);
                colors[1].push(color);
            }
        }

        reads[0].swap(&mut clipped_paired);
        reads[1].swap(&mut clipped_unpaired);
    }

    /// Port of `GraphCleaner::IndexReads`.
    pub(crate) fn index_reads(&mut self, clipped_reads: &[ReadPair], graph_id: i32) -> usize {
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
                if let Some(read_pos) = self.read_pos.get_mut_n(&pending.kmer) {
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
    pub(crate) fn index_reads_job(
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
    pub(crate) fn length_supported_by_reads(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let Some(path) = graph.ref_path_to_id_path(path) else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                path.length().max(0) as usize,
            );
        };
        self.length_supported_by_reads_id(
            clipped_reads,
            graph,
            &path,
            to_right,
            not_aligned_len,
            not_aligned_count,
            aligned_count,
        )
    }

    pub(crate) fn length_supported_by_reads_id(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaIdPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let slen = path.length().max(0) as usize;
        let mut counts = graph_cleaner_read_counts_id(graph, path, to_right);
        if counts.len() < 2 {
            return (GraphCleanerReadSupport::Supported, slen);
        }

        let Some(seq) = graph.id_path_sequence(path) else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                *counts.keys().next().unwrap_or(&slen),
            );
        };
        let compare_seq = if to_right {
            seq.clone()
        } else {
            reverse_complement_string(&seq)
        };
        let extra_len = (not_aligned_len / 2).min(self.kmer_len.saturating_sub(2));
        let Some((seed, shift)) = graph_cleaner_read_support_seed_id(
            graph,
            path,
            &seq,
            to_right,
            self.kmer_len,
            extra_len,
        ) else {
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
        let mut hit_idx = 0usize;
        let mut sorted_so_far = 0usize;
        let chunk_for_sort = 25usize;
        while hit_idx < hits.len() {
            if hit_idx == sorted_so_far {
                sorted_so_far = (sorted_so_far + chunk_for_sort).min(hits.len());
                cpp_partial_sort_by(
                    &mut hits[hit_idx..],
                    sorted_so_far - hit_idx,
                    |left, right| right.0.cmp(&left.0),
                );
            }
            let (possible_extend, read_len, reversed, selected) = hits[hit_idx];
            hit_idx += 1;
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
            let Some(clipped) = graph_cleaner_oriented_clipped_sequence(
                &selected_sequence,
                left_clip,
                right_clip,
                reversed,
            ) else {
                continue;
            };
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
    pub(crate) fn length_supported_by_pairs(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let Some(path) = graph.ref_path_to_id_path(path) else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                path.length().max(0) as usize,
            );
        };
        self.length_supported_by_pairs_id(
            clipped_reads,
            graph,
            &path,
            to_right,
            not_aligned_len,
            not_aligned_count,
            aligned_count,
        )
    }

    pub(crate) fn length_supported_by_pairs_id(
        &self,
        clipped_reads: &[ReadPair],
        graph: &GfaGraph,
        path: &GfaIdPath,
        to_right: bool,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> (GraphCleanerReadSupport, usize) {
        let slen = path.length().max(0) as usize;
        let base_counts = graph_cleaner_read_counts_id(graph, path, to_right);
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

        let Some(seq) = graph.id_path_sequence(path) else {
            return (
                GraphCleanerReadSupport::LowCoverage,
                *counts.keys().next().unwrap_or(&slen),
            );
        };
        let compare_seq = if to_right {
            seq.clone()
        } else {
            reverse_complement_string(&seq)
        };
        let starting_kmers = crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            graph_cleaner_pair_starting_kmers_id_n::<N>(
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
        let mut hit_idx = 0usize;
        let mut sorted_so_far = 0usize;
        let chunk_for_sort = 25usize;
        while hit_idx < hits.len() {
            if hit_idx == sorted_so_far {
                sorted_so_far = (sorted_so_far + chunk_for_sort).min(hits.len());
                cpp_partial_sort_by(
                    &mut hits[hit_idx..],
                    sorted_so_far - hit_idx,
                    |left, right| right.0.cmp(&left.0),
                );
            }
            let (possible_extend, first_clip, read_len, reversed, mate_exists, selected) =
                hits[hit_idx];
            hit_idx += 1;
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
            let Some(clipped) = graph_cleaner_oriented_clipped_sequence(
                &selected_sequence,
                left_clip,
                right_clip,
                reversed,
            ) else {
                continue;
            };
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
            // The first mate retires a prefix of supported forks.
            while counts
                .first_key_value()
                .is_some_and(|(_, (aligned, _, _))| *aligned >= aligned_count)
            {
                counts.pop_first();
            }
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
                    if *aligned >= aligned_count {
                        counts.remove(&count_len);
                    }
                }
            }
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
    pub(crate) fn align_reads(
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
            let segment_ids = graph.segment_ids_in_order();
            for segment_id in segment_ids.iter().copied() {
                let Some(slot) = graph.segment_slots.get_mut(segment_id.index) else {
                    continue;
                };
                if !slot.live || slot.generation != segment_id.generation {
                    continue;
                }
                slot.group = *group;
                slot.segment.group = *group;
            }
            for segment_id in segment_ids {
                graph.sync_segment_ref_payload_from_slot(segment_id);
            }
        }
        results
    }

    /// First-pass colored-graph cleanup loop from the `GraphCleaner` constructor.
    pub(crate) fn align_colored_graphs(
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
            let selected_reads = self.index_reads(clipped_reads, graph_id);
            crate::rss_probe::log_values(
                "graph_cleaner_after_index_reads",
                &[
                    ("graph_id", graph_id as usize),
                    ("selected_reads", selected_reads),
                    ("read_hash_elements", self.kmers_in_assembly),
                    ("total_entries", self.read_pos.total_hit_count()),
                ],
            );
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
    pub(crate) fn align_reads_job(
        &self,
        clipped_reads: &[ReadPair],
        mut graph: GfaGraph,
        min_len: usize,
        maxp: usize,
        not_aligned_len: usize,
        not_aligned_count: usize,
        aligned_count: usize,
    ) -> Vec<GfaGraph> {
        crate::rss_probe::log_values(
            "graph_cleaner_align_job_start",
            &[("live_segments", graph.len())],
        );
        self.align_reads_same_pair_bubble_pass(&mut graph, maxp);
        crate::rss_probe::log_values(
            "graph_cleaner_after_same_pair_bubble",
            &[("live_segments", graph.len())],
        );
        graph.cut_to_chunks();
        crate::rss_probe::log_values(
            "graph_cleaner_after_cut_to_chunks",
            &[("live_segments", graph.len())],
        );
        let mut graph_copy = graph.clone();
        let initial_gsize = graph.len().max(1);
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
            crate::rss_probe::log_values(
                "graph_cleaner_after_read_support_pass",
                &[("live_segments", graph.len())],
            );
            if !interrupted {
                graph.reduce_graph(min_len.min(i32::MAX as usize) as i32, &mut copies);
                last_gsize = graph.len();
                crate::rss_probe::log_values(
                    "graph_cleaner_after_read_reduce_graph",
                    &[("live_segments", graph.len())],
                );
            } else {
                read_interrupted = true;
                graph = graph_copy;
                crate::rss_probe::log_values(
                    "graph_cleaner_after_read_interrupt_restore",
                    &[("live_segments", graph.len())],
                );
            }
        }
        if !read_interrupted && !self.no_pairs && self.insert_length > 0 {
            graph_copy = graph.clone();
            for segment_id in graph.segment_ids_in_order() {
                graph.set_segment_check_flags(segment_id, false, false);
            }
            for (not_checked, checked) in copies.values_mut() {
                not_checked.append(checked);
            }
            let interrupted = self.align_reads_support_pass(
                clipped_reads,
                &mut graph,
                true,
                self.insert_max,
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
                graph.reduce_graph(min_len.min(i32::MAX as usize) as i32, &mut copies);
            } else {
                graph = graph_copy;
            }
        }
        crate::rss_probe::log_values(
            "graph_cleaner_before_remove_redundant_paths",
            &[("live_segments", graph.len())],
        );
        if let Some(ends) = self.spider_ends {
            connector::merge_spider_forks(&mut graph, ends);
        } else {
            graph.remove_redundant_paths(maxp);
            crate::rss_probe::log_values(
                "graph_cleaner_after_remove_redundant_paths",
                &[("live_segments", graph.len())],
            );
            graph.merge_forks();
        }
        crate::rss_probe::log_values(
            "graph_cleaner_after_merge_forks",
            &[("live_segments", graph.len())],
        );
        graph.assign_group_number();
        let split = graph.split_groups_into();
        crate::rss_probe::log_values(
            "graph_cleaner_after_split_groups",
            &[("graphs", split.len())],
        );
        split
    }

    fn align_reads_same_pair_bubble_pass(&self, graph: &mut GfaGraph, maxp: usize) {
        let segments = graph.segment_ids_in_order();
        for segment_id in segments {
            if graph.segment_marked_for_erase(segment_id).unwrap_or(false) {
                continue;
            }
            self.align_reads_same_pair_right(graph, segment_id, maxp);
            if !graph.segment_marked_for_erase(segment_id).unwrap_or(true) {
                self.align_reads_same_pair_left(graph, segment_id, maxp);
            }
        }
    }

    fn align_reads_same_pair_right(
        &self,
        graph: &mut GfaGraph,
        segment_id: GfaSegmentId,
        maxp: usize,
    ) {
        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
            return;
        };
        if !segment.live
            || segment.generation != segment_id.generation
            || segment.right_connections.len() != 2
            || segment
                .segment
                .forks
                .last()
                .is_none_or(|fork| fork & GFA_RIGHT_FORK == 0)
        {
            return;
        }
        let seglen = segment.seq_len;

        let mut shift = self.align_reads_right_homopolymer_shift(graph, segment_id);
        let mut paths = graph.expand_ids(
            segment_id,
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
            paths = graph.expand_ids(
                segment_id,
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
                .skip(1)
                .take(path.segments.len().saturating_sub(2))
                .all(|segment_id| graph.segment_slots[segment_id.index].left_connections.len() == 1)
        });
    }

    fn align_reads_same_pair_left(
        &self,
        graph: &mut GfaGraph,
        segment_id: GfaSegmentId,
        maxp: usize,
    ) {
        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
            return;
        };
        if !segment.live
            || segment.generation != segment_id.generation
            || segment.left_connections.len() != 2
            || segment
                .segment
                .forks
                .first()
                .is_none_or(|fork| fork & GFA_LEFT_FORK == 0)
        {
            return;
        }
        let seglen = segment.seq_len;

        let mut shift = self.align_reads_left_homopolymer_shift(graph, segment_id);
        let mut paths = graph.expand_ids(
            segment_id,
            0,
            self.kmer_len.saturating_sub(1 + shift) as i32,
            shift as i32,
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
            paths = graph.expand_ids(
                segment_id,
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
                .skip(1)
                .take(path.segments.len().saturating_sub(2))
                .all(|segment_id| {
                    graph.segment_slots[segment_id.index]
                        .right_connections
                        .len()
                        == 1
                })
        });
    }

    fn align_reads_right_homopolymer_shift(
        &self,
        graph: &GfaGraph,
        segment_id: GfaSegmentId,
    ) -> usize {
        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
            return 0;
        };
        if !segment.live || segment.generation != segment_id.generation {
            return 0;
        }
        let seglen = segment.seq_len;
        if seglen <= 1 {
            return 0;
        }
        let Some(&lastc) = segment.segment.seq.last() else {
            return 0;
        };
        if !segment
            .right_connections
            .iter()
            .copied()
            .filter_map(|right_id| {
                graph
                    .segment_slots
                    .get(right_id.index)
                    .map(|slot| (right_id, slot))
            })
            .any(|(right_id, right)| {
                right.live
                    && right.generation == right_id.generation
                    && right.segment.seq.first().is_some_and(|base| *base == lastc)
            })
        {
            return 0;
        }
        let mut shift = 0usize;
        while shift + 1 < seglen.min(self.kmer_len.saturating_sub(1))
            && segment.segment.seq[seglen - 2 - shift] == lastc
        {
            shift += 1;
        }
        shift
    }

    fn align_reads_left_homopolymer_shift(
        &self,
        graph: &GfaGraph,
        segment_id: GfaSegmentId,
    ) -> usize {
        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
            return 0;
        };
        if !segment.live || segment.generation != segment_id.generation {
            return 0;
        }
        let seglen = segment.seq_len;
        if seglen <= 1 {
            return 0;
        }
        let Some(&firstc) = segment.segment.seq.first() else {
            return 0;
        };
        if !segment
            .left_connections
            .iter()
            .copied()
            .filter_map(|left_id| {
                graph
                    .segment_slots
                    .get(left_id.index)
                    .map(|slot| (left_id, slot))
            })
            .any(|(left_id, left)| {
                left.live
                    && left.generation == left_id.generation
                    && left.segment.seq.last().is_some_and(|base| *base == firstc)
            })
        {
            return 0;
        }
        let mut shift = 0usize;
        while shift + 1 < seglen.min(self.kmer_len.saturating_sub(1))
            && segment.segment.seq[shift + 1] == firstc
        {
            shift += 1;
        }
        shift
    }

    fn remove_unique_same_pair_path<F>(
        &self,
        graph: &mut GfaGraph,
        paths: Vec<GfaIdPath>,
        to_right: bool,
        simple_chain: F,
    ) where
        F: Fn(&GfaGraph, &GfaIdPath) -> bool,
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
            .map(|path| {
                graph
                    .id_path_sequence(path)
                    .is_some_and(|sequence| self.path_kmer_has_exact_mate_pair(sequence))
            })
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
                .skip(1)
                .take(path.segments.len() - 2)
                .copied()
                .collect::<BTreeSet<_>>();
            graph.remove_segments_by_id(&remove);
        } else if to_right {
            if let (Some(left_id), Some(right_id)) = (
                path.segments.front().copied(),
                path.segments.back().copied(),
            ) {
                graph.unlink_segment_ids(left_id, right_id);
            }
        } else if let (Some(left_id), Some(right_id)) = (
            path.segments.front().copied(),
            path.segments.back().copied(),
        ) {
            graph.unlink_segment_ids(left_id, right_id);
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
        loop {
            let Some(segment_id) = graph.segment_ids_in_order().into_iter().find(|segment_id| {
                !graph.segment_marked_for_erase(*segment_id).unwrap_or(true)
                    && !(graph.segment_left_check(*segment_id).unwrap_or(false)
                        && graph.segment_right_check(*segment_id).unwrap_or(false))
            }) else {
                break;
            };
            let copy_of_id = graph.segment_slots[segment_id.index].copy_of;
            let copy_key = copy_of_id
                .filter(|key| copies.contains_key(key))
                .or_else(|| copies.contains_key(&segment_id).then_some(segment_id));
            let mut segments = Vec::new();
            if let Some(copy_key) = copy_key {
                if !graph.segment_marked_for_erase(copy_key).unwrap_or(true) {
                    segments.push(copy_key);
                }
                if let Some((not_checked, _checked)) = copies.get(&copy_key) {
                    for copy_segment_id in not_checked {
                        if !graph
                            .segment_marked_for_erase(*copy_segment_id)
                            .unwrap_or(true)
                            && !segments.contains(copy_segment_id)
                        {
                            segments.push(*copy_segment_id);
                        }
                    }
                }
            } else {
                segments.push(segment_id);
            }
            for to_right in [false, true] {
                let mut accepted = BTreeSet::new();
                let mut not_supported = BTreeMap::<GfaPathKey, usize>::new();
                for segment_id in segments.iter().copied() {
                    if graph.segment_marked_for_erase(segment_id).unwrap_or(true) {
                        continue;
                    }
                    let terminal_check = {
                        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
                            continue;
                        };
                        if !segment.live || segment.generation != segment_id.generation {
                            continue;
                        }
                        if to_right {
                            segment
                                .segment
                                .forks
                                .last()
                                .is_none_or(|fork| fork & GFA_LEFT_BRANCH == 0)
                        } else {
                            segment
                                .segment
                                .forks
                                .first()
                                .is_none_or(|fork| fork & GFA_RIGHT_BRANCH == 0)
                        }
                    };
                    if to_right {
                        graph.set_segment_right_check(segment_id, terminal_check);
                    } else {
                        graph.set_segment_left_check(segment_id, terminal_check);
                    }

                    loop {
                        let check = if to_right {
                            graph.segment_right_check(segment_id).unwrap_or(true)
                        } else {
                            graph.segment_left_check(segment_id).unwrap_or(true)
                        };
                        if check {
                            break;
                        }
                        let start_pos = if to_right {
                            graph.set_segment_right_check(segment_id, true);
                            graph.segment_len_i32(segment_id).unwrap_or(0) - 1
                        } else {
                            graph.set_segment_left_check(segment_id, true);
                            0
                        };
                        let paths = graph.expand_ids(
                            segment_id,
                            start_pos,
                            if to_right { 0 } else { extend as i32 },
                            if to_right { extend as i32 } else { 0 },
                            maxp,
                            true,
                        );
                        let mut retry_not_intact = false;
                        for path in paths {
                            let path_len = path.length().max(0) as usize;
                            if path_len < self.kmer_len {
                                continue;
                            }
                            if !path.intact_path(graph) {
                                retry_not_intact = true;
                                continue;
                            }
                            let Some(key) = path.path_key(graph) else {
                                retry_not_intact = true;
                                continue;
                            };
                            if accepted.contains(&key) {
                                continue;
                            }
                            let max_extend = if let Some(len) = not_supported.get(&key).copied() {
                                Some(len)
                            } else {
                                let rslt = if use_pairs {
                                    self.length_supported_by_pairs_id(
                                        clipped_reads,
                                        graph,
                                        &path,
                                        to_right,
                                        not_aligned_len,
                                        not_aligned_count,
                                        aligned_count,
                                    )
                                } else {
                                    self.length_supported_by_reads_id(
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
                                    not_supported.insert(key, rslt.1);
                                    Some(rslt.1)
                                } else {
                                    accepted.insert(key);
                                    None
                                }
                            };
                            if let Some(max_extend) = max_extend {
                                let mut remove_path = path.clone();
                                let clip = path_len.saturating_sub(max_extend + 1);
                                if clip > 0 {
                                    if to_right {
                                        remove_path.clip_right(graph, clip as i32);
                                    } else {
                                        remove_path.clip_left(graph, clip as i32);
                                    }
                                }
                                graph.remove_id_path(&mut remove_path, to_right, copies);
                                if let Some(key) = remove_path.path_key(graph) {
                                    accepted.insert(key);
                                }
                            }
                        }
                        if retry_not_intact {
                            if to_right {
                                graph.set_segment_right_check(segment_id, false);
                            } else {
                                graph.set_segment_left_check(segment_id, false);
                            }
                        }
                    }
                }
            }
            if let Some(copy_key) = copy_key {
                if let Some((not_checked, checked)) = copies.get_mut(&copy_key) {
                    let processed = segments
                        .iter()
                        .copied()
                        .filter(|key| *key != copy_key)
                        .collect::<BTreeSet<_>>();
                    let mut newly_checked = Vec::new();
                    not_checked.retain(|segment_id| {
                        if processed.contains(segment_id) {
                            newly_checked.push(*segment_id);
                            false
                        } else {
                            true
                        }
                    });
                    for segment_id in newly_checked {
                        if !checked.contains(&segment_id) {
                            checked.push(segment_id);
                        }
                    }
                }
            }
            if graph.len() > 2 * (*last_gsize).max(1) {
                graph.reduce_graph(min_len, copies);
                *last_gsize = graph.len();
            }
            if graph.len() > cutoff_for_break * initial_gsize.max(1) {
                for segment_id in graph.segment_ids_in_order() {
                    graph.sync_segment_ref_payload_from_slot(segment_id);
                }
                return true;
            }
        }
        for segment_id in graph.segment_ids_in_order() {
            graph.sync_segment_ref_payload_from_slot(segment_id);
        }
        false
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
        for start in (0..=rlen - self.kmer_len).rev() {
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
    ) -> GraphCleanerIndexJobResult<N> {
        let mut result = GraphCleanerIndexJobResult::<N>::default();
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
    ) -> Vec<GraphCleanerPendingReadHit<N>> {
        let mut hits = Vec::new();
        let rlen = read.len();
        for start in (0..=rlen - self.kmer_len).rev() {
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
        hits: &mut Vec<GraphCleanerPendingReadHit<N>>,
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
        if !self.read_pos.contains_n(&kmer) {
            return;
        }
        hits.push(GraphCleanerPendingReadHit {
            kmer,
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
        let Some(read_pos) = self.read_pos.get_mut_n(&kmer) else {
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

    pub(crate) fn encode_read_index(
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
    pub(crate) fn index_to_read(&self, index: u64) -> Option<GraphCleanerDecodedReadIndex> {
        self.index_to_read_with_reads(index, &[])
    }

    /// Decode an upstream-style packed read hit and reconstruct read text from
    /// the same post-clip read holders that were used by `index_reads`.
    /// Selected-read blocks store coordinates only.
    pub(crate) fn index_to_read_with_reads(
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

    fn clip_packed_read(&self, read: &StringIterator<'_>) -> (Range<usize>, u8) {
        let read_len = read.read_len();
        if read_len < self.kmer_len {
            return (0..0, 0);
        }

        crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            let mut cursor = read.kmers_for_read(self.kmer_len);
            let kmers = (0..=read_len - self.kmer_len).map(move |_| {
                let kmer = cursor.get_n::<N>();
                cursor.advance();
                kmer
            });
            self.clip_kmer_span(read_len, kmers)
        })
    }

    #[cfg(test)]
    fn check_and_clip_read_lite(&self, read: &str) -> (String, u8) {
        if read.len() < self.kmer_len {
            return (String::new(), 0);
        }
        let (range, color) = crate::dispatch_kmer_precision!(self.kmer_len, |N| {
            let kmers = read
                .as_bytes()
                .windows(self.kmer_len)
                .rev()
                .map(KmerN::<N>::from_ascii_bytes);
            self.clip_kmer_span(read.len(), kmers)
        });
        (read[range].to_owned(), color)
    }

    /// Merge the base ranges covered by good k-mers, scanning from right to left
    /// in packed storage order. Equal-length spans keep the leftmost run.
    fn clip_kmer_span<const N: usize>(
        &self,
        read_len: usize,
        kmers: impl Iterator<Item = KmerN<N>> + Clone,
    ) -> (Range<usize>, u8) {
        let last = read_len - self.kmer_len;
        let mut best = 0..0;
        let mut current = 0..0;
        for (start, kmer) in (0..=last).rev().zip(kmers.clone()) {
            let revcomp = kmer.revcomp(self.kmer_len);
            if !self.graph_has_good_node_n(&kmer, &revcomp) {
                continue;
            }

            let end = start + self.kmer_len;
            if current.is_empty() || end < current.start {
                if current.len() >= best.len() {
                    best = current;
                }
                current = start..end;
            } else {
                current.start = start;
            }
        }
        if current.len() >= best.len() {
            best = current;
        }
        if best.is_empty() {
            return (0..0, 0);
        }

        let mut color = 0;
        // Color considers every k-mer in the retained span, including k-mers
        // inside it that did not contribute to choosing that span.
        for kmer in kmers
            .skip(read_len - best.end)
            .take(best.len() - self.kmer_len + 1)
        {
            let revcomp = kmer.revcomp(self.kmer_len);
            if let Some(kmer_color) = self.graph_colors.get_n(&kmer) {
                color |= *kmer_color;
            }
            if let Some(kmer_color) = self.graph_colors.get_n(&revcomp) {
                color |= *kmer_color;
            }
        }
        (best, color)
    }

    fn graph_has_good_node_n<const N: usize>(&self, kmer: &KmerN<N>, revcomp: &KmerN<N>) -> bool {
        if let Some(graph_kmers) = &self.graph_kmers {
            let canonical = if *revcomp < *kmer { *revcomp } else { *kmer };
            return graph_kmers.contains_n(&canonical);
        }
        let Some(graph) = self.graph else {
            let direct = GraphCleanerKmerKey::from_kmer_n(*kmer);
            let revcomp = GraphCleanerKmerKey::from_kmer_n(*revcomp);
            return self.graph_colors.contains_compact(&direct)
                || self.graph_colors.contains_compact(&revcomp);
        };
        let canonical = if *revcomp < *kmer { *revcomp } else { *kmer };
        graph.find_n(&canonical) != graph.size()
    }
}

fn graph_evidence_kmers_n<const N: usize>(graph: &GfaGraph) -> BTreeSet<KmerN<N>> {
    let mut kmers = BTreeSet::new();
    for segment_id in graph.segment_ids_in_order() {
        let Some(segment) = graph.segment_slots.get(segment_id.index) else {
            continue;
        };
        if !segment.live || segment.generation != segment_id.generation {
            continue;
        }
        for side_kmers in segment
            .segment
            .left_kmers
            .iter()
            .chain(segment.segment.right_kmers.iter())
        {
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

struct GraphCleanerMinstdRand0(u64);

impl GraphCleanerMinstdRand0 {
    fn new() -> Self {
        Self(1)
    }

    fn next(&mut self) -> u64 {
        const A: u64 = 16_807;
        const M: u64 = 2_147_483_647;
        self.0 = (A * self.0) % M;
        self.0
    }

    fn uniform(&mut self, upper_exclusive: u64) -> u64 {
        if upper_exclusive <= 1 {
            return 0;
        }
        self.next() % upper_exclusive
    }
}

fn sample_mate_pairs_for_insert_estimate(
    raw_reads: &[ReadPair],
    sample_size: usize,
    ncores: usize,
) -> Vec<ReadPair> {
    let total_pairs: usize = raw_reads.iter().map(|reads| reads[0].read_num() / 2).sum();
    if total_pairs == 0 {
        return Vec::new();
    }

    let selection: HashSet<usize> = if total_pairs > 2 * sample_size {
        let mut generator = GraphCleanerMinstdRand0::new();
        let mut selection = HashSet::with_capacity(sample_size);
        while selection.len() < sample_size {
            selection.insert(generator.uniform(total_pairs as u64) as usize);
        }
        selection
    } else {
        (0..total_pairs).collect()
    };

    let sub_sample = (sample_size / ncores.max(1)).max(1);
    let mut mate_pairs = Vec::new();
    let mut mp = 0usize;
    let mut num = 0usize;
    for reads in raw_reads {
        let mut iter = reads[0].string_iter();
        while !iter.at_end() {
            let is1 = iter.clone();
            iter.advance();
            if iter.at_end() {
                break;
            }
            let is2 = iter.clone();
            iter.advance();
            if selection.contains(&mp) {
                if num % sub_sample == 0 {
                    mate_pairs.push([ReadHolder::new(true), ReadHolder::new(false)]);
                }
                let pair = mate_pairs
                    .last_mut()
                    .expect("sample group exists for selected mate pair");
                pair[0].push_back_iter(&is1);
                pair[0].push_back_iter(&is2);
                num += 1;
            }
            mp += 1;
        }
    }
    mate_pairs
}

fn graph_cleaner_read_counts_id(
    graph: &GfaGraph,
    path: &GfaIdPath,
    to_right: bool,
) -> BTreeMap<usize, (usize, usize)> {
    let mut counts = BTreeMap::new();
    if path.segments.is_empty() {
        return counts;
    }
    if to_right {
        let first_id = path.segments[0];
        let Some(first) = graph.segment_slots.get(first_id.index) else {
            return counts;
        };
        if !first.live || first.generation != first_id.generation {
            return counts;
        }
        let mut len = first.seq_len.saturating_sub(path.left.max(0) as usize);
        counts.insert(len, (0, 0));
        for segment_id in path
            .segments
            .iter()
            .take(path.segments.len().saturating_sub(1))
            .skip(1)
        {
            let Some(segment) = graph.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !segment.live || segment.generation != segment_id.generation {
                continue;
            }
            len += segment.seq_len;
            if segment
                .segment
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
        for segment_id in path
            .segments
            .iter()
            .rev()
            .skip(1)
            .take(path.segments.len().saturating_sub(2))
        {
            let Some(segment) = graph.segment_slots.get(segment_id.index) else {
                continue;
            };
            if !segment.live || segment.generation != segment_id.generation {
                continue;
            }
            len += segment.seq_len;
            if segment
                .segment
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

fn graph_cleaner_read_support_seed_id(
    graph: &GfaGraph,
    path: &GfaIdPath,
    seq: &str,
    to_right: bool,
    kmer_len: usize,
    extra_len: usize,
) -> Option<(String, usize)> {
    if seq.len() < kmer_len || path.segments.is_empty() {
        return None;
    }
    if to_right {
        let first_id = path.segments[0];
        let first = graph
            .segment_slots
            .get(first_id.index)
            .filter(|slot| slot.live && slot.generation == first_id.generation)?;
        let shift = extra_len.min(first.segment.len().saturating_sub(1));
        let mut seed = String::new();
        for pos in
            first.segment.len().saturating_sub(shift + 1)..first.segment.len().saturating_sub(1)
        {
            seed.push(gfa_base_char(*first.segment.seq.get(pos)?));
        }
        seed.push_str(seq.get(0..kmer_len - shift)?);
        Some((seed, shift))
    } else {
        let last_id = path.segments.back().copied()?;
        let last = graph
            .segment_slots
            .get(last_id.index)
            .filter(|slot| slot.live && slot.generation == last_id.generation)?;
        let shift = extra_len.min(last.segment.len().saturating_sub(1));
        let mut seed = seq
            .get(seq.len().saturating_sub(kmer_len - shift)..)?
            .to_string();
        for pos in 1..shift + 1 {
            seed.push(gfa_base_char(*last.segment.seq.get(pos)?));
        }
        Some((reverse_complement_string(&seed), shift))
    }
}

fn graph_cleaner_pair_starting_kmers_id_n<const N: usize>(
    graph: &GfaGraph,
    path: &GfaIdPath,
    seq: &str,
    to_right: bool,
    kmer_len: usize,
    extra_len: usize,
) -> Vec<(usize, GraphCleanerKmerKey, bool)> {
    if seq.len() < kmer_len || path.segments.is_empty() {
        return Vec::new();
    }

    let mut starting = Vec::new();
    if to_right {
        let Some(first_id) = path.segments.front().copied() else {
            return Vec::new();
        };
        let Some(first) = graph.segment_slots.get(first_id.index) else {
            return Vec::new();
        };
        if !first.live || first.generation != first_id.generation {
            return Vec::new();
        }
        let first_len = first.seq_len;
        let ex_shift = extra_len.min(first_len.saturating_sub(1));
        let Some(rend) = seq.get(1..kmer_len.saturating_sub(ex_shift)) else {
            return Vec::new();
        };
        for extra_path in graph.expand_ids(
            first_id,
            first_len as i32 - 1,
            kmer_len.saturating_sub(2) as i32,
            0,
            usize::MAX,
            false,
        ) {
            let Some(extra_seq) = graph.id_path_sequence(&extra_path) else {
                continue;
            };
            let start_path = extra_seq + rend;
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
        let Some(last_id) = path.segments.back().copied() else {
            return Vec::new();
        };
        let Some(last) = graph.segment_slots.get(last_id.index) else {
            return Vec::new();
        };
        if !last.live || last.generation != last_id.generation {
            return Vec::new();
        }
        let ex_shift = extra_len.min(last.seq_len.saturating_sub(1));
        let rend_start = seq.len() - kmer_len + ex_shift;
        // The extra graph path already includes the last base of this path.
        let Some(rend_seq) = seq.get(rend_start..seq.len() - 1) else {
            return Vec::new();
        };
        let rend = reverse_complement_string(rend_seq);
        for extra_path in graph.expand_ids(
            last_id,
            0,
            0,
            kmer_len.saturating_sub(2) as i32,
            usize::MAX,
            false,
        ) {
            let Some(extra_seq) = graph.id_path_sequence(&extra_path) else {
                continue;
            };
            let mut start_path = reverse_complement_string(&extra_seq);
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

    starting.sort_by(|left, right| {
        left.0.cmp(&right.0).then_with(|| {
            left.1
                .active_words()
                .iter()
                .rev()
                .cmp(right.1.active_words().iter().rev())
        })
    });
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

fn graph_cleaner_oriented_clipped_sequence(
    sequence: &str,
    left_clip: usize,
    right_clip: usize,
    reversed: bool,
) -> Option<String> {
    let right_bound = sequence.len().checked_sub(right_clip)?;
    if left_clip > right_bound {
        return None;
    }
    let clipped = &sequence[left_clip..right_bound];
    Some(if reversed {
        reverse_complement_string(clipped)
    } else {
        clipped.to_string()
    })
}

fn cpp_partial_sort_by<T, F>(items: &mut [T], sorted_count: usize, mut compare: F)
where
    F: FnMut(&T, &T) -> Ordering,
{
    if sorted_count == 0 || items.len() <= 1 {
        return;
    }
    if sorted_count >= items.len() {
        items.sort_unstable_by(compare);
        return;
    }
    items.select_nth_unstable_by(sorted_count, &mut compare);
    items[..sorted_count].sort_unstable_by(compare);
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

    fn refresh_graph_segment_refs(graph: &GfaGraph) {
        graph.sync_segment_ref_links_from_ids_many(graph.segment_ids_in_order());
    }

    fn graph_cleaner_support_graph_id() -> (GfaGraph, GfaIdPath) {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut left = GfaSegment::new("ACG".chars().collect());
        left.right_kmers[2].push(GfaKmerEvidence::from("ACG"));
        let mut middle = GfaSegment::new("TAC".chars().collect());
        middle.forks[2] = GFA_RIGHT_FORK;
        middle.right_kmers[2].push(GfaKmerEvidence::from("TAC"));
        let mut right = GfaSegment::new("GTA".chars().collect());
        right.right_kmers[2].push(GfaKmerEvidence::from("GTA"));
        let left = graph.push_segment_back_id(left);
        let middle = graph.push_segment_back_id(middle);
        let right = graph.push_segment_back_id(right);
        graph.link_segment_ids(left, middle);
        graph.link_segment_ids(middle, right);
        let path = GfaIdPath {
            segments: VecDeque::from([left, middle, right]),
            left: 0,
            right: 2,
            current_pos: 0,
            current_seg: 0,
            len: 9,
        };
        (graph, path)
    }

    fn graph_cleaner_long_pair_graph_id() -> (GfaGraph, GfaIdPath) {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut left = GfaSegment::new("ACG".chars().collect());
        left.right_kmers[2].push(GfaKmerEvidence::from("ACG"));
        let mut middle = GfaSegment::new("TACGTACGTACGTACGTACGTACGTAC".chars().collect());
        let middle_last = middle.len() - 1;
        middle.right_kmers[1].push(GfaKmerEvidence::from("GTA"));
        middle.forks[middle_last] = GFA_RIGHT_FORK;
        middle.right_kmers[middle_last].push(GfaKmerEvidence::from("TAC"));
        let mut right = GfaSegment::new("GTACGTACGTACGTACGTACGTAC".chars().collect());
        let right_last = right.len() - 1;
        right.right_kmers[right_last].push(GfaKmerEvidence::from("TAC"));
        let len = (left.len() + middle.len() + right.len()) as i32;
        let left = graph.push_segment_back_id(left);
        let middle = graph.push_segment_back_id(middle);
        let right = graph.push_segment_back_id(right);
        graph.link_segment_ids(left, middle);
        graph.link_segment_ids(middle, right);
        // A rightward filtering expansion starts at the last base of the anchor.
        let path = graph
            .expand_ids(left, 2, 0, len - 3, usize::MAX, false)
            .pop()
            .unwrap();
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
        let start = graph.push_segment_back(start);
        let same_pair_branch = graph.push_segment_back(same_pair_branch);
        let ordinary_branch = graph.push_segment_back(ordinary_branch);
        graph.link_segment_refs(&start, &same_pair_branch);
        graph.link_segment_refs(&start, &ordinary_branch);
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
        let same_pair_branch = graph.push_segment_back(same_pair_branch);
        let ordinary_branch = graph.push_segment_back(ordinary_branch);
        let end = graph.push_segment_back(end);
        graph.link_segment_refs(&same_pair_branch, &end);
        graph.link_segment_refs(&ordinary_branch, &end);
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
    fn test_graph_cleaner_packed_clip_keeps_leftmost_equal_span() {
        let mut graphs = vec![graph_with_right_kmers(
            "target1",
            "AAACCC",
            &[("AAA", 2), ("CCC", 3)],
        )];
        let mut reads = Vec::<ReadPair>::new();
        let cleaner = GraphCleaner::new(&mut graphs, &mut reads, 3, 0.0, false, true, 1);
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(&"A".repeat(29));
        holder.push_back_str("AAAATATATACCCC");

        assert_eq!(
            cleaner.clip_packed_read(&holder.string_iter_at(1)),
            (0..4, 1)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_accepts_crossing_read() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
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
            cleaner.length_supported_by_reads_id(&reads, &graph, &path, true, 0, 1, 1),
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
        let left_segment = graph.push_segment_back_id(left_segment);
        let middle_segment = graph.push_segment_back_id(middle_segment);
        let right_segment = graph.push_segment_back_id(right_segment);
        graph.link_segment_ids(left_segment, middle_segment);
        graph.link_segment_ids(middle_segment, right_segment);
        let path = GfaIdPath {
            segments: VecDeque::from([left_segment, middle_segment, right_segment]),
            left: 0,
            right: 32,
            current_pos: 0,
            current_seg: 0,
            len: 99,
        };
        let read = graph.id_path_sequence(&path).expect("path sequence");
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
            cleaner.length_supported_by_reads_id(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::Supported, 99)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_detects_not_aligned_tail() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
        let right_id = path.segments[2];
        graph.segment_slots[right_id.index].segment.right_kmers[2]
            .push(GfaKmerEvidence::from("CCC"));
        graph.segment_slots[right_id.index].refresh_payload_cache();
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
            cleaner.length_supported_by_reads_id(&reads, &graph, &path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 3)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_reads_reports_low_coverage() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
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
            cleaner.length_supported_by_reads_id(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::LowCoverage, 3)
        );
    }

    #[test]
    fn test_graph_cleaner_length_supported_by_pairs_uses_mate_to_cross_later_fork() {
        let (mut graph, path) = graph_cleaner_long_pair_graph_id();
        let path_seq = graph.id_path_sequence(&path).expect("path sequence");
        let mate_start = 26;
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
            cleaner.length_supported_by_reads_id(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::LowCoverage, 28)
        );
        assert_eq!(
            cleaner.length_supported_by_pairs_id(&reads, &graph, &path, true, 0, 1, 1),
            (GraphCleanerReadSupport::Supported, path.length() as usize)
        );
    }

    #[test]
    fn test_graph_cleaner_pair_starting_kmers_marks_shifted_seeds_terminal_only() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
        let prefix = graph.push_segment_back_id(GfaSegment::new("GA".chars().collect()));
        let anchor = path.segments[0];
        graph.link_segment_ids(prefix, anchor);
        let path = graph
            .expand_ids(anchor, 2, 0, 6, usize::MAX, false)
            .pop()
            .unwrap();
        let path_seq = graph.id_path_sequence(&path).expect("path sequence");

        let starting =
            graph_cleaner_pair_starting_kmers_id_n::<1>(&graph, &path, &path_seq, true, 5, 1)
                .into_iter()
                .map(|(shift, key, terminal_only)| {
                    let kmer = KmerN::<1>::from_words(key.active_words());
                    (shift, kmer.to_kmer_string(5), terminal_only)
                })
                .collect::<Vec<_>>();

        assert_eq!(
            starting,
            [
                (1, "CGTAC".to_string(), false),
                (2, "ACGTA".to_string(), true),
                (3, "AACGT".to_string(), true),
            ]
        );
    }

    #[test]
    fn test_graph_cleaner_left_pair_seeds_include_the_path_end_once() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 5);
        let left = graph.push_segment_back_id(GfaSegment::new("ACGTTGC".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("AACGT".chars().collect()));
        graph.link_segment_ids(left, right);
        let path = graph
            .expand_ids(right, 0, 7, 0, usize::MAX, false)
            .pop()
            .unwrap();
        let seq = graph.id_path_sequence(&path).expect("path sequence");
        let observed: Vec<_> =
            graph_cleaner_pair_starting_kmers_id_n::<1>(&graph, &path, &seq, false, 5, 1)
                .into_iter()
                .map(|(shift, key, terminal)| {
                    (
                        shift,
                        KmerN::<1>::from_words(key.active_words()).to_kmer_string(5),
                        terminal,
                    )
                })
                .collect();
        assert_eq!(
            observed,
            [
                (1, "TTGCA".to_string(), false),
                (2, "GTTGC".to_string(), true),
                (3, "CGTTG".to_string(), true),
            ]
        );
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
        let (mut graph, path) = graph_cleaner_long_pair_graph_id();
        let right_id = path.segments[2];
        let right_last = graph.segment_slots[right_id.index].segment.len() - 1;
        graph.segment_slots[right_id.index].segment.right_kmers[right_last]
            .push(GfaKmerEvidence::from("CCC"));
        graph.segment_slots[right_id.index].refresh_payload_cache();
        let mut paired = ReadHolder::new(true);
        let path_seq = graph.id_path_sequence(&path).expect("path sequence");
        paired.push_back_str(&format!("{}{}", &path_seq[..28], "C".repeat(22)));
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
            cleaner.length_supported_by_pairs_id(&reads, &graph, &path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 28)
        );
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_prunes_unsupported_tail() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
        let left_id = path.segments[0];
        let right_id = path.segments[2];
        graph.segment_slots[left_id.index].segment.forks[2] = GFA_LEFT_BRANCH;
        graph.segment_slots[left_id.index].refresh_payload_cache();
        graph.segment_slots[right_id.index].segment.right_kmers[2]
            .push(GfaKmerEvidence::from("CCC"));
        graph.segment_slots[right_id.index].refresh_payload_cache();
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
        let paths = graph.expand_ids(path.segments[0], 2, 0, 9, 20, true);
        assert_eq!(
            paths
                .iter()
                .filter_map(|path| graph.id_path_sequence(path))
                .collect::<Vec<_>>(),
            vec!["GTACGTA".to_string()]
        );
        let unsupported_path = paths
            .iter()
            .find(|path| graph.id_path_sequence(path).as_deref() == Some("GTACGTA"))
            .expect("expected rightward support path");
        assert_eq!(
            cleaner.length_supported_by_reads_id(&reads, &graph, unsupported_path, true, 1, 1, 1),
            (GraphCleanerReadSupport::NotSupported, 4)
        );

        let initial_gsize = graph.len();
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
        assert!(!path.intact_path(&graph));
        assert!(graph.check_segment_arena());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_keys_not_supported_paths_by_segment_id() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
        let left_id = path.segments[0];
        let mid_id = path.segments[1];
        let right_id = path.segments[2];
        graph.segment_slots[left_id.index].segment.forks[2] = GFA_LEFT_BRANCH;
        graph.segment_slots[left_id.index].refresh_payload_cache();
        graph.segment_slots[right_id.index].segment.right_kmers[2]
            .push(GfaKmerEvidence::from("CCC"));
        graph.segment_slots[right_id.index].refresh_payload_cache();
        let mut dup_mid_segment = graph.segment_slots[mid_id.index].segment.clone();
        dup_mid_segment.left_connections.clear();
        dup_mid_segment.right_connections.clear();
        let mut dup_right_segment = graph.segment_slots[right_id.index].segment.clone();
        dup_right_segment.left_connections.clear();
        dup_right_segment.right_connections.clear();
        let dup_mid = graph.push_segment_back_id(dup_mid_segment);
        let dup_right = graph.push_segment_back_id(dup_right_segment);
        graph.link_segment_ids(path.segments[0], dup_mid);
        graph.link_segment_ids(dup_mid, dup_right);

        let paths = graph.expand_ids(path.segments[0], 2, 0, 9, 20, true);
        assert_eq!(
            paths
                .iter()
                .filter_map(|path| graph.id_path_sequence(path))
                .collect::<Vec<_>>(),
            vec!["GTACGTA".to_string(), "GTACGTA".to_string()]
        );
        assert_ne!(paths[0].path_key(&graph), paths[1].path_key(&graph));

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
        let initial_gsize = graph.len();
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
        assert!(!path.intact_path(&graph));
        assert!(!GfaIdPath {
            segments: VecDeque::from([path.segments[0], dup_mid, dup_right]),
            left: 0,
            right: 2,
            current_pos: 0,
            current_seg: 0,
            len: 9,
        }
        .intact_path(&graph));
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_keeps_supported_tail() {
        let (mut graph, path) = graph_cleaner_support_graph_id();
        let left_id = path.segments[0];
        let middle_id = path.segments[1];
        let right_id = path.segments[2];
        graph.segment_slots[left_id.index].segment.forks[2] = GFA_LEFT_BRANCH;
        graph.segment_slots[left_id.index].refresh_payload_cache();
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

        let initial_gsize = graph.len();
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
        assert!(!graph.segment_marked_for_erase(middle_id).unwrap());
        assert!(graph
            .right_connection_ids(middle_id)
            .unwrap()
            .iter()
            .any(|connection| *connection == right_id));
        assert!(graph
            .left_connection_ids(right_id)
            .unwrap()
            .iter()
            .any(|connection| *connection == middle_id));
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_promotes_unchecked_copies() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let original_id = graph.push_segment_back_id(GfaSegment::new("ACG".chars().collect()));
        let copy_id = graph.push_segment_back_id(GfaSegment::new("ACG".chars().collect()));
        graph.segment_slots[copy_id.index].copy_of = Some(original_id);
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
        let copy_key = original_id;
        let mut copies = GfaCopyInfo::from([(copy_key, (vec![copy_id], Vec::new()))]);

        let initial_gsize = graph.len();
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
        let (not_checked, checked) = copies.get(&copy_key).expect("copy group remains");
        assert!(not_checked.is_empty());
        assert_eq!(checked.len(), 1);
        assert_eq!(checked[0], copy_id);
        assert!(graph.segment_left_check(original_id).unwrap());
        assert!(graph.segment_right_check(original_id).unwrap());
        assert!(graph.segment_left_check(copy_id).unwrap());
        assert!(graph.segment_right_check(copy_id).unwrap());
    }

    #[test]
    fn test_graph_cleaner_align_reads_support_pass_reduces_when_graph_doubles() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut segments = Vec::new();
        for base in ["A", "C", "G", "T"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.segment_slots[segments[2].index]
            .segment
            .marked_for_erase = true;
        graph.segment_slots[segments[2].index].refresh_payload_cache();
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
        let initial_gsize = graph.len();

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
        assert_eq!(last_gsize, 3);
        assert_eq!(
            graph
                .segment_ids_in_order()
                .iter()
                .filter_map(|id| graph.segment_sequence_string(*id))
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
        assert_eq!(
            filtered[0]
                .segments
                .front()
                .expect("filtered segment")
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "ACGT"
        );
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

        let segments = graph.segment_ids_in_order();
        cleaner.align_reads_same_pair_bubble_pass(&mut graph, 20);

        assert!(!graph
            .right_connection_ids(segments[0])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[1]));
        assert!(!graph
            .left_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
        assert!(graph
            .right_connection_ids(segments[0])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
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

        let segments = graph.segment_ids_in_order();
        cleaner.align_reads_same_pair_bubble_pass(&mut graph, 20);

        assert!(!graph
            .right_connection_ids(segments[0])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(!graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
        assert!(graph
            .right_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[1]));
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
            for segment in &graph.segments {
                let segment = segment.lock().expect("GFA segment mutex poisoned");
                if segment.sequence_string() == "AA" {
                    assert!(!segment
                        .right_connections
                        .iter()
                        .filter_map(Weak::upgrade)
                        .any(|right| {
                            right
                                .lock()
                                .expect("GFA segment mutex poisoned")
                                .sequence_string()
                                == "CG"
                        }));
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
        fn new<S: Into<String>>(
            kmer_len: usize,
            counts: impl IntoIterator<Item = (S, i32)>,
        ) -> Self {
            Self {
                kmer_len,
                counts: counts
                    .into_iter()
                    .map(|(sequence, count)| (sequence.into(), count))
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
        left.left_connections.push_back(Weak::new());
        left.kmer_count = 10;
        right.right_connections.push_back(Weak::new());
        right.right_connections.push_back(Weak::new());
        right.kmer_count = 1;

        assert_eq!(left, right);

        right.seq = "ACT".bytes().collect();
        assert!(left < right);
    }

    #[test]
    fn test_gfa_segment_connection_helpers() {
        let mut segment = GfaSegment::new("A".chars().collect());
        assert_eq!(segment.left_connections_num(), 0);
        assert!(!segment.left_single());
        assert!(!segment.left_fork());
        segment.left_connections.push_back(Weak::new());
        assert!(segment.left_single());
        segment.left_connections.push_back(Weak::new());
        assert!(segment.left_fork());
        assert_eq!(segment.left_connections_num(), 2);

        segment.right_connections.push_back(Weak::new());
        segment.right_connections.push_back(Weak::new());
        assert!(segment.right_fork());
        assert!(!segment.right_single());
        assert_eq!(segment.right_connections_num(), 2);
    }

    #[test]
    fn test_gfa_segment_ids_track_graph_order_and_removal() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let prefix = graph.push_segment_front(GfaSegment::new("G".chars().collect()));

        let prefix_id = graph.gfa_segment_id(&prefix).unwrap();
        let left_id = graph.gfa_segment_id(&left).unwrap();
        let right_id = graph.gfa_segment_id(&right).unwrap();

        assert_eq!(
            prefix.lock().expect("GFA segment mutex poisoned").graph_id,
            Some(prefix_id)
        );
        assert_eq!(
            left.lock().expect("GFA segment mutex poisoned").graph_id,
            Some(left_id)
        );
        assert_eq!(
            right.lock().expect("GFA segment mutex poisoned").graph_id,
            Some(right_id)
        );
        assert_eq!(graph.segment_head, Some(prefix_id));
        assert_eq!(graph.segment_tail, Some(right_id));
        assert_eq!(graph.segment_slots[prefix_id.index].next, Some(left_id));
        assert_eq!(graph.segment_slots[left_id.index].prev, Some(prefix_id));
        assert_eq!(graph.segment_slots[left_id.index].next, Some(right_id));
        assert_eq!(graph.segment_slots[right_id.index].prev, Some(left_id));
        assert!(Arc::ptr_eq(
            &graph.gfa_segment_by_id(left_id).unwrap(),
            &left
        ));

        assert!(graph.remove_segment_id(left_id));
        assert!(graph.gfa_segment_id(&left).is_none());
        assert!(graph.gfa_segment_by_id(left_id).is_none());
        assert_eq!(
            left.lock().expect("GFA segment mutex poisoned").graph_id,
            None
        );
        assert_eq!(graph.segment_slots[prefix_id.index].next, Some(right_id));
        assert_eq!(graph.segment_slots[right_id.index].prev, Some(prefix_id));

        let replacement = graph.push_segment_back(GfaSegment::new("T".chars().collect()));
        let replacement_id = graph.gfa_segment_id(&replacement).unwrap();
        assert_eq!(replacement_id.index, left_id.index);
        assert_ne!(replacement_id.generation, left_id.generation);
        assert!(Arc::ptr_eq(
            &graph.gfa_segment_by_id(replacement_id).unwrap(),
            &replacement
        ));
        assert_eq!(
            replacement
                .lock()
                .expect("GFA segment mutex poisoned")
                .graph_id,
            Some(replacement_id)
        );
    }

    #[test]
    fn test_gfa_id_native_reads_do_not_project_segment_refs() {
        let mut graph = GfaGraph::new();
        let left_id = graph.push_segment_back_id(GfaSegment::new("ACG".chars().collect()));
        let right_id = graph.push_segment_back_id(GfaSegment::new("TTA".chars().collect()));
        assert!(graph.link_segment_ids(left_id, right_id));
        let left_projection = graph.segment_slots[left_id.index]
            .compat_segment_ref
            .get()
            .map(Arc::strong_count);
        let right_projection = graph.segment_slots[right_id.index]
            .compat_segment_ref
            .get()
            .map(Arc::strong_count);

        assert_eq!(graph.segment_ids_in_order(), vec![left_id, right_id]);
        assert_eq!(
            graph.segment_sequence_string(left_id).as_deref(),
            Some("ACG")
        );
        assert_eq!(graph.segment_len_i32(right_id), Some(3));
        assert_eq!(
            graph
                .right_connection_ids(left_id)
                .map(|connections| connections.iter().copied().collect::<Vec<_>>()),
            Some(vec![right_id])
        );
        assert_eq!(
            graph
                .left_connection_ids(right_id)
                .map(|connections| connections.iter().copied().collect::<Vec<_>>()),
            Some(vec![left_id])
        );
        let path = graph.expand_to_max_ids(left_id).expect("id path");
        assert_eq!(path.segments, VecDeque::from([left_id, right_id]));
        assert_eq!(path.length(), 6);
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("ACGTTA"));
        assert_eq!(path.current_position(), Some((left_id, 0)));
        assert!(path.intact_path(&graph));
        let mut walked = path.clone();
        assert_eq!(walked.step_right(&graph), Some((left_id, 1)));
        assert_eq!(walked.step_left(&graph), Some((left_id, 0)));
        let mut clipped = path.clone();
        clipped.clip_right(&graph, 2);
        assert_eq!(graph.id_path_sequence(&clipped).as_deref(), Some("ACGT"));
        clipped.clip_left(&graph, 1);
        assert_eq!(graph.id_path_sequence(&clipped).as_deref(), Some("CGT"));
        assert_eq!(
            graph.segment_slots[left_id.index]
                .compat_segment_ref
                .get()
                .map(Arc::strong_count),
            left_projection
        );
        assert_eq!(
            graph.segment_slots[right_id.index]
                .compat_segment_ref
                .get()
                .map(Arc::strong_count),
            right_projection
        );
    }

    #[test]
    fn test_gfa_remove_segment_id_removes_registered_segment_and_rejects_stale_id() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);
        let middle_id = graph.gfa_segment_id(&middle).unwrap();

        assert!(graph.remove_segment_id(middle_id));
        assert!(!graph.remove_segment_id(middle_id));
        assert!(graph.gfa_segment_by_id(middle_id).is_none());
        assert_eq!(graph.segment_ids_in_order().len(), 2);
        assert!(graph.check_segment_arena());
        assert!(graph.check_connections());
        refresh_graph_segment_refs(&graph);
        for slot in graph.segment_slots.iter().filter(|slot| slot.live) {
            assert!(!slot.left_connections.iter().any(|id| *id == middle_id));
            assert!(!slot.right_connections.iter().any(|id| *id == middle_id));
        }
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
    }

    #[test]
    fn test_gfa_clone_rebuilds_segment_ids_for_copied_segments() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        assert!(graph.link_segment_refs(&first, &second));

        let cloned = graph.clone();
        let cloned_segments: Vec<_> = cloned.segments.iter().cloned().collect();
        assert_eq!(cloned_segments.len(), 2);
        let first_id = cloned.gfa_segment_id(&cloned_segments[0]).unwrap();
        let second_id = cloned.gfa_segment_id(&cloned_segments[1]).unwrap();

        assert_eq!(cloned.segment_head, Some(first_id));
        assert_eq!(cloned.segment_tail, Some(second_id));
        assert_eq!(cloned.segment_slots[first_id.index].next, Some(second_id));
        assert_eq!(cloned.segment_slots[second_id.index].prev, Some(first_id));
        assert_eq!(
            cloned.segment_slots[first_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![second_id]
        );
        assert_eq!(
            cloned.segment_slots[second_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![first_id]
        );
        assert!(Arc::ptr_eq(
            &cloned.gfa_segment_by_id(first_id).unwrap(),
            &cloned_segments[0]
        ));
        assert!(cloned.check_segment_id_links());
    }

    #[test]
    fn test_gfa_segment_id_link_wrappers_preserve_reciprocal_links() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let left_id = graph.gfa_segment_id(&left).unwrap();
        let right_id = graph.gfa_segment_id(&right).unwrap();

        assert!(graph.link_segment_ids(left_id, right_id));
        assert_eq!(
            graph.segment_slots[left_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![right_id]
        );
        assert_eq!(
            graph.segment_slots[right_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![left_id]
        );
        let left = graph.gfa_segment_by_id(left_id).unwrap();
        let right = graph.gfa_segment_by_id(right_id).unwrap();
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &right)));
        assert!(right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &left)));

        assert!(graph.remove_segment_id(left_id));
        assert!(!graph.unlink_segment_ids(left_id, right_id));
        let right = graph.gfa_segment_by_id(right_id).unwrap();
        assert!(right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
    }

    #[test]
    fn test_gfa_segment_id_remove_links_detaches_reciprocal_edges() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        let middle_id = graph.gfa_segment_id(&middle).unwrap();
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);

        assert!(graph.remove_links_to_segment_id(middle_id));
        assert!(graph.check_segment_arena());
        assert!(graph.check_segment_id_links());
        refresh_graph_segment_refs(&graph);
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
        assert!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .left_connections
                .len()
                == 1
        );
        assert!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .right_connections
                .len()
                == 1
        );
        let left_id = graph.gfa_segment_id(&left).unwrap();
        let right_id = graph.gfa_segment_id(&right).unwrap();
        assert!(graph.segment_slots[left_id.index]
            .right_connections
            .is_empty());
        assert!(graph.segment_slots[right_id.index]
            .left_connections
            .is_empty());
        assert_eq!(
            graph.segment_slots[middle_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![left_id]
        );
        assert_eq!(
            graph.segment_slots[middle_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![right_id]
        );
    }

    #[test]
    fn test_gfa_segment_id_transfer_right_links_moves_reciprocal_edges() {
        let mut graph = GfaGraph::new();
        let from = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let to = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        graph.link_segment_refs(&from, &right);
        let from_id = graph.gfa_segment_id(&from).unwrap();
        let to_id = graph.gfa_segment_id(&to).unwrap();

        assert!(graph.transfer_right_links_ids(from_id, to_id));
        assert!(graph.check_connections());
        let right_id = graph.gfa_segment_id(&right).unwrap();
        assert!(graph.segment_slots[from_id.index]
            .right_connections
            .is_empty());
        assert_eq!(
            graph.segment_slots[to_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![right_id]
        );
        assert_eq!(
            graph.segment_slots[right_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![to_id]
        );
        let from = graph.gfa_segment_by_id(from_id).unwrap();
        let to = graph.gfa_segment_by_id(to_id).unwrap();
        let right = graph.gfa_segment_by_id(right_id).unwrap();
        assert!(from
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(to
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &right)));
        assert!(right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &to)));
    }

    #[test]
    fn test_gfa_segment_id_transfer_left_links_moves_reciprocal_edges() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let from = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let to = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        graph.link_segment_refs(&left, &from);
        let from_id = graph.gfa_segment_id(&from).unwrap();
        let to_id = graph.gfa_segment_id(&to).unwrap();

        assert!(graph.transfer_left_links_ids(from_id, to_id));
        assert!(graph.check_connections());
        let left_id = graph.gfa_segment_id(&left).unwrap();
        assert!(graph.segment_slots[from_id.index]
            .left_connections
            .is_empty());
        assert_eq!(
            graph.segment_slots[to_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![left_id]
        );
        assert_eq!(
            graph.segment_slots[left_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![to_id]
        );
        let left = graph.gfa_segment_by_id(left_id).unwrap();
        let from = graph.gfa_segment_by_id(from_id).unwrap();
        let to = graph.gfa_segment_by_id(to_id).unwrap();
        assert!(from
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
        assert!(to
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &left)));
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|connection| Arc::ptr_eq(&connection, &to)));
    }

    #[test]
    fn test_gfa_rebuild_segment_arena_preserves_survivor_ids_only() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let third = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        let third_id = graph.gfa_segment_id(&third).unwrap();

        graph.segments = [Arc::clone(&third), Arc::clone(&first)]
            .into_iter()
            .collect();
        graph.rebuild_segment_arena();

        assert_eq!(graph.gfa_segment_id(&first), Some(first_id));
        assert_eq!(graph.gfa_segment_id(&third), Some(third_id));
        assert!(graph.gfa_segment_by_id(second_id).is_none());
        assert_eq!(
            first.lock().expect("GFA segment mutex poisoned").graph_id,
            Some(first_id)
        );
        assert_eq!(
            third.lock().expect("GFA segment mutex poisoned").graph_id,
            Some(third_id)
        );
        assert_eq!(
            second.lock().expect("GFA segment mutex poisoned").graph_id,
            None
        );
        assert_eq!(graph.segment_head, Some(third_id));
        assert_eq!(graph.segment_tail, Some(first_id));
        assert_eq!(graph.segment_slots[third_id.index].next, Some(first_id));
        assert_eq!(graph.segment_slots[first_id.index].prev, Some(third_id));
    }

    #[test]
    fn test_gfa_segment_arena_invariant_catches_direct_list_mutation() {
        let mut graph = GfaGraph::new();
        graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        assert!(graph.check_segment_arena());

        graph
            .segments
            .push_back(Arc::new(Mutex::new(GfaSegment::new("C".chars().collect()))));
        assert!(!graph.check_segment_arena());

        graph.rebuild_segment_arena();
        assert!(graph.check_segment_arena());
    }

    #[test]
    fn test_gfa_split_groups_rebuilds_moved_graph_segment_ids() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let first = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        first.lock().expect("GFA segment mutex poisoned").group = 1;
        second.lock().expect("GFA segment mutex poisoned").group = 2;
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(first_id);
        graph.sync_segment_slot_payload_cache_from_ref(second_id);

        let groups = graph.split_groups_into();
        assert_eq!(groups.len(), 2);
        for group in groups {
            let segment = group.segments.front().unwrap();
            let id = group.gfa_segment_id(segment).unwrap();
            assert!(Arc::ptr_eq(&group.gfa_segment_by_id(id).unwrap(), segment));
            assert_eq!(group.segment_head, Some(id));
            assert_eq!(group.segment_tail, Some(id));
        }
    }

    #[test]
    fn test_gfa_kmer_evidence_precision_two_roundtrips_inline_words() {
        let kmer_len = 33;
        let first = format!("{}C", "A".repeat(kmer_len - 1));
        let second = format!("{}G", "A".repeat(kmer_len - 1));
        let evidence = GfaKmerEvidence::from(first.clone());

        assert!(
            std::mem::size_of::<GfaKmerEvidence>() < std::mem::size_of::<([u64; 16], usize)>(),
            "GFA evidence storage should not carry max-width k-mer words in every entry"
        );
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
        segment.left_connections.push_back(Weak::new());
        segment.left_connections.push_back(Weak::new());
        segment.right_connections.push_back(Weak::new());
        segment.left_kmer_count = 4;
        segment.right_kmer_count = 5;
        segment.left_len = 6;
        segment.right_len = 7;
        segment.left_check = true;
        segment.right_check = false;

        segment.reverse_complement(3);

        assert_eq!(segment.sequence_string(), "ACTT");
        assert_eq!(segment.left_connections.len(), 1);
        assert_eq!(segment.right_connections.len(), 2);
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
        segment.left_kmers = GfaKmerRows::from_evidence_rows(vec![
            vec![GfaKmerEvidence::from("AAA")],
            vec![GfaKmerEvidence::from("CCC")],
            vec![],
        ]);
        segment.right_kmers = GfaKmerRows::from_evidence_rows(vec![
            vec![],
            vec![GfaKmerEvidence::from("CGG")],
            vec![GfaKmerEvidence::from("GGG")],
        ]);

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
        let first = graph.push_segment_back_id(GfaSegment::new("AAC".chars().collect()));
        let middle = graph.push_segment_back_id(GfaSegment::new("GT".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("TTA".chars().collect()));
        let mut path = GfaIdPath {
            segments: VecDeque::from([first, middle, right]),
            left: 1,
            right: 1,
            current_pos: 1,
            current_seg: 0,
            len: 6,
        };

        assert_eq!(path.current_position(), Some((first, 1)));
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("ACGTTT"));
        assert_eq!(path.length(), 6);
        assert_eq!(
            (path.segments.front().copied(), path.left),
            (Some(first), 1)
        );
        assert_eq!(
            (path.segments.back().copied(), path.right),
            (Some(right), 1)
        );

        assert_eq!(path.step_right(&graph), Some((first, 2)));
        assert_eq!(path.step_right(&graph), Some((middle, 0)));
        path.current_seg = path.segments.len() - 1;
        path.current_pos = path.right;
        assert_eq!(path.current_position(), Some((right, 1)));
        assert_eq!(path.step_right(&graph), None);
        path.current_seg = 0;
        path.current_pos = path.left;
        assert_eq!(path.current_position(), Some((first, 1)));
        assert_eq!(path.step_left(&graph), None);
    }

    #[test]
    fn test_gfa_id_path_clip_right_and_left_update_current_position() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back_id(GfaSegment::new("AAC".chars().collect()));
        let middle = graph.push_segment_back_id(GfaSegment::new("GT".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("TTA".chars().collect()));
        let mut path = GfaIdPath {
            segments: VecDeque::from([first, middle, right]),
            left: 1,
            right: 2,
            current_pos: 2,
            current_seg: 2,
            len: 7,
        };

        path.clip_right(&graph, 4);
        assert_eq!(path.segments.len(), 2);
        assert_eq!(path.segments[0], first);
        assert_eq!(path.segments[1], middle);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 3);
        assert_eq!(path.current_position(), Some((middle, 0)));
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("ACG"));

        path.current_seg = 0;
        path.current_pos = path.left;
        path.clip_left(&graph, 2);
        assert_eq!(path.segments.len(), 1);
        assert_eq!(path.segments[0], middle);
        assert_eq!(path.left, 0);
        assert_eq!(path.length(), 1);
        assert_eq!(path.current_position(), Some((middle, 0)));
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("G"));
    }

    #[test]
    fn test_gfa_path_intact_and_copy_aware_equivalence() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back_id(GfaSegment::new("A".chars().collect()));
        let middle = graph.push_segment_back_id(GfaSegment::new("C".chars().collect()));
        let copy = graph.push_segment_back_id(GfaSegment::new("G".chars().collect()));
        graph.link_segment_ids(first, middle);
        graph.link_segment_ids(middle, copy);
        graph.segment_slots[copy.index].copy_of = Some(middle);

        let path = GfaIdPath {
            segments: VecDeque::from([first, middle]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 0,
            len: 2,
        };
        assert!(path.intact_path(&graph));
        let disconnected_copy_path = GfaIdPath {
            segments: VecDeque::from([first, copy]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 0,
            len: 2,
        };
        assert!(!disconnected_copy_path.intact_path(&graph));

        assert_eq!(
            path.path_key(&graph),
            disconnected_copy_path.path_key(&graph)
        );
    }

    #[test]
    fn test_gfa_graph_accessors_and_k_signature_subset() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 21);
        assert_eq!(graph.target, "target1");
        assert_eq!(graph.kmer_len, 21);

        graph.k_signature.extend([2, 5, 5, 9]);
        graph.score = 7;
        graph.id = 11;
        graph.sentinel = 1;
        graph.size = 3;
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
        let first = graph.push_segment_back(GfaSegment::new("ACG".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("TTA".chars().collect()));
        graph.link_segment_refs(&first, &second);
        first.lock().expect("GFA segment mutex poisoned").forks[0] = GFA_LEFT_FORK;
        let first_id = graph.gfa_segment_id(&first).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(first_id);

        graph.reverse_complement();

        assert_eq!(
            first
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "CGT"
        );
        assert_eq!(
            second
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "TAA"
        );
        assert!(first
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &second)));
        assert!(second
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &first)));
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        assert!(graph.segment_slots[first_id.index]
            .left_connections
            .contains(&second_id));
        assert!(graph.segment_slots[second_id.index]
            .right_connections
            .contains(&first_id));
        assert!(graph.check_connections());
        assert_eq!(
            first.lock().expect("GFA segment mutex poisoned").forks[2],
            GFA_LEFT_FORK
        );
    }

    #[test]
    fn test_gfa_recalculate_copy_info_drops_erased_copies_and_empty_entries() {
        let mut graph = GfaGraph::new();
        let original_key = graph.push_segment_back_id(GfaSegment::new("A".chars().collect()));
        let copy1_id = graph.push_segment_back_id(GfaSegment::new("C".chars().collect()));
        let copy2_id = graph.push_segment_back_id(GfaSegment::new("G".chars().collect()));
        let copy3_id = graph.push_segment_back_id(GfaSegment::new("T".chars().collect()));
        for copy_id in [copy1_id, copy2_id, copy3_id] {
            graph.segment_slots[copy_id.index].copy_of = Some(original_key);
        }
        let mut copies =
            GfaCopyInfo::from([(original_key, (vec![copy1_id, copy2_id], vec![copy3_id]))]);
        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([copy2_id, copy3_id]));

        let (not_checked, checked) = copies.get(&original_key).expect("copy group remains");
        assert_eq!(not_checked.len(), 1);
        assert_eq!(not_checked[0], copy1_id);
        assert!(checked.is_empty());
        assert_eq!(
            graph.segment_slots[copy1_id.index].copy_of,
            Some(original_key)
        );

        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([copy1_id]));

        assert!(copies.is_empty());
    }

    #[test]
    fn test_gfa_recalculate_copy_info_promotes_surviving_copy_when_original_erased() {
        let mut graph = GfaGraph::new();
        let original_key = graph.push_segment_back_id(GfaSegment::new("A".chars().collect()));
        let copy1_id = graph.push_segment_back_id(GfaSegment::new("C".chars().collect()));
        let copy2_id = graph.push_segment_back_id(GfaSegment::new("G".chars().collect()));
        let copy3_id = graph.push_segment_back_id(GfaSegment::new("T".chars().collect()));
        for copy_id in [copy1_id, copy2_id, copy3_id] {
            graph.segment_slots[copy_id.index].copy_of = Some(original_key);
        }
        let mut copies =
            GfaCopyInfo::from([(original_key, (vec![copy1_id], vec![copy2_id, copy3_id]))]);
        graph.recalculate_copy_info(&mut copies, &BTreeSet::from([original_key]));

        let promoted_key = copy1_id;
        let (not_checked, checked) = copies.get(&promoted_key).expect("promoted copy group");
        assert!(not_checked.is_empty());
        assert_eq!(checked.len(), 2);
        assert!(checked.contains(&copy2_id));
        assert!(checked.contains(&copy3_id));
        assert_eq!(graph.segment_slots[copy1_id.index].copy_of, None);
        for copy_id in [copy2_id, copy3_id] {
            assert_eq!(graph.segment_slots[copy_id.index].copy_of, Some(copy1_id));
        }
    }

    #[test]
    fn test_gfa_reduce_graph_removes_marked_segments_and_remaps_copies_and_cursor() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G", "T"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.segment_slots[segments[2].index].copy_of = Some(segments[1]);
        graph.segment_slots[segments[3].index].copy_of = Some(segments[1]);
        graph.segment_slots[segments[0].index]
            .segment
            .marked_for_erase = true;
        graph.segment_slots[segments[0].index].refresh_payload_cache();
        let copy_key = segments[1];
        let segment2_id = segments[2];
        let segment3_id = segments[3];
        let mut copies = GfaCopyInfo::from([(copy_key, (vec![segment2_id], vec![segment3_id]))]);

        graph.reduce_graph(0, &mut copies);

        assert_eq!(
            graph
                .segment_ids_in_order()
                .iter()
                .filter_map(|id| graph.segment_sequence_string(*id))
                .collect::<Vec<_>>(),
            vec!["C", "G", "T"]
        );
        assert_eq!(
            graph.segment_slots[segment2_id.index].copy_of,
            Some(copy_key)
        );
        assert_eq!(
            graph.segment_slots[segment3_id.index].copy_of,
            Some(copy_key)
        );
        let (not_checked, checked) = copies.get(&copy_key).expect("copy group remains");
        assert_eq!(not_checked.len(), 1);
        assert_eq!(checked.len(), 1);
        assert_eq!(not_checked[0], segment2_id);
        assert_eq!(checked[0], segment3_id);
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_split_inlets_before_clip_to_right_copies_left_inlet_subpath() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "B", "C", "D", "X"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.link_segment_ids(segments[4], segments[1]);
        let path = GfaIdPath {
            segments: VecDeque::from([segments[0], segments[1], segments[2], segments[3]]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 0,
            len: 4,
        };
        let mut copies = GfaCopyInfo::new();

        graph.split_inlets_before_clip_id(&path, true, &mut copies);

        let all_segments = graph.segment_ids_in_order();
        let b_copy_id = all_segments[5];
        let c_copy_id = all_segments[6];
        assert_eq!(all_segments.len(), 7);
        assert_eq!(
            graph.segment_sequence_string(b_copy_id).as_deref(),
            Some("B")
        );
        assert_eq!(
            graph.segment_sequence_string(c_copy_id).as_deref(),
            Some("C")
        );
        assert_eq!(
            graph.segment_slots[b_copy_id.index].copy_of,
            Some(segments[1])
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index].copy_of,
            Some(segments[2])
        );
        let x_id = segments[4];
        let d_id = segments[3];
        let b_id = segments[1];
        let c_id = segments[2];
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(segments[0]).unwrap(),
            segments[1]
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(segments[1]).unwrap(),
            segments[0]
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(x_id).unwrap(),
            b_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(b_copy_id).unwrap(),
            x_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(b_copy_id).unwrap(),
            c_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(c_copy_id).unwrap(),
            b_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(c_copy_id).unwrap(),
            d_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(d_id).unwrap(),
            segments[2]
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(d_id).unwrap(),
            c_copy_id
        ));
        assert!(copies
            .get(&b_id)
            .is_some_and(|(not_checked, checked)| not_checked.len() == 1
                && not_checked[0] == b_copy_id
                && checked.is_empty()));
        assert!(copies
            .get(&c_id)
            .is_some_and(|(not_checked, checked)| not_checked.len() == 1
                && not_checked[0] == c_copy_id
                && checked.is_empty()));
        assert_eq!(
            graph.segment_slots[b_copy_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![x_id]
        );
        assert_eq!(
            graph.segment_slots[b_copy_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![c_copy_id]
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![b_copy_id]
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![d_id]
        );
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_split_inlets_before_clip_to_left_copies_right_inlet_subpath() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "B", "C", "D", "X"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.link_segment_ids(segments[2], segments[4]);
        let path = GfaIdPath {
            segments: VecDeque::from([segments[0], segments[1], segments[2], segments[3]]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 0,
            len: 4,
        };
        let mut copies = GfaCopyInfo::new();

        graph.split_inlets_before_clip_id(&path, false, &mut copies);

        let all_segments = graph.segment_ids_in_order();
        let b_copy_id = all_segments[5];
        let c_copy_id = all_segments[6];
        assert_eq!(all_segments.len(), 7);
        assert_eq!(
            graph.segment_sequence_string(b_copy_id).as_deref(),
            Some("B")
        );
        assert_eq!(
            graph.segment_sequence_string(c_copy_id).as_deref(),
            Some("C")
        );
        assert_eq!(
            graph.segment_slots[b_copy_id.index].copy_of,
            Some(segments[1])
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index].copy_of,
            Some(segments[2])
        );
        let a_id = segments[0];
        let x_id = segments[4];
        let b_id = segments[1];
        let c_id = segments[2];
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(a_id).unwrap(),
            segments[1]
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(a_id).unwrap(),
            b_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(b_copy_id).unwrap(),
            a_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(b_copy_id).unwrap(),
            c_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(c_copy_id).unwrap(),
            b_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(c_copy_id).unwrap(),
            x_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.left_connection_ids(x_id).unwrap(),
            c_copy_id
        ));
        assert!(GfaGraph::slot_connection_contains(
            graph.right_connection_ids(segments[2]).unwrap(),
            segments[3]
        ));
        assert!(copies
            .get(&b_id)
            .is_some_and(|(not_checked, checked)| not_checked.len() == 1
                && not_checked[0] == b_copy_id
                && checked.is_empty()));
        assert!(copies
            .get(&c_id)
            .is_some_and(|(not_checked, checked)| not_checked.len() == 1
                && not_checked[0] == c_copy_id
                && checked.is_empty()));
        assert_eq!(
            graph.segment_slots[b_copy_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![a_id]
        );
        assert_eq!(
            graph.segment_slots[b_copy_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![c_copy_id]
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index]
                .left_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![b_copy_id]
        );
        assert_eq!(
            graph.segment_slots[c_copy_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![x_id]
        );
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_remove_path_to_right_marks_simple_internal_tail() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "B", "C", "D"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[3]);
        let mut path = GfaIdPath {
            segments: VecDeque::from([segments[0], segments[1], segments[2], segments[3]]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 0,
            len: 4,
        };
        let mut copies = GfaCopyInfo::new();

        graph.remove_id_path(&mut path, true, &mut copies);

        assert_eq!(path.segments.len(), 1);
        assert_eq!(path.segments[0], segments[0]);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 1);
        assert!(graph.segment_marked_for_erase(segments[1]).unwrap());
        assert!(graph.segment_marked_for_erase(segments[2]).unwrap());
        for segment_id in [segments[1], segments[2]] {
            assert!(graph.left_connection_ids(segment_id).unwrap().is_empty());
            assert!(graph.right_connection_ids(segment_id).unwrap().is_empty());
        }
        assert!(graph.right_connection_ids(segments[0]).unwrap().is_empty());
        assert!(graph.left_connection_ids(segments[3]).unwrap().is_empty());
        assert!(copies.is_empty());
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_remove_path_to_left_marks_simple_internal_head() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "B", "C", "D"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[3]);
        let mut path = GfaIdPath {
            segments: VecDeque::from([segments[0], segments[1], segments[2], segments[3]]),
            left: 0,
            right: 0,
            current_pos: 0,
            current_seg: 3,
            len: 4,
        };
        let mut copies = GfaCopyInfo::new();

        graph.remove_id_path(&mut path, false, &mut copies);

        assert_eq!(path.segments.len(), 1);
        assert_eq!(path.segments[0], segments[3]);
        assert_eq!(path.left, 0);
        assert_eq!(path.length(), 1);
        assert!(graph.segment_marked_for_erase(segments[1]).unwrap());
        assert!(graph.segment_marked_for_erase(segments[2]).unwrap());
        assert!(graph.right_connection_ids(segments[0]).unwrap().is_empty());
        assert!(graph.left_connection_ids(segments[3]).unwrap().is_empty());
        assert!(copies.is_empty());
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_expand_to_max_uses_cpp_right_and_left_tie_breaks() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["S", "B", "A", "L", "AA", "T"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[5]);
        graph.link_segment_ids(segments[2], segments[5]);
        graph.link_segment_ids(segments[3], segments[0]);
        graph.link_segment_ids(segments[4], segments[0]);

        {
            let segment = &mut graph.segment_slots[segments[1].index].segment;
            segment.kmer_count = 4;
            segment.right_kmer_count = 1;
            segment.right_len = 10;
            graph.segment_slots[segments[1].index].refresh_payload_cache();
        }
        {
            let segment = &mut graph.segment_slots[segments[2].index].segment;
            segment.kmer_count = 5;
            segment.right_kmer_count = 1;
            segment.right_len = 1;
            graph.segment_slots[segments[2].index].refresh_payload_cache();
        }
        {
            let segment = &mut graph.segment_slots[segments[3].index].segment;
            segment.kmer_count = 3;
            segment.left_kmer_count = 2;
            segment.left_len = 1;
            graph.segment_slots[segments[3].index].refresh_payload_cache();
        }
        {
            let segment = &mut graph.segment_slots[segments[4].index].segment;
            segment.kmer_count = 3;
            segment.left_kmer_count = 2;
            segment.left_len = 4;
            graph.segment_slots[segments[4].index].refresh_payload_cache();
        }

        let path = graph.expand_to_max_ids(segments[0]).unwrap();

        assert_eq!(path.segments.len(), 4);
        assert_eq!(
            path.segments,
            VecDeque::from([segments[4], segments[0], segments[2], segments[5]])
        );
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("AASAT"));
        assert_eq!(path.left, 0);
        assert_eq!(path.right, 0);
        assert_eq!(path.length(), 5);
        assert_eq!(path.current_position(), Some((segments[4], 0)));
    }

    #[test]
    fn test_gfa_expand_edge_to_max_starts_with_edge_and_prefers_lexical_tie() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["L", "R", "C", "A"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.segment_slots[segments[2].index].segment.kmer_count = 7;
        graph.segment_slots[segments[2].index].refresh_payload_cache();
        graph.segment_slots[segments[3].index].segment.kmer_count = 7;
        graph.segment_slots[segments[3].index].refresh_payload_cache();

        let path = graph
            .expand_edge_to_max_ids(segments[0], segments[1])
            .unwrap();

        assert_eq!(path.segments.len(), 3);
        assert_eq!(
            path.segments,
            VecDeque::from([segments[0], segments[1], segments[3]])
        );
        assert_eq!(graph.id_path_sequence(&path).as_deref(), Some("LRA"));
        assert_eq!(path.length(), 3);
        assert_eq!(path.current_position(), Some((segments[0], 0)));
    }

    #[test]
    fn test_gfa_expand_to_fork_right_keeps_paths_ending_at_left_forks() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["S", "A", "B", "F", "D"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.link_segment_ids(segments[2], segments[4]);
        graph.link_segment_ids(segments[4], segments[3]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.link_segment_ids(segments[1], segments[4]);

        let mut paths = graph.expand_to_fork_ids(segments[0], true, 20);
        paths.sort_by_key(|path| graph.id_path_sequence(path).unwrap_or_default());

        assert_eq!(paths.len(), 4);
        assert_eq!(
            paths
                .iter()
                .filter_map(|path| graph.id_path_sequence(path))
                .collect::<Vec<_>>(),
            vec!["SAD", "SAF", "SBD", "SBF"]
        );
        for path in paths {
            assert_eq!(path.current_position(), Some((segments[0], 0)));
            assert_eq!(path.left, 0);
            assert_eq!(path.right, 0);
            assert_eq!(
                path.length() as usize,
                graph.id_path_sequence(&path).unwrap().len()
            );
            assert!(graph
                .segment_left_fork(*path.segments.back().expect("path end"))
                .unwrap());
        }
    }

    #[test]
    fn test_gfa_expand_to_fork_left_keeps_paths_starting_at_right_forks() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["F", "A", "B", "S", "D"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.link_segment_ids(segments[0], segments[4]);
        graph.link_segment_ids(segments[4], segments[2]);
        graph.link_segment_ids(segments[4], segments[3]);

        let mut paths = graph.expand_to_fork_ids(segments[3], false, 20);
        paths.sort_by_key(|path| graph.id_path_sequence(path).unwrap_or_default());

        assert_eq!(paths.len(), 4);
        assert_eq!(
            paths
                .iter()
                .filter_map(|path| graph.id_path_sequence(path))
                .collect::<Vec<_>>(),
            vec!["DBS", "DS", "FAS", "FBS"]
        );
        for path in paths {
            assert_eq!(path.current_position(), Some((segments[3], 0)));
            assert_eq!(path.left, 0);
            assert_eq!(path.right, 0);
            assert_eq!(
                path.length() as usize,
                graph.id_path_sequence(&path).unwrap().len()
            );
            assert!(graph.segment_right_fork(path.segments[0]).unwrap());
        }
    }

    #[test]
    fn test_gfa_expand_bounds_left_and_right_over_branching_paths() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["ABCDE", "FGH", "IJKL", "XY", "ZQ"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[3], segments[0]);
        graph.link_segment_ids(segments[4], segments[0]);

        let mut paths = graph.expand_ids(segments[0], 2, 4, 5, usize::MAX, false);
        paths.sort_by_key(|path| graph.id_path_sequence(path).unwrap_or_default());

        assert_eq!(
            paths
                .iter()
                .filter_map(|path| graph.id_path_sequence(path))
                .collect::<Vec<_>>(),
            vec!["XYABCDEFGH", "XYABCDEIJK", "ZQABCDEFGH", "ZQABCDEIJK"]
        );
        let first_path = paths
            .iter()
            .find(|path| {
                path.segments.len() == 3
                    && path.segments[0] == segments[3]
                    && path.segments[1] == segments[0]
                    && path.segments[2] == segments[1]
            })
            .expect("left and right expanded path");
        assert_eq!(first_path.left, 0);
        assert_eq!(first_path.right, 2);
        assert_eq!(first_path.current_position(), Some((segments[0], 2)));
    }

    #[test]
    fn test_gfa_expand_repeat_check_skips_full_cyclical_cycle() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "B", "C"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.link_segment_ids(segments[2], segments[1]);
        for segment_id in &segments {
            graph.segment_slots[segment_id.index].segment.cyclical = true;
            graph.segment_slots[segment_id.index].refresh_payload_cache();
        }

        let without_check = graph.expand_ids(segments[0], 0, 0, 5, usize::MAX, false);
        let with_check = graph.expand_ids(segments[0], 0, 0, 5, usize::MAX, true);

        assert!(without_check.iter().any(|path| {
            path.segments.len() == 6
                && path.segments[0] == segments[0]
                && path.segments[1] == segments[1]
                && path.segments[2] == segments[2]
                && path.segments[3] == segments[1]
                && path.segments[4] == segments[2]
                && path.segments[5] == segments[1]
        }));
        assert_eq!(with_check.len(), 1);
        assert_eq!(with_check[0].segments.len(), 3);
        assert_eq!(
            with_check[0].segments,
            VecDeque::from([segments[0], segments[1], segments[2]])
        );
        assert_eq!(
            graph.id_path_sequence(&with_check[0]).as_deref(),
            Some("ABC")
        );
    }

    #[test]
    fn test_gfa_remove_redundant_paths_from_left_end_unlinks_duplicate_route() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["S", "A", "A", "T"] {
            segments.push(graph.push_segment_back(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);

        graph.remove_redundant_paths(20);
        refresh_graph_segment_refs(&graph);

        let start = segments[0].lock().expect("GFA segment mutex poisoned");
        let end = segments[3].lock().expect("GFA segment mutex poisoned");
        assert_eq!(end.left_connections.len(), 1);
        assert_eq!(start.right_connections.len(), 1);
        let survivor = end
            .left_connections
            .front()
            .and_then(Weak::upgrade)
            .expect("surviving redundant path branch");
        assert!(Arc::ptr_eq(&survivor, &segments[1]) || Arc::ptr_eq(&survivor, &segments[2]));
        assert!(start
            .right_connections
            .front()
            .and_then(Weak::upgrade)
            .is_some_and(|right| Arc::ptr_eq(&right, &survivor)));
        drop(start);
        drop(end);
        let removed = if Arc::ptr_eq(&survivor, &segments[1]) {
            &segments[2]
        } else {
            &segments[1]
        };
        assert!(!removed
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|right| Arc::ptr_eq(&right, &segments[3])));
    }

    #[test]
    fn test_gfa_remove_redundant_paths_from_right_end_unlinks_duplicate_route() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["F", "A", "A", "E"] {
            segments.push(graph.push_segment_back(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);

        graph.remove_redundant_paths(20);
        refresh_graph_segment_refs(&graph);

        let start = segments[0].lock().expect("GFA segment mutex poisoned");
        let end = segments[3].lock().expect("GFA segment mutex poisoned");
        assert_eq!(start.right_connections.len(), 1);
        assert_eq!(end.left_connections.len(), 1);
        let survivor = start
            .right_connections
            .front()
            .and_then(Weak::upgrade)
            .expect("surviving redundant path branch");
        assert!(Arc::ptr_eq(&survivor, &segments[1]) || Arc::ptr_eq(&survivor, &segments[2]));
        assert!(end
            .left_connections
            .front()
            .and_then(Weak::upgrade)
            .is_some_and(|left| Arc::ptr_eq(&left, &survivor)));
        drop(start);
        drop(end);
        let removed = if Arc::ptr_eq(&survivor, &segments[1]) {
            &segments[2]
        } else {
            &segments[1]
        };
        assert!(!removed
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|left| Arc::ptr_eq(&left, &segments[0])));
    }

    #[test]
    fn test_gfa_cut_to_chunks_splits_internal_right_fork() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("L".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("ABCD".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("R".chars().collect()));
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);
        middle.lock().expect("GFA segment mutex poisoned").forks[1] = GFA_RIGHT_FORK;
        let middle_id = graph.gfa_segment_id(&middle).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(middle_id);

        graph.cut_to_chunks();
        refresh_graph_segment_refs(&graph);

        let prefix = graph
            .segments
            .iter()
            .find(|segment| {
                segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
                    == "AB"
            })
            .cloned()
            .expect("split prefix");
        assert_eq!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "CD"
        );
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &prefix)));
        assert!(prefix
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &middle)));
        assert!(middle
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &right)));
        assert_ne!(
            middle.lock().expect("GFA segment mutex poisoned").forks[0] & GFA_RIGHT_BRANCH,
            0
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_normalizes_missing_kmer_evidence_before_split() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("L".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("ABCD".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("R".chars().collect()));
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);
        {
            let mut middle = middle.lock().expect("GFA segment mutex poisoned");
            middle.forks[1] = GFA_RIGHT_FORK;
            middle.left_kmers.clear();
            middle.right_kmers.clear();
        }
        let middle_id = graph.gfa_segment_id(&middle).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(middle_id);

        graph.cut_to_chunks();
        refresh_graph_segment_refs(&graph);

        let prefix = graph
            .segments
            .iter()
            .find(|segment| {
                segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
                    == "AB"
            })
            .cloned()
            .expect("split prefix");
        assert_eq!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "CD"
        );
        assert_eq!(
            prefix
                .lock()
                .expect("GFA segment mutex poisoned")
                .left_kmers
                .len(),
            2
        );
        assert_eq!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .right_kmers
                .len(),
            2
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_splits_internal_left_fork() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("L".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("ABCD".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("R".chars().collect()));
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);
        middle.lock().expect("GFA segment mutex poisoned").forks[2] = GFA_LEFT_FORK;
        let middle_id = graph.gfa_segment_id(&middle).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(middle_id);

        graph.cut_to_chunks();
        refresh_graph_segment_refs(&graph);

        let prefix = graph
            .segments
            .iter()
            .find(|segment| {
                segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
                    == "AB"
            })
            .cloned()
            .expect("split prefix");
        assert_eq!(
            middle
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "CD"
        );
        assert!(left
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &prefix)));
        assert!(prefix
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &middle)));
        assert!(middle
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &right)));
        assert_ne!(
            prefix.lock().expect("GFA segment mutex poisoned").forks[1] & GFA_LEFT_BRANCH,
            0
        );
        assert_ne!(
            middle.lock().expect("GFA segment mutex poisoned").forks[0] & GFA_LEFT_FORK,
            0
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_cut_to_chunks_propagates_terminal_branch_flags() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("AA".chars().collect()));
        let middle = graph.push_segment_back(GfaSegment::new("CC".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("GG".chars().collect()));
        graph.link_segment_refs(&left, &middle);
        graph.link_segment_refs(&middle, &right);
        {
            let mut middle = middle.lock().expect("GFA segment mutex poisoned");
            middle.forks[0] = GFA_LEFT_FORK;
            middle.forks[1] = GFA_RIGHT_FORK;
        }
        let middle_id = graph.gfa_segment_id(&middle).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(middle_id);

        graph.cut_to_chunks();

        assert_ne!(
            left.lock().expect("GFA segment mutex poisoned").forks[1] & GFA_LEFT_BRANCH,
            0
        );
        assert_ne!(
            right.lock().expect("GFA segment mutex poisoned").forks[0] & GFA_RIGHT_BRANCH,
            0
        );
        assert_eq!(graph.segment_ids_in_order().len(), 3);
    }

    #[test]
    fn test_gfa_chain_lengths_and_group_split() {
        let mut graph = GfaGraph {
            target: "target1".to_string(),
            kmer_len: 3,
            ..GfaGraph::new()
        };
        let first = graph.push_segment_back(GfaSegment::new(vec!['A', 'C', 'G']));
        let second = graph.push_segment_back(GfaSegment::new(vec!['G', 'T']));
        let third = graph.push_segment_back(GfaSegment::new(vec!['T', 'T', 'T', 'T']));
        first
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .extend([Arc::downgrade(&second), Arc::downgrade(&second)]);
        second
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .extend([Arc::downgrade(&first), Arc::downgrade(&first)]);
        graph.rebuild_segment_id_links_from_refs();

        graph.merge_redundant_links();
        assert_eq!(
            first
                .lock()
                .expect("GFA segment mutex poisoned")
                .right_connections
                .len(),
            2
        );
        assert_eq!(
            second
                .lock()
                .expect("GFA segment mutex poisoned")
                .left_connections
                .len(),
            2
        );
        assert_eq!(
            second.lock().expect("GFA segment mutex poisoned").left_len,
            3
        );
        assert_eq!(
            first.lock().expect("GFA segment mutex poisoned").right_len,
            2
        );

        assert_eq!(graph.assign_group_number(), 2);
        assert_eq!(
            first.lock().expect("GFA segment mutex poisoned").group,
            second.lock().expect("GFA segment mutex poisoned").group
        );
        assert_ne!(
            first.lock().expect("GFA segment mutex poisoned").group,
            third.lock().expect("GFA segment mutex poisoned").group
        );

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
        let first = graph.push_segment_back(GfaSegment::new("AAA".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("CCC".chars().collect()));
        let third = graph.push_segment_back(GfaSegment::new("AAT".chars().collect()));
        first.lock().expect("GFA segment mutex poisoned").group = 1;
        second.lock().expect("GFA segment mutex poisoned").group = 2;
        third.lock().expect("GFA segment mutex poisoned").group = 1;
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        let third_id = graph.gfa_segment_id(&third).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(first_id);
        graph.sync_segment_slot_payload_cache_from_ref(second_id);
        graph.sync_segment_slot_payload_cache_from_ref(third_id);
        graph.link_segment_refs(&first, &third);
        graph.link_segment_refs(&first, &second);
        graph.size = graph.segment_ids_in_order().len();

        let groups = graph.split_groups_into();

        assert_eq!(groups.len(), 2);
        assert_eq!(
            groups
                .iter()
                .map(|group| {
                    group
                        .segments
                        .front()
                        .expect("group segment")
                        .lock()
                        .expect("GFA segment mutex poisoned")
                        .sequence_string()
                })
                .collect::<Vec<_>>(),
            vec!["CCC", "AAA"],
            "C++ SplitGroups emplace_fronts newly discovered groups"
        );
        assert_eq!(groups[1].segments.len(), 2);
        let group_segments = groups[1].segments.iter().cloned().collect::<Vec<_>>();
        assert!(group_segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &group_segments[1])));
        assert!(group_segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &group_segments[0])));
        assert!(groups.iter().all(|group| group.target == "target1"));
        assert!(groups.iter().all(|group| group.kmer_len == 3));
        assert!(groups.iter().all(|group| group.k_signature.is_empty()));
        assert!(groups.iter().all(|group| group.score == 0));
        assert!(groups.iter().all(|group| group.max_num == 0));
    }

    #[test]
    fn test_gfa_graph_clone_recreates_segments_links_and_copy_refs() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let first = graph.push_segment_back_id(GfaSegment::new("AAA".chars().collect()));
        let second = graph.push_segment_back_id(GfaSegment::new("CCC".chars().collect()));
        let copy = graph.push_segment_back_id(GfaSegment::new("CCC".chars().collect()));
        assert!(graph.link_segment_ids(first, second));
        graph.segment_slots[copy.index].copy_of = Some(second);

        let cloned = graph.clone();
        let cloned_ids = cloned.segment_ids_in_order();

        assert_eq!(cloned_ids.len(), 3);
        assert_eq!(cloned.size, graph.size);
        assert_eq!(
            cloned.max_num,
            graph.max_num + graph.segment_ids_in_order().len() as i32
        );
        assert_eq!(
            cloned.right_connection_ids(cloned_ids[0]).unwrap(),
            &LinkedList::from([cloned_ids[1]])
        );
        assert_eq!(
            cloned.segment_slots[cloned_ids[2].index].copy_of,
            Some(cloned_ids[1])
        );

        assert!(graph.remove_segment_id(second));
        assert_eq!(graph.segment_ids_in_order().len(), 2);
        assert_eq!(cloned.segment_ids_in_order().len(), 3);
        assert_eq!(cloned.right_connection_ids(cloned_ids[0]).unwrap().len(), 1);
    }

    #[test]
    fn test_gfa_trim_groups_and_score_graph() {
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        graph.push_segment_back_id(GfaSegment::new("ACGT".chars().collect()));
        graph.push_segment_back_id(GfaSegment::new("AA".chars().collect()));
        graph.assign_group_number();
        graph.calculate_chain_length();

        graph.trim_groups(0.0, 3);

        assert_eq!(graph.segment_ids_in_order().len(), 1);
        let words = HashSet::from([encode_test_word("AC"), encode_test_word("CG")]);
        graph.score_graph(&words, 2);
        assert_eq!(graph.score, 2);
    }

    #[test]
    fn test_gfa_remove_short_chains_marks_and_detaches() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back_id(GfaSegment::new("AA".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("CCCC".chars().collect()));
        graph.link_segment_ids(left, right);

        assert_eq!(graph.remove_short_chains(3, true), 4);

        assert_eq!(graph.segment_marked_for_erase(left), Some(true));
        assert!(graph.right_connection_ids(left).unwrap().is_empty());
        assert!(graph.left_connection_ids(right).unwrap().is_empty());
        assert_eq!(graph.segment_marked_for_erase(right), Some(false));
    }

    #[test]
    fn test_gfa_remove_short_chains_removes_and_remaps() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back_id(GfaSegment::new("AA".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("CCCC".chars().collect()));
        graph.link_segment_ids(left, right);

        assert_eq!(graph.remove_short_chains(3, false), 4);

        assert_eq!(graph.segment_ids_in_order(), vec![right]);
        assert_eq!(
            graph.segment_sequence_string(right).as_deref(),
            Some("CCCC")
        );
        assert!(graph.left_connection_ids(right).unwrap().is_empty());
    }

    #[test]
    fn test_gfa_check_connections_requires_single_reciprocal_links() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        graph.link_segment_refs(&left, &right);
        assert!(graph.check_connections());
        assert!(graph.check_segment_ref_mirrors());

        right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .push_back(Arc::downgrade(&left));
        assert!(graph.check_connections());
        assert!(!graph.check_segment_ref_mirrors());

        right
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .pop_back();
        left.lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .push_back(Arc::downgrade(&right));
        assert!(graph.check_connections());
        assert!(!graph.check_segment_ref_mirrors());
    }

    #[test]
    fn test_gfa_remove_segment_detaches_links_and_preserves_copy_refs() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[1], segments[2]);
        graph.segment_slots[segments[2].index].copy_of = Some(segments[1]);

        assert!(graph.remove_segment_id(segments[0]));

        assert_eq!(graph.segment_ids_in_order().len(), 2);
        assert!(graph.left_connection_ids(segments[1]).unwrap().is_empty());
        assert!(graph
            .right_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[1]));
        assert_eq!(
            graph.segment_slots[segments[2].index].copy_of,
            Some(segments[1])
        );
    }

    #[test]
    fn test_gfa_push_segment_back_assigns_increasing_numbers() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back_id(GfaSegment::new("A".chars().collect()));
        let second = graph.push_segment_back_id(GfaSegment::new("C".chars().collect()));

        assert_eq!(graph.segment_ids_in_order(), vec![first, second]);
        assert_eq!(graph.max_num, 2);
        assert_eq!(graph.size, 2);
        assert_eq!(graph.segment_num(first), Some(1));
        assert_eq!(graph.segment_num(second), Some(2));
    }

    #[test]
    fn test_gfa_push_segment_front_preserves_existing_ref_links() {
        let mut graph = GfaGraph::new();
        let first = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let second = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        graph.link_segment_refs(&first, &second);
        second.lock().expect("GFA segment mutex poisoned").copy_of = Some(Arc::downgrade(&first));
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        graph.segment_slots[second_id.index].copy_of = Some(first_id);

        let mut inserted = GfaSegment::new("T".chars().collect());
        inserted.right_connections.push_back(Arc::downgrade(&first));
        inserted.copy_of = Some(Arc::downgrade(&second));
        let inserted = graph.push_segment_front(inserted);

        let inserted_id = graph.gfa_segment_id(&inserted).unwrap();
        assert_eq!(graph.segment_head, Some(inserted_id));
        assert_eq!(graph.max_num, 3);
        assert_eq!(graph.size, 3);
        assert_eq!(inserted.lock().expect("GFA segment mutex poisoned").num, 3);
        assert!(inserted
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &first)));
        assert!(inserted
            .lock()
            .expect("GFA segment mutex poisoned")
            .copy_of
            .as_ref()
            .and_then(Weak::upgrade)
            .is_some_and(|copy_of| Arc::ptr_eq(&copy_of, &second)));
        assert!(first
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &second)));
        assert!(second
            .lock()
            .expect("GFA segment mutex poisoned")
            .copy_of
            .as_ref()
            .and_then(Weak::upgrade)
            .is_some_and(|copy_of| Arc::ptr_eq(&copy_of, &first)));
        let first_id = graph.gfa_segment_id(&first).unwrap();
        let second_id = graph.gfa_segment_id(&second).unwrap();
        assert_eq!(
            graph.segment_slots[inserted_id.index]
                .right_connections
                .iter()
                .copied()
                .collect::<Vec<_>>(),
            vec![first_id]
        );
        assert_eq!(
            graph.segment_slots[inserted_id.index].copy_of,
            Some(second_id)
        );
        assert!(graph.check_segment_id_links());
    }

    #[test]
    fn test_gfa_extend_to_first_fork_extends_unambiguous_right_end() {
        let kmers = gfa_kmer_count(3, &[("AAA", 5), ("AAT", 5), ("ATC", 5)]);
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let mut segment = GfaSegment::new("AAA".chars().collect());
        segment.right_kmers[2].push(GfaKmerEvidence::from("AAA"));
        let segment = graph.push_segment_back(segment);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "AAATC");
        assert_eq!(segment.right_kmers[3], vec!["AAT"]);
        assert_eq!(segment.right_kmers[4], vec!["ATC"]);
        assert!(segment.right_connections.is_empty());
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
        let segment = graph.push_segment_back(segment);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), format!("{}CG", start));
        assert_eq!(
            segment.right_kmers[kmer_len],
            vec![GfaKmerEvidence::from(next)]
        );
        assert_eq!(
            segment.right_kmers[kmer_len + 1],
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
        let left = graph.push_segment_back(left);
        let terminal = graph.push_segment_back(terminal);
        graph.link_segment_refs(&left, &terminal);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);

        assert_eq!(
            left.lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "AA"
        );
        {
            let terminal = terminal.lock().expect("GFA segment mutex poisoned");
            assert_eq!(terminal.sequence_string(), "ATC");
            assert_eq!(terminal.right_kmers[1], vec!["AAT"]);
            assert_eq!(terminal.right_kmers[2], vec!["ATC"]);
            assert!(terminal.right_connections.is_empty());
        }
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
        let first = graph.push_segment_back(first);
        let second = graph.push_segment_back(second);

        graph.extend_to_first_fork(&kmers, 0.05, 1, false);
        refresh_graph_segment_refs(&graph);

        let suffix = graph
            .segments
            .iter()
            .find(|segment| {
                segment
                    .lock()
                    .expect("GFA segment mutex poisoned")
                    .sequence_string()
                    == "C"
            })
            .cloned()
            .expect("shared extension suffix");
        assert_eq!(
            first
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "AAAT"
        );
        assert_eq!(
            second
                .lock()
                .expect("GFA segment mutex poisoned")
                .sequence_string(),
            "AAAT"
        );
        for segment in [&first, &second] {
            assert!(segment
                .lock()
                .expect("GFA segment mutex poisoned")
                .right_connections
                .iter()
                .filter_map(Weak::upgrade)
                .any(|right| Arc::ptr_eq(&right, &suffix)));
        }
        {
            let suffix = suffix.lock().expect("GFA segment mutex poisoned");
            assert!(suffix
                .left_connections
                .iter()
                .filter_map(Weak::upgrade)
                .any(|left| Arc::ptr_eq(&left, &first)));
            assert!(suffix
                .left_connections
                .iter()
                .filter_map(Weak::upgrade)
                .any(|left| Arc::ptr_eq(&left, &second)));
        }
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_right_fork() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G", "T"] {
            segments.push(graph.push_segment_back(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);
        let copied_id = graph.gfa_segment_id(&segments[2]).unwrap();
        let original_id = graph.gfa_segment_id(&segments[1]).unwrap();
        graph.segment_slots[copied_id.index].copy_of = Some(original_id);

        graph.merge_redundant_duplicates();
        refresh_graph_segment_refs(&graph);

        assert!(
            segments[1]
                .lock()
                .expect("GFA segment mutex poisoned")
                .marked_for_erase
        );
        assert!(segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .all(|segment| Arc::ptr_eq(&segment, &segments[2])));
        assert!(segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .all(|segment| Arc::ptr_eq(&segment, &segments[3])));
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(segments[3]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .all(|segment| Arc::ptr_eq(&segment, &segments[2])));
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_left_fork() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G", "T", "A"] {
            segments.push(graph.push_segment_back(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[4], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);
        let copied_id = graph.gfa_segment_id(&segments[2]).unwrap();
        let original_id = graph.gfa_segment_id(&segments[1]).unwrap();
        graph.segment_slots[copied_id.index].copy_of = Some(original_id);

        graph.merge_redundant_duplicates();
        refresh_graph_segment_refs(&graph);

        assert!(
            segments[1]
                .lock()
                .expect("GFA segment mutex poisoned")
                .marked_for_erase
        );
        assert!(segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &segments[2])));
        assert!(segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &segments[4])));
        assert!(segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .any(|segment| Arc::ptr_eq(&segment, &segments[0])));
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
        assert!(segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(segments[3]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .iter()
            .filter_map(Weak::upgrade)
            .all(|segment| Arc::ptr_eq(&segment, &segments[2])));
        assert!(segments[4]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .all(|segment| Arc::ptr_eq(&segment, &segments[2])));
    }

    #[test]
    fn test_gfa_merge_redundant_duplicates_keeps_mixed_check_status() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G"] {
            segments.push(graph.push_segment_back(GfaSegment::new(base.chars().collect())));
        }
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        let copied_id = graph.gfa_segment_id(&segments[2]).unwrap();
        let original_id = graph.gfa_segment_id(&segments[1]).unwrap();
        graph.segment_slots[copied_id.index].copy_of = Some(original_id);
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_check = true;
        graph.sync_segment_slot_payload_cache_from_ref(copied_id);

        graph.merge_redundant_duplicates();

        assert!(
            !segments[2]
                .lock()
                .expect("GFA segment mutex poisoned")
                .marked_for_erase
        );
        let rights = segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .iter()
            .filter_map(Weak::upgrade)
            .collect::<Vec<_>>();
        assert_eq!(rights.len(), 2);
        assert!(rights
            .iter()
            .any(|segment| Arc::ptr_eq(segment, &segments[1])));
        assert!(rights
            .iter()
            .any(|segment| Arc::ptr_eq(segment, &segments[2])));
    }

    #[test]
    fn test_gfa_remove_segments_by_id_updates_slot_copy_refs() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for base in ["A", "C", "G"] {
            segments.push(graph.push_segment_back_id(GfaSegment::new(base.chars().collect())));
        }
        graph.segment_slots[segments[2].index].copy_of = Some(segments[1]);

        graph.remove_segments_by_id(&BTreeSet::from([segments[0]]));
        assert_eq!(
            graph.segment_slots[segments[2].index].copy_of,
            Some(segments[1])
        );

        graph.remove_segments_by_id(&BTreeSet::from([segments[1]]));
        assert!(!graph.segment_is_live(segments[1]));
        assert_eq!(graph.segment_slots[segments[2].index].copy_of, None);
    }

    #[test]
    fn test_gfa_remove_segments_moves_survivor_evidence_rows() {
        let mut graph = GfaGraph::new();
        let mut segments = Vec::new();
        for seq in ["AA", "CC", "GG"] {
            segments.push(graph.push_segment_back(GfaSegment::new(seq.chars().collect())));
        }
        segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_kmers[0]
            .push(GfaKmerEvidence::from("AAA"));
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_kmers[1]
            .push(GfaKmerEvidence::from("GGG"));
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[1], &segments[2]);

        graph.remove_segments_by_id(&BTreeSet::from([graph
            .gfa_segment_id(&segments[1])
            .unwrap()]));
        refresh_graph_segment_refs(&graph);

        assert_eq!(graph.segment_ids_in_order().len(), 2);
        assert_eq!(
            segments[0]
                .lock()
                .expect("GFA segment mutex poisoned")
                .left_kmers[0],
            vec!["AAA"]
        );
        assert_eq!(
            segments[2]
                .lock()
                .expect("GFA segment mutex poisoned")
                .right_kmers[1],
            vec!["GGG"]
        );
        assert!(segments[0]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_connections
            .is_empty());
        assert!(segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_connections
            .is_empty());
    }

    #[test]
    fn test_gfa_merge_simple_links() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back_id(GfaSegment::new("ATG".chars().collect()));
        let right = graph.push_segment_back_id(GfaSegment::new("GCT".chars().collect()));
        graph.segment_slots[left.index].segment.left_kmers[0].push(GfaKmerEvidence::from("ATG"));
        graph.segment_slots[right.index].segment.right_kmers[2].push(GfaKmerEvidence::from("GCT"));
        graph.link_segment_ids(left, right);

        graph.merge_simple_links();

        let merged_ids = graph.segment_ids_in_order();
        assert_eq!(merged_ids.len(), 1);
        let merged_id = merged_ids[0];
        let segment = &graph.segment_slots[merged_id.index].segment;
        assert_eq!(segment.sequence_string(), "ATGGCT");
        assert_eq!(segment.left_kmers[0], vec!["ATG"]);
        assert_eq!(segment.right_kmers[5], vec!["GCT"]);
    }

    #[test]
    fn test_gfa_merge_simple_links_left_branch_moves_evidence_rows() {
        let mut graph = GfaGraph::new();
        let right = graph.push_segment_back_id(GfaSegment::new("TT".chars().collect()));
        let left = graph.push_segment_back_id(GfaSegment::new("GG".chars().collect()));
        graph.link_segment_ids(left, right);
        graph.segment_slots[left.index].segment.left_kmers[0].push(GfaKmerEvidence::from("GGG"));
        graph.segment_slots[right.index].segment.right_kmers[1].push(GfaKmerEvidence::from("TTT"));

        graph.merge_simple_links();

        let merged_ids = graph.segment_ids_in_order();
        assert_eq!(merged_ids.len(), 1);
        let merged_id = merged_ids[0];
        let segment = &graph.segment_slots[merged_id.index].segment;
        assert_eq!(segment.sequence_string(), "GGTT");
        assert_eq!(segment.left_kmers[0], vec!["GGG"]);
        assert_eq!(segment.right_kmers[3], vec!["TTT"]);
    }

    #[test]
    fn test_gfa_merge_forks_removes_redundant_left_suffix_and_collapses() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["TA", "A", "S"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[2]);

        graph.merge_forks();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("TAS")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_forks_removes_redundant_right_prefix_and_collapses() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["S", "A", "AT"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);

        graph.merge_forks();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("SAT")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_merge_forks_splits_shared_right_prefix() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["S", "ABC", "ABD", "X"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);

        graph.merge_forks();
        let mut seqs: Vec<(GfaSegmentId, String)> = graph
            .segment_ids_in_order()
            .iter()
            .map(|id| (*id, graph.segment_sequence_string(*id).unwrap()))
            .collect();
        seqs.sort_by(|left, right| left.1.cmp(&right.1));

        assert_eq!(
            seqs.iter().map(|(_, seq)| seq.as_str()).collect::<Vec<_>>(),
            vec!["C", "D", "SAB", "X"]
        );
        assert!(graph.check_connections());
        let shared = seqs
            .iter()
            .find_map(|(id, seq)| (seq == "SAB").then_some(*id))
            .unwrap();
        assert_eq!(graph.right_connection_ids(shared).unwrap().len(), 2);
    }

    #[test]
    fn test_gfa_snps_to_ambig_merges_right_branch_snp() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["S", "AC", "TC"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .kmer_count = 3;
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .kmer_count = 7;
        let first_id = graph.gfa_segment_id(&segments[1]).unwrap();
        let second_id = graph.gfa_segment_id(&segments[2]).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(first_id);
        graph.sync_segment_slot_payload_cache_from_ref(second_id);
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);

        graph.snps_to_ambig();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        let segment = &graph.segment_slots[segment_ids[0].index].segment;
        assert_eq!(segment.sequence_string(), "SWC");
        assert_eq!(segment.kmer_count, 7);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_snps_to_ambig_merges_left_branch_snp() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["CA", "CG", "S"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[2]);

        graph.snps_to_ambig();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("CRS")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_snps_to_ambig_collapses_single_base_snp_bubble() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["S", "A", "C", "E"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .kmer_count = 2;
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .kmer_count = 5;
        segments[3]
            .lock()
            .expect("GFA segment mutex poisoned")
            .kmer_count = 11;
        segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_kmers[0]
            .push(GfaKmerEvidence::from("AAA"));
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .left_kmers[0]
            .push(GfaKmerEvidence::from("CCC"));
        segments[1]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_kmers[0]
            .push(GfaKmerEvidence::from("AAG"));
        segments[2]
            .lock()
            .expect("GFA segment mutex poisoned")
            .right_kmers[0]
            .push(GfaKmerEvidence::from("CCG"));
        let first_id = graph.gfa_segment_id(&segments[1]).unwrap();
        let second_id = graph.gfa_segment_id(&segments[2]).unwrap();
        let third_id = graph.gfa_segment_id(&segments[3]).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(first_id);
        graph.sync_segment_slot_payload_cache_from_ref(second_id);
        graph.sync_segment_slot_payload_cache_from_ref(third_id);
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);

        graph.snps_to_ambig();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        let segment = &graph.segment_slots[segment_ids[0].index].segment;
        assert_eq!(segment.sequence_string(), "SME");
        assert_eq!(segment.kmer_count, 16);
        assert_eq!(segment.left_kmers[1], vec!["AAA", "CCC"]);
        assert_eq!(segment.right_kmers[1], vec!["AAG", "CCG"]);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_singl_read_snps_removes_low_coverage_local_blob() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["AT", "C", "G", "TA"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);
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
        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("ATGTA")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_singl_read_snps_keeps_blob_with_outside_inlet() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["AT", "C", "G", "TA", "X"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[3]);
        graph.link_segment_refs(&segments[2], &segments[3]);
        graph.link_segment_refs(&segments[4], &segments[1]);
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
        assert_eq!(graph.segment_ids_in_order().len(), 5);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_removes_low_count_right_branch() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        let segments: Vec<_> = ["AAA", "C", "TTT"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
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
            .segment_ids_in_order()
            .iter()
            .map(|id| graph.segment_sequence_string(*id).unwrap())
            .collect();
        assert_eq!(seqs, vec!["AAA", "TTT"]);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_removes_short_right_branch_without_secondary_support() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        let segments: Vec<_> = ["GGG", "CAAA"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        let dbg = FakeDbGraph::new(3, [("GGC", 5), ("GCA", 5), ("CAA", 5), ("AAA", 5)]);

        let removed = graph.remove_hair_with_successors(&dbg, 0.01, |_kmer, _left| Vec::new());

        assert!(removed);
        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("GGG")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_hair_keeps_short_right_branch_with_secondary_support() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 5);
        let segments: Vec<_> = ["GGG", "CAAA"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        let dbg = FakeDbGraph::new(3, [("GGC", 5), ("GCA", 5), ("CAA", 5), ("AAA", 5)]);

        let removed = graph.remove_hair_with_successors(&dbg, 0.01, |kmer, left_side| {
            if !left_side && kmer == "TTT" {
                vec!['G']
            } else {
                Vec::new()
            }
        });

        assert!(!removed);
        assert_eq!(graph.segment_ids_in_order().len(), 2);
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_generate_kmers_records_internal_and_boundary_evidence() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 3);
        let segments: Vec<_> = ["AA", "CGT"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        let dbg = FakeDbGraph::new(3, [("AAC", 2), ("ACG", 3), ("CGT", 5)]);

        graph.generate_kmers(&dbg);

        let left = segments[0].lock().expect("GFA segment mutex poisoned");
        let right = segments[1].lock().expect("GFA segment mutex poisoned");
        assert_eq!(left.left_kmers[0], vec!["AAC"]);
        assert_eq!(left.left_kmers[1], vec!["ACG"]);
        assert_eq!(right.right_kmers[0], vec!["AAC"]);
        assert_eq!(right.right_kmers[1], vec!["ACG"]);
        assert_eq!(right.left_kmers[0], vec!["CGT"]);
        assert_eq!(right.right_kmers[2], vec!["CGT"]);
        assert_eq!(left.kmer_count, 5);
        assert_eq!(right.kmer_count, 13);
        assert_eq!(graph.k_signature.len(), 3);
        assert_eq!(graph.size, 2);
        assert_eq!(graph.max_num, 2);
    }

    #[test]
    fn test_gfa_generate_kmers_and_scores_propagates_side_coverage() {
        let mut graph = GfaGraph::new_with_target("target".to_string(), 3);
        let segments: Vec<_> = ["AA", "CGT"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        let dbg = FakeDbGraph::new(3, [("AAC", 2), ("ACG", 3), ("CGT", 5)]);

        graph.generate_kmers_and_scores(&dbg);

        let left = segments[0].lock().expect("GFA segment mutex poisoned");
        let right = segments[1].lock().expect("GFA segment mutex poisoned");
        assert_eq!(left.left_kmer_count, 0);
        assert_eq!(left.right_kmer_count, 13);
        assert_eq!(right.left_kmer_count, 5);
        assert_eq!(right.right_kmer_count, 0);
        assert_eq!(left.right_len, 3);
        assert_eq!(right.left_len, 2);
    }

    #[test]
    fn test_gfa_remove_homopolymer_indels_removes_low_right_insertion() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["T", "A", "AAAC"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[2]);
        let dbg = FakeDbGraph::new(5, [("TAAAC", 10), ("TAAAA", 1)]);

        let removed = graph.remove_homopolymer_indels(&dbg, 0.5, 2);

        assert_eq!(removed, 1);
        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("TAAAC")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_remove_homopolymer_indels_removes_low_left_insertion() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["CAAA", "A", "T"]
            .into_iter()
            .map(|seq| graph.push_segment_back(GfaSegment::new(seq.chars().collect())))
            .collect();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[2]);
        let dbg = FakeDbGraph::new(5, [("CAAAT", 10), ("AAAAT", 1)]);

        let removed = graph.remove_homopolymer_indels(&dbg, 0.5, 2);

        assert_eq!(removed, 1);
        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        assert_eq!(
            graph.segment_sequence_string(segment_ids[0]).as_deref(),
            Some("CAAAT")
        );
        assert!(graph.check_connections());
    }

    #[test]
    fn test_gfa_clip_to_codons_clips_terminal_segments() {
        let mut graph = GfaGraph::new();
        let segment = graph.push_segment_back(GfaSegment::new("AATGGCTT".chars().collect()));
        let segment_id = graph.gfa_segment_id(&segment).expect("registered segment");
        segment.lock().expect("GFA segment mutex poisoned").frame = 2;
        graph.sync_segment_slot_payload_cache_from_ref(segment_id);

        graph.clip_to_codons().unwrap();

        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "ATGGCT");
        assert_eq!(segment.frame, 0);
    }

    #[test]
    fn test_gfa_clip_to_codons_removes_short_terminal_segments() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("AA".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("ATG".chars().collect()));
        let left_id = graph.gfa_segment_id(&left).expect("registered left");
        let right_id = graph.gfa_segment_id(&right).expect("registered right");
        left.lock().expect("GFA segment mutex poisoned").frame = 1;
        right.lock().expect("GFA segment mutex poisoned").frame = 0;
        graph.sync_segment_slot_payload_cache_from_ref(left_id);
        graph.sync_segment_slot_payload_cache_from_ref(right_id);
        graph.link_segment_refs(&left, &right);

        graph.clip_to_codons().unwrap();

        let segment_ids = graph.segment_ids_in_order();
        assert_eq!(segment_ids.len(), 1);
        let segment = &graph.segment_slots[segment_ids[0].index].segment;
        assert_eq!(segment.sequence_string(), "ATG");
        assert!(graph
            .left_connection_ids(segment_ids[0])
            .unwrap()
            .is_empty());
    }

    #[test]
    fn test_gfa_clip_to_codons_rejects_unknown_frame() {
        let mut graph = GfaGraph::new();
        graph.push_segment_back(GfaSegment::new("ATG".chars().collect()));

        assert_eq!(graph.clip_to_codons(), Err("Unknown frame".to_string()));
    }

    #[test]
    fn test_gfa_number_of_variants_counts_terminal_paths() {
        let mut graph = GfaGraph::new();
        let left = graph.push_segment_back(GfaSegment::new("A".chars().collect()));
        let mid = graph.push_segment_back(GfaSegment::new("C".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("G".chars().collect()));
        graph.link_segment_refs(&left, &mid);
        graph.link_segment_refs(&left, &right);

        assert_eq!(graph.number_of_variants(), VarNum::new(2));
    }

    #[test]
    fn test_gfa_left_branch_segments_requires_closed_inlets() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["A", "C", "G", "T"]
            .into_iter()
            .map(|base| graph.push_segment_back(GfaSegment::new(base.chars().collect())))
            .collect();
        let ids = segments
            .iter()
            .map(|segment| graph.gfa_segment_id(segment).unwrap())
            .collect::<Vec<_>>();
        graph.link_segment_refs(&segments[0], &segments[2]);
        graph.link_segment_refs(&segments[1], &segments[2]);

        assert_eq!(
            graph.left_branch_segment_ids(ids[2]),
            BTreeSet::from([ids[0], ids[1], ids[2]])
        );

        graph.link_segment_refs(&segments[1], &segments[3]);
        assert!(graph.left_branch_segment_ids(ids[2]).is_empty());
    }

    #[test]
    fn test_gfa_right_branch_segments_requires_closed_inlets() {
        let mut graph = GfaGraph::new();
        let segments: Vec<_> = ["A", "C", "G", "T"]
            .into_iter()
            .map(|base| graph.push_segment_back(GfaSegment::new(base.chars().collect())))
            .collect();
        let ids = segments
            .iter()
            .map(|segment| graph.gfa_segment_id(segment).unwrap())
            .collect::<Vec<_>>();
        graph.link_segment_refs(&segments[0], &segments[1]);
        graph.link_segment_refs(&segments[0], &segments[2]);

        assert_eq!(
            graph.right_branch_segment_ids(ids[0]),
            BTreeSet::from([ids[0], ids[1], ids[2]])
        );

        graph.link_segment_refs(&segments[3], &segments[2]);
        assert!(graph.right_branch_segment_ids(ids[0]).is_empty());
    }

    #[test]
    fn test_gfa_collaps_free_ends_collapses_left_prefix() {
        let mut graph = GfaGraph {
            kmer_len: 2,
            ..GfaGraph::new()
        };
        let first_id = graph.push_segment_back_id(GfaSegment::new("AAC".chars().collect()));
        let second_id = graph.push_segment_back_id(GfaSegment::new("AAG".chars().collect()));
        graph.segment_slots[first_id.index].group = 7;
        graph.segment_slots[first_id.index].segment.group = 7;
        graph.segment_slots[second_id.index].group = 7;
        graph.segment_slots[second_id.index].segment.group = 7;

        assert_eq!(graph.collaps_free_ends(), 1);

        let segments = graph.segment_ids_in_order();
        assert_eq!(
            graph.segment_sequence_string(segments[0]).as_deref(),
            Some("AC")
        );
        assert_eq!(
            graph.segment_sequence_string(segments[1]).as_deref(),
            Some("AG")
        );
        assert_eq!(
            graph.segment_sequence_string(segments[2]).as_deref(),
            Some("A")
        );
        assert_eq!(graph.segment_group(segments[2]), Some(7));
        assert!(graph
            .right_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
        assert!(graph
            .right_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[1]));
        assert!(graph
            .left_connection_ids(segments[0])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(graph
            .left_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
    }

    #[test]
    fn test_gfa_collaps_free_ends_collapses_right_suffix() {
        let mut graph = GfaGraph {
            kmer_len: 2,
            ..GfaGraph::new()
        };
        let first_id = graph.push_segment_back_id(GfaSegment::new("CAA".chars().collect()));
        let second_id = graph.push_segment_back_id(GfaSegment::new("GAA".chars().collect()));
        graph.segment_slots[first_id.index].group = 5;
        graph.segment_slots[first_id.index].segment.group = 5;
        graph.segment_slots[second_id.index].group = 5;
        graph.segment_slots[second_id.index].segment.group = 5;

        assert_eq!(graph.collaps_free_ends(), 1);

        let segments = graph.segment_ids_in_order();
        assert_eq!(
            graph.segment_sequence_string(segments[0]).as_deref(),
            Some("CA")
        );
        assert_eq!(
            graph.segment_sequence_string(segments[1]).as_deref(),
            Some("GA")
        );
        assert_eq!(
            graph.segment_sequence_string(segments[2]).as_deref(),
            Some("A")
        );
        assert_eq!(graph.segment_group(segments[2]), Some(5));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[1]));
        assert!(graph
            .right_connection_ids(segments[0])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
        assert!(graph
            .right_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[2]));
    }

    #[test]
    fn test_gfa_translate_to_aa_matches_cpp_left_fork_frame_reset() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("ATG", 2), ("TGG", 3), ("GGC", 5), ("GCT", 7)]);
        let mut graph = GfaGraph {
            kmer_len: 9,
            ..GfaGraph::new()
        };
        let segment = graph.push_segment_back(GfaSegment::new("AATGGCTT".chars().collect()));
        let segment_id = graph.gfa_segment_id(&segment).expect("registered segment");
        {
            let mut segment_guard = segment.lock().expect("GFA segment mutex poisoned");
            segment_guard.frame = 2;
            segment_guard.left_connections.push_front(Weak::new());
            segment_guard.left_connections.push_front(Weak::new());
        }
        graph.sync_segment_slot_payload_cache_from_ref(segment_id);

        graph.translate_to_aa(&code, &dbg);

        assert!(graph.is_aa);
        assert_eq!(graph.kmer_len, 3);
        // C++ resets m_frame before testing the left-fork frame condition, so
        // this path is translated without first clipping the left overhang.
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "NG");
        assert_eq!(segment.frame, -1);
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
            graph.push_segment_back_id(GfaSegment::new(seq.chars().collect()));
        }
        let segments = graph.segment_ids_in_order();
        graph.segment_slots[segments[0].index].frame = 0;
        graph.segment_slots[segments[0].index].segment.frame = 0;
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);

        graph.translate_to_aa(&code, &dbg);

        let sequences: Vec<String> = graph
            .segment_ids_in_order()
            .iter()
            .map(|id| graph.segment_sequence_string(*id).unwrap())
            .collect();
        assert_eq!(sequences, vec!["K", "S", "W"]);
        let segments = graph.segment_ids_in_order();
        assert_eq!(graph.right_connection_ids(segments[0]).unwrap().len(), 2);
        assert!(graph
            .left_connection_ids(segments[1])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
        assert!(graph
            .left_connection_ids(segments[2])
            .unwrap()
            .iter()
            .any(|segment| *segment == segments[0]));
    }

    #[test]
    fn test_gfa_translate_to_aa_folds_nucleotide_kmer_evidence() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("ATG", 2), ("TGG", 3), ("GGC", 5), ("GCT", 7)]);
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        let segment = graph.push_segment_back(GfaSegment::new("ATGGCT".chars().collect()));

        graph.translate_to_aa(&code, &dbg);

        assert!(graph.is_aa);
        assert_eq!(graph.kmer_len, 1);
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "MA");
        assert_eq!(segment.left_kmers[0], vec!["GGC", "TGG", "ATG"]);
        assert_eq!(segment.right_kmers[0], vec!["ATG"]);
        assert_eq!(segment.left_kmers[1], vec!["GCT"]);
        assert_eq!(segment.right_kmers[1], vec!["GCT", "GGC", "TGG"]);
        assert_eq!(segment.kmer_count, 25);
        assert_eq!(segment.left_kmer_count, 0);
        assert_eq!(segment.right_kmer_count, 0);
    }

    #[test]
    fn test_gfa_translate_to_aa_preserves_duplicate_nucleotide_evidence() {
        let code = GeneticCode::new(1).unwrap();
        let dbg = FakeDbGraph::new(3, [("AAA", 2)]);
        let mut graph = GfaGraph {
            kmer_len: 3,
            ..GfaGraph::new()
        };
        let segment = graph.push_segment_back(GfaSegment::new("AAAAAA".chars().collect()));

        graph.translate_to_aa(&code, &dbg);

        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "KK");
        assert_eq!(segment.left_kmers[0], vec!["AAA", "AAA", "AAA"]);
        assert_eq!(segment.right_kmers[1], vec!["AAA", "AAA", "AAA"]);
    }

    #[test]
    fn test_gfa_translate_to_aa_coverage_uses_graph_kmer_precision() {
        let code = GeneticCode::new(1).unwrap();
        let nucleotide_kmer = "A".repeat(33);
        let dbg = FakeDbGraph::new(33, [(nucleotide_kmer.as_str(), 13)]);
        let mut graph = GfaGraph {
            kmer_len: 33,
            ..GfaGraph::new()
        };
        let segment = graph.push_segment_back(GfaSegment::new(nucleotide_kmer.chars().collect()));

        graph.translate_to_aa(&code, &dbg);

        assert!(graph.is_aa);
        assert_eq!(graph.kmer_len, 11);
        let segment = segment.lock().expect("GFA segment mutex poisoned");
        assert_eq!(segment.sequence_string(), "K".repeat(11));
        assert_eq!(segment.left_kmers[0].len(), 1);
        assert_eq!(segment.right_kmers[10].len(), 1);
        let first_left = segment.left_kmers[0].to_evidence_vec();
        assert!(first_left[0].to_kmer_n::<2>().is_some());
        assert_eq!(first_left[0].to_kmer_n::<1>(), None);
        assert_eq!(segment.kmer_count, 26);
    }

    #[test]
    fn test_gfa_print_gfa_uses_saute_segment_ids_and_links() {
        let mut graph = GfaGraph::new_with_target("target1".to_string(), 3);
        let left = graph.push_segment_back(GfaSegment::new("AAA".chars().collect()));
        let right = graph.push_segment_back(GfaSegment::new("CCC".chars().collect()));
        {
            let mut left = left.lock().expect("GFA segment mutex poisoned");
            left.group = 7;
            left.num = 11;
            left.kmer_count = 12;
        }
        {
            let mut right = right.lock().expect("GFA segment mutex poisoned");
            right.group = 7;
            right.num = 12;
            right.kmer_count = 9;
        }
        let left_id = graph.gfa_segment_id(&left).unwrap();
        let right_id = graph.gfa_segment_id(&right).unwrap();
        graph.sync_segment_slot_payload_cache_from_ref(left_id);
        graph.sync_segment_slot_payload_cache_from_ref(right_id);
        graph.link_segment_refs(&left, &right);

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
            graph.push_segment_back_id(segment);
        }
        let segments = graph.segment_ids_in_order();
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.link_segment_ids(segments[2], segments[3]);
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

        assert!(
            out.contains(">Contig_target1:3:1:2:20\nAAACCCGGG\n"),
            "{out}"
        );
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
            graph.push_segment_back_id(segment);
        }
        let segments = graph.segment_ids_in_order();
        graph.segment_slots[segments[0].index].left_kmer_count = 7;
        graph.segment_slots[segments[0].index]
            .segment
            .left_kmer_count = 7;
        graph.segment_slots[segments[3].index].right_kmer_count = 7;
        graph.segment_slots[segments[3].index]
            .segment
            .right_kmer_count = 7;
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.link_segment_ids(segments[2], segments[3]);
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
            graph.push_segment_back_id(segment);
        }
        let segments = graph.segment_ids_in_order();
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[1], segments[3]);
        graph.link_segment_ids(segments[2], segments[3]);
        graph.link_segment_ids(segments[4], segments[2]);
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
            graph.push_segment_back_id(segment);
        }
        let segments = graph.segment_ids_in_order();
        graph.link_segment_ids(segments[0], segments[1]);
        graph.link_segment_ids(segments[0], segments[2]);
        graph.link_segment_ids(segments[0], segments[3]);
        graph.link_segment_ids(segments[1], segments[4]);
        graph.link_segment_ids(segments[2], segments[4]);
        graph.link_segment_ids(segments[3], segments[4]);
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
