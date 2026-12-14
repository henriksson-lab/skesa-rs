//! NCBI gfa_connector.cpp and the Spider specialization in gfa.hpp.

use super::*;
use crate::db_graph::SortedDbGraph;
use crate::graph_digger::get_spider_successors;
use crate::guided_assembly::GuidedAssembler;
use crate::kmer::MAX_KMER;
use crate::output::StdioOutput;
use crate::reads_getter::{clip_adapters_hash_counter_with_output, ReadsGetter};
use rayon::prelude::*;
use std::io::{BufRead, BufReader};
use std::path::Path;

/// Graph construction, end extension, and read-filter settings.
#[derive(Clone, Debug)]
pub struct ConnectorConfig {
    pub kmer: Option<usize>,
    pub cores: usize,
    pub estimated_kmers: usize,
    pub skip_bloom: bool,
    pub paired: bool,
    pub vector_percent: f64,
    pub min_count: usize,
    pub fraction: f64,
    pub entropy: f64,
    pub ext_len: usize,
    pub not_aligned_len: usize,
    pub not_aligned_count: usize,
    pub aligned_count: usize,
    pub max_path: usize,
    pub no_reads: bool,
    pub no_pairs: bool,
    pub contig_color: String,
    pub connector_color: String,
}

impl Default for ConnectorConfig {
    fn default() -> Self {
        Self {
            kmer: None,
            cores: std::thread::available_parallelism().map_or(1, usize::from),
            estimated_kmers: 100_000_000,
            skip_bloom: false,
            paired: false,
            vector_percent: 0.05,
            min_count: 2,
            fraction: 0.1,
            entropy: 0.51,
            ext_len: 2000,
            not_aligned_len: 10,
            not_aligned_count: 3,
            aligned_count: 2,
            max_path: 1000,
            no_reads: false,
            no_pairs: false,
            contig_color: "Purple".into(),
            connector_color: "Lime Green".into(),
        }
    }
}

struct ConnectorGraph {
    kmers: KmerCount,
    bins: crate::histogram::Bins,
    stranded: bool,
    max_kmer: Kmer,
}

impl ConnectorGraph {
    fn build(reads: &[ReadPair], k: usize, config: &ConnectorConfig) -> Result<Self, String> {
        let hash = crate::kmer_counter::count_kmers_with_ncores(
            reads,
            k,
            config.min_count,
            config.estimated_kmers,
            true,
            config.skip_bloom,
            config.cores,
        );
        let mut kmers = KmerCount::new(k);
        hash.for_each_raw(|words, data| {
            let mut kmer = Kmer::zero(k);
            kmer.copy_words_from(words);
            kmers.push_back(&kmer, data);
        });
        drop(hash);
        if kmers.size() == 0 {
            return Err(format!(
                "Not enough quality reads which are at least {k}bp long"
            ));
        }
        kmers.sort();
        kmers.build_graph_index();
        crate::sorted_counter::get_branches_with_output(&mut kmers, k, &StdioOutput);
        let bins = crate::sorted_counter::get_bins(&kmers);
        Ok(Self {
            kmers,
            bins,
            stranded: true,
            max_kmer: Kmer::from_kmer_str(&"G".repeat(k)),
        })
    }

    fn load(path: &Path) -> Result<Self, String> {
        let file = std::fs::File::open(path)
            .map_err(|error| format!("Can't open file {}: {error}", path.display()))?;
        let (mut kmers, bins, stranded) =
            crate::graph_io::read_hash_graph_count(&mut BufReader::new(file))
                .map_err(|error| format!("Can't read graph {}: {error}", path.display()))?;
        kmers.build_graph_index();
        eprintln!("Loaded hash graph for kmer: {}", kmers.kmer_len());
        let max_kmer = Kmer::from_kmer_str(&"G".repeat(kmers.kmer_len()));
        Ok(Self {
            kmers,
            bins,
            stranded,
            max_kmer,
        })
    }

    fn as_dbg(&self) -> SortedDbGraph<'_> {
        SortedDbGraph::new(&self.kmers, &self.bins, self.stranded, 0.0)
    }

    fn successors(
        &self,
        node: &Kmer,
        fraction: f64,
    ) -> Vec<crate::graph_digger::SuccessorCandidate> {
        get_spider_successors(&self.kmers, node, &self.max_kmer, fraction, self.stranded)
    }
}

fn read_contigs(reader: impl BufRead, k: usize) -> Result<BTreeMap<String, String>, String> {
    let mut contigs = BTreeMap::new();
    let mut record: Option<(String, String)> = None;
    for line in reader.lines() {
        let line = line.map_err(|error| format!("Error in reading contigs: {error}"))?;
        if let Some(header) = line.strip_prefix('>') {
            if let Some((name, seq)) = record.take() {
                if seq.len() > 2 * k {
                    contigs.insert(name, seq);
                }
            }
            let name = header.split([' ', '\t']).next().unwrap_or_default();
            record = Some((name.to_owned(), String::new()));
        } else if let Some((_, seq)) = record.as_mut() {
            if !line
                .bytes()
                .all(|base| b"ACGTYRWSKMDVHBXN-".contains(&base.to_ascii_uppercase()))
            {
                return Err("Invalid sequence in fasta file for contigs".into());
            }
            seq.push_str(&line.to_ascii_uppercase());
        } else if !line.trim().is_empty() {
            return Err("Invalid fasta file format for contigs".into());
        }
    }
    let Some((name, seq)) = record else {
        return Err("Invalid fasta file format for contigs".into());
    };
    if seq.len() > 2 * k {
        contigs.insert(name, seq);
    }
    Ok(contigs)
}

fn end_node(sequence: &str, dbg: &SortedDbGraph<'_>) -> Option<Kmer> {
    if !sequence.bytes().all(|base| b"ACGT".contains(&base)) {
        return None;
    }
    let node = Kmer::from_kmer_str(sequence);
    dbg.get_node(&node).is_valid().then_some(node)
}

type EndMap = BTreeMap<String, [Option<Kmer>; 2]>;

fn find_contig_ends(contigs: &BTreeMap<String, String>, dbg: &SortedDbGraph<'_>) -> EndMap {
    let k = dbg.kmer_len();
    contigs
        .iter()
        .map(|(name, seq)| {
            let right = &seq[seq.len() - k..];
            let left = &seq[..k];
            let r = end_node(right, dbg);
            let l = end_node(left, dbg).map(|node| node.revcomp(k));
            if r.is_none() {
                eprintln!("Rkmer: {right} not in graph");
            }
            if l.is_none() {
                eprintln!("Lkmer: {left} not in graph");
            }
            (name.clone(), [r, l])
        })
        .collect()
}

#[derive(Clone, Copy)]
struct Position {
    segment: GfaSegmentId,
    pos: i32,
}

type Links = HashMap<Kmer, Position>;

fn terminal_kmers(graph: &GfaGraph, id: GfaSegmentId, right: bool) -> Vec<Kmer> {
    terminal_kmer_iter(graph, id, right).collect()
}

fn terminal_kmer_iter(
    graph: &GfaGraph,
    id: GfaSegmentId,
    right: bool,
) -> impl Iterator<Item = Kmer> + '_ {
    let slot = &graph.segment_slots[id.index];
    let row = if right {
        slot.segment.right_kmers.iter().next_back()
    } else {
        slot.segment.left_kmers.iter().next()
    };
    row.into_iter()
        .flatten()
        .map(|node| node.to_kmer(graph.kmer_len))
}

fn append_base(graph: &mut GfaGraph, id: GfaSegmentId, nt: char, node: &Kmer) {
    crate::dispatch_kmer_precision!(graph.kmer_len, |N| {
        graph.push_right_extension_base_n(id, nt, KmerN::<N>::from_runtime(node))
    });
}

fn update_links(graph: &GfaGraph, left: GfaSegmentId, right: GfaSegmentId, links: &mut Links) {
    let k = graph.kmer_len;
    let left_seg = &graph.segment_slots[left.index].segment;
    let right_seg = &graph.segment_slots[right.index].segment;
    let left_len = left_seg.len() as i32;
    let right_len = right_seg.len() as i32;
    for (p, row) in left_seg.right_kmers.iter().enumerate() {
        if let Some(node) = row.into_iter().next() {
            links.insert(
                node.to_kmer(k),
                Position {
                    segment: left,
                    pos: p as i32,
                },
            );
        }
    }
    for (p, row) in left_seg.left_kmers.iter().enumerate() {
        if let Some(node) = row.into_iter().next() {
            links.insert(
                node.to_kmer(k),
                Position {
                    segment: left,
                    pos: p as i32 - left_len,
                },
            );
        }
    }
    for (p, row) in right_seg.right_kmers.iter().enumerate() {
        if let Some(node) = row.into_iter().next() {
            let node = node.to_kmer(k);
            if p as i32 == right_len - 1 {
                if let Some(position) = links.get_mut(&node) {
                    if position.segment == right && position.pos == left_len + right_len - 1 {
                        position.pos = right_len - 1;
                    }
                }
            } else {
                links.insert(
                    node,
                    Position {
                        segment: right,
                        pos: p as i32,
                    },
                );
            }
        }
    }
    for (p, row) in right_seg.left_kmers.iter().enumerate() {
        if let Some(node) = row.into_iter().next() {
            links.insert(
                node.to_kmer(k),
                Position {
                    segment: right,
                    pos: p as i32 - right_len,
                },
            );
        }
    }
}

fn cut_off_left(graph: &mut GfaGraph, dest: Position, links: &mut Links) {
    if dest.pos == 0 {
        return;
    }
    let prefix = graph
        .move_left_prefix_segment_id(dest.segment, dest.pos as usize, 0)
        .expect("connector k-mer endpoint lies in its segment");
    let left = graph.push_segment_front_id(prefix);
    graph.transfer_left_links_ids(dest.segment, left);
    graph.link_segment_ids(left, dest.segment);
    update_links(graph, left, dest.segment, links);
}

fn find_right_kmer_end(graph: &GfaGraph, node: &Kmer, left: Position) -> Option<Position> {
    let len = graph.segment_len_i32(left.segment)?;
    let start = len + left.pos;
    let end = start + graph.kmer_len as i32 - 1;
    if end < len {
        return Some(Position {
            segment: left.segment,
            pos: end,
        });
    }
    let sequence = node.to_kmer_string(graph.kmer_len);
    graph
        .expand_ids(
            left.segment,
            start,
            0,
            graph.kmer_len as i32 - 1,
            usize::MAX,
            false,
        )
        .into_iter()
        .find(|p| graph.id_path_sequence(p).as_deref() == Some(&sequence))
        .map(|p| Position {
            segment: *p.segments.back().unwrap(),
            pos: p.right,
        })
}

fn one_right_step(
    graph: &mut GfaGraph,
    dbg: &ConnectorGraph,
    fraction: f64,
    ends: &BTreeSet<Kmer>,
    initial: &Kmer,
    active: &mut Vec<GfaSegmentId>,
    links: &mut Links,
) -> usize {
    let k = graph.kmer_len;
    let mut total = 0;
    let mut continuing = Vec::new();
    let mut branched = Vec::new();
    for id in active.drain(..) {
        let node = terminal_kmer_iter(graph, id, true).next().unwrap();
        let successors = dbg.successors(&node, fraction);
        total += successors.len();
        if let [successor] = successors.as_slice() {
            append_base(
                graph,
                id,
                crate::model::BIN2NT[successor.nt as usize],
                &successor.kmer,
            );
            continuing.push(id);
        } else if !successors.is_empty() {
            *graph.segment_slots[id.index]
                .segment
                .forks
                .last_mut()
                .unwrap() |= GFA_RIGHT_FORK;
            for successor in successors {
                let branch = graph.push_segment_front_id(GfaSegment::from_bases(Vec::new()));
                append_base(
                    graph,
                    branch,
                    crate::model::BIN2NT[successor.nt as usize],
                    &successor.kmer,
                );
                graph.link_segment_ids(id, branch);
                branched.push(branch);
            }
        }
    }
    branched.reverse();
    branched.extend(continuing);
    branched.retain(|&id| terminal_kmer_iter(graph, id, true).next().as_ref() != Some(initial));
    for &id in &branched {
        let node = terminal_kmer_iter(graph, id, true).next().unwrap();
        if dbg.successors(&node.revcomp(k), fraction).len() > 1 {
            let end = graph.segment_len_i32(id).unwrap() - 1;
            let position = end + 1 - k as i32;
            if position >= 0 {
                graph.segment_slots[id.index].segment.forks[position as usize] |= GFA_LEFT_FORK;
            } else {
                let sequence = node.to_kmer_string(k);
                for path in graph.expand_ids(id, end, k as i32 - 1, 0, usize::MAX, false) {
                    if graph.id_path_sequence(&path).as_deref() == Some(&sequence) {
                        let head = path.segments.front().unwrap();
                        graph.segment_slots[head.index].segment.forks[path.left as usize] |=
                            GFA_LEFT_FORK;
                    }
                }
            }
        }
    }

    for id in branched {
        let node = terminal_kmer_iter(graph, id, true).next().unwrap();
        let pos = graph.segment_len_i32(id).unwrap() - 1;
        if let Some(mut dest) = links.get(&node).copied() {
            if dest.pos < 0 {
                let Some(endpoint) = find_right_kmer_end(graph, &node, dest) else {
                    continue;
                };
                dest = endpoint;
            }
            cut_off_left(graph, dest, links);
            let slot = &mut graph.segment_slots[id.index];
            slot.segment.pop_back_base_row();
            slot.refresh_payload_cache();
            if slot.segment.is_empty() {
                graph.transfer_left_links_ids(id, dest.segment);
                graph.remove_segment_id(id);
            } else {
                graph.link_segment_ids(id, dest.segment);
            }
        } else {
            let rev = node.revcomp(k);
            links.insert(node, Position { segment: id, pos });
            if &rev == initial || !ends.contains(&rev) {
                active.push(id);
            }
        }
    }
    total
}

fn trim_endpoint_forks(graph: &mut GfaGraph, initial: &Kmer, ends: &BTreeSet<Kmer>) {
    let k = graph.kmer_len as i32;
    for id in graph.segment_ids_in_order() {
        if graph.left_connection_ids(id).unwrap().is_empty()
            && terminal_kmers(graph, id, false).contains(initial)
        {
            for path in graph.expand_ids(id, 0, 0, 2 * (k - 1), usize::MAX, false) {
                for (&left, &right) in path.segments.iter().zip(path.segments.iter().skip(1)) {
                    for other in graph.left_connection_ids(right).unwrap().clone() {
                        if other != left {
                            graph.unlink_segment_ids(other, right);
                        }
                    }
                }
            }
        }
        if graph.right_connection_ids(id).unwrap().is_empty()
            && terminal_kmers(graph, id, true)
                .first()
                .is_some_and(|node| ends.contains(&node.revcomp(k as usize)))
        {
            let end = graph.segment_len_i32(id).unwrap() - 1;
            for path in graph.expand_ids(id, end, k - 1, 0, usize::MAX, false) {
                for (&right, &left) in path
                    .segments
                    .iter()
                    .rev()
                    .zip(path.segments.iter().rev().skip(1))
                {
                    for other in graph.right_connection_ids(left).unwrap().clone() {
                        if other != right {
                            graph.unlink_segment_ids(left, other);
                        }
                    }
                }
            }
        }
    }
}

fn reachable_from_ends(
    graph: &GfaGraph,
    ends: &BTreeSet<Kmer>,
    right: bool,
) -> BTreeSet<GfaSegmentId> {
    let mut reachable = BTreeSet::new();
    let mut pending = Vec::new();
    for id in graph.segment_ids_in_order() {
        let links = if right {
            graph.right_connection_ids(id)
        } else {
            graph.left_connection_ids(id)
        };
        if links.unwrap().is_empty()
            && terminal_kmers(graph, id, right).into_iter().any(|node| {
                ends.contains(&if right {
                    node.revcomp(graph.kmer_len)
                } else {
                    node
                })
            })
        {
            reachable.insert(id);
            pending.push(id);
        }
    }
    while let Some(id) = pending.pop() {
        let links = if right {
            graph.left_connection_ids(id)
        } else {
            graph.right_connection_ids(id)
        };
        for &next in links.unwrap() {
            if reachable.insert(next) {
                pending.push(next);
            }
        }
    }
    reachable
}

fn remove_loose_ends(graph: &mut GfaGraph, ends: &BTreeSet<Kmer>) -> bool {
    let left = reachable_from_ends(graph, ends, false);
    let right = reachable_from_ends(graph, ends, true);
    let remove = graph
        .segment_ids_in_order()
        .into_iter()
        .filter(|id| !left.contains(id) || !right.contains(id))
        .collect::<Vec<_>>();
    for &id in &remove {
        graph.remove_segment_id(id);
    }
    !remove.is_empty()
}

fn detect_cycles(graph: &mut GfaGraph) {
    for id in graph.segment_ids_in_order() {
        if graph.left_connection_ids(id).unwrap().is_empty()
            || graph.right_connection_ids(id).unwrap().is_empty()
        {
            continue;
        }
        let mut visited = BTreeSet::new();
        let mut pending = vec![id];
        while let Some(current) = pending.pop() {
            if !visited.insert(current) {
                continue;
            }
            let next = graph.right_connection_ids(current).unwrap();
            if next.contains(&id) {
                let slot = &mut graph.segment_slots[id.index];
                slot.segment.cyclical = true;
                slot.refresh_payload_cache();
                break;
            }
            pending.extend(next);
        }
    }
}

fn connect_one_end(
    dbg: &ConnectorGraph,
    config: &ConnectorConfig,
    ends: &BTreeSet<Kmer>,
    name: String,
    initial: &Kmer,
) -> Option<GfaGraph> {
    let k = dbg.kmers.kmer_len();
    let mut graph = GfaGraph::new_with_target(name, k);
    let mut segment = GfaSegment::from_bases(initial.to_kmer_string(k).into_bytes());
    segment.left_kmers[0].push(GfaKmerEvidence::from_kmer(*initial));
    segment.right_kmers[k - 1].push(GfaKmerEvidence::from_kmer(*initial));
    let first = graph.push_segment_front_id(segment);
    let mut links = HashMap::from([(
        *initial,
        Position {
            segment: first,
            pos: k as i32 - 1,
        },
    )]);
    let mut active = vec![first];
    let mut total = 0;
    for _ in 0..config.ext_len {
        if active.is_empty() || total >= config.ext_len.saturating_mul(100) {
            break;
        }
        total += one_right_step(
            &mut graph,
            dbg,
            config.fraction,
            ends,
            initial,
            &mut active,
            &mut links,
        );
    }
    trim_endpoint_forks(&mut graph, initial, ends);
    remove_loose_ends(&mut graph, ends);
    if graph.is_empty() {
        return None;
    }
    graph.generate_kmers(&dbg.as_dbg());
    detect_cycles(&mut graph);
    Some(graph)
}

fn endpoint_rows(graph: &GfaGraph) -> impl Iterator<Item = (GfaSegmentId, bool)> + '_ {
    graph
        .segment_ids_in_order()
        .into_iter()
        .flat_map(move |id| {
            // The connector indexes the right end first when a segment has both.
            [true, false].into_iter().filter_map(move |right| {
                let connections = if right {
                    graph.right_connection_ids(id)
                } else {
                    graph.left_connection_ids(id)
                };
                connections.unwrap().is_empty().then_some((id, right))
            })
        })
}

fn update_end_kmers(
    graph: &mut GfaGraph,
    ends: &BTreeSet<Kmer>,
    dbg: &SortedDbGraph<'_>,
) -> BTreeSet<Kmer> {
    let k = graph.kmer_len;
    let endpoints = endpoint_rows(graph).collect::<Vec<_>>();
    let mut retained = BTreeSet::new();
    for (id, right) in endpoints {
        let start = if right {
            graph.segment_len_i32(id).unwrap() - 1
        } else {
            0
        };
        let (left, forward) = if right {
            (k as i32 - 1, 0)
        } else {
            (0, k as i32 - 1)
        };
        let mut kmers = Vec::new();
        for path in graph.expand_ids(id, start, left, forward, usize::MAX, false) {
            if path.length() as usize == k {
                if let Some(node) = graph
                    .id_path_sequence(&path)
                    .and_then(|s| end_node(&s, dbg))
                {
                    if !kmers.contains(&node) {
                        kmers.push(node);
                    }
                }
            }
        }
        let segment = &mut graph.segment_slots[id.index].segment;
        let row = if right {
            let len = segment.len();
            &mut segment.right_kmers[len - 1]
        } else {
            &mut segment.left_kmers[0]
        };
        *row = GfaKmerRow::default();
        for node in kmers.into_iter().rev() {
            row.push(GfaKmerEvidence::from_kmer(node));
            let outward = if right { node.revcomp(k) } else { node };
            if ends.contains(&outward) {
                retained.insert(outward);
            }
        }
    }
    retained
}

pub(super) fn merge_spider_forks(graph: &mut GfaGraph, ends: &BTreeSet<Kmer>) {
    let kmer_len = graph.kmer_len;
    for (id, right) in endpoint_rows(graph).collect::<Vec<_>>() {
        if terminal_kmers(graph, id, right)
            .into_iter()
            .any(|node| ends.contains(&if right { node.revcomp(kmer_len) } else { node }))
        {
            let seq = &mut graph.segment_slots[id.index].segment.seq;
            let position = if right { seq.len() - 1 } else { 0 };
            seq[position] = 0;
            graph.sync_segment_ref_payload_from_slot(id);
        }
    }
    graph.merge_forks();
    for id in graph.segment_ids_in_order() {
        let segment = &mut graph.segment_slots[id.index].segment;
        if segment.seq.first() == Some(&0) {
            if let Some(node) = (&segment.left_kmers[0]).into_iter().next() {
                segment.seq[0] = node.to_kmer_string(kmer_len).as_bytes()[0];
            }
        }
        let last = segment.len() - 1;
        if segment.seq[last] == 0 {
            if let Some(node) = (&segment.right_kmers[last]).into_iter().next() {
                segment.seq[last] = node.to_kmer_string(kmer_len).as_bytes()[kmer_len - 1];
            }
        }
        graph.sync_segment_ref_payload_from_slot(id);
    }
}

struct Spider {
    graph: GfaGraph,
    ends: BTreeSet<Kmer>,
}

fn generate_spider_kmers(graph: &mut GfaGraph, dbg: &SortedDbGraph<'_>) {
    graph.generate_kmers(dbg);
    // Spider signatures use CKmerHashCount::Index, which discards orientation.
    let mut signature = BTreeSet::new();
    for id in graph.segment_ids_in_order() {
        let segment = &graph.segment_slots[id.index].segment;
        signature.extend(
            segment
                .left_kmers
                .iter()
                .chain(segment.right_kmers.iter())
                .flatten()
                .map(|node| dbg.get_node(&node.to_kmer(graph.kmer_len)))
                .filter(|node| node.is_valid())
                .map(|node| node.index()),
        );
    }
    graph.k_signature = signature.into_iter().collect();
}

fn clean_spiders(
    collection: Vec<GfaGraph>,
    ends: &BTreeSet<Kmer>,
    dbg: &SortedDbGraph<'_>,
) -> Vec<Spider> {
    let mut spiders = Vec::new();
    for mut graph in collection {
        let mut retained = ends.clone();
        while !graph.is_empty() {
            retained = update_end_kmers(&mut graph, &retained, dbg);
            merge_spider_forks(&mut graph, &retained);
            if !remove_loose_ends(&mut graph, &retained) {
                break;
            }
        }
        if graph.is_empty() {
            continue;
        }
        graph.assign_group_number();
        for mut group in graph.split_groups_into() {
            let group_ends = update_end_kmers(&mut group, &retained, dbg);
            if group_ends.len() >= 2 {
                generate_spider_kmers(&mut group, dbg);
                spiders.push(Spider {
                    graph: group,
                    ends: group_ends,
                });
            }
        }
    }
    remove_spider_subgraphs(&mut spiders);
    spiders
}

fn remove_spider_subgraphs(spiders: &mut Vec<Spider>) {
    let mut groups = BTreeMap::<String, i32>::new();
    for spider in spiders.iter_mut() {
        let group = groups.entry(spider.graph.target.clone()).or_default();
        *group += 1;
        spider.graph.enumerate_segments();
        spider.graph.set_group_for_all_segments(*group);
    }
    spiders.sort_by(|left, right| {
        left.graph
            .target
            .cmp(&right.graph.target)
            .then_with(|| right.graph.score.cmp(&left.graph.score))
            .then_with(|| {
                left.graph
                    .sequence_signature()
                    .cmp(&right.graph.sequence_signature())
            })
            .then_with(|| {
                left.graph
                    .connection_sequence_signature()
                    .cmp(&right.graph.connection_sequence_signature())
            })
    });
    let mut index = BTreeMap::<usize, Vec<usize>>::new();
    for (idx, spider) in spiders.iter().enumerate() {
        for &kmer in spider.graph.k_signature() {
            index.entry(kmer).or_default().push(idx);
        }
    }
    let mut erased = BTreeSet::new();
    for (idx, spider) in spiders.iter().enumerate() {
        if let Some(first) = spider.graph.k_signature().first() {
            for &candidate in &index[first] {
                if candidate != idx
                    && !erased.contains(&candidate)
                    && spider.ends.is_subset(&spiders[candidate].ends)
                    && spider.graph.is_subgraph_of(&spiders[candidate].graph)
                {
                    erased.insert(idx);
                    break;
                }
            }
        }
    }
    let mut next = 0;
    spiders.retain(|_| {
        let keep = !erased.contains(&next);
        next += 1;
        keep
    });
}

fn import_segments(
    graph: &mut GfaGraph,
    other: &GfaGraph,
    group: i32,
) -> HashMap<GfaSegmentId, GfaSegmentId> {
    let ids = other.segment_ids_in_order();
    let mut mapping = HashMap::with_capacity(ids.len());
    for id in &ids {
        let mut segment = other.segment_slots[id.index].segment.clone();
        segment.group = group;
        segment.left_connections.clear();
        segment.right_connections.clear();
        segment.copy_of = None;
        mapping.insert(*id, graph.push_segment_back_id(segment));
    }
    for id in ids {
        let slot = &other.segment_slots[id.index];
        let dest = &mut graph.segment_slots[mapping[&id].index];
        dest.left_connections = slot.left_connections.iter().map(|id| mapping[id]).collect();
        dest.right_connections = slot
            .right_connections
            .iter()
            .map(|id| mapping[id])
            .collect();
    }
    graph.sync_segment_ref_links_from_ids_many(mapping.values().copied());
    mapping
}

fn isolate_terminal_base(
    graph: &mut GfaGraph,
    id: GfaSegmentId,
    right: bool,
    group: i32,
) -> GfaSegmentId {
    let length = graph.segment_len_i32(id).unwrap() as usize;
    if length <= 1 {
        return id;
    }
    let (base, evidence) = {
        let slot = &mut graph.segment_slots[id.index];
        let last = slot.segment.len() - 1;
        let values = if right {
            let evidence = slot.segment.right_kmers[last].clone();
            (slot.segment.pop_back_base_row().unwrap(), evidence)
        } else {
            let evidence = slot.segment.left_kmers[0].clone();
            (slot.segment.pop_front_base_row().unwrap(), evidence)
        };
        slot.refresh_payload_cache();
        values
    };
    let mut segment = GfaSegment::new(vec![base]);
    segment.group = group;
    if right {
        segment.right_kmers[0] = evidence;
    } else {
        segment.left_kmers[0] = evidence;
    }
    let inserted = graph.push_segment_front_id(segment);
    if right {
        graph.link_segment_ids(id, inserted);
    } else {
        graph.link_segment_ids(inserted, id);
    }
    inserted
}

fn absorb(spider: &mut Spider, other: &Spider) -> bool {
    let k = spider.graph.kmer_len;
    let mut other_ends = [BTreeMap::new(), BTreeMap::new()];
    for (id, right) in endpoint_rows(&other.graph) {
        for node in terminal_kmers(&other.graph, id, right) {
            let outward = if right { node.revcomp(k) } else { node };
            if other.ends.contains(&outward) {
                other_ends[usize::from(right)].insert(node, id);
            }
        }
    }
    let (mut same, mut opposite) = (0, 0);
    for (id, right) in endpoint_rows(&spider.graph) {
        for node in terminal_kmers(&spider.graph, id, right) {
            if other_ends[usize::from(right)].contains_key(&node) {
                same += 1;
            } else if other_ends[usize::from(!right)].contains_key(&node.revcomp(k)) {
                opposite += 1;
            }
        }
    }
    if same == 0 && opposite == 0 {
        return false;
    }
    let graph = &mut spider.graph;
    if opposite > same {
        graph.reverse_complement();
    }
    let ids = graph.segment_ids_in_order();
    let group = graph.segment_group(ids[0]).unwrap();
    let mapping = import_segments(graph, &other.graph, group);
    for id in ids {
        for right in [false, true] {
            let neighbors = if right {
                graph.right_connection_ids(id)
            } else {
                graph.left_connection_ids(id)
            };
            if !neighbors.unwrap().is_empty() {
                continue;
            }
            let mut here = id;
            for node in terminal_kmers(graph, id, right) {
                let Some(&there) = other_ends[usize::from(right)].get(&node) else {
                    continue;
                };
                let there = mapping[&there];
                if !graph.segment_is_live(there) {
                    continue;
                }
                here = isolate_terminal_base(graph, here, right, group);
                if graph.segment_len_i32(there).unwrap() > 1 {
                    let slot = &mut graph.segment_slots[there.index];
                    if right {
                        slot.segment.pop_back_base_row();
                    } else {
                        slot.segment.pop_front_base_row();
                    }
                    slot.refresh_payload_cache();
                    if right {
                        graph.link_segment_ids(there, here);
                    } else {
                        graph.link_segment_ids(here, there);
                    }
                } else {
                    if right {
                        graph.transfer_left_links_ids(there, here);
                    } else {
                        graph.transfer_right_links_ids(there, here);
                    }
                    graph.remove_segment_id(there);
                }
                if !right {
                    break;
                }
            }
        }
    }
    spider.ends.extend(other.ends.iter().copied());
    merge_spider_forks(graph, &spider.ends);
    graph.enumerate_segments();
    true
}

fn join_spiders(spiders: &mut Vec<Spider>, dbg: &SortedDbGraph<'_>) {
    loop {
        let mut changed = false;
        for i in 0..spiders.len() {
            let mut j = i + 1;
            while j < spiders.len() {
                let (left, right) = spiders.split_at_mut(j);
                if !left[i].ends.is_disjoint(&right[0].ends) && absorb(&mut left[i], &right[0]) {
                    generate_spider_kmers(&mut left[i].graph, dbg);
                    spiders.remove(j);
                    changed = true;
                } else {
                    j += 1;
                }
            }
        }
        if !changed {
            break;
        }
    }
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct Segment {
    spider: usize,
    id: GfaSegmentId,
}

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
struct SegmentEnd {
    segment: Segment,
    right: bool,
}

impl SegmentEnd {
    fn other_end(self, id: GfaSegmentId) -> Self {
        Self {
            segment: Segment { id, ..self.segment },
            right: !self.right,
        }
    }
}

fn print_combined_gfa(
    mut contigs: BTreeMap<String, String>,
    ends: &EndMap,
    mut spiders: Vec<Spider>,
    dbg: &SortedDbGraph<'_>,
    config: &ConnectorConfig,
    mut gfa: &mut dyn Write,
    csv: &mut Option<&mut dyn Write>,
) -> std::io::Result<()> {
    let k = dbg.kmer_len();
    let mut end_segments = BTreeMap::<Kmer, Vec<SegmentEnd>>::new();
    for (spider, state) in spiders.iter().enumerate() {
        for (id, right) in endpoint_rows(&state.graph) {
            for node in terminal_kmers(&state.graph, id, right) {
                let outward = if right { node.revcomp(k) } else { node };
                end_segments.entry(outward).or_default().push(SegmentEnd {
                    segment: Segment { spider, id },
                    right,
                });
            }
        }
    }

    let mut end_counts = BTreeMap::<Kmer, usize>::new();
    for node in ends.values().flatten().flatten() {
        *end_counts.entry(*node).or_default() += 1;
    }
    let mut erased = BTreeSet::new();
    let mut segment_links = BTreeMap::<SegmentEnd, Vec<(&str, bool)>>::new();
    for (name, seq) in &mut contigs {
        let (name, nodes) = ends.get_key_value(name).unwrap();
        for (side, node) in nodes.iter().enumerate() {
            let Some(node) = node else { continue };
            let Some(segments) = end_segments.get(node) else {
                continue;
            };
            let right = side == 0;
            if segments.len() > 1 || end_counts[node] > 1 {
                if right {
                    seq.truncate(seq.len() - k);
                } else {
                    seq.drain(..k);
                }
            } else {
                let end = segments[0];
                let segment = end.segment;
                let graph = &spiders[segment.spider].graph;
                let segment_seq = if erased.contains(&segment) {
                    String::new()
                } else {
                    graph.segment_sequence_string(segment.id).unwrap()
                };
                if segment_seq.len() <= k {
                    let trim = k - segment_seq.len();
                    if right {
                        seq.truncate(seq.len() - trim);
                    } else {
                        seq.drain(..trim);
                    }
                } else {
                    let fragment = if end.right {
                        &segment_seq[..segment_seq.len() - k]
                    } else {
                        &segment_seq[k..]
                    };
                    let replacement = if right == end.right {
                        reverse_complement_string(fragment)
                    } else {
                        fragment.to_owned()
                    };
                    if right {
                        seq.push_str(&replacement);
                    } else {
                        seq.insert_str(0, &replacement);
                    }
                }
                erased.insert(segment);
            }
            for &end in segments {
                segment_links.entry(end).or_default().push((name, right));
            }
        }
    }

    for (name, seq) in &contigs {
        let mut holder = crate::read_holder::ReadHolder::new(false);
        holder.push_back_connector_contig(seq);
        let mut kmers = holder.kmer_iter(k);
        let mut count = 0_u64;
        while kmers != holder.kmer_end() {
            count += dbg.abundance(&dbg.get_node(&kmers.get())) as u64;
            kmers.advance();
        }
        writeln!(gfa, "S\t{name}\t{seq}\tKC:i:{count}")?;
        for (side, node) in ends[name].iter().enumerate() {
            let Some(node) = node else { continue };
            let Some(segments) = end_segments.get(node) else {
                continue;
            };
            let direction = if side == 0 { '+' } else { '-' };
            for &end in segments {
                let segment = end.segment;
                let graph = &spiders[segment.spider].graph;
                let mut live = Vec::new();
                let mut dead = Vec::new();
                if erased.contains(&segment) {
                    dead.push(segment.id);
                    let neighbors = if end.right {
                        graph.left_connection_ids(segment.id)
                    } else {
                        graph.right_connection_ids(segment.id)
                    };
                    for &id in neighbors.unwrap() {
                        if erased.contains(&Segment { id, ..segment }) {
                            dead.push(id);
                        } else {
                            live.push(id);
                        }
                    }
                } else {
                    live.push(segment.id);
                }
                let target_direction = if end.right { '-' } else { '+' };
                for id in live {
                    let target = graph.seg_id_by_id(id).unwrap();
                    writeln!(
                        gfa,
                        "L\t{name}\t{direction}\t{target}\t{target_direction}\t0M"
                    )?;
                }
                for id in dead {
                    if let Some(links) = segment_links.get(&end.other_end(id)) {
                        for &(target, right) in links {
                            let target_direction = if right { '-' } else { '+' };
                            writeln!(
                                gfa,
                                "L\t{name}\t{direction}\t{target}\t{target_direction}\t0M"
                            )?;
                        }
                    }
                }
            }
        }
    }

    for segment in erased {
        spiders[segment.spider].graph.remove_segment_id(segment.id);
    }
    for spider in &spiders {
        spider.graph.print_gfa(&mut gfa)?;
    }
    gfa.flush()?;

    if let Some(csv) = csv {
        writeln!(csv, "Name,Color")?;
        for name in contigs.keys() {
            writeln!(csv, "{name},{}", config.contig_color)?;
        }
        for spider in &spiders {
            for id in spider.graph.segment_ids_in_order() {
                let name = spider.graph.seg_id_by_id(id).unwrap();
                writeln!(csv, "{name},{}", config.connector_color)?;
            }
        }
        csv.flush()?;
    }
    Ok(())
}

/// Connect the supplied FASTA contigs using file-based reads or a saved
/// upstream hash graph. Emits GFA and, optionally, the connector color table.
pub fn connect_contigs(
    read_files: &[String],
    contig_file: &Path,
    graph_file: Option<&Path>,
    config: &ConnectorConfig,
    gfa: &mut dyn Write,
    csv: Option<&mut dyn Write>,
) -> Result<(), String> {
    let needs_reads =
        config.kmer.is_none() || graph_file.is_none() || !config.no_reads || !config.no_pairs;
    let mut reads = Vec::new();
    if needs_reads {
        if read_files.is_empty() {
            return Err("Provide some input reads".into());
        }
        let mut inputs = read_files.to_vec();
        inputs.sort();
        inputs.dedup();
        if inputs.len() != read_files.len() {
            eprintln!("WARNING: duplicate input entries were removed from reads file list");
        }
        let mut getter = ReadsGetter::new_with_ncores(&inputs, config.paired, config.cores.max(1))?;
        reads.append(getter.reads_mut());
    }
    let db = prepare_graph(&mut reads, graph_file, config)?;
    let file = std::fs::File::open(contig_file)
        .map_err(|error| format!("Can't open file {}: {error}", contig_file.display()))?;
    connect_with_graph(reads, BufReader::new(file), db, config, gfa, csv)
}

/// Connect contigs from packed reads and a FASTA stream, such as a byte slice.
/// The function builds the graph and can write GFA and CSV directly into buffers.
pub fn connect_contigs_from_reads(
    mut reads: Vec<ReadPair>,
    contigs: impl BufRead,
    config: &ConnectorConfig,
    gfa: &mut dyn Write,
    csv: Option<&mut dyn Write>,
) -> Result<(), String> {
    let db = prepare_graph(&mut reads, None, config)?;
    connect_with_graph(reads, contigs, db, config, gfa, csv)
}

fn prepare_graph(
    reads: &mut [ReadPair],
    graph_file: Option<&Path>,
    config: &ConnectorConfig,
) -> Result<ConnectorGraph, String> {
    if !reads.is_empty() {
        clip_adapters_hash_counter_with_output(
            reads,
            config.vector_percent,
            15,
            config.estimated_kmers,
            config.skip_bloom,
            config.cores.max(1),
            &StdioOutput,
        );
    }

    let k = if let Some(k) = config.kmer {
        k
    } else {
        let total: usize = reads
            .iter()
            .map(|r| r[0].total_seq() + r[1].total_seq())
            .sum();
        let count: usize = reads
            .iter()
            .map(|r| r[0].read_num() + r[1].read_num())
            .sum();
        if count == 0 {
            return Err("No valid reads available for assembly".into());
        }
        let read_len = (total as f64 / count as f64).round() as usize;
        let k = (read_len / 2).saturating_sub(usize::from((read_len / 2).is_multiple_of(2)));
        eprintln!("Read length: {read_len} Kmer: {k}");
        k
    };
    if k == 0 || k > MAX_KMER || k.is_multiple_of(2) {
        return Err(format!(
            "Kmer must be a positive odd number no greater than {MAX_KMER}"
        ));
    }

    match graph_file {
        Some(path) => ConnectorGraph::load(path),
        None => ConnectorGraph::build(reads, k, config),
    }
}

fn connect_with_graph(
    mut reads: Vec<ReadPair>,
    contigs: impl BufRead,
    db: ConnectorGraph,
    config: &ConnectorConfig,
    gfa: &mut dyn Write,
    mut csv: Option<&mut dyn Write>,
) -> Result<(), String> {
    let dbg = db.as_dbg();
    let contigs = read_contigs(contigs, dbg.kmer_len())?;
    eprintln!("Contigs: {}", contigs.len());
    let by_contig = find_contig_ends(&contigs, &dbg);
    let ends = by_contig
        .values()
        .flatten()
        .flatten()
        .copied()
        .collect::<BTreeSet<_>>();
    let jobs = by_contig
        .iter()
        .flat_map(|(name, nodes)| {
            ["3p", "5p"]
                .into_iter()
                .zip(nodes)
                .filter_map(move |(side, node)| {
                    node.as_ref().map(|node| (format!("{name}:{side}"), node))
                })
        })
        .collect::<Vec<_>>();
    let mut initial = jobs
        .into_par_iter()
        .filter_map(|(name, node)| connect_one_end(&db, config, &ends, name, node))
        .collect::<Vec<_>>();
    GuidedAssembler::sort_collection(&mut initial);

    if !initial.is_empty() && (!config.no_reads || !config.no_pairs) {
        let mut cleaner = GraphCleaner::new_with_graph(
            &mut initial,
            &db.kmers,
            &mut reads,
            dbg.kmer_len(),
            config.fraction,
            config.entropy,
            config.no_reads,
            config.no_pairs,
            config.cores.max(1),
        );
        cleaner.spider_ends = Some(&ends);
        initial = cleaner.align_colored_graphs(
            initial,
            &reads,
            &BTreeMap::new(),
            config.max_path,
            config.not_aligned_len,
            config.not_aligned_count,
            config.aligned_count,
        );
    }

    let mut spiders = clean_spiders(initial, &ends, &dbg);
    join_spiders(&mut spiders, &dbg);
    print_combined_gfa(contigs, &by_contig, spiders, &dbg, config, gfa, &mut csv)
        .map_err(|error| error.to_string())
}
