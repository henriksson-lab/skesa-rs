/// FASTA/FASTQ reader that loads reads into ReadHolder containers.
///
/// Port of SKESA's CReadsGetter from readsgetter.hpp.
/// Uses flate2 for gzip decompression.
///
/// Key behaviors:
/// - Extracts the longest unambiguous (ACGT-only) subsequence from each read
/// - Supports paired reads (interleaved or comma-separated file pairs)
/// - Auto-detects gzip compression
/// - Stores reads in list<[ReadHolder; 2]> where [0]=paired, [1]=unpaired
use std::borrow::Cow;
use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};

use flate2::read::GzDecoder;

use crate::kmer::{KmerN, KmerNHashMap};
use crate::output::{RunOutput, StdioOutput};
use crate::read_holder::{ReadHolder, StringIterator};

/// A set of reads from one input source: [paired, unpaired]
pub type ReadPair = [ReadHolder; 2];

type AdapterKmerMap = KmerNHashMap<1, u32>;

/// Check if a file is gzip compressed by looking at magic bytes
fn is_gzipped(path: &str) -> bool {
    if path == "-" {
        return false;
    }
    if let Ok(mut f) = File::open(path) {
        let mut buf = [0u8; 2];
        if f.read_exact(&mut buf).is_ok() {
            return buf[0] == 0x1f && buf[1] == 0x8b;
        }
    }
    false
}

/// Find the longest contiguous substring of ACGT characters
fn longest_unambiguous(seq: &str) -> &str {
    let bytes = seq.as_bytes();
    let mut best_start = 0;
    let mut best_len = 0;
    let mut cur_start = 0;

    for (i, &b) in bytes.iter().enumerate() {
        match b {
            b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't' => {
                let cur_len = i - cur_start + 1;
                if cur_len > best_len {
                    best_start = cur_start;
                    best_len = cur_len;
                }
            }
            _ => {
                cur_start = i + 1;
            }
        }
    }

    &seq[best_start..best_start + best_len]
}

fn validate_read_symbols(seq: &str) -> Result<(), String> {
    if let Some(position) = seq.bytes().position(|base| {
        !matches!(
            base.to_ascii_uppercase(),
            b'A' | b'C'
                | b'G'
                | b'T'
                | b'Y'
                | b'R'
                | b'W'
                | b'S'
                | b'K'
                | b'M'
                | b'D'
                | b'V'
                | b'H'
                | b'B'
                | b'X'
                | b'N'
                | b'-'
        )
    }) {
        let symbol = seq[position..].chars().next().unwrap();
        return Err(format!("Invalid symbol {}", symbol));
    }
    Ok(())
}

fn match_pair_ids(acc1: &str, acc2: &str) -> bool {
    if acc1 == acc2 {
        return true;
    }

    fn pair_prefix<'a>(acc: &'a str, mate: char) -> Option<&'a str> {
        acc.strip_suffix(mate)
            .and_then(|prefix| prefix.strip_suffix(['.', '/']))
    }

    pair_prefix(acc1, '1') == pair_prefix(acc2, '2') && pair_prefix(acc1, '1').is_some()
}

/// Detect if a file is FASTA or FASTQ by looking at the first character
fn detect_format(reader: &mut impl BufRead) -> std::io::Result<char> {
    let buf = reader.fill_buf()?;
    if buf.is_empty() {
        return Ok(' ');
    }
    Ok(buf[0] as char)
}

/// Read a single FASTA/FASTQ file into the shared holders.
fn read_one_file(path: &str, use_paired_ends: bool, reads: &mut ReadPair) -> Result<(), String> {
    let [paired, unpaired] = reads;
    let mut reader = open_read_file(path)?;
    let first_char =
        detect_format(&mut reader).map_err(|e| format!("Error reading {}: {}", path, e))?;

    match first_char {
        '>' => read_fasta(reader, use_paired_ends, paired, unpaired),
        '@' => read_fastq(reader, use_paired_ends, paired, unpaired),
        _ => Err(format!("Unrecognized format in {}", path)),
    }
}

/// Read FASTA format
fn read_fasta(
    reader: impl BufRead,
    use_paired_ends: bool,
    paired: &mut ReadHolder,
    unpaired: &mut ReadHolder,
) -> Result<(), String> {
    let mut pending_pair: Option<(String, String)> = None;
    let mut current_seq = String::new();
    let mut current_id = String::new();
    let mut in_record = false;
    let mut saw_sequence_line = false;

    for line in reader.lines() {
        let line = line.map_err(|e| format!("Error reading: {}", e))?;
        if line.starts_with('>') {
            if in_record {
                if !saw_sequence_line {
                    return Err("fasta record must have sequence line".to_string());
                }
                add_record(
                    &current_id,
                    &current_seq,
                    use_paired_ends,
                    &mut pending_pair,
                    paired,
                    unpaired,
                );
                current_seq.clear();
            }
            let seq_id = line[1..].split([' ', '\t']).next().unwrap_or("");
            if seq_id.is_empty() {
                return Err("fasta record must have seq ID".to_string());
            }
            current_id.clear();
            current_id.push_str(seq_id);
            in_record = true;
            saw_sequence_line = false;
        } else {
            validate_read_symbols(&line).map_err(|e| format!("{} in FASTA", e))?;
            saw_sequence_line = true;
            current_seq.push_str(&line);
        }
    }
    if in_record {
        if !saw_sequence_line {
            return Err("fasta record must have sequence line".to_string());
        }
        add_record(
            &current_id,
            &current_seq,
            use_paired_ends,
            &mut pending_pair,
            paired,
            unpaired,
        );
    }
    if let Some((_, seq)) = pending_pair {
        add_single_read(&seq, unpaired);
    }

    Ok(())
}

/// Read FASTQ format. The same buffers are reused for every record.
fn read_fastq(
    reader: Box<dyn BufRead>,
    use_paired_ends: bool,
    paired: &mut ReadHolder,
    unpaired: &mut ReadHolder,
) -> Result<(), String> {
    let mut reader = FastqRecordReader::new(reader);
    let mut pending_pair = None;
    while let Some((id, seq)) = reader.next_record()? {
        add_record(
            id,
            seq,
            use_paired_ends,
            &mut pending_pair,
            paired,
            unpaired,
        );
    }
    if let Some((_, seq)) = pending_pair {
        add_single_read(&seq, unpaired);
    }
    Ok(())
}

struct FastqRecordReader {
    reader: Box<dyn BufRead>,
    header: String,
    sequence: String,
    scratch: String,
}

impl FastqRecordReader {
    fn new(reader: Box<dyn BufRead>) -> Self {
        Self {
            reader,
            header: String::new(),
            sequence: String::new(),
            scratch: String::new(),
        }
    }

    fn next_record(&mut self) -> Result<Option<(&str, &str)>, String> {
        if !read_fastq_line(&mut *self.reader, &mut self.header)
            .map_err(|e| format!("Error reading: {}", e))?
        {
            return Ok(None);
        }
        let Some(id) = self.header.strip_prefix('@') else {
            let first = self
                .header
                .chars()
                .next()
                .map_or_else(String::new, |c| c.to_string());
            return Err(format!("Expected '@' in FASTQ, got: {}", first));
        };
        if id.is_empty() {
            return Err("fastq record must have seq ID".to_string());
        }
        let required_line =
            |reader: &mut dyn BufRead, buffer: &mut String| match read_fastq_line(reader, buffer) {
                Ok(true) => Ok(()),
                _ => Err("Truncated FASTQ".to_string()),
            };
        required_line(&mut *self.reader, &mut self.sequence)?;
        validate_read_symbols(&self.sequence).map_err(|e| format!("{} in FASTQ", e))?;
        required_line(&mut *self.reader, &mut self.scratch)?;
        if !self.scratch.starts_with('+') {
            return Err("fastq record must have + in the third line".to_string());
        }
        required_line(&mut *self.reader, &mut self.scratch)?;
        Ok(Some((id, &self.sequence)))
    }
}

fn read_fastq_line(reader: &mut dyn BufRead, buffer: &mut String) -> io::Result<bool> {
    buffer.clear();
    if reader.read_line(buffer)? == 0 {
        return Ok(false);
    }
    if buffer.ends_with('\n') {
        buffer.pop();
        if buffer.ends_with('\r') {
            buffer.pop();
        }
    }
    Ok(true)
}

fn open_read_file(path: &str) -> Result<Box<dyn BufRead>, String> {
    if path == "-" {
        return Ok(Box::new(BufReader::new(io::stdin())));
    }
    if is_gzipped(path) {
        let file = File::open(path).map_err(|e| format!("Can't open file {}: {}", path, e))?;
        Ok(Box::new(BufReader::new(GzDecoder::new(file))))
    } else {
        let file = File::open(path).map_err(|e| format!("Can't open file {}: {}", path, e))?;
        Ok(Box::new(BufReader::new(file)))
    }
}

struct FastaRecordReader {
    lines: Box<dyn Iterator<Item = std::io::Result<String>>>,
    pending_header: Option<String>,
}

impl FastaRecordReader {
    fn new(reader: Box<dyn BufRead>) -> Self {
        Self {
            lines: Box::new(reader.lines()),
            pending_header: None,
        }
    }

    fn next_record(&mut self) -> Result<Option<(String, String)>, String> {
        let header = match self.pending_header.take() {
            Some(header) => header,
            None => loop {
                match self.lines.next() {
                    Some(Ok(line)) if line.starts_with('>') => break line,
                    Some(Ok(_)) => return Err("Unrecognized format in FASTA".to_string()),
                    Some(Err(e)) => return Err(format!("Error reading: {}", e)),
                    None => return Ok(None),
                }
            },
        };

        let seq_id = header[1..].split([' ', '\t']).next().unwrap_or("");
        if seq_id.is_empty() {
            return Err("fasta record must have seq ID".to_string());
        }

        let mut seq = String::new();
        let mut saw_sequence_line = false;
        loop {
            match self.lines.next() {
                Some(Ok(line)) if line.starts_with('>') => {
                    self.pending_header = Some(line);
                    break;
                }
                Some(Ok(line)) => {
                    validate_read_symbols(&line).map_err(|e| format!("{} in FASTA", e))?;
                    saw_sequence_line = true;
                    seq.push_str(&line);
                }
                Some(Err(e)) => return Err(format!("Error reading: {}", e)),
                None => break,
            }
        }

        if !saw_sequence_line {
            return Err("fasta record must have sequence line".to_string());
        }
        Ok(Some((seq_id.to_string(), seq)))
    }
}

enum RawRecordReader {
    Fasta(FastaRecordReader),
    Fastq(FastqRecordReader),
}

impl RawRecordReader {
    fn new(path: &str) -> Result<Self, String> {
        let mut reader = open_read_file(path)?;
        let first_char =
            detect_format(&mut reader).map_err(|e| format!("Error reading {}: {}", path, e))?;
        match first_char {
            '>' => Ok(Self::Fasta(FastaRecordReader::new(reader))),
            '@' => Ok(Self::Fastq(FastqRecordReader::new(reader))),
            _ => Err(format!("Unrecognized format in {}", path)),
        }
    }

    fn next_sequence(&mut self) -> Result<Option<Cow<'_, str>>, String> {
        match self {
            Self::Fasta(reader) => Ok(reader.next_record()?.map(|(_, seq)| Cow::Owned(seq))),
            Self::Fastq(reader) => Ok(reader.next_record()?.map(|(_, seq)| Cow::Borrowed(seq))),
        }
    }
}

fn read_paired_files_by_order(
    file1: &str,
    file2: &str,
    reads: &mut ReadPair,
) -> Result<(), String> {
    let mut reader1 = RawRecordReader::new(file1)?;
    let mut reader2 = RawRecordReader::new(file2)?;
    let [paired, unpaired] = reads;

    while let Some(seq1) = reader1.next_sequence()? {
        if let Some(seq2) = reader2.next_sequence()? {
            add_read_pair(&seq1, &seq2, paired, unpaired);
        } else {
            return Err(format!(
                "Files {},{} contain different number of mates",
                file1, file2
            ));
        }
    }
    Ok(())
}

fn add_record(
    seq_id: &str,
    seq: &str,
    use_paired_ends: bool,
    pending_pair: &mut Option<(String, String)>,
    paired: &mut ReadHolder,
    unpaired: &mut ReadHolder,
) {
    if !use_paired_ends {
        add_single_read(seq, unpaired);
        return;
    }

    if let Some((pending_id, pending_seq)) = pending_pair.take() {
        if match_pair_ids(&pending_id, seq_id) {
            add_read_pair(&pending_seq, seq, paired, unpaired);
        } else {
            add_single_read(&pending_seq, unpaired);
            *pending_pair = Some((seq_id.to_string(), seq.to_string()));
        }
    } else {
        *pending_pair = Some((seq_id.to_string(), seq.to_string()));
    }
}

fn clean_read(seq: &str) -> Option<&str> {
    let clean = longest_unambiguous(seq);
    (!clean.is_empty()).then_some(clean)
}

fn add_single_read(seq: &str, unpaired: &mut ReadHolder) {
    if let Some(clean) = clean_read(seq) {
        unpaired.push_back_dna_bytes(clean.as_bytes());
    }
}

fn add_read_pair(seq1: &str, seq2: &str, paired: &mut ReadHolder, unpaired: &mut ReadHolder) {
    match (clean_read(seq1), clean_read(seq2)) {
        (Some(read1), Some(read2)) => {
            paired.push_back_dna_bytes(read1.as_bytes());
            paired.push_back_dna_bytes(read2.as_bytes());
        }
        (Some(read), None) | (None, Some(read)) => unpaired.push_back_dna_bytes(read.as_bytes()),
        (None, None) => {}
    }
}

fn format_elapsed(start: std::time::Instant) -> String {
    let wall = start.elapsed().as_secs_f64();
    format!("{wall:.6}s wall, 0.000000s user + 0.000000s system = {wall:.6}s CPU")
}

fn split_for_threads(all_reads: ReadPair, ncores: usize) -> Vec<ReadPair> {
    let ncores = ncores.max(1);
    let total_reads = all_reads[0].read_num() + all_reads[1].read_num();
    let mut job_length = total_reads / ncores + 1;
    job_length += job_length % 2;

    let mut reads: Vec<ReadPair> = Vec::new();
    let mut num = 0usize;
    for holder_idx in 0..2 {
        let contains_paired = holder_idx == 0;
        let mut si = all_reads[holder_idx].string_iter();
        while !si.at_end() {
            if num % job_length == 0 || reads.is_empty() {
                reads.push([ReadHolder::new(true), ReadHolder::new(false)]);
            }
            reads.last_mut().expect("read chunk exists")[holder_idx].push_back_iter(&si);
            si.advance();
            num += 1;
        }
        debug_assert_eq!(all_reads[holder_idx].contains_paired(), contains_paired);
    }

    reads
}

/// Clip adapters from reads using k-mer frequency analysis.
/// Adapters are 19-mers that pass SKESA's adapter counter threshold and appear
/// in more than vector_percent of reads.
pub fn clip_adapters(reads: &mut [ReadPair], vector_percent: f64, min_count_for_adapters: u32) {
    let output = StdioOutput;
    clip_adapters_with_output(reads, vector_percent, min_count_for_adapters, &output);
}

pub fn clip_adapters_with_output(
    reads: &mut [ReadPair],
    vector_percent: f64,
    min_count_for_adapters: u32,
    output: &dyn RunOutput,
) {
    macro_rules! eprintln {
        ($($arg:tt)*) => {
            crate::output::err(output, format_args!($($arg)*))
        };
    }

    if vector_percent >= 1.0 {
        eprintln!("Adapters clip is disabled");
        return;
    }

    let adapter_start = std::time::Instant::now();
    let adapter_kmer_len = 19;

    // Count total reads
    let total_reads: usize = reads
        .iter()
        .map(|r| r[0].read_num() + r[1].read_num())
        .sum();
    let max_count = (vector_percent * total_reads as f64) as u32;

    // Count 19-mers using the flat counter
    let mut flat = crate::flat_counter::FlatKmerCount::new(adapter_kmer_len);
    for read_pair in reads.iter() {
        for holder_idx in 0..2 {
            let holder = &read_pair[holder_idx];
            let mut ki = holder.kmer_iter(adapter_kmer_len);
            while !ki.at_end() {
                let kmer = ki.get();
                let val = kmer.get_val();
                let rc_val = crate::large_int::LargeInt::<1>::new(val)
                    .revcomp(adapter_kmer_len)
                    .get_val();
                let canonical = val.min(rc_val);
                flat.push(canonical, 1);
                ki.advance();
            }
        }
    }

    flat.sort_and_uniq(min_count_for_adapters);

    // Find adapter k-mers (those exceeding max_count)
    let mut adapter_counts: AdapterKmerMap = AdapterKmerMap::default();
    for (val, count) in flat.iter() {
        if (count as u32) > max_count {
            let kmer = KmerN::<1>::from_words(&[val]);
            adapter_counts.insert(kmer, count as u32);
            let rc = kmer.revcomp(adapter_kmer_len);
            adapter_counts.insert(rc, count as u32);
        }
    }

    apply_adapter_counts(
        reads,
        adapter_counts,
        adapter_kmer_len,
        total_reads,
        adapter_start,
        1,
        output,
    );
}

pub fn clip_adapters_hash_counter_with_output(
    reads: &mut [ReadPair],
    vector_percent: f64,
    min_count_for_adapters: u32,
    estimated_kmers: usize,
    skip_bloom_filter: bool,
    ncores: usize,
    output: &dyn RunOutput,
) {
    macro_rules! eprintln {
        ($($arg:tt)*) => {
            crate::output::err(output, format_args!($($arg)*))
        };
    }

    if vector_percent >= 1.0 {
        eprintln!("Adapters clip is disabled");
        return;
    }

    let adapter_start = std::time::Instant::now();
    let adapter_kmer_len = 19;
    let total_reads: usize = reads
        .iter()
        .map(|r| r[0].read_num() + r[1].read_num())
        .sum();
    let max_count = (vector_percent * total_reads as f64) as u32;
    let counted = crate::kmer_counter::count_kmers_with_ncores(
        reads,
        adapter_kmer_len,
        min_count_for_adapters as usize,
        estimated_kmers,
        true,
        skip_bloom_filter,
        ncores,
    );

    let mut adapter_counts: AdapterKmerMap = AdapterKmerMap::default();
    counted.for_each_raw(|words, raw_count| {
        let count = raw_count as u32;
        if count > max_count {
            let kmer = KmerN::<1>::from_words(words);
            adapter_counts.insert(kmer, count);
            let rc = kmer.revcomp(adapter_kmer_len);
            adapter_counts.insert(rc, count);
        }
    });

    apply_adapter_counts(
        reads,
        adapter_counts,
        adapter_kmer_len,
        total_reads,
        adapter_start,
        ncores,
        output,
    );
}

fn apply_adapter_counts(
    reads: &mut [ReadPair],
    adapter_counts: AdapterKmerMap,
    adapter_kmer_len: usize,
    total_reads: usize,
    adapter_start: std::time::Instant,
    ncores: usize,
    output: &dyn RunOutput,
) {
    macro_rules! eprintln {
        ($($arg:tt)*) => {
            crate::output::err(output, format_args!($($arg)*))
        };
    }

    let num_adapters = adapter_counts.len() / 2;
    if num_adapters == 0 {
        let total_seq: usize = reads
            .iter()
            .map(|r| r[0].total_seq() + r[1].total_seq())
            .sum();
        eprintln!(
            "Adapters: 0 Reads before: {} Sequence before: {} Reads after: {} Sequence after: {} Reads clipped: 0",
            total_reads, total_seq, total_reads, total_seq
        );
        eprintln!("Adapters clipped in {}", format_elapsed(adapter_start));
        return;
    }

    // Clip reads containing adapter k-mers
    let reads_before = total_reads;
    let seq_before: usize = reads
        .iter()
        .map(|r| r[0].total_seq() + r[1].total_seq())
        .sum();
    let chunks = reads.len().div_ceil(ncores.max(1)).max(1);
    let clip_chunk = |chunk: &mut [ReadPair]| {
        let mut stats = AdapterClips::default();
        for pair in chunk {
            stats.clip_pair(pair, adapter_kmer_len, &adapter_counts);
        }
        stats
    };
    let stats = if chunks >= reads.len() {
        clip_chunk(reads)
    } else {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = reads
                .chunks_mut(chunks)
                .map(|chunk| scope.spawn(|| clip_chunk(chunk)))
                .collect();
            let mut total = AdapterClips::default();
            for job in jobs {
                let stats = job.join().expect("adapter clipping worker panicked");
                total.count += stats.count;
                for (pos, count) in stats.positions {
                    *total.positions.entry(pos).or_default() += count;
                }
            }
            total
        })
    };
    let AdapterClips {
        positions: clipping_points,
        count: clipped_count,
    } = stats;

    for (pos, count) in &clipping_points {
        eprintln!("Clipping point: {} {}", pos, count);
    }

    let reads_after: usize = reads
        .iter()
        .map(|r| r[0].read_num() + r[1].read_num())
        .sum();
    let seq_after: usize = reads
        .iter()
        .map(|r| r[0].total_seq() + r[1].total_seq())
        .sum();
    eprintln!(
        "Adapters: {} Reads before: {} Sequence before: {} Reads after: {} Sequence after: {} Reads clipped: {}",
        num_adapters, reads_before, seq_before, reads_after, seq_after, clipped_count
    );
    eprintln!("Adapters clipped in {}", format_elapsed(adapter_start));

    let mut printable_adapters: std::collections::BTreeSet<(u32, String)> =
        std::collections::BTreeSet::new();
    for (&kmer, &count) in &adapter_counts {
        let rc = kmer.revcomp(adapter_kmer_len);
        let canonical = if kmer < rc { kmer } else { rc };
        printable_adapters.insert((count, canonical.to_kmer_string(adapter_kmer_len)));
    }
    for (count, adapter) in printable_adapters.iter().rev() {
        eprintln!("Adapter: {} {}", adapter, count);
    }
}

#[derive(Default)]
struct AdapterClips {
    count: usize,
    positions: std::collections::BTreeMap<usize, usize>,
}

impl AdapterClips {
    fn clip_pair(&mut self, reads: &mut ReadPair, kmer_len: usize, adapters: &AdapterKmerMap) {
        let mut cleaned = [ReadHolder::new(true), ReadHolder::new(false)];
        for (out, src) in cleaned.iter_mut().zip(reads.iter()) {
            out.reserve(src.total_seq(), src.read_num());
        }

        let find = |read: &StringIterator<'_>| {
            read.find_kmer_p1(kmer_len, |word| {
                adapters.contains_key(&KmerN::from_words(&[word]))
            })
        };
        let mut mates = reads[0].string_iter();
        while !mates.at_end() {
            let first = mates.clone();
            mates.advance();
            if mates.at_end() {
                cleaned[1].push_back_iter(&first);
                break;
            }
            let second = mates.clone();
            mates.advance();
            let first_clip = find(&first);
            let second_clip = find(&second);
            let dest = &mut cleaned[usize::from(first_clip == Some(0) || second_clip == Some(0))];
            self.copy_read(dest, &first, first_clip);
            self.copy_read(dest, &second, second_clip);
        }

        let mut single = reads[1].string_iter();
        while !single.at_end() {
            self.copy_read(&mut cleaned[1], &single, find(&single));
            single.advance();
        }
        *reads = cleaned;
    }

    fn copy_read(&mut self, dest: &mut ReadHolder, read: &StringIterator<'_>, clip: Option<usize>) {
        match clip {
            None => dest.push_back_iter(read),
            Some(pos) => {
                self.count += 1;
                *self.positions.entry(pos).or_default() += 1;
                if pos != 0 {
                    dest.push_read_prefix(read, pos);
                }
            }
        }
    }
}

/// Pack already-decoded reads with the same cleanup and grouping as the file reader.
pub struct ReadsBuilder {
    reads: ReadPair,
}

impl Default for ReadsBuilder {
    fn default() -> Self {
        Self {
            reads: [ReadHolder::new(true), ReadHolder::new(false)],
        }
    }
}

impl ReadsBuilder {
    pub fn new() -> Self {
        Self::default()
    }

    /// Keep a pair together when both reads contain usable sequence.
    pub fn push_pair(&mut self, first: &[u8], second: &[u8]) -> Result<(), String> {
        let first = validated_read(first)?;
        let second = validated_read(second)?;
        let [paired, unpaired] = &mut self.reads;
        add_read_pair(first, second, paired, unpaired);
        Ok(())
    }

    /// Add a single read, such as a stitched fragment.
    pub fn push_single(&mut self, sequence: &[u8]) -> Result<(), String> {
        add_single_read(validated_read(sequence)?, &mut self.reads[1]);
        Ok(())
    }

    /// Finish packing and split the reads into the assembler's work chunks.
    pub fn finish(self, ncores: usize) -> Result<Vec<ReadPair>, String> {
        let reads = split_for_threads(self.reads, ncores);
        if reads.is_empty() {
            return Err("No valid reads available for assembly".into());
        }
        Ok(reads)
    }
}

fn validated_read(sequence: &[u8]) -> Result<&str, String> {
    let sequence = std::str::from_utf8(sequence).map_err(|error| error.to_string())?;
    validate_read_symbols(sequence)?;
    Ok(sequence)
}

/// Main reads getter - loads reads from files
pub struct ReadsGetter {
    reads: Vec<ReadPair>,
}

impl ReadsGetter {
    /// Load reads from file list.
    ///
    /// Files can be:
    /// - Single files (unpaired or interleaved paired)
    /// - Comma-separated pairs (e.g., "reads1.fq,reads2.fq")
    pub fn new(file_list: &[String], use_paired_ends: bool) -> Result<Self, String> {
        Self::new_with_ncores(file_list, use_paired_ends, 1)
    }

    pub fn new_with_output(
        file_list: &[String],
        use_paired_ends: bool,
        output: &dyn RunOutput,
    ) -> Result<Self, String> {
        Self::new_with_ncores_and_output(file_list, use_paired_ends, 1, output)
    }

    /// Load reads and split them into C++-style work chunks.
    pub fn new_with_ncores(
        file_list: &[String],
        use_paired_ends: bool,
        ncores: usize,
    ) -> Result<Self, String> {
        let output = StdioOutput;
        Self::new_with_ncores_and_output(file_list, use_paired_ends, ncores, &output)
    }

    pub fn new_with_ncores_and_output(
        file_list: &[String],
        use_paired_ends: bool,
        ncores: usize,
        output: &dyn RunOutput,
    ) -> Result<Self, String> {
        macro_rules! eprintln {
            ($($arg:tt)*) => {
                crate::output::err(output, format_args!($($arg)*))
            };
        }

        let acquired_start = std::time::Instant::now();
        let mut all_reads = [ReadHolder::new(true), ReadHolder::new(false)];

        for file_spec in file_list {
            if file_spec.contains(',') {
                // Paired files
                let parts: Vec<&str> = file_spec.split(',').collect();
                if parts.len() != 2 {
                    return Err(format!(
                        "Expected exactly 2 comma-separated files, got {}",
                        parts.len()
                    ));
                }
                read_paired_files_by_order(parts[0].trim(), parts[1].trim(), &mut all_reads)?;
            } else {
                read_one_file(file_spec, use_paired_ends, &mut all_reads)?;
            }

            if all_reads[0].read_num() + all_reads[1].read_num() == 0 {
                return Err(format!("File(s) {} doesn't contain valid reads", file_spec));
            }
        }

        let reads = split_for_threads(all_reads, ncores);

        let total: usize = reads
            .iter()
            .map(|r| r[0].read_num() + r[1].read_num())
            .sum();
        if total == 0 {
            return Err("No valid reads available for assembly".to_string());
        }

        let paired_mates: usize = reads.iter().map(|r| r[0].read_num()).sum();
        if paired_mates > 0 {
            eprintln!("Total mates: {} Paired reads: {}", total, paired_mates / 2);
        } else {
            eprintln!("Total reads: {}", total);
        }
        eprintln!("Reads acquired in {}", format_elapsed(acquired_start));

        Ok(ReadsGetter { reads })
    }

    /// Access the reads
    pub fn reads(&self) -> &[ReadPair] {
        &self.reads
    }

    /// Access the reads mutably
    pub fn reads_mut(&mut self) -> &mut Vec<ReadPair> {
        &mut self.reads
    }

    /// Total number of reads across all sources
    pub fn total_reads(&self) -> usize {
        self.reads
            .iter()
            .map(|r| r[0].read_num() + r[1].read_num())
            .sum()
    }

    /// Total sequence length across all sources
    pub fn total_seq(&self) -> usize {
        self.reads
            .iter()
            .map(|r| r[0].total_seq() + r[1].total_seq())
            .sum()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::SharedWriterOutput;

    fn temp_fasta(name: &str, contents: &str) -> String {
        let path = std::env::temp_dir().join(format!(
            "skesa_rs_reads_getter_{}_{}.fa",
            name,
            std::process::id()
        ));
        std::fs::write(&path, contents).unwrap();
        path.to_string_lossy().into_owned()
    }

    #[test]
    fn test_longest_unambiguous() {
        assert_eq!(longest_unambiguous("ACGTACGT"), "ACGTACGT");
        assert_eq!(longest_unambiguous("ACGTNACGTACGT"), "ACGTACGT");
        assert_eq!(longest_unambiguous("NNNACGTNNN"), "ACGT");
        assert_eq!(longest_unambiguous("NNN"), "");
    }

    #[test]
    fn test_is_gzipped() {
        // Test with our known FASTA file (not gzipped)
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        assert!(!is_gzipped(fasta.to_str().unwrap()));
    }

    #[test]
    fn test_read_fasta_file() {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");

        let rg = ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false).unwrap();

        assert_eq!(rg.total_reads(), 200);
    }

    #[test]
    fn test_read_fasta_matches_cpp_count() {
        // The C++ kmercounter with our test data reports "Total reads: 200"
        // Verify our reader gets the same count
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");

        let rg = ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false).unwrap();

        assert_eq!(rg.total_reads(), 200);
        // Each read is 100bp, so total seq should be 20000
        assert_eq!(rg.total_seq(), 20000);
    }

    #[test]
    fn test_first_file_without_valid_reads_fails_like_cpp() {
        let bad = temp_fasta("bad", ">bad\nNNNN\n");
        let good = temp_fasta("good", ">good\nACGT\n");
        let err = ReadsGetter::new(&[bad.clone(), good.clone()], false)
            .err()
            .unwrap();
        assert!(err.contains("doesn't contain valid reads"));
        let _ = std::fs::remove_file(bad);
        let _ = std::fs::remove_file(good);
    }

    #[test]
    fn test_later_file_without_valid_reads_is_accepted_like_cpp() {
        let good = temp_fasta("good_first", ">good\nACGT\n");
        let bad = temp_fasta("bad_second", ">bad\nNNNN\n");
        let rg = ReadsGetter::new(&[good.clone(), bad.clone()], false).unwrap();

        assert_eq!(rg.total_reads(), 1);
        assert_eq!(rg.total_seq(), 4);

        let _ = std::fs::remove_file(good);
        let _ = std::fs::remove_file(bad);
    }

    #[test]
    fn test_paired_file_extra_mate2_records_are_ignored_like_cpp() {
        let mate1 = temp_fasta("mate1_extra", ">r1/1\nACGT\n");
        let mate2 = temp_fasta("mate2_extra", ">r1/2\nTGCA\n>r2/2\nCCCC\n");
        let mut read_pair = [ReadHolder::new(true), ReadHolder::new(false)];
        read_paired_files_by_order(&mate1, &mate2, &mut read_pair).unwrap();
        assert_eq!(read_pair[0].read_num(), 2);
        assert_eq!(read_pair[1].read_num(), 0);
        let _ = std::fs::remove_file(mate1);
        let _ = std::fs::remove_file(mate2);
    }

    #[test]
    fn fastq_reuses_buffers_for_interleaved_and_unpaired_reads() {
        let contents = b"@p/1\r\nacNgt\r\n+\r\n#####\r\n@p/2\ngTcA\n+\n####\n@single\ntGc\n+\n###";
        let reader = Box::new(io::Cursor::new(contents));
        let mut paired = ReadHolder::new(true);
        let mut unpaired = ReadHolder::new(false);
        read_fastq(reader, true, &mut paired, &mut unpaired).unwrap();

        let mut mates = paired.string_iter();
        assert_eq!(mates.get(), "AC");
        mates.advance();
        assert_eq!(mates.get(), "GTCA");
        assert_eq!(paired.read_num(), 2);
        assert_eq!(unpaired.read_num(), 1);
        assert_eq!(unpaired.string_iter().get(), "TGC");
    }

    #[test]
    fn typed_reads_match_file_reader_cleanup_and_chunks() {
        let left = temp_fasta("builder_left", ">p1/1\nacNgt\n>p2/1\nNNNN\n>p3/1\nTGGAC\n");
        let right = temp_fasta("builder_right", ">p1/2\ngTcA\n>p2/2\nTgCA\n>p3/2\nATC\n");
        let single = temp_fasta("builder_single", ">s1\nTNgACGT\n");
        let file =
            ReadsGetter::new_with_ncores(&[format!("{left},{right}"), single.clone()], false, 2)
                .unwrap();

        let mut builder = ReadsBuilder::new();
        assert!(builder.push_pair(b"ACGT", b"AC!T").is_err());
        builder.push_pair(b"acNgt", b"gTcA").unwrap();
        builder.push_pair(b"NNNN", b"TgCA").unwrap();
        builder.push_pair(b"TGGAC", b"ATC").unwrap();
        builder.push_single(b"TNgACGT").unwrap();
        let memory = builder.finish(2).unwrap();

        let decode = |chunks: &[ReadPair]| {
            chunks
                .iter()
                .map(|pair| {
                    pair.each_ref().map(|holder| {
                        let mut iter = holder.string_iter();
                        let mut reads = Vec::new();
                        while !iter.at_end() {
                            reads.push(iter.get());
                            iter.advance();
                        }
                        reads
                    })
                })
                .collect::<Vec<_>>()
        };
        assert_eq!(decode(&memory), decode(file.reads()));
        for path in [left, right, single] {
            std::fs::remove_file(path).unwrap();
        }
    }

    #[test]
    fn test_paired_adapter_clipping_demotes_surviving_mate() {
        let mut reads = [[ReadHolder::new(true), ReadHolder::new(false)]];
        reads[0][0].push_back_str("AAAAAAAAAAAAAAAAAAAACCCC");
        reads[0][0].push_back_str("ACGTACGTACGTACGTAA");

        let output = SharedWriterOutput::new(Vec::new());
        clip_adapters_with_output(&mut reads, 0.5, 1, &output);

        assert_eq!(reads[0][0].read_num(), 0);
        assert_eq!(reads[0][1].read_num(), 1);
        let iter = reads[0][1].string_iter();
        assert_eq!(iter.get(), "ACGTACGTACGTACGTAA");

        let stderr = String::from_utf8(output.into_inner().unwrap()).unwrap();
        assert!(stderr.contains("Adapter: AAAAAAAAAAAAAAAAAAA 2"));
        assert!(stderr.contains("Clipping point: 0 1"));
    }
}
