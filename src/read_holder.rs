/// Compact DNA sequence storage using 2-bit encoding.
///
/// Port of SKESA's CReadHolder from common_util.hpp.
///
/// Key design: sequences are stored in REVERSE order (last nucleotide first)
/// within the bit-packed storage. This is intentional for k-mer extraction
/// compatibility — the kmer_iterator reads consecutive bits without reversal.
///
/// Encoding: A=0, C=1, T=2, G=3 (matching LargeInt's bin2NT)
use crate::kmer::{Kmer, KmerN, MAX_PREC};

const BIN2NT: [char; 4] = ['A', 'C', 'T', 'G'];

#[inline]
fn nt_to_bin(c: char) -> u64 {
    match c {
        'A' | 'a' => 0,
        'C' | 'c' => 1,
        'T' | 't' => 2,
        'G' | 'g' => 3,
        _ => 0,
    }
}

#[derive(Clone, Debug)]
pub struct ReadHolder {
    storage: Vec<u64>,
    read_length: Vec<u32>,
    total_seq: usize,
    contains_paired: bool,
}

impl ReadHolder {
    /// Create a new empty ReadHolder.
    ///
    /// # Example
    /// ```
    /// use skesa_rs::read_holder::ReadHolder;
    /// let mut rh = ReadHolder::new(false);
    /// rh.push_back_str("ACGTACGT");
    /// assert_eq!(rh.read_num(), 1);
    /// assert_eq!(rh.total_seq(), 8);
    /// ```
    pub fn new(contains_paired: bool) -> Self {
        ReadHolder {
            storage: Vec::new(),
            read_length: Vec::new(),
            total_seq: 0,
            contains_paired,
        }
    }

    fn reserve_for_read(&mut self, len: usize) {
        self.read_length.reserve(1);
        self.storage.reserve((2 * len).div_ceil(64) + 1);
    }

    /// Insert a read from a string (stores in reverse for k-mer compatibility)
    pub fn push_back_str(&mut self, read: &str) {
        self.push_back_str_with_encoding(read, nt_to_bin);
    }

    /// Insert a validated ASCII DNA read, in either case.
    pub(crate) fn push_back_dna_bytes(&mut self, read: &[u8]) {
        self.reserve_for_read(read.len());
        let mut shift = (self.total_seq * 2) % 64;
        for &base in read.iter().rev() {
            if shift == 0 {
                self.storage.push(0);
            }
            // ASCII A, C, T, G have distinct values in bits 1 and 2, in either case.
            let code = u64::from((base >> 1) & 3);
            *self.storage.last_mut().unwrap() |= code << shift;
            shift = (shift + 2) % 64;
        }
        self.read_length.push(read.len() as u32);
        self.total_seq += read.len();
    }

    /// The upstream connector's coverage calculation packs an ambiguous
    /// contig base as the past-the-end index of the nucleotide alphabet.
    pub(crate) fn push_back_connector_contig(&mut self, contig: &str) {
        self.push_back_str_with_encoding(contig, |base| match base {
            'A' => 0,
            'C' => 1,
            'T' => 2,
            'G' => 3,
            _ => 4,
        });
    }

    fn push_back_str_with_encoding(&mut self, read: &str, encode: impl Fn(char) -> u64) {
        self.reserve_for_read(read.len());
        let mut shift = (self.total_seq * 2) % 64;
        let mut read_len: u32 = 0;
        // Iterate in reverse (matches C++ `read.rbegin()..read.rend()`)
        for c in read.chars().rev() {
            if shift == 0 {
                self.storage.push(0);
            }
            let word = self.storage.last_mut().unwrap();
            *word = word.wrapping_add(encode(c) << shift);
            shift = (shift + 2) % 64;
            read_len += 1;
        }
        self.read_length.push(read_len);
        self.total_seq += read_len as usize;
    }

    /// Insert a read from a slice of chars (stores in reverse)
    pub fn push_back_chars(&mut self, read: &[char]) {
        self.reserve_for_read(read.len());
        let mut shift = (self.total_seq * 2) % 64;
        let len = read.len() as u32;
        // Iterate in reverse
        for &c in read.iter().rev() {
            if shift == 0 {
                self.storage.push(0);
            }
            *self.storage.last_mut().unwrap() += nt_to_bin(c) << shift;
            shift = (shift + 2) % 64;
        }
        self.read_length.push(len);
        self.total_seq += len as usize;
    }

    /// Insert a read from another holder iterator by copying packed bits.
    pub fn push_back_iter(&mut self, iter: &StringIterator<'_>) {
        self.push_read_prefix(iter, iter.read_len());
    }

    /// Copy the requested prefix in original read orientation.
    pub(crate) fn push_read_prefix(&mut self, iter: &StringIterator<'_>, read_len: usize) {
        self.push_read_range(iter, 0..read_len);
    }

    /// Copy a range in original read orientation, including zero-length reads.
    pub(crate) fn push_read_range(
        &mut self,
        iter: &StringIterator<'_>,
        range: std::ops::Range<usize>,
    ) {
        assert!(range.start <= range.end && range.end <= iter.read_len());
        let read_len = range.len();
        self.reserve_for_read(read_len);
        self.read_length.push(read_len as u32);
        let destination_first_bit = 2 * self.total_seq;
        self.total_seq += read_len;
        self.storage.resize((2 * self.total_seq).div_ceil(64), 0);

        let bit_from = iter.position + 2 * (iter.read_len() - range.end);
        let bit_to = bit_from + 2 * read_len;
        let dest_size = self.storage.len();
        iter.holder.copy_bits(
            bit_from,
            bit_to,
            &mut self.storage,
            destination_first_bit,
            dest_size,
        );
    }

    /// Swap contents with another ReadHolder
    pub fn swap(&mut self, other: &mut ReadHolder) {
        std::mem::swap(&mut self.storage, &mut other.storage);
        std::mem::swap(&mut self.read_length, &mut other.read_length);
        std::mem::swap(&mut self.total_seq, &mut other.total_seq);
    }

    /// Delete all sequences and release memory
    pub fn clear(&mut self) {
        self.storage.clear();
        self.storage.shrink_to_fit();
        self.read_length.clear();
        self.read_length.shrink_to_fit();
        self.total_seq = 0;
    }

    /// Total nucleotide count
    pub fn total_seq(&self) -> usize {
        self.total_seq
    }

    /// Maximum length of included sequences
    pub fn max_length(&self) -> usize {
        self.read_length.iter().copied().max().unwrap_or(0) as usize
    }

    /// Number of k-mers of given length that could be generated
    pub fn kmer_num(&self, kmer_len: usize) -> usize {
        let mut num = 0;
        for &l in &self.read_length {
            let l = l as usize;
            if l >= kmer_len {
                num += l - kmer_len + 1;
            }
        }
        num
    }

    /// Total number of sequences
    pub fn read_num(&self) -> usize {
        self.read_length.len()
    }

    /// Whether this holder contains paired reads
    pub fn contains_paired(&self) -> bool {
        self.contains_paired
    }

    /// Memory footprint in bytes
    pub fn memory_footprint(&self) -> usize {
        8 * self.storage.capacity() + 4 * self.read_length.capacity()
    }

    /// Reserve storage
    pub fn reserve(&mut self, seq: usize, num: usize) {
        self.storage.reserve(seq / 32 + 1);
        if num > 0 {
            self.read_length.reserve(num);
        }
    }

    /// Shortest sequence length at xx% of total length (NXX statistic)
    pub fn nxx(&self, xx: f64) -> usize {
        let mut lengths: Vec<u32> = self.read_length.clone();
        lengths.sort();
        let mut nxx = 0usize;
        let mut len = 0usize;
        let threshold = xx * self.total_seq as f64;
        for j in (0..lengths.len()).rev() {
            if (len as f64) >= threshold {
                break;
            }
            nxx = lengths[j] as usize;
            len += lengths[j] as usize;
        }
        nxx
    }

    /// N50 statistic
    pub fn n50(&self) -> usize {
        self.nxx(0.5)
    }

    /// Get read length at index
    pub fn read_length_at(&self, idx: usize) -> u32 {
        self.read_length[idx]
    }

    /// Access raw storage (for CopyBits compatibility)
    pub fn storage(&self) -> &[u64] {
        &self.storage
    }

    /// Access raw storage as a flat byte slice (native endian).
    /// Uses the safe `as_flattened` approach via a helper.
    pub fn storage_as_bytes(&self) -> Vec<u8> {
        let mut bytes = Vec::with_capacity(self.storage.len() * 8);
        for &word in &self.storage {
            bytes.extend_from_slice(&word.to_ne_bytes());
        }
        bytes
    }

    /// Access raw storage as bytes (for byte-level k-mer extraction).
    /// This returns a reference to the underlying storage reinterpreted as bytes.
    pub fn storage_bytes(&self) -> &[u8] {
        // Safety: u64 slice can always be viewed as u8 slice on any platform.
        // The alignment of u64 is >= alignment of u8.
        let ptr = self.storage.as_ptr() as *const u8;
        let len = self.storage.len() * 8;
        unsafe { std::slice::from_raw_parts(ptr, len) }
    }

    /// Access raw read lengths
    pub fn read_lengths(&self) -> &[u32] {
        &self.read_length
    }

    /// Copy bits from storage to destination.
    /// bit_from/bit_to: source bit range in storage
    /// destination: target buffer
    /// dest_bit_from: starting bit position in destination
    /// dest_size: number of u64 words used in destination
    pub fn copy_bits(
        &self,
        bit_from: usize,
        bit_to: usize,
        destination: &mut [u64],
        dest_bit_from: usize,
        dest_size: usize,
    ) {
        if bit_to <= bit_from {
            return;
        }

        let mut word = bit_from / 64;
        let last_word = (bit_to - 1) / 64;
        let shift = (bit_from % 64) as u32;
        let mut dest_word = dest_bit_from / 64;
        let mut dest_shift = (dest_bit_from % 64) as u32;

        if shift > 0 {
            let chunk = self.storage[word] >> shift;
            word += 1;
            if dest_shift > 0 {
                destination[dest_word] = destination[dest_word].wrapping_add(chunk << dest_shift);
                if shift <= dest_shift {
                    dest_word += 1;
                }
                if shift < dest_shift && dest_word < dest_size {
                    destination[dest_word] =
                        destination[dest_word].wrapping_add(chunk >> (64 - dest_shift));
                }
            } else {
                destination[dest_word] = chunk;
            }
            dest_shift = (dest_shift + 64 - shift) % 64;
        }

        while word <= last_word {
            if dest_shift > 0 {
                destination[dest_word] =
                    destination[dest_word].wrapping_add(self.storage[word] << dest_shift);
                if dest_word + 1 < dest_size {
                    destination[dest_word + 1] = destination[dest_word + 1]
                        .wrapping_add(self.storage[word] >> (64 - dest_shift));
                }
            } else {
                destination[dest_word] = self.storage[word];
            }
            word += 1;
            dest_word += 1;
        }

        let partial_bits = (dest_bit_from + bit_to - bit_from) % 64;
        if partial_bits > 0 {
            let mask = (1u64 << partial_bits) - 1;
            destination[dest_size - 1] &= mask;
        }
    }

    // ── Iterators ──

    /// Create a k-mer iterator starting from the beginning
    pub fn kmer_iter(&self, kmer_len: usize) -> KmerIterator<'_> {
        let mut iter = KmerIterator {
            holder: self,
            read: 0,
            position: 0,
            kmer_len: kmer_len as u32,
            position_in_read: 0,
        };
        iter.skip_short_reads();
        iter
    }

    /// Create a k-mer end sentinel
    pub fn kmer_end(&self) -> KmerIterator<'_> {
        KmerIterator {
            holder: self,
            read: self.read_length.len(),
            position: 2 * self.total_seq,
            kmer_len: 0,
            position_in_read: 0,
        }
    }

    /// Create a string iterator from the beginning
    pub fn string_iter(&self) -> StringIterator<'_> {
        StringIterator {
            holder: self,
            position: 0,
            read: 0,
        }
    }

    /// Create a string iterator starting at read index `read`.
    pub fn string_iter_at(&self, read: usize) -> StringIterator<'_> {
        let read = read.min(self.read_length.len());
        let position = 2 * self
            .read_length
            .iter()
            .take(read)
            .map(|&len| len as usize)
            .sum::<usize>();
        StringIterator {
            holder: self,
            position,
            read,
        }
    }

    /// Create a string end sentinel
    pub fn string_end(&self) -> StringIterator<'_> {
        StringIterator {
            holder: self,
            position: 2 * self.total_seq,
            read: self.read_length.len(),
        }
    }
}

/// Iterator over k-mers in the read holder
#[derive(Clone)]
pub struct KmerIterator<'a> {
    holder: &'a ReadHolder,
    read: usize,
    position: usize, // bit position in concatenated storage
    kmer_len: u32,
    position_in_read: u32, // nucleotide position within current read
}

impl<'a> KmerIterator<'a> {
    /// Dereference: extract the k-mer at current position
    pub fn get(&self) -> Kmer {
        let kmer_len = self.kmer_len as usize;
        // Fast path for precision=1 (kmer_len <= 32): extract single u64 without allocation
        if kmer_len <= 32 {
            let val = self.get_val_p1();
            return Kmer::from_u64(kmer_len, val);
        }
        let num_words = (2 * kmer_len).div_ceil(64);
        let mut buf = [0u64; MAX_PREC];
        self.holder.copy_bits(
            self.position,
            self.position + 2 * kmer_len,
            &mut buf[..num_words],
            0,
            num_words,
        );
        let mut kmer = Kmer::zero(kmer_len);
        kmer.copy_words_from(&buf[..num_words]);
        kmer
    }

    /// Extract the current k-mer into precision-specific storage.
    pub(crate) fn get_n<const N: usize>(&self) -> KmerN<N> {
        if N == 1 {
            return KmerN::from_words(&[self.get_val_p1()]);
        }
        let kmer_len = self.kmer_len as usize;
        let num_words = (2 * kmer_len).div_ceil(64);
        debug_assert_eq!(num_words, N);
        let mut buf = [0u64; N];
        self.holder.copy_bits(
            self.position,
            self.position + 2 * kmer_len,
            &mut buf[..num_words],
            0,
            num_words,
        );
        KmerN::from_words(&buf)
    }

    /// Fast extraction of single-word k-mer value (kmer_len <= 32).
    /// Extracts bits directly from storage without heap allocation.
    #[inline]
    pub(crate) fn get_val_p1(&self) -> u64 {
        let kmer_len = self.kmer_len as usize;
        let bit_len = 2 * kmer_len;
        let word_idx = self.position / 64;
        let bit_offset = self.position % 64;
        let storage = self.holder.storage();

        let mut val = storage[word_idx] >> bit_offset;
        if bit_offset + bit_len > 64 && word_idx + 1 < storage.len() {
            val |= storage[word_idx + 1] << (64 - bit_offset);
        }
        // Mask to kmer_len * 2 bits
        if bit_len < 64 {
            val &= (1u64 << bit_len) - 1;
        }
        val
    }

    /// Advance to next k-mer
    pub fn advance(&mut self) {
        let kmer_len = self.kmer_len as usize;
        if self.position == 2 * (self.holder.total_seq - kmer_len) {
            self.position = 2 * self.holder.total_seq;
            return;
        }

        self.position += 2;
        self.position_in_read += 1;
        let read_len = self.holder.read_length[self.read];
        if self.position_in_read == read_len - self.kmer_len + 1 {
            self.position += 2 * (kmer_len - 1);
            self.read += 1;
            self.position_in_read = 0;
            self.skip_short_reads();
        }
    }

    /// Check if at end
    pub fn at_end(&self) -> bool {
        self.position >= 2 * self.holder.total_seq
    }

    fn skip_short_reads(&mut self) {
        let kmer_len = self.kmer_len as usize;
        while self.position < 2 * self.holder.total_seq
            && self.read < self.holder.read_length.len()
            && (self.holder.read_length[self.read] as usize) < kmer_len
        {
            self.position += 2 * self.holder.read_length[self.read] as usize;
            self.read += 1;
        }
    }
}

impl<'a> PartialEq for KmerIterator<'a> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.holder, other.holder) && self.position == other.position
    }
}

/// Iterator over reads as strings
#[derive(Clone)]
pub struct StringIterator<'a> {
    holder: &'a ReadHolder,
    position: usize,
    read: usize,
}

impl<'a> StringIterator<'a> {
    /// Dereference: extract the read as a string
    pub fn get(&self) -> String {
        let read_length = self.holder.read_length[self.read] as usize;
        if read_length == 0 {
            return String::new();
        }
        let mut read = String::with_capacity(read_length);
        // Stored in reverse, so read from high position backward
        let mut position = self.position + 2 * (read_length - 1);
        for _ in 0..read_length {
            let idx = (self.holder.storage[position / 64] >> (position % 64)) & 3;
            read.push(BIN2NT[idx as usize]);
            position = position.wrapping_sub(2);
        }
        read
    }

    /// Get read length
    pub fn read_len(&self) -> usize {
        self.holder.read_length[self.read] as usize
    }

    /// Current read index inside the holder.
    pub(crate) fn read_index(&self) -> usize {
        self.read
    }

    /// Advance to next read
    pub fn advance(&mut self) {
        if self.read >= self.holder.read_length.len() {
            return;
        }
        self.position += 2 * self.holder.read_length[self.read] as usize;
        self.read += 1;
    }

    /// Check if at end
    pub fn at_end(&self) -> bool {
        self.read >= self.holder.read_length.len()
    }

    /// Whether the holder has paired reads
    pub fn has_mate(&self) -> bool {
        self.holder.contains_paired
    }

    /// Pair type: 0=single, 1=first mate, 2=second mate
    pub fn pair_type(&self) -> u8 {
        if !self.holder.contains_paired {
            0 // single
        } else if self.read % 2 == 1 {
            2 // second mate (odd index)
        } else {
            1 // first mate (even index)
        }
    }

    /// Get the mate iterator (undefined if not paired)
    pub fn get_mate(&self) -> StringIterator<'a> {
        if self.read % 2 == 1 {
            // odd -> mate is previous
            StringIterator {
                holder: self.holder,
                position: self.position - 2 * self.holder.read_length[self.read - 1] as usize,
                read: self.read - 1,
            }
        } else {
            // even -> mate is next
            StringIterator {
                holder: self.holder,
                position: self.position + 2 * self.holder.read_length[self.read] as usize,
                read: self.read + 1,
            }
        }
    }

    /// Extract the read's 2-bit-packed binary encoding into `destination`,
    /// optionally skipping `shift` nucleotides from the start. The bits are
    /// returned in the holder's internal reversed order — same convention as
    /// storage. `destination` must be pre-zeroed with at least
    /// `(2*(read_len - shift) + 63) / 64` words.
    ///
    /// Port of `CReadHolder::string_iterator::BSeq` (common_util.hpp:303).
    pub fn b_seq(&self, shift: usize, destination: &mut [u64]) {
        let position = self.position + 2 * shift;
        let len = 2 * (self.read_len() - shift);
        let dest_size = len.div_ceil(64);
        self.holder
            .copy_bits(position, position + len, destination, 0, dest_size);
    }

    /// Extract the read's binary encoding in the original (un-reversed) order
    /// with optional reverse-complement. `left_clip`/`right_clip` drop
    /// nucleotides from the original-sequence left/right ends (the holder
    /// stores reversed, so right_clip corresponds to the stored-front side).
    /// `destination` must be pre-zeroed with at least
    /// `(2*(read_len - left_clip - right_clip) + 63) / 64` words.
    ///
    /// Port of `CReadHolder::string_iterator::TrueBSeq` (common_util.hpp:311).
    pub fn true_b_seq(
        &self,
        left_clip: usize,
        right_clip: usize,
        reverse_complement: bool,
        destination: &mut [u64],
    ) {
        // Bit-reverse a single 64-bit word in 2-bit-nucleotide order.
        // Swaps adjacent 2-bit pairs, then nibbles, then bytes, etc.
        fn reverse_word(w: &mut u64) {
            *w = ((*w & 0x3333_3333_3333_3333) << 2) | ((*w >> 2) & 0x3333_3333_3333_3333);
            *w = ((*w & 0x0F0F_0F0F_0F0F_0F0F) << 4) | ((*w >> 4) & 0x0F0F_0F0F_0F0F_0F0F);
            *w = ((*w & 0x00FF_00FF_00FF_00FF) << 8) | ((*w >> 8) & 0x00FF_00FF_00FF_00FF);
            *w = ((*w & 0x0000_FFFF_0000_FFFF) << 16) | ((*w >> 16) & 0x0000_FFFF_0000_FFFF);
            *w = ((*w & 0x0000_0000_FFFF_FFFF) << 32) | ((*w >> 32) & 0x0000_0000_FFFF_FFFF);
        }

        // Sequences are stored reversed, so the "right_clip" of the original
        // sequence sits at the stored-front end.
        let position = self.position + 2 * right_clip;
        let len = 2 * (self.read_len() - right_clip - left_clip);
        let destination_size = len.div_ceil(64);

        if reverse_complement {
            // Reversed already via storage; complement by flipping the high
            // bit of each 2-bit nucleotide (A↔T, C↔G in SKESA's encoding).
            self.holder
                .copy_bits(position, position + len, destination, 0, destination_size);
            for p in 0..destination_size {
                destination[p] ^= 0xAAAA_AAAA_AAAA_AAAA;
            }
            let partial_bits = len % 64;
            if partial_bits > 0 {
                destination[destination_size - 1] &= (1u64 << partial_bits) - 1;
            }
        } else {
            // Shift bits so the sequence's original-left end lands at the high
            // bits, then reverse words and bit-pairs within each word.
            let shift_to_right_end = 64 * destination_size - len;
            self.holder.copy_bits(
                position,
                position + len,
                destination,
                shift_to_right_end,
                destination_size,
            );
            let half = destination_size / 2;
            for p in 0..half {
                destination.swap(p, destination_size - 1 - p);
                reverse_word(&mut destination[p]);
                reverse_word(&mut destination[destination_size - 1 - p]);
            }
            if destination_size % 2 == 1 {
                reverse_word(&mut destination[destination_size / 2]);
            }
        }
    }

    /// Find a one-word k-mer from the original left end without unpacking the read.
    pub(crate) fn find_kmer_p1(
        &self,
        kmer_len: usize,
        mut matches: impl FnMut(u64) -> bool,
    ) -> Option<usize> {
        debug_assert!((1..=32).contains(&kmer_len));
        let last = self.read_len().checked_sub(kmer_len)?;
        let bit_len = 2 * kmer_len;
        let mask = u64::MAX >> (64 - bit_len);
        let storage = self.holder.storage();
        // The holder stores the original left end at the highest bit position.
        for offset in (0..=last).rev() {
            let bit = self.position + 2 * offset;
            let word = bit / 64;
            let shift = bit % 64;
            let mut kmer = storage[word] >> shift;
            if shift + bit_len > 64 {
                kmer |= storage[word + 1] << (64 - shift);
            }
            if matches(kmer & mask) {
                return Some(last - offset);
            }
        }
        None
    }

    /// Get a k-mer iterator for this read
    pub fn kmers_for_read(&self, kmer_len: usize) -> KmerIterator<'a> {
        if kmer_len <= self.holder.read_length[self.read] as usize {
            let mut iter = KmerIterator {
                holder: self.holder,
                read: self.read,
                position: self.position,
                kmer_len: kmer_len as u32,
                position_in_read: 0,
            };
            iter.skip_short_reads();
            iter
        } else {
            self.holder.kmer_end()
        }
    }
}

impl<'a> PartialEq for StringIterator<'a> {
    fn eq(&self, other: &Self) -> bool {
        std::ptr::eq(self.holder, other.holder) && self.read == other.read
    }
}

/// Count matching 2-bit-packed nucleotides from the start of two word streams.
///
/// Port of `CReadHolder::string_iterator::CommomSeqLen` (common_util.hpp:345).
/// `word_len` is the number of `u64` words to compare in both inputs. The
/// result can exceed the actual sequence length when the sequence doesn't
/// fill a whole trailing word — callers clamp with `min(rlen, ...)` as C++
/// does at the single call site in gfa.hpp.
pub fn common_seq_len(seq1: &[u64], seq2: &[u64], word_len: usize) -> usize {
    let n = word_len.min(seq1.len()).min(seq2.len());
    for i in 0..n {
        let a = seq1[i];
        let b = seq2[i];
        if a != b {
            // C++: (ffsll(a ^ b) - 1) / 2 → 0-based position of first differing
            // bit, divided by 2 because each nucleotide is 2 bits.
            return 32 * i + (a ^ b).trailing_zeros() as usize / 2;
        }
    }
    32 * n
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_read_search_and_range_copy_preserve_orientation() {
        let sequence = format!("{}TTACCGGTTAACCGGTTAA{}", "A".repeat(37), "C".repeat(27));
        let mut source = ReadHolder::new(false);
        source.push_back_str("ACGTA");
        source.push_back_str(&sequence);
        let read = source.string_iter_at(1);
        let key = KmerN::<1>::from_ascii_bytes(b"TTACCGGTTAACCGGTTAA").get_val();
        assert_eq!(read.find_kmer_p1(19, |word| word == key), Some(37));

        let mut output = ReadHolder::new(false);
        output.push_back_str("TGCA");
        output.push_read_range(&read, 13..71);
        output.push_read_range(&read, 5..5);
        assert_eq!(output.string_iter_at(0).get(), "TGCA");
        assert_eq!(output.string_iter_at(1).get(), sequence[13..71]);
        assert_eq!(output.string_iter_at(2).get(), "");
    }

    #[test]
    fn test_push_back_and_read() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGT");
        assert_eq!(rh.total_seq(), 4);
        assert_eq!(rh.read_num(), 1);

        let mut si = rh.string_iter();
        assert!(!si.at_end());
        assert_eq!(si.get(), "ACGT");
        si.advance();
        assert!(si.at_end());
    }

    #[test]
    fn test_multiple_reads() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGT");
        rh.push_back_str("TTGG");
        rh.push_back_str("CCAA");
        assert_eq!(rh.total_seq(), 12);
        assert_eq!(rh.read_num(), 3);

        let mut si = rh.string_iter();
        assert_eq!(si.get(), "ACGT");
        si.advance();
        assert_eq!(si.get(), "TTGG");
        si.advance();
        assert_eq!(si.get(), "CCAA");
        si.advance();
        assert!(si.at_end());
    }

    #[test]
    fn test_string_iterator_round_trip_varied_reads() {
        let mut seed = 0x5EED_u64;
        let mut expected = Vec::new();
        let mut rh = ReadHolder::new(false);

        for len in [
            1usize, 2, 3, 4, 5, 7, 8, 15, 16, 31, 32, 33, 63, 64, 65, 127,
        ] {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            let mut state = seed ^ len as u64;
            let seq: String = (0..len)
                .map(|_| {
                    state = state
                        .wrapping_mul(2862933555777941757)
                        .wrapping_add(3037000493);
                    BIN2NT[((state >> 33) & 3) as usize]
                })
                .collect();
            rh.push_back_str(&seq);
            expected.push(seq);
        }

        assert_eq!(rh.read_num(), expected.len());
        assert_eq!(
            rh.total_seq(),
            expected.iter().map(String::len).sum::<usize>()
        );

        let mut actual = Vec::new();
        let mut si = rh.string_iter();
        while !si.at_end() {
            actual.push(si.get());
            si.advance();
        }

        assert_eq!(actual, expected);
    }

    #[test]
    fn test_kmer_iterator() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGTACGT"); // 8bp read

        let mut ki = rh.kmer_iter(4);
        let mut kmers = Vec::new();
        while !ki.at_end() {
            kmers.push(ki.get().to_kmer_string(4));
            ki.advance();
        }
        // 8 - 4 + 1 = 5 kmers
        // K-mers come in reverse order because reads are stored reversed
        assert_eq!(kmers.len(), 5);
        assert_eq!(kmers[0], "ACGT");
        assert_eq!(kmers[1], "TACG");
        assert_eq!(kmers[2], "GTAC");
        assert_eq!(kmers[3], "CGTA");
        assert_eq!(kmers[4], "ACGT");
    }

    #[test]
    fn test_kmer_across_reads() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGT"); // 4bp, only 1 kmer of length 4
        rh.push_back_str("TTGG"); // 4bp, only 1 kmer of length 4

        let mut ki = rh.kmer_iter(4);
        let mut kmers = Vec::new();
        while !ki.at_end() {
            kmers.push(ki.get().to_kmer_string(4));
            ki.advance();
        }
        assert_eq!(kmers.len(), 2);
        assert_eq!(kmers[0], "ACGT");
        assert_eq!(kmers[1], "TTGG");
    }

    #[test]
    fn test_skip_short_reads() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AC"); // too short for kmer_len=4
        rh.push_back_str("ACGTACGT"); // long enough

        let mut ki = rh.kmer_iter(4);
        let mut count = 0;
        while !ki.at_end() {
            ki.advance();
            count += 1;
        }
        assert_eq!(count, 5); // only from the second read
    }

    #[test]
    fn test_max_length() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AC");
        rh.push_back_str("ACGTACGT");
        rh.push_back_str("ACGT");
        assert_eq!(rh.max_length(), 8);
    }

    #[test]
    fn test_kmer_num() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGTACGT"); // 5 kmers of length 4
        rh.push_back_str("ACGT"); // 1 kmer
        rh.push_back_str("AC"); // 0 kmers
        assert_eq!(rh.kmer_num(4), 6);
    }

    #[test]
    fn test_nxx_uses_fractional_threshold_like_cpp() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AA");
        rh.push_back_str("A");
        rh.push_back_str("A");
        rh.push_back_str("A");

        assert_eq!(rh.n50(), 1);
    }

    #[test]
    fn test_paired_reads() {
        let mut rh = ReadHolder::new(true);
        rh.push_back_str("ACGT"); // first mate
        rh.push_back_str("TTGG"); // second mate

        let si = rh.string_iter();
        assert_eq!(si.pair_type(), 1); // first mate
        let mate = si.get_mate();
        assert_eq!(mate.pair_type(), 2); // second mate
        assert_eq!(mate.get(), "TTGG");
    }

    #[test]
    fn test_long_read_crossing_word_boundary() {
        // A read longer than 32 nucleotides crosses u64 word boundaries
        let seq = "ACGTACGTACGTACGTACGTACGTACGTACGTACGT"; // 36bp
        let mut rh = ReadHolder::new(false);
        rh.push_back_str(seq);
        assert_eq!(rh.total_seq(), 36);

        let mut si = rh.string_iter();
        assert_eq!(si.get(), seq);
        si.advance();
        assert!(si.at_end());

        // Verify k-mer extraction (first k-mer from reversed storage = last 21bp of original)
        let ki = rh.kmer_iter(21);
        let first_kmer = ki.get().to_kmer_string(21);
        assert_eq!(first_kmer, &seq[seq.len() - 21..]);
    }

    #[test]
    fn test_clear() {
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("ACGT");
        assert_eq!(rh.read_num(), 1);
        rh.clear();
        assert_eq!(rh.read_num(), 0);
        assert_eq!(rh.total_seq(), 0);
    }

    #[test]
    fn test_common_seq_len_all_match() {
        let a: [u64; 2] = [0xAAAA_BBBB_CCCC_DDDD, 0x1122_3344_5566_7788];
        // All 64 nts of the first word match; differ at the first bit of word 1.
        assert_eq!(common_seq_len(&a, &a, 2), 64);
    }

    #[test]
    fn test_common_seq_len_mismatch_within_first_word() {
        // Two identical words except nucleotide index 2 (bits 4..5 = 0b11 vs 0b00).
        let a: u64 = 0b0011_0000;
        let b: u64 = 0b0000_0000;
        assert_eq!(common_seq_len(&[a], &[b], 1), 2);
    }

    #[test]
    fn test_common_seq_len_mismatch_in_second_word() {
        // First word identical (32 nts match); differ at nt 0 of second word.
        let a = [0u64, 1u64];
        let b = [0u64, 0u64];
        assert_eq!(common_seq_len(&a, &b, 2), 32);
    }

    #[test]
    fn test_common_seq_len_respects_word_len() {
        // Word_len caps the comparison even when inputs are identical beyond.
        let a = [0u64, 0u64, 0u64];
        let b = [0u64, 0u64, 0u64];
        assert_eq!(common_seq_len(&a, &b, 1), 32);
    }

    #[test]
    fn test_b_seq_returns_stored_reversed_bits() {
        // "AAAC" → stored as C,A,A,A (SKESA encoding A=0, C=1) → low byte 0x01.
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AAAC");
        let si = rh.string_iter();
        let mut dest = [0u64; 1];
        si.b_seq(0, &mut dest);
        assert_eq!(dest[0], 0x01);
    }

    #[test]
    fn test_true_b_seq_forward_order_restores_read() {
        // rev_comp=false should un-reverse storage back to original A,A,A,C.
        // Slot layout (LSB-first): A(0), A(0), A(0), C(1) → 0x40.
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AAAC");
        let si = rh.string_iter();
        let mut dest = [0u64; 1];
        si.true_b_seq(0, 0, false, &mut dest);
        assert_eq!(dest[0], 0x40);
    }

    #[test]
    fn test_true_b_seq_reverse_complement() {
        // rc("AAAC") = "GTTT" → slots G(3),T(2),T(2),T(2) → 0xAB.
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AAAC");
        let si = rh.string_iter();
        let mut dest = [0u64; 1];
        si.true_b_seq(0, 0, true, &mut dest);
        assert_eq!(dest[0], 0xAB);
    }

    #[test]
    fn test_b_seq_respects_shift() {
        // "AAAC" with shift=1 skips the leftmost 'A' in original; stored is
        // reversed so the shift is applied at the stored-front. After shift=1
        // we extract 3 nucleotides starting at stored-slot 1: A,A,A → 0.
        let mut rh = ReadHolder::new(false);
        rh.push_back_str("AAAC");
        let si = rh.string_iter();
        let mut dest = [0u64; 1];
        si.b_seq(1, &mut dest);
        assert_eq!(dest[0], 0x00);
    }
}
