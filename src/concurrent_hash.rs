/// Concurrent k-mer hash map and counter.
///
/// Port of SKESA's CKmerHashMap and CKmerHashCount from concurrenthash.hpp.
///
/// This initial implementation uses a simpler approach (sharded mutexes) for
/// correctness while matching the C++ interface. The lock-free open-addressing
/// scheme from the C++ code will be implemented during optimization.
use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;

use crate::histogram::Bins;
use crate::kmer::{precision_for_kmer, Kmer, KmerN, MAX_KMER};
use crate::large_int::oahash64;

/// Atomic k-mer counter matching SKESA's SKmerCounter.
/// Lower 32 bits: total count, Upper 32 bits: plus-strand count.
///
/// The packed counter has the same limit as C++ SKESA: per-k-mer totals are
/// expected to stay below `u32::MAX`. Overflow is not saturated; raw `u64`
/// addition wraps/carries into the upper packed field.
#[derive(Debug)]
pub struct KmerCounter {
    pub data: AtomicU64,
}

impl KmerCounter {
    pub fn new() -> Self {
        KmerCounter {
            data: AtomicU64::new(0),
        }
    }

    /// Atomically increment counter. Returns new total count.
    pub fn increment(&self, is_plus: bool) -> u32 {
        let inc = if is_plus { (1u64 << 32) + 1 } else { 1 };
        let old = self.data.fetch_add(inc, Ordering::Relaxed);
        ((old & 0xFFFFFFFF) + 1) as u32
    }

    /// Get total count (lower 32 bits)
    pub fn count(&self) -> u32 {
        (self.data.load(Ordering::Relaxed) & 0xFFFFFFFF) as u32
    }

    /// Get plus-strand count (upper 32 bits)
    pub fn plus_count(&self) -> u32 {
        (self.data.load(Ordering::Relaxed) >> 32) as u32
    }

    /// Load raw value
    pub fn load(&self) -> u64 {
        self.data.load(Ordering::Relaxed)
    }

    /// Store raw value
    pub fn store(&self, val: u64) {
        self.data.store(val, Ordering::Relaxed);
    }
}

impl Default for KmerCounter {
    fn default() -> Self {
        Self::new()
    }
}

impl Clone for KmerCounter {
    fn clone(&self) -> Self {
        KmerCounter {
            data: AtomicU64::new(self.data.load(Ordering::Relaxed)),
        }
    }
}

const BUCKET_BLOCK: usize = 8;

trait HashBucketKey: Copy + Eq {
    fn bucket_hash(&self) -> u64;
}

impl HashBucketKey for u64 {
    fn bucket_hash(&self) -> u64 {
        oahash64(*self)
    }
}

impl<const N: usize> HashBucketKey for KmerN<N> {
    fn bucket_hash(&self) -> u64 {
        self.oahash()
    }
}

struct HashBucket<K: HashBucketKey> {
    cells: [Option<(K, KmerCounter)>; BUCKET_BLOCK],
    /// Spill entries are stored tail-to-head so push-front is amortized O(1).
    /// Iterate in reverse to match C++ `CForwardList` head-to-tail order.
    extra: Vec<(K, KmerCounter)>,
}

impl<K: HashBucketKey> HashBucket<K> {
    fn new() -> Self {
        Self {
            cells: std::array::from_fn(|_| None),
            extra: Vec::new(),
        }
    }

    fn update_count(&mut self, key: K, hint: usize, is_plus: bool) -> bool {
        if let Some(counter) = self.find_counter(&key, hint) {
            return counter.increment(is_plus) == 1;
        }
        let counter = KmerCounter::new();
        let is_new = counter.increment(is_plus) == 1;
        self.place_counter(key, hint, counter);
        is_new
    }

    fn increment_if_present(&self, key: &K, hint: usize, is_plus: bool) -> Option<bool> {
        self.find_counter(key, hint)
            .map(|counter| counter.increment(is_plus) == 1)
    }

    fn place_counter(&mut self, key: K, hint: usize, counter: KmerCounter) {
        if let Some((key, counter)) = self.place_counter_cell(key, hint, counter) {
            self.extra.push((key, counter));
        }
    }

    fn place_counter_cell(
        &mut self,
        key: K,
        hint: usize,
        counter: KmerCounter,
    ) -> Option<(K, KmerCounter)> {
        if self.cells[hint].is_none() {
            self.cells[hint] = Some((key, counter));
            return None;
        }
        for shift in 0..BUCKET_BLOCK {
            if shift != hint && self.cells[shift].is_none() {
                self.cells[shift] = Some((key, counter));
                return None;
            }
        }
        Some((key, counter))
    }

    fn find_counter(&self, key: &K, hint: usize) -> Option<&KmerCounter> {
        match self.cells[hint].as_ref() {
            None => return None,
            Some((stored, counter)) if stored == key => return Some(counter),
            Some(_) => {}
        }
        for shift in 0..BUCKET_BLOCK {
            if shift == hint {
                continue;
            }
            match self.cells[shift].as_ref() {
                None => return None,
                Some((stored, counter)) if stored == key => return Some(counter),
                Some(_) => {}
            }
        }
        self.extra
            .iter()
            .rev()
            .find(|(stored, _)| stored == key)
            .map(|(_, counter)| counter)
    }

    fn retain_min_count(&mut self, min_count: u32, table_size: usize) {
        let mut survivors = Vec::with_capacity(self.len());
        let mut spill_survivors = Vec::new();
        for cell in &mut self.cells {
            if let Some((key, counter)) = cell.take() {
                if counter.count() >= min_count {
                    survivors.push((key, counter));
                }
            }
        }
        for (key, counter) in self.extra.drain(..).rev() {
            if counter.count() >= min_count {
                survivors.push((key, counter));
            }
        }
        for (key, counter) in survivors {
            let hint = (key.bucket_hash() as usize % table_size) % BUCKET_BLOCK;
            if let Some(spill) = self.place_counter_cell(key, hint, counter) {
                spill_survivors.push(spill);
            }
        }
        self.extra = spill_survivors.into_iter().rev().collect();
    }

    fn len(&self) -> usize {
        self.cells.iter().filter(|cell| cell.is_some()).count() + self.extra.len()
    }
}

fn insert_counter_into_buckets<K: HashBucketKey>(
    buckets: &[Mutex<HashBucket<K>>],
    key: K,
    counter: KmerCounter,
) {
    let (bucket, hint) = bucket_pos(key.bucket_hash(), buckets.len());
    buckets[bucket]
        .lock()
        .unwrap()
        .place_counter(key, hint, counter);
}

fn rehash_buckets<K: HashBucketKey>(
    old_buckets: &[Mutex<HashBucket<K>>],
    new_buckets: &[Mutex<HashBucket<K>>],
) {
    rehash_buckets_range(old_buckets, new_buckets, 0, old_buckets.len());
}

fn rehash_buckets_range<K: HashBucketKey>(
    old_buckets: &[Mutex<HashBucket<K>>],
    new_buckets: &[Mutex<HashBucket<K>>],
    bucket_from: usize,
    bucket_to: usize,
) {
    for bucket in &old_buckets[bucket_from..bucket_to] {
        let bucket = bucket.lock().unwrap();
        for (key, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            insert_counter_into_buckets(new_buckets, *key, counter.clone());
        }
    }
}

fn rehash_buckets_parallel<K: HashBucketKey + Send + Sync + 'static>(
    old_buckets: &[Mutex<HashBucket<K>>],
    new_buckets: &[Mutex<HashBucket<K>>],
    ncores: usize,
) {
    let ncores = ncores.max(1);
    if ncores == 1 || old_buckets.len() <= 1 {
        rehash_buckets(old_buckets, new_buckets);
        return;
    }

    let step = old_buckets.len().div_ceil(ncores);
    std::thread::scope(|scope| {
        for chunk in 0..ncores {
            let bucket_from = step * chunk;
            let bucket_to = (bucket_from + step).min(old_buckets.len());
            if bucket_from < bucket_to {
                scope.spawn(move || {
                    rehash_buckets_range(old_buckets, new_buckets, bucket_from, bucket_to);
                });
            }
        }
    });
}

fn bucket_count_for_estimate(estimated_size: usize) -> usize {
    estimated_size.div_ceil(BUCKET_BLOCK)
}

fn bucket_pos(hash: u64, bucket_count: usize) -> (usize, usize) {
    let table_size = bucket_count * BUCKET_BLOCK;
    let index = (hash as usize) % table_size;
    (index / BUCKET_BLOCK, index % BUCKET_BLOCK)
}

/// Concurrent k-mer hash count table.
///
/// Uses SKESA-shaped 8-cell hash buckets guarded by per-bucket mutexes. This
/// keeps selected-precision k-mer keys inline in the bucket cell, matching the
/// storage shape of `SHashBlock<LargeInt<N>, SKmerCounter, 8>` more closely
/// than a standard-library hash table while preserving Rust ownership.
pub struct KmerHashCount {
    storage: HashStorage,
    kmer_len: usize,
}

enum HashStorage {
    Single(Vec<Mutex<HashBucket<u64>>>),
    Words2(Vec<Mutex<HashBucket<KmerN<2>>>>),
    Words3(Vec<Mutex<HashBucket<KmerN<3>>>>),
    Words4(Vec<Mutex<HashBucket<KmerN<4>>>>),
    Words5(Vec<Mutex<HashBucket<KmerN<5>>>>),
    Words6(Vec<Mutex<HashBucket<KmerN<6>>>>),
    Words7(Vec<Mutex<HashBucket<KmerN<7>>>>),
    Words8(Vec<Mutex<HashBucket<KmerN<8>>>>),
    Words9(Vec<Mutex<HashBucket<KmerN<9>>>>),
    Words10(Vec<Mutex<HashBucket<KmerN<10>>>>),
    Words11(Vec<Mutex<HashBucket<KmerN<11>>>>),
    Words12(Vec<Mutex<HashBucket<KmerN<12>>>>),
    Words13(Vec<Mutex<HashBucket<KmerN<13>>>>),
    Words14(Vec<Mutex<HashBucket<KmerN<14>>>>),
    Words15(Vec<Mutex<HashBucket<KmerN<15>>>>),
    Words16(Vec<Mutex<HashBucket<KmerN<16>>>>),
}

macro_rules! with_hash_storage_buckets {
    ($storage:expr, $buckets:ident, $body:expr) => {
        match $storage {
            HashStorage::Single($buckets) => $body,
            HashStorage::Words2($buckets) => $body,
            HashStorage::Words3($buckets) => $body,
            HashStorage::Words4($buckets) => $body,
            HashStorage::Words5($buckets) => $body,
            HashStorage::Words6($buckets) => $body,
            HashStorage::Words7($buckets) => $body,
            HashStorage::Words8($buckets) => $body,
            HashStorage::Words9($buckets) => $body,
            HashStorage::Words10($buckets) => $body,
            HashStorage::Words11($buckets) => $body,
            HashStorage::Words12($buckets) => $body,
            HashStorage::Words13($buckets) => $body,
            HashStorage::Words14($buckets) => $body,
            HashStorage::Words15($buckets) => $body,
            HashStorage::Words16($buckets) => $body,
        }
    };
}

macro_rules! with_hash_storage_bucket_pair {
    ($old_storage:expr, $new_storage:expr, $old_buckets:ident, $new_buckets:ident, $body:expr) => {
        match ($old_storage, $new_storage) {
            (HashStorage::Single($old_buckets), HashStorage::Single($new_buckets)) => $body,
            (HashStorage::Words2($old_buckets), HashStorage::Words2($new_buckets)) => $body,
            (HashStorage::Words3($old_buckets), HashStorage::Words3($new_buckets)) => $body,
            (HashStorage::Words4($old_buckets), HashStorage::Words4($new_buckets)) => $body,
            (HashStorage::Words5($old_buckets), HashStorage::Words5($new_buckets)) => $body,
            (HashStorage::Words6($old_buckets), HashStorage::Words6($new_buckets)) => $body,
            (HashStorage::Words7($old_buckets), HashStorage::Words7($new_buckets)) => $body,
            (HashStorage::Words8($old_buckets), HashStorage::Words8($new_buckets)) => $body,
            (HashStorage::Words9($old_buckets), HashStorage::Words9($new_buckets)) => $body,
            (HashStorage::Words10($old_buckets), HashStorage::Words10($new_buckets)) => $body,
            (HashStorage::Words11($old_buckets), HashStorage::Words11($new_buckets)) => $body,
            (HashStorage::Words12($old_buckets), HashStorage::Words12($new_buckets)) => $body,
            (HashStorage::Words13($old_buckets), HashStorage::Words13($new_buckets)) => $body,
            (HashStorage::Words14($old_buckets), HashStorage::Words14($new_buckets)) => $body,
            (HashStorage::Words15($old_buckets), HashStorage::Words15($new_buckets)) => $body,
            (HashStorage::Words16($old_buckets), HashStorage::Words16($new_buckets)) => $body,
            _ => unreachable!("replacement storage must keep the same k-mer precision"),
        }
    };
}

macro_rules! with_hash_storage_words_buckets {
    ($storage:expr, $buckets:ident, $body:expr) => {
        match $storage {
            HashStorage::Words2($buckets) => $body,
            HashStorage::Words3($buckets) => $body,
            HashStorage::Words4($buckets) => $body,
            HashStorage::Words5($buckets) => $body,
            HashStorage::Words6($buckets) => $body,
            HashStorage::Words7($buckets) => $body,
            HashStorage::Words8($buckets) => $body,
            HashStorage::Words9($buckets) => $body,
            HashStorage::Words10($buckets) => $body,
            HashStorage::Words11($buckets) => $body,
            HashStorage::Words12($buckets) => $body,
            HashStorage::Words13($buckets) => $body,
            HashStorage::Words14($buckets) => $body,
            HashStorage::Words15($buckets) => $body,
            HashStorage::Words16($buckets) => $body,
            HashStorage::Single(_) => unreachable!("single-word storage is handled separately"),
        }
    };
}

impl KmerHashCount {
    pub fn new(kmer_len: usize, estimated_size: usize) -> Self {
        assert!(
            (1..=MAX_KMER).contains(&kmer_len),
            "k-mer length must be in supported SKESA range 1..={MAX_KMER}"
        );
        let bucket_count = bucket_count_for_estimate(estimated_size);
        macro_rules! kmer_n_buckets {
            () => {
                (0..bucket_count)
                    .map(|_| Mutex::new(HashBucket::new()))
                    .collect()
            };
        }
        let storage = match precision_for_kmer(kmer_len) {
            1 => HashStorage::Single(
                (0..bucket_count)
                    .map(|_| Mutex::new(HashBucket::new()))
                    .collect(),
            ),
            2 => HashStorage::Words2(kmer_n_buckets!()),
            3 => HashStorage::Words3(kmer_n_buckets!()),
            4 => HashStorage::Words4(kmer_n_buckets!()),
            5 => HashStorage::Words5(kmer_n_buckets!()),
            6 => HashStorage::Words6(kmer_n_buckets!()),
            7 => HashStorage::Words7(kmer_n_buckets!()),
            8 => HashStorage::Words8(kmer_n_buckets!()),
            9 => HashStorage::Words9(kmer_n_buckets!()),
            10 => HashStorage::Words10(kmer_n_buckets!()),
            11 => HashStorage::Words11(kmer_n_buckets!()),
            12 => HashStorage::Words12(kmer_n_buckets!()),
            13 => HashStorage::Words13(kmer_n_buckets!()),
            14 => HashStorage::Words14(kmer_n_buckets!()),
            15 => HashStorage::Words15(kmer_n_buckets!()),
            16 => HashStorage::Words16(kmer_n_buckets!()),
            _ => unreachable!("validated k-mer length should dispatch to precision 1..=16"),
        };
        KmerHashCount { storage, kmer_len }
    }

    /// Number of addressable hash cells, matching C++ `CKmerHashMap::TableSize`.
    pub fn table_size(&self) -> usize {
        self.bucket_count() * BUCKET_BLOCK
    }

    fn bucket_count(&self) -> usize {
        with_hash_storage_buckets!(&self.storage, buckets, buckets.len())
    }

    /// Rebuild into a larger bucket table, preserving raw packed counters.
    ///
    /// This is the serial equivalent of C++ `RehashOtherBuckets`: traverse old
    /// buckets in bucket/cell/spill order and reinsert each element into the new
    /// table with the new table size.
    pub fn rehash(&mut self, estimated_size: usize) {
        self.rehash_with_ncores(estimated_size, 1);
    }

    /// Rebuild into a larger bucket table using C++-shaped bucket-range jobs.
    pub fn rehash_with_ncores(&mut self, estimated_size: usize, ncores: usize) {
        let mut replacement = KmerHashCount::new(self.kmer_len, estimated_size);
        with_hash_storage_bucket_pair!(
            &self.storage,
            &mut replacement.storage,
            old,
            new,
            rehash_buckets_parallel(old, new, ncores)
        );
        *self = replacement;
    }

    /// Single-word key (precision=1). Caller must ensure kmer_len ≤ 32.
    fn kmer_key_single(kmer: &Kmer) -> u64 {
        kmer.as_words()[0]
    }

    /// Update count for a kmer. Returns true if this was a new insertion.
    pub fn update_count(&self, kmer: &Kmer, is_plus: bool) -> bool {
        if self.table_size() == 0 {
            return false;
        }
        match &self.storage {
            HashStorage::Single(buckets) => {
                let key = Self::kmer_key_single(kmer);
                let (bucket, hint) = bucket_pos(oahash64(key), buckets.len());
                buckets[bucket]
                    .lock()
                    .unwrap()
                    .update_count(key, hint, is_plus)
            }
            HashStorage::Words2(_) => self.update_count_n::<2>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words3(_) => self.update_count_n::<3>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words4(_) => self.update_count_n::<4>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words5(_) => self.update_count_n::<5>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words6(_) => self.update_count_n::<6>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words7(_) => self.update_count_n::<7>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words8(_) => self.update_count_n::<8>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words9(_) => self.update_count_n::<9>(&KmerN::from_runtime(kmer), is_plus),
            HashStorage::Words10(_) => {
                self.update_count_n::<10>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words11(_) => {
                self.update_count_n::<11>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words12(_) => {
                self.update_count_n::<12>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words13(_) => {
                self.update_count_n::<13>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words14(_) => {
                self.update_count_n::<14>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words15(_) => {
                self.update_count_n::<15>(&KmerN::from_runtime(kmer), is_plus)
            }
            HashStorage::Words16(_) => {
                self.update_count_n::<16>(&KmerN::from_runtime(kmer), is_plus)
            }
        }
    }

    /// Update count for a precision-specific kmer. Returns true if inserted.
    pub fn update_count_n<const N: usize>(&self, kmer: &KmerN<N>, is_plus: bool) -> bool {
        if self.table_size() == 0 {
            return false;
        }
        macro_rules! update {
            ($buckets:expr, $m:literal) => {{
                let key = KmerN::<$m>::from_words(kmer.as_words());
                let (bucket, hint) = bucket_pos(key.oahash(), $buckets.len());
                $buckets[bucket]
                    .lock()
                    .unwrap()
                    .update_count(key, hint, is_plus)
            }};
        }
        match &self.storage {
            HashStorage::Single(buckets) if N == 1 => {
                let key = kmer.get_val();
                let (bucket, hint) = bucket_pos(oahash64(key), buckets.len());
                buckets[bucket]
                    .lock()
                    .unwrap()
                    .update_count(key, hint, is_plus)
            }
            HashStorage::Words2(shards) if N == 2 => update!(shards, 2),
            HashStorage::Words3(shards) if N == 3 => update!(shards, 3),
            HashStorage::Words4(shards) if N == 4 => update!(shards, 4),
            HashStorage::Words5(shards) if N == 5 => update!(shards, 5),
            HashStorage::Words6(shards) if N == 6 => update!(shards, 6),
            HashStorage::Words7(shards) if N == 7 => update!(shards, 7),
            HashStorage::Words8(shards) if N == 8 => update!(shards, 8),
            HashStorage::Words9(shards) if N == 9 => update!(shards, 9),
            HashStorage::Words10(shards) if N == 10 => update!(shards, 10),
            HashStorage::Words11(shards) if N == 11 => update!(shards, 11),
            HashStorage::Words12(shards) if N == 12 => update!(shards, 12),
            HashStorage::Words13(shards) if N == 13 => update!(shards, 13),
            HashStorage::Words14(shards) if N == 14 => update!(shards, 14),
            HashStorage::Words15(shards) if N == 15 => update!(shards, 15),
            HashStorage::Words16(shards) if N == 16 => update!(shards, 16),
            _ => panic!("kmer precision does not match KmerHashCount storage"),
        }
    }

    /// Increment a precision-specific kmer only if it is already present.
    ///
    /// This mirrors the first `Find` branch inside C++ `CKmerHashCount::UpdateCounts`,
    /// where an existing table entry is counted before Bloom-threshold gating is
    /// applied to missing entries.
    pub fn increment_if_present_n<const N: usize>(
        &self,
        kmer: &KmerN<N>,
        is_plus: bool,
    ) -> Option<bool> {
        if self.table_size() == 0 {
            return None;
        }
        macro_rules! increment {
            ($buckets:expr, $m:literal) => {{
                let key = KmerN::<$m>::from_words(kmer.as_words());
                let (bucket, hint) = bucket_pos(key.oahash(), $buckets.len());
                $buckets[bucket]
                    .lock()
                    .unwrap()
                    .increment_if_present(&key, hint, is_plus)
            }};
        }
        match &self.storage {
            HashStorage::Single(buckets) if N == 1 => {
                let key = kmer.get_val();
                let (bucket, hint) = bucket_pos(oahash64(key), buckets.len());
                buckets[bucket]
                    .lock()
                    .unwrap()
                    .increment_if_present(&key, hint, is_plus)
            }
            HashStorage::Words2(shards) if N == 2 => increment!(shards, 2),
            HashStorage::Words3(shards) if N == 3 => increment!(shards, 3),
            HashStorage::Words4(shards) if N == 4 => increment!(shards, 4),
            HashStorage::Words5(shards) if N == 5 => increment!(shards, 5),
            HashStorage::Words6(shards) if N == 6 => increment!(shards, 6),
            HashStorage::Words7(shards) if N == 7 => increment!(shards, 7),
            HashStorage::Words8(shards) if N == 8 => increment!(shards, 8),
            HashStorage::Words9(shards) if N == 9 => increment!(shards, 9),
            HashStorage::Words10(shards) if N == 10 => increment!(shards, 10),
            HashStorage::Words11(shards) if N == 11 => increment!(shards, 11),
            HashStorage::Words12(shards) if N == 12 => increment!(shards, 12),
            HashStorage::Words13(shards) if N == 13 => increment!(shards, 13),
            HashStorage::Words14(shards) if N == 14 => increment!(shards, 14),
            HashStorage::Words15(shards) if N == 15 => increment!(shards, 15),
            HashStorage::Words16(shards) if N == 16 => increment!(shards, 16),
            _ => panic!("kmer precision does not match KmerHashCount storage"),
        }
    }

    /// Find a kmer's count. Returns None if not found.
    pub fn find_count(&self, kmer: &Kmer) -> Option<u32> {
        if self.table_size() == 0 {
            return None;
        }
        match &self.storage {
            HashStorage::Single(buckets) => {
                let key = Self::kmer_key_single(kmer);
                let (bucket, hint) = bucket_pos(oahash64(key), buckets.len());
                buckets[bucket]
                    .lock()
                    .unwrap()
                    .find_counter(&key, hint)
                    .map(|counter| counter.count())
            }
            HashStorage::Words2(_) => self.find_count_n::<2>(&KmerN::from_runtime(kmer)),
            HashStorage::Words3(_) => self.find_count_n::<3>(&KmerN::from_runtime(kmer)),
            HashStorage::Words4(_) => self.find_count_n::<4>(&KmerN::from_runtime(kmer)),
            HashStorage::Words5(_) => self.find_count_n::<5>(&KmerN::from_runtime(kmer)),
            HashStorage::Words6(_) => self.find_count_n::<6>(&KmerN::from_runtime(kmer)),
            HashStorage::Words7(_) => self.find_count_n::<7>(&KmerN::from_runtime(kmer)),
            HashStorage::Words8(_) => self.find_count_n::<8>(&KmerN::from_runtime(kmer)),
            HashStorage::Words9(_) => self.find_count_n::<9>(&KmerN::from_runtime(kmer)),
            HashStorage::Words10(_) => self.find_count_n::<10>(&KmerN::from_runtime(kmer)),
            HashStorage::Words11(_) => self.find_count_n::<11>(&KmerN::from_runtime(kmer)),
            HashStorage::Words12(_) => self.find_count_n::<12>(&KmerN::from_runtime(kmer)),
            HashStorage::Words13(_) => self.find_count_n::<13>(&KmerN::from_runtime(kmer)),
            HashStorage::Words14(_) => self.find_count_n::<14>(&KmerN::from_runtime(kmer)),
            HashStorage::Words15(_) => self.find_count_n::<15>(&KmerN::from_runtime(kmer)),
            HashStorage::Words16(_) => self.find_count_n::<16>(&KmerN::from_runtime(kmer)),
        }
    }

    /// Find a precision-specific kmer's count. Returns None if not found.
    pub fn find_count_n<const N: usize>(&self, kmer: &KmerN<N>) -> Option<u32> {
        if self.table_size() == 0 {
            return None;
        }
        macro_rules! find {
            ($buckets:expr, $m:literal) => {{
                let key = KmerN::<$m>::from_words(kmer.as_words());
                let (bucket, hint) = bucket_pos(key.oahash(), $buckets.len());
                $buckets[bucket]
                    .lock()
                    .unwrap()
                    .find_counter(&key, hint)
                    .map(|counter| counter.count())
            }};
        }
        match &self.storage {
            HashStorage::Single(buckets) if N == 1 => {
                let key = kmer.get_val();
                let (bucket, hint) = bucket_pos(oahash64(key), buckets.len());
                buckets[bucket]
                    .lock()
                    .unwrap()
                    .find_counter(&key, hint)
                    .map(|counter| counter.count())
            }
            HashStorage::Words2(shards) if N == 2 => find!(shards, 2),
            HashStorage::Words3(shards) if N == 3 => find!(shards, 3),
            HashStorage::Words4(shards) if N == 4 => find!(shards, 4),
            HashStorage::Words5(shards) if N == 5 => find!(shards, 5),
            HashStorage::Words6(shards) if N == 6 => find!(shards, 6),
            HashStorage::Words7(shards) if N == 7 => find!(shards, 7),
            HashStorage::Words8(shards) if N == 8 => find!(shards, 8),
            HashStorage::Words9(shards) if N == 9 => find!(shards, 9),
            HashStorage::Words10(shards) if N == 10 => find!(shards, 10),
            HashStorage::Words11(shards) if N == 11 => find!(shards, 11),
            HashStorage::Words12(shards) if N == 12 => find!(shards, 12),
            HashStorage::Words13(shards) if N == 13 => find!(shards, 13),
            HashStorage::Words14(shards) if N == 14 => find!(shards, 14),
            HashStorage::Words15(shards) if N == 15 => find!(shards, 15),
            HashStorage::Words16(shards) if N == 16 => find!(shards, 16),
            _ => panic!("kmer precision does not match KmerHashCount storage"),
        }
    }

    /// Get histogram of k-mer counts (count_value, frequency)
    pub fn get_bins(&self) -> Bins {
        let mut count_freq: HashMap<i32, usize> = HashMap::new();
        with_hash_storage_buckets!(&self.storage, buckets, {
            bins_from_buckets(buckets, &mut count_freq)
        });
        let mut bins: Bins = count_freq.into_iter().collect();
        bins.sort_by_key(|b| b.0);
        bins
    }

    /// Remove k-mers with count below min_count
    pub fn remove_low_count(&self, min_count: u32) {
        self.remove_low_count_with_ncores(min_count, 1);
    }

    /// Remove low-count k-mers using independent bucket-range jobs.
    pub fn remove_low_count_with_ncores(&self, min_count: u32, ncores: usize) {
        with_hash_storage_buckets!(&self.storage, buckets, {
            retain_buckets_parallel(buckets, min_count, ncores)
        });
    }

    /// Total number of k-mers in the table
    pub fn size(&self) -> usize {
        with_hash_storage_buckets!(&self.storage, buckets, {
            buckets.iter().map(|s| s.lock().unwrap().len()).sum()
        })
    }

    /// K-mer length
    pub fn kmer_len(&self) -> usize {
        self.kmer_len
    }

    /// Iterate over all k-mers and their counts.
    /// Calls `f(kmer_words, count, plus_count)` for each entry.
    /// For the single-word path the temporary key buffer is recycled.
    pub fn for_each<F: FnMut(&[u64], u32, u32)>(&self, mut f: F) {
        match &self.storage {
            HashStorage::Single(buckets) => for_each_bucket_u64(buckets, &mut f),
            words => {
                with_hash_storage_words_buckets!(words, buckets, for_each_bucket_n(buckets, &mut f))
            }
        }
    }

    /// Iterate over all k-mers with their raw data.
    /// Calls `f(kmer_words, raw_data)` for each entry.
    pub fn for_each_raw<F: FnMut(&[u64], u64)>(&self, mut f: F) {
        match &self.storage {
            HashStorage::Single(buckets) => for_each_bucket_u64_raw(buckets, &mut f),
            words => {
                with_hash_storage_words_buckets!(
                    words,
                    buckets,
                    for_each_bucket_n_raw(buckets, &mut f)
                )
            }
        }
    }
}

fn bins_from_buckets<K: HashBucketKey>(
    buckets: &[Mutex<HashBucket<K>>],
    count_freq: &mut HashMap<i32, usize>,
) {
    for bucket in buckets {
        let bucket = bucket.lock().unwrap();
        for (_, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            let count = counter.count() as i32;
            *count_freq.entry(count).or_insert(0) += 1;
        }
    }
}

fn retain_buckets<K: HashBucketKey>(buckets: &[Mutex<HashBucket<K>>], min_count: u32) {
    retain_buckets_range(buckets, min_count, 0, buckets.len());
}

fn retain_buckets_range<K: HashBucketKey>(
    buckets: &[Mutex<HashBucket<K>>],
    min_count: u32,
    bucket_from: usize,
    bucket_to: usize,
) {
    let table_size = buckets.len() * BUCKET_BLOCK;
    for bucket in &buckets[bucket_from..bucket_to] {
        bucket
            .lock()
            .unwrap()
            .retain_min_count(min_count, table_size);
    }
}

fn retain_buckets_parallel<K: HashBucketKey + Send + Sync + 'static>(
    buckets: &[Mutex<HashBucket<K>>],
    min_count: u32,
    ncores: usize,
) {
    let ncores = ncores.max(1);
    if ncores == 1 || buckets.len() <= 1 {
        retain_buckets(buckets, min_count);
        return;
    }

    let step = buckets.len().div_ceil(ncores);
    std::thread::scope(|scope| {
        for chunk in 0..ncores {
            let bucket_from = step * chunk;
            let bucket_to = (bucket_from + step).min(buckets.len());
            if bucket_from < bucket_to {
                scope.spawn(move || {
                    retain_buckets_range(buckets, min_count, bucket_from, bucket_to);
                });
            }
        }
    });
}

fn for_each_bucket_u64<F: FnMut(&[u64], u32, u32)>(buckets: &[Mutex<HashBucket<u64>>], f: &mut F) {
    let mut buf = [0u64; 1];
    for bucket in buckets {
        let bucket = bucket.lock().unwrap();
        for (key, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            buf[0] = *key;
            f(&buf, counter.count(), counter.plus_count());
        }
    }
}

fn for_each_bucket_n<const N: usize, F: FnMut(&[u64], u32, u32)>(
    buckets: &[Mutex<HashBucket<KmerN<N>>>],
    f: &mut F,
) {
    for bucket in buckets {
        let bucket = bucket.lock().unwrap();
        for (key, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            f(key.as_words(), counter.count(), counter.plus_count());
        }
    }
}

fn for_each_bucket_u64_raw<F: FnMut(&[u64], u64)>(buckets: &[Mutex<HashBucket<u64>>], f: &mut F) {
    let mut buf = [0u64; 1];
    for bucket in buckets {
        let bucket = bucket.lock().unwrap();
        for (key, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            buf[0] = *key;
            f(&buf, counter.load());
        }
    }
}

fn for_each_bucket_n_raw<const N: usize, F: FnMut(&[u64], u64)>(
    buckets: &[Mutex<HashBucket<KmerN<N>>>],
    f: &mut F,
) {
    for bucket in buckets {
        let bucket = bucket.lock().unwrap();
        for (key, counter) in bucket
            .cells
            .iter()
            .flatten()
            .chain(bucket.extra.iter().rev())
        {
            f(key.as_words(), counter.load());
        }
    }
}

/// K-mer hash counter orchestration type reserved for `--hash_count` assembly.
///
/// This is not yet wired into the assembly path as a full CKmerHashCounter port.
// Retained for the incomplete `--hash_count` assembly mode port. The lower-level
// hash table is used today, but this orchestration type is not wired in yet.
#[allow(dead_code)]
pub struct KmerHashCounter {
    hash_table: KmerHashCount,
    kmer_len: usize,
    min_count: usize,
    is_stranded: bool,
}

impl KmerHashCounter {
    /// Access the underlying hash table
    pub fn kmers(&self) -> &KmerHashCount {
        &self.hash_table
    }

    /// Access the underlying hash table mutably
    pub fn kmers_mut(&mut self) -> &mut KmerHashCount {
        &mut self.hash_table
    }

    /// K-mer length
    pub fn kmer_len(&self) -> usize {
        self.kmer_len
    }

    /// Whether stranded counting is enabled
    pub fn is_stranded(&self) -> bool {
        self.is_stranded
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_kmer_counter_increment() {
        let counter = KmerCounter::new();
        assert_eq!(counter.count(), 0);

        counter.increment(true);
        assert_eq!(counter.count(), 1);
        assert_eq!(counter.plus_count(), 1);

        counter.increment(false);
        assert_eq!(counter.count(), 2);
        assert_eq!(counter.plus_count(), 1);
    }

    #[test]
    fn test_kmer_counter_preserves_cpp_count_spill_behavior() {
        let counter = KmerCounter::new();
        counter.store(u32::MAX as u64);

        assert_eq!(counter.increment(false), 0);
        assert_eq!(counter.count(), 0);
        assert_eq!(counter.plus_count(), 1);
        assert_eq!(counter.load(), 1u64 << 32);
    }

    #[test]
    fn test_hash_count_basic() {
        let hc = KmerHashCount::new(21, 1000);
        let kmer = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");

        // First insert
        assert!(hc.update_count(&kmer, true));
        assert_eq!(hc.find_count(&kmer), Some(1));

        // Second insert
        assert!(!hc.update_count(&kmer, false));
        assert_eq!(hc.find_count(&kmer), Some(2));

        assert_eq!(hc.size(), 1);
    }

    #[test]
    fn test_hash_count_multiple_kmers() {
        let hc = KmerHashCount::new(21, 1000);
        let k1 = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let k2 = Kmer::from_kmer_str("TTTTTTTTTTTTTTTTTTTTT");
        let k3 = Kmer::from_kmer_str("AAAAAAAAAAAAAAAAAAAAA");

        hc.update_count(&k1, true);
        hc.update_count(&k1, true);
        hc.update_count(&k2, false);
        hc.update_count(&k3, true);
        hc.update_count(&k3, true);
        hc.update_count(&k3, true);

        assert_eq!(hc.find_count(&k1), Some(2));
        assert_eq!(hc.find_count(&k2), Some(1));
        assert_eq!(hc.find_count(&k3), Some(3));
        assert_eq!(hc.size(), 3);
    }

    #[test]
    fn test_hash_count_multiword_uses_precision_specific_storage() {
        let hc = KmerHashCount::new(40, 1000);
        let kmer = KmerN::<2>::from_kmer_str("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT");

        assert!(matches!(hc.storage, HashStorage::Words2(_)));
        assert!(hc.update_count_n::<2>(&kmer, true));
        assert!(!hc.update_count_n::<2>(&kmer, false));
        assert_eq!(hc.find_count_n::<2>(&kmer), Some(2));
        assert_eq!(hc.size(), 1);
    }

    #[test]
    fn test_hash_count_remove_low() {
        let hc = KmerHashCount::new(21, 1000);
        let k1 = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let k2 = Kmer::from_kmer_str("TTTTTTTTTTTTTTTTTTTTT");

        hc.update_count(&k1, true);
        hc.update_count(&k1, true);
        hc.update_count(&k2, false);

        hc.remove_low_count(2);
        assert_eq!(hc.size(), 1);
        assert_eq!(hc.find_count(&k1), Some(2));
        assert_eq!(hc.find_count(&k2), None);
    }

    #[test]
    fn test_hash_count_bins() {
        let hc = KmerHashCount::new(21, 1000);
        let k1 = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let k2 = Kmer::from_kmer_str("TTTTTTTTTTTTTTTTTTTTT");
        let k3 = Kmer::from_kmer_str("AAAAAAAAAAAAAAAAAAAAA");

        // k1: count 2, k2: count 1, k3: count 1
        hc.update_count(&k1, true);
        hc.update_count(&k1, true);
        hc.update_count(&k2, false);
        hc.update_count(&k3, true);

        let bins = hc.get_bins();
        // Should have entries for count=1 (freq=2) and count=2 (freq=1)
        assert!(bins.iter().any(|b| b.0 == 1 && b.1 == 2));
        assert!(bins.iter().any(|b| b.0 == 2 && b.1 == 1));
    }

    #[test]
    fn test_hash_count_not_found() {
        let hc = KmerHashCount::new(21, 1000);
        let kmer = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        assert_eq!(hc.find_count(&kmer), None);
    }

    fn u64_keys_for_hint(hint: usize, count: usize) -> Vec<u64> {
        let mut keys = Vec::new();
        let mut candidate = 0u64;
        while keys.len() < count {
            if (oahash64(candidate) as usize % BUCKET_BLOCK) == hint {
                keys.push(candidate);
            }
            candidate += 1;
        }
        keys
    }

    fn kmer_n2_keys_for_hint(hint: usize, count: usize) -> Vec<KmerN<2>> {
        let mut keys = Vec::new();
        let mut candidate = 0u64;
        while keys.len() < count {
            let key = KmerN::<2>::from_words(&[candidate, 0]);
            if (key.oahash() as usize % BUCKET_BLOCK) == hint {
                keys.push(key);
            }
            candidate += 1;
        }
        keys
    }

    #[test]
    fn test_hash_bucket_uses_hint_cells_then_spill_and_updates_existing_spill() {
        let hint = 3;
        let keys = u64_keys_for_hint(hint, BUCKET_BLOCK + 1);
        let mut bucket = HashBucket::<u64>::new();

        for key in &keys {
            assert!(bucket.update_count(*key, hint, true));
        }

        assert!(bucket.cells[hint]
            .as_ref()
            .is_some_and(|(key, _)| *key == keys[0]));
        assert_eq!(bucket.extra.len(), 1);
        assert_eq!(
            bucket.extra.iter().rev().next().unwrap().0,
            keys[BUCKET_BLOCK]
        );

        assert!(!bucket.update_count(keys[BUCKET_BLOCK], hint, false));
        assert_eq!(
            bucket
                .find_counter(&keys[BUCKET_BLOCK], hint)
                .map(|counter| counter.count()),
            Some(2)
        );
    }

    #[test]
    fn test_hash_bucket_retain_compacts_survivors_for_cpp_lookup_order() {
        let hint = 0;
        let keys = u64_keys_for_hint(hint, 2);
        let mut bucket = HashBucket::<u64>::new();
        assert!(bucket.update_count(keys[0], hint, true));
        assert!(bucket.update_count(keys[1], hint, true));
        assert!(!bucket.update_count(keys[1], hint, false));

        bucket.retain_min_count(2, BUCKET_BLOCK);

        assert_eq!(bucket.len(), 1);
        assert!(bucket.cells[hint]
            .as_ref()
            .is_some_and(|(key, _)| *key == keys[1]));
        assert_eq!(
            bucket
                .find_counter(&keys[1], hint)
                .map(|counter| counter.count()),
            Some(2)
        );
        assert!(bucket.find_counter(&keys[0], hint).is_none());
    }

    #[test]
    fn test_hash_bucket_precision_two_uses_inline_kmer_keys() {
        let hint = 5;
        let keys = kmer_n2_keys_for_hint(hint, BUCKET_BLOCK + 1);
        let mut bucket = HashBucket::<KmerN<2>>::new();

        for key in &keys {
            assert!(bucket.update_count(*key, hint, true));
        }

        assert!(bucket.cells[hint]
            .as_ref()
            .is_some_and(|(key, _)| *key == keys[0]));
        assert_eq!(bucket.extra.len(), 1);
        assert_eq!(
            bucket.extra.iter().rev().next().unwrap().0,
            keys[BUCKET_BLOCK]
        );
    }

    #[test]
    fn test_hash_bucket_spill_order_is_push_front_and_survives_cleanup() {
        let hint = 2;
        let keys = u64_keys_for_hint(hint, BUCKET_BLOCK + 3);
        let mut bucket = HashBucket::<u64>::new();

        for key in &keys {
            assert!(bucket.update_count(*key, hint, true));
            assert!(!bucket.update_count(*key, hint, false));
        }

        let spill_order: Vec<u64> = bucket.extra.iter().rev().map(|(key, _)| *key).collect();
        assert_eq!(
            spill_order,
            vec![
                keys[BUCKET_BLOCK + 2],
                keys[BUCKET_BLOCK + 1],
                keys[BUCKET_BLOCK]
            ]
        );

        bucket.retain_min_count(2, BUCKET_BLOCK);

        let spill_order: Vec<u64> = bucket.extra.iter().rev().map(|(key, _)| *key).collect();
        assert_eq!(
            spill_order,
            vec![
                keys[BUCKET_BLOCK + 2],
                keys[BUCKET_BLOCK + 1],
                keys[BUCKET_BLOCK]
            ]
        );
    }

    #[test]
    fn test_hash_bucket_cleanup_moves_spill_head_into_inline_hole() {
        let hint = 4;
        let keys = u64_keys_for_hint(hint, BUCKET_BLOCK + 3);
        let mut bucket = HashBucket::<u64>::new();

        assert!(bucket.update_count(keys[0], hint, true));
        for key in keys.iter().skip(1) {
            assert!(bucket.update_count(*key, hint, true));
            assert!(!bucket.update_count(*key, hint, false));
        }

        bucket.retain_min_count(2, BUCKET_BLOCK);

        assert_eq!(bucket.len(), BUCKET_BLOCK + 2);
        assert!(bucket.find_counter(&keys[0], hint).is_none());
        assert!(bucket.find_counter(&keys[BUCKET_BLOCK + 2], hint).is_some());
        assert!(bucket
            .cells
            .iter()
            .flatten()
            .any(|(key, _)| *key == keys[BUCKET_BLOCK + 2]));
        let spill_order: Vec<u64> = bucket.extra.iter().rev().map(|(key, _)| *key).collect();
        assert_eq!(
            spill_order,
            vec![keys[BUCKET_BLOCK + 1], keys[BUCKET_BLOCK]]
        );
    }

    #[test]
    fn test_hash_count_zero_estimate_matches_cpp_empty_table() {
        let hc = KmerHashCount::new(21, 0);
        let HashStorage::Single(buckets) = &hc.storage else {
            panic!("21-mers should use single-word storage");
        };
        assert!(buckets.is_empty());
        assert_eq!(hc.table_size(), 0);
        assert_eq!(hc.size(), 0);

        let kmer = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        assert!(!hc.update_count(&kmer, true));
        assert_eq!(hc.find_count(&kmer), None);
        hc.remove_low_count_with_ncores(1, 4);
        assert_eq!(hc.size(), 0);
    }

    #[test]
    fn test_hash_count_tiny_positive_estimates_allocate_cpp_bucket_count() {
        for estimated in [1, 7, 8, 9] {
            let hc = KmerHashCount::new(21, estimated);
            let HashStorage::Single(buckets) = &hc.storage else {
                panic!("21-mers should use single-word storage");
            };
            assert_eq!(buckets.len(), bucket_count_for_estimate(estimated));

            let kmer = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
            assert!(hc.update_count(&kmer, true));
            assert_eq!(hc.find_count(&kmer), Some(1));
        }
    }

    #[test]
    #[should_panic(expected = "k-mer length must be in supported SKESA range")]
    fn test_hash_count_rejects_unsupported_precision() {
        let _ = KmerHashCount::new(MAX_KMER + 1, 1000);
    }

    #[test]
    fn test_hash_count_rehash_preserves_counts_and_plus_counts() {
        let mut hc = KmerHashCount::new(21, 1);
        let original_table_size = hc.table_size();
        let kmers: Vec<Kmer> = (1..=12).map(|val| Kmer::from_u64(21, val)).collect();

        for (idx, kmer) in kmers.iter().enumerate() {
            assert!(hc.update_count(kmer, idx % 2 == 0));
            if idx % 3 == 0 {
                assert!(!hc.update_count(kmer, false));
            }
        }

        hc.rehash_with_ncores(original_table_size * 2, 4);

        assert_eq!(hc.table_size(), original_table_size * 2);
        assert_eq!(hc.size(), kmers.len());
        for (idx, kmer) in kmers.iter().enumerate() {
            let expected = if idx % 3 == 0 { 2 } else { 1 };
            assert_eq!(hc.find_count(kmer), Some(expected));
        }
        let mut raw = Vec::new();
        hc.for_each_raw(|words, packed| raw.push((words[0], packed)));
        assert!(raw.iter().any(|(_, packed)| *packed == ((1u64 << 32) | 1)));
        assert!(raw.iter().any(|(_, packed)| *packed == 2));
    }

    #[test]
    fn test_hash_count_rehash_preserves_precision_two_storage() {
        let mut hc = KmerHashCount::new(40, 1);
        let original_table_size = hc.table_size();
        let kmers: Vec<KmerN<2>> = (1..=12)
            .map(|val| KmerN::<2>::from_words(&[val, val << 1]))
            .collect();

        for kmer in &kmers {
            assert!(hc.update_count_n::<2>(kmer, true));
        }

        hc.rehash_with_ncores(original_table_size * 2, 4);

        assert!(matches!(hc.storage, HashStorage::Words2(_)));
        assert_eq!(hc.table_size(), original_table_size * 2);
        assert_eq!(hc.size(), kmers.len());
        for kmer in &kmers {
            assert_eq!(hc.find_count_n::<2>(kmer), Some(1));
        }
    }

    #[test]
    fn test_hash_count_parallel_cleanup_retains_only_threshold_counts() {
        let hc = KmerHashCount::new(21, 16);
        let kmers: Vec<Kmer> = (1..=24).map(|val| Kmer::from_u64(21, val)).collect();

        for (idx, kmer) in kmers.iter().enumerate() {
            assert!(hc.update_count(kmer, true));
            if idx % 2 == 0 {
                assert!(!hc.update_count(kmer, false));
            }
        }

        hc.remove_low_count_with_ncores(2, 4);

        assert_eq!(hc.size(), 12);
        for (idx, kmer) in kmers.iter().enumerate() {
            let expected = if idx % 2 == 0 { Some(2) } else { None };
            assert_eq!(hc.find_count(kmer), expected);
        }
    }
}
