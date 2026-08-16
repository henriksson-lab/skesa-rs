/// Complete k-mer counting pipeline.
///
/// Port of SKESA's CKmerHashCounter from concurrenthash.hpp.
/// Processes reads through bloom filter → hash table to produce k-mer counts.
///
/// This implementation dispatches once by k-mer precision and runs the C++
/// counting stages:
/// 1. (Optional) Bloom filter pass to estimate k-mer counts
/// 2. Hash table counting with canonical k-mers (min of kmer and revcomp)
/// 3. Removal of low-count k-mers (false positives)
use crate::bloom_filter::{ConcurrentBlockedBloomFilter, InsertResult};
use crate::concurrent_hash::KmerHashCount;
#[cfg(test)]
use crate::kmer::Kmer;
use crate::kmer::KmerN;
use crate::read_holder::{ReadHolder, StringIterator};
use crate::reads_getter::ReadPair;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;

/// Count k-mers in reads using bloom filter + hash table.
///
/// Returns a KmerHashCount with all k-mers above min_count.
pub fn count_kmers(
    reads: &[ReadPair],
    kmer_len: usize,
    min_count: usize,
    estimated_kmer_num: usize,
    _is_stranded: bool,
    skip_bloom: bool,
) -> KmerHashCount {
    count_kmers_with_ncores(
        reads,
        kmer_len,
        min_count,
        estimated_kmer_num,
        _is_stranded,
        skip_bloom,
        1,
    )
}

pub fn count_kmers_with_ncores(
    reads: &[ReadPair],
    kmer_len: usize,
    min_count: usize,
    estimated_kmer_num: usize,
    _is_stranded: bool,
    skip_bloom: bool,
    ncores: usize,
) -> KmerHashCount {
    let ncores = ncores.max(1);
    let mut estimated_table_size = estimated_kmer_num;

    // Phase 1: Bloom filter pass (optional) — also populates the bloom filter for phase 2
    let bloom = if !skip_bloom {
        let mut estimated_uniq_kmers = estimated_kmer_num;
        loop {
            let bf = build_bloom_filter(min_count, estimated_uniq_kmers);
            crate::rss_probe::log("after_bloom_filter_alloc");
            crate::rss_probe::log_values(
                "after_bloom_filter_alloc",
                &[
                    ("bloom_table_size", bf.table_size()),
                    ("bloom_hash_num", bf.hash_num()),
                    ("bloom_bytes", bf.memory_footprint()),
                    ("estimated_uniq_kmers", estimated_uniq_kmers),
                ],
            );
            let (bf, mut est_above, est_uniq) = crate::dispatch_kmer_precision!(kmer_len, |N| {
                bloom_filter_pass_n::<N>(reads, kmer_len, bf, ncores)
            });
            crate::rss_probe::log("after_bloom_filter_pass");
            crate::rss_probe::log_values(
                "after_bloom_filter_pass",
                &[
                    ("bloom_table_size", bf.table_size()),
                    ("bloom_hash_num", bf.hash_num()),
                    ("bloom_bytes", bf.memory_footprint()),
                    ("estimated_above_threshold", est_above),
                    ("estimated_uniq_kmers", est_uniq),
                ],
            );
            if min_count == 1 {
                est_above = est_uniq;
            }
            let false_positive_rate =
                bloom_false_positive_rate(bf.hash_num(), est_uniq, bf.table_size());
            eprintln!(
                "Estimated kmers above threshold: {} Estimated uniq kmers: {} Estimated bloom false positive rate {}",
                est_above, est_uniq, false_positive_rate
            );
            estimated_table_size = est_above;
            if false_positive_rate < 0.15 || est_uniq == 0 {
                break Some(bf);
            }
            eprintln!(
                "\nBloom filter false positive rate is too high - increasing the bloom filter size and recalculating"
            );
            estimated_uniq_kmers = est_uniq;
        }
    } else {
        None
    };

    // Phase 2: Hash table counting
    let mut hash_table = KmerHashCount::new(kmer_len, (1.5 * estimated_table_size as f64) as usize);
    log_hash_counter_state("after_hash_table_alloc", &hash_table);

    // Count k-mers from all reads
    let shared = CountShared::default();
    let starts: Vec<_> = reads
        .iter()
        .map(|_| Mutex::new(CountStart::default()))
        .collect();
    let mut kmer_step = compute_kmer_step(hash_table.table_size(), ncores);
    while hash_table.table_size() > 0 {
        shared.rehash_status.store(false, Ordering::SeqCst);
        run_count_jobs(
            reads,
            &starts,
            kmer_len,
            min_count,
            bloom.as_ref(),
            &hash_table,
            &shared,
            kmer_step,
            ncores,
        );
        log_hash_counter_state("after_hash_count_jobs", &hash_table);
        if shared.rehash_status.load(Ordering::SeqCst) {
            let new_size = hash_table.table_size() * 2;
            eprintln!("Rehash new size: {new_size}");
            hash_table.rehash_with_ncores(new_size, ncores);
            log_hash_counter_state("after_hash_table_rehash", &hash_table);
            kmer_step = compute_kmer_step(hash_table.table_size(), ncores);
        } else {
            break;
        }
    }

    // Phase 3: Remove false positives
    hash_table.remove_low_count_with_ncores(min_count as u32, ncores);
    log_hash_counter_state("after_hash_remove_low_count", &hash_table);

    let kmer_num_raw = shared.kmer_num_raw.load(Ordering::Relaxed);
    let kmer_count = shared.kmer_count.load(Ordering::Relaxed);
    let final_size = hash_table.size();
    eprintln!(
        "Initial kmers: {} Kmers above threshold: {} Total kmers: {} Hash table size: {}({}MB)",
        kmer_num_raw,
        final_size,
        kmer_count,
        hash_table.table_size(),
        hash_table.table_size() * 16 / 1000000, // rough estimate
    );

    hash_table
}

fn log_hash_counter_state(label: &str, hash_table: &KmerHashCount) {
    if !crate::rss_probe::enabled() {
        return;
    }
    crate::rss_probe::log(label);
    crate::rss_probe::log_values(
        label,
        &[
            ("hash_table_size", hash_table.table_size()),
            ("hash_size", hash_table.size()),
            ("hash_spill_count", hash_table.spill_count()),
            ("hash_bytes", hash_table.memory_footprint()),
        ],
    );
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
struct CountStart {
    holder_idx: usize,
    read_idx: usize,
}

fn compute_kmer_step(table_size: usize, ncores: usize) -> usize {
    ((0.1 * table_size as f64 / ncores.max(1) as f64).max(1.0)) as usize
}

#[derive(Debug, Default)]
struct CountShared {
    kmer_num_raw: AtomicUsize,
    kmer_count: AtomicUsize,
    rehash_status: AtomicBool,
}

fn run_count_jobs(
    reads: &[ReadPair],
    starts: &[Mutex<CountStart>],
    kmer_len: usize,
    min_count: usize,
    bloom: Option<&ConcurrentBlockedBloomFilter>,
    hash_table: &KmerHashCount,
    shared: &CountShared,
    kmer_step: usize,
    ncores: usize,
) {
    let ncores = ncores.max(1);
    let next_job = AtomicUsize::new(0);
    let run_job = |job_idx: usize| {
        let read_pair = &reads[job_idx];
        if read_pair[0].read_num() == 0 && read_pair[1].read_num() == 0 {
            return;
        }
        let mut start = starts[job_idx].lock().unwrap();
        if start.holder_idx >= 2 {
            return;
        }
        crate::dispatch_kmer_precision!(kmer_len, |N| {
            count_kmers_job_n::<N>(
                read_pair, &mut start, kmer_len, min_count, bloom, hash_table, shared, kmer_step,
            )
        });
    };

    if ncores == 1 {
        for job_idx in 0..reads.len() {
            run_job(job_idx);
        }
    } else {
        std::thread::scope(|scope| {
            for _ in 0..ncores {
                scope.spawn(|| loop {
                    let job_idx = next_job.fetch_add(1, Ordering::Relaxed);
                    if job_idx >= reads.len() {
                        break;
                    }
                    run_job(job_idx);
                });
            }
        });
    }
}

fn flush_count_job(
    local_new: &mut usize,
    local_count: &mut usize,
    hash_table: &KmerHashCount,
    shared: &CountShared,
) -> bool {
    if *local_new == 0 && *local_count == 0 {
        return shared.rehash_status.load(Ordering::SeqCst);
    }

    let raw_after = shared.kmer_num_raw.fetch_add(*local_new, Ordering::Relaxed) + *local_new;
    shared.kmer_count.fetch_add(*local_count, Ordering::Relaxed);
    *local_new = 0;
    *local_count = 0;

    if raw_after > hash_table.table_size() {
        shared.rehash_status.store(true, Ordering::SeqCst);
        true
    } else {
        shared.rehash_status.load(Ordering::SeqCst)
    }
}

fn bloom_filter_read_pair_n<const N: usize>(
    read_pair: &ReadPair,
    kmer_len: usize,
    bloom: &ConcurrentBlockedBloomFilter,
) -> (usize, usize) {
    let mut estimated_above = 0usize;
    let mut estimated_uniq = 0usize;

    for holder_idx in 0..2 {
        let holder = &read_pair[holder_idx];
        for_each_holder_kmer_cpp_n::<N, _>(holder, kmer_len, |kmer| {
            let rkmer = kmer.revcomp(kmer_len);
            let (_, hashp, hashm) = canonical_info_n(&kmer, &rkmer);

            let result = bloom.insert(hashp, hashm);
            match result {
                InsertResult::NewKmer => {
                    estimated_uniq += 1;
                }
                InsertResult::AboveThreshold => {
                    estimated_above += 1;
                }
                InsertResult::Existing => {}
            }
        });
    }

    (estimated_above, estimated_uniq)
}

fn bloom_filter_pass_n<const N: usize>(
    reads: &[ReadPair],
    kmer_len: usize,
    bloom: ConcurrentBlockedBloomFilter,
    ncores: usize,
) -> (ConcurrentBlockedBloomFilter, usize, usize) {
    let mut estimated_above = 0usize;
    let mut estimated_uniq = 0usize;
    let ncores = ncores.max(1);

    if ncores == 1 {
        for read_pair in reads {
            if read_pair[0].read_num() == 0 && read_pair[1].read_num() == 0 {
                continue;
            }
            let (above, uniq) = bloom_filter_read_pair_n::<N>(read_pair, kmer_len, &bloom);
            estimated_above += above;
            estimated_uniq += uniq;
        }
    } else {
        let next_job = AtomicUsize::new(0);
        let totals = std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for _ in 0..ncores {
                handles.push(scope.spawn(|| {
                    let mut above = 0usize;
                    let mut uniq = 0usize;
                    loop {
                        let job_idx = next_job.fetch_add(1, Ordering::Relaxed);
                        if job_idx >= reads.len() {
                            break;
                        }
                        let read_pair = &reads[job_idx];
                        if read_pair[0].read_num() == 0 && read_pair[1].read_num() == 0 {
                            continue;
                        }
                        let (job_above, job_uniq) =
                            bloom_filter_read_pair_n::<N>(read_pair, kmer_len, &bloom);
                        above += job_above;
                        uniq += job_uniq;
                    }
                    (above, uniq)
                }));
            }
            handles
                .into_iter()
                .map(|handle| handle.join().unwrap())
                .collect::<Vec<_>>()
        });
        for (above, uniq) in totals {
            estimated_above += above;
            estimated_uniq += uniq;
        }
    }

    (bloom, estimated_above, estimated_uniq)
}

/// Build a bloom filter sized for the estimated number of k-mers
fn build_bloom_filter(min_count: usize, estimated_kmer_num: usize) -> ConcurrentBlockedBloomFilter {
    let mut counter_bit_size = 2;
    while counter_bit_size < 8 && ((1 << counter_bit_size) - 1) < min_count {
        counter_bit_size *= 2;
    }

    let false_positive_rate = 0.03f64;
    let bloom_table_size = (-(estimated_kmer_num as f64) * false_positive_rate.ln()
        / 2.0f64.ln()
        / 2.0f64.ln()) as usize;
    let hash_num = (-false_positive_rate.ln() / 2.0f64.ln()).ceil() as usize;

    let bloom =
        ConcurrentBlockedBloomFilter::new(bloom_table_size, counter_bit_size, hash_num, min_count);
    let block_bytes = 128usize;
    let elements_in_block = 8 * block_bytes / counter_bit_size;
    let blocks = bloom.table_size() / elements_in_block;
    let table_footprint = (block_bytes + 1) * blocks;
    let footprint_mb = 0.1 * (table_footprint / 100000) as f64;

    eprintln!(
        "\nBloom table size: {}({}MB) Counter bit size: {} Hash num: {}",
        bloom.table_size(),
        footprint_mb,
        counter_bit_size,
        hash_num
    );

    bloom
}

fn bloom_false_positive_rate(
    hash_num: usize,
    estimated_uniq_kmers: usize,
    table_size: usize,
) -> f64 {
    if table_size == 0 {
        return 0.0;
    }
    let hash_num = hash_num as f64;
    let kmers = estimated_uniq_kmers as f64;
    let table_size = table_size as f64;
    (1.0 - (-hash_num * kmers / table_size).exp()).powf(hash_num)
}

/// Get canonical k-mer info: (is_plus, hashp, hashm)
/// is_plus = true when kmer < revcomp (the stored kmer is the "plus" strand)
#[cfg(test)]
fn canonical_info(kmer: &Kmer, rkmer: &Kmer) -> (bool, u64, u64) {
    if kmer < rkmer {
        (true, kmer.oahash(), rkmer.oahash())
    } else {
        (false, rkmer.oahash(), kmer.oahash())
    }
}

fn canonical_info_n<const N: usize>(kmer: &KmerN<N>, rkmer: &KmerN<N>) -> (bool, u64, u64) {
    if kmer < rkmer {
        (true, kmer.oahash(), rkmer.oahash())
    } else {
        (false, rkmer.oahash(), kmer.oahash())
    }
}

fn kmer_from_packed_read_n<const N: usize>(
    read_buf: &[u64],
    kmer_len: usize,
    nt_offset: usize,
) -> KmerN<N> {
    let bit_offset = 2 * nt_offset;
    let word_idx = bit_offset / 64;
    let word_shift = bit_offset % 64;
    let num_words = (2 * kmer_len).div_ceil(64);
    debug_assert_eq!(num_words, N);

    let mut words = [0u64; N];
    for (dst, i) in words.iter_mut().take(num_words).zip(0..) {
        let src = word_idx + i;
        let mut value = read_buf.get(src).copied().unwrap_or(0) >> word_shift;
        if word_shift > 0 {
            value |= read_buf.get(src + 1).copied().unwrap_or(0) << (64 - word_shift);
        }
        *dst = value;
    }

    let partial_bits = (2 * kmer_len) % 64;
    if partial_bits > 0 {
        words[num_words - 1] &= (1u64 << partial_bits) - 1;
    }

    KmerN::from_words(&words)
}

fn for_each_holder_kmer_cpp_n<const N: usize, F: FnMut(KmerN<N>)>(
    holder: &ReadHolder,
    kmer_len: usize,
    mut f: F,
) {
    let mut read = holder.string_iter();
    while !read.at_end() {
        let read_len = read.read_len();
        if read_len >= kmer_len {
            let buf_size = (2 * read_len).div_ceil(64) + 1;
            let mut read_buf = vec![0u64; buf_size];
            for shift in 0..4 {
                if read_len - shift < kmer_len {
                    break;
                }
                read_buf.fill(0);
                read.b_seq(shift, &mut read_buf);
                for k in (0..=read_len - shift - kmer_len).step_by(4) {
                    f(kmer_from_packed_read_n::<N>(&read_buf, kmer_len, k));
                }
            }
        }
        read.advance();
    }
}

fn count_kmers_in_read_n<const N: usize>(
    read: &StringIterator<'_>,
    kmer_len: usize,
    min_count: usize,
    bloom: Option<&ConcurrentBlockedBloomFilter>,
    hash_table: &KmerHashCount,
) -> usize {
    let read_len = read.read_len();
    if read_len < kmer_len {
        return 0;
    }

    let mut new_kmers = 0usize;
    let buf_size = (2 * read_len).div_ceil(64) + 1;
    let mut read_buf = vec![0u64; buf_size];
    for shift in 0..4 {
        if read_len - shift < kmer_len {
            break;
        }
        read_buf.fill(0);
        read.b_seq(shift, &mut read_buf);
        for k in (0..=read_len - shift - kmer_len).step_by(4) {
            let kmer = kmer_from_packed_read_n::<N>(&read_buf, kmer_len, k);
            let rkmer = kmer.revcomp(kmer_len);

            let is_plus = kmer < rkmer;
            let canonical = if is_plus { &kmer } else { &rkmer };
            let hashp = canonical.oahash();
            let hashm = if is_plus {
                rkmer.oahash()
            } else {
                kmer.oahash()
            };

            let was_new =
                if let Some(was_new) = hash_table.increment_if_present_n::<N>(canonical, is_plus) {
                    was_new
                } else {
                    // C++ gates only missing k-mers through Bloom after checking the
                    // target hash bucket for an existing counter.
                    if let Some(bf) = bloom {
                        if min_count > 1 {
                            let bf_count = bf.test(hashp, hashm);
                            if bf_count < min_count.min(bf.max_element() as usize) as u64 {
                                continue;
                            }
                        }
                    }

                    hash_table.update_count_n::<N>(canonical, is_plus)
                };

            if was_new {
                new_kmers += 1;
            }
        }
    }

    new_kmers
}

fn count_kmers_job_n<const N: usize>(
    read_pair: &ReadPair,
    start: &mut CountStart,
    kmer_len: usize,
    min_count: usize,
    bloom: Option<&ConcurrentBlockedBloomFilter>,
    hash_table: &KmerHashCount,
    shared: &CountShared,
    kmer_step: usize,
) {
    let mut local_new = 0usize;
    let mut local_count = 0usize;

    for holder_idx in start.holder_idx..2 {
        let holder = &read_pair[holder_idx];
        let mut read = if holder_idx == start.holder_idx {
            holder.string_iter_at(start.read_idx)
        } else {
            holder.string_iter()
        };
        while !read.at_end() {
            let read_len = read.read_len();
            if read_len >= kmer_len {
                local_count += read_len - kmer_len + 1;
                local_new +=
                    count_kmers_in_read_n::<N>(&read, kmer_len, min_count, bloom, hash_table);
            }
            read.advance();

            if local_new >= kmer_step {
                if flush_count_job(&mut local_new, &mut local_count, hash_table, shared) {
                    start.holder_idx = holder_idx;
                    start.read_idx = read.read_index();
                    return;
                }
            }
        }
        start.read_idx = 0;
    }

    flush_count_job(&mut local_new, &mut local_count, hash_table, shared);
    start.holder_idx = 2;
    start.read_idx = 0;
}

#[cfg(test)]
fn count_kmers_in_holder_n<const N: usize>(
    holder: &ReadHolder,
    kmer_len: usize,
    min_count: usize,
    bloom: Option<&ConcurrentBlockedBloomFilter>,
    hash_table: &mut KmerHashCount,
    kmer_num_raw: &mut usize,
    kmer_count: &mut usize,
) {
    let mut read = holder.string_iter();
    while !read.at_end() {
        let read_len = read.read_len();
        if read_len < kmer_len {
            read.advance();
            continue;
        }
        *kmer_count += read_len - kmer_len + 1;

        let new_kmers = count_kmers_in_read_n::<N>(&read, kmer_len, min_count, bloom, hash_table);
        for _ in 0..new_kmers {
            *kmer_num_raw += 1;
            if *kmer_num_raw > hash_table.table_size() {
                let new_size = hash_table.table_size() * 2;
                eprintln!("Rehash new size: {new_size}");
                hash_table.rehash(new_size);
            }
        }
        read.advance();
    }
}

// Note: Branch computation for hash-based k-mer counter is not yet implemented.
// For branch computation, use sorted_counter::get_branches() instead.

#[cfg(test)]
mod tests {
    use super::*;

    fn make_test_reads() -> Vec<ReadPair> {
        let data_dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/data");
        let fasta = data_dir.join("small_test.fasta");
        let rg =
            crate::reads_getter::ReadsGetter::new(&[fasta.to_str().unwrap().to_string()], false)
                .unwrap();
        rg.reads().to_vec()
    }

    #[test]
    fn test_count_kmers_basic() {
        let reads = make_test_reads();
        let hash_table = count_kmers(&reads, 21, 2, 100_000_000, true, false);
        // C++ reports 3691 k-mers above threshold for our test data
        // We should be in the right ballpark
        let size = hash_table.size();
        assert!(
            size > 3000 && size < 5000,
            "Expected ~3691 kmers, got {}",
            size
        );
    }

    #[test]
    fn test_count_kmers_histogram_shape() {
        let reads = make_test_reads();
        let hash_table = count_kmers(&reads, 21, 2, 100_000_000, true, false);
        let bins = hash_table.get_bins();
        // Should have multiple bins (different count values)
        assert!(bins.len() > 1, "Histogram should have multiple bins");
        // Total k-mers should match
        let total: usize = bins.iter().map(|b| b.1).sum();
        assert_eq!(total, hash_table.size());
    }

    #[test]
    fn test_count_kmers_skip_bloom() {
        let reads = make_test_reads();
        let hash_table = count_kmers(&reads, 21, 2, 100_000_000, true, true);
        // Without bloom filter, we should still get k-mers
        assert!(hash_table.size() > 0);
    }

    #[test]
    fn test_count_kmers_small_estimate_rehashes_like_cpp_overload_path() {
        let reads = make_test_reads();
        let hash_table = count_kmers(&reads, 21, 1, 1, true, true);
        assert!(hash_table.size() > 8);
        assert!(
            hash_table.table_size() >= hash_table.size(),
            "rehash growth should keep retained k-mers within table capacity"
        );
    }

    #[test]
    fn test_count_kmers_zero_estimate_skips_counting_like_cpp() {
        let reads = make_test_reads();
        let hash_table = count_kmers_with_ncores(&reads, 21, 1, 0, true, true, 4);
        assert_eq!(hash_table.table_size(), 0);
        assert_eq!(hash_table.size(), 0);
    }

    #[test]
    fn test_count_kmers_with_ncores_matches_single_core_results() {
        let reads = make_test_reads();
        let single = count_kmers(&reads, 21, 2, 100_000_000, true, false);
        let multi = count_kmers_with_ncores(&reads, 21, 2, 100_000_000, true, false, 4);

        let mut single_rows = Vec::new();
        single.for_each_raw(|words, raw| single_rows.push((words.to_vec(), raw)));
        single_rows.sort();

        let mut multi_rows = Vec::new();
        multi.for_each_raw(|words, raw| multi_rows.push((words.to_vec(), raw)));
        multi_rows.sort();

        assert_eq!(multi_rows, single_rows);
    }

    #[test]
    fn test_count_kmers_with_ncores_rehashes_like_single_core() {
        let reads = make_test_reads();
        let single = count_kmers(&reads, 21, 1, 1, true, true);
        let multi = count_kmers_with_ncores(&reads, 21, 1, 1, true, true, 4);

        let mut single_rows = Vec::new();
        single.for_each_raw(|words, raw| single_rows.push((words.to_vec(), raw)));
        single_rows.sort();

        let mut multi_rows = Vec::new();
        multi.for_each_raw(|words, raw| multi_rows.push((words.to_vec(), raw)));
        multi_rows.sort();

        assert_eq!(multi_rows, single_rows);
        assert!(
            multi.table_size() >= multi.size(),
            "threaded rehash growth should keep retained k-mers within table capacity"
        );
    }

    #[test]
    fn test_count_kmers_increments_existing_before_bloom_gate_like_cpp() {
        let seq = "ACGTACGTACGTACGTACGTA";
        let mut holder = ReadHolder::new(false);
        holder.push_back_str(seq);

        let kmer = KmerN::<1>::from_kmer_str(seq);
        let rkmer = kmer.revcomp(21);
        let (canonical, is_plus) = if kmer < rkmer {
            (kmer, true)
        } else {
            (rkmer, false)
        };

        let mut hash_table = KmerHashCount::new(21, 8);
        assert!(hash_table.update_count_n::<1>(&canonical, is_plus));

        let bloom = ConcurrentBlockedBloomFilter::new(1024, 2, 6, 2);
        let mut kmer_num_raw = 0;
        let mut kmer_count = 0;
        count_kmers_in_holder_n::<1>(
            &holder,
            21,
            2,
            Some(&bloom),
            &mut hash_table,
            &mut kmer_num_raw,
            &mut kmer_count,
        );

        assert_eq!(hash_table.find_count_n::<1>(&canonical), Some(2));
        assert_eq!(kmer_num_raw, 0);
        assert_eq!(kmer_count, 1);
    }

    #[test]
    fn test_cpp_four_shift_enumerator_covers_same_kmers_as_iterator() {
        let mut holder = ReadHolder::new(false);
        holder.push_back_str("ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTA");
        holder.push_back_str("TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCC");

        let mut expected = Vec::new();
        let mut ki = holder.kmer_iter(21);
        while !ki.at_end() {
            expected.push(ki.get_n::<1>().to_kmer_string(21));
            ki.advance();
        }
        expected.sort();

        let mut actual = Vec::new();
        for_each_holder_kmer_cpp_n::<1, _>(&holder, 21, |kmer| {
            actual.push(kmer.to_kmer_string(21));
        });
        actual.sort();

        assert_eq!(actual, expected);
    }

    #[test]
    fn test_bloom_pass_counts_above_threshold_separately_from_unique_like_cpp() {
        let mut holder = ReadHolder::new(false);
        holder.push_back_str("ACGTACGTACGTACGTACGTA");
        holder.push_back_str("ACGTACGTACGTACGTACGTA");
        let reads = vec![[holder, ReadHolder::new(false)]];
        let bloom = ConcurrentBlockedBloomFilter::new(1024, 2, 6, 2);

        let (_, above, uniq) = bloom_filter_pass_n::<1>(&reads, 21, bloom, 1);

        assert_eq!(above, 1);
        assert_eq!(uniq, 1);
    }

    #[test]
    fn test_count_kmers_in_holder_accounts_all_read_positions_like_cpp_job() {
        let mut holder = ReadHolder::new(false);
        let read1 = "ACGTACGTACGTACGTACGTACGTACGT";
        let read2 = "ACGT";
        let read3 = "TTTTCCCCAAAAGGGGTTTTCCCCAAAA";
        holder.push_back_str(read1);
        holder.push_back_str(read2);
        holder.push_back_str(read3);

        let mut hash_table = KmerHashCount::new(21, 64);
        let mut kmer_num_raw = 0;
        let mut kmer_count = 0;
        count_kmers_in_holder_n::<1>(
            &holder,
            21,
            1,
            None,
            &mut hash_table,
            &mut kmer_num_raw,
            &mut kmer_count,
        );

        let expected = [read1, read2, read3]
            .into_iter()
            .filter(|read| read.len() >= 21)
            .map(|read| read.len() - 21 + 1)
            .sum::<usize>();
        assert_eq!(kmer_count, expected);
        assert_eq!(hash_table.size(), kmer_num_raw);
    }

    #[test]
    fn test_canonical_kmer() {
        let k1 = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let r1 = k1.revcomp(21);
        let (is_plus, _, _) = canonical_info(&k1, &r1);
        // Canonical should be the smaller one
        if is_plus {
            assert!(k1 < r1);
        } else {
            assert!(r1 <= k1);
        }
    }
}
