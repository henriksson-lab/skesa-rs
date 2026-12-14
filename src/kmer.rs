/// Runtime-polymorphic k-mer type using enum dispatch.
///
/// Replaces C++ IntegerTemplate (boost::variant<LargeInt<1>..LargeInt<16>>).
/// The precision is chosen at runtime based on k-mer length:
///   precision = (kmer_len + 31) / 32
///
/// Each variant holds a LargeInt<N> for the corresponding precision N.
use crate::large_int::LargeInt;
use std::collections::HashMap;
use std::hash::BuildHasherDefault;

/// Maximum precision (16 × 64 bits = 1024 bits = 512 nucleotides max)
pub const MAX_PREC: usize = 16;

/// Maximum k-mer length
pub const MAX_KMER: usize = 32 * MAX_PREC;

/// Hasher matching SKESA's `SKmerHash`: the final hash is `kmer.oahash()`.
#[derive(Default)]
pub struct KmerOaHasher {
    hash: u64,
}

impl std::hash::Hasher for KmerOaHasher {
    fn write(&mut self, bytes: &[u8]) {
        let mut hash = 0u64;
        for (i, byte) in bytes.iter().take(8).enumerate() {
            hash |= u64::from(*byte) << (8 * i);
        }
        self.hash = hash;
    }

    fn write_u64(&mut self, i: u64) {
        self.hash = i;
    }

    fn finish(&self) -> u64 {
        self.hash
    }
}

pub type KmerBuildHasher = BuildHasherDefault<KmerOaHasher>;
pub type KmerHashMap<V> = HashMap<Kmer, V, KmerBuildHasher>;

pub fn kmer_hash_map_with_capacity<V>(capacity: usize) -> KmerHashMap<V> {
    HashMap::with_capacity_and_hasher(capacity, KmerBuildHasher::default())
}

/// Const-generic k-mer key matching SKESA's precision-specialized
/// `LargeInt<precision>` storage.
///
/// Use this in hot internal containers when the precision has been dispatched
/// once from the runtime k-mer length. It avoids the max-variant size of the
/// runtime `Kmer` enum while retaining the same LargeInt operations.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct KmerN<const N: usize>(pub LargeInt<N>);

impl<const N: usize> KmerN<N> {
    pub fn zero() -> Self {
        Self(LargeInt::new(0))
    }

    pub(crate) fn base_mask(kmer_len: usize) -> Self {
        debug_assert_eq!(precision_for_kmer(kmer_len), N);
        let mut value = [u64::MAX; N];
        value[N - 1] >>= (64 - (2 * kmer_len) % 64) % 64;
        Self(LargeInt { value })
    }

    pub fn from_kmer_str(kmer: &str) -> Self {
        debug_assert_eq!(precision_for_kmer(kmer.len()), N);
        Self(LargeInt::from_kmer(kmer))
    }

    pub fn from_ascii_bytes(kmer: &[u8]) -> Self {
        debug_assert_eq!(precision_for_kmer(kmer.len()), N);
        Self(LargeInt::from_ascii_bytes(kmer))
    }

    pub fn from_words(words: &[u64]) -> Self {
        let mut key = LargeInt::new(0);
        let n = words.len().min(N);
        key.value[..n].copy_from_slice(&words[..n]);
        Self(key)
    }

    pub fn from_runtime(kmer: &Kmer) -> Self {
        debug_assert_eq!(kmer.get_size() / 64, N);
        Self::from_words(kmer.as_words())
    }

    pub fn into_runtime(self, kmer_len: usize) -> Kmer {
        debug_assert_eq!(precision_for_kmer(kmer_len), N);
        let mut kmer = Kmer::zero(kmer_len);
        kmer.copy_words_from(&self.0.value);
        kmer
    }

    pub fn as_words(&self) -> &[u64; N] {
        &self.0.value
    }

    pub fn get_val(&self) -> u64 {
        self.0.get_val()
    }

    pub fn to_kmer_string(&self, kmer_len: usize) -> String {
        self.0.to_kmer_string(kmer_len)
    }

    pub fn oahash(&self) -> u64 {
        self.0.oahash()
    }

    pub fn revcomp(&self, kmer_len: usize) -> Self {
        Self(self.0.revcomp(kmer_len))
    }

    pub fn shl(&self, coeff: usize) -> Self {
        Self(self.0.shl(coeff))
    }

    pub fn add_u64(&self, value: u64) -> Self {
        Self(LargeInt::add(&self.0, &LargeInt::new(value)))
    }

    pub fn bitand(&self, other: &Self) -> Self {
        Self(self.0.bitand(&other.0))
    }

    pub fn nucleotide_at(&self, idx: usize) -> u8 {
        self.0.nucleotide_at(idx)
    }

    pub fn codon(&self, idx: usize) -> u8 {
        self.0.codon(idx)
    }
}

pub type KmerNBuildHasher = BuildHasherDefault<KmerOaHasher>;
pub type KmerNHashMap<const N: usize, V> = HashMap<KmerN<N>, V, KmerNBuildHasher>;

pub fn kmer_n_hash_map_with_capacity<const N: usize, V>(capacity: usize) -> KmerNHashMap<N, V> {
    HashMap::with_capacity_and_hasher(capacity, KmerNBuildHasher::default())
}

#[macro_export]
macro_rules! dispatch_kmer_precision {
    ($kmer_len:expr, |$n:ident| $body:block) => {{
        match $crate::kmer::precision_for_kmer($kmer_len) {
            1 => {
                const $n: usize = 1;
                $body
            }
            2 => {
                const $n: usize = 2;
                $body
            }
            3 => {
                const $n: usize = 3;
                $body
            }
            4 => {
                const $n: usize = 4;
                $body
            }
            5 => {
                const $n: usize = 5;
                $body
            }
            6 => {
                const $n: usize = 6;
                $body
            }
            7 => {
                const $n: usize = 7;
                $body
            }
            8 => {
                const $n: usize = 8;
                $body
            }
            9 => {
                const $n: usize = 9;
                $body
            }
            10 => {
                const $n: usize = 10;
                $body
            }
            11 => {
                const $n: usize = 11;
                $body
            }
            12 => {
                const $n: usize = 12;
                $body
            }
            13 => {
                const $n: usize = 13;
                $body
            }
            14 => {
                const $n: usize = 14;
                $body
            }
            15 => {
                const $n: usize = 15;
                $body
            }
            16 => {
                const $n: usize = 16;
                $body
            }
            precision => panic!("unsupported kmer precision {}", precision),
        }
    }};
}

/// Compute the precision (number of u64 words) needed for a k-mer of given length.
///
/// # Example
/// ```
/// use skesa_rs::kmer::precision_for_kmer;
/// assert_eq!(precision_for_kmer(21), 1);  // fits in 1 u64
/// assert_eq!(precision_for_kmer(33), 2);  // needs 2 u64s
/// ```
#[inline]
pub fn precision_for_kmer(kmer_len: usize) -> usize {
    kmer_len.div_ceil(32)
}

/// Macro to generate the Kmer enum and dispatch all operations across 16 variants.
macro_rules! define_kmer_enum {
    ($($n:literal => $variant:ident),+ $(,)?) => {
        #[derive(Clone, Copy, Debug)]
        pub enum Kmer {
            $($variant(LargeInt<$n>),)+
        }

        impl Kmer {
            /// Create a zero-valued Kmer with the right precision for a given k-mer length
            pub fn zero(kmer_len: usize) -> Self {
                let p = precision_for_kmer(kmer_len);
                match p {
                    $($n => Kmer::$variant(LargeInt::new(0)),)+
                    _ => panic!("unsupported kmer precision {}", p),
                }
            }

            /// Create a Kmer from a k-mer length and initial u64 value
            pub fn from_u64(kmer_len: usize, val: u64) -> Self {
                let p = precision_for_kmer(kmer_len);
                match p {
                    $($n => Kmer::$variant(LargeInt::new(val)),)+
                    _ => panic!("unsupported kmer precision {}", p),
                }
            }

            /// Create a Kmer from a k-mer string
            pub fn from_kmer_str(kmer: &str) -> Self {
                let p = precision_for_kmer(kmer.len());
                match p {
                    $($n => Kmer::$variant(LargeInt::from_kmer(kmer)),)+
                    _ => panic!("unsupported kmer precision {}", p),
                }
            }

            /// Create a Kmer from ASCII nucleotide bytes.
            pub fn from_ascii_bytes(kmer: &[u8]) -> Self {
                let p = precision_for_kmer(kmer.len());
                match p {
                    $($n => Kmer::$variant(LargeInt::from_ascii_bytes(kmer)),)+
                    _ => panic!("unsupported kmer precision {}", p),
                }
            }

            /// Create from iterator of nucleotide chars, with known k-mer length
            pub fn from_chars(kmer_len: usize, iter: impl Iterator<Item = char>) -> Self {
                let p = precision_for_kmer(kmer_len);
                match p {
                    $($n => Kmer::$variant(LargeInt::from_iter(iter)),)+
                    _ => panic!("unsupported kmer precision {}", p),
                }
            }

            /// Get the least significant 64 bits
            pub fn get_val(&self) -> u64 {
                match self {
                    $(Kmer::$variant(v) => v.get_val(),)+
                }
            }

            /// Get size in bits
            pub fn get_size(&self) -> usize {
                match self {
                    $(Kmer::$variant(_) => LargeInt::<$n>::get_size(),)+
                }
            }

            /// Convert to k-mer string representation
            pub fn to_kmer_string(&self, kmer_size: usize) -> String {
                match self {
                    $(Kmer::$variant(v) => v.to_kmer_string(kmer_size),)+
                }
            }

            /// Hash function matching SKESA's oahash()
            pub fn oahash(&self) -> u64 {
                match self {
                    $(Kmer::$variant(v) => v.oahash(),)+
                }
            }

            /// Reverse complement
            pub fn revcomp(&self, kmer_size: usize) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.revcomp(kmer_size)),)+
                }
            }

            /// Access the i-th nucleotide
            pub fn nucleotide_at(&self, idx: usize) -> u8 {
                match self {
                    $(Kmer::$variant(v) => v.nucleotide_at(idx),)+
                }
            }

            /// Access a codon (6-bit value)
            pub fn codon(&self, idx: usize) -> u8 {
                match self {
                    $(Kmer::$variant(v) => v.codon(idx),)+
                }
            }

            /// Left shift
            pub fn shl(&self, coeff: usize) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.shl(coeff)),)+
                }
            }

            /// Right shift
            pub fn shr(&self, coeff: usize) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.shr(coeff)),)+
                }
            }

            /// Bitwise NOT
            pub fn bitnot(&self) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.bitnot()),)+
                }
            }

            /// Bitwise AND with a char (u8)
            pub fn bitand_char(&self, other: u8) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.bitand_char(other)),)+
                }
            }

            /// Division by u32
            pub fn div_u32(&self, divisor: u32) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(v.div_u32(divisor)),)+
                }
            }

            /// Modulo by u32
            pub fn mod_u32(&self, divisor: u32) -> u32 {
                match self {
                    $(Kmer::$variant(v) => v.mod_u32(divisor),)+
                }
            }

            /// Get raw pointer to value array
            pub fn as_ptr(&self) -> *const u64 {
                match self {
                    $(Kmer::$variant(v) => v.as_ptr(),)+
                }
            }

            /// Get mutable raw pointer to value array
            pub fn as_mut_ptr(&mut self) -> *mut u64 {
                match self {
                    $(Kmer::$variant(v) => v.as_mut_ptr(),)+
                }
            }

            /// Get the i-th u64 word of the value (safe access)
            pub fn get_word(&self, idx: usize) -> u64 {
                match self {
                    $(Kmer::$variant(v) => v.value[idx],)+
                }
            }

            /// Set the i-th u64 word of the value (safe access)
            pub fn set_word(&mut self, idx: usize, val: u64) {
                match self {
                    $(Kmer::$variant(v) => v.value[idx] = val,)+
                }
            }

            /// Get value as a `Vec<u64>` (safe, allocating)
            pub fn to_words(&self) -> Vec<u64> {
                match self {
                    $(Kmer::$variant(v) => v.value.to_vec(),)+
                }
            }

            /// Borrow the kmer's internal word array. Avoids the alloc
            /// `to_words` performs — useful for hot paths that just need
            /// the bytes for a HashMap lookup or hash.
            pub fn as_words(&self) -> &[u64] {
                match self {
                    $(Kmer::$variant(v) => &v.value,)+
                }
            }

            /// Copy words from a slice into this kmer (safe)
            pub fn copy_words_from(&mut self, src: &[u64]) {
                match self {
                    $(Kmer::$variant(v) => {
                        let n = src.len().min($n);
                        v.value[..n].copy_from_slice(&src[..n]);
                    },)+
                }
            }

            /// Resize k-mer to a different precision (clips or zero-extends on the left)
            pub fn resize(&self, new_kmer_len: usize) -> Self {
                let new_prec = precision_for_kmer(new_kmer_len);
                let old_prec = self.get_size() / 64;
                let copy_prec = old_prec.min(new_prec);

                let mut new_kmer = Self::zero(new_kmer_len);
                new_kmer.copy_words_from(&self.as_words()[..copy_prec]);

                // Mask off extra bits in the top word
                let partial_bits = 2 * (new_kmer_len % 32);
                if partial_bits > 0 {
                    let mask = (1u64 << partial_bits) - 1;
                    let top = new_kmer.get_word(new_prec - 1);
                    new_kmer.set_word(new_prec - 1, top & mask);
                }

                new_kmer
            }
        }

        impl std::ops::Add for Kmer {
            type Output = Self;
            fn add(self, other: Self) -> Self {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Kmer::$variant(LargeInt::add(&a, &b)),)+
                    _ => Kmer::zero(MAX_KMER),
                }
            }
        }

        impl std::ops::Sub for Kmer {
            type Output = Self;
            fn sub(self, other: Self) -> Self {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Kmer::$variant(LargeInt::sub(&a, &b)),)+
                    _ => Kmer::zero(MAX_KMER),
                }
            }
        }

        impl std::ops::BitOr for Kmer {
            type Output = Self;
            fn bitor(self, other: Self) -> Self {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Kmer::$variant(LargeInt::bitor(&a, &b)),)+
                    _ => Kmer::zero(MAX_KMER),
                }
            }
        }

        impl std::ops::BitAnd for Kmer {
            type Output = Self;
            fn bitand(self, other: Self) -> Self {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Kmer::$variant(LargeInt::bitand(&a, &b)),)+
                    _ => Kmer::zero(MAX_KMER),
                }
            }
        }

        impl std::ops::BitXor for Kmer {
            type Output = Self;
            fn bitxor(self, other: Self) -> Self {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Kmer::$variant(LargeInt::bitxor(&a, &b)),)+
                    _ => Kmer::zero(MAX_KMER),
                }
            }
        }

        impl std::ops::AddAssign for Kmer {
            fn add_assign(&mut self, other: Self) {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => *a += b,)+
                    _ => {}
                }
            }
        }

        impl std::ops::BitXorAssign for Kmer {
            fn bitxor_assign(&mut self, other: Self) {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => *a ^= b,)+
                    _ => {}
                }
            }
        }

        impl std::ops::Add<u64> for Kmer {
            type Output = Self;
            fn add(self, val: u64) -> Self {
                match self {
                    $(Kmer::$variant(v) => Kmer::$variant(LargeInt::add(&v, &LargeInt::new(val))),)+
                }
            }
        }

        impl std::ops::Not for Kmer {
            type Output = Self;
            fn not(self) -> Self {
                self.bitnot()
            }
        }

        impl std::ops::Shl<usize> for Kmer {
            type Output = Self;
            fn shl(self, coeff: usize) -> Self {
                Kmer::shl(&self, coeff)
            }
        }

        impl std::ops::Shr<usize> for Kmer {
            type Output = Self;
            fn shr(self, coeff: usize) -> Self {
                Kmer::shr(&self, coeff)
            }
        }

        impl PartialEq for Kmer {
            fn eq(&self, other: &Self) -> bool {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a == b,)+
                    _ => false,
                }
            }
        }

        impl Eq for Kmer {}

        impl PartialOrd for Kmer {
            fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => Some(a.cmp(b)),)+
                    _ => None,
                }
            }

            fn lt(&self, other: &Self) -> bool {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a < b,)+
                    _ => false,
                }
            }

            fn le(&self, other: &Self) -> bool {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a <= b,)+
                    _ => false,
                }
            }

            fn gt(&self, other: &Self) -> bool {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a > b,)+
                    _ => false,
                }
            }

            fn ge(&self, other: &Self) -> bool {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a >= b,)+
                    _ => false,
                }
            }
        }

        impl Ord for Kmer {
            fn cmp(&self, other: &Self) -> std::cmp::Ordering {
                match (self, other) {
                    $((Kmer::$variant(a), Kmer::$variant(b)) => a.cmp(b),)+
                    _ => self
                        .get_size()
                        .cmp(&other.get_size())
                        .then_with(|| self.as_words().cmp(other.as_words())),
                }
            }
        }

        impl std::hash::Hash for Kmer {
            fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
                state.write_u64(self.oahash());
            }
        }

        impl std::fmt::Display for Kmer {
            fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
                match self {
                    $(Kmer::$variant(v) => write!(f, "{}", v),)+
                }
            }
        }
    };
}

define_kmer_enum!(
    1 => K1,
    2 => K2,
    3 => K3,
    4 => K4,
    5 => K5,
    6 => K6,
    7 => K7,
    8 => K8,
    9 => K9,
    10 => K10,
    11 => K11,
    12 => K12,
    13 => K13,
    14 => K14,
    15 => K15,
    16 => K16,
);

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_zero_and_from_u64() {
        let k = Kmer::zero(21);
        assert_eq!(k.get_val(), 0);
        assert_eq!(k.get_size(), 64); // precision 1

        let k = Kmer::from_u64(21, 42);
        assert_eq!(k.get_val(), 42);
    }

    #[test]
    fn test_from_kmer_str() {
        let k = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        assert_eq!(k.to_kmer_string(21), "ACGTACGTACGTACGTACGTA");
        assert_eq!(k.get_size(), 64); // 21-mer fits in LargeInt<1>
    }

    #[test]
    fn test_kmer_hash_map_uses_oahash_like_cpp_skmer_hash() {
        use std::hash::{BuildHasher, Hash, Hasher};

        let k = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let mut hasher = KmerBuildHasher::default().build_hasher();
        k.hash(&mut hasher);
        assert_eq!(hasher.finish(), k.oahash());

        let mut map: KmerHashMap<usize> = KmerHashMap::default();
        map.insert(k, 7);
        assert_eq!(map.get(&k), Some(&7));
    }

    #[test]
    fn test_kmer_n_uses_precision_specific_storage() {
        assert_eq!(
            std::mem::size_of::<KmerN<1>>(),
            std::mem::size_of::<LargeInt<1>>()
        );
        assert_eq!(
            std::mem::size_of::<KmerN<2>>(),
            std::mem::size_of::<LargeInt<2>>()
        );
        assert!(std::mem::size_of::<Kmer>() > std::mem::size_of::<KmerN<1>>());

        let compact = KmerN::<1>::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let runtime = compact.into_runtime(21);
        assert_eq!(runtime.to_kmer_string(21), "ACGTACGTACGTACGTACGTA");
        assert_eq!(KmerN::<1>::from_runtime(&runtime), compact);
    }

    #[test]
    fn test_large_kmer() {
        // 65-mer needs precision 3 (3 * 32 = 96 >= 65)
        let kmer = "ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACG";
        let len = kmer.len();
        let k = Kmer::from_kmer_str(kmer);
        assert_eq!(k.get_size(), 192); // 3 * 64
        assert_eq!(k.to_kmer_string(len), kmer);
    }

    #[test]
    fn test_arithmetic() {
        let a = Kmer::from_u64(21, 100);
        let b = Kmer::from_u64(21, 50);
        assert_eq!((a + b).get_val(), 150);
        assert_eq!((a - b).get_val(), 50);
    }

    #[test]
    fn test_bitwise() {
        let a = Kmer::from_u64(21, 0xFF);
        let b = Kmer::from_u64(21, 0x0F);
        assert_eq!((a & b).get_val(), 0x0F);
        assert_eq!((a | b).get_val(), 0xFF);
        assert_eq!((a ^ b).get_val(), 0xF0);
    }

    #[test]
    fn test_shift() {
        let k = Kmer::from_u64(21, 1);
        assert_eq!((k << 4).get_val(), 16);
        let k2 = Kmer::from_u64(21, 16);
        assert_eq!((k2 >> 4).get_val(), 1);
    }

    #[test]
    fn test_revcomp() {
        let k = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA");
        let rc = k.revcomp(21);
        let rc2 = rc.revcomp(21);
        assert_eq!(rc2, k);
    }

    #[test]
    fn test_add_u64() {
        let k = Kmer::from_u64(21, 10);
        let k2 = k + 5u64;
        assert_eq!(k2.get_val(), 15);
    }

    #[test]
    fn test_resize() {
        let k = Kmer::from_kmer_str("ACGTACGTACGTACGTACGTA"); // 21-mer, precision 1
        let k2 = k.resize(65); // needs precision 3
                               // The 21 rightmost bases should be preserved
        assert_eq!(k2.to_kmer_string(21), "ACGTACGTACGTACGTACGTA");
    }

    #[test]
    fn test_mismatched_precision_matches_cpp_visitor_defaults() {
        let a = Kmer::from_u64(21, 1); // precision 1
        let b = Kmer::from_u64(65, 1); // precision 3
        assert_eq!((a + b).get_size(), 1024);
        assert_eq!((a + b).get_val(), 0);
        assert_eq!((a - b).get_val(), 0);
        assert_eq!((a | b).get_val(), 0);
        assert_eq!((a & b).get_val(), 0);
        assert_eq!((a ^ b).get_val(), 0);
        assert!(!(a < b));
        assert!(!(a <= b));
        assert_ne!(a, b);

        let mut assigned = Kmer::from_u64(21, 3);
        assigned += b;
        assert_eq!(assigned, Kmer::from_u64(21, 3));
        assigned ^= b;
        assert_eq!(assigned, Kmer::from_u64(21, 3));
    }
}
