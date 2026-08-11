//! Nucleotide complement, IUPAC ambiguity codes, and related utilities.
//! Port of SKESA's Model.hpp.

/// Complement of a nucleotide character (handles IUPAC ambiguity codes).
///
/// # Example
/// ```
/// use skesa_rs::model::complement;
/// assert_eq!(complement('A'), 'T');
/// assert_eq!(complement('C'), 'G');
/// assert_eq!(complement('N'), 'N');
/// ```
pub fn complement(c: char) -> char {
    match c.to_ascii_uppercase() {
        'A' => 'T',
        'C' => 'G',
        'G' => 'C',
        'T' => 'A',
        'K' => 'M',
        'M' => 'K',
        'R' => 'Y',
        'Y' => 'R',
        'D' => 'H',
        'V' => 'B',
        'H' => 'D',
        'B' => 'V',
        'N' => 'N',
        _ => c,
    }
}

/// Reverse complement a sequence in place
pub fn reverse_complement_seq(seq: &mut [char]) {
    for c in seq.iter_mut() {
        *c = complement(*c);
    }
    seq.reverse();
}

/// Reverse complement a string.
///
/// # Example
/// ```
/// use skesa_rs::model::reverse_complement;
/// assert_eq!(reverse_complement("ACGT"), "ACGT"); // palindrome
/// assert_eq!(reverse_complement("AACG"), "CGTT");
/// ```
pub fn reverse_complement(seq: &str) -> String {
    seq.chars().rev().map(complement).collect()
}

/// 2-bit encoding: A=0, C=1, T=2, G=3
pub const BIN2NT: [char; 4] = ['A', 'C', 'T', 'G'];

/// Complement of 2-bit encoded nucleotide
pub const COMP_NT: [u8; 4] = [2, 3, 0, 1];

/// Binary reverse (complement of 2-bit encoded nucleotide)
pub const BINREV: [u8; 4] = [2, 3, 0, 1];

/// Reverse complement of one byte containing four 2-bit nucleotides.
pub const REVCOMP_4NT: [u8; 256] = {
    let mut table = [0u8; 256];
    let mut i: usize = 0;
    while i < 256 {
        let b = i as u8;
        let n0 = b & 3;
        let n1 = (b >> 2) & 3;
        let n2 = (b >> 4) & 3;
        let n3 = (b >> 6) & 3;
        table[i] = ((n0 ^ 2) << 6) | ((n1 ^ 2) << 4) | ((n2 ^ 2) << 2) | (n3 ^ 2);
        i += 1;
    }
    table
};

/// Convert IUPAC ambiguity code to sorted nucleotide string
pub fn from_ambiguous_iupac(c: char) -> &'static str {
    match c {
        'A' => "A",
        'C' => "C",
        'G' => "G",
        'T' => "T",
        'Y' => "CT",
        'R' => "AG",
        'W' => "AT",
        'S' => "CG",
        'K' => "GT",
        'M' => "AC",
        'D' => "AGT",
        'V' => "ACG",
        'H' => "ACT",
        'B' => "CGT",
        'N' => "ACGT",
        _ => "",
    }
}

/// Convert an exact nucleotide set string to an IUPAC ambiguity code.
///
/// C++ uses `ToAmbiguousIUPAC[key]`; unknown keys produce `'\0'`.
pub fn to_ambiguous_iupac(s: &str) -> char {
    match s {
        "A" => 'A',
        "C" => 'C',
        "G" => 'G',
        "T" => 'T',
        "CT" => 'Y',
        "AG" => 'R',
        "AT" => 'W',
        "CG" => 'S',
        "GT" => 'K',
        "AC" => 'M',
        "AGT" => 'D',
        "ACG" => 'V',
        "ACT" => 'H',
        "CGT" => 'B',
        "ACGT" => 'N',
        _ => '\0',
    }
}

/// Return sorted, deduplicated nucleotide characters.
///
/// Port of SKESA's `AmbiguousString` helper.
pub fn ambiguous_string(s: &str) -> String {
    let mut chars: Vec<char> = s.chars().collect();
    chars.sort();
    chars.dedup();
    chars.into_iter().collect()
}

/// Check if two IUPAC ambiguous nucleotides match
pub fn match_with_ambiguous_dna(a: char, b: char) -> bool {
    let aa = from_ambiguous_iupac(a);
    let bb = from_ambiguous_iupac(b);
    aa.contains(bb) || bb.contains(aa)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_complement() {
        assert_eq!(complement('A'), 'T');
        assert_eq!(complement('C'), 'G');
        assert_eq!(complement('G'), 'C');
        assert_eq!(complement('T'), 'A');
        assert_eq!(complement('N'), 'N');
        assert_eq!(complement('Y'), 'R');
        assert_eq!(complement('R'), 'Y');
    }

    #[test]
    fn test_reverse_complement() {
        assert_eq!(reverse_complement("ACGT"), "ACGT"); // palindrome
        assert_eq!(reverse_complement("AACG"), "CGTT");
    }

    #[test]
    fn test_iupac_round_trip() {
        assert_eq!(to_ambiguous_iupac("CT"), 'Y');
        assert_eq!(to_ambiguous_iupac("TC"), '\0');
        assert_eq!(to_ambiguous_iupac("AAT"), '\0');
        assert_eq!(from_ambiguous_iupac('Y'), "CT");
        assert_eq!(from_ambiguous_iupac('y'), "");
    }

    #[test]
    fn test_ambiguous_string() {
        assert_eq!(ambiguous_string("TGCAAT"), "ACGT");
    }

    #[test]
    fn test_ambiguous_match() {
        assert!(match_with_ambiguous_dna('A', 'A'));
        assert!(match_with_ambiguous_dna('A', 'N'));
        assert!(!match_with_ambiguous_dna('A', 'C'));
        assert!(match_with_ambiguous_dna('R', 'A')); // R=AG, A matches
        assert!(match_with_ambiguous_dna('A', 'c')); // C++ map operator[] returns ""
    }
}
