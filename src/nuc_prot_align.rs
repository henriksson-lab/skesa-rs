//! Nucleotide-protein alignment utilities.
//!
//! Port of SKESA's `nuc_prot_align.hpp` nucleotide-space, frameshift-aware
//! local alignment primitives. The older `nuc_prot_align` helper remains as a
//! convenience wrapper until the guided SAUTE-prot path is fully replaced.

use crate::genetic_code::GeneticCode;
use crate::glb_align::{self, Cigar, CigarElement, SMatrix};

const AGAP: u16 = 1;
const BGAP: u16 = 2;
const ASTART: u16 = 4;
const BSTART: u16 = 8;
const ZERO: u16 = 16;
const AGAP_FS1: u16 = 32;
const ASTART_FS1: u16 = 64;
const AGAP_FS2: u16 = 128;
const ASTART_FS2: u16 = 256;
const BGAP_FS1: u16 = 512;
const BSTART_FS1: u16 = 1024;
const BGAP_FS2: u16 = 2048;
const BSTART_FS2: u16 = 4096;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
struct NaToAaScore(i64);

impl NaToAaScore {
    fn zero() -> Self {
        Self(0)
    }

    fn new(score: i32, breaker: i32) -> Self {
        Self(((score as i64) << 32) + breaker as i64)
    }

    fn primary(self) -> i32 {
        (self.0 >> 32) as i32
    }
}

impl std::ops::Add for NaToAaScore {
    type Output = Self;

    fn add(self, other: Self) -> Self {
        Self(self.0 + other.0)
    }
}

impl std::ops::AddAssign for NaToAaScore {
    fn add_assign(&mut self, other: Self) {
        self.0 += other.0;
    }
}

/// Nucleotide-query to amino-acid-subject CIGAR.
///
/// Port of C++ `CCigar_NAtoAA`. Query coordinates are nucleotide bases.
/// Subject coordinates are stored internally in nucleotide-expanded space, so
/// `subject_range` converts them back to amino-acid indices like the C++ method.
#[derive(Clone, Debug, PartialEq)]
pub struct CigarNaToAa {
    pub elements: Vec<CigarElement>,
    pub qfrom: i32,
    pub qto: i32,
    pub sfrom: i32,
    pub sto: i32,
}

impl CigarNaToAa {
    fn new(qto: i32, sto: i32) -> Self {
        Self {
            elements: Vec::new(),
            qfrom: qto + 1,
            qto,
            sfrom: 3 * sto + 3,
            sto: 3 * sto + 2,
        }
    }

    fn push_front(&mut self, el: CigarElement) {
        match el.op {
            'M' => {
                self.qfrom -= el.len as i32;
                self.sfrom -= el.len as i32;
            }
            'D' => self.sfrom -= el.len as i32,
            'I' => self.qfrom -= el.len as i32,
            _ => {}
        }
        if !self.elements.is_empty() && self.elements[0].op == el.op {
            self.elements[0].len += el.len;
        } else {
            self.elements.insert(0, el);
        }
    }

    pub fn cigar_string(&self) -> String {
        self.elements
            .iter()
            .map(|el| format!("{}{}", el.len, el.op))
            .collect()
    }

    pub fn cigar_string_with_soft_clip(&self, qstart: i32, qlen: usize) -> String {
        let mut cigar = self.cigar_string();
        let missing_start = qstart + self.qfrom;
        if missing_start > 0 {
            cigar = format!("{}S{}", missing_start, cigar);
        }
        let missing_end = qlen as i32 - 1 - self.qto - qstart;
        if missing_end > 0 {
            cigar.push_str(&format!("{}S", missing_end));
        }
        cigar
    }

    pub fn query_range(&self) -> (i32, i32) {
        (self.qfrom, self.qto)
    }

    pub fn subject_range(&self) -> (i32, i32) {
        (self.sfrom / 3, (self.sto + 1) / 3 - 1)
    }

    /// Expand the nucleotide/protein alignment into parallel byte buffers.
    pub fn to_align(&self, query: &[u8], subject: &[u8]) -> (Vec<u8>, Vec<u8>) {
        let mut q_out = Vec::new();
        let mut s_out = Vec::new();
        let mut qi = self.qfrom.max(0) as usize;
        let mut si = (self.sfrom.max(0) / 3) as usize;

        for el in &self.elements {
            match el.op {
                'M' => {
                    q_out.extend_from_slice(&query[qi..qi + el.len]);
                    qi += el.len;
                    for _ in 0..el.len / 3 {
                        s_out.extend(std::iter::repeat_n(subject[si], 3));
                        si += 1;
                    }
                    if el.len % 3 != 0 {
                        s_out.extend(std::iter::repeat_n(subject[si], el.len % 3));
                    }
                }
                'D' => {
                    q_out.extend(std::iter::repeat_n(b'-', el.len));
                    if el.len % 3 != 0 {
                        s_out.extend(std::iter::repeat_n(subject[si], el.len % 3));
                        si += 1;
                    }
                    for _ in 0..el.len / 3 {
                        s_out.extend(std::iter::repeat_n(subject[si], 3));
                        si += 1;
                    }
                }
                'I' => {
                    q_out.extend_from_slice(&query[qi..qi + el.len]);
                    qi += el.len;
                    s_out.extend(std::iter::repeat_n(b'-', el.len));
                }
                _ => {}
            }
        }

        (q_out, s_out)
    }

    /// Score this nucleotide/protein CIGAR using C++ `CCigar_NAtoAA::Score`.
    pub fn score(
        &self,
        query: &[u8],
        subject: &[u8],
        gopen: i32,
        gapextend: i32,
        fsopen: i32,
        delta: &[[i8; 256]; 256],
        genetic_code: &GeneticCode,
    ) -> i32 {
        let mut score = 0;
        let from_prot_start = self.sfrom == 0 && subject.first() == Some(&b'M');
        let mut qi = self.qfrom.max(0) as usize;
        let mut si = (self.sfrom.max(0) / 3) as usize;

        for el in &self.elements {
            match el.op {
                'M' => {
                    for _ in 0..el.len / 3 {
                        let codon = std::str::from_utf8(&query[qi..qi + 3]).unwrap_or("");
                        if from_prot_start && si == 0 && genetic_code.is_start(codon) {
                            score += delta[b'M' as usize][b'M' as usize] as i32;
                        } else {
                            let aa = genetic_code.translate_codon(codon) as usize;
                            score += delta[aa][subject[si] as usize] as i32;
                        }
                        qi += 3;
                        si += 1;
                    }
                }
                'D' => {
                    let mut gap = el.len / 3;
                    si += gap;
                    let mut opn = gopen;
                    if el.len % 3 > 0 {
                        gap += 1;
                        si += 1;
                        qi += 3 - el.len % 3;
                        opn = fsopen;
                    }
                    score -= opn + gapextend * gap as i32;
                }
                'I' => {
                    let mut gap = el.len / 3;
                    qi += el.len;
                    let mut opn = gopen;
                    if el.len % 3 > 0 {
                        gap += 1;
                        opn = fsopen;
                    }
                    score -= opn + gapextend * gap as i32;
                }
                _ => {}
            }
        }

        score
    }

    /// Write the three-line C++ `CCigar_NAtoAA::PrintAlign` rendering.
    pub fn print_align<W: std::io::Write>(
        &self,
        query: &[u8],
        subject: &[u8],
        delta: &[[i8; 256]; 256],
        genetic_code: &GeneticCode,
        out: &mut W,
    ) -> std::io::Result<()> {
        let from_prot_start = self.sfrom == 0 && subject.first() == Some(&b'M');
        let (query_align, subject_align) = self.to_align(query, subject);
        out.write_all(&query_align)?;
        out.write_all(b"\n")?;

        let mut p = 0usize;
        while p < query_align.len() {
            while p < query_align.len() && subject_align[p] == b'-' {
                out.write_all(b" ")?;
                p += 1;
            }
            if p >= query_align.len() {
                break;
            }

            if p + 3 <= query_align.len() {
                let codon = &query_align[p..p + 3];
                if !codon.contains(&b'-') {
                    let codon_str = std::str::from_utf8(codon).unwrap_or("");
                    let aa = genetic_code.translate_codon(codon_str) as u8;
                    if aa == subject_align[p]
                        || (from_prot_start && p == 0 && genetic_code.is_start(codon_str))
                    {
                        out.write_all(b"|||")?;
                    } else if delta[aa as usize][subject_align[p] as usize] > 0 {
                        out.write_all(b"+++")?;
                    } else {
                        out.write_all(b"   ")?;
                    }
                } else {
                    out.write_all(b"   ")?;
                }
            } else {
                out.write_all(b"   ")?;
            }
            p += 3;
        }

        out.write_all(b"\n")?;
        out.write_all(&subject_align)?;
        out.write_all(b"\n")
    }
}

/// Port of `SRawMemoryNAtoAA`: rotating score buffers plus traceback matrix.
struct RawMemoryNaToAa {
    s: [Vec<NaToAaScore>; 4],
    gapb: [Vec<NaToAaScore>; 4],
    fsb1: [Vec<NaToAaScore>; 4],
    fsb2: [Vec<NaToAaScore>; 4],
    mtrx: Vec<u16>,
}

impl RawMemoryNaToAa {
    fn new(na: usize, nb: usize) -> Self {
        let mut memory = Self {
            s: std::array::from_fn(|_| vec![NaToAaScore::zero(); nb + 1]),
            gapb: std::array::from_fn(|_| vec![NaToAaScore::zero(); nb + 1]),
            fsb1: std::array::from_fn(|_| vec![NaToAaScore::zero(); nb + 1]),
            fsb2: std::array::from_fn(|_| vec![NaToAaScore::zero(); nb + 1]),
            mtrx: vec![ZERO; (na + 1) * (nb + 1)],
        };
        for i in 0..=(2 * nb).min(memory.mtrx.len().saturating_sub(1)) {
            memory.mtrx[i] = ZERO;
        }
        memory
    }

    fn rotate(&mut self) {
        self.s.rotate_right(1);
        self.gapb.rotate_right(1);
        self.fsb1.rotate_right(1);
        self.fsb2.rotate_right(1);
    }
}

/// Port of `BackTrackNAtoAA`.
pub fn backtrack_na_to_aa(mut ia: i32, mut ib: i32, mtrx: &[u16], nb: usize) -> CigarNaToAa {
    let mut track = CigarNaToAa::new(ia, ib);
    let row = (nb + 1) as isize;
    let mut pos = ((ia + 1).max(0) as isize) * row + (ib + 1).max(0) as isize;

    while (ia >= 0 || ib >= 0) && (mtrx[pos as usize] & ZERO) == 0 {
        if mtrx[pos as usize] & AGAP != 0 {
            let mut len = 3usize;
            while mtrx[pos as usize] & ASTART == 0 {
                len += 3;
                pos -= 1;
                ib -= 1;
            }
            pos -= 1;
            ib -= 1;
            track.push_front(CigarElement { len, op: 'D' });
        } else if mtrx[pos as usize] & AGAP_FS1 != 0 {
            let mut len = 1usize;
            while mtrx[(pos - row) as usize] & ASTART_FS1 == 0 {
                len += 3;
                pos -= 1;
                ib -= 1;
            }
            ia -= 2;
            pos -= 2 * row + 1;
            ib -= 1;
            track.push_front(CigarElement { len, op: 'D' });
            track.push_front(CigarElement { len: 2, op: 'M' });
        } else if mtrx[pos as usize] & AGAP_FS2 != 0 {
            let mut len = 2usize;
            while mtrx[pos as usize] & ASTART_FS2 == 0 {
                len += 3;
                pos -= 1;
                ib -= 1;
            }
            ia -= 1;
            pos -= row + 1;
            ib -= 1;
            track.push_front(CigarElement { len, op: 'D' });
            track.push_front(CigarElement { len: 1, op: 'M' });
        } else if mtrx[pos as usize] & BGAP != 0 {
            let mut len = 3usize;
            while mtrx[pos as usize] & BSTART == 0 {
                len += 3;
                pos -= 3 * row;
            }
            pos -= 3 * row;
            ia -= len as i32;
            track.push_front(CigarElement { len, op: 'I' });
        } else if mtrx[pos as usize] & BGAP_FS1 != 0 {
            let mut len = 1usize;
            while mtrx[pos as usize] & BSTART_FS1 == 0 {
                len += 3;
                pos -= 3 * row;
            }
            pos -= row;
            ia -= len as i32;
            track.push_front(CigarElement { len, op: 'I' });
        } else if mtrx[pos as usize] & BGAP_FS2 != 0 {
            let mut len = 2usize;
            while mtrx[(pos - row) as usize] & BSTART_FS2 == 0 {
                len += 3;
                pos -= 3 * row;
            }
            pos -= 2 * row;
            ia -= len as i32;
            track.push_front(CigarElement { len, op: 'I' });
        } else {
            ia -= 3;
            ib -= 1;
            pos -= 3 * row + 1;
            track.push_front(CigarElement { len: 3, op: 'M' });
        }
    }

    track
}

/// Frameshift-aware local nucleotide-to-protein alignment.
///
/// Port of C++ `LclAlignNAtoAA`.
pub fn lcl_align_na_to_aa(
    query: &[u8],
    subject: &[u8],
    rho: i32,
    sigma: i32,
    rhofs: i32,
    delta: &[[i8; 256]; 256],
    genetic_code: &GeneticCode,
) -> CigarNaToAa {
    let na = query.len();
    let nb = subject.len();
    let mut memory = RawMemoryNaToAa::new(na, nb);

    let rsa = NaToAaScore::new(-rho - sigma, 0);
    let rsb = NaToAaScore::new(-rho - sigma, 1);
    let rsafs = NaToAaScore::new(-rhofs - sigma, 0);
    let rsbfs = NaToAaScore::new(-rhofs - sigma, 1);
    let sigma_a = NaToAaScore::new(-sigma, 0);
    let sigma_b = NaToAaScore::new(-sigma, 1);

    let mut max_score = NaToAaScore::zero();
    let mut max_pos = 0usize;
    let row = nb + 1;

    if na < 3 || nb == 0 {
        return CigarNaToAa::new(-1, -1);
    }

    let mut m_pos = nb + 2 * row;
    for i in 2..na {
        m_pos += 1;
        memory.mtrx[m_pos] = ZERO;

        let codon = std::str::from_utf8(&query[i - 2..i + 1]).unwrap_or("");
        let aa = genetic_code.translate_codon(codon) as usize;
        let mut gapa = NaToAaScore::zero();
        let mut fsa1 = NaToAaScore::zero();
        let mut fsa2 = NaToAaScore::zero();

        for j in 0..nb {
            m_pos += 1;
            memory.mtrx[m_pos] = 0;

            let mut ss =
                memory.s[3][j] + NaToAaScore::new(delta[aa][subject[j] as usize] as i32, 1);
            if j == 0 && subject[j] == b'M' && genetic_code.is_start(codon) {
                ss = memory.s[3][j]
                    + NaToAaScore::new(delta[b'M' as usize][b'M' as usize] as i32, 1);
            }

            gapa += sigma_a;
            if memory.s[0][j] + rsa > gapa {
                gapa = memory.s[0][j] + rsa;
                memory.mtrx[m_pos] |= ASTART;
            }

            fsa1 += sigma_a;
            if memory.s[2][j] + rsafs > fsa1 {
                fsa1 = memory.s[2][j] + rsafs;
                memory.mtrx[m_pos - row] |= ASTART_FS2;
            }

            fsa2 += sigma_a;
            if memory.s[1][j] + rsafs > fsa2 {
                fsa2 = memory.s[1][j] + rsafs;
                memory.mtrx[m_pos] |= ASTART_FS1;
            }

            let jp1 = j + 1;
            memory.gapb[0][jp1] = memory.gapb[3][jp1] + sigma_b;
            if memory.s[3][jp1] + rsb > memory.gapb[0][jp1] {
                memory.gapb[0][jp1] = memory.s[3][jp1] + rsb;
                memory.mtrx[m_pos] |= BSTART;
            }

            memory.fsb1[0][jp1] = memory.fsb1[3][jp1] + sigma_b;
            if memory.s[1][jp1] + rsbfs > memory.fsb1[0][jp1] {
                memory.fsb1[0][jp1] = memory.s[1][jp1] + rsbfs;
                memory.mtrx[m_pos] |= BSTART_FS1;
            }

            memory.fsb2[0][jp1] = memory.fsb2[3][jp1] + sigma_b;
            if memory.s[2][jp1] + rsbfs > memory.fsb2[0][jp1] {
                memory.fsb2[0][jp1] = memory.s[2][jp1] + rsbfs;
                memory.mtrx[m_pos - row] |= BSTART_FS2;
            }

            let mut op_type = 0u16;
            let mut score = ss;
            if gapa > score {
                score = gapa;
                op_type = AGAP;
            }
            if fsa1 > score {
                score = fsa1;
                op_type = AGAP_FS1;
            }
            if fsa2 > score {
                score = fsa2;
                op_type = AGAP_FS2;
            }
            if memory.gapb[0][jp1] > score {
                score = memory.gapb[0][jp1];
                op_type = BGAP;
            }
            if memory.fsb1[0][jp1] > score {
                score = memory.fsb1[0][jp1];
                op_type = BGAP_FS1;
            }
            if memory.fsb2[0][jp1] > score {
                score = memory.fsb2[0][jp1];
                op_type = BGAP_FS2;
            }

            memory.s[0][jp1] = score;
            memory.mtrx[m_pos] |= op_type;

            if op_type == 0 && score > max_score {
                max_score = score;
                max_pos = m_pos;
            }
            if memory.s[0][jp1].primary() <= 0 {
                memory.s[0][jp1] = NaToAaScore::zero();
                memory.mtrx[m_pos] |= ZERO;
            }
        }
        memory.rotate();
    }

    let ia = (max_pos / row) as i32 - 1;
    let ib = (max_pos % row) as i32 - 1;
    backtrack_na_to_aa(ia, ib, &memory.mtrx, nb)
}

/// Align a nucleotide sequence against a protein sequence.
/// Translates the nucleotide in all 3 reading frames and aligns each against the protein.
/// Returns the best alignment across all frames.
pub fn nuc_prot_align(
    nuc: &[u8],
    protein: &[u8],
    genetic_code: &GeneticCode,
    gopen: i32,
    gapextend: i32,
) -> Option<(Cigar, usize)> {
    if nuc.len() < 3 || protein.is_empty() {
        return None;
    }

    let blosum = SMatrix::new_blosum62();
    let mut best_score = i32::MIN;
    let mut best_result = None;

    // Try all 3 reading frames
    for frame in 0..3usize {
        if nuc.len() < frame + 3 {
            continue;
        }
        let nuc_slice = &nuc[frame..];
        let translated =
            genetic_code.translate(std::str::from_utf8(nuc_slice).unwrap_or(""), false);
        let prot_bytes = translated.as_bytes();

        if prot_bytes.is_empty() {
            continue;
        }

        let cigar = glb_align::lcl_align(prot_bytes, protein, gopen, gapextend, &blosum.matrix);
        let score = cigar.matches(prot_bytes, protein) as i32;

        if score > best_score {
            best_score = score;
            best_result = Some((cigar, frame));
        }
    }

    best_result
}

/// Translate a nucleotide sequence to protein in all 6 frames (3 forward + 3 reverse).
pub fn six_frame_translation(nuc: &str, genetic_code: &GeneticCode) -> Vec<(String, usize, bool)> {
    // (protein, frame, is_reverse)
    let mut results = Vec::new();

    // Forward frames
    for frame in 0..3 {
        if nuc.len() >= frame + 3 {
            let translated = genetic_code.translate(&nuc[frame..], false);
            if !translated.is_empty() {
                results.push((translated, frame, false));
            }
        }
    }

    // Reverse complement frames
    let rc: String = nuc.chars().rev().map(crate::model::complement).collect();
    for frame in 0..3 {
        if rc.len() >= frame + 3 {
            let translated = genetic_code.translate(&rc[frame..], false);
            if !translated.is_empty() {
                results.push((translated, frame, true));
            }
        }
    }

    results
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_six_frame_translation() {
        let gc = GeneticCode::new(1).unwrap();
        let nuc = "ATGGCTAAATGA"; // M A K *
        let frames = six_frame_translation(nuc, &gc);
        assert!(!frames.is_empty());
        // Frame 0 forward should give "MAK*"
        let frame0 = frames.iter().find(|(_, f, r)| *f == 0 && !*r);
        assert!(frame0.is_some());
        assert!(frame0.unwrap().0.starts_with("MAK"));
    }

    #[test]
    fn test_nuc_prot_align() {
        let gc = GeneticCode::new(1).unwrap();
        // Nucleotide encoding "MAK" protein
        let nuc = b"ATGGCTAAA";
        let protein = b"MAK";
        let result = nuc_prot_align(nuc, protein, &gc, 5, 2);
        assert!(result.is_some());
        let (_cigar, frame) = result.unwrap();
        assert_eq!(frame, 0);
    }

    #[test]
    fn test_lcl_align_na_to_aa_exact_codons() {
        let gc = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let cigar = lcl_align_na_to_aa(b"ATGGCTAAA", b"MAK", 11, 1, 15, &blosum.matrix, &gc);

        assert_eq!(cigar.cigar_string(), "9M");
        assert_eq!(cigar.query_range(), (0, 8));
        assert_eq!(cigar.subject_range(), (0, 2));
        assert_eq!(
            cigar.score(b"ATGGCTAAA", b"MAK", 11, 1, 15, &blosum.matrix, &gc),
            blosum.matrix[b'M' as usize][b'M' as usize] as i32
                + blosum.matrix[b'A' as usize][b'A' as usize] as i32
                + blosum.matrix[b'K' as usize][b'K' as usize] as i32
        );
    }

    #[test]
    fn test_cigar_na_to_aa_to_align_repeats_subject_amino_acids() {
        let gc = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let cigar = lcl_align_na_to_aa(b"ATGGCT", b"MA", 11, 1, 15, &blosum.matrix, &gc);
        let (query, subject) = cigar.to_align(b"ATGGCT", b"MA");

        assert_eq!(query, b"ATGGCT");
        assert_eq!(subject, b"MMMAAA");
    }

    #[test]
    fn test_lcl_align_na_to_aa_allows_single_base_frameshift() {
        let gc = GeneticCode::new(1).unwrap();
        let blosum = SMatrix::new_blosum62();
        let cigar = lcl_align_na_to_aa(b"ATGCGCTAAA", b"MAK", 11, 0, 1, &blosum.matrix, &gc);

        assert!(
            cigar
                .elements
                .iter()
                .any(|el| el.op != 'M' && el.len % 3 != 0),
            "expected a frameshift gap in {}",
            cigar.cigar_string()
        );
    }
}
