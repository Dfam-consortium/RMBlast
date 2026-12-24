//! Ungapped extension from a seed hit.
//!
//! Ported from NCBI's s_NuclUngappedExtendExact (na_ungapped.c).
//!
//! NCBI operates in (RC_query, FWD_subject) for both strands.  Its left extension
//! uses fixed xdrop; its right extension uses adaptive xdrop (X_current tightens
//! once the combined score exceeds x_dropoff, preventing the running total from
//! going negative).
//!
//! The engine calls this in NCBI's frame for both strands: (FWD_query,
//! FWD_subject) for plus hits and (RC_query, FWD_subject) for minus hits.
//! 3.0.12 also had a mirror-frame (FWD_query, RC_subject) variant for minus
//! hits; it was score-equivalent but not decision-equivalent (bug #36) and had
//! no callers.

use crate::matrix::ScoreMatrix;

/// Result of an ungapped extension attempt.
#[derive(Debug, Clone)]
pub struct UngappedResult {
    pub score: i32,
    /// 0-based offset of the first aligned query base.
    pub q_start: u32,
    /// 0-based exclusive end offset in the query.
    pub q_end: u32,
    /// 0-based offset of the first aligned subject base.
    pub s_start: u32,
    /// 0-based exclusive end offset in the subject.
    pub s_end: u32,
}

/// Extend ungapped alignment from seed (q_off, s_off).
///
/// `query` and `subject` are BLASTNA-encoded with a leading sentinel at index 0.
/// `q_off` and `s_off` are 0-based offsets into the real bases.
///
/// Returns `None` if the total ungapped score is below `min_score`.
pub fn extend_ungapped(
    query: &[u8],
    subject: &[u8],
    q_off: u32,
    s_off: u32,
    matrix: &ScoreMatrix,
    x_dropoff: i32,
    min_score: i32,
) -> Option<UngappedResult> {
    extend_ungapped_at(query, subject, q_off, s_off, matrix, x_dropoff, min_score)
}

/// A sentinel-wrapped subject read one base at a time: a byte array, or the
/// packed strand itself ([`PackedPlus`]), so a subject can be scanned and
/// extended without unpacking it (NCBI's `s_NuclUngappedExtend` also reads
/// the packed subject).
pub trait SubjAt {
    /// Length including the two sentinels.
    fn wrapped_len(&self) -> usize;
    /// Byte `i` of the sentinel-wrapped sequence.
    fn at(&self, i: usize) -> u8;
}

impl SubjAt for [u8] {
    #[inline(always)]
    fn wrapped_len(&self) -> usize { self.len() }
    #[inline(always)]
    fn at(&self, i: usize) -> u8 { self[i] }
}

/// The decoded plus strand of a subject, read from its NCBI2NA packing:
/// sentinel (15) at 0 and `len + 1`, bases 0..=3 in between.
#[derive(Clone, Copy)]
pub struct PackedPlus<'a> {
    /// ceil(len/4) bytes, first base in the high bits.
    pub packed: &'a [u8],
    pub len: usize,
}

impl SubjAt for PackedPlus<'_> {
    #[inline(always)]
    fn wrapped_len(&self) -> usize { self.len + 2 }
    #[inline(always)]
    fn at(&self, i: usize) -> u8 {
        if i == 0 || i > self.len { return 15; }
        let j = i - 1;
        (self.packed[j >> 2] >> (6 - 2 * (j & 3))) & 3
    }
}

/// The reverse complement of a [`PackedPlus`], with the same sentinels.
#[derive(Clone, Copy)]
pub struct PackedRc<'a>(pub PackedPlus<'a>);

impl SubjAt for PackedRc<'_> {
    #[inline(always)]
    fn wrapped_len(&self) -> usize { self.0.len + 2 }
    #[inline(always)]
    fn at(&self, i: usize) -> u8 {
        if i == 0 || i > self.0.len { return 15; }
        3 - self.0.at(self.0.len + 1 - i)
    }
}

/// [`extend_ungapped`] over any [`SubjAt`] subject.
#[inline]
pub fn extend_ungapped_at<S: SubjAt + ?Sized>(
    query: &[u8],
    subject: &S,
    q_off: u32,
    s_off: u32,
    matrix: &ScoreMatrix,
    x_dropoff: i32,
    min_score: i32,
) -> Option<UngappedResult> {
    // X is negative: threshold for breaking (break when sum < X).
    let x = -x_dropoff;

    let q_real_len = (query.len() - 1) as i64;
    let s_real_len = (subject.wrapped_len() - 1) as i64;
    let q_off_i = q_off as i64;
    let s_off_i = s_off as i64;

    // ── Plus strand: NCBI LEFT = Rust LEFT (fixed xdrop first) ──────────────
    //   Left extension (fixed xdrop) runs first; score carries into right.
    //   Right extension uses adaptive xdrop.

    let mut score = 0i32;
    let mut sum = 0i32;
    let mut q_beg = q_off_i;

    {
        let mut q = q_off_i - 1;
        let mut s = s_off_i - 1;
        loop {
            if q < 0 || s < 0 { break; }
            let qb = query[1 + q as usize];
            let sb = subject.at(1 + s as usize);
            if qb == 15 || sb == 15 { break; }
            sum += matrix.score(qb, sb);
            if sum > 0 {
                q_beg = q;
                score += sum;
                sum = 0;
            } else if sum < x {
                break;
            }
            q -= 1;
            s -= 1;
        }
    }

    let q_start = q_beg as u32;
    let s_start = (s_off_i - (q_off_i - q_beg)) as u32;

    // Right extension (adaptive xdrop).
    let mut q_end = q_off_i;
    let mut x_current = x;
    sum = 0;

    {
        let mut q = q_off_i;
        let mut s = s_off_i;
        loop {
            if q >= q_real_len || s >= s_real_len { break; }
            let qb = query[1 + q as usize];
            let sb = subject.at(1 + s as usize);
            if qb == 15 || sb == 15 { break; }
            sum += matrix.score(qb, sb);
            if sum > 0 {
                q_end = q + 1;
                score += sum;
                x_current = if -score > x { -score } else { x };
                sum = 0;
            } else if sum < x_current {
                break;
            }
            q += 1;
            s += 1;
        }
    }

    let s_end = (s_off_i + (q_end - q_off_i)) as u32;

    if score < min_score {
        None
    } else {
        Some(UngappedResult { score, q_start, q_end: q_end as u32, s_start, s_end })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn packed_accessors_match_arrays() {
        use crate::encoding::revcomp_blastna;
        use crate::seq::store::pack_ncbi2na;
        for len in 0..23usize {
            let bases: Vec<u8> = (0..len).map(|i| ((i * 7 + 3) % 4) as u8).collect();
            let mut plus = vec![15u8];
            plus.extend_from_slice(&bases);
            plus.push(15);
            let rc = revcomp_blastna(&plus);
            let mut packed = Vec::new();
            pack_ncbi2na(&bases, &mut packed);
            let pp = PackedPlus { packed: &packed, len };
            assert_eq!(pp.wrapped_len(), plus.len());
            for i in 0..plus.len() {
                assert_eq!(pp.at(i), plus[i], "plus {len} {i}");
                assert_eq!(PackedRc(pp).at(i), rc[i], "rc {len} {i}");
            }
        }
    }
    use crate::encoding::encode_iupac;
    use crate::matrix::ScoreMatrix;
    use std::io::Cursor;

    const MAT: &str = r"
# FREQS A 0.25 C 0.25 G 0.25 T 0.25
   A   C   G   T
A  5  -4  -4  -4
C -4   5  -4  -4
G -4  -4   5  -4
T -4  -4  -4   5
";

    fn make_matrix() -> ScoreMatrix {
        ScoreMatrix::from_reader("test", Cursor::new(MAT)).unwrap()
    }

    #[test]
    fn test_extend_perfect() {
        let q = encode_iupac(b"ACGTACGT");
        let s = encode_iupac(b"ACGTACGT");
        let m = make_matrix();
        let r = extend_ungapped(&q, &s, 0, 0, &m, 20, 0).unwrap();
        assert_eq!(r.score, 5 * 8);
        assert_eq!(r.q_start, 0);
        assert_eq!(r.q_end, 8);
    }

    #[test]
    fn test_extend_too_low_score() {
        let q = encode_iupac(b"AAAAAAAA");
        let s = encode_iupac(b"CCCCCCCC");
        let m = make_matrix();
        let r = extend_ungapped(&q, &s, 0, 0, &m, 20, 1);
        assert!(r.is_none(), "all-mismatch should fail min_score=1 cutoff");
    }

    #[test]
    fn test_left_extension() {
        let q = encode_iupac(b"ACGTACGT");
        let s = encode_iupac(b"ACGTACGT");
        let m = make_matrix();
        let r = extend_ungapped(&q, &s, 4, 4, &m, 20, 0).unwrap();
        assert_eq!(r.score, 5 * 8);
        assert_eq!(r.q_start, 0);
        assert_eq!(r.q_end, 8);
    }

    #[test]
    fn test_score_carries_from_left_to_right() {
        let q = encode_iupac(b"AAAAAAAA");
        let s = encode_iupac(b"AAAAAAAA");
        let m = make_matrix();
        let r = extend_ungapped(&q, &s, 4, 4, &m, 20, 0).unwrap();
        assert_eq!(r.score, 5 * 8);
        assert_eq!(r.q_start, 0);
        assert_eq!(r.q_end, 8);
    }

    // ── Bug #36 regression: minus-strand must extend in NCBI's (RC_q, FWD_s) frame ──
    //
    // NCBI extends minus-strand seeds in (RC_query, FWD_subject) space with the
    // plus-strand code: the adaptive right extension starts AT the seed, so a
    // matching word commits score and tightens X_current early.  3.0.12's mirror
    // frame (FWD_query, RC_subject) started the adaptive side just past the word,
    // crossed a long mildly negative stretch under the loose xdrop, and
    // over-extended into the next good region; the endpoint it saved suppressed a
    // real seed and lost an HSP (bug #36).

    /// Production minus-strand extension: map the (FWD_q, RC_s) anchor to (RC_q, FWD_s)
    /// and run the plus-strand code, exactly as collect_ungapped_combined does.
    fn minus_via_ncbi_frame(
        q_fwd: &[u8], s_rc: &[u8], q_off: u32, s_off: u32,
        m: &ScoreMatrix, xdrop: i32,
    ) -> Option<UngappedResult> {
        let q_len = (q_fwd.len() - 2) as u32;
        let s_len = (s_rc.len() - 2) as u32;
        let q_rc  = crate::encoding::revcomp_blastna(q_fwd);   // sentinel-wrapped RC query
        let s_fwd = crate::encoding::revcomp_blastna(s_rc);    // sentinel-wrapped FWD subject
        // Same anchor mapping as production: qn = q_len-1-q_off, sn = s_len-1-s_off.
        let qn = q_len - 1 - q_off;
        let sn = s_len - 1 - s_off;
        let r = extend_ungapped(&q_rc, &s_fwd, qn, sn, m, xdrop, i32::MIN)?;
        Some(UngappedResult {
            score: r.score,
            q_start: q_len - r.q_end,
            q_end:   q_len - r.q_start,
            s_start: s_len - r.s_end,
            s_end:   s_len - r.s_start,
        })
    }

    #[test]
    fn test_minus_ncbi_frame_stops_early_bug36() {
        // FWD_q/RC_s layout, low to high: a good run G x 24, a 20-base mismatch
        // stretch that exceeds the tightened X_current but not the loose -xdrop,
        // then a match-rich word block.  match=+5, mismatch=-4, xdrop 200.
        let m = make_matrix();
        let qs = b"GGGGGGGGGGGGGGGGGGGGGGGGACACACACACACACACACACACGTACGTACGT";
        let ss = b"GGGGGGGGGGGGGGGGGGGGGGGGCACACACACACACACACACAACGTACGTACGT";
        let q = encode_iupac(qs);
        let s = encode_iupac(ss);
        // Anchored in the word block, NCBI's frame stops at the mismatch stretch:
        // 44..56, score 60.  3.0.12's mirror frame gave 0..56, score 100.
        let r = minus_via_ncbi_frame(&q, &s, 44, 44, &m, 200).unwrap();
        assert_eq!((r.score, r.q_start, r.q_end, r.s_start, r.s_end), (60, 44, 56, 44, 56));
    }

    #[test]
    fn test_minus_ncbi_frame_clean_match_roundtrips() {
        // On a clean all-match region the NCBI-frame mapping round-trips coordinates.
        let m = make_matrix();
        let q = encode_iupac(b"ACGTACGTACGTACGT");
        let s = encode_iupac(b"ACGTACGTACGTACGT");
        let r = minus_via_ncbi_frame(&q, &s, 8, 8, &m, 30).unwrap();
        assert_eq!((r.q_start, r.q_end, r.s_start, r.s_end), (0, 16, 0, 16));
        assert_eq!(r.score, 5 * 16);
    }
}
