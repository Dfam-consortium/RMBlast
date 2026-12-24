//! Compact in-memory (or memory-mapped) subject store.
//!
//! Every subject is held the way NCBI's `.nsq` holds it: the decoded bases
//! (ambiguities already resolved to NCBI's constrained-random bases) packed
//! 2 bits per base in NCBI2NA order, plus a short list of ambiguity runs
//! (`start, len, original BLASTNA code`).  That is about 0.25 byte per base;
//! 3.2.0 kept roughly 5.7 (raw + decoded + reverse complement + packed, and
//! four more full-length arrays for any subject with one ambiguity code).
//!
//! The arrays the engine works on (sentinel-wrapped plus strand, ambiguity
//! mask, reverse complement, alignment views) are rebuilt per subject by
//! [`SubjectStore::materialize`], bit for bit what 3.2.0 built at load: the
//! decoded bases are only ever 0..=3, so the 2-bit packing is lossless, and
//! the runs restore the mask exactly.
//!
//! The same layout is what the `.rmbi` index file (see `index.rs`) stores, so
//! an index can be memory-mapped and used without any conversion.

use std::ops::{Deref, Range};
use std::sync::Arc;

use memmap2::Mmap;

use crate::blast::util::PACKED_TAIL_PAD;
use crate::encoding::{revcomp_blastna, BLASTNA_COMPLEMENT, NUCL_SENTINEL};
use crate::seq::twobit::SeqInfo;
use crate::seq::PreparedSubject;

/// Bytes owned by the store, or a range of a memory-mapped index file.
pub(crate) enum Bytes {
    Owned(Vec<u8>),
    Mapped(Arc<Mmap>, Range<usize>),
}

impl Deref for Bytes {
    type Target = [u8];
    #[inline]
    fn deref(&self) -> &[u8] {
        match self {
            Bytes::Owned(v) => v,
            Bytes::Mapped(m, r) => &m[r.clone()],
        }
    }
}

/// Size of one ambiguity run on disk and in memory: start u32, len u32,
/// code u8, 3 bytes padding (little-endian).
pub(crate) const AMB_RUN_BYTES: usize = 12;

/// One subject's place in the store.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Rec {
    pub len: u32,
    /// Offset of the first packed byte in `packed` (ceil(len/4) bytes).
    pub packed_off: u64,
    /// Index of the first ambiguity run in `amb`, and how many.
    pub amb_start: u64,
    pub amb_count: u32,
    /// Whether the subject has an ambiguity mask at all.  Normally the same
    /// as `amb_count > 0`; a 2bit N block of size 0 gives a mask of zeros,
    /// which is kept as such.
    pub has_mask: bool,
    /// Defline (FASTA databases only) as a range of `deflines`.
    pub defl_off: u64,
    pub defl_len: u32,
}

/// The arrays the engine needs for one subject, as 3.2.0 built them at load.
pub struct SubjectViews {
    /// Decoded plus strand, sentinel-wrapped, ambiguities resolved.
    pub plus: Arc<[u8]>,
    /// Ambiguity mask: original BLASTNA code (4..=14) at ambiguous positions,
    /// 0 elsewhere; empty when the subject has none.
    pub n_mask: Arc<[u8]>,
    /// Reverse complement, packed strand and alignment views.
    pub prepared: Arc<PreparedSubject>,
}

impl SubjectViews {
    /// Bytes these views hold (for the cache budget).
    pub(crate) fn estimate_bytes(len: u64, has_amb: bool) -> u64 {
        // plus + rc + packed, and n_mask + align + align_rc + n_mask_rc
        let base = 2 * (len + 2) + len / 4 + 6;
        if has_amb { base + 4 * (len + 2) } else { base }
    }
}

/// All subjects of a database in compact form.
pub struct SubjectStore {
    pub(crate) seqs: Vec<SeqInfo>,
    pub(crate) recs: Vec<Rec>,
    pub(crate) packed: Bytes,
    pub(crate) amb: Bytes,
    /// Concatenated deflines; empty when the source has none (2bit).
    pub(crate) deflines: Bytes,
    pub(crate) has_deflines: bool,
}

/// Collects subjects one at a time, in database order.
pub(crate) struct StoreBuilder {
    seqs: Vec<SeqInfo>,
    recs: Vec<Rec>,
    packed: Vec<u8>,
    amb: Vec<u8>,
    deflines: Vec<u8>,
    has_deflines: bool,
}

/// A subject in compact form, built off the main thread and pushed in order.
pub(crate) struct CompactSeq {
    pub name: String,
    pub defline: Option<String>,
    pub len: u32,
    /// ceil(len/4) bytes, NCBI2NA, first base in the high bits.
    pub packed: Vec<u8>,
    /// (start, len, code) runs of equal ambiguity codes, ascending.
    pub runs: Vec<(u32, u32, u8)>,
    /// See `Rec::has_mask`.
    pub has_mask: bool,
}

impl StoreBuilder {
    pub(crate) fn new(has_deflines: bool) -> Self {
        StoreBuilder {
            seqs: Vec::new(), recs: Vec::new(), packed: Vec::new(), amb: Vec::new(),
            deflines: Vec::new(), has_deflines,
        }
    }

    pub(crate) fn push(&mut self, c: CompactSeq) {
        debug_assert_eq!(c.packed.len(), (c.len as usize).div_ceil(4));
        let defl = c.defline.unwrap_or_default();
        let rec = Rec {
            len: c.len,
            packed_off: self.packed.len() as u64,
            amb_start: (self.amb.len() / AMB_RUN_BYTES) as u64,
            amb_count: c.runs.len() as u32,
            has_mask: c.has_mask || !c.runs.is_empty(),
            defl_off: self.deflines.len() as u64,
            defl_len: defl.len() as u32,
        };
        self.packed.extend_from_slice(&c.packed);
        for (s, l, code) in c.runs {
            self.amb.extend_from_slice(&s.to_le_bytes());
            self.amb.extend_from_slice(&l.to_le_bytes());
            self.amb.extend_from_slice(&[code, 0, 0, 0]);
        }
        self.deflines.extend_from_slice(defl.as_bytes());
        self.seqs.push(SeqInfo { name: c.name, file_offset: 0, dna_size: c.len });
        self.recs.push(rec);
    }

    pub(crate) fn finish(self) -> SubjectStore {
        SubjectStore {
            seqs: self.seqs,
            recs: self.recs,
            packed: Bytes::Owned(self.packed),
            amb: Bytes::Owned(self.amb),
            deflines: Bytes::Owned(self.deflines),
            has_deflines: self.has_deflines,
        }
    }
}

/// Byte -> its four NCBI2NA bases, high bits first.
static UNPACK: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = [(b >> 6) as u8 & 3, (b >> 4) as u8 & 3, (b >> 2) as u8 & 3, b as u8 & 3];
        b += 1;
    }
    t
};

/// Pack bases 0..=3 into NCBI2NA bytes (first base in the high bits, last
/// byte left-justified and zero-padded), exactly as
/// `blast_compress_blastna_sequence` does for already-resolved bases.
pub(crate) fn pack_ncbi2na(bases: &[u8], out: &mut Vec<u8>) {
    out.reserve(bases.len().div_ceil(4));
    let mut chunks = bases.chunks_exact(4);
    for c in &mut chunks {
        out.push((c[0] << 6) | (c[1] << 4) | (c[2] << 2) | c[3]);
    }
    let rem = chunks.remainder();
    if !rem.is_empty() {
        let mut byte = 0u8;
        for &b in rem {
            byte = (byte << 2) | b;
        }
        out.push(byte << (2 * (4 - rem.len())));
    }
}

/// Unpack `out.len()` bases from NCBI2NA bytes.
pub(crate) fn unpack_ncbi2na(packed: &[u8], out: &mut [u8]) {
    let n = out.len();
    let full = n / 4;
    for (dst, &b) in out[..full * 4].chunks_exact_mut(4).zip(&packed[..full]) {
        dst.copy_from_slice(&UNPACK[b as usize]);
    }
    for i in full * 4..n {
        out[i] = UNPACK[packed[i / 4] as usize][i % 4];
    }
}

/// Runs of equal non-zero codes in a full-length ambiguity mask.
pub(crate) fn runs_from_mask(mask: &[u8]) -> Vec<(u32, u32, u8)> {
    let mut runs: Vec<(u32, u32, u8)> = Vec::new();
    for (i, &c) in mask.iter().enumerate() {
        if c == 0 { continue; }
        match runs.last_mut() {
            Some((s, l, code)) if *code == c && (*s + *l) as usize == i => *l += 1,
            _ => runs.push((i as u32, 1, c)),
        }
    }
    runs
}

impl CompactSeq {
    /// From the arrays 3.2.0 kept: a sentinel-wrapped decoded plus strand
    /// (bases 0..=3) and its ambiguity mask (empty, or full length).
    pub(crate) fn from_decoded(name: String, defline: Option<String>, plus: &[u8], mask: &[u8]) -> Self {
        let bases = &plus[1..plus.len() - 1];
        debug_assert!(bases.iter().all(|&b| b < 4), "decoded bases must be 0..=3");
        let mut packed = Vec::new();
        pack_ncbi2na(bases, &mut packed);
        CompactSeq { name, defline, len: bases.len() as u32, packed, runs: runs_from_mask(mask),
                     has_mask: !mask.is_empty() }
    }
}

impl SubjectStore {
    pub fn len(&self) -> usize { self.recs.len() }
    pub fn is_empty(&self) -> bool { self.recs.is_empty() }

    pub(crate) fn defline(&self, i: usize) -> Option<&str> {
        if !self.has_deflines { return None; }
        let r = &self.recs[i];
        let b = &self.deflines[r.defl_off as usize..r.defl_off as usize + r.defl_len as usize];
        // Validated when the store was built or the index opened.
        std::str::from_utf8(b).ok()
    }

    pub(crate) fn has_amb(&self, i: usize) -> bool { self.recs[i].has_mask }

    fn runs(&self, i: usize) -> impl Iterator<Item = (u32, u32, u8)> + '_ {
        let r = &self.recs[i];
        let a = &self.amb[r.amb_start as usize * AMB_RUN_BYTES
            ..(r.amb_start as usize + r.amb_count as usize) * AMB_RUN_BYTES];
        a.chunks_exact(AMB_RUN_BYTES).map(|c| {
            (u32::from_le_bytes(c[0..4].try_into().unwrap()),
             u32::from_le_bytes(c[4..8].try_into().unwrap()),
             c[8])
        })
    }

    fn packed_bytes(&self, i: usize) -> &[u8] {
        let r = &self.recs[i];
        &self.packed[r.packed_off as usize..r.packed_off as usize + (r.len as usize).div_ceil(4)]
    }

    /// Subject `i`'s packed strand as the scanner reads it: ceil(len/4)
    /// bytes then `PACKED_TAIL_PAD` zeros, written to `buf`.
    pub(crate) fn scan_bytes(&self, i: usize, buf: &mut Vec<u8>) {
        buf.clear();
        buf.extend_from_slice(self.packed_bytes(i));
        buf.extend_from_slice(&[0; PACKED_TAIL_PAD]);
    }

    /// The sentinel-wrapped decoded plus strand.
    pub(crate) fn plus(&self, i: usize) -> Vec<u8> {
        let n = self.recs[i].len as usize;
        let mut v = vec![NUCL_SENTINEL; n + 2];
        unpack_ncbi2na(self.packed_bytes(i), &mut v[1..n + 1]);
        v
    }

    /// The full-length ambiguity mask, or empty.
    pub(crate) fn n_mask(&self, i: usize) -> Vec<u8> {
        if !self.has_amb(i) { return Vec::new(); }
        let mut m = vec![0u8; self.recs[i].len as usize];
        for (s, l, c) in self.runs(i) {
            m[s as usize..(s + l) as usize].fill(c);
        }
        m
    }

    /// Rebuild everything the engine needs for subject `i`.
    pub fn materialize(&self, i: usize) -> SubjectViews {
        let plus: Arc<[u8]> = Arc::from(self.plus(i));
        let n_mask: Arc<[u8]> = Arc::from(self.n_mask(i));
        let mut packed_plus = Vec::with_capacity(3 + self.packed_bytes(i).len() + PACKED_TAIL_PAD);
        packed_plus.extend_from_slice(&[0, 0, 0]);
        packed_plus.extend_from_slice(self.packed_bytes(i));
        packed_plus.extend_from_slice(&[0; PACKED_TAIL_PAD]);
        let prepared = Arc::new(prepare_with_packed(&plus, n_mask.clone(), Arc::from(packed_plus)));
        SubjectViews { plus, n_mask, prepared }
    }
}

/// `prepare_subject_strands_shared` with the packed strand already known
/// (the store holds it), and `align` aliasing `plus` when there is no
/// ambiguity, as the cached path always did.
fn prepare_with_packed(plus: &Arc<[u8]>, n_mask: Arc<[u8]>, packed_plus: Arc<[u8]>) -> PreparedSubject {
    let rc: Arc<[u8]> = Arc::from(revcomp_blastna(plus));
    if n_mask.is_empty() {
        return PreparedSubject {
            rc: rc.clone(), packed_plus, align: plus.clone(), align_rc: rc,
            n_mask_rc: Arc::from(Vec::new()),
        };
    }
    let mut s = plus.to_vec();
    for (i, &code) in n_mask.iter().enumerate() {
        if code != 0 { s[i + 1] = code; }
    }
    let align_rc: Arc<[u8]> = Arc::from(revcomp_blastna(&s));
    let n_mask_rc: Vec<u8> = n_mask
        .iter()
        .rev()
        .map(|&c| if c == 0 { 0 } else { BLASTNA_COMPLEMENT[c as usize] })
        .collect();
    PreparedSubject { rc, packed_plus, align: Arc::from(s), align_rc, n_mask_rc: Arc::from(n_mask_rc) }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::blast::util::{blast_compress_blastna_sequence, seqblk_from_blastna};
    use crate::seq::prepare_subject_strands;

    fn lcg(seed: &mut u64) -> u64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        *seed >> 33
    }

    /// For random lengths and masks, materialize() == what 3.2.0 built.
    #[test]
    fn materialize_matches_legacy_arrays() {
        let mut seed = 7u64;
        for len in (0..40).chain([255, 256, 257, 1000, 4097]) {
            for with_amb in [false, true] {
                let bases: Vec<u8> = (0..len).map(|_| (lcg(&mut seed) & 3) as u8).collect();
                let mut plus = vec![15u8];
                plus.extend_from_slice(&bases);
                plus.push(15);
                let mask: Vec<u8> = if with_amb && len == 7 {
                    vec![0; 7] // present but all zero (2bit N block of size 0)
                } else if with_amb && len > 0 {
                    (0..len).map(|i| if lcg(&mut seed) % 5 == 0 || (i > 3 && i < 9) {
                        4 + (lcg(&mut seed) % 11) as u8 } else { 0 }).collect()
                } else { Vec::new() };
                let mut b = StoreBuilder::new(true);
                b.push(CompactSeq::from_decoded("x".into(), Some("x d".into()), &plus, &mask));
                let st = b.finish();
                let v = st.materialize(0);
                let legacy = prepare_subject_strands(&plus, &mask);
                let mut blk = seqblk_from_blastna(&bases);
                blast_compress_blastna_sequence(&mut blk);
                assert_eq!(&v.plus[..], &plus[..], "plus len {len}");
                assert_eq!(&v.n_mask[..], &mask[..], "mask len {len}");
                assert_eq!(&v.prepared.rc[..], &legacy.rc[..]);
                assert_eq!(&v.prepared.packed_plus[..], &blk.packed[..], "packed len {len}");
                assert_eq!(&v.prepared.packed_plus[..], &legacy.packed_plus[..]);
                assert_eq!(&v.prepared.align[..], &legacy.align[..]);
                assert_eq!(&v.prepared.align_rc[..], &legacy.align_rc[..]);
                assert_eq!(&v.prepared.n_mask_rc[..], &legacy.n_mask_rc[..]);
                assert_eq!(st.defline(0), Some("x d"));
            }
        }
    }
}
