//! Fast path for reading a FASTA subject database straight into the compact
//! store: the file is memory-mapped, split at lines that start with '>', and
//! the records are parsed, encoded, resolved and packed in parallel.
//!
//! It accepts exactly what `FastaReader` + `FastaDb` accept and produces the
//! same subjects.  Anything it is not sure about (a malformed line, a
//! duplicate id, an over-long sequence, no records) makes it give up, and the
//! caller falls back to the sequential reader, which then reports the error
//! with its usual message and line number.

use memmap2::Mmap;
use rayon::prelude::*;

use crate::encoding::IUPAC_TO_BLASTNA;
use crate::seq::store::{pack_ncbi2na, CompactSeq, StoreBuilder, SubjectStore};
use crate::seq::twobit::LazyRandom;
use crate::seq::MAX_SEQ_LEN;

/// Sequence byte -> BLASTNA code, or 255 for anything `FastaReader` refuses
/// inside a sequence line (whitespace, ';', '>', other characters).
static ENC: [u8; 256] = {
    let mut t = [255u8; 256];
    let ok = b"ACGTURYMKWSBDHVNX-acgturymkwsbdhvnx";
    let mut i = 0;
    while i < ok.len() {
        t[ok[i] as usize] = IUPAC_TO_BLASTNA[ok[i] as usize];
        i += 1;
    }
    t
};

/// Byte offsets of the lines that start with '>'.
fn header_starts(data: &[u8]) -> Vec<usize> {
    const PIECE: usize = 1 << 22;
    let n_pieces = data.len().div_ceil(PIECE);
    let parts: Vec<Vec<usize>> = (0..n_pieces)
        .into_par_iter()
        .map(|k| {
            let lo = k * PIECE;
            let hi = ((k + 1) * PIECE).min(data.len());
            let mut v = Vec::new();
            for p in lo..hi {
                if data[p] == b'>' && (p == 0 || data[p - 1] == b'\n') {
                    v.push(p);
                }
            }
            v
        })
        .collect();
    parts.concat()
}

/// Parse one record (from its '>' to the next header or the end of file).
fn parse_record(rec: &[u8]) -> Option<CompactSeq> {
    let (hdr, body) = match rec.iter().position(|&b| b == b'\n') {
        Some(nl) => (&rec[1..nl], &rec[nl + 1..]),
        None => (&rec[1..], &rec[rec.len()..]),
    };
    let defline = std::str::from_utf8(hdr).ok()?.trim_end_matches(['\n', '\r']).to_owned();
    let id = defline.split_whitespace().next()?.to_owned();

    let mut codes: Vec<u8> = Vec::with_capacity(body.len());
    for line in body.split(|&b| b == b'\n') {
        let line = line.trim_ascii();
        if line.is_empty() {
            continue;
        }
        let start = codes.len();
        codes.extend(line.iter().map(|&b| ENC[b as usize]));
        if codes[start..].contains(&255) {
            return None;
        }
    }
    if codes.len() > MAX_SEQ_LEN {
        return None;
    }

    // Ambiguity runs from the original codes, then NCBI's constrained-random
    // resolution: RNG seeded with the length, one draw per ambiguous base in
    // 5'->3' order (as FastaDb::get_full_sequence_blastna).
    let mut runs: Vec<(u32, u32, u8)> = Vec::new();
    let mut rng = LazyRandom::new(codes.len() as u32);
    for (i, c) in codes.iter_mut().enumerate() {
        if *c >= 4 {
            match runs.last_mut() {
                Some((s, l, code)) if *code == *c && (*s + *l) as usize == i => *l += 1,
                _ => runs.push((i as u32, 1, *c)),
            }
            *c = rng.get().next_base_iupac(*c);
        }
    }
    let mut packed = Vec::new();
    pack_ncbi2na(&codes, &mut packed);
    let has_mask = !runs.is_empty();
    Some(CompactSeq { name: id, defline: Some(defline), len: codes.len() as u32, packed, runs, has_mask })
}

/// Read `path` into a store, or None to fall back to the sequential reader.
pub(crate) fn read_fasta_store(path: &std::path::Path) -> Option<SubjectStore> {
    let f = std::fs::File::open(path).ok()?;
    // SAFETY: read-only map of a regular file that is only read while mapped;
    // a file truncated meanwhile could fault, as with any mmap reader.
    let map = unsafe { Mmap::map(&f) }.ok()?;
    let data: &[u8] = &map;
    let starts = header_starts(data);
    if starts.is_empty() {
        return None;
    }
    // Before the first header only blank lines are allowed.
    if data[..starts[0]].split(|&b| b == b'\n').any(|l| !l.trim_ascii().is_empty()) {
        return None;
    }
    let parsed: Vec<Option<CompactSeq>> = (0..starts.len())
        .into_par_iter()
        .map(|k| {
            let end = starts.get(k + 1).copied().unwrap_or(data.len());
            parse_record(&data[starts[k]..end])
        })
        .collect();
    let mut seen = std::collections::HashSet::with_capacity(parsed.len());
    let mut b = StoreBuilder::new(true);
    for c in parsed {
        let c = c?;
        if !seen.insert(c.name.clone()) {
            return None;
        }
        b.push(c);
    }
    Some(b.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::store::SubjectStore;
    use crate::seq::FastaDb;

    fn tmp(tag: &str, text: &[u8]) -> std::path::PathBuf {
        let p = std::env::temp_dir().join(format!("rmblast-fastfast-{}-{tag}.fa", std::process::id()));
        std::fs::write(&p, text).unwrap();
        p
    }

    fn legacy(p: &std::path::Path) -> Vec<(String, Option<String>, Vec<u8>, Vec<u8>)> {
        let db = FastaDb::open(p).unwrap();
        db.sequences.iter().map(|s| (
            s.name.clone(),
            db.defline(&s.name).map(str::to_owned),
            db.get_full_sequence_blastna(&s.name).unwrap(),
            db.get_n_mask(&s.name),
        )).collect()
    }

    fn fast(st: &SubjectStore) -> Vec<(String, Option<String>, Vec<u8>, Vec<u8>)> {
        (0..st.len()).map(|i| (
            st.seqs[i].name.clone(), st.defline(i).map(str::to_owned), st.plus(i), st.n_mask(i),
        )).collect()
    }

    #[test]
    fn fast_reader_matches_legacy() {
        let text: &[u8] = b"\n  \n>s1 first one \r\nACGTRYKM\r\n  wsbdhvn \n\nNNNNNNNNacgu\n>s2\n>s3\tx\nX-x-ACG\n>s4 \xc3\xa9\nACGTNNNNNNNNNNACGT";
        let p = tmp("ok", text);
        let st = read_fasta_store(&p).expect("fast path");
        assert_eq!(fast(&st), legacy(&p));
        // A longer record with many ambiguities.
        let mut big = b">big\n".to_vec();
        let mut seed = 3u64;
        for i in 0..20000 {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
            big.push(b"ACGTACGTACGTNRYKMSWBDHV"[(seed >> 40) as usize % 23]);
            if i % 61 == 60 { big.push(b'\n'); }
        }
        let p = tmp("big", &big);
        assert_eq!(fast(&read_fasta_store(&p).unwrap()), legacy(&p));
    }

    #[test]
    fn fast_reader_gives_up_where_legacy_errors() {
        for (tag, text) in [
            ("pre", &b"ACGT\n>s\nACGT\n"[..]),
            ("ws", b">s\nAC GT\n"),
            ("semi", b">s\n;c\nACGT\n"),
            ("gt", b">s\nAC\n >x\n"),
            ("bad", b">s\nACGZ\n"),
            ("noid", b">  \nACGT\n"),
            ("dup", b">a\nAC\n>a\nGT\n"),
            ("utf8", b">s\xff\nACGT\n"),
            ("none", b"\n\n"),
        ] {
            let p = tmp(tag, text);
            assert!(read_fasta_store(&p).is_none(), "{tag}");
        }
    }
}
