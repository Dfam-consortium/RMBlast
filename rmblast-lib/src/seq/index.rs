//! `.rmbi` subject index: the compact store ([`SubjectStore`]) written to a
//! file that is memory-mapped and used as is.
//!
//! Like NCBI's `.nsq`, it holds each subject's bases 2 bits per base
//! (NCBI2NA, ambiguities already resolved exactly as makeblastdb resolves
//! them) and its ambiguity runs; it adds the names and deflines.  Opening it
//! reads only the record table and the names, so a search starts in well
//! under a second whatever the database size, and processes searching the
//! same database share one copy through the page cache.
//!
//! The index sits beside its source (`<source>.rmbi`) and records the
//! source's size and modification time; if either has changed it is ignored
//! with a warning and the source is read instead.  A damaged index is an
//! error.
//!
//! Layout (version 1, little-endian), offsets from the start of the file:
//!
//! ```text
//!   0  magic "RMBIDX\0\x01"           8 bytes
//!   8  u32 version (1)    12 u32 flags (bit 0: has deflines)
//!  16  u64 source size    24 i64 source mtime (s)   32 u32 mtime (ns)  36 u32 0
//!  40  u64 number of subjects
//!  48  (u64 offset, u64 length) of: records, names, deflines, packed, ambiguity runs
//! 128  sections
//! ```
//!
//! A record is 56 bytes: u32 length, u32 run count, u64 packed offset, u64
//! first run, u64 defline offset, u32 defline length, u32 name length, u64
//! name offset, u32 flags (bit 0: has an ambiguity mask), u32 0.  A run is
//! 12 bytes: u32 start, u32 length, u8 code, 3 bytes 0.

use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use anyhow::{bail, Context, Result};
use memmap2::Mmap;

use crate::seq::store::{Bytes, Rec, SubjectStore, AMB_RUN_BYTES};
use crate::seq::twobit::SeqInfo;
use crate::seq::MAX_SEQ_LEN;

const MAGIC: &[u8; 8] = b"RMBIDX\0\x01";
const VERSION: u32 = 1;
const HEADER: usize = 128;
const REC: usize = 56;

/// The index file that belongs to database `source`.
pub fn index_path(source: &str) -> PathBuf {
    PathBuf::from(format!("{source}.rmbi"))
}

/// (size, mtime seconds, mtime nanoseconds) of the source file.
fn source_stamp(source: &Path) -> Result<(u64, i64, u32)> {
    let md = std::fs::metadata(source).with_context(|| format!("reading '{}'", source.display()))?;
    let t = md.modified().with_context(|| format!("modification time of '{}'", source.display()))?;
    let (secs, nanos) = match t.duration_since(std::time::UNIX_EPOCH) {
        Ok(d) => (d.as_secs() as i64, d.subsec_nanos()),
        Err(e) => {
            let d = e.duration();
            (-(d.as_secs() as i64) - i64::from(d.subsec_nanos() > 0),
             if d.subsec_nanos() > 0 { 1_000_000_000 - d.subsec_nanos() } else { 0 })
        }
    };
    Ok((md.len(), secs, nanos))
}

/// Write `store`, read from `source`, as `out` (via a temporary file and a
/// rename, so a reader never sees a partial index).
pub fn write_index(store: &SubjectStore, source: &Path, out: &Path) -> Result<()> {
    let (size, secs, nanos) = source_stamp(source)?;
    let n = store.recs.len();
    let names: Vec<&str> = store.seqs.iter().map(|s| s.name.as_str()).collect();
    let names_len: usize = names.iter().map(|s| s.len()).sum();
    let sections = [
        n * REC,
        names_len,
        store.deflines.len(),
        store.packed.len(),
        store.amb.len(),
    ];
    let mut offs = [0u64; 5];
    let mut at = HEADER as u64;
    for (o, &len) in offs.iter_mut().zip(&sections) {
        *o = at;
        at += len as u64;
    }

    let tmp = out.with_extension(format!("rmbi.tmp{}", std::process::id()));
    let f = std::fs::File::create(&tmp).with_context(|| format!("creating '{}'", tmp.display()))?;
    let mut w = BufWriter::with_capacity(1 << 20, f);
    let mut hdr = Vec::with_capacity(HEADER);
    hdr.extend_from_slice(MAGIC);
    hdr.extend_from_slice(&VERSION.to_le_bytes());
    hdr.extend_from_slice(&(store.has_deflines as u32).to_le_bytes());
    hdr.extend_from_slice(&size.to_le_bytes());
    hdr.extend_from_slice(&secs.to_le_bytes());
    hdr.extend_from_slice(&nanos.to_le_bytes());
    hdr.extend_from_slice(&0u32.to_le_bytes());
    hdr.extend_from_slice(&(n as u64).to_le_bytes());
    for (o, &len) in offs.iter().zip(&sections) {
        hdr.extend_from_slice(&o.to_le_bytes());
        hdr.extend_from_slice(&(len as u64).to_le_bytes());
    }
    hdr.resize(HEADER, 0);
    w.write_all(&hdr)?;

    let mut name_off = 0u64;
    for (r, name) in store.recs.iter().zip(&names) {
        let mut b = [0u8; REC];
        b[0..4].copy_from_slice(&r.len.to_le_bytes());
        b[4..8].copy_from_slice(&r.amb_count.to_le_bytes());
        b[8..16].copy_from_slice(&r.packed_off.to_le_bytes());
        b[16..24].copy_from_slice(&r.amb_start.to_le_bytes());
        b[24..32].copy_from_slice(&r.defl_off.to_le_bytes());
        b[32..36].copy_from_slice(&r.defl_len.to_le_bytes());
        b[36..40].copy_from_slice(&(name.len() as u32).to_le_bytes());
        b[40..48].copy_from_slice(&name_off.to_le_bytes());
        b[48..52].copy_from_slice(&(r.has_mask as u32).to_le_bytes());
        w.write_all(&b)?;
        name_off += name.len() as u64;
    }
    for name in &names {
        w.write_all(name.as_bytes())?;
    }
    w.write_all(&store.deflines)?;
    w.write_all(&store.packed)?;
    w.write_all(&store.amb)?;
    let f = w.into_inner().map_err(|e| e.into_error())?;
    f.sync_all()?;
    drop(f);
    std::fs::rename(&tmp, out)
        .with_context(|| format!("renaming '{}' to '{}'", tmp.display(), out.display()))?;
    Ok(())
}

fn u32_at(b: &[u8], o: usize) -> u32 { u32::from_le_bytes(b[o..o + 4].try_into().unwrap()) }
fn u64_at(b: &[u8], o: usize) -> u64 { u64::from_le_bytes(b[o..o + 8].try_into().unwrap()) }

/// The store in `source`'s index, if there is one that matches `source`.
/// `Ok(None)`: no index, or a stale one (with a warning).  `Err`: an index
/// that exists but is damaged.
pub(crate) fn open_index(source: &Path) -> Result<Option<SubjectStore>> {
    let ipath = index_path(&source.to_string_lossy());
    let f = match std::fs::File::open(&ipath) {
        Ok(f) => f,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => return Ok(None),
        Err(e) => return Err(e).with_context(|| format!("opening index '{}'", ipath.display())),
    };
    // SAFETY: read-only map; the index is replaced by rename, never rewritten
    // in place, so the mapped file does not change under us.
    let map = Arc::new(unsafe { Mmap::map(&f) }.with_context(|| format!("mapping '{}'", ipath.display()))?);
    let d: &[u8] = &map;
    let bad = |msg: String| anyhow::anyhow!(
        "index '{}' is damaged ({msg}); delete it or rebuild it with rmblast-index", ipath.display());
    if d.len() < HEADER || &d[0..8] != MAGIC {
        return Err(bad("not an rmblast index".into()));
    }
    if u32_at(d, 8) != VERSION {
        return Err(bad(format!("version {}, this rmblastn reads version {VERSION}", u32_at(d, 8))));
    }
    let has_deflines = u32_at(d, 12) & 1 != 0;
    let stamp = (u64_at(d, 16), u64_at(d, 24) as i64, u32_at(d, 32));
    if source_stamp(source)? != stamp {
        eprintln!(
            "Warning: [rmblastn] ignoring index '{}': '{}' has changed since it was built; \
             rebuild it with rmblast-index",
            ipath.display(), source.display());
        return Ok(None);
    }
    let n = u64_at(d, 40) as usize;
    let mut sec = [(0usize, 0usize); 5];
    for (k, s) in sec.iter_mut().enumerate() {
        let off = u64_at(d, 48 + 16 * k);
        let len = u64_at(d, 56 + 16 * k);
        let end = off.checked_add(len).filter(|&e| e <= d.len() as u64 && off >= HEADER as u64)
            .ok_or_else(|| bad(format!("section {k} lies outside the file")))?;
        *s = (off as usize, end as usize);
    }
    let [recs_s, names_s, defl_s, packed_s, amb_s] = sec;
    if recs_s.1 - recs_s.0 != n.checked_mul(REC).ok_or_else(|| bad("record count".into()))? {
        return Err(bad("record table size".into()));
    }
    if (amb_s.1 - amb_s.0) % AMB_RUN_BYTES != 0 {
        return Err(bad("ambiguity table size".into()));
    }
    let names_b = &d[names_s.0..names_s.1];
    let defl_b = &d[defl_s.0..defl_s.1];
    let packed_b = &d[packed_s.0..packed_s.1];
    let amb_b = &d[amb_s.0..amb_s.1];
    let n_runs = amb_b.len() / AMB_RUN_BYTES;
    let defl_str = std::str::from_utf8(defl_b).map_err(|_| bad("a defline is not UTF-8".into()))?;

    let mut seqs = Vec::with_capacity(n);
    let mut recs = Vec::with_capacity(n);
    let mut seen = std::collections::HashSet::with_capacity(n);
    for i in 0..n {
        let b = &d[recs_s.0 + i * REC..recs_s.0 + (i + 1) * REC];
        let r = Rec {
            len: u32_at(b, 0),
            amb_count: u32_at(b, 4),
            packed_off: u64_at(b, 8),
            amb_start: u64_at(b, 16),
            defl_off: u64_at(b, 24),
            defl_len: u32_at(b, 32),
            has_mask: u32_at(b, 48) & 1 != 0,
        };
        let (name_len, name_off) = (u32_at(b, 36) as u64, u64_at(b, 40));
        let rec_err = |what: &str| bad(format!("record {}: {what}", i + 1));
        if r.len as usize > MAX_SEQ_LEN { return Err(rec_err("length")); }
        let plen = (r.len as u64).div_ceil(4);
        if r.packed_off.checked_add(plen).is_none_or(|e| e > packed_b.len() as u64) {
            return Err(rec_err("bases outside the file"));
        }
        // Unused low bits of the last packed byte are zero, as the scanner expects.
        let rem = r.len % 4;
        if rem != 0 && packed_b[(r.packed_off + plen - 1) as usize] & ((1u8 << (2 * (4 - rem))) - 1) != 0 {
            return Err(rec_err("padding bits"));
        }
        if r.amb_start.checked_add(r.amb_count as u64).is_none_or(|e| e > n_runs as u64) {
            return Err(rec_err("ambiguity runs outside the file"));
        }
        if r.amb_count > 0 && !r.has_mask { return Err(rec_err("runs without a mask")); }
        let mut prev_end = 0u64;
        for k in 0..r.amb_count as usize {
            let o = (r.amb_start as usize + k) * AMB_RUN_BYTES;
            let (s, l, c) = (u32_at(amb_b, o) as u64, u32_at(amb_b, o + 4) as u64, amb_b[o + 8]);
            if l == 0 || s < prev_end || s + l > r.len as u64 || !(4..=14).contains(&c) {
                return Err(rec_err("ambiguity run"));
            }
            prev_end = s + l;
        }
        if has_deflines {
            let e = r.defl_off.checked_add(r.defl_len as u64);
            if e.is_none_or(|e| e > defl_b.len() as u64)
                || !defl_str.is_char_boundary(r.defl_off as usize)
                || !defl_str.is_char_boundary((r.defl_off + r.defl_len as u64) as usize) {
                return Err(rec_err("defline"));
            }
        }
        let name = name_off.checked_add(name_len).filter(|&e| e <= names_b.len() as u64)
            .and_then(|e| std::str::from_utf8(&names_b[name_off as usize..e as usize]).ok())
            .filter(|s| !s.is_empty())
            .ok_or_else(|| rec_err("name"))?;
        if !seen.insert(name) {
            return Err(rec_err(&format!("duplicate name '{name}'")));
        }
        seqs.push(SeqInfo { name: name.to_owned(), file_offset: 0, dna_size: r.len });
        recs.push(r);
    }
    drop(seen);
    let sub = |s: (usize, usize)| Bytes::Mapped(map.clone(), s.0..s.1);
    Ok(Some(SubjectStore {
        seqs,
        recs,
        packed: sub(packed_s),
        amb: sub(amb_s),
        deflines: sub(defl_s),
        has_deflines,
    }))
}

/// Build the index for database `source` (FASTA or 2bit) and write it
/// beside it; returns its path and the number of subjects.
pub fn build_index(source: &str) -> Result<(PathBuf, usize)> {
    let store = crate::seq::SubjectDb::read_source(source)?;
    if store.is_empty() {
        bail!("database '{}' contains no sequences", source);
    }
    let out = index_path(source);
    write_index(&store, Path::new(source), &out)?;
    Ok((out, store.len()))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::seq::SubjectDb;

    fn dir(tag: &str) -> PathBuf {
        let d = std::env::temp_dir().join(format!("rmblast-index-{}-{tag}", std::process::id()));
        let _ = std::fs::remove_dir_all(&d);
        std::fs::create_dir_all(&d).unwrap();
        d
    }

    const FA: &[u8] = b">a first\nACGTNNNNRYACGT\n>b\nGGGGCCCCAAAAT\n>c x\n\n>d\nnnnnACGTKMwsBDHVacgu\n";

    /// Every array of every subject, as the engine sees it.
    fn dump(db: &SubjectDb) -> Vec<(String, Option<String>, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>, Vec<u8>)> {
        db.sequences().iter().map(|s| {
            let v = db.views(&s.name).unwrap();
            (s.name.clone(), db.defline(&s.name).map(str::to_owned), v.plus.to_vec(), v.n_mask.to_vec(),
             v.prepared.packed_plus.to_vec(), v.prepared.align.to_vec(), v.prepared.align_rc.to_vec())
        }).collect()
    }

    #[test]
    fn index_round_trip_is_identical() {
        let d = dir("rt");
        let fa = d.join("db.fa");
        std::fs::write(&fa, FA).unwrap();
        let src = fa.to_str().unwrap();
        let plain = dump(&SubjectDb::open(src).unwrap());
        let (p, n) = build_index(src).unwrap();
        assert_eq!((p, n), (index_path(src), 4));
        let st = open_index(&fa).unwrap().expect("index used");
        assert!(matches!(st.packed, Bytes::Mapped(..)));
        assert_eq!(dump(&SubjectDb::from_store(st)), plain);
        assert_eq!(dump(&SubjectDb::open(src).unwrap()), plain);
    }

    #[test]
    fn stale_index_is_ignored() {
        let d = dir("stale");
        let fa = d.join("db.fa");
        std::fs::write(&fa, FA).unwrap();
        build_index(fa.to_str().unwrap()).unwrap();
        std::fs::write(&fa, b">z\nACGT\n").unwrap();
        assert!(open_index(&fa).unwrap().is_none());
        let db = SubjectDb::open(fa.to_str().unwrap()).unwrap();
        assert_eq!(db.sequences().len(), 1);
    }

    #[test]
    fn damaged_index_is_an_error() {
        let d = dir("bad");
        let fa = d.join("db.fa");
        std::fs::write(&fa, FA).unwrap();
        let (ip, _) = build_index(fa.to_str().unwrap()).unwrap();
        let good = std::fs::read(&ip).unwrap();
        let mut cases: Vec<Vec<u8>> = vec![good[..100].to_vec(), {
            let mut b = good.clone(); b[0] = b'X'; b }];
        // a record's length far past its bases
        let mut b = good.clone();
        let rec0 = u64_at(&good, 48) as usize;
        b[rec0..rec0 + 4].copy_from_slice(&u32::MAX.to_le_bytes());
        cases.push(b);
        // an ambiguity code that is not one
        let mut b = good.clone();
        let amb = u64_at(&good, 48 + 16 * 4) as usize;
        b[amb + 8] = 2;
        cases.push(b);
        // writing the file in place keeps the stamp only if mtime is restored
        let mtime = std::fs::metadata(&fa).unwrap().modified().unwrap();
        for c in cases {
            std::fs::write(&ip, &c).unwrap();
            std::fs::File::options().write(true).open(&fa).unwrap().set_modified(mtime).unwrap();
            assert!(open_index(&fa).is_err());
        }
    }
}
