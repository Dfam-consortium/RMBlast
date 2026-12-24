pub mod fasta;
pub mod fasta_db;
pub mod twobit;
pub mod store;
mod fasta_fast;
pub mod index;

pub use fasta::{FastaRecord, FastaReader};
pub use fasta_db::FastaDb;
pub use twobit::{SeqInfo, TwoBitFile};
pub use store::{SubjectStore, SubjectViews};
use store::{CompactSeq, StoreBuilder};

use std::io::Read;
use std::collections::HashMap;
use std::sync::{Arc, OnceLock};
use anyhow::Result;

use crate::blast::util::{blast_compress_blastna_sequence, seqblk_from_blastna};
use crate::encoding::{revcomp_blastna, BLASTNA_COMPLEMENT};

/// The longest query or subject the engine accepts: its coordinates are i32,
/// as NCBI's are Int4.  Longer sequences used to wrap and silently give no
/// hits, so they are refused instead.
pub const MAX_SEQ_LEN: usize = i32::MAX as usize;

/// Err(message) if a sequence of `len` bases is longer than [`MAX_SEQ_LEN`].
pub fn check_seq_len(id: &str, len: usize) -> std::result::Result<(), String> {
    if len > MAX_SEQ_LEN {
        return Err(format!(
            "sequence '{id}' has {len} bases; the longest supported is {MAX_SEQ_LEN} (2^31 - 1)"));
    }
    Ok(())
}

/// Per-subject derived strands, shared across searches.
///
/// Everything here depends only on the subject bytes + its n_mask (the
/// ambiguity RNG is seeded by sequence length), so it is identical for every
/// query searched against the same subject and can be computed once and
/// shared.  `packed_*` keep the 3 pre-sequence padding bytes (callers index
/// `[3..]`, matching `SeqBlk::packed`).
pub struct PreparedSubject {
    /// Reverse complement, sentinels included (as `revcomp_blastna` returns).
    pub rc: Arc<[u8]>,
    /// Plus strand packed to NCBI2NA (3 padding bytes + 4 bases/byte).
    pub packed_plus: Arc<[u8]>,
    /// Subject with original ambiguity codes restored from n_mask (the
    /// Phase 2b alignment view).  Aliases the plus sequence when n_mask is
    /// empty.
    pub align: Arc<[u8]>,
    /// Reverse complement of `align`.  Aliases `rc` when n_mask is empty.
    pub align_rc: Arc<[u8]>,
    /// n_mask reversed + complemented (minus-strand Phase 2b view); empty
    /// when n_mask is empty.
    pub n_mask_rc: Arc<[u8]>,
}

/// Compute the derived strands for a sentinel-wrapped BLASTNA subject exactly
/// as the search entry points historically did per call.
pub fn prepare_subject_strands(subject_plus: &[u8], n_mask: &[u8]) -> PreparedSubject {
    prepare_subject_strands_shared(subject_plus, None, n_mask)
}

/// Like [`prepare_subject_strands`] but, when `plus_arc` is supplied, the
/// ambiguity-free `align` view aliases it instead of copying the sequence.
fn prepare_subject_strands_shared(
    subject_plus: &[u8],
    plus_arc: Option<&Arc<[u8]>>,
    n_mask: &[u8],
) -> PreparedSubject {
    let n = subject_plus.len().saturating_sub(2);
    let rc: Arc<[u8]> = Arc::from(revcomp_blastna(subject_plus));
    let packed_plus = {
        let mut blk = seqblk_from_blastna(&subject_plus[1..1 + n]);
        blast_compress_blastna_sequence(&mut blk);
        blk.packed
    };
    let (align, align_rc, n_mask_rc) = if n_mask.is_empty() {
        let align = match plus_arc {
            Some(a) => a.clone(),
            None => Arc::from(subject_plus.to_vec()),
        };
        (align, rc.clone(), Arc::from(Vec::new()))
    } else {
        let mut s = subject_plus.to_vec();
        for (i, &code) in n_mask.iter().enumerate() {
            if code != 0 { s[i + 1] = code; }
        }
        let align_rc: Arc<[u8]> = Arc::from(revcomp_blastna(&s));
        let n_mask_rc: Vec<u8> = n_mask
            .iter()
            .rev()
            .map(|&c| if c == 0 { 0 } else { BLASTNA_COMPLEMENT[c as usize] })
            .collect();
        (Arc::from(s), align_rc, Arc::from(n_mask_rc))
    };
    PreparedSubject {
        rc,
        packed_plus: Arc::from(packed_plus),
        align,
        align_rc,
        n_mask_rc,
    }
}

/// Unified subject-database handle that accepts either a FASTA or a 2bit file.
///
/// Format detection order:
///   1. Extension (case-insensitive): `.fa`, `.fasta`, `.fas`, `.fna`, `.fn`
///      → FASTA; `.2bit` → 2bit.
///   2. For files with no recognised extension, peek at the first byte:
///      `>` → FASTA; otherwise 2bit.
///
/// When a .2bit database is opened a note is printed to stderr explaining
/// that non-N IUB codes are not preserved and FASTA is preferred for full
/// IUB fidelity.
enum SubjectBackend {
    TwoBit(TwoBitFile),
    Fasta(FastaDb),
}

impl SubjectBackend {
    fn sequences(&self) -> &[SeqInfo] {
        match self {
            SubjectBackend::TwoBit(db) => &db.sequences,
            SubjectBackend::Fasta(db) => &db.sequences,
        }
    }
    fn decode(&self, name: &str) -> Result<Vec<u8>> {
        match self {
            SubjectBackend::TwoBit(db) => db
                .get_full_sequence_blastna(name)
                .map_err(|e| anyhow::anyhow!("{}", e)),
            SubjectBackend::Fasta(db) => db
                .get_full_sequence_blastna(name)
                .map_err(|e| anyhow::anyhow!("{}", e)),
        }
    }
    fn nmask(&self, name: &str) -> Vec<u8> {
        match self {
            SubjectBackend::TwoBit(db) => db.get_n_mask(name).unwrap_or_default(),
            SubjectBackend::Fasta(db) => db.get_n_mask(name),
        }
    }
}

/// Unified subject-database handle (FASTA or 2bit).
///
/// Subjects are held in compact form ([`SubjectStore`]: 2-bit packed bases +
/// ambiguity runs, about 0.25 byte per base, like NCBI's `.nsq`).  The arrays
/// the engine works on are rebuilt per subject by [`SubjectDb::views`], bit
/// for bit what earlier versions decoded at load.  When all subjects' views
/// fit in [`VIEW_CACHE_BUDGET`] and subjects will be searched more than once
/// ([`SubjectDb::enable_cache`]), they are cached on first use and shared by
/// every query and chunk (the many-queries x large-subject shape, e.g. a TE
/// library query file against one chromosome, re-derives nothing); otherwise
/// each search rebuilds them and drops them when it is done with the subject,
/// so memory stays near the compact size (e.g. one short query against a
/// 400 Mb library: 2.3 GB in 3.2.0).
pub struct SubjectDb {
    store: SubjectStore,
    name_to_index: HashMap<String, usize>,
    /// Slots for cached views, when they fit the budget.
    cache: Option<Vec<OnceLock<Arc<SubjectViews>>>>,
    /// Whether the cache is in use yet: only once a subject will be searched
    /// more than once ([`SubjectDb::enable_cache`]); one query against a
    /// subject gains nothing from keeping its arrays.
    cache_on: std::sync::atomic::AtomicBool,
}

/// Cache the per-subject views when all of them together are at most this
/// size (estimated).  Above it they are rebuilt per search.
pub const VIEW_CACHE_BUDGET: u64 = 1 << 30;

impl SubjectDb {
    /// Open a database file, autodetecting format by extension then magic byte.
    ///
    /// If `<path>.rmbi` exists (see [`index`]) and matches the file, it is
    /// memory-mapped instead of reading the file.
    pub fn open(path: &str) -> Result<Self> {
        if let Some(store) = index::open_index(std::path::Path::new(path))? {
            if !store.has_deflines {
                Self::twobit_note();
            }
            return Ok(Self::from_store(store));
        }
        Ok(Self::from_store(Self::read_source(path)?))
    }

    /// Read a FASTA or 2bit file into the compact store.
    pub(crate) fn read_source(path: &str) -> Result<SubjectStore> {
        if Self::is_fasta(path) {
            if let Some(store) = fasta_fast::read_fasta_store(std::path::Path::new(path)) {
                return Ok(store);
            }
            // Fall through: the sequential reader accepts the same files and
            // reports what is wrong with this one.
        }
        let backend = Self::open_backend(path)?;
        Self::store_from_backend(&backend)
    }

    /// Build the compact store from a backend, decoding subjects in parallel.
    fn store_from_backend(backend: &SubjectBackend) -> Result<SubjectStore> {
        use rayon::prelude::*;
        let seqs = backend.sequences();
        let compact: Vec<Result<CompactSeq>> = seqs
            .par_iter()
            .enumerate()
            .map(|(i, si)| {
                if let SubjectBackend::TwoBit(db) = backend {
                    return Ok(db.compact(i));
                }
                let plus = backend.decode(&si.name)?;
                let mask = backend.nmask(&si.name);
                let defl = match backend {
                    SubjectBackend::Fasta(db) => db.defline(&si.name).map(str::to_owned),
                    SubjectBackend::TwoBit(_) => None,
                };
                Ok(CompactSeq::from_decoded(si.name.clone(), defl, &plus, &mask))
            })
            .collect();
        let mut b = StoreBuilder::new(matches!(backend, SubjectBackend::Fasta(_)));
        for c in compact {
            b.push(c?);
        }
        Ok(b.finish())
    }

    /// Wrap a store (built from a source file or mapped from an index).
    pub(crate) fn from_store(store: SubjectStore) -> Self {
        let mut name_to_index = HashMap::with_capacity(store.len());
        let mut est = 0u64;
        for (i, si) in store.seqs.iter().enumerate() {
            // every source rejects duplicate names when it is read
            let dup = name_to_index.insert(si.name.clone(), i);
            debug_assert!(dup.is_none(), "duplicate subject name '{}'", si.name);
            est += SubjectViews::estimate_bytes(si.dna_size as u64, store.has_amb(i));
        }
        let cache = (est <= VIEW_CACHE_BUDGET)
            .then(|| (0..store.len()).map(|_| OnceLock::new()).collect());
        SubjectDb { store, name_to_index, cache, cache_on: std::sync::atomic::AtomicBool::new(false) }
    }

    fn open_backend(path: &str) -> Result<SubjectBackend> {
        if Self::path_looks_like_fasta(path) {
            let db = FastaDb::open(path)
                .map_err(|e| anyhow::anyhow!("opening FASTA database '{}': {}", path, e))?;
            return Ok(SubjectBackend::Fasta(db));
        }
        if Self::path_looks_like_twobit(path) {
            return Self::open_twobit(path);
        }
        // Unknown extension — peek at the first byte to decide.
        let first_byte = std::fs::File::open(path)
            .and_then(|mut f| {
                let mut buf = [0u8; 1];
                f.read_exact(&mut buf).map(|_| buf[0])
            })
            .map_err(|e| anyhow::anyhow!("cannot read database '{}': {}", path, e))?;
        if first_byte == b'>' {
            let db = FastaDb::open(path)
                .map_err(|e| anyhow::anyhow!("opening FASTA database '{}': {}", path, e))?;
            Ok(SubjectBackend::Fasta(db))
        } else {
            Self::open_twobit(path)
        }
    }

    /// The same choice `open_backend` makes, without opening anything.
    fn is_fasta(path: &str) -> bool {
        if Self::path_looks_like_fasta(path) { return true; }
        if Self::path_looks_like_twobit(path) { return false; }
        let mut b = [0u8; 1];
        std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut b)).is_ok() && b[0] == b'>'
    }

    fn path_looks_like_fasta(path: &str) -> bool {
        let lower = path.to_ascii_lowercase();
        lower.ends_with(".fa")
            || lower.ends_with(".fasta")
            || lower.ends_with(".fas")
            || lower.ends_with(".fna")
            || lower.ends_with(".fn")
    }

    fn path_looks_like_twobit(path: &str) -> bool {
        path.to_ascii_lowercase().ends_with(".2bit")
    }

    fn open_twobit(path: &str) -> Result<SubjectBackend> {
        Self::twobit_note();
        let db = TwoBitFile::open(path)
            .map_err(|e| anyhow::anyhow!("opening 2bit database '{}': {}", path, e))?;
        Ok(SubjectBackend::TwoBit(db))
    }

    fn twobit_note() {
        eprintln!(
            "Note: .2bit database — non-N IUB ambiguity codes (R/Y/K/M/W/S/B/D/H/V) \
             are not preserved in the .2bit format and will be treated as N. \
             For full IUB fidelity supply the database in FASTA format."
        );
    }

    /// Metadata for all sequences in the database.
    pub fn sequences(&self) -> &[SeqInfo] {
        &self.store.seqs
    }

    /// A subject's full defline (everything after '>'); None for a 2bit
    /// database, which stores only names.
    pub fn defline(&self, name: &str) -> Option<&str> {
        self.name_to_index.get(name).and_then(|&i| self.store.defline(i))
    }

    fn index_of(&self, name: &str) -> Result<usize> {
        self.name_to_index
            .get(name)
            .copied()
            .ok_or_else(|| anyhow::anyhow!("sequence '{}' not found in database", name))
    }

    /// Everything the engine needs for one subject: decoded plus strand
    /// (sentinels included, ambiguities resolved), ambiguity mask, and the
    /// derived strands.  Cached or rebuilt, per [`SubjectDb`].
    pub fn views(&self, name: &str) -> Result<Arc<SubjectViews>> {
        let i = self.index_of(name)?;
        Ok(match self.active_cache() {
            Some(c) => c[i].get_or_init(|| Arc::new(self.store.materialize(i))).clone(),
            None => Arc::new(self.store.materialize(i)),
        })
    }

    /// For a lazy search: the subject's length, with its packed strand as the
    /// scanner reads it written to `buf` (see
    /// `search::engine::search_with_query_lookup_lazy`).  Its full arrays come
    /// from [`SubjectDb::views`], only if the scan needs them.
    pub fn scan_packed(&self, name: &str, buf: &mut Vec<u8>) -> Result<u32> {
        let i = self.index_of(name)?;
        self.store.scan_bytes(i, buf);
        Ok(self.store.recs[i].len)
    }

    /// Decoded BLASTNA sequence (sentinels included, ambiguities resolved).
    /// Prefer [`SubjectDb::views`] when more than one array is needed.
    pub fn get_full_sequence_blastna(&self, name: &str) -> Result<Arc<[u8]>> {
        if self.active_cache().is_none() {
            return Ok(Arc::from(self.store.plus(self.index_of(name)?)));
        }
        Ok(self.views(name)?.plus.clone())
    }

    /// Derived strands (reverse complement, packed NCBI2NA, alignment views).
    pub fn get_prepared(&self, name: &str) -> Result<Arc<PreparedSubject>> {
        Ok(self.views(name)?.prepared.clone())
    }

    /// Ambiguity mask (empty if the subject has no ambiguity).
    pub fn get_n_mask(&self, name: &str) -> Arc<[u8]> {
        let Ok(i) = self.index_of(name) else { return Arc::from(Vec::new()) };
        if self.active_cache().is_none() {
            return Arc::from(self.store.n_mask(i));
        }
        self.views(name).map(|v| v.n_mask.clone()).unwrap_or_else(|_| Arc::from(Vec::new()))
    }

    /// Start caching per-subject views, if they fit [`VIEW_CACHE_BUDGET`]:
    /// call it once subjects will be searched more than once (a second
    /// query, a query searched in chunks, queries searched in parallel).
    pub fn enable_cache(&self) {
        self.cache_on.store(true, std::sync::atomic::Ordering::Relaxed);
    }

    /// Whether per-subject views are being cached.
    pub fn caches_views(&self) -> bool {
        self.active_cache().is_some()
    }

    fn active_cache(&self) -> Option<&Vec<OnceLock<Arc<SubjectViews>>>> {
        if self.cache_on.load(std::sync::atomic::Ordering::Relaxed) { self.cache.as_ref() } else { None }
    }
}
