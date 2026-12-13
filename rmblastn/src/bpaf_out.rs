//! BPAF version 1 output: `-outfmt bpaf -out FILE`.
//!
//! One record per HSP, written with the `bpaf-format` crate
//! (crates.io).  Query = the query sequence, target = the database
//! subject, as in tabular output.  A minus-strand HSP is stored with
//! `ORIENT_C`, which in a nucleotide file complements the target: the query
//! is read forward and the subject span is reverse-complemented, which is how
//! NCBI reports it (qseq forward, sseq on the minus strand).
//!
//! Each query's records are written together, sorted by query start, and the
//! query table lists every query in input order, so the file is sorted by
//! query (spec §8.3) and readers can look up regions of it.  Every query, and
//! every subject that has a hit, gets its length and MD5 (spec §8.2), taken
//! from the input files as written: the copies rmblastn searches have U, X
//! and '-' rewritten and, in the database, ambiguity codes resolved.

use std::collections::HashMap;
use std::fs::File;
use std::io::{BufRead, BufReader, BufWriter, Read};
use std::path::Path;

use anyhow::{bail, Context, Result};
use bpaf_format::v1::{meta_key, Alphabet, Options, SortOrder, Writer};
use bpaf_format::{Cigar, Record, SequenceMd5};
use rmblast_lib::encoding::BLASTNA_TO_IUPAC;
use rmblast_lib::hits::Strand;
use rmblast_lib::output::AlignResult;
use rmblast_lib::seq::SubjectDb;
use rmblast_lib::stats::blastna_to_iupac_aligned;
use rmblast_lib::ka_stats::RmStats;

/// Length and MD5 (spec §8.2: the upper-case letters) of one sequence.
pub type Digest = (u64, [u8; 16]);

/// What the records' divergence field holds (metadata key `divergence`).
const DIVERGENCE: &str =
    "kimura_cpg: Kimura two-parameter divergence with RepeatMasker's CpG adjustment \
     (rmblastn's cpg_kdiv field)";

/// Digest every record of a FASTA file, in file order.  The id is the
/// defline up to the first whitespace and the letters are every
/// non-whitespace byte of the sequence lines, as `FastaReader` reads them
/// (it rejects anything else, so a file this accepts wrongly never reaches a
/// search).
pub fn fasta_digests(path: &Path) -> Result<Vec<(String, Digest)>> {
    let f = File::open(path).with_context(|| format!("opening '{}'", path.display()))?;
    digests_from_reader(BufReader::with_capacity(1 << 20, f))
        .with_context(|| format!("reading '{}'", path.display()))
}

fn digests_from_reader<R: BufRead>(mut r: R) -> Result<Vec<(String, Digest)>> {
    let mut out = Vec::new();
    let mut cur: Option<(String, SequenceMd5)> = None;
    let mut line = Vec::new();
    let mut letters = Vec::new();
    let finish = |cur: Option<(String, SequenceMd5)>, out: &mut Vec<(String, Digest)>| {
        if let Some((id, h)) = cur {
            let n = h.length();
            out.push((id, (n, h.finish())));
        }
    };
    loop {
        line.clear();
        if r.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        if line.first() == Some(&b'>') {
            finish(cur.take(), &mut out);
            let id_end = line[1..].iter().position(|c| c.is_ascii_whitespace())
                .map_or(line.len(), |i| i + 1);
            cur = Some((String::from_utf8_lossy(&line[1..id_end]).into_owned(), SequenceMd5::new()));
        } else if let Some((_, h)) = cur.as_mut() {
            letters.clear();
            letters.extend(line.iter().copied().filter(|c| !c.is_ascii_whitespace()));
            h.update(&letters);
        }
    }
    finish(cur, &mut out);
    Ok(out)
}

/// True unless the file starts with the 2bit signature (0x1A412743, either
/// byte order): every other database rmblastn opens is FASTA.
fn is_fasta(path: &Path) -> Result<bool> {
    let mut b = [0u8; 4];
    let mut f = File::open(path).with_context(|| format!("opening '{}'", path.display()))?;
    let mut n = 0;
    while n < 4 {
        match f.read(&mut b[n..])? {
            0 => break,
            k => n += k,
        }
    }
    let sig = u32::from_le_bytes(b);
    Ok(!(n == 4 && (sig == 0x1A41_2743 || sig.swap_bytes() == 0x1A41_2743)))
}

/// Where subject digests come from.
enum SubjectDigests {
    /// A FASTA database, digested from the file.
    Fasta(HashMap<String, Digest>),
    /// A 2bit database holds only A, C, G, T and N blocks, which rmblastn
    /// keeps exactly (the N positions in the ambiguity mask), so its digests
    /// are computed from the loaded sequence.
    TwoBit,
}

pub struct BpafOut {
    w: Writer<BufWriter<File>>,
    path: String,
    /// Query digests in input order; the `next_query`-th is the next query
    /// to be written.
    queries: Vec<(String, Digest)>,
    next_query: usize,
    subjects: SubjectDigests,
    subjects_added: std::collections::HashSet<String>,
    scoring_system: String,
}

impl BpafOut {
    /// Create the file and digest the inputs.  `query_path` must be a file:
    /// the query letters are digested from it before the search.
    pub fn create(
        out_path: &str,
        query_path: &str,
        db_path: &str,
        matrix_path: &str,
        parameters: &str,
    ) -> Result<Self> {
        if query_path == "-" {
            bail!("-outfmt bpaf needs the query as a file, not standard input");
        }
        let queries = fasta_digests(Path::new(query_path))?;
        let subjects = if is_fasta(Path::new(db_path))? {
            SubjectDigests::Fasta(fasta_digests(Path::new(db_path))?.into_iter().collect())
        } else {
            SubjectDigests::TwoBit
        };
        let options = Options { require_sort: Some(SortOrder::Query), ..Options::default() };
        let mut w = Writer::create(out_path, options)
            .with_context(|| format!("creating BPAF file '{out_path}'"))?;
        w.set_meta(meta_key::PROGRAM, &format!("rmblastn {}", env!("RMBLAST_VERSION")));
        w.set_meta("parameters", parameters);
        w.set_meta(meta_key::DIVERGENCE, DIVERGENCE);
        w.set_query_file(&basename(query_path));
        w.set_target_file(&basename(db_path));
        Ok(BpafOut {
            w,
            path: out_path.to_string(),
            queries,
            next_query: 0,
            subjects,
            subjects_added: Default::default(),
            scoring_system: basename(matrix_path),
        })
    }

    /// Write one query's results.  Queries must come in input order, each
    /// once, hits or not: the query table follows the input.
    pub fn write_query(
        &mut self,
        query_id: &str,
        query_len: usize,
        results: &[AlignResult],
        db: &SubjectDb,
        ka: Option<&RmStats>,
    ) -> Result<()> {
        let (id, (len, md5)) = self.queries.get(self.next_query).with_context(|| {
            format!("query '{query_id}' is not in the digests of the query file")
        })?;
        if id != query_id || *len != query_len as u64 {
            bail!("query '{query_id}' ({query_len} letters) does not match record {} of the \
                   query file read for its digest ('{id}', {len} letters)", self.next_query + 1);
        }
        self.w.add_query_digest(query_id, Alphabet::Nucleotide, *len, *md5)
            .with_context(|| format!("BPAF: query '{query_id}'"))?;
        self.next_query += 1;

        let mut order: Vec<&AlignResult> = results.iter().collect();
        order.sort_by_key(|r| r.hsp.q_start); // stable: ties keep the tabular order
        for r in order {
            self.add_subject(&r.subject_id, db)?;
            let rec = self.record(r, ka)?;
            self.w.write_record(&rec).with_context(|| {
                format!("BPAF: record {}:{}-{} / {}", r.query_id, r.hsp.q_start + 1,
                    r.hsp.q_end, r.subject_id)
            })?;
        }
        Ok(())
    }

    fn add_subject(&mut self, name: &str, db: &SubjectDb) -> Result<()> {
        if self.subjects_added.contains(name) {
            return Ok(());
        }
        let (len, md5) = match &self.subjects {
            SubjectDigests::Fasta(map) => *map.get(name).with_context(|| {
                format!("subject '{name}' is not in the digests of the database file")
            })?,
            SubjectDigests::TwoBit => twobit_digest(db, name)?,
        };
        self.w.add_target_digest(name, Alphabet::Nucleotide, len, md5)
            .with_context(|| format!("BPAF: subject '{name}'"))?;
        self.subjects_added.insert(name.to_string());
        Ok(())
    }

    fn record(&self, r: &AlignResult, ka: Option<&RmStats>) -> Result<Record> {
        let h = &r.hsp;
        let q = blastna_to_iupac_aligned(&h.q_seq);
        let s = blastna_to_iupac_aligned(&h.s_seq);
        let cigar = Cigar::from_aligned(std::str::from_utf8(&q)?, std::str::from_utf8(&s)?)?;
        let mut rec = Record::new(
            r.query_id.as_str(), r.subject_id.as_str(),
            h.q_start as u64 + 1, h.q_end as u64,
            h.s_start as u64 + 1, h.s_end as u64,
            h.strand == Strand::Minus, cigar,
        );
        rec.scoring_system = Some(self.scoring_system.clone());
        rec.score = Some(h.score as f32);
        if let Some(st) = ka {
            rec.evalue = Some(st.evalue(h.score));
            rec.bit_score = Some(st.bit_score(h.score) as f32);
        }
        rec.div_pm = divergence_hundredths(r.stats.cpg_kdiv);
        Ok(rec)
    }

    /// Write the tail and footer.  Every query must have been written.
    pub fn finish(self) -> Result<()> {
        if self.next_query != self.queries.len() {
            bail!("BPAF: {} of {} queries written", self.next_query, self.queries.len());
        }
        let path = self.path;
        let mut sink = self.w.finish().with_context(|| format!("finishing BPAF file '{path}'"))?;
        std::io::Write::flush(&mut sink).with_context(|| format!("writing BPAF file '{path}'"))?;
        Ok(())
    }
}

/// Spec §5.3: hundredths of a percent, rounded; left out when it does not fit.
fn divergence_hundredths(percent: f64) -> Option<u16> {
    let v = (percent * 100.0).round();
    (v.is_finite() && (0.0..=65535.0).contains(&v)).then_some(v as u16)
}

/// Length and MD5 of a 2bit subject: its bases, with N where the 2bit file
/// has an N block.
fn twobit_digest(db: &SubjectDb, name: &str) -> Result<Digest> {
    let seq = db.get_full_sequence_blastna(name)?;
    let mask = db.get_n_mask(name);
    let bases = &seq[1..seq.len() - 1]; // sentinels at both ends
    let mut h = SequenceMd5::new();
    let mut buf = Vec::with_capacity(1 << 16);
    for (i, chunk) in bases.chunks(1 << 16).enumerate() {
        buf.clear();
        let off = i << 16;
        buf.extend(chunk.iter().enumerate().map(|(j, &b)| {
            let code = match mask.get(off + j) { Some(&m) if m != 0 => m, _ => b };
            BLASTNA_TO_IUPAC[(code & 15) as usize]
        }));
        h.update(&buf);
    }
    Ok((h.length(), h.finish()))
}

pub fn basename(p: &str) -> String {
    Path::new(p).file_name().map_or_else(|| p.to_string(), |n| n.to_string_lossy().into_owned())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digests_follow_fasta_reader_rules() {
        let fa = b">a desc\nAC GT\r\nnn\n>b\n>c\nUX-\n";
        let d = digests_from_reader(&fa[..]).unwrap();
        let ids: Vec<&str> = d.iter().map(|(i, _)| i.as_str()).collect();
        assert_eq!(ids, ["a", "b", "c"]);
        assert_eq!(d[0].1, (6, bpaf_format::sequence_md5(b"ACGTNN")));
        assert_eq!(d[1].1 .0, 0);
        // U, X and '-' are kept as written, not as rmblastn searches them
        assert_eq!(d[2].1, (3, bpaf_format::sequence_md5(b"UX-")));
    }

    #[test]
    fn divergence_scale() {
        assert_eq!(divergence_hundredths(32.514), Some(3251));
        assert_eq!(divergence_hundredths(0.0), Some(0));
        assert_eq!(divergence_hundredths(700.0), None);
        assert_eq!(divergence_hundredths(f64::NAN), None);
    }
}
