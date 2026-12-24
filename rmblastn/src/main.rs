//! rmblastn — Rust port of NCBI rmblastn (BLAST 2.17.0)
//!
//! Nucleotide BLAST with custom substitution matrices, a FASTA or UCSC 2bit
//! database, and RepeatMasker-specific output fields.

mod bpaf_out;

use std::collections::HashSet;
use std::io::{BufRead, BufWriter, Write};

use anyhow::{Context, Result};
use clap::Parser;
use rayon::prelude::*;

use rmblast_lib::matrix::ScoreMatrix;
use rmblast_lib::hits::Strand;
use rmblast_lib::ka_stats::{self, KaContext, MatrixCliOverrides, RmStats};
use rmblast_lib::options::{MtMode, SearchParams};
use rmblast_lib::output::{
    outfmt_needs_stats, parse_outfmt, write_tabular, write_pairwise_program_header,
    write_pairwise_results, write_pairwise_footer, AlignResult, OutField,
};
use rmblast_lib::search::{apply_mask_level, sort_hit_list_order_by_oid, subject_oids, build_query_lookup, build_query_lookup_premask, mask_query_for_alignment, search_with_query_lookup, search_with_query_lookup_lazy, search_phase2a, run_phase2b, PrelimHsp};
use rmblast_lib::search::engine::{cull_prelims, resurrect_prelims, PrelimCullParams};
use rmblast_lib::seq::{check_seq_len, FastaReader, FastaRecord, SubjectDb};

// ──────────────────────────────────────────────────────────────────────────────
// Argument-normalization shim for NCBI single-dash compatibility
// ──────────────────────────────────────────────────────────────────────────────
//
// NCBI's C++ Toolkit argument parser accepts long options with a single leading
// dash (e.g. `-word_size 8`, `-gapopen 4`).  clap — the Rust argument parser
// used here — follows POSIX/GNU convention and requires double-dash for long
// options (`--word_size 8`, `--gapopen 4`).
//
// NCBI also spells multi-word option names with underscores (`-word_size`,
// `-mask_level`, `-xdrop_ungap`), while clap's derive macro kebab-cases every
// long name (`--word-size`, `--mask-level`, `--xdrop-ungap`).
//
// `normalize_args()` bridges both gaps by rewriting any token of the form
// `-<letter><rest>` to `--<letter><rest>` and replacing `_` with `-` inside the
// option NAME before clap sees argv.  Short single-character options (`-h`,
// `-v`), the stdin marker (`-`), and the end-of-options sentinel (`--`) are
// left unchanged.  Underscores are rewritten in the name only: for the
// `--flag=value` spelling everything from the first `=` onward is a value and
// passes through verbatim, so paths like `--query=my_reads.fa` survive.  Bare
// value tokens are never touched, since they do not start with `-`.
//
// IMPORTANT LIMITATION: Because normalization happens before clap parses, the
// POSIX convention of bundling single-character flags into one token is NOT
// supported.  `-a -d -r` must be written as three separate arguments; `-adr`
// will be rewritten to `--adr` and rejected as an unknown option.
//
// DEPRECATION NOTICE: Single-dash long options are a compatibility shim for
// users migrating from NCBI rmblastn.  New scripts should use double-dash
// (`--`) prefixes.  The single-dash form may be removed in a future release.
//
/// Rewrite NCBI-style option spellings to clap's before parsing.
///
/// Rules, applied to long-option tokens only:
///   * `-<letter><one-or-more-chars>` → `--<letter><one-or-more-chars>`
///   * `_` → `-` within the option name (the part before any `=`)
///
/// All other tokens (bare `-`, `--`, `-x`, values, and everything after the
/// first `=`) pass through unchanged.
fn normalize_args() -> Vec<std::ffi::OsString> {
    normalize_arg_iter(std::env::args_os())
}

fn normalize_arg_iter<I>(args: I) -> Vec<std::ffi::OsString>
where
    I: IntoIterator<Item = std::ffi::OsString>,
{
    args.into_iter()
        .map(|arg| {
            let s = match arg.to_str() {
                Some(s) => s,
                None => return arg,
            };
            if s == "-" || s == "--" {
                return arg;
            }
            // Split a `--flag=value` / `-flag=value` token: only the name is rewritten.
            let (head, tail) = match s.find('=') {
                Some(i) => (&s[..i], &s[i..]),
                None => (s, ""),
            };
            let name = if let Some(rest) = head.strip_prefix("--") {
                rest
            } else if let Some(rest) = head.strip_prefix('-') {
                // A single-character short option (`-h`) keeps its single dash.
                let mut chars = rest.chars();
                match (chars.next(), chars.next()) {
                    (Some(first), Some(_)) if first.is_ascii_alphabetic() => rest,
                    _ => return arg,
                }
            } else {
                return arg;
            };
            format!("--{}{}", name.replace('_', "-"), tail).into()
        })
        .collect()
}
// ──────────────────────────────────────────────────────────────────────────────

#[derive(Parser, Debug)]
#[command(
    name = "rmblastn",
    version = env!("RMBLAST_VERSION"), // "<version> (<commit>[-dirty])", build.rs
    about = "RepeatMasker BLAST — Rust port of NCBI rmblastn",
    after_help = "\
ARGUMENT SYNTAX NOTES:
  Long options are accepted with either dash count and with underscores or
  hyphens in the name -- all four spellings below are equivalent:
    -word_size 8        (NCBI rmblastn style, compatibility shim)
    -word-size 8
    --word_size 8
    --word-size 8       (preferred)

  In the '--flag=value' spelling only the name is rewritten; the value is
  passed through untouched (so '--query=my_reads.fa' keeps its underscore).

  Single-character flags CANNOT be bundled into one token.
  Write '-a -b -c' as three separate arguments, not '-abc'.
  ('-abc' will be rewritten to '--abc' and rejected as unknown.)

  The single-dash compatibility form may be removed in a future release.
"
)]
struct Args {
    /// Database: a FASTA file (preferred) or a UCSC .2bit file, told apart by
    /// extension (.fa .fasta .fas .fna .fn / .2bit), else by a leading '>'.
    /// .2bit folds IUB codes other than N to N.
    #[arg(long)]
    db: String,

    /// FASTA query file (use '-' for stdin)
    #[arg(long)]
    query: String,

    /// Scoring matrix file (RMBlast FREQS format)
    #[arg(long, default_value = "")]
    matrix: String,

    /// Gap open penalty, 0 to 1000000 (required: NCBI rmblastn's default of 0
    /// is rejected; NCBI also accepts negative values, we don't)
    #[arg(long, allow_hyphen_values = true, value_parser = gap_cost::<0>)]
    gapopen: i32,

    /// Gap extend penalty, 1 to 1000000 (required, as for --gapopen; NCBI
    /// rejects 0 and accepts negative values)
    #[arg(long, allow_hyphen_values = true, value_parser = gap_cost::<1>)]
    gapextend: i32,

    /// Word size for seeding (>= 4; default 11, as in NCBI)
    #[arg(long, default_value_t = 11, allow_hyphen_values = true,
          value_parser = at_least::<usize, 4>)]
    word_size: usize,

    /// X-dropoff for ungapped extension (>= 0)
    #[arg(long, default_value_t = 20, allow_hyphen_values = true,
          value_parser = at_least::<i32, 0>)]
    xdrop_ungap: i32,

    /// X-dropoff for gapped extension (>= 0)
    #[arg(long, default_value_t = 30, allow_hyphen_values = true,
          value_parser = at_least::<i32, 0>)]
    xdrop_gap: i32,

    /// X-dropoff for final gapped extension (>= 0)
    #[arg(long, default_value_t = 100, allow_hyphen_values = true,
          value_parser = at_least::<i32, 0>)]
    xdrop_gap_final: i32,

    /// Cutoff for the preliminary gapped stage. NOT a floor on the reported
    /// score: traceback re-aligns under --xdrop-gap-final and may score lower,
    /// and that lower score is reported (matches NCBI rmblastn). Post-filter if
    /// you need a hard floor.
    #[arg(long, default_value_t = 0, allow_hyphen_values = true,
          value_parser = at_least::<i32, 0>)]
    min_raw_gapped_score: i32,

    /// Use complexity adjusted scoring (bare flag, no value required)
    #[arg(long, action = clap::ArgAction::SetTrue)]
    complexity_adjust: bool,

    /// Filter query with DUST: yes|true to enable, no|false to disable.
    /// NCBI also accepts 'level window linker' (e.g. '20 64 1'); custom DUST
    /// parameters are not supported here and are rejected.
    #[arg(long, default_value = "yes")]
    dust: String,

    /// Number of threads (>= 1)
    #[arg(long, default_value_t = 1, allow_hyphen_values = true,
          value_parser = at_least::<usize, 1>)]
    num_threads: usize,

    /// Threading mode: 0 = split by DB, 1 = split by queries
    #[arg(long, default_value_t = 0, allow_hyphen_values = true,
          value_parser = clap::value_parser!(u8).range(0..=1))]
    mt_mode: u8,

    /// Output format: 0 = pairwise (the default, as in NCBI), or "6 <fields>"
    /// = tabular with these fields: score perc_sub perc_query_gap perc_db_gap
    /// qseqid qstart qend qlen sstrand sseqid sstart send slen kdiv cpg_kdiv
    /// transi transv cpg_sites qseq sseq evalue bitscore pident length nident
    /// mismatch gaps gapopen btop; or "bpaf" = BPAF version 1 (binary), written
    /// to the file given by --out.  Other formats, a bare 6 and other field
    /// names are refused.
    #[arg(long, default_value = "0")]
    outfmt: String,

    /// Output file (default: standard output).  Required for -outfmt bpaf.
    #[arg(long)]
    out: Option<String>,

    /// Masklevel: drop an HSP if >N% of its query span is covered by a better HSP.
    ///
    /// Range 0-101, or -1.  The DEFAULT is -1 (no masklevel filtering), matching
    /// NCBI rmblastn; anything < 0 or >= 100 disables filtering.  RepeatMasker
    /// passes `-mask_level 80` explicitly (NCBIBlastSearchEngine.pm), but
    /// RepeatModeler does not — and its round-1 all-vs-all is a self-comparison
    /// where every query's 100%-coverage self-hit would mask every other HSP.
    #[arg(long, allow_hyphen_values = true, default_value_t = -1,
          value_parser = clap::value_parser!(i32).range(-1..=101))]
    mask_level: i32,

    /// File with subject sequence IDs to include (one per line)
    #[arg(long)]
    gilist: Option<String>,


    /// Debugging: write each multi-chunk query's (1,999,800 bp or longer) merged Phase 2a
    /// prelim HSPs to this file before Phase 2b, queries appended in order.
    /// Columns: sseqid strand qstart qend sstart send score qseed sseed (tab
    /// separated).  Not available with --mt-mode 1.
    #[arg(long)]
    dump_prelims: Option<String>,

    /// FAST MODE (not NCBI-faithful): skip Phase 2b traceback for preliminary
    /// HSPs dominated (mask_level-style) by higher-scoring prelims, then
    /// re-test against the survivors' final alignments and resurrect any no
    /// longer dominated.  Output differs from faithful mode in a small
    /// fraction of heavily-overlapped, mostly low-scoring hits (chr22
    /// benchmark: balanced ~0.2% of annotated bp).  Modes: off (default),
    /// conservative, balanced, aggressive.  Active only for multi-chunk
    /// queries (1,999,800 bp or longer: NCBI splits at 2 x (1 Mbp - 100)) with mask_level < 100.
    #[arg(long, default_value = "off")]
    prelim_cull: String,

    /// Karlin-Altschul lambda override for E-value statistics of a matrix
    /// absent from the baked table (NCBI -matrix_lambda; needs _k and _alpha too)
    #[arg(long, alias = "matrix_lambda", default_value_t = 0.0, allow_hyphen_values = true,
          value_parser = parse_nonnegative)]
    matrix_lambda: f64,

    /// Karlin-Altschul K override (NCBI -matrix_k)
    #[arg(long, alias = "matrix_k", default_value_t = 0.0, allow_hyphen_values = true,
          value_parser = parse_nonnegative)]
    matrix_k: f64,

    /// Karlin-Altschul alpha override (NCBI -matrix_alpha; H = lambda/alpha)
    #[arg(long, alias = "matrix_alpha", default_value_t = 0.0, allow_hyphen_values = true,
          value_parser = parse_nonnegative)]
    matrix_alpha: f64,

    /// Karlin-Altschul beta override for the length adjustment (NCBI -matrix_beta)
    #[arg(long, alias = "matrix_beta", default_value_t = 0.0, allow_hyphen_values = true,
          value_parser = parse_finite)]
    matrix_beta: f64,

    /// Expect-value threshold: drop HSPs with E-value above this.  By
    /// default NO E-value culling happens unless this flag is given (the
    /// statistics then come from the full source hierarchy: baked table,
    /// -matrix_* overrides, # KARLIN comment, or ALP fit).  Under
    /// --ncbi-compat this defaults to 10, matching NCBI.
    #[arg(long, allow_hyphen_values = true, value_parser = parse_evalue)]
    evalue: Option<f64>,

    /// Emulate NCBI rmblastn 2.17.1 E-value behavior exactly: statistics
    /// only from the hardcoded matrix table (warts included: 30p53g's
    /// placeholder values) or -matrix_* overrides, sentinel 1.0/0.0
    /// rendering otherwise, and HSPs with E-value above --evalue (default
    /// 10) silently dropped before masklevel — 2.17.1 has done this for
    /// table matrices since the table was introduced.  Use for parity
    /// benchmarks and legacy pipelines.
    #[arg(long, alias = "ncbi_compat", action = clap::ArgAction::SetTrue)]
    ncbi_compat: bool,

    /// With --complexity-adjust, E-values and bit scores are computed for the
    /// complexity-adjusted score: K is multiplied by
    /// (1 + lambda_gapped/lambda_ungapped)^(-3/2) * exp(lambda_gapped/2),
    /// about 0.4 for the RepeatMasker matrices (E-values about 2.5x lower,
    /// bit scores 1.2-1.4 higher).  This flag turns that off and reports the
    /// statistics of the unadjusted score, as rmblastn <= 3.2.0 did.  It has
    /// no effect without --complexity-adjust; --ncbi-compat implies it.
    #[arg(long, alias = "no_complexity_adjust_stats", action = clap::ArgAction::SetTrue)]
    no_complexity_adjust_stats: bool,
}

/// An integer option with a lower bound, e.g. `--word-size` (>= 4).
fn at_least<T: TryFrom<i64>, const MIN: i64>(s: &str) -> Result<T, String> {
    let v: i64 = s.parse().map_err(|_| format!("'{s}' is not an integer"))?;
    if v < MIN {
        return Err(format!("must be at least {MIN}"));
    }
    T::try_from(v).map_err(|_| format!("'{s}' is too large"))
}

/// Gap costs are capped so the DP stays far from overflow: scores run down to
/// MININT (INT4_MIN/2, as in NCBI) minus a gap cost, and gap costs near 2^30
/// made 3.0.12 loop forever.  Real gap costs are tens.
const MAX_GAP_COST: i64 = 1_000_000;

fn gap_cost<const MIN: i64>(s: &str) -> Result<i32, String> {
    let v: i32 = at_least::<i32, MIN>(s)?;
    if v as i64 > MAX_GAP_COST {
        return Err(format!("must be at most {MAX_GAP_COST}"));
    }
    Ok(v)
}

fn parse_finite(s: &str) -> Result<f64, String> {
    match s.parse::<f64>() {
        Ok(v) if v.is_finite() => Ok(v),
        _ => Err(format!("'{s}' is not a finite number")),
    }
}

/// 0 means "not given" for the -matrix_* overrides; negative is an error.
fn parse_nonnegative(s: &str) -> Result<f64, String> {
    let v = parse_finite(s)?;
    if v < 0.0 {
        return Err(format!("'{s}' must not be negative"));
    }
    Ok(v)
}

fn parse_evalue(s: &str) -> Result<f64, String> {
    let v = parse_finite(s)?;
    if v <= 0.0 {
        // NCBI: "expect value or cutoff score must be greater than zero"
        return Err(format!("'{s}': the expect value must be greater than zero"));
    }
    Ok(v)
}

/// `--dust`: yes/no (NCBI's spelling) or true/false (this port's).  NCBI's
/// 'level window linker' form is rejected rather than silently run with the
/// default parameters, which is what earlier versions did.
fn parse_dust(s: &str) -> Result<bool> {
    match s {
        "yes" | "true" => Ok(true),
        "no" | "false" => Ok(false),
        _ if s.split_whitespace().count() == 3 => anyhow::bail!(
            "--dust '{s}': custom DUST parameters (level window linker) are not supported; \
             use yes or no"),
        _ => anyhow::bail!("--dust '{s}': expected yes, no, true or false"),
    }
}

/// Resolve a `--db` argument to an existing file path.
///
/// Accepted forms (tried in order):
///   1. Exact path — used as-is if it exists.
///   2. With each of these extensions appended in order: `.2bit`, `.fa`,
///      `.fasta`, `.fas`, `.fna`.
///
/// The caller should pass the result to `SubjectDb::open`, which detects
/// the format automatically from the extension.
fn resolve_db(arg: &str) -> Result<String> {
    let p = std::path::Path::new(arg);
    if p.exists() {
        return Ok(arg.to_owned());
    }
    for ext in &[".2bit", ".fa", ".fasta", ".fas", ".fna"] {
        let candidate = format!("{}{}", arg, ext);
        if std::path::Path::new(&candidate).exists() {
            return Ok(candidate);
        }
    }
    anyhow::bail!(
        "database not found: '{}' does not exist; also tried suffixes \
         .2bit, .fa, .fasta, .fas, .fna",
        arg
    )
}

/// Output format selected by --outfmt.
enum OutputFormat {
    /// NCBI-style pairwise alignment output (outfmt 0, the default).
    Pairwise,
    /// Tab-separated tabular output (outfmt 6) with the given field list.
    Tabular(Vec<OutField>),
    /// BPAF version 1, written to --out.
    Bpaf,
}

fn parse_output_format(s: &str) -> Result<OutputFormat> {
    let trimmed = s.trim();
    if trimmed == "0" {
        return Ok(OutputFormat::Pairwise);
    }
    if trimmed == "bpaf" {
        return Ok(OutputFormat::Bpaf);
    }
    if trimmed.split_whitespace().next() == Some("0") {
        anyhow::bail!("--outfmt '{}': format 0 (pairwise) takes no fields", s);
    }
    parse_outfmt(trimmed)
        .map(OutputFormat::Tabular)
        .map_err(|e| anyhow::anyhow!("--outfmt '{}': {}", s, e))
}

// ──────────────────────────────────────────────────────────────────────────────
// Matrix file lookup
// ──────────────────────────────────────────────────────────────────────────────

/// The environment rmblastn consults when resolving `-matrix`. Captured up front
/// so the lookup itself is a pure function of (name, environment).
#[derive(Default)]
struct MatrixEnv {
    data_path: String,
    data_dir: String,
    blastmat: String,
}

impl MatrixEnv {
    fn from_env() -> Self {
        let get = |k: &str| std::env::var(k).unwrap_or_default();
        MatrixEnv {
            data_path: get("NCBI_DATA_PATH"),
            data_dir: get("NCBI_DATA_DIR"),
            blastmat: get("BLASTMAT"),
        }
    }
}

/// `s_FileExistsInDir` (rmblastn_app.cpp:53): an empty directory never matches.
fn file_exists_in_dir(dir: &str, name: &str) -> bool {
    !dir.is_empty()
        && std::path::Path::new(&format!("{}/{}", dir.trim_end_matches('/'), name)).is_file()
}

/// Port of `s_ValidateCustomMatrixFile` (rmblastn_app.cpp:69), the pre-flight
/// check rmblastn runs before it ever calls `BlastFindMatrixPath`. It only tries
/// the name in its original case, which makes the upper-cased branches of the
/// real lookup unreachable unless the name was already upper-cased, and it
/// treats `NCBI_DATA_PATH` as a single directory rather than a `:` list.
fn matrix_gate_passes(name: &str, env: &MatrixEnv) -> bool {
    let blastmat_nt = format!("{}/nt", env.blastmat.trim_end_matches('/'));
    file_exists_in_dir(&env.data_path, name)
        || file_exists_in_dir(&env.data_dir, name)
        || file_exists_in_dir(&env.blastmat, name)
        || (!env.blastmat.is_empty() && file_exists_in_dir(&blastmat_nt, name))
        || file_exists_in_dir("data", name)
}

/// Port of `g_FindDataFile` (util_misc.cpp:139): search `NCBI_DATA_PATH`
/// (colon-separated). An absolute name is checked as-is.
///
/// `g_FindDataFile` also consults the `NCBI/Data` registry parameter, but that
/// one reads `NCBI_DATA`, not `NCBI_DATA_DIR` — and the pre-flight gate reads
/// `NCBI_DATA_DIR` and not `NCBI_DATA`, so neither variable can resolve a matrix
/// on its own: `NCBI_DATA` fails the gate, `NCBI_DATA_DIR` passes it and then
/// fails the load. `NCBI_DATA` is omitted here so we fail alongside NCBI rather
/// than succeeding where it errors out. Verified against rmblast-2.17.1.
fn find_data_file(name: &str, env: &MatrixEnv) -> Option<String> {
    let mut dirs: Vec<&str> = Vec::new();
    if std::path::Path::new(name).is_absolute() {
        dirs.push("");
    } else {
        dirs.extend(env.data_path.split(':').filter(|s| !s.is_empty()));
    }
    dirs.into_iter()
        .map(|dir| {
            if dir.is_empty() {
                name.to_string()
            } else {
                format!("{}/{}", dir.trim_end_matches('/'), name)
            }
        })
        .find(|cand| std::path::Path::new(cand).is_file())
}

/// Port of `BlastFindMatrixPath` (blast_setup_cxx.cpp:1308) for the nucleotide
/// case. Each directory is tried with the upper-cased name first, then with the
/// name exactly as given — the `-RMH-` case-preserving additions RMBlast makes
/// for custom matrices such as `comparison.matrix`. The `nt` subdirectory of
/// `BLASTMAT` is part of that search, so `BLASTMAT=<...>/Matrices/ncbi` resolves
/// `-matrix comparison.matrix` to `<...>/Matrices/ncbi/nt/comparison.matrix`.
fn blast_find_matrix_path(name: &str, env: &MatrixEnv) -> Option<String> {
    let upper = name.to_uppercase();

    for n in [upper.as_str(), name] {
        if let Some(p) = find_data_file(n, env) {
            return Some(p);
        }
    }

    if std::path::Path::new(&env.blastmat).is_dir() {
        let base = env.blastmat.trim_end_matches('/');
        for cand in [
            format!("{}/{}", base, upper),
            format!("{}/{}", base, name),
            format!("{}/nt/{}", base, upper),
            format!("{}/nt/{}", base, name),
        ] {
            if std::path::Path::new(&cand).is_file() {
                return Some(cand);
            }
        }
    }

    [format!("data/{}", upper), format!("data/{}", name)]
        .into_iter()
        .find(|cand| std::path::Path::new(cand).is_file())
}

/// Resolve `--matrix` the way rmblastn does: the pre-flight gate first, then the
/// real lookup. When the gate passes but the lookup comes up empty, NCBI reports
/// "Could not open matrix for reading" and exits, so we fail there too.
///
/// One deliberate superset: neither the gate nor the lookup resolves a bare
/// path, so stock rmblastn rejects `-matrix /abs/path/comparison.matrix`. We
/// accept it as a last resort, after every directory NCBI consults, which keeps
/// this port's harness scripts working without ever changing *which* file gets
/// loaded in a case NCBI can resolve.
fn find_matrix_path(name: &str, env: &MatrixEnv) -> Option<String> {
    if matrix_gate_passes(name, env) {
        return blast_find_matrix_path(name, env);
    }
    if std::path::Path::new(name).is_file() {
        return Some(name.to_string());
    }
    None
}

fn main() -> Result<()> {
    let args = Args::parse_from(normalize_args());

    if args.matrix.is_empty() {
        anyhow::bail!("--matrix is required");
    }
    if let Some(path) = &args.dump_prelims {
        if args.mt_mode == 1 {
            anyhow::bail!("--dump-prelims is not available with --mt-mode 1");
        }
        // Created (emptied) once here; each multi-chunk query appends to it.
        std::fs::File::create(path)
            .with_context(|| format!("creating --dump-prelims file '{path}'"))?;
    }

    let matrix_path = match find_matrix_path(&args.matrix, &MatrixEnv::from_env()) {
        Some(p) => p,
        None => anyhow::bail!(
            "Cannot find substitution matrix file '{}'.\nSearched (in order):\n               NCBI_DATA_PATH : {}\n  NCBI_DATA_DIR  : {}\n  BLASTMAT       : {}\n               ./data/          (subdirectory of current working directory)",
            args.matrix,
            std::env::var("NCBI_DATA_PATH").unwrap_or_else(|_| "(not set)".into()),
            std::env::var("NCBI_DATA_DIR").unwrap_or_else(|_| "(not set)".into()),
            std::env::var("BLASTMAT").unwrap_or_else(|_| "(not set)".into()),
        ),
    };
    let matrix = ScoreMatrix::from_file(&matrix_path)
        .with_context(|| format!("loading matrix '{}'", matrix_path))?;


    let dust = parse_dust(&args.dust)?;

    let params = SearchParams {
        gap_open: args.gapopen,
        gap_extend: args.gapextend,
        matrix_name: args.matrix.clone(),
        word_size: args.word_size,
        xdrop_ungap: args.xdrop_ungap,
        xdrop_gap: args.xdrop_gap,
        xdrop_gap_final: args.xdrop_gap_final,
        min_raw_gapped_score: args.min_raw_gapped_score,
        // Resolved per-search in search_db_parallel (KA cutoff when ALP params exist).
        ungapped_cutoff: None,
        complexity_adjust: args.complexity_adjust,
        dust,
        // NCBI accepts -1 (its default, meaning "off") through 101.  apply_mask_level
        // treats >= 100 as a no-op, so fold every disabling spelling onto 101.
        mask_level: if args.mask_level < 0 { 101 } else { args.mask_level as u32 },
        num_threads: args.num_threads,
        mt_mode: if args.mt_mode == 1 { MtMode::SplitByQueries } else { MtMode::SplitByDb }, // 0 or 1 (checked)
    };

    let output_format = parse_output_format(&args.outfmt)?;
    if matches!(output_format, OutputFormat::Bpaf) {
        if args.out.is_none() {
            anyhow::bail!("-outfmt bpaf writes a binary file: give its name with -out FILE");
        }
        if args.query == "-" {
            anyhow::bail!("-outfmt bpaf needs the query as a file, not standard input: \
                           each query's length and MD5 are read from it");
        }
    }

    rayon::ThreadPoolBuilder::new()
        .num_threads(params.num_threads)
        .build_global()
        .ok();

    let db_path = resolve_db(&args.db)?;
    let db = SubjectDb::open(&db_path)
        .with_context(|| format!("opening database '{}'", db_path))?;

    let gilist = load_gilist(args.gilist.as_deref())?;
    // The subjects to search, and the database statistics for the pairwise
    // header/footer, in one pass (3.0.12 summed the letters with a
    // Vec::contains per sequence: 28 s of startup at 100k sequences).
    let mut subject_names: Vec<String> = Vec::new();
    let mut total_db_letters: u64 = 0;
    for s in db.sequences() {
        if gilist.as_ref().is_none_or(|gl| gl.contains(s.name.as_str())) {
            total_db_letters += s.dna_size as u64;
            subject_names.push(s.name.clone());
        }
    }

    // An empty database is an error (NCBI's makeblastdb refuses to build
    // one); 3.0.12 exited 0 without a word.  A gilist that selects nothing is
    // a valid search with no hits, but say so.
    if db.sequences().is_empty() {
        anyhow::bail!("database '{}' contains no sequences", db_path);
    }
    if subject_names.is_empty() {
        eprintln!("Warning: [rmblastn] the gilist '{}' matches no sequence in the database; \
                   nothing to search", args.gilist.as_deref().unwrap_or(""));
    }
    let n_db_seqs = subject_names.len();
    let subject_oid = subject_oids(&subject_names);

    // Average DB sequence length (NCBI BlastSeqSrcGetAvgSeqLen: integer-truncated
    // total residues / number of sequences).  Feeds the Karlin-Altschul ungapped
    // cutoff for matrices with ALP params (see search::ka_cutoff).
    let avg_subj_length: u64 = if n_db_seqs > 0 {
        total_db_letters / n_db_seqs as u64
    } else {
        0
    };

    // Karlin-Altschul statistics context.
    //
    // Default mode: nothing is culled unless --evalue is given; the printed
    // evalue/bitscore columns (when requested) come from the full source
    // hierarchy.  Statistics are only resolved at all when they will be
    // consumed (columns requested or --evalue given) — the lazy-stats rule
    // that keeps the ALP fit free otherwise.
    //
    // --ncbi-compat: emulate 2.17.1 — native sources only, and the reap is
    // always on with NCBI's default threshold of 10.
    //
    // Resolution must happen here — single-threaded, before any searches —
    // because the ALP fitter uses process-global RNG state.
    let stats_requested = match &output_format {
        OutputFormat::Tabular(fields) => outfmt_needs_stats(fields),
        OutputFormat::Pairwise => false,
        // BPAF records carry the E-value and bit score when statistics exist.
        OutputFormat::Bpaf => true,
    };
    let stats_mode = if args.ncbi_compat { ka_stats::StatsMode::NcbiCompat } else { ka_stats::StatsMode::Default };
    let reap_threshold: Option<f64> = if args.ncbi_compat {
        Some(args.evalue.unwrap_or(10.0))
    } else {
        args.evalue
    };
    let user_cli = MatrixCliOverrides {
        matrix_lambda: args.matrix_lambda,
        matrix_k: args.matrix_k,
        matrix_alpha: args.matrix_alpha,
        matrix_beta: args.matrix_beta,
    };
    let ka_ctx: KaContext = ka_stats::resolve(
        &matrix, &args.matrix, args.gapopen, args.gapextend, &user_cli,
        stats_requested || reap_threshold.is_some(),
        stats_mode,
    );
    // Complexity-adjusted scores get a corrected K (rmblastn-rs extension, so
    // never under --ncbi-compat).
    let ca_stats = args.complexity_adjust && !args.ncbi_compat && !args.no_complexity_adjust_stats;
    let ka_ctx = if ca_stats { ka_ctx.with_complexity_adjust_correction(&matrix) } else { ka_ctx };
    let reap_on = reap_threshold.is_some() && ka_ctx.reap_available();
    if stats_requested || reap_threshold.is_some() {
        eprintln!(
            "# rmblastn: E-value statistics{}: {}",
            if args.ncbi_compat { " (--ncbi-compat 2.17.1 emulation)" } else { "" },
            ka_ctx.source.describe()
        );
        if ka_ctx.source == ka_stats::KaSource::BakedTable {
            eprintln!(
                "#   Karlin-Altschul parameters for '{}' at gap costs {}/{} taken from the \
                 built-in table by matrix file name; the matrix contents are not checked",
                ka_stats::matrix_basename(&args.matrix), args.gapopen, args.gapextend
            );
        }
        if ka_ctx.kbp_gap.is_valid() {
            eprintln!(
                "#   lambda={:.10} K={:.10} H={:.10}",
                ka_ctx.kbp_gap.lambda, ka_ctx.kbp_gap.k, ka_ctx.kbp_gap.h
            );
            if let Some(f) = ka_ctx.ca_k_factor {
                eprintln!(
                    "#   complexity-adjusted scores: K x {:.6} = {:.10} \
                     (ungapped lambda {:.10}; --no-complexity-adjust-stats to disable)",
                    f, ka_ctx.kbp_gap.k * f, matrix.lambda
                );
            } else if args.complexity_adjust {
                eprintln!("#   complexity-adjusted scores: statistics are those of the unadjusted score");
            }
        }
        match (reap_on, reap_threshold) {
            (true, Some(t)) => eprintln!("#   -evalue cutoff ACTIVE: threshold {}", t),
            (false, Some(t)) => eprintln!(
                "#   -evalue cutoff requested (threshold {}) but no statistics available — nothing culled",
                t
            ),
            (_, None) => eprintln!("#   -evalue cutoff: off (no --evalue given)"),
        }
    }
    // Reporting stats are built per query below; this closure builds the
    // reap context (None = nothing culled).
    let reap_for_query = |query_len: i32| -> Option<(RmStats, f64)> {
        let t = reap_threshold?;
        ka_ctx
            .reap_stats_for_query(query_len, total_db_letters as i64, n_db_seqs as i32)
            .map(|s| (s, t))
    };

    // Get the 2bit file modification time for the "Posted date" footer line.
    let db_mtime_unix: Option<u64> = std::fs::metadata(&db_path)
        .ok()
        .and_then(|m| m.modified().ok())
        .and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok())
        .map(|d| d.as_secs());

    // Fast-mode prelim cull presets (measured on chr22 x longlib; see
    // PrelimCullParams docs).  Requires an active mask_level.
    let prelim_cull: Option<PrelimCullParams> = match args.prelim_cull.as_str() {
        "off" => None,
        "conservative" => Some(PrelimCullParams {
            cull_margin_pct: 110, cull_coverage: 95,
            resurrect_margin_pct: 90, resurrect_slack: 100,
        }),
        "balanced" => Some(PrelimCullParams {
            cull_margin_pct: 110, cull_coverage: 95,
            resurrect_margin_pct: 100, resurrect_slack: 50,
        }),
        "aggressive" => Some(PrelimCullParams {
            cull_margin_pct: 100, cull_coverage: 95,
            resurrect_margin_pct: 100, resurrect_slack: 0,
        }),
        other => anyhow::bail!(
            "--prelim-cull: unknown mode '{}' (off|conservative|balanced|aggressive)", other
        ),
    };
    let prelim_cull = if prelim_cull.is_some() && params.mask_level >= 100 {
        eprintln!("Note: --prelim-cull requires mask_level < 100; running faithful pipeline.");
        None
    } else {
        prelim_cull
    };

    let query_reader: Box<dyn std::io::Read + Send> = if args.query == "-" {
        Box::new(std::io::stdin())
    } else {
        Box::new(
            std::fs::File::open(&args.query)
                .with_context(|| format!("opening query '{}'", args.query))?,
        )
    };
    let query_reader = FastaReader::new(std::io::BufReader::new(query_reader));

    // Text output goes to --out or standard output.  BPAF goes to its own
    // writer and leaves `out` unused.
    let mut bpaf = match output_format {
        OutputFormat::Bpaf => {
            let path = args.out.as_deref().expect("checked with the output format");
            let parameters = format!(
                "matrix={} gapopen={} gapextend={} word_size={} xdrop_ungap={} xdrop_gap={} \
                 xdrop_gap_final={} min_raw_gapped_score={} complexity_adjust={} dust={} \
                 mask_level={} evalue={} ncbi_compat={}",
                bpaf_out::basename(&args.matrix), args.gapopen, args.gapextend, args.word_size,
                args.xdrop_ungap, args.xdrop_gap, args.xdrop_gap_final,
                args.min_raw_gapped_score, args.complexity_adjust, params.dust, args.mask_level,
                args.evalue.map_or("none".to_string(), |e| e.to_string()), args.ncbi_compat);
            Some(bpaf_out::BpafOut::create(path, &args.query, &db_path, &args.matrix, &parameters)?)
        }
        _ => None,
    };
    let sink: Box<dyn Write> = match (&args.out, &bpaf) {
        (Some(path), None) => Box::new(std::fs::File::create(path)
            .with_context(|| format!("creating output file '{path}'"))?),
        _ => Box::new(std::io::stdout().lock()),
    };
    let mut out = BufWriter::new(sink);

    // Print the pairwise program/db header once (before any query output).
    if matches!(output_format, OutputFormat::Pairwise) {
        write_pairwise_program_header(&mut out, &args.db, n_db_seqs, total_db_letters)
            .context("writing pairwise header")?;
    }

    let mut n_queries = 0usize;
    match params.mt_mode {
        MtMode::SplitByDb => {
            for qrec in query_reader {
                let qrec = qrec.context("reading query FASTA")?;
                n_queries += 1;
                // From the second query on, every subject is searched again:
                // cache its arrays (if the database is small enough).
                if n_queries == 2 { db.enable_cache(); }
                check_seq_len(&qrec.id, qrec.len()).map_err(anyhow::Error::msg)?;
                let full_q_len = qrec.len() as u32;
                let mut results = search_db_parallel(
                    &qrec.seq, &qrec.id, &subject_names, &db, &params, &matrix,
                    avg_subj_length, args.dump_prelims.as_deref(), prelim_cull,
                    reap_for_query(full_q_len as i32),
                );
                sort_hit_list_order_by_oid(&mut results, &subject_oid);
                match &output_format {
                    OutputFormat::Pairwise => {
                        let mask = pairwise_query_mask(&qrec.seq, &params);
                        write_pairwise_results(&mut out, &results, &qrec.defline, full_q_len,
                            &|id| db.defline(id), &mask)
                            .context("writing pairwise results")?;
                    }
                    OutputFormat::Tabular(fields) => {
                        let qstats = stats_requested.then(|| {
                            ka_ctx.for_query(full_q_len as i32, total_db_letters as i64, n_db_seqs as i32)
                        });
                        write_all(&mut out, &results, fields, qstats.as_ref())?;
                    }
                    OutputFormat::Bpaf => {
                        let qstats = ka_ctx.kbp_gap.is_valid().then(|| {
                            ka_ctx.for_query(full_q_len as i32, total_db_letters as i64, n_db_seqs as i32)
                        });
                        bpaf.as_mut().expect("BPAF writer").write_query(
                            &qrec.id, qrec.len(), &results, &db, qstats.as_ref())?;
                    }
                }
            }
        }
        MtMode::SplitByQueries => {
            // Each query is one job on the rayon pool (each search is itself
            // parallel over subjects).  This thread writes a query's results
            // as soon as all earlier queries' are written, so output order is
            // unchanged.  A dispatcher thread hands the queries out in input
            // order and does not hand out one more than `window` ahead of the
            // next one to write.  It also reads each query from the file just
            // before handing it out, and the job sends the query back with its
            // results, so memory holds about `window` queries and their
            // results (3.0.12 read the whole query file first).  As in mode 0,
            // a malformed record is reported after the queries before it.
            // results instead of every query's.
            //
            // The holding back happens on the dispatcher, outside the pool,
            // and a query job never waits on anything.  A pool worker that
            // waits inside a job can be handed another job while it sits in a
            // join (work stealing), so a job that waited for the writer could
            // end up stacked on top of the unfinished search the writer needs
            // next -- a deadlock (3.0.10 did that).
            use std::collections::BTreeMap;
            use std::sync::atomic::{AtomicBool, Ordering};
            use std::sync::{mpsc, Arc, Condvar, Mutex};

            let workers = rayon::current_num_threads();
            let window = 4 * workers.max(4);
            // queries written so far, and the dispatcher's wake-up
            let written = (Mutex::new(0usize), Condvar::new());
            let stop = AtomicBool::new(false);
            // A job sends Err if its search panicked.  Rayon would hold that
            // panic until the scope ends, and the writer would wait forever
            // for the missing query, so the job catches it and the writer
            // turns it into an error exit.
            type Job = (usize, Arc<FastaRecord>, std::thread::Result<Vec<AlignResult>>);
            let (tx, rx) = mpsc::channel::<Job>();
            // Queries are searched in parallel against the same subjects.
            db.enable_cache();
            #[cfg(feature = "diagnostics")]
            let panic_at = test_panic_at_query();
            let (subjects, oids, db, params, matrix, reap) =
                (&subject_names, &subject_oid, &db, &params, &matrix, &reap_for_query);
            let (written, stop) = (&written, &stop);
            let mut query_reader = query_reader;
            let query_reader = &mut query_reader;
            n_queries = std::thread::scope(|ts| -> Result<usize> {
                // Returns the number of queries read, or the read error.
                let dispatcher = ts.spawn(move || -> Result<usize> {
                    // in_place_scope: this loop runs here, outside the pool
                    rayon::in_place_scope(|s| -> Result<usize> {
                        let mut i = 0usize;
                        loop {
                            {
                                let (lock, cvar) = written;
                                let mut w = lock.lock().unwrap_or_else(|e| e.into_inner());
                                while i >= *w + window && !stop.load(Ordering::Relaxed) {
                                    w = cvar.wait(w).unwrap_or_else(|e| e.into_inner());
                                }
                            }
                            if stop.load(Ordering::Relaxed) {
                                break;
                            }
                            let q = match query_reader.next() {
                                None => break,
                                Some(q) => q.context("reading query FASTA")?,
                            };
                            check_seq_len(&q.id, q.len()).map_err(anyhow::Error::msg)?;
                            let q = Arc::new(q);
                            let tx = tx.clone();
                            s.spawn(move |_| {
                                if stop.load(Ordering::Relaxed) {
                                    return;
                                }
                                let qr = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                                    #[cfg(feature = "diagnostics")]
                                    if panic_at == Some(i) {
                                        panic!("RMBLAST_TEST_PANIC_AT_QUERY={i}");
                                    }
                                    let mut qr = search_db_parallel(
                                        &q.seq, &q.id, subjects, db, params, matrix,
                                        avg_subj_length, None, prelim_cull,
                                        reap(q.len() as i32),
                                    );
                                    sort_hit_list_order_by_oid(&mut qr, oids);
                                    qr
                                }));
                                let _ = tx.send((i, q, qr));
                            });
                            i += 1;
                        }
                        drop(tx);
                        Ok(i)
                    })
                });
                // However this thread leaves -- a write error, a failed
                // search, or a panic in here -- tell the dispatcher to stop, or
                // the scope would wait on it forever.  The lock orders the
                // store before the dispatcher's next check.
                struct StopOnExit<'a>(&'a AtomicBool, &'a (Mutex<usize>, Condvar));
                impl Drop for StopOnExit<'_> {
                    fn drop(&mut self) {
                        let _w = self.1 .0.lock().unwrap_or_else(|e| e.into_inner());
                        self.0.store(true, Ordering::Relaxed);
                        self.1 .1.notify_all();
                    }
                }
                let _stop_on_exit = StopOnExit(stop, written);
                let mut pending: BTreeMap<usize, (Arc<FastaRecord>, Vec<AlignResult>)> = BTreeMap::new();
                let mut k = 0usize;
                let mut write_ready = |pending: &mut BTreeMap<usize, (Arc<FastaRecord>, Vec<AlignResult>)>| -> Result<()> {
                    while let Some((q, results)) = pending.remove(&k) {
                        match &output_format {
                            OutputFormat::Pairwise => {
                                let qlen = q.len() as u32;
                                let mask = pairwise_query_mask(&q.seq, params);
                                write_pairwise_results(&mut out, &results, &q.defline, qlen,
                                    &|id| db.defline(id), &mask)
                                    .context("writing pairwise results")?;
                            }
                            OutputFormat::Tabular(fields) => {
                                let qstats = stats_requested.then(|| {
                                    ka_ctx.for_query(q.len() as i32, total_db_letters as i64, n_db_seqs as i32)
                                });
                                write_all(&mut out, &results, fields, qstats.as_ref())?;
                            }
                            OutputFormat::Bpaf => {
                                let qstats = ka_ctx.kbp_gap.is_valid().then(|| {
                                    ka_ctx.for_query(q.len() as i32, total_db_letters as i64, n_db_seqs as i32)
                                });
                                bpaf.as_mut().expect("BPAF writer").write_query(
                                    &q.id, q.len(), &results, db, qstats.as_ref())?;
                            }
                        }
                        k += 1;
                        *written.0.lock().unwrap_or_else(|e| e.into_inner()) = k;
                        written.1.notify_all();
                    }
                    Ok(())
                };
                for (i, q, results) in rx.iter() {
                    match results {
                        Ok(results) => {
                            pending.insert(i, (q, results));
                        }
                        Err(payload) => {
                            let msg = payload.downcast_ref::<&str>().map(|s| s.to_string())
                                .or_else(|| payload.downcast_ref::<String>().cloned())
                                .unwrap_or_else(|| "unknown panic".to_string());
                            anyhow::bail!("search of query '{}' failed: {}", q.id, msg);
                        }
                    }
                    // on a write error, _stop_on_exit winds the dispatcher down
                    write_ready(&mut pending)?;
                }
                // The channel closes once the dispatcher stops and every job
                // it started has sent, so all queries it read are written.
                dispatcher.join().unwrap_or_else(|p| std::panic::resume_unwind(p))
            })?;
        }
    }

    // NCBI prints the same warning (and exits 0) for a query file with no records.
    if n_queries == 0 {
        eprintln!("Warning: [rmblastn] Query is Empty!");
    }

    // Print the pairwise footer once (after all queries).
    if matches!(output_format, OutputFormat::Pairwise) {
        write_pairwise_footer(
            &mut out,
            &args.db,
            n_db_seqs,
            total_db_letters,
            db_mtime_unix,
            args.gapopen,
            args.gapextend,
        ).context("writing pairwise footer")?;
    }

    out.flush()?;
    if let Some(b) = bpaf {
        b.finish()?;
    }

    diagnostics_report();

    Ok(())
}

/// Print the stage counters when RMBLAST_DP_STATS or RMBLAST_DEBUG_COUNTERS is
/// set. Without the `diagnostics` feature there are no counters, and this
/// prints a note instead so the variables are not silently ignored.
/// The query's DUST intervals (0-based, inclusive), which pairwise output
/// prints in lower case as NCBI does; empty with dust off.
fn pairwise_query_mask(query: &[u8], params: &SearchParams) -> Vec<(u32, u32)> {
    if !params.dust {
        return Vec::new();
    }
    let mut q = query.to_vec();
    rmblast_lib::filter::dust::dust_mask(&mut q, rmblast_lib::filter::dust::DUST_WINDOW,
        rmblast_lib::filter::dust::DUST_LEVEL, rmblast_lib::filter::dust::DUST_LINKER, 14)
        .into_iter().map(|(s, e)| (s as u32, e as u32)).collect()
}

/// Test hook: `RMBLAST_TEST_PANIC_AT_QUERY=<n>` makes the search of the n-th
/// query (0-based) panic in `--mt-mode 1`, to test that a failed job ends the
/// run instead of hanging it.  Only in a `diagnostics` build.
#[cfg(feature = "diagnostics")]
fn test_panic_at_query() -> Option<usize> {
    std::env::var("RMBLAST_TEST_PANIC_AT_QUERY").ok().and_then(|v| v.parse().ok())
}

#[cfg(feature = "diagnostics")]
fn diagnostics_report() {
    use std::sync::atomic::Ordering;
    if std::env::var_os("RMBLAST_DEBUG_COUNTERS").is_some() {
        eprintln!(
            "REVERSE_BAND_AT_END={} IMPROVE_SEED_NEGATIVE_OFFSET={} TB_SEED_ON_SENTINEL={} TB_SEED_ON_SENTINEL_NONEMPTY={}",
            rmblast_lib::search::gapped::REVERSE_BAND_AT_END.load(Ordering::Relaxed),
            rmblast_lib::search::engine::IMPROVE_SEED_NEGATIVE_OFFSET.load(Ordering::Relaxed),
            rmblast_lib::search::engine::TB_SEED_ON_SENTINEL.load(Ordering::Relaxed),
            rmblast_lib::search::engine::TB_SEED_ON_SENTINEL_NONEMPTY.load(Ordering::Relaxed),
        );
    }
    if std::env::var_os("RMBLAST_DP_STATS").is_some() {
        use rmblast_lib::search::gapped::{SCORE_ONLY_CELLS, TOTAL_DP_CELLS};
        use rmblast_lib::search::engine::{
            COUNT_FINAL_GAPPED, COUNT_PRELIM_GAPPED, COUNT_SEEDS, COUNT_UNGAPPED_HITS,
        };
        let so_cells = SCORE_ONLY_CELLS.load(Ordering::Relaxed);
        let total_cells = TOTAL_DP_CELLS.load(Ordering::Relaxed);
        eprintln!(
            "DP_STATS stages: seeds={} ungapped={} prelim_gapped={} final_gapped={} so_cells={} tb_cells={}",
            COUNT_SEEDS.load(Ordering::Relaxed),
            COUNT_UNGAPPED_HITS.load(Ordering::Relaxed),
            COUNT_PRELIM_GAPPED.load(Ordering::Relaxed),
            COUNT_FINAL_GAPPED.load(Ordering::Relaxed),
            so_cells,
            total_cells - so_cells,
        );
    }
}

#[cfg(not(feature = "diagnostics"))]
fn diagnostics_report() {
    if std::env::var_os("RMBLAST_DP_STATS").is_some()
        || std::env::var_os("RMBLAST_DEBUG_COUNTERS").is_some()
    {
        eprintln!("note: this rmblastn was built without the diagnostics feature. \
                   Rebuild with `cargo build --release --features diagnostics` for stage counters.");
    }
}

/// Cross-chunk HSP merge, mirroring NCBI BlastHSPStreamMerge → Blast_HSPListsMerge
/// → s_BlastMergeTwoHSPs (blast_hits.c), called once per chunk in chunk order.
///
/// The loop order matters: each `accumulated` candidate, best score first, tries every
/// remaining `new` candidate, best score first.  One candidate can absorb several new
/// HSPs, and its box and score grow as it does, so later tests see the updated values.
/// Both lists are in ScoreCompareHSPs order in NCBI when this runs.
///
/// Only the plus strand merges.  NCBI's split point for a minus-strand context is
/// `L - chunk_end` (x_ComputeContextOffsets_NonTranslatedQueries), so its test for an
/// earlier chunk's HSP, `query.offset < split + overlap`, reduces to
/// `q_end > chunk_end - overlap`.  An earlier chunk ends at `chunk_start + overlap`, so
/// that can't hold, and NCBI never merges minus-strand HSPs across chunks.
fn merge_chunk_prelims(
    accumulated: &mut Vec<PrelimHsp>,
    new_prelims: Vec<PrelimHsp>,
    split_point: u32,
) {
    const OVERLAP: u32 = 100;
    const OVERLAP_DIAG_CLOSE: i64 = 10;

    // ScoreCompareHSPs, for plus-strand HSPs.
    fn score_order(a: &PrelimHsp, b: &PrelimHsp) -> std::cmp::Ordering {
        b.score.cmp(&a.score)
            .then_with(|| a.s_start.cmp(&b.s_start))
            .then_with(|| b.s_end.cmp(&a.s_end))
            .then_with(|| a.q_start.cmp(&b.q_start))
            .then_with(|| b.q_end.cmp(&a.q_end))
    }

    let mut absorbed = vec![false; new_prelims.len()];
    let mut acc_candidates: Vec<usize> = (0..accumulated.len())
        .filter(|&i| accumulated[i].strand == Strand::Plus && accumulated[i].q_end > split_point)
        .collect();
    acc_candidates.sort_by(|&a, &b| score_order(&accumulated[a], &accumulated[b]));

    let mut new_candidates: Vec<usize> = (0..new_prelims.len())
        .filter(|&j| new_prelims[j].strand == Strand::Plus
            && new_prelims[j].q_start < split_point + OVERLAP)
        .collect();
    new_candidates.sort_by(|&a, &b| score_order(&new_prelims[a], &new_prelims[b]));

    for &i in &acc_candidates {
        let h1 = &mut accumulated[i];
        for &j in &new_candidates {
            if absorbed[j] { continue; }
            let h2 = &new_prelims[j];

            let end_diag = h1.q_end as i64 - h1.s_end as i64;
            let start_diag = h2.q_start as i64 - h2.s_start as i64;
            if (end_diag - start_diag).abs() >= OVERLAP_DIAG_CLOSE { continue; }

            // CONTAINED_IN_HSP: either endpoint of h2 falls inside h1's box.
            let start_in = h2.q_start >= h1.q_start && h2.q_start <= h1.q_end
                        && h2.s_start >= h1.s_start && h2.s_start <= h1.s_end;
            let end_in   = h2.q_end   >= h1.q_start && h2.q_end   <= h1.q_end
                        && h2.s_end   >= h1.s_start && h2.s_end   <= h1.s_end;
            if !start_in && !end_in { continue; }

            // The merged score is the two HSPs' score density over the merged length,
            // measured before the box grows, or the better score if that is higher.
            let score_density = (h1.score + h2.score) as f64
                / ((h1.q_end - h1.q_start) + (h2.q_end - h2.q_start)) as f64;
            h1.q_start = h1.q_start.min(h2.q_start);
            h1.s_start = h1.s_start.min(h2.s_start);
            h1.q_end   = h1.q_end.max(h2.q_end);
            h1.s_end   = h1.s_end.max(h2.s_end);
            if h2.score > h1.score {
                h1.q_seed = h2.q_seed;
                h1.s_seed = h2.s_seed;
                h1.score  = h2.score;
            }
            h1.score = h1.score.max((score_density * (h1.q_end - h1.q_start) as f64) as i32);
            absorbed[j] = true;
        }
    }

    accumulated.extend(new_prelims.into_iter().zip(absorbed)
        .filter(|(_, was_absorbed)| !was_absorbed)
        .map(|(h, _)| h));
}

/// Search one query against all subjects, chunking the query to match NCBI's
/// BlastSplitQuery behavior (chunk_size=1_000_000, overlap=100, step=999_900).
///
/// 3-phase pipeline (multi-chunk): Phase 1+2a per chunk (parallel over subjects) →
/// cross-chunk merge per subject (sequential over chunks) → Phase 2b with full query
/// (parallel over subjects).  Single-chunk queries use the original run_gapped_phase
/// path unchanged.
/// Emit a one-time note to stderr when a Karlin-Altschul ungapped cutoff is in
/// effect (i.e. the matrix+gap combo matched the ALP table), making it clear in
/// the run log that the ungapped pre-filter threshold is the KA-derived value
/// rather than the default `min_raw_gapped_score / 2`.
fn log_ungapped_cutoff(
    params: &SearchParams,
    cutoff: i32,
    ka: Option<&rmblast_lib::search::KaCutoffInfo>,
) {
    use std::sync::Once;
    static ONCE: Once = Once::new();
    if let Some(info) = ka {
        ONCE.call_once(|| {
            let base = std::path::Path::new(&params.matrix_name)
                .file_name()
                .and_then(|s| s.to_str())
                .unwrap_or(&params.matrix_name);
            eprintln!(
                "# rmblastn: Karlin-Altschul ungapped cutoff IN EFFECT (matrix={} gapopen={} gapextend={})",
                base, params.gap_open, params.gap_extend
            );
            eprintln!(
                "#   lambda={:.10} K={:.10} E={} avg_db_seq_len={} searchsp={} -> KA score={}",
                info.lambda,
                info.k,
                rmblast_lib::search::ka_cutoff::CUTOFF_E_BLASTN,
                info.avg_subj_length,
                info.searchsp,
                info.es
            );
            eprintln!(
                "#   ungapped_cutoff = {} (overrides default min_raw_gapped_score/2 = {})",
                cutoff,
                params.min_raw_gapped_score / 2
            );
        });
    }
}

fn search_db_parallel(
    query: &[u8],
    query_id: &str,
    subject_names: &[String],
    db: &SubjectDb,
    params: &SearchParams,
    matrix: &ScoreMatrix,
    avg_subj_length: u64,
    dump_prelims: Option<&str>,
    prelim_cull: Option<PrelimCullParams>,
    // -evalue reap (NCBI Blast_HSPListReapByEvalue): drop HSPs whose E-value
    // exceeds the threshold, BEFORE masklevel — reaping changes which HSPs
    // compete there.  None when statistics are unavailable (NCBI sentinel
    // mode) or come from a reporting-only source.
    reap: Option<(rmblast_lib::ka_stats::RmStats, f64)>,
) -> Vec<AlignResult> {
    const INITIAL_CHUNK_SIZE: usize = 1_000_000;
    const OVERLAP: usize = 100;

    let full_q_len = query.len().saturating_sub(2);

    // Resolve the ungapped pre-filter cutoff for this search.  NCBI's
    // BlastInitialWordParametersNew derives it from Karlin-Altschul stats when
    // the matrix+gap combo has ALP params; otherwise it falls back to
    // min_raw_gapped_score/2.  Replicate that here and pass it down via params.
    let (ung_cutoff, ka_info) = rmblast_lib::search::ungapped_cutoff(
        &params.matrix_name,
        params.gap_open,
        params.gap_extend,
        params.min_raw_gapped_score,
        full_q_len as u64,
        avg_subj_length,
    );
    log_ungapped_cutoff(params, ung_cutoff, ka_info.as_ref());
    let params = &{
        let mut p = params.clone();
        p.ungapped_cutoff = Some(ung_cutoff);
        p
    };
    let full_q_len_u32 = full_q_len as u32;

    // Mirror NCBI's SplitQuery_CalculateNumChunks + x_ComputeChunkRanges.
    //
    // Step 1: num_chunks = floor(query_length / (initial_chunk_size - overlap))
    // Step 2: if num_chunks <= 1, use a single chunk (no splitting)
    // Step 3: re-adjust chunk_size to distribute load evenly:
    //           chunk_size = (query_length + (num_chunks-1)*overlap) / num_chunks
    //           if num_chunks < chunk_size - overlap: chunk_size++
    // Step 4: generate num_chunks chunks with step = chunk_size - overlap
    let initial_step = INITIAL_CHUNK_SIZE - OVERLAP;
    let num_chunks = if INITIAL_CHUNK_SIZE > OVERLAP { full_q_len / initial_step } else { 0 };

    let (chunk_size, effective_num_chunks) = if num_chunks <= 1 {
        (full_q_len, 1usize)  // no splitting; single chunk covers full query
    } else {
        let mut cs = (full_q_len + (num_chunks - 1) * OVERLAP) / num_chunks;
        if num_chunks < cs.saturating_sub(OVERLAP) { cs += 1; }
        (cs, num_chunks)
    };

    let step = chunk_size.saturating_sub(OVERLAP);

    // Single-chunk path: use original run_gapped_phase pipeline (unchanged).
    if effective_num_chunks <= 1 {
        static CULL_NOTE: std::sync::Once = std::sync::Once::new();
        if prelim_cull.is_some() {
            CULL_NOTE.call_once(|| eprintln!(
                "Note: --prelim-cull applies only to multi-chunk queries (1,999,800 bp or \
                 longer); shorter ones (first: '{query_id}') run the faithful pipeline."
            ));
        }
        let (chunk_lookup, _) = build_query_lookup(query, params);
        let mut results: Vec<AlignResult> = subject_names
            .par_iter()
            .flat_map(|name| {
                // Small database: its arrays are cached and shared by every
                // query.  Large: scan and extend the packed strand, and build
                // the full arrays only for a subject that reaches gapped
                // alignment (dropped again when it is done).
                if db.caches_views() {
                    let v = match db.views(name) {
                        Ok(v) => v,
                        Err(e) => { eprintln!("warning: skipping {}: {}", name, e); return vec![]; }
                    };
                    let mut r = search_with_query_lookup(
                        &chunk_lookup, query, query_id, &v.plus, name, params, matrix, 0, &v.n_mask,
                        Some(&*v.prepared),
                    );
                    for h in &mut r { h.hsp.q_len = full_q_len_u32; }
                    return r;
                }
                let mut packed = Vec::new();
                let s_len = match db.scan_packed(name, &mut packed) {
                    Ok(n) => n,
                    Err(e) => { eprintln!("warning: skipping {}: {}", name, e); return vec![]; }
                };
                let make = || db.views(name).expect("subject listed by the db");
                let mut r = search_with_query_lookup_lazy(
                    &chunk_lookup, query, query_id, s_len, &packed, name, params, matrix, 0, &make,
                );
                for h in &mut r { h.hsp.q_len = full_q_len_u32; }
                r
            })
            .collect();
        if let Some((stats, expect)) = &reap {
            results.retain(|r| stats.evalue(r.hsp.score) <= *expect);
        }
        // Cross-subject masklevel: mirrors Blast_HSPResultsApplyMasklevel — all subjects
        // combined, sorted by (score DESC, oid DESC), then filtered globally.
        apply_mask_level(&mut results, params.mask_level, subject_names);
        results.sort_unstable_by(|a, b| {
            a.subject_id.cmp(&b.subject_id)
                .then_with(|| a.hsp.strand.as_str().cmp(b.hsp.strand.as_str()))
                .then_with(|| a.hsp.q_start.cmp(&b.hsp.q_start))
        });
        return results;
    }

    // Multi-chunk path: every subject is searched once per chunk.
    db.enable_cache();
    // Phase 1+2a (per chunk, parallel over subjects) → cross-chunk merge (sequential).
    // accumulated_prelims[i] = global-coord prelim HSPs for subject_names[i].
    //
    // NCBI applies DUST masking to the full query ONCE (before chunking).  Per-chunk
    // DUST produces different intervals near chunk boundaries (sentinel artifacts), so
    // we replicate NCBI's approach: mask the full query first, then extract masked
    // chunks from it.  build_query_lookup_premask builds the LUT from a pre-masked
    // chunk without re-applying DUST.  Masked chunk is used for seeding only (LUT +
    // word extension + ungapped scoring); Phase 2a and Phase 2b use unmasked query,
    // matching NCBI's mask_at_hash=TRUE behavior for blastn/rmblastn.
    let masked_full_query = mask_query_for_alignment(query, params);
    let mut accumulated_prelims: Vec<Vec<PrelimHsp>> = vec![Vec::new(); subject_names.len()];

    for k in 0..effective_num_chunks {
        let chunk_start = k * step;
        if chunk_start >= full_q_len { break; }
        let chunk_end = (chunk_start + chunk_size).min(full_q_len);
        let chunk_len = chunk_end - chunk_start;
        if chunk_len < params.word_size { break; }

        // Unmasked chunk (original bases) for Phase 2a gapped alignment scoring.
        let mut chunk: Vec<u8> = Vec::with_capacity(chunk_len + 2);
        chunk.push(query[0]);
        chunk.extend_from_slice(&query[1 + chunk_start..1 + chunk_end]);
        chunk.push(*query.last().unwrap_or(&14));

        // Masked chunk (DUST-masked bases) for seeding: LUT + word extension + ungapped scoring.
        let mut masked_chunk: Vec<u8> = Vec::with_capacity(chunk_len + 2);
        masked_chunk.push(masked_full_query[0]);
        masked_chunk.extend_from_slice(&masked_full_query[1 + chunk_start..1 + chunk_end]);
        masked_chunk.push(*masked_full_query.last().unwrap_or(&14));

        let chunk_lookup = build_query_lookup_premask(&masked_chunk, params);

        let chunk_prelims: Vec<Vec<PrelimHsp>> = subject_names
            .par_iter()
            .map(|name| {
                let v = match db.views(name) {
                    Ok(v) => v,
                    Err(e) => { eprintln!("warning: skipping {}: {}", name, e); return vec![]; }
                };
                search_phase2a(&chunk_lookup, &chunk, &masked_chunk, &v.plus, params, matrix, chunk_start as u32, Some(&*v.prepared))
            })
            .collect();

        let split_point = chunk_start as u32;
        if k == 0 {
            for (acc, new) in accumulated_prelims.iter_mut().zip(chunk_prelims) {
                *acc = new;
            }
        } else {
            for (acc, new) in accumulated_prelims.iter_mut().zip(chunk_prelims) {
                merge_chunk_prelims(acc, new, split_point);
            }
        }
    }

    // Optional: dump all merged prelim HSPs before Phase 2b (for phase-attribution analysis).
    // main created the file; a failure here is reported but does not stop
    // the search.
    if let Some(path) = dump_prelims {
        use std::io::Write as IoWrite;
        let written = std::fs::OpenOptions::new().append(true).open(path).and_then(|f| {
            let mut bw = std::io::BufWriter::new(f);
            for (name, prelims) in subject_names.iter().zip(accumulated_prelims.iter()) {
                for p in prelims {
                    let strand = if p.strand == rmblast_lib::hits::Strand::Plus { "plus" } else { "minus" };
                    writeln!(bw, "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
                        name, strand, p.q_start, p.q_end, p.s_start, p.s_end, p.score, p.q_seed, p.s_seed)?;
                }
            }
            bw.flush()
        });
        if let Err(e) = written {
            eprintln!("warning: --dump-prelims '{path}': {e}");
        }
    }

    // Phase 2b: full-query traceback, parallel over subjects.
    // Reverse-complement the full query ONCE and share it (by ref) across all
    // per-subject Phase 2b tasks; previously each parallel task recomputed it,
    // holding one ~full-query copy per concurrent thread.
    let query_rc = rmblast_lib::encoding::revcomp_blastna(query);
    let query_rc = &query_rc[..];

    // Fast-mode prelim cull, round 1: split the merged prelims into a Phase 2b
    // wave-1 set and a culled store (see PrelimCullParams).
    // Interior chunk-edge coordinates for the cull's boundary exemption:
    // prelims truncated at a chunk edge under-represent their final extent.
    let chunk_boundaries: Vec<u32> = if prelim_cull.is_some() {
        let mut b: Vec<u32> = Vec::new();
        for k in 0..effective_num_chunks {
            let cs = k * step;
            if cs >= full_q_len { break; }
            let ce = (cs + chunk_size).min(full_q_len);
            if cs > 0 { b.push(cs as u32); }
            if ce < full_q_len { b.push(ce as u32); }
        }
        b.sort_unstable();
        b
    } else {
        Vec::new()
    };

    let (wave1, culled_store): (Vec<Vec<PrelimHsp>>, Vec<(usize, PrelimHsp)>) =
        match prelim_cull {
            Some(cp) => {
                let keep = cull_prelims(
                    &accumulated_prelims, cp.cull_coverage, cp.cull_margin_pct,
                    &chunk_boundaries,
                );
                let mut w1 = Vec::with_capacity(accumulated_prelims.len());
                let mut culled = Vec::new();
                for (si, (v, k)) in accumulated_prelims.into_iter().zip(keep).enumerate() {
                    let mut kept = Vec::with_capacity(v.len());
                    for (p, kp) in v.into_iter().zip(k) {
                        if kp { kept.push(p); } else { culled.push((si, p)); }
                    }
                    w1.push(kept);
                }
                (w1, culled)
            }
            None => (accumulated_prelims, Vec::new()),
        };

    let phase2b_wave = |per_subject: Vec<Vec<PrelimHsp>>| -> Vec<AlignResult> {
        subject_names
            .par_iter()
            .zip(per_subject.into_par_iter())
            .flat_map(|(name, prelims)| {
                if prelims.is_empty() { return vec![]; }
                let v = match db.views(name) {
                    Ok(v) => v,
                    Err(e) => { eprintln!("warning: skipping {}: {}", name, e); return vec![]; }
                };
                let mut r = run_phase2b(query, query_rc, query_id, &v.prepared, name, prelims, params, matrix, &v.n_mask);
                for h in &mut r { h.hsp.q_len = full_q_len_u32; }
                r
            })
            .collect()
    };

    let mut all_results = phase2b_wave(wave1);

    // Round 2: re-test culled prelims against the survivors' FINAL query spans
    // and scores; resurrect (and traceback) those no longer dominated.
    if let Some(cp) = prelim_cull {
        if !culled_store.is_empty() {
            let mut survivors: Vec<(u32, u32, i64)> = all_results
                .iter()
                .map(|r| {
                    let (qs, qe) = if r.hsp.strand == Strand::Minus {
                        (r.hsp.q_start + 1, r.hsp.q_end + 1)
                    } else {
                        (r.hsp.q_start, r.hsp.q_end)
                    };
                    (qs, qe, r.hsp.score as i64)
                })
                .collect();
            survivors.sort_unstable();
            let surv_max_span = survivors.iter().map(|s| s.1 - s.0).max().unwrap_or(0);
            let resurrected = resurrect_prelims(
                &culled_store, &survivors, surv_max_span,
                params.mask_level, cp.resurrect_margin_pct, cp.resurrect_slack,
            );
            if !resurrected.is_empty() {
                let mut by_subj: Vec<Vec<PrelimHsp>> = vec![Vec::new(); subject_names.len()];
                for &ci in &resurrected {
                    let (si, ref p) = culled_store[ci];
                    by_subj[si].push(p.clone());
                }
                let mut r2 = phase2b_wave(by_subj);
                all_results.append(&mut r2);
            }
        }
    }

    if let Some((stats, expect)) = &reap {
        all_results.retain(|r| stats.evalue(r.hsp.score) <= *expect);
    }
    // Cross-subject masklevel: mirrors Blast_HSPResultsApplyMasklevel — all subjects
    // combined, sorted by (score DESC, oid DESC), then filtered globally.
    apply_mask_level(&mut all_results, params.mask_level, subject_names);
    all_results.sort_unstable_by(|a, b| {
        a.subject_id.cmp(&b.subject_id)
            .then_with(|| a.hsp.strand.as_str().cmp(b.hsp.strand.as_str()))
            .then_with(|| a.hsp.q_start.cmp(&b.hsp.q_start))
    });
    all_results
}

fn write_all<W: Write>(
    w: &mut W,
    results: &[AlignResult],
    fields: &[OutField],
    ka: Option<&RmStats>,
) -> Result<()> {
    for r in results {
        write_tabular(w, r, '\t', fields, ka).context("writing output")?;
    }
    Ok(())
}

fn load_gilist(path: Option<&str>) -> Result<Option<HashSet<String>>> {
    let p = match path {
        None => return Ok(None),
        Some(p) => p,
    };
    let f = std::fs::File::open(p).with_context(|| format!("opening gilist '{}'", p))?;
    let mut set: HashSet<String> = HashSet::new();
    for line in std::io::BufReader::new(f).lines() {
        let entry = match line {
            Ok(l) => l.trim().to_string(),
            Err(_) => continue,
        };
        if entry.is_empty() {
            continue;
        }
        // A bare GI number also matches the sequence named "gi|<n>".  This is
        // the form RepeatModeler writes (RepeatModeler:1851 emits
        // `($startGID+1) .. $sampleDBSize`, i.e. plain integers) while its
        // databases name sequences "gi|N"; without this the all-vs-other
        // batches would filter every subject out and silently return no hits.
        if entry.chars().all(|c| c.is_ascii_digit()) {
            set.insert(format!("gi|{}", entry));
        }
        set.insert(entry);
    }
    Ok(Some(set))
}

#[cfg(test)]
mod merge_tests {
    use super::merge_chunk_prelims;
    use rmblast_lib::hits::Strand;
    use rmblast_lib::search::PrelimHsp;

    fn hsp(strand: Strand, score: i32, q: (u32, u32), s: (u32, u32), seed: (u32, u32)) -> PrelimHsp {
        PrelimHsp { q_seed: seed.0, s_seed: seed.1, q_start: q.0, q_end: q.1, s_start: s.0, s_end: s.1, score, strand }
    }

    // Two pieces of one alignment across a split at 1000, overlapping by 50.
    fn pieces(strand: Strand) -> (PrelimHsp, PrelimHsp) {
        (hsp(strand, 300, (800, 1050), (100, 350), (900, 200)),
         hsp(strand, 200, (1000, 1200), (300, 500), (1100, 400)))
    }

    #[test]
    fn merged_score_is_density_over_merged_length() {
        let (a, b) = pieces(Strand::Plus);
        let mut acc = vec![a];
        merge_chunk_prelims(&mut acc, vec![b], 1000);
        assert_eq!(acc.len(), 1);
        let m = &acc[0];
        assert_eq!((m.q_start, m.q_end, m.s_start, m.s_end), (800, 1200, 100, 500));
        // (300 + 200) / (250 + 200) * 400 = 444.44, truncated as NCBI's (int) cast does.
        assert_eq!(m.score, 444);
        assert_eq!((m.q_seed, m.s_seed), (900, 200), "the higher-scoring HSP keeps its seed");
    }

    #[test]
    fn higher_scoring_new_hsp_supplies_the_seed() {
        let (mut a, mut b) = pieces(Strand::Plus);
        a.score = 200;
        b.score = 300;
        let mut acc = vec![a];
        merge_chunk_prelims(&mut acc, vec![b], 1000);
        assert_eq!((acc[0].q_seed, acc[0].s_seed), (1100, 400));
    }

    #[test]
    fn one_hsp_absorbs_several_and_tests_see_its_growth() {
        let (a, b) = pieces(Strand::Plus);
        // Past a's original end, reachable only once a has absorbed b.
        let c = hsp(Strand::Plus, 100, (1090, 1300), (390, 600), (1200, 500));
        let mut acc = vec![a];
        merge_chunk_prelims(&mut acc, vec![c, b], 1000);
        assert_eq!(acc.len(), 1, "c must merge into a after b has grown it");
        assert_eq!(acc[0].q_end, 1300);
    }

    #[test]
    fn best_scoring_accumulated_hsp_gets_first_refusal() {
        let (a, b) = pieces(Strand::Plus);
        let weaker = hsp(Strand::Plus, 250, (810, 1040), (110, 340), (850, 150));
        let mut acc = vec![weaker, a];
        merge_chunk_prelims(&mut acc, vec![b], 1000);
        assert_eq!(acc.len(), 2);
        assert_eq!(acc[0].q_end, 1040, "the weaker HSP is listed first but must not take the merge");
        assert_eq!(acc[1].q_end, 1200);
    }

    #[test]
    fn minus_strand_never_merges() {
        let (a, b) = pieces(Strand::Minus);
        let mut acc = vec![a];
        merge_chunk_prelims(&mut acc, vec![b], 1000);
        assert_eq!(acc.len(), 2);
    }

    #[test]
    fn strands_do_not_merge_with_each_other() {
        let (a, _) = pieces(Strand::Plus);
        let (_, b) = pieces(Strand::Minus);
        let mut acc = vec![a];
        merge_chunk_prelims(&mut acc, vec![b], 1000);
        assert_eq!(acc.len(), 2);
    }
}

#[cfg(test)]
mod gilist_tests {
    use super::load_gilist;
    use std::io::Write;

    /// RepeatModeler writes bare integers; the databases name sequences "gi|N".
    /// Both spellings must select the subject (see wrappers/blastdb_aliastool).
    #[test]
    fn bare_numbers_and_gi_pipe_both_match() {
        let dir = std::env::temp_dir().join("rmblastn_gilist_test");
        std::fs::create_dir_all(&dir).unwrap();

        let bare = dir.join("bare.txt");
        writeln!(std::fs::File::create(&bare).unwrap(), "2\n3\n").unwrap();
        let set = load_gilist(Some(bare.to_str().unwrap())).unwrap().unwrap();
        assert!(set.contains("gi|2") && set.contains("gi|3"));
        assert!(set.contains("2"), "the raw spelling must still match");
        assert!(!set.contains("gi|1"));

        let piped = dir.join("piped.txt");
        writeln!(std::fs::File::create(&piped).unwrap(), "gi|2\ngi|3\n").unwrap();
        let set = load_gilist(Some(piped.to_str().unwrap())).unwrap().unwrap();
        assert!(set.contains("gi|2") && set.contains("gi|3"));

        assert!(load_gilist(None).unwrap().is_none());
        std::fs::remove_dir_all(&dir).ok();
    }
}

#[cfg(test)]
mod cli_tests {
    use super::{find_matrix_path, normalize_arg_iter, Args, MatrixEnv};
    use clap::Parser;

    // ── Argument-spelling compatibility ───────────────────────────────────────
    // NCBI writes long options with a single dash and underscores
    // (`-word_size 7`); clap's derive macro kebab-cases them (`--word-size`).
    // Both halves of that translation have to happen, or NCBI-style callers
    // (RepeatMasker, RepeatModeler) are rejected outright.

    fn norm(argv: &[&str]) -> Vec<String> {
        normalize_arg_iter(argv.iter().map(|s| std::ffi::OsString::from(*s)))
            .into_iter()
            .map(|a| a.to_string_lossy().into_owned())
            .collect()
    }

    #[test]
    fn normalize_args_accepts_all_four_long_option_spellings() {
        for spelling in ["-word_size", "-word-size", "--word_size", "--word-size"] {
            assert_eq!(norm(&[spelling, "7"]), vec!["--word-size", "7"]);
        }
        assert_eq!(
            norm(&["-min_raw_gapped_score", "150"]),
            vec!["--min-raw-gapped-score", "150"]
        );
    }

    #[test]
    fn normalize_args_rewrites_only_the_name_of_an_inline_value() {
        // Everything from the first '=' on is a value and must survive verbatim,
        // underscores included.
        assert_eq!(
            norm(&["-query=my_reads.fa"]),
            vec!["--query=my_reads.fa"]
        );
        assert_eq!(
            norm(&["--outfmt=6 score qseqid"]),
            vec!["--outfmt=6 score qseqid"]
        );
    }

    #[test]
    fn normalize_args_leaves_non_option_tokens_alone() {
        // argv[0], bare values, the stdin marker, the end-of-options sentinel,
        // short flags, and negative numbers (`-mask_level -1`) all pass through.
        assert_eq!(
            norm(&["/usr/local/bin/rmblastn", "-", "--", "-h", "-V", "some_file.fa"]),
            vec!["/usr/local/bin/rmblastn", "-", "--", "-h", "-V", "some_file.fa"]
        );
        assert_eq!(norm(&["-mask_level", "-1"]), vec!["--mask-level", "-1"]);
        assert_eq!(norm(&["-matrix", "../nt/comparison.matrix"]),
                   vec!["--matrix", "../nt/comparison.matrix"]);
    }

    // ── mask_level default ────────────────────────────────────────────────────
    // NCBI rmblastn's -mask_level defaults to -1 (no masklevel filtering).
    // RepeatModeler never passes the flag, and its round-1 all-vs-all is a
    // self-comparison: with filtering on, every query's 100%-coverage self-hit
    // masks every other HSP and only the self-hits survive.

    fn parse(argv: &[&str]) -> Args {
        let mut full = vec!["rmblastn", "--db", "d", "--query", "q", "--gapopen", "20", "--gapextend", "5"];
        full.extend_from_slice(argv);
        Args::parse_from(normalize_arg_iter(
            full.iter().map(|s| std::ffi::OsString::from(*s)),
        ))
    }

    /// Mirrors the `mask_level:` expression in the SearchParams construction.
    fn effective(raw: i32) -> u32 {
        if raw < 0 { 101 } else { raw as u32 }
    }

    #[test]
    fn mask_level_defaults_to_disabled_like_ncbi() {
        assert_eq!(parse(&[]).mask_level, -1);
        assert_eq!(effective(parse(&[]).mask_level), 101);
    }

    #[test]
    fn mask_level_accepts_ncbi_spellings_and_range() {
        assert_eq!(effective(parse(&["-mask_level", "-1"]).mask_level), 101);
        assert_eq!(effective(parse(&["-mask_level", "0"]).mask_level), 0);
        assert_eq!(effective(parse(&["-mask_level", "80"]).mask_level), 80);
        assert_eq!(effective(parse(&["--mask-level", "101"]).mask_level), 101);

        // NCBI caps the option at 101; anything higher is a usage error.
        assert!(Args::try_parse_from(normalize_arg_iter(
            ["rmblastn", "--db", "d", "--query", "q", "--gapopen", "20", "--gapextend", "5",
             "-mask_level", "102"]
                .iter()
                .map(|s| std::ffi::OsString::from(*s))
        ))
        .is_err());
    }

    // ── Matrix file lookup ────────────────────────────────────────────────────
    // NCBI resolves `-matrix comparison.matrix` against $BLASTMAT/nt as well as
    // $BLASTMAT, so BLASTMAT=<...>/Matrices/ncbi finds the matrix one directory
    // down. RepeatMasker points BLASTMAT straight at the `nt` directory, which
    // is why the missing branch stayed hidden until someone set BLASTMAT to the
    // parent. See PORTING_NOTES.md 15.1 for the full order and its quirks.

    /// Build an isolated directory tree under the system temp dir. `files` are
    /// paths relative to the returned root; each is created empty.
    fn matrix_fixture(tag: &str, files: &[&str]) -> std::path::PathBuf {
        let root = std::env::temp_dir().join(format!(
            "rmblastn-matrix-{}-{}",
            std::process::id(),
            tag
        ));
        let _ = std::fs::remove_dir_all(&root);
        for rel in files {
            let path = root.join(rel);
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(&path, b"").unwrap();
        }
        std::fs::create_dir_all(&root).unwrap();
        root
    }

    fn blastmat_env(dir: &std::path::Path) -> MatrixEnv {
        MatrixEnv { blastmat: dir.display().to_string(), ..MatrixEnv::default() }
    }

    #[test]
    fn matrix_lookup_finds_blastmat_nt_subdirectory() {
        let root = matrix_fixture("nt-subdir", &["nt/comparison.matrix"]);
        assert_eq!(
            find_matrix_path("comparison.matrix", &blastmat_env(&root)),
            Some(root.join("nt/comparison.matrix").display().to_string())
        );
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn matrix_lookup_prefers_blastmat_itself_over_its_nt_subdirectory() {
        // BlastFindMatrixPath checks $BLASTMAT before $BLASTMAT/nt.
        let root = matrix_fixture(
            "precedence",
            &["comparison.matrix", "nt/comparison.matrix"],
        );
        assert_eq!(
            find_matrix_path("comparison.matrix", &blastmat_env(&root)),
            Some(root.join("comparison.matrix").display().to_string())
        );
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn matrix_lookup_tolerates_a_trailing_slash_on_blastmat() {
        let root = matrix_fixture("trailing-slash", &["nt/comparison.matrix"]);
        let env = MatrixEnv {
            blastmat: format!("{}/", root.display()),
            ..MatrixEnv::default()
        };
        assert_eq!(
            find_matrix_path("comparison.matrix", &env),
            Some(root.join("nt/comparison.matrix").display().to_string())
        );
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn matrix_lookup_searches_ncbi_data_path() {
        let root = matrix_fixture("data-path", &["comparison.matrix"]);
        let env = MatrixEnv {
            data_path: root.display().to_string(),
            ..MatrixEnv::default()
        };
        assert_eq!(
            find_matrix_path("comparison.matrix", &env),
            Some(root.join("comparison.matrix").display().to_string())
        );
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn matrix_lookup_rejects_what_ncbi_rejects() {
        let root = matrix_fixture(
            "rejects",
            &["nt/comparison.matrix", "up/nt/COMPARISON.MATRIX"],
        );

        // Nothing set at all.
        assert_eq!(
            find_matrix_path("comparison.matrix", &MatrixEnv::default()),
            None
        );

        // BLASTMAT pointing somewhere that does not exist.
        let env = MatrixEnv {
            blastmat: root.join("nonexistent").display().to_string(),
            ..MatrixEnv::default()
        };
        assert_eq!(find_matrix_path("comparison.matrix", &env), None);

        // NCBI_DATA_DIR passes the pre-flight gate but the load then fails, so
        // rmblastn errors out; we must not resolve it either.
        let env = MatrixEnv {
            data_dir: root.display().to_string(),
            ..MatrixEnv::default()
        };
        assert_eq!(find_matrix_path("nt", &env), None);

        // The gate only ever tries the original case, so an upper-cased file
        // under $BLASTMAT/nt is unreachable for a lower-cased request.
        let env = blastmat_env(&root.join("up"));
        assert_eq!(find_matrix_path("comparison.matrix", &env), None);
        assert_eq!(
            find_matrix_path("COMPARISON.MATRIX", &env),
            Some(root.join("up/nt/COMPARISON.MATRIX").display().to_string())
        );

        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn matrix_lookup_still_accepts_a_direct_path() {
        // Documented superset: stock rmblastn rejects this, but the port's own
        // harness scripts pass an absolute matrix path.
        let root = matrix_fixture("direct", &["comparison.matrix"]);
        let direct = root.join("comparison.matrix").display().to_string();
        assert_eq!(
            find_matrix_path(&direct, &MatrixEnv::default()),
            Some(direct.clone())
        );
        std::fs::remove_dir_all(&root).unwrap();
    }

    #[test]
    fn outfmt_bpaf_and_out_parse() {
        assert!(matches!(super::parse_output_format(" bpaf ").unwrap(), super::OutputFormat::Bpaf));
        assert!(super::parse_output_format("bpaf 6").is_err());
        let a = Args::try_parse_from(normalize_arg_iter(
            ["rmblastn", "-db", "d", "-query", "q", "-gapopen", "20", "-gapextend", "5",
             "-outfmt", "bpaf", "-out", "x.bpaf"].map(std::ffi::OsString::from))).unwrap();
        assert_eq!(a.out.as_deref(), Some("x.bpaf"));
        assert_eq!(a.outfmt, "bpaf");
    }
}
