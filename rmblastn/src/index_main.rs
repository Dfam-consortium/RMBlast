//! rmblast-index: build the `.rmbi` index of an rmblastn database.
//!
//!     rmblast-index DB [DB ...]
//!
//! For each FASTA or 2bit database DB, writes DB.rmbi beside it.  rmblastn
//! then memory-maps the index instead of reading DB, which takes a
//! fraction of a second at any database size and is shared by searches that
//! run at the same time.  Results are identical with or without an index.
//! The index records DB's size and modification time: after DB changes,
//! rmblastn warns and ignores the index until it is rebuilt.

use std::process::ExitCode;

const USAGE: &str = "usage: rmblast-index DB [DB ...]\n\n\
Writes DB.rmbi beside each FASTA or 2bit database DB.  rmblastn uses the index\n\
automatically (it memory-maps it instead of reading DB); results are the same\n\
either way.  Rebuild it after DB changes; until then rmblastn ignores it with a\n\
warning.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        eprintln!("{USAGE}");
        return ExitCode::from(2);
    }
    if args.iter().any(|a| a == "-h" || a == "--help" || a == "-help") {
        println!("{USAGE}");
        return ExitCode::SUCCESS;
    }
    if args.iter().any(|a| a == "--version" || a == "-version") {
        println!("rmblast-index {}", env!("RMBLAST_VERSION"));
        return ExitCode::SUCCESS;
    }
    if let Some(a) = args.iter().find(|a| a.starts_with('-')) {
        eprintln!("rmblast-index: unknown option '{a}'\n\n{USAGE}");
        return ExitCode::from(2);
    }
    for db in &args {
        let t = std::time::Instant::now();
        match rmblast_lib::seq::index::build_index(db) {
            Ok((path, n)) => eprintln!(
                "rmblast-index: {} ({} sequences, {:.1} s)", path.display(), n, t.elapsed().as_secs_f64()),
            Err(e) => {
                eprintln!("rmblast-index: {db}: {e:#}");
                return ExitCode::FAILURE;
            }
        }
    }
    ExitCode::SUCCESS
}
