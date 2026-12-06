mod compile;
mod seek;

use flate2::read::MultiGzDecoder;
use std::collections::{BTreeMap, HashMap};
use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Read, Write};
use std::process;
use std::sync::mpsc::{sync_channel, Receiver};
use std::sync::{Arc, Mutex};
use std::thread;

const VERSION: &str = env!("CARGO_PKG_VERSION");
const BATCH_READS: usize = 8192;

const USAGE: &str = "kseek - k-seek in Rust

Finds reads made of a short tandem repeat (unit of 1-20 nt) and counts the copies.

USAGE
  kseek seek [options] <reads.fastq[.gz] | -> <output_basename>      (same two arguments as k_seek.pl)
  kseek seek [options] -o <output_basename> -i <reads> [-i <reads> ...]
  kseek compile <folder_of_rep.total_files> <output_basename>        (same as k_compiler.pl)

seek writes <output_basename>.rep          each read with a repeat, plus a 5th line unit=copies
            <output_basename>.rep.total    copies summed per unit as phased in the reads
            <output_basename>.rep.summary  one line per repeat (phases and strands merged), most
                                           abundant first: reads, copies, bp, bp per Gb read
            <output_basename>.rep.variants what lies between two copies of a repeat when it is not
                                           the repeat (for example TTCAGGG between two TTTAGGG)
            <output_basename>.rep.stats    reads and bases read, reads and bases called
compile writes <output_basename>.rep.compiled   one row per file, one column per repeat
            (all phases and both strands of a repeat summed)

OPTIONS (seek)
  -t, --threads N     worker threads (default: all cores)
  -i, --input FILE    FASTQ, plain or gzip; may be given several times; - is standard input
  -o, --output BASE   output basename
      --v4            call repeats exactly as k_seek.pl version 4 does (see README)
      --no-rep        do not write the .rep file (it is about as large as the repeat reads)
      --max-reads N   stop after N reads (per run, across input files)
  -h, --help          this text
  -V, --version       version
";

struct Opts {
    inputs: Vec<String>,
    out: String,
    threads: usize,
    no_rep: bool,
    max_reads: u64,
    rules: seek::Rules,
}

fn die(msg: &str) -> ! {
    eprintln!("kseek: {}", msg);
    process::exit(2);
}

fn open_input(path: &str) -> Box<dyn Read + Send> {
    let raw: Box<dyn Read + Send> = if path == "-" {
        Box::new(io::stdin())
    } else {
        match File::open(path) {
            Ok(f) => Box::new(f),
            Err(e) => die(&format!("cannot open {}: {}", path, e)),
        }
    };
    let mut br = BufReader::with_capacity(1 << 20, raw);
    let gz = match br.fill_buf() {
        Ok(b) => b.len() >= 2 && b[0] == 0x1f && b[1] == 0x8b,
        Err(e) => die(&format!("cannot read {}: {}", path, e)),
    };
    if gz {
        Box::new(MultiGzDecoder::new(br))
    } else {
        Box::new(br)
    }
}

/// A block of complete FASTQ records: the text, and for every record its four lines as
/// (start, end) ranges with the line ends (\r, \n) removed.
struct Batch {
    id: u64,
    buf: Vec<u8>,
    lines: Vec<[(u32, u32); 4]>,
}

/// Totals of one unit as phased in the reads.
#[derive(Clone, Copy, Default)]
struct Tot {
    copies: u64,
    inexact: u64,
    reads: u64,
}

struct BatchResult {
    id: u64,
    rep: Vec<u8>,
    totals: Vec<(Vec<u8>, Tot)>,
    /// (unit as phased, stretch between two copies) -> occurrences
    variants: Vec<(Vec<u8>, Vec<u8>, u64)>,
    reads: u64,
    bases: u64,
    called: u64,
    called_bases: u64,
    /// sum over bases of the error probability their quality character states (Phred+33)
    exp_err: f64,
    /// bases that had a quality character (reads whose quality line is as long as the sequence)
    qual_bases: u64,
}

/// Error probability for each quality character, Phred+33: 10^(-(c-33)/10); 1 below '!'.
fn err_table() -> [f64; 256] {
    let mut t = [1.0f64; 256];
    for (c, v) in t.iter_mut().enumerate() {
        if c >= 33 {
            *v = 10f64.powf(-((c - 33) as f64) / 10.0);
        }
    }
    t
}

fn process_batch(b: &Batch, want_rep: bool, rules: seek::Rules, err: &[f64; 256]) -> BatchResult {
    let mut scratch = seek::Scratch::default();
    let mut rep = Vec::new();
    let mut totals: HashMap<&[u8], Tot> = HashMap::new();
    let mut variants: HashMap<(&[u8], &[u8]), u64> = HashMap::new();
    let mut between: Vec<&[u8]> = Vec::new();
    let (mut bases, mut called, mut called_bases) = (0u64, 0u64, 0u64);
    let (mut exp_err, mut qual_bases) = (0f64, 0u64);
    for rec in &b.lines {
        let seq = &b.buf[rec[1].0 as usize..rec[1].1 as usize];
        bases += seq.len() as u64;
        let qual = &b.buf[rec[3].0 as usize..rec[3].1 as usize];
        if qual.len() == seq.len() {
            qual_bases += qual.len() as u64;
            exp_err += qual.iter().map(|&q| err[q as usize]).sum::<f64>();
        }
        if let Some(c) = seek::call_read(seq, &mut scratch, rules) {
            called += 1;
            called_bases += c.count * c.kmer.len() as u64;
            let t = totals.entry(c.kmer).or_default();
            t.copies += c.count;
            t.inexact += c.inexact;
            t.reads += 1;
            seek::between_copies(c.kmer, seq, &mut between);
            for &p in &between {
                *variants.entry((c.kmer, p)).or_insert(0) += 1;
            }
            if want_rep {
                for l in rec {
                    rep.extend_from_slice(&b.buf[l.0 as usize..l.1 as usize]);
                    rep.push(b'\n');
                }
                rep.extend_from_slice(c.kmer);
                rep.push(b'=');
                rep.extend_from_slice(c.count.to_string().as_bytes());
                rep.push(b'\n');
            }
        }
    }
    BatchResult {
        id: b.id,
        rep,
        totals: totals.into_iter().map(|(k, v)| (k.to_vec(), v)).collect(),
        variants: variants.into_iter().map(|((k, p), n)| (k.to_vec(), p.to_vec(), n)).collect(),
        reads: b.lines.len() as u64,
        bases,
        called,
        called_bases,
        exp_err,
        qual_bases,
    }
}

fn seek_cmd(o: Opts) {
    let threads = o.threads.max(1);
    let (btx, brx) = sync_channel::<Batch>(threads * 2);
    let brx = Arc::new(Mutex::new(brx));
    let (rtx, rrx) = sync_channel::<BatchResult>(threads * 2);

    // reader: lines are taken four at a time, as k_seek.pl does (no check of @ or +)
    let inputs = o.inputs.clone();
    let max_reads = o.max_reads;
    let reader = thread::spawn(move || {
        let mut id = 0u64;
        let mut n_reads = 0u64;
        let mut batch = Batch { id, buf: Vec::with_capacity(4 << 20), lines: Vec::with_capacity(BATCH_READS) };
        let mut cur = [(0u32, 0u32); 4];
        let mut li = 0usize;
        'files: for path in &inputs {
            let mut r = BufReader::with_capacity(1 << 20, open_input(path));
            loop {
                let start = batch.buf.len();
                let n = match r.read_until(b'\n', &mut batch.buf) {
                    Ok(n) => n,
                    Err(e) => die(&format!("error reading {}: {}", path, e)),
                };
                if n == 0 {
                    break;
                }
                let mut end = batch.buf.len();
                while end > start && (batch.buf[end - 1] == b'\n' || batch.buf[end - 1] == b'\r') {
                    end -= 1;
                }
                cur[li] = (start as u32, end as u32);
                li += 1;
                if li == 4 {
                    li = 0;
                    batch.lines.push(cur);
                    n_reads += 1;
                    let full = batch.lines.len() >= BATCH_READS || batch.buf.len() > (3usize << 30);
                    if full || n_reads == max_reads {
                        id += 1;
                        let next = Batch { id, buf: Vec::with_capacity(4 << 20), lines: Vec::with_capacity(BATCH_READS) };
                        if btx.send(std::mem::replace(&mut batch, next)).is_err() {
                            return;
                        }
                    }
                    if n_reads == max_reads {
                        break 'files;
                    }
                }
            }
        }
        if !batch.lines.is_empty() {
            let _ = btx.send(batch);
        }
    });

    let mut workers = Vec::new();
    let want_rep = !o.no_rep;
    let rules = o.rules;
    let err = err_table();
    for _ in 0..threads {
        let brx: Arc<Mutex<Receiver<Batch>>> = Arc::clone(&brx);
        let rtx = rtx.clone();
        workers.push(thread::spawn(move || loop {
            let b = match brx.lock().unwrap().recv() {
                Ok(b) => b,
                Err(_) => break,
            };
            if rtx.send(process_batch(&b, want_rep, rules, &err)).is_err() {
                break;
            }
        }));
    }
    drop(rtx);

    // writer: batches back in input order
    let mut rep_out: Option<BufWriter<File>> = if want_rep {
        match File::create(format!("{}.rep", o.out)) {
            Ok(f) => Some(BufWriter::with_capacity(1 << 20, f)),
            Err(e) => die(&format!("cannot write {}.rep: {}", o.out, e)),
        }
    } else {
        None
    };
    let mut totals: BTreeMap<Vec<u8>, Tot> = BTreeMap::new();
    let mut variants: HashMap<(Vec<u8>, Vec<u8>), u64> = HashMap::new();
    let mut pending: BTreeMap<u64, BatchResult> = BTreeMap::new();
    let mut next = 0u64;
    let (mut reads, mut bases, mut called, mut called_bases) = (0u64, 0u64, 0u64, 0u64);
    let (mut exp_err, mut qual_bases) = (0f64, 0u64);
    for res in rrx {
        pending.insert(res.id, res);
        while let Some(r) = pending.remove(&next) {
            next += 1;
            if let Some(w) = rep_out.as_mut() {
                if let Err(e) = w.write_all(&r.rep) {
                    die(&format!("error writing {}.rep: {}", o.out, e));
                }
            }
            for (k, v) in r.totals {
                let t = totals.entry(k).or_default();
                t.copies += v.copies;
                t.inexact += v.inexact;
                t.reads += v.reads;
            }
            for (k, p, n) in r.variants {
                *variants.entry((k, p)).or_insert(0) += n;
            }
            reads += r.reads;
            bases += r.bases;
            called += r.called;
            called_bases += r.called_bases;
            exp_err += r.exp_err;
            qual_bases += r.qual_bases;
        }
    }
    reader.join().ok();
    for w in workers {
        w.join().ok();
    }
    if let Some(mut w) = rep_out {
        if let Err(e) = w.flush() {
            die(&format!("error writing {}.rep: {}", o.out, e));
        }
    }
    let write_total = || -> io::Result<()> {
        let mut t = BufWriter::new(File::create(format!("{}.rep.total", o.out))?);
        for (k, v) in &totals {
            t.write_all(k)?;
            writeln!(t, "\t{}", v.copies)?;
        }
        t.flush()
    };
    if let Err(e) = write_total() {
        die(&format!("error writing {}.rep.total: {}", o.out, e));
    }
    let write_stats = || -> io::Result<()> {
        let mut s = File::create(format!("{}.rep.stats", o.out))?;
        // last column: mean error probability per base as the quality line states it (Phred+33);
        // batches are summed in input order, so it does not depend on the number of threads
        let q = if qual_bases > 0 { format!("{:.6}", exp_err / qual_bases as f64) } else { "NA".to_string() };
        writeln!(s, "reads\tbases\treads_with_repeat\trepeat_bases\tdistinct_units\terror_rate_from_qualities")?;
        writeln!(s, "{}\t{}\t{}\t{}\t{}\t{}", reads, bases, called, called_bases, totals.len(), q)
    };
    if let Err(e) = write_stats() {
        die(&format!("error writing {}.rep.stats: {}", o.out, e));
    }

    // ---- summary: phases and strands of a repeat merged, most abundant first
    #[derive(Default)]
    struct Row {
        reads: u64,
        copies: u64,
        inexact: u64,
        as_named: u64,
    }
    let mut merged: BTreeMap<Vec<u8>, Row> = BTreeMap::new();
    for (k, v) in &totals {
        let canon = compile::canonical(k);
        let same_strand = compile::is_rotation(k, &canon);
        let r = merged.entry(canon).or_default();
        r.reads += v.reads;
        r.copies += v.copies;
        r.inexact += v.inexact;
        if same_strand {
            r.as_named += v.copies;
        }
    }
    let mut order: Vec<(&Vec<u8>, &Row)> = merged.iter().collect();
    order.sort_by(|a, b| (b.1.copies * b.0.len() as u64).cmp(&(a.1.copies * a.0.len() as u64)).then(a.0.cmp(b.0)));
    let write_summary = || -> io::Result<()> {
        let mut w = BufWriter::new(File::create(format!("{}.rep.summary", o.out))?);
        writeln!(w, "repeat\treverse_complement\tunit_length\treads\tcopies\tinexact_copies\tbp\tbp_per_Gb_read\tcopies_on_repeat_strand\tcopies_on_reverse_complement_strand")?;
        for (k, r) in &order {
            let bp = r.copies * k.len() as u64;
            w.write_all(k)?;
            w.write_all(b"\t")?;
            w.write_all(&compile::revcomp(k))?;
            writeln!(
                w,
                "\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{}",
                k.len(),
                r.reads,
                r.copies,
                r.inexact,
                bp,
                if bases > 0 { bp as f64 * 1e9 / bases as f64 } else { 0.0 },
                r.as_named,
                r.copies - r.as_named
            )?;
        }
        w.flush()
    };
    if let Err(e) = write_summary() {
        die(&format!("error writing {}.rep.summary: {}", o.out, e));
    }

    // ---- variant units: what lies between two copies of a repeat when it is not the repeat
    let mut vmerged: BTreeMap<(Vec<u8>, Vec<u8>, &'static str, bool), u64> = BTreeMap::new();
    for ((k, p), n) in &variants {
        let ty = seek::variant_type(p, k, o.rules);
        let (canon, v) = compile::canonical_variant(k, p, ty.at_boundary);
        *vmerged.entry((canon, v, ty.name, ty.counted)).or_insert(0) += n;
    }
    let mut vorder: Vec<(&(Vec<u8>, Vec<u8>, &'static str, bool), &u64)> = vmerged.iter().collect();
    let rank_of: HashMap<&Vec<u8>, usize> = order.iter().enumerate().map(|(i, (k, _))| (*k, i)).collect();
    vorder.sort_by(|a, b| {
        let ra = rank_of.get(&a.0 .0).copied().unwrap_or(usize::MAX);
        let rb = rank_of.get(&b.0 .0).copied().unwrap_or(usize::MAX);
        ra.cmp(&rb).then(b.1.cmp(a.1)).then(a.0.cmp(b.0))
    });
    let write_variants = || -> io::Result<()> {
        let mut w = BufWriter::new(File::create(format!("{}.rep.variants", o.out))?);
        writeln!(w, "repeat\tvariant\ttype\tcounted_as_copy\toccurrences\tper_1000_copies")?;
        for ((canon, v, ty, counted), n) in &vorder {
            let copies = merged.get(canon).map_or(0, |r| r.copies);
            w.write_all(canon)?;
            w.write_all(b"\t")?;
            w.write_all(v)?;
            writeln!(
                w,
                "\t{}\t{}\t{}\t{:.2}",
                ty,
                if *counted { "yes" } else { "no" },
                n,
                if copies > 0 { **n as f64 * 1000.0 / copies as f64 } else { 0.0 }
            )?;
        }
        w.flush()
    };
    if let Err(e) = write_variants() {
        die(&format!("error writing {}.rep.variants: {}", o.out, e));
    }
    eprintln!(
        "kseek: {} reads, {} bases; {} reads with a repeat ({} repeat bases, {} distinct units)",
        reads, bases, called, called_bases, totals.len()
    );
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() || args[0] == "-h" || args[0] == "--help" {
        print!("{}", USAGE);
        return;
    }
    if args[0] == "-V" || args[0] == "--version" {
        println!("kseek {} (k-seek version 5 rules; --v4 calls as k_seek.pl version 4)", VERSION);
        return;
    }
    match args[0].as_str() {
        "compile" => {
            if args.len() != 3 {
                die("usage: kseek compile <folder_of_rep.total_files> <output_basename>");
            }
            if let Err(e) = compile::compile(args[1].trim_end_matches('/'), &args[2]) {
                die(&format!("compile: {}", e));
            }
        }
        // testing aid: every call k_seek.pl could make for each read (see tests/compare.py)
        "outcomes" => {
            if args.len() != 2 {
                die("usage: kseek outcomes <reads.fastq[.gz]>");
            }
            let r = BufReader::with_capacity(1 << 20, open_input(&args[1]));
            let stdout = io::stdout();
            let mut w = BufWriter::new(stdout.lock());
            let mut rec: Vec<Vec<u8>> = Vec::with_capacity(4);
            for line in r.split(b'\n') {
                let mut l = line.unwrap_or_else(|e| die(&format!("error reading {}: {}", args[1], e)));
                while l.last() == Some(&b'\r') {
                    l.pop();
                }
                rec.push(l);
                if rec.len() == 4 {
                    let outs = seek::all_outcomes(&rec[1]);
                    if outs.iter().any(|o| o.is_some()) {
                        let _ = w.write_all(&rec[0]);
                        for (i, o) in outs.iter().enumerate() {
                            let _ = w.write_all(if i == 0 { b"\t" } else { b"," });
                            match o {
                                Some((k, n)) => {
                                    let _ = w.write_all(k);
                                    let _ = write!(w, "={}", n);
                                }
                                None => {
                                    let _ = w.write_all(b"none");
                                }
                            }
                        }
                        let _ = w.write_all(b"\n");
                    }
                    rec.clear();
                }
            }
            let _ = w.flush();
        }
        "seek" => {
            let mut o = Opts {
                inputs: Vec::new(),
                out: String::new(),
                threads: thread::available_parallelism().map(|n| n.get()).unwrap_or(1),
                no_rep: false,
                max_reads: u64::MAX,
                rules: seek::Rules::V5,
            };
            let mut pos: Vec<String> = Vec::new();
            let mut it = args[1..].iter();
            while let Some(a) = it.next() {
                let mut val = |name: &str| -> String {
                    it.next().cloned().unwrap_or_else(|| die(&format!("{} needs a value", name)))
                };
                match a.as_str() {
                    "-t" | "--threads" => o.threads = val(a).parse().unwrap_or_else(|_| die("--threads needs a number")),
                    "-i" | "--input" => o.inputs.push(val(a)),
                    "-o" | "--output" => o.out = val(a),
                    "--max-reads" => o.max_reads = val(a).parse().unwrap_or_else(|_| die("--max-reads needs a number")),
                    "--v4" => o.rules = seek::Rules::V4,
                    "--no-rep" => o.no_rep = true,
                    "--stats" => {} // always written since version 0.2
                    "-h" | "--help" => {
                        print!("{}", USAGE);
                        return;
                    }
                    "-" => pos.push(a.clone()),
                    s if s.starts_with('-') => die(&format!("unknown option {}", s)),
                    _ => pos.push(a.clone()),
                }
            }
            if o.inputs.is_empty() && o.out.is_empty() && pos.len() == 2 {
                o.inputs.push(pos[0].clone());
                o.out = pos[1].clone();
            } else if !pos.is_empty() || o.inputs.is_empty() || o.out.is_empty() {
                die("give either <reads> <output_basename>, or -o <output_basename> with one or more -i <reads> (kseek --help)");
            }
            if o.max_reads == 0 {
                die("--max-reads must be at least 1");
            }
            seek_cmd(o);
        }
        other => die(&format!("unknown command {} (kseek --help)", other)),
    }
}
