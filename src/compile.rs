//! Port of `k_compiler.pl`: one table from the `.rep.total` files of a folder, one row per file,
//! one column per repeat, with all phases and both strands of a repeat summed.

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::io::{self, BufWriter, Write};

/// Perl: reverse + tr/ACGTacgt/TGCAtgca/ (other characters, such as N, stay as they are).
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter()
        .rev()
        .map(|&c| match c {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'a' => b't',
            b'c' => b'g',
            b'g' => b'c',
            b't' => b'a',
            o => o,
        })
        .collect()
}

/// The alphabetically first of all rotations of a unit and of their reverse complements.
pub fn canonical(kmer: &[u8]) -> Vec<u8> {
    let n = kmer.len();
    let twice = [kmer, kmer].concat();
    let mut best: Option<Vec<u8>> = None;
    for i in 0..n {
        let rot = &twice[i..i + n];
        let rc = revcomp(rot);
        for cand in [rot.to_vec(), rc] {
            if best.as_ref().map_or(true, |b| cand < *b) {
                best = Some(cand);
            }
        }
    }
    best.unwrap_or_default()
}

/// True if `a` is `b` read from another starting base (same strand).
pub fn is_rotation(a: &[u8], b: &[u8]) -> bool {
    a.len() == b.len() && (a.is_empty() || [a, a].concat().windows(b.len()).any(|w| w == b))
}

/// A variant stretch found between two copies of `unit` (as phased in a read), rewritten on the
/// strand and in the phase of the repeat's canonical name, so that the same variant from reads
/// in any phase and on either strand gets one spelling: the changed unit as a whole (a unit with
/// an insertion is written with the inserted bases in place). `at_boundary`: the stretch is only
/// the inserted bases, lying between two whole copies. When a change cannot be separated from a
/// flanking copy, both are given, with a leading '~'. Returns (canonical repeat, variant).
pub fn canonical_variant(unit: &[u8], piece: &[u8], at_boundary: bool) -> (Vec<u8>, Vec<u8>) {
    let l = unit.len();
    let canon = canonical(unit);
    let mut s = [unit, piece, unit].concat();
    let mut u = unit.to_vec();
    if !is_rotation(unit, &canon) {
        s = revcomp(&s);
        u = revcomp(unit);
    }
    let twice = [&u[..], &u[..]].concat();
    let o = (0..l).find(|&o| twice[o..o + l] == canon[..]).unwrap_or(0);
    let sub = &s[o..o + l + piece.len()];
    let mut variant = if at_boundary {
        sub.to_vec()
    } else if sub.starts_with(&canon) {
        sub[l..].to_vec()
    } else if sub.ends_with(&canon) {
        sub[..piece.len()].to_vec()
    } else {
        [b"~", sub].concat()
    };
    // inserted bases at the canonical unit boundary: always written after the unit
    if variant.len() > l && variant[0] != b'~' && variant.ends_with(&canon) {
        let d = variant.len() - l;
        variant = [&canon[..], &variant[..d]].concat();
    }
    (canon, variant)
}

fn read_total(path: &str) -> io::Result<Vec<(Vec<u8>, f64)>> {
    let data = fs::read(path)?;
    let mut rows = Vec::new();
    for line in data.split(|&c| c == b'\n') {
        let mut l = line;
        while let Some((&last, head)) = l.split_last() {
            if last == b'\r' || last == b'\n' {
                l = head;
            } else {
                break;
            }
        }
        if l.is_empty() {
            continue;
        }
        let mut f = l.split(|&c| c == b'\t');
        let kmer = f.next().unwrap_or(&[]).to_vec();
        let n: f64 = f
            .next()
            .and_then(|x| std::str::from_utf8(x).ok())
            .and_then(|x| x.trim().parse().ok())
            .unwrap_or(0.0);
        rows.push((kmer, n));
    }
    Ok(rows)
}

fn fmt_num(x: f64) -> String {
    if x.fract() == 0.0 && x.abs() < 9.0e15 {
        format!("{}", x as i64)
    } else {
        format!("{}", x)
    }
}

pub fn compile(dir: &str, out_base: &str) -> io::Result<()> {
    let mut files: Vec<String> = Vec::new();
    for e in fs::read_dir(dir)? {
        let name = e?.file_name().to_string_lossy().into_owned();
        if name.starts_with('.') {
            continue;
        }
        files.push(name);
    }
    files.sort();
    let mut reps: BTreeSet<Vec<u8>> = BTreeSet::new();
    let mut per_file: Vec<BTreeMap<Vec<u8>, f64>> = Vec::new();
    for f in &files {
        println!("{}/{}", dir, f);
        let mut m: BTreeMap<Vec<u8>, f64> = BTreeMap::new();
        for (kmer, n) in read_total(&format!("{}/{}", dir, f))? {
            let c = canonical(&kmer);
            reps.insert(c.clone());
            *m.entry(c).or_insert(0.0) += n;
        }
        per_file.push(m);
    }
    let mut out = BufWriter::new(fs::File::create(format!("{}.rep.compiled", out_base))?);
    out.write_all(b"lines")?;
    for r in &reps {
        out.write_all(b"\t")?;
        out.write_all(r)?;
        out.write_all(b"/")?;
        out.write_all(&revcomp(r))?;
    }
    out.write_all(b"\ttotal_bp\n")?;
    for (f, m) in files.iter().zip(&per_file) {
        println!("{}/{} counting", dir, f);
        write!(out, "{}\t", f)?;
        let mut total = 0.0;
        for r in &reps {
            let n = m.get(r).copied().unwrap_or(0.0);
            write!(out, "{}\t", fmt_num(n))?;
            total += n * r.len() as f64;
        }
        writeln!(out, "{}", fmt_num(total))?;
    }
    out.flush()
}
