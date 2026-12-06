//! The k-seek version 4 repeat caller, one read at a time.
//!
//! This follows `k_seek.pl` (github.com/weikevinhc/k-seek, commit 5ac80bd) step by step, including
//! its quirks, so that the two programs call the same repeat with the same count in every read.
//! Comments marked "Perl:" name the construct being reproduced. The one intended difference: where
//! the Perl script lets its hash order (random in every run) decide between equally good repeats,
//! this code always takes the alphabetically first.

/// One called repeat: the unit as it is phased in the read, and how many tandem copies were counted.
pub struct Call<'a> {
    pub kmer: &'a [u8],
    pub count: u64,
    /// how many of `count` are not exact copies (unit with an insertion, deletion or substitution)
    pub inexact: u64,
}

/// Which of k_seek.pl's version 4 behaviours are corrected. `V4` reproduces the Perl script;
/// `V5` (the default of `kseek seek`) corrects all of them.
#[derive(Clone, Copy, PartialEq, Eq)]
pub struct Rules {
    /// The search for the unit's phase stops at the first base of the read. (Version 4 goes on
    /// to compare with the read's last base, and can end with a one-base unit and no count.)
    pub phase_fix: bool,
    /// A piece between two copies that is the unit with one base substituted counts as a copy,
    /// as pieces with an insertion or a deletion do, for units of 4 nt or more. (Version 4 means
    /// to count them, but that code never runs.) Substituted copies add to the count of the
    /// repeat that would be called without them; only a read with no call otherwise can be
    /// called because of them.
    pub substitutions: bool,
    /// Where version 4 ranks candidate units equally (and Perl's hash order decides), every
    /// choice is followed through and the call covering the most bases is kept; then the one
    /// with fewer inexact copies, the shorter unit, the alphabetically first.
    pub ties_by_bases: bool,
}

impl Rules {
    pub const V4: Rules = Rules { phase_fix: false, substitutions: false, ties_by_bases: false };
    pub const V5: Rules = Rules { phase_fix: true, substitutions: true, ties_by_bases: true };
}

/// Scratch buffers reused between reads.
#[derive(Default)]
pub struct Scratch<'a> {
    chunks: Vec<&'a [u8]>,
    pieces: Vec<&'a [u8]>,
    /// `pre[i]`: the 32 bases from position i of the current read, 2 bits each, first base in the
    /// highest bits (zero-filled past the end). Valid when `acgt` is true.
    pre: Vec<u64>,
    acgt: bool,
    keys: Vec<u64>,
    /// small hash table for "does any chunk occur twice?", emptied by raising `stamp`
    tab_key: Vec<u64>,
    tab_stamp: Vec<u32>,
    stamp: u32,
}

const TAB: usize = 256;

const IDX_BITS: u32 = 20;

impl<'a> Scratch<'a> {
    /// True if some value occurs twice in `keys` (true without looking when there are too many).
    fn any_duplicate(&mut self) -> bool {
        if self.keys.len() > TAB / 2 {
            return true;
        }
        if self.tab_key.is_empty() {
            self.tab_key.resize(TAB, 0);
            self.tab_stamp.resize(TAB, 0);
        }
        self.stamp = self.stamp.wrapping_add(1);
        if self.stamp == 0 {
            self.tab_stamp.iter_mut().for_each(|x| *x = 0);
            self.stamp = 1;
        }
        for &key in &self.keys {
            let mut h = (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 56) as usize;
            loop {
                if self.tab_stamp[h] != self.stamp {
                    self.tab_stamp[h] = self.stamp;
                    self.tab_key[h] = key;
                    break;
                }
                if self.tab_key[h] == key {
                    return true;
                }
                h = (h + 1) & (TAB - 1);
            }
        }
        false
    }

    /// Prepare for a read: packed bases if it holds only A, C, G, T (upper case) and is short
    /// enough for chunk numbers to fit beside a chunk in one integer.
    fn load(&mut self, seq: &[u8]) {
        self.acgt = seq.len() < (1usize << IDX_BITS);
        if !self.acgt {
            return;
        }
        self.pre.clear();
        self.pre.resize(seq.len() + 1, 0);
        let mut v = 0u64;
        for i in (0..seq.len()).rev() {
            let c: u64 = match seq[i] {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => {
                    self.acgt = false;
                    return;
                }
            };
            v = (c << 62) | (v >> 2);
            self.pre[i] = v;
        }
    }
}

type Hits<'a> = Vec<(&'a [u8], u64)>;

/// Decides between candidates that the algorithm ranks equally (always listed alphabetically).
/// k_seek.pl leaves these to Perl's hash order, which differs from run to run.
pub trait Ties {
    fn pick(&mut self, n: usize) -> usize;
}

/// The rule kseek uses: the alphabetically first.
pub struct First;
impl Ties for First {
    #[inline]
    fn pick(&mut self, _n: usize) -> usize {
        0
    }
}

/// Replays a recorded list of decisions and records new ones; used to walk through every
/// combination of decisions (`all_outcomes`).
#[derive(Default)]
struct Path {
    choices: Vec<(usize, usize)>,
    pos: usize,
}
impl Path {
    /// Move to the next combination of decisions after a run; false when all have been tried.
    fn advance(&mut self) -> bool {
        self.choices.truncate(self.pos);
        self.pos = 0;
        loop {
            match self.choices.last_mut() {
                None => return false,
                Some(last) if last.0 + 1 < last.1 => {
                    last.0 += 1;
                    return true;
                }
                Some(_) => {
                    self.choices.pop();
                }
            }
        }
    }
}

impl Ties for Path {
    fn pick(&mut self, n: usize) -> usize {
        if self.pos == self.choices.len() {
            self.choices.push((0, n));
        }
        self.pos += 1;
        self.choices[self.pos - 1].0
    }
}

/// Perl: %cutoff. A chunk must occur more often than this to be kept.
#[inline]
fn cutoff(k: usize) -> u64 {
    match k {
        1 => 0,
        2 => 5,
        3 => 3,
        4..=6 => 2,
        _ => 1,
    }
}

/// Perl truth of a string: false for "" and "0".
#[inline]
fn is_true(s: &[u8]) -> bool {
    !(s.is_empty() || s == b"0")
}

/// Perl: index(). Position of the first occurrence, or -1.
#[inline]
fn index(hay: &[u8], needle: &[u8]) -> isize {
    let n = needle.len();
    if n == 0 {
        return 0;
    }
    if n > hay.len() {
        return -1;
    }
    let first = needle[0];
    let last_start = hay.len() - n;
    let mut i = 0;
    while i <= last_start {
        if hay[i] == first && &hay[i..i + n] == needle {
            return i as isize;
        }
        i += 1;
    }
    -1
}

/// Perl: substr(s, off, len), with Perl's handling of negative and out-of-range offsets
/// (an undefined result compares like the empty string).
#[inline]
fn psubstr(s: &[u8], off: isize, len: usize) -> &[u8] {
    let n = s.len() as isize;
    let start = if off < 0 { n + off } else { off };
    let end = start + len as isize;
    if start > n || end < 0 {
        return &[];
    }
    let a = start.clamp(0, n) as usize;
    let b = end.clamp(0, n) as usize;
    if a >= b {
        &[]
    } else {
        &s[a..b]
    }
}

/// Perl: testoff(). True if `b` equals `a` or occurs in `a` written twice (a rotation of `a`).
fn testoff(a: &[u8], b: &[u8]) -> bool {
    if a == b {
        return true;
    }
    let mut buf = [0u8; 64];
    if a.len() * 2 > buf.len() {
        let twice = [a, a].concat();
        return index(&twice, b) >= 0;
    }
    buf[..a.len()].copy_from_slice(a);
    buf[a.len()..2 * a.len()].copy_from_slice(a);
    index(&buf[..2 * a.len()], b) >= 0
}

/// Perl: rep_identify(). Cut the read into consecutive k-long chunks, keep the chunks seen more
/// often than the cutoff, and when 2-3 remain, merge the rotations of the rarest one into it.
/// The result is sorted alphabetically.
fn rep_identify<'a, T: Ties>(seq: &'a [u8], k: usize, sc: &mut Scratch<'a>, ties: &mut T) -> Hits<'a> {
    let cut = cutoff(k);
    let mut hits: Hits<'a> = Vec::new();
    if sc.acgt && cut >= 1 && k <= 20 {
        // Fast path for reads of A, C, G, T only: each full chunk as an integer (2 bits a base),
        // whose order is the alphabetical order of the chunks, with the chunk's number in the low
        // bits. The short last chunk occurs once and is never kept (cutoff >= 1): left out.
        sc.keys.clear();
        let shift = 64 - 2 * k as u32;
        for j in 0..seq.len() / k {
            sc.keys.push(sc.pre[j * k] >> shift);
        }
        // most reads have no chunk twice at a given k: nothing to count then
        if !sc.any_duplicate() {
            return hits;
        }
        let keys = &mut sc.keys;
        for (j, v) in keys.iter_mut().enumerate() {
            *v = (*v << IDX_BITS) | j as u64;
        }
        keys.sort_unstable();
        let mut i = 0;
        while i < keys.len() {
            let mut j = i + 1;
            while j < keys.len() && keys[j] >> IDX_BITS == keys[i] >> IDX_BITS {
                j += 1;
            }
            let n = (j - i) as u64;
            if n > cut {
                let at = (keys[i] & ((1 << IDX_BITS) - 1)) as usize * k;
                hits.push((&seq[at..at + k], n));
            }
            i = j;
        }
    } else {
        let chunks = &mut sc.chunks;
        chunks.clear();
        chunks.extend(seq.chunks(k));
        chunks.sort_unstable();
        let mut i = 0;
        while i < chunks.len() {
            let mut j = i + 1;
            while j < chunks.len() && chunks[j] == chunks[i] {
                j += 1;
            }
            let n = (j - i) as u64;
            if n > cut {
                hits.push((chunks[i], n));
            }
            i = j;
        }
    }
    if hits.len() >= 2 && hits.len() <= 3 {
        // Perl: sort by count, take the first as $test. Equal counts are in hash (random) order
        // there; here the alphabetically first of the rarest is the test.
        let min = hits.iter().map(|h| h.1).min().unwrap();
        let rarest: Vec<usize> = (0..hits.len()).filter(|&i| hits[i].1 == min).collect();
        let ti = if rarest.len() > 1 { rarest[ties.pick(rarest.len())] } else { rarest[0] };
        let (test, mut total) = hits[ti];
        let mut out: Hits<'a> = Vec::with_capacity(hits.len());
        for (idx, &(kmer, n)) in hits.iter().enumerate() {
            if idx == ti {
                continue;
            }
            if testoff(test, kmer) {
                total += n;
            } else {
                out.push((kmer, n));
            }
        }
        out.push((test, total));
        out.sort_unstable();
        hits = out;
    }
    hits
}

/// Perl: internal(). If the unit is itself a tandem repeat of a shorter unit, return the shorter
/// unit and its count.
fn internal(rep: &[u8], count: u64) -> Option<(&[u8], u64)> {
    let len = rep.len();
    if rep.iter().all(|&c| c == rep[0]) {
        return Some((&rep[..1], count * len as u64));
    }
    // Perl: @prime = (1,2,3,5,7,11). 13, 17 and 19 are not listed but have no factor to try.
    if matches!(len, 1 | 2 | 3 | 5 | 7 | 11) {
        return None;
    }
    for f in 2..=len / 2 {
        if len % f == 0 && rep.chunks(f).all(|c| c == &rep[..f]) {
            return Some((&rep[..f], count * (len / f) as u64));
        }
    }
    None
}

/// Perl: degen(). Is `target` the unit with one block of bases inserted or deleted?
/// (The substitution branch of the Perl sub never runs: its loop range, 0 .. 1-length, is empty.)
fn degen(target: &[u8], kmer: &[u8]) -> bool {
    let (lt, lk) = (target.len(), kmer.len());
    if lt > lk {
        let d = lt - lk;
        (0..=lk).any(|i| target[..i] == kmer[..i] && target[i + d..] == kmer[i..])
    } else if lt < lk && lt >= 3 {
        let d = lk - lt;
        (0..=lt).any(|i| kmer[..i] == target[..i] && kmer[i + d..] == target[i..])
    } else {
        false
    }
}

/// Same length and exactly one base different.
fn one_substitution(target: &[u8], kmer: &[u8]) -> bool {
    target.len() == kmer.len() && target.iter().zip(kmer).filter(|(a, b)| a != b).count() == 1
}

/// Perl: kcount(). Re-phase the unit to its first occurrence in the read, cut the read at every
/// occurrence, and count the copies that touch another copy (plus pieces between two copies that
/// are the unit with an insertion or deletion). Returns the re-phased unit and the count.
/// Copies found by `kcount`: exact ones, pieces with an insertion or deletion, pieces with a substitution.
#[derive(Clone, Copy, Default)]
struct Copies {
    exact: u64,
    indel: u64,
    subst: u64,
}

impl Copies {
    /// what version 4 counts
    fn v4(&self) -> u64 {
        self.exact + self.indel
    }
    fn all(&self) -> u64 {
        self.exact + self.indel + self.subst
    }
}

const MIN_UNIT_FOR_SUBSTITUTION: usize = 4;

fn kcount<'a>(k0: &'a [u8], seq: &'a [u8], pieces: &mut Vec<&'a [u8]>, rules: Rules) -> (&'a [u8], Copies) {
    let mut k = k0;
    let mut sc: isize = if k.len() <= 3 {
        let mut kk = [0u8; 6];
        kk[..k.len()].copy_from_slice(k);
        kk[k.len()..2 * k.len()].copy_from_slice(k);
        index(seq, &kk[..2 * k.len()])
    } else {
        index(seq, k)
    };
    if rules.phase_fix {
        // walk the unit back, one base at a time, while the read keeps the repeat's period
        for _ in 1..k0.len() {
            if sc <= 0 || seq[sc as usize - 1] != k[k.len() - 1] {
                break;
            }
            sc -= 1;
            k = &seq[sc as usize..sc as usize + k.len()];
        }
    } else if sc != 0 {
        // Perl: foreach my $i (1..(length($k)-1)), the range fixed at loop entry. When the
        // position reaches 0 the next test reads substr(seq, -1, 1), the read's last base.
        for _ in 1..k0.len() {
            let c = psubstr(seq, sc - 1, 1);
            let last = psubstr(k, -1, 1);
            if c == last {
                k = psubstr(seq, sc - 1, k.len());
                sc -= 1;
            } else {
                break;
            }
        }
    }
    pieces.clear();
    let mut rest = seq;
    while sc != -1 {
        if k.is_empty() {
            return (k, Copies::default()); // cannot happen for reads of 20 nt or more; Perl would not return
        }
        if sc > 0 {
            let n = (sc as usize).min(rest.len());
            pieces.push(&rest[..n]);
            rest = &rest[n..];
        } else if sc == 0 {
            let n = k.len().min(rest.len());
            pieces.push(&rest[..n]);
            rest = &rest[n..];
        }
        sc = index(rest, k);
    }
    if is_true(rest) {
        pieces.push(rest);
    }
    let n = pieces.len();
    let mut c = Copies::default();
    let subst = rules.substitutions && k.len() >= MIN_UNIT_FOR_SUBSTITUTION;
    for i in 0..n {
        let prev: &[u8] = if i == 0 { b"@@" } else { pieces[i - 1] };
        let next: &[u8] = if i + 1 == n { b"%%" } else { pieces[i + 1] };
        let p = pieces[i];
        if p == k {
            if p == prev || p == next {
                c.exact += 1;
            }
        } else if prev == next {
            if degen(p, k) {
                c.indel += 1;
            } else if subst && one_substitution(p, k) {
                c.subst += 1;
            }
        }
    }
    (k, c)
}

/// The candidate with the highest value; equally high ones go to `ties`, alphabetically listed.
/// (Perl: sort { $h{$b} <=> $h{$a} } keys %h, then element 0; ties fall in hash order there.)
fn top<'a, T: Ties>(cands: &[(&'a [u8], u64)], ties: &mut T) -> Option<&'a [u8]> {
    let max = cands.iter().map(|c| c.1).max()?;
    let mut best: Vec<&'a [u8]> = cands.iter().filter(|c| c.1 == max).map(|c| c.0).collect();
    if best.len() == 1 {
        return Some(best[0]);
    }
    best.sort_unstable();
    Some(best[ties.pick(best.len())])
}

/// Call the tandem repeat of one read, as k_seek.pl does. `None`: no repeat called.
pub fn call_read<'a>(seq: &'a [u8], scratch: &mut Scratch<'a>, rules: Rules) -> Option<Call<'a>> {
    if !rules.ties_by_bases {
        return call_read_with(seq, scratch, &mut First, rules);
    }
    let mut path = Path::default();
    let mut best = call_read_with(seq, scratch, &mut path, rules);
    // almost every read has no equal-rank decision: one pass
    while path.advance() {
        let r = call_read_with(seq, scratch, &mut path, rules);
        if rank(&r) > rank(&best) {
            best = r;
        }
    }
    best
}

/// The stretches of a read that lie between two copies of its called unit and are not the unit:
/// variant units, such as TTCAGGG between copies of TTTAGGG. Stretches longer than two units are
/// left out.
pub fn between_copies<'a>(kmer: &[u8], seq: &'a [u8], out: &mut Vec<&'a [u8]>) {
    out.clear();
    let l = kmer.len();
    if l == 0 {
        return;
    }
    let mut rest = seq;
    let mut after_copy = false;
    loop {
        let i = index(rest, kmer);
        if i < 0 {
            return;
        }
        let i = i as usize;
        if i > 0 && after_copy && i <= 2 * l {
            out.push(&rest[..i]);
        }
        after_copy = true;
        rest = &rest[i + l..];
    }
}

/// How a stretch between two copies differs from the unit:
/// - substitution: the unit with one base changed;
/// - insertion: the unit with bases inserted, or just the inserted bases when they fall exactly
///   between two whole copies in this read's phase (`at_boundary`);
/// - deletion: the unit with bases missing;
/// - other: anything else (for example two changed units in a row).
/// `counted`: whether every unit involved is counted as a copy under `rules`.
pub struct VariantType {
    pub name: &'static str,
    pub counted: bool,
    pub at_boundary: bool,
}

pub fn variant_type(piece: &[u8], kmer: &[u8], rules: Rules) -> VariantType {
    let v = |name, counted, at_boundary| VariantType { name, counted, at_boundary };
    if one_substitution(piece, kmer) {
        v("substitution", rules.substitutions && kmer.len() >= MIN_UNIT_FOR_SUBSTITUTION, false)
    } else if degen(piece, kmer) {
        v(if piece.len() > kmer.len() { "insertion" } else { "deletion" }, true, false)
    } else if piece.len() < kmer.len() {
        v("insertion", true, true)
    } else {
        v("other", false, false)
    }
}

/// Order of preference between possible calls of one read (larger is better).
fn rank<'a>(c: &Option<Call<'a>>) -> (u64, std::cmp::Reverse<u64>, std::cmp::Reverse<usize>, std::cmp::Reverse<&'a [u8]>) {
    use std::cmp::Reverse;
    match c {
        None => (0, Reverse(0), Reverse(usize::MAX), Reverse(&[])),
        Some(c) => (c.count * c.kmer.len() as u64, Reverse(c.inexact), Reverse(c.kmer.len()), Reverse(c.kmer)),
    }
}

/// Every call k_seek.pl can make for this read, over all the ways its equal-rank decisions can
/// fall. One element for almost every read. For testing kseek against the Perl script.
pub fn all_outcomes(seq: &[u8]) -> Vec<Option<(Vec<u8>, u64)>> {
    let mut out: Vec<Option<(Vec<u8>, u64)>> = Vec::new();
    let mut path = Path::default();
    loop {
        let mut scratch = Scratch::default();
        let r = call_read_with(seq, &mut scratch, &mut path, Rules::V4).map(|c| (c.kmer.to_vec(), c.count));
        if !out.contains(&r) {
            out.push(r);
        }
        if !path.advance() {
            return out;
        }
    }
}

fn call_read_with<'a, T: Ties>(
    seq: &'a [u8],
    scratch: &mut Scratch<'a>,
    ties: &mut T,
    rules: Rules,
) -> Option<Call<'a>> {
    // Perl: next if length < 20 or the read ends in NNNNN
    if seq.len() < 20 || seq.ends_with(b"NNNNN") {
        return None;
    }
    scratch.load(seq);

    // ---- units of 6-11 nt (and, through internal(), the 1-5 nt units inside them)
    let mut sizes: Hits<'a> = Vec::new(); // Perl: %sizeHoH, unit -> most bases explained
    for k in (6..=11usize).rev() {
        let mut h = rep_identify(seq, k, scratch, ties);
        if h.is_empty() || h.len() > 3 {
            continue;
        }
        let mut keep = false;
        let orig = h.clone();
        for &(key, n) in &orig {
            if k as u64 * n >= 25 {
                if let Some((sub, subn)) = internal(key, n) {
                    if is_true(sub) {
                        h.retain(|e| e.0 != key);
                        match h.iter_mut().find(|e| e.0 == sub) {
                            Some(e) => e.1 = subn,
                            None => h.push((sub, subn)),
                        }
                    }
                }
                keep = true;
            }
        }
        if keep {
            for &(key, n) in &h {
                let size = n * key.len() as u64;
                match sizes.iter_mut().find(|e| e.0 == key) {
                    Some(e) => {
                        if e.1 < size {
                            e.1 = size
                        }
                    }
                    None => sizes.push((key, size)),
                }
            }
        }
    }
    // A read is called when the copies version 4 counts cover more than 50 nt. Substituted copies
    // (version 5) then add to the count. A read that reaches 50 nt only with them is called last,
    // if neither unit length gives a call without them: `fallback`.
    let mut fallback: Option<Call<'a>> = None;
    if let Some(kmer) = top(&sizes, ties) {
        let (kmer, c) = kcount(kmer, seq, &mut scratch.pieces, rules);
        if c.v4() * kmer.len() as u64 > 50 {
            return Some(Call { kmer, count: c.all(), inexact: c.indel + c.subst });
        }
        if c.all() * kmer.len() as u64 > 50 {
            fallback = Some(Call { kmer, count: c.all(), inexact: c.indel + c.subst });
        }
    }

    // ---- units of 12-20 nt, only when nothing was called above
    let mut n_k = 0usize; // Perl: keys %lengthHoH_long
    let mut cands: Hits<'a> = Vec::new();
    for k in (12..=20usize).rev() {
        let mut h = rep_identify(seq, k, scratch, ties);
        let mut keep = false;
        let orig = h.clone();
        for &(key, n) in &orig {
            if k as u64 * n >= 30 {
                let l = key.len();
                let mut kk = [0u8; 40];
                kk[..l].copy_from_slice(key);
                kk[l..2 * l].copy_from_slice(key);
                if index(seq, &kk[..2 * l]) >= 0 {
                    match internal(key, n) {
                        Some((sub, _)) if is_true(sub) => h.retain(|e| e.0 != key),
                        _ => keep = true,
                    }
                }
            }
        }
        if keep {
            n_k += 1;
            if h.len() == 1 || h.len() == 2 {
                for &(key, n) in &h {
                    cands.push((key, n * k as u64));
                }
            }
        }
    }
    if n_k == 1 || n_k == 2 {
        if let Some(kmer) = top(&cands, ties) {
            let (kmer, c) = kcount(kmer, seq, &mut scratch.pieces, rules);
            if c.v4() * kmer.len() as u64 > 50 {
                return Some(Call { kmer, count: c.all(), inexact: c.indel + c.subst });
            }
            let bases = c.all() * kmer.len() as u64;
            if bases > 50 && fallback.as_ref().map_or(true, |f| bases > f.count * f.kmer.len() as u64) {
                fallback = Some(Call { kmer, count: c.all(), inexact: c.indel + c.subst });
            }
        }
    }
    fallback
}
