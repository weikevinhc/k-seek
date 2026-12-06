#!/usr/bin/env python3
"""Compare kseek with the original k_seek.pl, read by read.

k_seek.pl lets Perl's hash order, which changes with every run, decide between candidates it ranks
equally, so its call for some reads differs from run to run. `kseek outcomes` lists, for each read,
every call those decisions can lead to. The test: on every read, each Perl run must give one of
the listed calls, and kseek gives the first listed (alphabetical decisions). For reads with a
single possible call this means identical output.
usage: compare.py reads.fastq k_seek.pl kseek_binary workdir [n_perl_runs]"""
import os, subprocess, sys

fq, pl, rs, wd = sys.argv[1:5]
seeds = int(sys.argv[5]) if len(sys.argv) > 5 else 6
os.makedirs(wd, exist_ok=True)


def calls(rep):
    d = {}
    with open(rep, "rb") as fh:
        lines = fh.read().split(b"\n")
    for i in range(0, len(lines) - 1, 5):
        d[lines[i]] = (lines[i + 1], lines[i + 2], lines[i + 3], lines[i + 4])
    return d


perl = []
for s in range(seeds):
    out = f"{wd}/perl{s}"
    subprocess.run(["perl", pl, fq, out], check=True, stderr=subprocess.DEVNULL)   # default: random hash order
    perl.append(calls(out + ".rep"))
subprocess.run([rs, "seek", "--v4", fq, f"{wd}/rust"], check=True, stderr=subprocess.DEVNULL)
subprocess.run([rs, "seek", "--v4", "-t", "1", "--no-rep", fq, f"{wd}/rust1"], check=True, stderr=subprocess.DEVNULL)
rust = calls(f"{wd}/rust.rep")
allowed = {}
for line in subprocess.run([rs, "outcomes", fq], check=True, capture_output=True).stdout.split(b"\n"):
    if line:
        i, o = line.split(b"\t")
        allowed[i] = o.split(b",")

ids = set(rust) | set(allowed)
for p in perl:
    ids |= set(p)
n_reads = sum(1 for _ in open(fq, "rb")) // 4
single = multi = perl_varied = bad_perl = bad_rust = 0
examples = []
for i in ids:
    al = allowed.get(i, [b"none"])
    r = rust[i][3] if i in rust else b"none"
    ps = {(p[i][3] if i in p else b"none") for p in perl}
    if len(al) == 1:
        single += 1
    else:
        multi += 1
        perl_varied += len(ps) > 1
    if r != al[0]:
        bad_rust += 1
        examples.append((i, ps, r, al))
    if not ps <= set(al):
        bad_perl += 1
        examples.append((i, ps, r, al))
    if any(i in p and i in rust and p[i][:3] != rust[i][:3] for p in perl):
        bad_rust += 1
print(f"reads {n_reads}; with a call in either program {len(ids)}")
print(f"  one possible call: {single}; several possible calls (Perl decides by hash order): {multi}, "
      f"of which the {seeds} Perl runs disagreed on {perl_varied}")
print(f"  Perl call not among the possible calls: {bad_perl}; kseek call not the first possible call: {bad_rust}")
tot = [open(f"{wd}/perl{s}.rep.total", "rb").read() for s in range(seeds)]
print(f"  .rep.total identical across the {seeds} Perl runs: {len(set(tot)) == 1}; "
      f"kseek .rep.total identical to a Perl run: {open(f'{wd}/rust.rep.total', 'rb').read() in tot}; "
      f"kseek 1 thread = all threads: {open(f'{wd}/rust.rep.total', 'rb').read() == open(f'{wd}/rust1.rep.total', 'rb').read()}")
for i, ps, r, al in examples[:8]:
    print("DIFF", i.decode(), "perl:", {p.decode() for p in ps}, "kseek:", r.decode(), "possible:", [a.decode() for a in al])
sys.exit(1 if bad_perl or bad_rust else 0)
