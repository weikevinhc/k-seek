#!/usr/bin/env python3
"""Simulated reads for comparing kseek with k_seek.pl: tandem repeats of many unit lengths and
phases, with and without errors, flanks, mixtures, Ns and odd lengths.
usage: make_reads.py N SEED > reads.fastq"""
import random, sys

n, seed = int(sys.argv[1]), int(sys.argv[2])
rnd = random.Random(seed)
B = "ACGT"
KNOWN = ["TTTAGGG", "TTAGGG", "TTTCGGG", "TTCAGGG", "TTTGGGG", "TTTTAGGG", "CTCGGTTATGGG", "TTTTTTAGGG",
         "AATAT", "AAGAG", "AACATAGAAT", "AATAACATAG", "AC", "A", "AAT", "ACAG", "TTAGG", "TTTCAGG", "TTTCGG"]


def unit():
    r = rnd.random()
    if r < 0.25:
        return rnd.choice(KNOWN)
    L = rnd.choice([1, 2, 3, 4, 5, 6, 7, 7, 8, 9, 10, 10, 11, 12, 12, 13, 14, 15, 16, 17, 18, 19, 20, 21, 22])
    alpha = B if rnd.random() < 0.7 else rnd.sample(B, 2)
    u = "".join(rnd.choice(alpha) for _ in range(L))
    if rnd.random() < 0.1 and L >= 2:               # unit with internal periodicity
        s = "".join(rnd.choice(B) for _ in range(rnd.choice([1, 2, 3, 4, 5, 6])))
        u = (s * 22)[:L]
    return u


def rand(L):
    return "".join(rnd.choice(B) for _ in range(L))


def mutate(s, rate):
    out = []
    for c in s:
        r = rnd.random()
        if r < rate / 3:
            out.append(rnd.choice(B))                # substitution
        elif r < 2 * rate / 3:
            out.append(c + rand(rnd.choice([1, 1, 1, 2, 3])))  # insertion
        elif r < rate:
            pass                                     # deletion
        else:
            out.append(c)
    return "".join(out)


def tandem(u, L):
    ph = rnd.randrange(len(u))
    return ((u * (L // len(u) + 3))[ph:])[:L]


def read():
    L = rnd.choice([100, 100, 100, 150, 150, 125, 250, 76, 51, 36, 20, 19, 25, rnd.randint(15, 260)])
    r = rnd.random()
    if r < 0.30:
        s = tandem(unit(), L)
    elif r < 0.50:
        s = mutate(tandem(unit(), L), rnd.choice([0.005, 0.01, 0.02, 0.05]))[:L]
    elif r < 0.65:
        a = rnd.randint(0, L // 2)
        b = rnd.randint(0, L // 2) if rnd.random() < 0.5 else 0
        core = tandem(unit(), max(1, L - a - b))
        if rnd.random() < 0.4:
            core = mutate(core, 0.01)
        s = (rand(a) + core + rand(b))[:L]
    elif r < 0.75:
        a = rnd.randint(1, L - 1)
        s = tandem(unit(), a) + tandem(unit(), L - a)
    elif r < 0.80:                                   # a few bases, then a repeat: exercises re-phasing
        u = unit()
        s = (rand(rnd.randint(1, 3)) + mutate(u, 0.2) + tandem(u, L))[:L]
    elif r < 0.85:
        s = tandem(unit(), L)
        k = rnd.randint(1, 8)
        if rnd.random() < 0.5:
            s = s[:-k] + "N" * k
        else:
            p = rnd.randrange(len(s))
            s = s[:p] + "N" * k + s[p + k:]
    elif r < 0.88:
        s = "".join(rnd.choice("AT" if rnd.random() < 0.5 else "ACGTN") for _ in range(L))
    else:
        s = rand(L)
    return s if s else "A"


for i in range(n):
    s = read()
    sep = "\r\n" if i % 997 == 0 else "\n"
    sys.stdout.write(f"@r{i}{sep}{s}{sep}+{sep}{'I' * len(s)}{sep}")
