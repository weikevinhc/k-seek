#!/usr/bin/env python3
"""What changed between two kseek runs on the same reads (two .rep files).
usage: diff_calls.py old.rep new.rep [n_examples]"""
import sys


def calls(rep):
    d = {}
    with open(rep, "rb") as fh:
        lines = fh.read().split(b"\n")
    for i in range(0, len(lines) - 1, 5):
        u, n = lines[i + 4].rsplit(b"=", 1)
        d[lines[i]] = (u.decode(), int(n), lines[i + 1].decode())
    return d


def canon(u):
    comp = str.maketrans("ACGTacgt", "TGCAtgca")
    rots = [(u + u)[i:i + len(u)] for i in range(len(u))]
    return min(rots + [r[::-1].translate(comp) for r in rots])


a, b = calls(sys.argv[1]), calls(sys.argv[2])
nex = int(sys.argv[3]) if len(sys.argv) > 3 else 3
cat = {"same call": [], "newly called": [], "no longer called": [], "same repeat, more copies": [],
       "same repeat, fewer copies": [], "different repeat": []}
for i in set(a) | set(b):
    x, y = a.get(i), b.get(i)
    if x is None:
        cat["newly called"].append(i)
    elif y is None:
        cat["no longer called"].append(i)
    elif canon(x[0]) != canon(y[0]):
        cat["different repeat"].append(i)
    elif y[1] > x[1]:
        cat["same repeat, more copies"].append(i)
    elif y[1] < x[1]:
        cat["same repeat, fewer copies"].append(i)
    else:
        cat["same call"].append(i)
bp = lambda d: sum(len(u) * n for u, n, _ in d.values())
print(f"reads called: {len(a)} -> {len(b)}; repeat bases: {bp(a)} -> {bp(b)} ({100 * (bp(b) - bp(a)) / max(1, bp(a)):+.2f}%)")
for k, v in cat.items():
    print(f"  {k}: {len(v)}")
    if k != "same call":
        for i in sorted(v)[:nex]:
            x, y = a.get(i), b.get(i)
            print("     ", i.decode(), f"{x[0]}={x[1]}" if x else "none", "->", f"{y[0]}={y[1]}" if y else "none")
            print("       ", (x or y)[2][:110])
