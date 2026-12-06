# Changes

## Version 5 (kseek 0.3.0)

The first version in Rust. With `--v4` it calls repeats exactly as `k_seek.pl` version 4; by
default it corrects three errors of version 4.

### Corrections to repeat calling

| | Version 4 (`k_seek.pl`, `--v4`) | Version 5 |
|---|---|---|
| 1 | The search for the unit's phase can run past the start of the read and compare with the read's last base. The read is then lost, or called as a mononucleotide repeat: (TTAGGG)2 CAT (TTAGGG)14 is not called if it ends in G; a read of (TATTTAAATAT)n was called T=72 | The search stops at the first base |
| 2 | A unit with one substituted base is never counted (the test for it never runs): TTTAGGG x 6, TTTAGCG, TTTAGGG x 7 gives 13 | Counted when it lies between two copies and the unit is 4 nt or more: 14 |
| 3 | Candidates ranked equally are decided by Perl's hash order, random in every run: the same read can be called as different repeats, or not called | Every choice is followed through; the call covering the most bases is kept, then the one with fewer inexact copies, then the shorter unit, then the alphabetically first |

Where the errors are in `legacy/k_seek.pl`:

1. lines 319-327: `substr($seq_copy, $string_counter - 1, 1)` is read at position -1 once the
   counter has reached 0, which in Perl is the last base of the read;
2. line 279: `foreach (0 .. (1 - length($kmer2)))` is an empty range for any unit longer than
   1 nt, so the substitution test is never entered;
3. for example lines 96 and 102: `sort {...} keys %hash` followed by `$sorted[0]` leaves ties in
   hash order, which Perl has randomised per process since 5.18.

Choices made in version 5:

- substituted copies add to the count of the repeat that is called without them and do not
  change which repeat that is (a read reaching 50 nt only with them is called if nothing else
  is);
- units under 4 nt get no substitution rule.

Not changed: a repeat must cover more than 50 nt of a read; reads under 20 nt or ending in NNNNN
are skipped; units of 12-20 nt are looked for only when no shorter unit is called; one read,
one repeat.

### New

- About 60 times faster than `k_seek.pl` on one thread; worker threads (`-t`), with output that
  does not depend on their number.
- gzip input, several input files (`-i`), standard input (`-`).
- `.rep.summary`: one line per repeat with all phases and both strands merged.
- `.rep.variants`: the variant units found between copies of each repeat.
- `.rep.stats`: reads and bases read and called, and the mean error probability per base stated
  by the reads' quality lines.
- `--no-rep`, `--max-reads`.
- `kseek compile`, equivalent to `k_compiler.pl`.

## Version 4

`k_seek.pl` and `k_compiler.pl`, now in `legacy/`.
