# Tests

Three checks that kseek works as it should. None is needed to use the program.
Replace `path/to/kseek` with `bin/kseek-linux-x86_64` or, after building, `target/release/kseek`.

## Quick check (about a second, nothing else needed)

    bash tests/demo.sh path/to/kseek

Runs kseek on six example reads (`demo.fq`) under both versions and compares the calls with the
expected ones (`demo.v4.expected`, `demo.v5.expected`). Four reads have one deletion, one has a
copy with one substituted base, and one is a clean control. It prints `as expected` for each
version and a table of the calls.

## Comparison with k_seek.pl, read by read

Needs Perl and Python 3.

    python3 tests/make_reads.py 200000 1 > reads.fastq
    python3 tests/compare.py reads.fastq legacy/k_seek.pl path/to/kseek workdir 4

`make_reads.py N SEED` writes N simulated reads: tandem repeats of many unit lengths and phases,
with and without errors, and reads that are awkward on purpose. `compare.py` runs k_seek.pl
several times (here 4) and `kseek seek --v4` once, and checks every read. k_seek.pl can give
different calls for the same read in different runs; the test passes when every call it makes is
one that `--v4` allows. It takes a few minutes, nearly all of it in the Perl runs.

## What changed between two runs

    python3 tests/diff_calls.py old.rep new.rep

Given the `.rep` files of two runs on the same reads (for example `--v4` and the default), it
counts the reads that are newly called, no longer called, gain or lose copies, or change repeat,
and prints an example of each.
