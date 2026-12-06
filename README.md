# k-seek

Version 5. De novo identification and quantification of satellite DNA from short reads: finds
reads made of a tandem repeat (unit of 1-20 nt) and counts the copies, without a reference genome.

Version 5 is written in Rust (the program is called `kseek`). Version 4, the Perl scripts
`k_seek.pl` and `k_compiler.pl`, is kept in `legacy/` with its README. Method and first use:
Wei, Grenier, Barbash & Clark (2014) PNAS 111:18793, https://doi.org/10.1073/pnas.1421951112.

## Use

    kseek seek reads.fastq sample                 # same two arguments as k_seek.pl
    kseek seek -t 8 -o sample -i R1.fastq.gz -i R2.fastq.gz   # both files of one paired-end library
    kseek compile folder_of_rep.total_files out   # same as k_compiler.pl

Every read is examined on its own; pairing is not used. Files given with `-i` are read one after
the other and counted together as one sample, so give the forward and reverse files of a library
together, and run different samples or replicates separately (then combine them with `compile`).

`seek` writes

- `sample.rep`: each read with a repeat (its 4 FASTQ lines) plus a 5th line, `unit=copies`;
- `sample.rep.total`: copies summed per unit as phased in the reads (`unit<TAB>copies`);
- `sample.rep.summary`: one line per repeat, all phases and both strands merged, most abundant
  first: reads, copies, inexact copies, bp, bp per Gb of reads read, copies by strand;
- `sample.rep.variants`: the variant units found between copies of each repeat (for example
  TTCAGGG between two TTTAGGG): type, occurrences, occurrences per 1,000 copies;
- `sample.rep.stats`: reads and bases read, reads and bases called, and the mean error probability
  per base that the reads' quality lines state (Phred+33), a measure of library quality.

The first two are k_seek.pl's files. In `.rep.summary` and `.rep.variants` a repeat is named by
the alphabetically first of its phases and reverse complements (TTTAGGG is AAACCCT), as
k_compiler.pl names its columns, and variants are spelled in that phase and strand.

`compile` writes `out.rep.compiled`: one row per `.rep.total` file in the folder, one column per
repeat, with all phases and both strands of a repeat summed (AAC, ACA, CAA, GTT, ... are one
column), and the total repeat bases in the last column.

Options of `seek` that the Perl script does not have:

| Option | Effect |
|---|---|
| `-t N` | worker threads (default: all cores); the output does not depend on it |
| `-i FILE` (repeatable), `-o BASE` | several input files, read one after the other |
| gzip input, `-` | `.gz` files are read directly; `-` is standard input |
| `--no-rep` | no `.rep` file (it holds every repeat read, so it can be large) |
| `--v4` | call repeats exactly as k_seek.pl version 4 |
| `--max-reads N` | stop after N reads |

## Install

A binary for Linux x86-64 is in `bin/kseek-linux-x86_64` (needs glibc 2.17 or newer, so it runs
on CentOS/RHEL 7 and later). Or build it: with Rust installed (https://rustup.rs, or
`conda install -c conda-forge rust`),

    cargo build --release        # the program is target/release/kseek

## Changes from k_seek.pl version 4

Two ways of calling repeats:

- **version 5** (default): version 4 with three errors corrected (table below; details in
  `CHANGELOG.md`);
- **`--v4`**: exactly as `k_seek.pl` version 4, for comparison with earlier k-seek results.

| | Version 4 (`k_seek.pl`, `--v4`) | Version 5 (default) |
|---|---|---|
| 1 | Some reads with a deletion are not reported, or are called as a mononucleotide repeat | Called as the repeat they are |
| 2 | A copy with one substituted base is never counted | Counted, for units of 4 nt or more |
| 3 | Equally ranked candidates are chosen at random, so two runs on one file can differ | The same answer in every run |

Version 5 therefore counts more copies than version 4, more so for longer repeat units. In tests
on real reads it counted about 3 to 4% more repeat bases overall and about 10% more copies of
5 and 6 nt units, while differences between libraries changed little. **Do not mix counts from
the two versions**: to compare with results made by k_seek.pl, run both sets with `--v4`, or
re-run the older reads with version 5.

## Speed

400,000 reads of 150 nt on a 2-core machine: k_seek.pl 48 s; kseek 0.75 s on one thread (about
60 times faster) and 0.43 s on two, in either version. With gzip input, decompression (one
thread) sets the pace beyond a few worker threads.

## Not ported

The `TRF_*.pl` scripts (post-processing of Tandem Repeats Finder output). They are in `legacy/`
and work as before.

## Citation

Wei KH-C, Grenier JK, Barbash DA, Clark AG (2014) Correlated variation and population
differentiation in satellite DNA abundance among lines of *Drosophila melanogaster*.
PNAS 111:18793-18798. https://doi.org/10.1073/pnas.1421951112
