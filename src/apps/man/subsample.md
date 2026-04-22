# SeqFu Subsample - Help

## Introduction

`seqfu subsample` randomly selects reads from FASTA or FASTQ files using a
two-pass algorithm.

In the first pass, SeqFu stores only read lengths. It then shuffles the full
list of read indices with the chosen seed and, in the second pass, streams only
the selected records to the output. This keeps memory usage proportional to the
number of reads, not the total input size.

## Synopsis

Usage:
  seqfu subsample (--bases BASES | --reads READS | --fraction FRAC | --coverage COV --genome-size SIZE) [options] [<inputfile> ...]
  seqfu subsample --full-help

If no files are provided, reads from standard input. Because subsampling needs
two passes, stdin is first copied to a temporary file and then processed twice.

*Selection mode:*
  -B, --bases BASES          Target total bases (supports `k`, `m`, `g`, `kb`, `mb`, `gb`)
  -n, --reads READS          Target number of reads
  -f, --fraction FRAC        Fraction of reads to keep, between 0 and 1
  -c, --coverage COV         Target coverage
  -g, --genome-size SIZE     Genome size for `--coverage` (supports metric suffixes)
  --seed INT                 Random seed for reproducible selection [default: 1]

*Output and naming:*
  -o, --output FILE          Write output to FILE (`.gz` for gzip compression)
  --fasta                    Force FASTA output
  --fastq                    Force FASTQ output
  -q, --fastq-qual INT       FASTQ default quality [default: 33]
  -p, --prefix STRING        Rename sequences with prefix + incremental number
  --sep STRING               Sequence name fields separator [default: _]
  -b, --basename             Prepend basename to sequence name
  -s, --strip-comments       Remove comments

*Diagnostics:*
  --quiet                    Suppress warnings
  -v, --verbose              Verbose output
  --full-help                Open this page in the interactive viewer
  -h, --help                 Show help

## Selection modes

Only one selection mode can be used at a time:

- `--reads` keeps an exact number of records, unless the file contains fewer
  reads than requested, in which case all reads are returned.
- `--fraction` keeps a fraction of the total read count.
- `--bases` keeps adding randomly chosen reads until the requested number of
  bases is reached or exceeded.
- `--coverage` converts `genome_size x coverage` into a target number of bases,
  then behaves like `--bases`.

Because reads are indivisible, `--bases` and `--coverage` can overshoot the
requested target: the last retained read may push the total beyond the exact
number of bases requested.

## Metric suffixes

`--bases` and `--genome-size` accept SI suffixes:

- `k`, `kb` = 1,000
- `m`, `mb` = 1,000,000
- `g`, `gb` = 1,000,000,000
- `t`, `tb` = 1,000,000,000,000

Decimal values are allowed, for example `4.6mb` or `0.01kb`.

## Output

By default the selected records are written to standard output. With `-o`, a
single output stream is written across all processed inputs, matching the style
used by other SeqFu commands.

If `--fasta` is used on FASTQ input, qualities are omitted. If `--fastq` is
used on FASTA input, dummy qualities are generated from `--fastq-qual`.

## Examples

Keep exactly 10,000 reads:

```bash
seqfu subsample --reads 10000 input.fastq.gz
```

Keep 10% of reads:

```bash
seqfu subsample --fraction 0.10 input.fastq.gz
```

Target 5 million bases:

```bash
seqfu subsample --bases 5mb input.fastq.gz
```

Target 30x coverage for a 4.6 Mb genome:

```bash
seqfu subsample --coverage 30 --genome-size 4.6mb input.fastq.gz
```

Convert the result to FASTA while keeping reproducibility:

```bash
seqfu subsample --reads 5000 --seed 42 --fasta input.fastq.gz > subset.fa
```

Read from stdin:

```bash
zcat input.fastq.gz | seqfu subsample --fraction 0.25
```
