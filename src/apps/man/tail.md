# SeqFu Tail - Help

## Introduction

SeqFu tail prints the last records of a FASTA or FASTQ file, gzipped or not.
You can specify the maximum number of records with *-n NUMBER*,
and also select non-consecutive records by printing one sequence every *-k SKIP_NUMBER* records.

Unlike `seqfu head`, this tool must read the **entire file** before producing output,
because the last sequences are only known once the end of the file is reached.

## Synopsis

Usage: seqfu tail [options] [<inputfile> ...]

Print the last sequences from FASTA/FASTQ files. The entire file must
be read to determine which sequences are last.

If no files are provided, reads from standard input.

*Options:*
  -n, --num NUM          Print the last NUM sequences [default: 10]
  -k, --skip SKIP        Print one sequence every SKIP (0 to disable) [default: 0]
  -p, --prefix STRING    Rename sequences with prefix + incremental number
  -s, --strip-comments   Remove comments
  -b, --basename         Prepend basename to sequence name
  -v, --verbose          Verbose output
  -h, --help             Show this help

*Output:*
  -o, --output FILE      Write output to FILE (.gz extension for gzip compression)
  --fasta                Force FASTA output
  --fastq                Force FASTQ output
  --sep STRING           Sequence name fields separator [default: _]
  -q, --fastq-qual INT   FASTQ default quality [default: 33]

## Input

Can be one or more files, or standard input (STDIN) by default.
Files can be gzipped (`.gz`) and will be decompressed automatically.

Because the whole file is consumed before printing, `seqfu tail` is not suitable
for use with infinite or very large streams where memory is a concern.

## Output

By default `seqfu tail` will print its output to the standard output (STDOUT), but with
*-o OUTFILE* you can write to a file. If the specified filename ends with '.gz', it will
produce a compressed file.

If using the tool with multiple files (e.g. to select the last 10 sequences from a set
of files) the output might contain duplicate record names.
One fix is to prepend the basename with *-b* (or *--basename*).

## How it works

`seqfu tail` uses a sliding window (deque) of size *NUM* to keep track of the last
sequences seen while reading the file. When *--skip* is active, only every SKIP-th
sequence enters the window. This approach uses O(NUM) memory regardless of file size.

## The --skip option

When *--skip K* is set, only every K-th sequence is considered a candidate.
The window of *NUM* sequences is then filled from those candidates.

For example, with `-n 5 -k 10`, the tool collects every 10th sequence from the file
and keeps the last 5 of those. This means the output sequences are taken from positions
near the end of the file, spaced 10 apart.

## Examples

To print the last 10 sequences from a file (default):

```
seqfu tail input.fastq
```

To print the last 100 sequences from a file:

```
seqfu tail -n 100 input.fastq
```

To print the last 100 sequences, selecting one every 50 sequences:

```
seqfu tail -n 100 -k 50 input.fastq
```

To select the last 5 sequences from each of multiple files, prepending the filename:

```
seqfu tail -n 5 -b sample1.fq.gz sample2.fq.gz
```

To save the last 1000 sequences to a compressed file:

```
seqfu tail -n 1000 -o last1000.fastq.gz input.fastq.gz
```

To rename sequences with a custom prefix:

```
seqfu tail -n 50 -p "read" input.fasta
```

This will produce sequences named `read_1`, `read_2`, ..., `read_50`,
where `read_1` is the earliest of the selected sequences.

To use a different separator (e.g. `.`):

```
seqfu tail -n 50 -p "read" --sep "." input.fasta
```

This will produce sequences named `read.1`, `read.2`, ..., `read.50`.

To convert FASTQ to FASTA while selecting the last 10 sequences:

```
seqfu tail --fasta input.fastq
```

To combine with `seqfu head` to extract a middle slice of a file:

```
seqfu head -n 200 input.fastq | seqfu tail -n 100
```

This prints sequences 101–200 from the file.
