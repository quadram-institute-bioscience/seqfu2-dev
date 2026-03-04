# SeqFu Head - Help

## Introduction

SeqFu head can be used to print the first records of a FASTA or FASTQ file, gzipped or not.
You can specify the maximum number of records with *-n NUMBER*,
and also select non consecutive records by printing one sequence every *-k SKIP_NUMBER* records.

## Synopsis


Usage: seqfu head [options] [<inputfile> ...]

Select a number of sequences from the beginning of a file, optionally
subsampling by printing one every SKIP sequences (for example, to print
100 reads selecting one every 10, use: -n 100 -k 10).

If no files are provided, reads from standard input.

*Options:*
  -n, --num NUM          Print the first NUM sequences [default: 10]
  -k, --skip SKIP        Print one sequence every SKIP (0 to disable) [default: 0]
  -p, --prefix STRING    Rename sequences with prefix + incremental number
  -s, --strip-comments   Remove comments
  -b, --basename         Prepend basename to sequence name
  -v, --verbose          Verbose output
  --print-last           Print the name of the last sequence to STDERR (Last:NAME)
  --fatal                Exit with error if fewer than NUM sequences are found
  --quiet                Don't print warnings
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

## Output

By default `seqfu head` will print its output to the standard output (STDOUT), but with
*-o OUTFILE* you can print to a file. If the specified filename ends with '.gz', it will
produce a compressed file.

If using the tool with multiple files (e.g. to select the first 10 sequences from a set
of files) the output might contain duplicate record names.
One fix is to prepend the basename with *-b* (or *--basename*).

## When there are fewer reads than requested

If a file contains fewer sequences than requested with *-n*, `seqfu head` will print all
available sequences and emit a warning to STDERR:

```
WARNING: Printed fewer sequences (X/N) than requested for FILENAME. Try reducing --skip.
```

This warning can be suppressed with *--quiet*.

If you want the program to exit with a non-zero error code when fewer sequences than
requested are found, use *--fatal*. This is useful in pipelines where you need to
guarantee a minimum number of sequences.

Note that when using *--skip*, the number of sequences that can be printed is reduced
because only one in every SKIP records is selected. For example, requesting 100 sequences
with `--skip 10` requires at least 1000 records in the input.

## Examples

To print the first 10 sequences from a file (default):

```
seqfu head input.fastq
```

To print the first 100 sequences from a file:

```
seqfu head -n 100 input.fastq
```

To print 100 sequences, selecting one every 50 sequences of a file:

```
seqfu head -n 100 -k 50 input.fastq
```

To select the first 5 sequences from each of multiple files, prepending the filename:

```
seqfu head -n 5 -b sample1.fq.gz sample2.fq.gz
```

To save the first 1000 sequences to a compressed file:

```
seqfu head -n 1000 -o top1000.fastq.gz input.fastq.gz
```

To rename sequences with a custom prefix:

```
seqfu head -n 50 -p "read" input.fasta
```

This will produce sequences named `read_1`, `read_2`, ..., `read_50`.

To use a different separator (e.g. `.`):

```
seqfu head -n 50 -p "read" --sep "." input.fasta
```

This will produce sequences named `read.1`, `read.2`, ..., `read.50`.

To convert FASTQ to FASTA while selecting the first 10 sequences:

```
seqfu head --fasta input.fastq
```

To exit with an error if fewer than 1000 sequences are available:

```
seqfu head -n 1000 --fatal input.fastq
```

To check the name of the last printed sequence (useful in pipelines):

```
seqfu head -n 100 input.fastq 2>&1 | grep "^Last:"
```

When using *--print-last*, the last sequence name is printed to STDERR as `Last:SEQNAME`.
