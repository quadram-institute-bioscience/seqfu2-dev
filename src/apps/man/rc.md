# SeqFu RC - Help

## Introduction

`seqfu rc` reverses or reverse-complements nucleotide sequences.

It accepts FASTA/FASTQ files, standard input, and literal nucleotide strings
passed directly on the command line. When processing FASTQ, quality strings are
reversed along with the sequence.

## Synopsis

Usage:
  rc [options] [<strings-or-files> ...]
  rc --full-help

Reverse-complement FASTA/FASTQ records or literal nucleotide strings.
If no inputs are provided, reads FASTA/FASTQ from standard input.

## Options

### Input and naming

- `-s, --seq-name NAME` sequence name prefix used for literal strings when more
  than one positional input is provided (default: `dna`)

### Transformation

- `-r, --only-rev` reverse only; do not complement

### Output

- `--strip-comments` remove FASTA/FASTQ comments from output headers

### Diagnostics

- `-v, --verbose` verbose output
- `-h, --help` show short help
- `--full-help` open this extended markdown help in the interactive viewer

## Behavior notes

- A single literal string is printed as a plain transformed sequence
- Multiple literal strings are emitted as FASTA records using `--seq-name`
- Standard input is interpreted as FASTA/FASTQ, not as a naked string

## Examples

Reverse-complement a literal sequence:

```bash
seqfu rc ACGTN
```

Reverse only:

```bash
seqfu rc --only-rev ACGTN
```

Process a FASTQ file:

```bash
seqfu rc reads.fastq.gz > reads.rc.fastq
```

Remove comments from output headers:

```bash
seqfu rc --strip-comments reads.fasta > reads.clean.rc.fasta
```
