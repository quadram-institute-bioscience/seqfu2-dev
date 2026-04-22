# SeqFu Deinterleave - Help

## Introduction

`seqfu deinterleave` splits an interleaved FASTQ file back into two separate
R1 and R2 files.

Input records must alternate: `R1_1, R2_1, R1_2, R2_2, ...`

## Synopsis

```text
seqfu deinterleave [options] -o <basename> [<interleaved>]
```

If `<interleaved>` is omitted, reads are taken from stdin.

Output filenames are constructed as `<basename><r1-ext>` and
`<basename><r2-ext>`. The default extensions are `_R1.fastq` and `_R2.fastq`.
If an extension ends with `.gz`, the output is gzip-compressed automatically.

## Options

Output:

- `-o, --output BASENAME` Output basename (required)
- `--r1-ext EXT` Suffix appended to basename for R1 (default: `_R1.fastq`)
- `--r2-ext EXT` Suffix appended to basename for R2 (default: `_R2.fastq`)

Validation:

- `-c, --check` Verify that consecutive record pairs share the same base name
  (strips `/1` and `/2` suffixes before comparing)

Read naming:

- `-p, --prefix STRING` Rename each pair as `STRING + SEP + pair_number`
- `--sep STRING` Separator for `--prefix` (default: `_`)
- `-s, --strip-comments` Remove comments from output headers

Diagnostics:

- `-v, --verbose` Verbose logging to stderr
- `--full-help` Open this page in the interactive viewer
- `-h, --help` Show short help

## Output behavior

- Output files are always created, even when the input is empty.
- If an extension ends with `.gz`, output is gzip-compressed transparently.
- If the input has an odd number of records, the last unpaired R1 is discarded
  with a warning.

## Examples

Split a plain interleaved file:

```bash
seqfu deinterleave -o sample interleaved.fastq
# produces sample_R1.fastq and sample_R2.fastq
```

Split and write gzip-compressed output:

```bash
seqfu deinterleave -o sample --r1-ext _R1.fastq.gz --r2-ext _R2.fastq.gz interleaved.fastq
```

Read from stdin (e.g. piped from seqfu interleave):

```bash
seqfu interleave R1.fq R2.fq | seqfu deinterleave -o round_trip
```

Use custom extensions:

```bash
seqfu deinterleave -o out --r1-ext .fwd.fq --r2-ext .rev.fq interleaved.fastq
```

Rename output read headers by pair index:

```bash
seqfu deinterleave -o sample -p read --sep "." interleaved.fastq
# produces headers read.1, read.1, read.2, read.2, ...
```

Enable strict name checks:

```bash
seqfu deinterleave -o sample --check interleaved.fastq
```
