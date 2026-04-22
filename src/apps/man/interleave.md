# SeqFu Interleave - Help

## Introduction

`seqfu interleave` merges paired-end FASTQ files into one interleaved stream:

`R1_1, R2_1, R1_2, R2_2, ...`

It uses `readfx` paired readers for robust synchronized streaming and can write
to stdout, plain files, or gzip-compressed output.

## Synopsis

Usage:

```text
seqfu interleave [options] -1 <read1> [-2 <read2>]
seqfu interleave [options] <read1> [<read2>]
```

If `<read2>` is omitted, it is inferred from `<read1>` using default patterns:

- `_R1.` -> `_R2.`
- `_R1_` -> `_R2_`
- `_R1-` -> `_R2-`
- `_1.`  -> `_2.`
- `_1_`  -> `_2_`
- `_1-`  -> `_2-`

You can override this with `--for-tag` and `--rev-tag`.

## Options

Input:

- `-1, --read1 FILE` Forward reads (R1)
- `-2, --read2 FILE` Reverse reads (R2)
- `-f, --for-tag TAG` Tag identifying R1 in filename (`auto` by default)
- `-r, --rev-tag TAG` Tag identifying R2 in filename (`auto` by default)

Output:

- `-o, --output FILE` Write to file instead of stdout
  if `FILE` ends with `.gz`, output is gzip-compressed

Validation:

- `-c, --check` Check paired record names (`readFQPair` always checks pair counts)

Read naming:

- `-p, --prefix STRING` Rename each pair as `STRING + SEP + pair_number`
- `--sep STRING` Separator for `--prefix` (default: `_`)
- `-s, --strip-comments` Remove comments in output headers

Diagnostics:

- `-v, --verbose` Verbose logging to stderr
- `--full-help` Open this page in the interactive viewer
- `-h, --help` Show short help

## Output behavior

- Without `-o`, interleaved records are printed to stdout.
- With `-o out.fastq`, records are written to `out.fastq`.
- With `-o out.fastq.gz`, records are gzip-compressed automatically.

If input is empty and `-o` is used, an empty output file is still created.

## Examples

Interleave two explicit files:

```bash
seqfu interleave reads_R1.fastq.gz reads_R2.fastq.gz > interleaved.fastq
```

Interleave with auto-inferred R2 and gzip output:

```bash
seqfu interleave -1 sample_R1.fastq.gz -o sample.interleaved.fastq.gz
```

Use custom tags for inference:

```bash
seqfu interleave -1 sample.fwd.fastq --for-tag ".fwd." --rev-tag ".rev."
```

Rename output read headers by pair index:

```bash
seqfu interleave -1 R1.fq -2 R2.fq -p pair --sep "."
```

This produces names `pair.1`, `pair.1`, `pair.2`, `pair.2`, ...

Enable strict name checks:

```bash
seqfu interleave -1 R1.fq -2 R2.fq --check -o out.fq
```
