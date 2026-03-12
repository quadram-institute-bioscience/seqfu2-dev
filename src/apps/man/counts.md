# SeqFu Counts - Help

## Introduction

`seqfu counts` counts records in FASTA/FASTQ files and is aware of paired-end
inputs. By default it merges `R1` and `R2` files into a single row when they
belong to the same sample and have matching counts.

It can also print one line per file, sort output in multiple ways, and open
results in an interactive table.

## Synopsis

Usage:
  counts [options] [<inputfile> ...]
  counts --full-help

Count FASTA/FASTQ records, pairing R1/R2 files when possible.
If no files are provided, reads from standard input.

## Options

### Path labeling

- `-a, --abs-path` print absolute paths (alias: `--abspath`)
- `-b, --basename` print basenames only

These options are mutually exclusive.

### Pair detection

- `-u, --unpaired` print one row per file instead of pairing R1/R2
- `--unpair` alias for `--unpaired`
- `-f, --for-tag TAG` forward tag used to detect R1 (default: `auto`)
- `-r, --rev-tag TAG` reverse tag used to detect R2 (default: `auto`)

Default `auto` tags look for common Illumina patterns:

- R1: `_R1_`, `_R1.`, `_1.`
- R2: `_R2_`, `_R2.`, `_2.`

### Sorting

- `-s, --sort-by MODE` sort mode: `input`, `name`, `counts`, `none`
- `--sort MODE` alias for `--sort-by`
- `-R, --reverse-sort` reverse selected sort
- `--reverse` alias for `--reverse-sort`

### Output mode

- `-V, --tab-viewer` open interactive table view (TUI)
- `--interactive-table` alias for `--tab-viewer`

### Runtime

- `-T, --threads INT` worker threads (default: build thread pool size)

Parallel processing is enabled only when:

- more than one file is provided
- `--threads` is greater than `1`
- input does not include `-` (STDIN)

### Diagnostics

- `-v, --verbose` verbose output
- `-h, --help` show short help
- `--full-help` open this extended help in an interactive viewer

## Output format

`counts` prints three tab-separated columns:

```text
File    Reads    Type
```

`Type` can include:

- `Paired` (merged R1/R2 with matching counts)
- `Paired:R2` (unpaired mode, reverse file)
- `SE` (single-end or unmatched forward file)
- `<Error:...>` entries for mismatches or read failures

## Examples

Count paired files (default merged output):

```bash
seqfu counts sample_R1.fastq.gz sample_R2.fastq.gz
```

Print one row per input file:

```bash
seqfu counts --unpaired sample_R1.fastq.gz sample_R2.fastq.gz
```

Sort by counts and print basenames:

```bash
seqfu counts -u -b --sort-by counts *.fastq.gz
```

Use custom R1/R2 tags:

```bash
seqfu counts --for-tag ".fwd." --rev-tag ".rev." custom.fwd.fastq
```
