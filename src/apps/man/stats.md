# SeqFu Stats - Help

## Introduction

`seqfu stats` reports sequence-length statistics for FASTA/FASTQ files:
number of records, total bases, average length, Nx metrics (`N50`, `N75`,
`N90`), `auN`, min/max length, and optional `%GC` and contig-index columns
(`L50`, `L75`, `L90`).

It is intended for quick QC summaries across one or more files and supports
tabular, Markdown, JSON, and interactive table outputs.

## Synopsis

Usage:
  stats [options] [<inputfile> ...]
  stats --full-help

Compute FASTA/FASTQ sequence-length statistics.
If no files are provided, reads from standard input.

## Options

### Path labeling

- `-a, --abs-path` print absolute paths (alias: `--abspath`)
- `-b, --basename` print only basenames

These options are mutually exclusive.

### Output mode

- `-n, --nice` print an aligned terminal table
- `--markdown` print a Markdown table
- `-j, --json` print JSON
- `-V, --tab-viewer` open interactive table view (TUI)
- `--interactive-table` alias for `--tab-viewer`

`--nice`, `--markdown`, `--json`, and `--tab-viewer` are mutually exclusive.

### Output content

- `--gc` add GC ratio (`%GC`, excluding Ns)
- `--index` add contig index columns (`L50`, `L75`, `L90`)
- `--precision INT` decimal places (default: `2`)
- `--noheader` suppress header in TSV/CSV output

### Delimited output

- `--csv` use comma separator instead of tab
- `-t, --thousands` add thousands separators (TSV/nice output)
- `--multiqc FILE` write MultiQC-compatible table to `FILE`

### Sorting

- `-s, --sort-by KEY` sort by one key (default: `none`)
- `-r, --reverse` reverse sort order

Accepted `KEY` values:

- `none`
- `filename`
- `count` / `counts`
- `sum` / `tot`
- `avg`
- `min`
- `max`
- `n50`
- `n75`
- `n90`
- `aun`

Default order is ascending for `filename`, descending for numeric keys.

### Runtime

- `-T, --threads INT` number of worker threads (default: build thread pool size)

Parallel processing is enabled only when:

- `--threads` is greater than `1`
- more than one input file is provided
- input does not include `-` (STDIN)

### Diagnostics

- `-v, --verbose` verbose messages
- `-h, --help` show short help
- `--full-help` open this extended help in an interactive viewer

## Output columns

Default TSV/CSV columns:

```
File  #Seq  Total bp  Avg  N50  N75  N90  auN  Min  Max
```

Optional columns:

- with `--gc`: `%GC`
- with `--index`: `L50`, `L75`, `L90`

## Output modes

### TSV/CSV (default)

Machine-readable output for scripts and pipelines.

Examples:

```bash
seqfu stats reads.fastq.gz
seqfu stats --csv --gc --index samples/*.fa
```

### Nice table (`--nice`)

Human-friendly aligned terminal table.

```bash
seqfu stats --nice --gc sample1.fq.gz sample2.fq.gz
```

### JSON (`--json`)

Structured output for downstream tools.

```bash
seqfu stats --json sample.fastq.gz
```

### Markdown (`--markdown`)

Markdown table output is useful for reports, notebooks, and README snippets.

```bash
seqfu stats --markdown sample.fastq.gz
```

### Interactive TUI (`--tab-viewer`)

Interactive table viewer for sorting/filtering/exporting results.

```bash
seqfu stats --tab-viewer *.fastq.gz
```

## Examples

Basic report:

```bash
seqfu stats reads.fastq.gz
```

Use basenames, GC and index columns, sorted by total bases:

```bash
seqfu stats -b --gc --index --sort-by tot sampleA.fa sampleB.fa
```

Reverse sort order:

```bash
seqfu stats --sort-by n50 --reverse *.fasta
```

Parallel run over multiple files:

```bash
seqfu stats -T 8 *.fastq.gz
```

Generate MultiQC table:

```bash
seqfu stats --multiqc seqfu_stats_mqc.tsv *.fa.gz
```

Generate a Markdown report table:

```bash
seqfu stats --markdown -b --gc sampleA.fa sampleB.fa
```
