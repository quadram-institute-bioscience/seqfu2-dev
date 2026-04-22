# SeqFu Tabcheck - Help

## Introduction

`seqfu tabcheck` validates TSV/CSV-like tables and can also profile columns to
help inspect metadata sheets, feature tables, sample manifests, and similar
research files.

It supports plain text and gzip-compressed input, automatic separator
detection, explicit header handling, JSON output, and both input-table and
report-table interactive views.

## Synopsis

Usage:
  tabcheck [options] [<inputfile> ...]
  tabcheck --inspect [options] [<inputfile> ...]
  tabcheck --full-help

Validate TSV/CSV-like tables and optionally profile column content.
If no files are provided, reads from standard input.

## Options

### Input parsing

- `-s, --separator SEP` field separator:
  `auto`, `tab`, `comma`, `semicolon`, `pipe`, `space`, or a single character
- `--comment CHAR` ignore lines starting with `CHAR` after leading whitespace
- `--header MODE` header handling: `auto`, `present`, `absent`
- `--skip-empty-rows` ignore completely empty rows
- `--keep-empty-rows` treat empty rows as data rows

Auto separator detection currently tries tab, comma, semicolon, and pipe.

### Validation rules

- `--min-cols INT` minimum allowed number of columns
- `--expect-cols INT` require exactly `INT` columns
- `--check-unique-header` fail if header names are duplicated
- `--allow-ragged` allow inconsistent row widths and report a warning instead
  of an error

### Profiling and inspection

- `-i, --inspect` report per-column profile for valid files
- `--profile` alias for `--inspect`
- `--top-values INT` number of most frequent values to report per column
- `--max-profile-rows INT` limit rows used for profiling (`0` = all rows)

Column profiles report:

- inferred type (`int`, `float`, `bool`, `date`, `string`, `mixed`, `empty`)
- non-empty and empty counts
- unique-value count
- most frequent values
- minimum and maximum observed field width

### Output mode

- `-H, --header-line` print header line in TSV mode
- `-n, --nice` print aligned terminal table
- `-V, --tab-view, --tab-viewer` open the parsed input table in an interactive
  viewer
- `--interactive-table` alias for `--tab-view`
- `--view-report` open the generated summary/profile table in an interactive
  viewer
- `-j, --json` print JSON
- `-b, --basename` print basenames only
- `-a, --abspath` print absolute paths

`--tab-view` requires exactly one input file.

`--nice`, `--json`, `--tab-view`, and `--view-report` are mutually exclusive in
the expected combinations.

### Diagnostics

- `-v, --verbose` verbose output
- `-h, --help` show short help
- `--full-help` open this markdown help in the interactive viewer

## Output tables

### Summary mode

Default output is one row per input file with:

```text
File  Status  Separator  Header  Columns  Rows  FirstBadLine  Reason
```

### Inspect mode

With `--inspect`, output becomes one row per column:

```text
File  ColID  ColName  Type  NonEmpty  Empty  Unique  TopValues  MinLen  MaxLen
```

## Interactive viewing

### View the input table

Use `--tab-view` when you want to inspect the parsed input table itself. This
mode is intended for a single file at a time.

```bash
seqfu tabcheck --tab-view metadata.tsv
```

### View the generated report

Use `--view-report` to open the summary or inspect output in the interactive
viewer.

```bash
seqfu tabcheck --inspect --view-report metadata.tsv
```

## Examples

Validate a TSV file:

```bash
seqfu tabcheck samples.tsv
```

Check a semicolon-delimited spreadsheet export:

```bash
seqfu tabcheck --separator semicolon metadata.csv
```

Require a fixed number of columns:

```bash
seqfu tabcheck --expect-cols 8 run_manifest.tsv
```

Inspect columns and open the report interactively:

```bash
seqfu tabcheck --inspect --view-report metadata.tsv
```

Allow ragged rows but flag them as warnings:

```bash
seqfu tabcheck --allow-ragged plate_layout.tsv
```
