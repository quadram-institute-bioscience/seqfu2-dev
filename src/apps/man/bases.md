# SeqFu Bases - Help

## Introduction

SeqFu bases counts the base composition of each input FASTA or FASTQ file and
reports A, C, G, T, N and "other" base counts (or percentages), plus %GC.
Multiple files are processed in parallel when *--threads* is greater than 1.

The tool is designed for a quick quality check on sequence files: how GC-rich
are they, are there many Ns, is the uppercase ratio close to 100%?

## Synopsis

Usage: seqfu bases [options] [<inputfile> ...]

Print the base composition and %GC of each input file.

If no files are provided, reads from standard input.

*Options:*
  Path labeling:
    -a, --abspath          Print absolute path of each file
    -b, --basename         Print filename only (no directory)

  Output mode:
    -n, --nice             Print aligned terminal table
    -V, --tab-viewer       Open interactive table view (TUI)
    -H, --header           Print header line (TSV mode)

  Output values:
    -c, --raw-counts       Print raw counts instead of percentages
    -u, --uppercase        Add an uppercase-ratio column
    -d, --digits INT       Decimal places for percentages [default: 2]
    -t, --thousands        Add thousands separator to counts

  Runtime:
    -T, --threads INT      Processing threads [default: auto]

  Diagnostics:
    -v, --verbose          Verbose output
    -h, --help             Show this help

## Input

One or more FASTA or FASTQ files, gzipped or not.
If no files are given, reads from standard input (STDIN).

## Output columns

By default the output is tab-separated with no header. Use *-H* to add a header row.
The columns are:

```
File  Bases  A  C  G  T  N  Other  %GC  [Uppercase]
```

- **File** — filename as provided (or absolute/basename with *-a*/*-b*)
- **Bases** — total number of bases counted
- **A / C / G / T / N / Other** — per-base counts or percentages
- **%GC** — percentage of G+C bases out of all bases (A+C+G+T+N+Other)
- **Uppercase** — percentage of uppercase characters (only with *-u*)

With *--raw-counts* (*-c*) the A/C/G/T/N/Other columns show raw counts;
otherwise they show percentages with *--digits* decimal places.

## Output modes

**Default (TSV)** — machine-readable tab-separated output, suitable for
downstream parsing with `awk`, `cut`, or `datamash`.

```
seqfu bases -H sample.fq.gz
```

**Nice table** (*-n*) — a Unicode box-drawing table aligned for the terminal.

```
seqfu bases -n sample1.fq.gz sample2.fq.gz
```

**Interactive viewer** (*-V*) — a full-screen TUI table (see section below).

```
seqfu bases -V sample1.fq.gz sample2.fq.gz
```

Note: *--nice* and *--tab-viewer* are mutually exclusive.

## Path labeling

When processing many files in different directories the default output uses the
path as supplied on the command line. Two flags change this:

- *-a / --abspath* — expand to absolute path (useful for reproducibility)
- *-b / --basename* — strip directories, show filename only

These two flags are mutually exclusive.

## Multithreading

When *--threads N* is greater than 1 and more than one file is provided (and
none of them is STDIN), files are processed in parallel using a thread pool.
The output order is always the same as the input order regardless of which
thread finishes first.

Parallel processing is disabled automatically when reading from STDIN or when
only one file is provided.

## Interactive table viewer

The *-V / --tab-viewer* flag opens a full-screen interactive TUI table powered
by the `tableview` library. It is useful for exploring results across many files.

### Navigation

| Key | Action |
|-----|--------|
| Arrow keys / `j` `k` | Move row up/down |
| `←` `→` | Move column focus left/right |
| `Page Up` / `Page Down` | Jump by one screen |
| `Home` / `End` | First row / last row |

### Searching

| Key   | Action |
|-------|--------|
| `/`   | Search across all columns |
| `|`   | Search in the active column only |
| `N`   | Next match |
| `B`   | Previous match |
| `:`   | Jump to a specific line number |

### Column operations

| Key       | Action |
|-----------|--------|
| `]` / `[` | Sort ascending / descending by active column |
| `P` / `O` | Widen / narrow active column |
| `H`       | Hide active column |
| `U`       | Unhide all hidden columns |
| `I` / `F` | Set column type to Integer / Float (affects sort order) |

### Saving and quitting
 
| Key       | Action |
|-----------|--------|
| `s`       | Save current table to a file (delimiter inferred from filename) |
| `q` / `Q` | Quit |

Use `S` to export the current view (including any active sort or hidden columns)
to a TSV or CSV file. The format is inferred from the filename extension you provide.

## Examples

Basic TSV output with a header:

```
seqfu bases -H *.fastq.gz
```

Show raw counts with thousands separators and a nice table:

```
seqfu bases -n -c -t sample1.fq.gz sample2.fq.gz
```

Show percentages with 4 decimal places:

```
seqfu bases -d 4 sample.fasta
```

Include uppercase ratio (useful for soft-masked genomes):

```
seqfu bases -u genome.fasta
```

Process many files in parallel with 8 threads, prepend absolute paths:

```
seqfu bases -T 8 -a /data/reads/*.fq.gz
```

Open interactive viewer and sort by %GC:

```
seqfu bases -V *.fq.gz
```

Then press `→` to move to the `%GC` column and `]` to sort ascending.

Pipe output into a downstream tool:

```
seqfu bases -H samples/*.fq.gz | awk '$9 > 60 {print $1}'
```

This prints filenames where %GC exceeds 60%.
