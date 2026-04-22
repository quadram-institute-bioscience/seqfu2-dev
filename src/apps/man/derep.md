# SeqFu Derep - Help

## Introduction

`seqfu derep` collapses identical sequences into representative records and
annotates each representative with cluster size (`size=INT`).

Sequence identity is case-insensitive: input sequences are normalized to
uppercase before dereplication.

## Synopsis

Usage:
  derep [options] [<inputfile> ...]
  derep --full-help

Collapse identical sequences (case-insensitive) into representatives.
If no files are provided, reads from standard input.

## Options

### Input and filtering

- `-l, --min-length INT` discard sequences shorter than `INT`
- `-x, --max-length INT` discard sequences longer than `INT` (`0` disables max)

### Abundance handling

- `-i, --ignore-size` ignore `size=INT` annotations in names/comments
- `-m, --min-size INT` emit clusters with size greater than or equal to `INT`

By default, `derep` scans both record name and comment for `size=INT` and adds
that value to the cluster abundance.

### Representative naming

- `-k, --keep-name` keep the first sequence name for each cluster
- `-p, --prefix PREFIX` prefix for auto-generated names (default: `seq`)
- `-s, --separator SEP` separator for auto-generated names (default: `.`)
- `-5, --md5` use `MD5(sequence)` as representative name
- `--add-len` add `;len=INT` to output headers

`--md5` overrides prefix-based naming and forces hash-based names.

### Output formatting

- `-c, --size-as-comment` print `size=INT` in comment field
- `-w, --line-width INT` wrap FASTA sequence lines at `INT` (`0` = no wrapping)

### Metadata

- `-j, --json FILE` write source metadata to `FILE` in JSON format

Metadata is keyed by sequence MD5 and stores original names grouped by input
file.

### Diagnostics

- `-v, --verbose` verbose output
- `-h, --help` show short help
- `--full-help` open this extended markdown help in the interactive viewer

## Examples

Basic dereplication:

```bash
seqfu derep reads.fasta.gz > derep.fasta
```

Ignore embedded `size=INT` values and keep first names:

```bash
seqfu derep --ignore-size --keep-name reads.fa > derep.fa
```

Emit only abundant clusters:

```bash
seqfu derep --min-size 10 reads.fa > abundant.fa
```

Use MD5 identifiers, add sequence length, and save metadata:

```bash
seqfu derep --md5 --add-len --json derep_meta.json reads.fa > derep.fa
```
