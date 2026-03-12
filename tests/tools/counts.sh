#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
R1="$ROOT/tests/data/paired-end/simple_R1.fastq"
R2="$ROOT/tests/data/paired-end/simple_R2.fastq"
FASTQ="$ROOT/tests/data/fastq/simple.fastq"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

paired_out="$("$SEQFU_BIN" counts "$R1" "$R2")"
assert_eq "counts merges paired inputs by default" \
  "$R1"$'\t2\tPaired' \
  "$paired_out"

paired_base="$("$SEQFU_BIN" counts -b "$R1" "$R2")"
assert_eq "counts --basename prints merged row basename" \
  $'simple_R1.fastq\t2\tPaired' \
  "$paired_base"

unpaired_out="$("$SEQFU_BIN" counts -u -b "$R1" "$R2")"
assert_eq "counts --unpaired prints one row per file" \
  $'simple_R1.fastq\t2\tPaired\nsimple_R2.fastq\t2\tPaired:R2' \
  "$unpaired_out"

sorted_counts="$("$SEQFU_BIN" counts -u -b --sort-by counts "$R1" "$FASTQ" | awk -F'\t' 'NR==1 || NR==2 {print $1}')"
assert_eq "counts --sort-by counts sorts descending" \
  $'simple.fastq\nsimple_R1.fastq' \
  "$sorted_counts"

sorted_counts_rev="$("$SEQFU_BIN" counts -u -b --sort-by counts --reverse-sort "$R1" "$FASTQ" | awk -F'\t' 'NR==1 || NR==2 {print $1}')"
assert_eq "counts --reverse-sort flips selected sort order" \
  $'simple_R1.fastq\nsimple.fastq' \
  "$sorted_counts_rev"

out_t1="$("$SEQFU_BIN" counts -u -b --threads 1 "$R1" "$R2" "$FASTQ")"
out_t2="$("$SEQFU_BIN" counts -u -b --threads 2 "$R1" "$R2" "$FASTQ")"
assert_eq "counts --threads 1 and 2 produce identical output" "$out_t1" "$out_t2"
out_t2_short="$("$SEQFU_BIN" counts -u -b -T 2 "$R1" "$R2" "$FASTQ")"
assert_eq "counts -T alias matches --threads output" "$out_t2" "$out_t2_short"

assert_exit_code "counts rejects invalid sort mode" 1 \
  "$SEQFU_BIN" counts --sort-by invalid "$R1"

cp "$R2" "$TMPDIR/mismatch_R2.fastq"
head -n 4 "$TMPDIR/mismatch_R2.fastq" > "$TMPDIR/mismatch_R2.trimmed.fastq"
mv "$TMPDIR/mismatch_R2.trimmed.fastq" "$TMPDIR/mismatch_R2.fastq"
assert_exit_code "counts fails when paired counts differ" 1 \
  "$SEQFU_BIN" counts "$R1" "$TMPDIR/mismatch_R2.fastq"

assert_exit_code "counts rejects --abspath with --basename" 1 \
  "$SEQFU_BIN" counts --abspath -b "$R1"

assert_exit_code "counts returns non-zero when one input is missing" 1 \
  "$SEQFU_BIN" counts "$R1" "$ROOT/tests/data/fastq/missing.fastq"

help_text="$("$SEQFU_BIN" counts --help)"
assert_contains "counts help documents --tab-viewer" "$help_text" "--tab-viewer"
assert_contains "counts help documents --interactive-table alias" "$help_text" "--interactive-table"
assert_contains "counts help documents --full-help" "$help_text" "--full-help"

count_alias_out="$("$SEQFU_BIN" count -b "$R1" "$R2")"
assert_eq "count alias is supported" \
  $'simple_R1.fastq\t2\tPaired' \
  "$count_alias_out"

finish_tests
