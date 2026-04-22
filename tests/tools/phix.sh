#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
PHIX_DIR="$ROOT/tests/data/phix"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

single_out="$("$SEQFU_BIN" phix "$PHIX_DIR/single.fastq")"
printf '%s\n' "$single_out" > "$TMPDIR/single.filtered.fastq"
assert_file_equals "phix single-end filters PhiX reads from stdout output" \
  "$PHIX_DIR/expected_single.fastq" \
  "$TMPDIR/single.filtered.fastq"

report_file="$TMPDIR/phix_report.tsv"
"$SEQFU_BIN" phix -o "$TMPDIR/single.out.fastq" --report "$report_file" \
  "$PHIX_DIR/single.fastq"
assert_file_equals "phix single-end file output matches expected" \
  "$PHIX_DIR/expected_single.fastq" \
  "$TMPDIR/single.out.fastq"
report_header="$(sed -n '1p' "$report_file")"
report_values="$(sed -n '2p' "$report_file")"
assert_eq "phix report header" $'reads_in\treads_removed\tpct_removed' "$report_header"
assert_eq "phix report values for single-end fixture" $'4\t2\t50.0000' "$report_values"

"$SEQFU_BIN" phix -1 "$PHIX_DIR/paired_R1.fastq" -2 "$PHIX_DIR/paired_R2.fastq" \
  -o "$TMPDIR/strict_R1.fastq" -O "$TMPDIR/strict_R2.fastq"
assert_file_equals "phix paired strict keeps only clean pairs in R1" \
  "$PHIX_DIR/expected_strict_R1.fastq" \
  "$TMPDIR/strict_R1.fastq"
assert_file_equals "phix paired strict keeps only clean pairs in R2" \
  "$PHIX_DIR/expected_strict_R2.fastq" \
  "$TMPDIR/strict_R2.fastq"

"$SEQFU_BIN" phix -1 "$PHIX_DIR/paired_R1.fastq" -2 "$PHIX_DIR/paired_R2.fastq" \
  -o "$TMPDIR/lenient_R1.fastq" -O "$TMPDIR/lenient_R2.fastq" \
  --paired-mode lenient
assert_file_equals "phix paired lenient keeps pairs where only one mate is PhiX (R1)" \
  "$PHIX_DIR/expected_lenient_R1.fastq" \
  "$TMPDIR/lenient_R1.fastq"
assert_file_equals "phix paired lenient keeps pairs where only one mate is PhiX (R2)" \
  "$PHIX_DIR/expected_lenient_R2.fastq" \
  "$TMPDIR/lenient_R2.fastq"

assert_exit_code "phix rejects paired mode without --output2" 1 \
  "$SEQFU_BIN" phix -1 "$PHIX_DIR/paired_R1.fastq" -2 "$PHIX_DIR/paired_R2.fastq" \
  -o "$TMPDIR/only_r1.fastq"

assert_exit_code "phix rejects invalid --paired-mode" 1 \
  "$SEQFU_BIN" phix --paired-mode invalid "$PHIX_DIR/single.fastq"

help_text="$("$SEQFU_BIN" phix --help)"
assert_contains "phix help documents paired options" "$help_text" "--read1"
assert_contains "phix help documents --paired-mode" "$help_text" "--paired-mode"

finish_tests
