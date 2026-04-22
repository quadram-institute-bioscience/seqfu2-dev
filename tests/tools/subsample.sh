#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
FASTQ="$ROOT/tests/data/fastq/simple.fastq"
FASTQ_GZ="$ROOT/tests/data/fastq/simple.fastq.gz"
VARIABLE="$ROOT/tests/data/subsample/variable.fastq"
EXPECT_READS2="$ROOT/tests/data/subsample/expected_reads2_seed7.fastq"
EXPECT_BASES10="$ROOT/tests/data/subsample/expected_bases10_seed7.fastq"
EXPECT_FASTA1="$ROOT/tests/data/subsample/expected_reads1_seed7.fasta"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

"$SEQFU_BIN" subsample --reads 2 --seed 7 "$FASTQ" > "$TMPDIR/reads2.fastq"
assert_file_equals "subsample --reads selects deterministic reads" \
  "$EXPECT_READS2" \
  "$TMPDIR/reads2.fastq"

"$SEQFU_BIN" subsample --fraction 0.4 --seed 7 "$FASTQ" > "$TMPDIR/fraction.fastq"
assert_file_equals "subsample --fraction reuses read-count selection" \
  "$EXPECT_READS2" \
  "$TMPDIR/fraction.fastq"

"$SEQFU_BIN" subsample --bases 10 --seed 7 "$VARIABLE" > "$TMPDIR/bases.fastq"
assert_file_equals "subsample --bases keeps reads until target is met or exceeded" \
  "$EXPECT_BASES10" \
  "$TMPDIR/bases.fastq"

"$SEQFU_BIN" subsample --coverage 2.5 --genome-size 0.004kb --seed 7 "$VARIABLE" > "$TMPDIR/coverage.fastq"
assert_file_equals "subsample --coverage resolves to target bases" \
  "$EXPECT_BASES10" \
  "$TMPDIR/coverage.fastq"

"$SEQFU_BIN" subsample --reads 2 --seed 7 -o "$TMPDIR/writer.fastq" "$FASTQ"
assert_file_equals "subsample -o writes selected records to file" \
  "$EXPECT_READS2" \
  "$TMPDIR/writer.fastq"

"$SEQFU_BIN" subsample --reads 2 --seed 7 "$FASTQ_GZ" > "$TMPDIR/gz.fastq"
assert_file_equals "subsample handles gzipped input" \
  "$EXPECT_READS2" \
  "$TMPDIR/gz.fastq"

cat "$FASTQ" | "$SEQFU_BIN" subsample --reads 2 --seed 7 > "$TMPDIR/stdin.fastq"
assert_file_equals "subsample supports stdin via temp-file fallback" \
  "$EXPECT_READS2" \
  "$TMPDIR/stdin.fastq"

"$SEQFU_BIN" subsample --reads 2 --seed 7 --prefix S --basename "$FASTQ" > "$TMPDIR/prefix.fastq"
prefixed_headers="$(sed -n '1p;5p' "$TMPDIR/prefix.fastq")"
assert_eq "subsample --prefix and --basename rename records" \
  $'@simple_S_1 alpha\n@simple_S_2 epsilon' \
  "$prefixed_headers"

"$SEQFU_BIN" subsample --reads 1 --seed 7 --fasta "$FASTQ" > "$TMPDIR/read1.fasta"
assert_file_equals "subsample --fasta converts FASTQ output" \
  "$EXPECT_FASTA1" \
  "$TMPDIR/read1.fasta"

assert_exit_code "subsample rejects multiple selection modes" 1 \
  "$SEQFU_BIN" subsample --reads 1 --bases 10 "$FASTQ"

assert_exit_code "subsample requires genome size with coverage" 1 \
  "$SEQFU_BIN" subsample --coverage 2 "$FASTQ"

help_text="$("$SEQFU_BIN" subsample --help)"
assert_contains "subsample help documents --full-help" "$help_text" "--full-help"

finish_tests
