#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
FASTQ="$ROOT/tests/data/fastq/simple.fastq"
FASTQ_GZ="$ROOT/tests/data/fastq/simple.fastq.gz"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

"$SEQFU_BIN" tail -n 2 "$FASTQ" > "$TMPDIR/tail_n2.fastq"
assert_file_equals "tail -n 2 (fastq)" \
  "$ROOT/tests/data/fastq/expected_tail_n2.fastq" \
  "$TMPDIR/tail_n2.fastq"

"$SEQFU_BIN" tail -n 2 -k 2 "$FASTQ" > "$TMPDIR/tail_n2_k2.fastq"
assert_file_equals "tail -n 2 -k 2 (fastq)" \
  "$ROOT/tests/data/fastq/expected_tail_n2_skip2.fastq" \
  "$TMPDIR/tail_n2_k2.fastq"

cat "$FASTQ" | "$SEQFU_BIN" tail -n 1 > "$TMPDIR/tail_stdin_n1.fastq"
assert_file_equals "tail stdin -n 1" \
  "$ROOT/tests/data/fastq/expected_tail_n1.fastq" \
  "$TMPDIR/tail_stdin_n1.fastq"

"$SEQFU_BIN" tail -n 1 "$FASTQ_GZ" > "$TMPDIR/tail_gz_n1.fastq"
assert_file_equals "tail -n 1 on .gz" \
  "$ROOT/tests/data/fastq/expected_tail_n1.fastq" \
  "$TMPDIR/tail_gz_n1.fastq"

"$SEQFU_BIN" tail -n 1 --fasta "$FASTQ" > "$TMPDIR/tail_n1_fasta.fa"
assert_file_equals "tail --fasta conversion" \
  "$ROOT/tests/data/fasta/expected_tail_from_fastq_n1.fasta" \
  "$TMPDIR/tail_n1_fasta.fa"

prefix_headers="$("$SEQFU_BIN" tail -n 2 --prefix T "$FASTQ" | awk 'NR==1 || NR==5 {print}')"
assert_contains "tail --prefix applies prefix on first tail record" "$prefix_headers" "@T_"

basename_header="$("$SEQFU_BIN" tail -n 1 --basename "$FASTQ" | sed -n '1p')"
assert_eq "tail --basename prepends input basename" "@simple_r5 epsilon" "$basename_header"

finish_tests
