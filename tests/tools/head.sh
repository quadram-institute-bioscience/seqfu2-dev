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

"$SEQFU_BIN" head -n 2 "$FASTQ" > "$TMPDIR/head_n2.fastq"
assert_file_equals "head -n 2 (fastq)" \
  "$ROOT/tests/data/fastq/expected_head_n2.fastq" \
  "$TMPDIR/head_n2.fastq"

"$SEQFU_BIN" head -n 2 -k 2 "$FASTQ" > "$TMPDIR/head_n2_k2.fastq"
assert_file_equals "head -n 2 -k 2 (fastq)" \
  "$ROOT/tests/data/fastq/expected_head_n2_skip2.fastq" \
  "$TMPDIR/head_n2_k2.fastq"

cat "$FASTQ" | "$SEQFU_BIN" head -n 1 > "$TMPDIR/head_stdin_n1.fastq"
assert_file_equals "head stdin -n 1" \
  "$ROOT/tests/data/fastq/expected_head_n1.fastq" \
  "$TMPDIR/head_stdin_n1.fastq"

"$SEQFU_BIN" head -n 1 "$FASTQ_GZ" > "$TMPDIR/head_gz_n1.fastq"
assert_file_equals "head -n 1 on .gz" \
  "$ROOT/tests/data/fastq/expected_head_n1.fastq" \
  "$TMPDIR/head_gz_n1.fastq"

"$SEQFU_BIN" head -n 1 --fasta "$FASTQ" > "$TMPDIR/head_n1_fasta.fa"
assert_file_equals "head --fasta conversion" \
  "$ROOT/tests/data/fasta/expected_head_from_fastq_n1.fasta" \
  "$TMPDIR/head_n1_fasta.fa"

prefix_headers="$("$SEQFU_BIN" head -n 3 --prefix H "$FASTQ" | awk 'NR==1 || NR==5 || NR==9 {print $1}')"
assert_eq "head --prefix numbering" $'@H_1\n@H_2\n@H_3' "$prefix_headers"

basename_header="$("$SEQFU_BIN" head -n 1 --basename "$FASTQ" | sed -n '1p')"
assert_eq "head --basename prepends input basename" "@simple_r1 alpha" "$basename_header"

assert_exit_code "head --fatal returns exit 1 when file is shorter than -n" 1 \
  "$SEQFU_BIN" head -n 20 --fatal "$FASTQ"

help_text="$("$SEQFU_BIN" head --help)"
assert_contains "head help documents --full-help" "$help_text" "--full-help"

finish_tests
