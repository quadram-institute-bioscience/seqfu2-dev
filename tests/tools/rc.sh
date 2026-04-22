#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
RC_FASTQ="$ROOT/tests/data/rc/input.fastq"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

single_literal="$("$SEQFU_BIN" rc ACGTN)"
assert_eq "rc reverse-complements a single literal string" \
  "NACGT" \
  "$single_literal"

literal_rev="$("$SEQFU_BIN" rc --only-rev ACGTN)"
assert_eq "rc --only-rev reverses a single literal string" \
  "NTGCA" \
  "$literal_rev"

multi_literal="$("$SEQFU_BIN" rc --seq-name lit ACGT TTAA)"
assert_eq "rc emits FASTA records for multiple literal strings" \
  $'>lit_1\nACGT\n>lit_2\nTTAA' \
  "$multi_literal"

"$SEQFU_BIN" rc "$RC_FASTQ" > "$TMPDIR/rc.fastq"
assert_file_equals "rc reverse-complements FASTQ and reverses qualities" \
  "$ROOT/tests/data/rc/expected_rc.fastq" \
  "$TMPDIR/rc.fastq"

"$SEQFU_BIN" rc --only-rev "$RC_FASTQ" > "$TMPDIR/rev.fastq"
assert_file_equals "rc --only-rev reverses FASTQ sequence and qualities" \
  "$ROOT/tests/data/rc/expected_rev.fastq" \
  "$TMPDIR/rev.fastq"

stripped_header="$("$SEQFU_BIN" rc --strip-comments "$RC_FASTQ" | sed -n '1p')"
assert_eq "rc --strip-comments removes FASTQ comments" \
  "@q1" \
  "$stripped_header"

stdin_out="$(cat "$RC_FASTQ" | "$SEQFU_BIN" rc | sed -n '1,4p')"
stdin_seq="$(printf '%s\n' "$stdin_out" | sed -n '2p')"
stdin_qual="$(printf '%s\n' "$stdin_out" | sed -n '4p')"
assert_contains "rc reads FASTQ from stdin header" "$stdin_out" "@q1 first"
assert_eq "rc reads FASTQ from stdin sequence" "GACT" "$stdin_seq"
assert_eq "rc reads FASTQ from stdin quality" '$#"!' "$stdin_qual"

help_text="$("$SEQFU_BIN" rc --help)"
assert_contains "rc help documents --only-rev" "$help_text" "--only-rev"
assert_contains "rc help documents --full-help" "$help_text" "--full-help"

assert_exit_code "rc rejects directory input" 1 \
  "$SEQFU_BIN" rc "$ROOT/tests/data"

finish_tests
