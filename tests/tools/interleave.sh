#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
R1="$ROOT/tests/data/paired-end/simple_R1.fastq"
R2="$ROOT/tests/data/paired-end/simple_R2.fastq"
EXPECTED="$ROOT/tests/data/interleave/simple_interleaved.fastq"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

"$SEQFU_BIN" interleave "$R1" "$R2" > "$TMPDIR/interleaved.stdout.fastq"
assert_file_equals "interleave positional inputs to stdout" \
  "$EXPECTED" \
  "$TMPDIR/interleaved.stdout.fastq"

"$SEQFU_BIN" interleave -1 "$R1" > "$TMPDIR/interleaved.autodetect.fastq"
assert_file_equals "interleave auto-detects R2 from -1 input" \
  "$EXPECTED" \
  "$TMPDIR/interleaved.autodetect.fastq"

"$SEQFU_BIN" interleave "$R1" "$R2" -o "$TMPDIR/interleaved.out.fastq"
assert_file_equals "interleave writes to -o plain output" \
  "$EXPECTED" \
  "$TMPDIR/interleaved.out.fastq"

"$SEQFU_BIN" interleave "$R1" "$R2" -o "$TMPDIR/interleaved.out.fastq.gz"
gzip -dc "$TMPDIR/interleaved.out.fastq.gz" > "$TMPDIR/interleaved.out.fromgz.fastq"
assert_file_equals "interleave writes to -o gzipped output" \
  "$EXPECTED" \
  "$TMPDIR/interleaved.out.fromgz.fastq"

cp "$R1" "$TMPDIR/custom.fwd.fastq"
cp "$R2" "$TMPDIR/custom.rev.fastq"
"$SEQFU_BIN" interleave -1 "$TMPDIR/custom.fwd.fastq" --for-tag ".fwd." --rev-tag ".rev." \
  > "$TMPDIR/interleaved.customtag.fastq"
assert_file_equals "interleave supports custom tag inference" \
  "$EXPECTED" \
  "$TMPDIR/interleaved.customtag.fastq"

prefixed="$("$SEQFU_BIN" interleave "$R1" "$R2" -p pair | awk 'NR==1 || NR==5 || NR==9 || NR==13 {print $1}')"
assert_eq "interleave --prefix renames by pair index" \
  $'@pair_1\n@pair_1\n@pair_2\n@pair_2' \
  "$prefixed"

cp "$R2" "$TMPDIR/mismatch_R2.fastq"
sed -i.bak '1s#^@p1/2#@X/2#' "$TMPDIR/mismatch_R2.fastq"
rm -f "$TMPDIR/mismatch_R2.fastq.bak"
assert_exit_code "interleave --check fails on mismatched names" 1 \
  "$SEQFU_BIN" interleave "$R1" "$TMPDIR/mismatch_R2.fastq" --check

help_text="$("$SEQFU_BIN" interleave --help)"
assert_contains "interleave help documents --full-help" "$help_text" "--full-help"

finish_tests
