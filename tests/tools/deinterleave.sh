#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
INTERLEAVED="$ROOT/tests/data/interleave/simple_interleaved.fastq"
EXP_R1="$ROOT/tests/data/paired-end/simple_R1.fastq"
EXP_R2="$ROOT/tests/data/paired-end/simple_R2.fastq"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

# Basic deinterleave to plain files
"$SEQFU_BIN" deinterleave -o "$TMPDIR/basic" "$INTERLEAVED"
assert_file_equals "deinterleave produces correct R1" \
  "$EXP_R1" \
  "$TMPDIR/basic_R1.fastq"
assert_file_equals "deinterleave produces correct R2" \
  "$EXP_R2" \
  "$TMPDIR/basic_R2.fastq"

# Custom extensions
"$SEQFU_BIN" deinterleave -o "$TMPDIR/custom" \
  --r1-ext .fwd.fq --r2-ext .rev.fq "$INTERLEAVED"
assert_file_equals "deinterleave supports custom r1-ext" \
  "$EXP_R1" \
  "$TMPDIR/custom.fwd.fq"
assert_file_equals "deinterleave supports custom r2-ext" \
  "$EXP_R2" \
  "$TMPDIR/custom.rev.fq"

# Gzip output
"$SEQFU_BIN" deinterleave -o "$TMPDIR/gz" \
  --r1-ext _R1.fastq.gz --r2-ext _R2.fastq.gz "$INTERLEAVED"
gzip -dc "$TMPDIR/gz_R1.fastq.gz" > "$TMPDIR/gz_R1.fastq"
gzip -dc "$TMPDIR/gz_R2.fastq.gz" > "$TMPDIR/gz_R2.fastq"
assert_file_equals "deinterleave writes gzip R1" \
  "$EXP_R1" \
  "$TMPDIR/gz_R1.fastq"
assert_file_equals "deinterleave writes gzip R2" \
  "$EXP_R2" \
  "$TMPDIR/gz_R2.fastq"

# Round-trip: interleave then deinterleave
"$SEQFU_BIN" interleave "$EXP_R1" "$EXP_R2" \
  | "$SEQFU_BIN" deinterleave -o "$TMPDIR/roundtrip"
assert_file_equals "deinterleave round-trip R1 matches original" \
  "$EXP_R1" \
  "$TMPDIR/roundtrip_R1.fastq"
assert_file_equals "deinterleave round-trip R2 matches original" \
  "$EXP_R2" \
  "$TMPDIR/roundtrip_R2.fastq"

# --prefix renames paired records
prefixed="$("$SEQFU_BIN" deinterleave -o "$TMPDIR/pfx" -p read "$INTERLEAVED" \
  && awk 'NR==1 || NR==5 || NR==9 || NR==13 {print $1}' "$TMPDIR/pfx_R1.fastq" "$TMPDIR/pfx_R2.fastq")"
assert_eq "deinterleave --prefix renames R1 records" \
  $'@read_1\n@read_2\n@read_1\n@read_2' \
  "$prefixed"

# --check fails on mismatched names
printf '@A/1\nAAAA\n+\nIIII\n@B/2\nTTTT\n+\nIIII\n' > "$TMPDIR/mismatch.fastq"
assert_exit_code "deinterleave --check fails on mismatched names" 1 \
  "$SEQFU_BIN" deinterleave -o "$TMPDIR/mismatch_out" --check "$TMPDIR/mismatch.fastq"

# --check passes on matching names
assert_exit_code "deinterleave --check passes on matching names" 0 \
  "$SEQFU_BIN" deinterleave -o "$TMPDIR/check_ok" --check "$INTERLEAVED"

# Help documents --full-help
help_text="$("$SEQFU_BIN" deinterleave --help)"
assert_contains "deinterleave help documents --full-help" "$help_text" "--full-help"

finish_tests
