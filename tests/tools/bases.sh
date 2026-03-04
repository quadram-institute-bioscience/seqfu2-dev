#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
BASES_DIR="$ROOT/tests/data/bases"

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

out_default="$("$SEQFU_BIN" bases -H \
  "$BASES_DIR/base.fa" \
  "$BASES_DIR/base_extra.fa" \
  "$BASES_DIR/bases_lower.fa")"

header="$(printf '%s\n' "$out_default" | sed -n '1p')"
assert_eq "bases header fields" $'File\tBases\tA\tC\tG\tT\tN\tOther\t%GC' "$header"

rows="$(printf '%s\n' "$out_default" | tail -n +2 | wc -l | tr -d ' ')"
assert_eq "bases reports one row per input file" "3" "$rows"

base_a_pct="$(printf '%s\n' "$out_default" | awk -F'\t' '$1 ~ /base.fa$/ {print $3}')"
assert_eq "base.fa has 50% A" "50.00" "$base_a_pct"

base_g_pct="$(printf '%s\n' "$out_default" | awk -F'\t' '$1 ~ /base.fa$/ {print $5}')"
assert_eq "base.fa has 0% G" "0.00" "$base_g_pct"

lower_a_pct="$(printf '%s\n' "$out_default" | awk -F'\t' '$1 ~ /bases_lower.fa$/ {print $3}')"
assert_eq "bases_lower.fa has 33.33% A" "33.33" "$lower_a_pct"

out_raw="$("$SEQFU_BIN" bases -H -c \
  "$BASES_DIR/base.fa" \
  "$BASES_DIR/base_extra.fa" \
  "$BASES_DIR/bases_lower.fa")"

extra_other_count="$(printf '%s\n' "$out_raw" | awk -F'\t' '$1 ~ /base_extra.fa$/ {print $8}')"
assert_eq "base_extra.fa has 10 non-IUPAC bases" "10" "$extra_other_count"

lower_total_count="$(printf '%s\n' "$out_raw" | awk -F'\t' '$1 ~ /bases_lower.fa$/ {print $2}')"
assert_eq "bases_lower.fa has 15 total bases" "15" "$lower_total_count"

out_upper="$("$SEQFU_BIN" bases -H -u \
  "$BASES_DIR/base_a.fa" \
  "$BASES_DIR/base_c.fa" \
  "$BASES_DIR/base_t.fa" \
  "$BASES_DIR/bases_lower.fa")"

upper_a="$(printf '%s\n' "$out_upper" | awk -F'\t' '$1 ~ /base_a.fa$/ {print $10}')"
assert_eq "base_a.fa uppercase ratio is 100%" "100.00" "$upper_a"

upper_c="$(printf '%s\n' "$out_upper" | awk -F'\t' '$1 ~ /base_c.fa$/ {print $10}')"
assert_eq "base_c.fa uppercase ratio is 0%" "0.00" "$upper_c"

upper_t="$(printf '%s\n' "$out_upper" | awk -F'\t' '$1 ~ /base_t.fa$/ {print $10}')"
assert_eq "base_t.fa uppercase ratio is 0%" "0.00" "$upper_t"

out_mixed="$("$SEQFU_BIN" bases -H -u "$BASES_DIR/simple_mixed.fasta")"
mixed_upper="$(printf '%s\n' "$out_mixed" | awk -F'\t' 'NR==2 {print $10}')"
assert_eq "simple_mixed.fasta uppercase ratio is 50%" "50.00" "$mixed_upper"

out_t1="$("$SEQFU_BIN" bases -H -T 1 \
  "$BASES_DIR/base_a.fa" \
  "$BASES_DIR/base_cg.fa" \
  "$BASES_DIR/base_extra.fa")"
out_t2="$("$SEQFU_BIN" bases -H -T 2 \
  "$BASES_DIR/base_a.fa" \
  "$BASES_DIR/base_cg.fa" \
  "$BASES_DIR/base_extra.fa")"
assert_eq "bases -T 1 and -T 2 produce identical output" "$out_t1" "$out_t2"

assert_exit_code "bases rejects --abspath with --basename" 1 \
  "$SEQFU_BIN" bases -a -b "$BASES_DIR/base.fa"

assert_exit_code "bases rejects --threads 0" 1 \
  "$SEQFU_BIN" bases -T 0 "$BASES_DIR/base.fa"

help_text="$("$SEQFU_BIN" bases --help)"
assert_contains "bases help documents --tab-viewer" "$help_text" "--tab-viewer"

assert_exit_code "bases rejects --tab-viewer with --nice" 1 \
  "$SEQFU_BIN" bases -V -n "$BASES_DIR/base.fa"

finish_tests
