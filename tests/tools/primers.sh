#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
PRIMER_DIR="$ROOT/tests/data/primers"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

"$SEQFU_BIN" primers \
  -f ACGTAA -r GGCATT -l 1 \
  -1 "$PRIMER_DIR/paired_R1.fastq" \
  -2 "$PRIMER_DIR/paired_R2.fastq" \
  -o "$TMPDIR/paired_R1.fastq" \
  -O "$TMPDIR/paired_R2.fastq"
assert_file_equals "primers paired-end trims linked primers in R1" \
  "$PRIMER_DIR/expected_paired_R1.fastq" \
  "$TMPDIR/paired_R1.fastq"
assert_file_equals "primers paired-end trims linked primers in R2" \
  "$PRIMER_DIR/expected_paired_R2.fastq" \
  "$TMPDIR/paired_R2.fastq"

"$SEQFU_BIN" primers \
  -f ACGTAA -r GGCATT -l 1 \
  "$PRIMER_DIR/paired_R1.fastq" \
  "$PRIMER_DIR/paired_R2.fastq" \
  -o "$TMPDIR/paired_pos_R1.fastq" \
  -O "$TMPDIR/paired_pos_R2.fastq"
assert_file_equals "primers supports paired positional inputs (R1)" \
  "$PRIMER_DIR/expected_paired_R1.fastq" \
  "$TMPDIR/paired_pos_R1.fastq"
assert_file_equals "primers supports paired positional inputs (R2)" \
  "$PRIMER_DIR/expected_paired_R2.fastq" \
  "$TMPDIR/paired_pos_R2.fastq"

single_out="$("$SEQFU_BIN" primers -f ACGTAA -r GGCATT -l 1 "$PRIMER_DIR/single.fastq")"
printf '%s\n' "$single_out" > "$TMPDIR/single.default.fastq"
assert_file_equals "primers single-end discards untrimmed by default" \
  "$PRIMER_DIR/expected_single_default.fastq" \
  "$TMPDIR/single.default.fastq"

single_default_minlen="$("$SEQFU_BIN" primers -f ACGTAA -r GGCATT "$PRIMER_DIR/single.fastq")"
assert_eq "primers default --min-len 15 filters short amplicons in toy fixture" "" "$single_default_minlen"

assert_exit_code "primers single-end with --keep-untrimmed exits successfully" 0 \
  "$SEQFU_BIN" primers -f ACGTAA -r GGCATT --keep-untrimmed -l 1 \
  -o "$TMPDIR/single.keep.fastq" "$PRIMER_DIR/single.fastq"
assert_file_equals "primers single-end keeps untrimmed when requested" \
  "$PRIMER_DIR/expected_single_keep.fastq" \
  "$TMPDIR/single.keep.fastq"

assert_exit_code "primers degenerate run exits successfully" 0 \
  "$SEQFU_BIN" primers -f ACGNAA -r GGCATT -l 1 \
  -o "$TMPDIR/degenerate.out.fastq" "$PRIMER_DIR/degenerate.fastq"
assert_file_equals "primers supports degenerate IUPAC bases" \
  "$PRIMER_DIR/expected_degenerate.fastq" \
  "$TMPDIR/degenerate.out.fastq"

assert_exit_code "primers --no-indels fast path exits successfully" 0 \
  "$SEQFU_BIN" primers -f ACGTAA -r GGCATT --no-indels -l 1 \
  -o "$TMPDIR/noindels.out.fastq" "$PRIMER_DIR/single.fastq"
assert_file_equals "primers --no-indels trims exact matches correctly" \
  "$PRIMER_DIR/expected_single_default.fastq" \
  "$TMPDIR/noindels.out.fastq"

cat > "$TMPDIR/indel_front.fastq" <<'EOF'
@indel_front
ACGTGTAAAA
+
IIIIIIIIII
EOF

indel_out="$("$SEQFU_BIN" primers -f ACGTACGT -r CCCCCC -e 0.3 -m 8 -l 1 "$TMPDIR/indel_front.fastq")"
expected_indel_out=$'@indel_front\nAAAA\n+\nIIII'
assert_eq "primers indel-aware front matching trims a deletion-containing primer hit" \
  "$expected_indel_out" "$indel_out"

noindel_indel_out="$("$SEQFU_BIN" primers -f ACGTACGT -r CCCCCC -e 0.3 -m 8 -l 1 --no-indels "$TMPDIR/indel_front.fastq")"
assert_eq "primers --no-indels does not report the indel-only front match" \
  "" "$noindel_indel_out"

assert_exit_code "primers rejects paired mode with missing --read2" 1 \
  "$SEQFU_BIN" primers -f ACGTAA -r GGCATT -1 "$PRIMER_DIR/paired_R1.fastq" -o "$TMPDIR/x.fastq" -O "$TMPDIR/y.fastq"

assert_exit_code "primers rejects invalid --min-len 0" 1 \
  "$SEQFU_BIN" primers -f ACGTAA -r GGCATT -l 0 "$PRIMER_DIR/single.fastq"

help_text="$("$SEQFU_BIN" primers --help)"
assert_contains "primers help documents --fwd-primer" "$help_text" "--fwd-primer"
assert_contains "primers help documents --rev-primer" "$help_text" "--rev-primer"
assert_contains "primers help documents --keep-untrimmed" "$help_text" "--keep-untrimmed"
assert_contains "primers help documents --min-len" "$help_text" "--min-len"

finish_tests
