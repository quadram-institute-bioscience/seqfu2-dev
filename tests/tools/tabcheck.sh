#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
DATA_DIR="$ROOT/tests/data/tabcheck"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

summary_out="$("$SEQFU_BIN" tabcheck -H "$DATA_DIR/good.tsv")"
summary_header="$(printf '%s\n' "$summary_out" | sed -n '1p')"
summary_row="$(printf '%s\n' "$summary_out" | sed -n '2p')"
assert_eq "tabcheck summary header fields" \
  $'File\tStatus\tSeparator\tHeader\tColumns\tRows\tFirstBadLine\tReason' \
  "$summary_header"
assert_eq "tabcheck validates a good TSV file" \
  "$DATA_DIR/good.tsv"$'\tpass\ttab\tyes\t3\t3\t0\tok' \
  "$summary_row"

semicolon_out="$("$SEQFU_BIN" tabcheck -H "$DATA_DIR/semicolon.csv")"
semicolon_row="$(printf '%s\n' "$semicolon_out" | sed -n '2p')"
assert_eq "tabcheck auto-detects semicolon separator" \
  "$DATA_DIR/semicolon.csv"$'\tpass\tsemicolon\tyes\t3\t2\t0\tok' \
  "$semicolon_row"

noheader_out="$("$SEQFU_BIN" tabcheck -H --header absent "$DATA_DIR/noheader.tsv")"
noheader_row="$(printf '%s\n' "$noheader_out" | sed -n '2p')"
assert_eq "tabcheck supports explicit header absence" \
  "$DATA_DIR/noheader.tsv"$'\tpass\ttab\tno\t3\t2\t0\tok' \
  "$noheader_row"

assert_exit_code "tabcheck fails ragged rows by default" 1 \
  "$SEQFU_BIN" tabcheck "$DATA_DIR/ragged.tsv"

ragged_warn="$("$SEQFU_BIN" tabcheck -H --allow-ragged "$DATA_DIR/ragged.tsv")"
ragged_row="$(printf '%s\n' "$ragged_warn" | sed -n '2p')"
assert_eq "tabcheck can warn instead of fail for ragged rows" \
  "$DATA_DIR/ragged.tsv"$'\twarn\ttab\tyes\t3\t3\t3\tragged-rows' \
  "$ragged_row"

assert_exit_code "tabcheck detects duplicate headers when requested" 1 \
  "$SEQFU_BIN" tabcheck --check-unique-header "$DATA_DIR/dup_header.tsv"

inspect_out="$("$SEQFU_BIN" tabcheck --inspect -H "$DATA_DIR/good.tsv")"
inspect_header="$(printf '%s\n' "$inspect_out" | sed -n '1p')"
sample_profile="$(printf '%s\n' "$inspect_out" | awk -F'\t' 'NR==2 {print $2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7}')"
count_profile="$(printf '%s\n' "$inspect_out" | awk -F'\t' 'NR==4 {print $2"\t"$3"\t"$4"\t"$5"\t"$6"\t"$7}')"
assert_eq "tabcheck inspect header fields" \
  $'File\tColID\tColName\tType\tNonEmpty\tEmpty\tUnique\tTopValues\tMinLen\tMaxLen' \
  "$inspect_header"
assert_eq "tabcheck inspect profiles string column" \
  $'1\tsample\tstring\t3\t0\t3' \
  "$sample_profile"
assert_eq "tabcheck inspect profiles integer column" \
  $'3\tcount\tint\t3\t0\t3' \
  "$count_profile"

json_out="$("$SEQFU_BIN" tabcheck --json "$DATA_DIR/good.tsv")"
assert_contains "tabcheck --json reports pass status" "$json_out" '"Status":"pass"'
assert_contains "tabcheck --json reports tab separator" "$json_out" '"Separator":"tab"'

gzip -c "$DATA_DIR/good.tsv" > "$TMPDIR/good.tsv.gz"
gz_out="$("$SEQFU_BIN" tabcheck -H "$TMPDIR/good.tsv.gz")"
gz_row="$(printf '%s\n' "$gz_out" | sed -n '2p')"
assert_eq "tabcheck supports gzip input" \
  "$TMPDIR/good.tsv.gz"$'\tpass\ttab\tyes\t3\t3\t0\tok' \
  "$gz_row"

help_text="$("$SEQFU_BIN" tabcheck --help)"
assert_contains "tabcheck help documents --tab-view" "$help_text" "--tab-view"
assert_contains "tabcheck help documents --tab-viewer alias" "$help_text" "--tab-viewer"
assert_contains "tabcheck help documents --view-report" "$help_text" "--view-report"
assert_contains "tabcheck help documents --header" "$help_text" "--header MODE"
assert_contains "tabcheck help documents semicolon separator" "$help_text" "semicolon"
assert_contains "tabcheck help documents --full-help" "$help_text" "--full-help"

assert_exit_code "tabcheck rejects basename with abspath" 1 \
  "$SEQFU_BIN" tabcheck --basename --abspath "$DATA_DIR/good.tsv"
assert_exit_code "tabcheck rejects --tab-view with multiple inputs" 1 \
  "$SEQFU_BIN" tabcheck --tab-view "$DATA_DIR/good.tsv" "$DATA_DIR/noheader.tsv"
assert_exit_code "tabcheck rejects --tab-view with --view-report" 1 \
  "$SEQFU_BIN" tabcheck --tab-view --view-report "$DATA_DIR/good.tsv"
assert_exit_code "tabcheck rejects invalid header mode" 1 \
  "$SEQFU_BIN" tabcheck --header maybe "$DATA_DIR/good.tsv"
assert_exit_code "tabcheck rejects invalid separator specification" 1 \
  "$SEQFU_BIN" tabcheck --separator tabs "$DATA_DIR/good.tsv"

finish_tests
