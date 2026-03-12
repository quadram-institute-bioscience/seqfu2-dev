#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
INPUT="$ROOT/tests/data/derep/input.fa"

EXPECTED_DEFAULT="$ROOT/tests/data/derep/expected_default_min2.fa"
EXPECTED_IGNORE="$ROOT/tests/data/derep/expected_ignore_size_min2.fa"
EXPECTED_KEEP="$ROOT/tests/data/derep/expected_keep_name_min4.fa"
EXPECTED_COMMENT_LEN="$ROOT/tests/data/derep/expected_comment_len_min4.fa"

TMPDIR="$(mktemp -d)"
trap 'rm -rf "$TMPDIR"' EXIT

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

"$SEQFU_BIN" derep --min-size 2 "$INPUT" > "$TMPDIR/default.fa"
assert_file_equals "derep default abundance parsing with --min-size" \
  "$EXPECTED_DEFAULT" "$TMPDIR/default.fa"

"$SEQFU_BIN" derep --ignore-size --min-size 2 "$INPUT" > "$TMPDIR/ignore.fa"
assert_file_equals "derep --ignore-size disables size=INT weights" \
  "$EXPECTED_IGNORE" "$TMPDIR/ignore.fa"

"$SEQFU_BIN" derep --keep-name --min-size 4 "$INPUT" > "$TMPDIR/keep.fa"
assert_file_equals "derep --keep-name keeps first header and strips size annotation" \
  "$EXPECTED_KEEP" "$TMPDIR/keep.fa"

"$SEQFU_BIN" derep --size-as-comment --add-len --min-size 4 "$INPUT" > "$TMPDIR/comment_len.fa"
assert_file_equals "derep --size-as-comment and --add-len formatting" \
  "$EXPECTED_COMMENT_LEN" "$TMPDIR/comment_len.fa"

"$SEQFU_BIN" derep --ignore-size --min-size 2 --min-length 4 --max-length 4 "$INPUT" > "$TMPDIR/len_filter.fa"
assert_file_equals "derep length filters keep only 4-mer representatives" \
  "$EXPECTED_IGNORE" "$TMPDIR/len_filter.fa"

wrapped_out="$("$SEQFU_BIN" derep --min-size 4 --line-width 2 "$INPUT")"
assert_eq "derep --line-width wraps representative sequences" \
  $'>seq.1;size=5\nTT\nTT\n>seq.2;size=4\nAC\nGT' \
  "$wrapped_out"

md5_out="$("$SEQFU_BIN" derep --md5 --min-size 5 "$INPUT")"
md5_header="$(printf '%s\n' "$md5_out" | sed -n '1p')"
if [[ "$md5_header" =~ ^\>[0-9a-f]{32}\ size=5$ ]]; then
  pass "derep --md5 emits 32-char lowercase hash name"
else
  fail "derep --md5 emits 32-char lowercase hash name" "header: [$md5_header]"
fi

META_JSON="$TMPDIR/meta.json"
"$SEQFU_BIN" derep --json "$META_JSON" --min-size 5 "$INPUT" >/dev/null
meta_text="$(cat "$META_JSON")"
assert_contains "derep --json metadata contains TTTT cluster hash" \
  "$meta_text" "2f803268a6367d0943978eb5f84cc62e"
assert_contains "derep --json metadata stores source sequence names" \
  "$meta_text" "\"seqD;size=2;\""

help_text="$("$SEQFU_BIN" derep --help)"
assert_contains "derep help groups filtering options" "$help_text" "Input and filtering:"
assert_contains "derep help groups naming options" "$help_text" "Representative naming:"
assert_contains "derep help documents --full-help" "$help_text" "--full-help"

assert_exit_code "derep rejects max-length < min-length" 1 \
  "$SEQFU_BIN" derep --min-length 10 --max-length 2 "$INPUT"
assert_exit_code "derep rejects invalid numeric values" 1 \
  "$SEQFU_BIN" derep --min-size NaN "$INPUT"

finish_tests
