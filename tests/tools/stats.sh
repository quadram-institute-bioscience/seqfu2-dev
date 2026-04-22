#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." >/dev/null 2>&1 && pwd)"
source "$ROOT/tests/lib/assert.sh"

export SEQFU_QUIET=1
SEQFU_BIN="${SEQFU_BIN:-$ROOT/bin/seqfu}"
FASTQ="$ROOT/tests/data/fastq/simple.fastq"
FASTA="$ROOT/tests/data/fasta/simple.fasta"
BASES_DIR="$ROOT/tests/data/bases"
THOUSANDS_FASTA="$(mktemp "${TMPDIR:-/tmp}/seqfu-stats-thousands.XXXXXX.fa")"
trap 'rm -f "$THOUSANDS_FASTA"' EXIT

for i in $(seq 1 1001); do
  printf '>seq%s\nA\n' "$i" >>"$THOUSANDS_FASTA"
done

assert_exit_code "seqfu binary is runnable" 0 "$SEQFU_BIN" version

out_default="$("$SEQFU_BIN" stats "$FASTQ")"
default_header="$(printf '%s\n' "$out_default" | sed -n '1p')"
assert_eq "stats default header fields" \
  $'File\t#Seq\tTotal bp\tAvg\tN50\tN75\tN90\tauN\tMin\tMax' \
  "$default_header"

count_field="$(printf '%s\n' "$out_default" | awk -F'\t' 'NR==2 {print $2}')"
total_field="$(printf '%s\n' "$out_default" | awk -F'\t' 'NR==2 {print $3}')"
avg_field="$(printf '%s\n' "$out_default" | awk -F'\t' 'NR==2 {print $4}')"
aun_field="$(printf '%s\n' "$out_default" | awk -F'\t' 'NR==2 {print $8}')"
assert_eq "stats count for simple.fastq" "5" "$count_field"
assert_eq "stats total bp for simple.fastq" "20" "$total_field"
assert_eq "stats average length for simple.fastq" "4.00" "$avg_field"
assert_eq "stats auN for simple.fastq" "4.00" "$aun_field"

out_gc="$("$SEQFU_BIN" stats --gc -b "$FASTQ")"
gc_header="$(printf '%s\n' "$out_gc" | sed -n '1p')"
gc_value="$(printf '%s\n' "$out_gc" | awk -F'\t' 'NR==2 {print $11}')"
assert_eq "stats --gc adds GC header" \
  $'File\t#Seq\tTotal bp\tAvg\tN50\tN75\tN90\tauN\tMin\tMax\t%GC' \
  "$gc_header"
assert_eq "stats --gc on simple.fastq is 0.50" "0.50" "$gc_value"

out_index="$("$SEQFU_BIN" stats --index -b "$FASTQ")"
l50_value="$(printf '%s\n' "$out_index" | awk -F'\t' 'NR==2 {print $11}')"
l75_value="$(printf '%s\n' "$out_index" | awk -F'\t' 'NR==2 {print $12}')"
l90_value="$(printf '%s\n' "$out_index" | awk -F'\t' 'NR==2 {print $13}')"
assert_eq "stats --index L50" "3" "$l50_value"
assert_eq "stats --index L75" "4" "$l75_value"
assert_eq "stats --index L90" "5" "$l90_value"

out_csv="$("$SEQFU_BIN" stats --csv -b "$FASTQ")"
csv_header="$(printf '%s\n' "$out_csv" | sed -n '1p')"
assert_eq "stats --csv uses comma delimiter" \
  "File,#Seq,Total bp,Avg,N50,N75,N90,auN,Min,Max" \
  "$csv_header"

out_thousands="$("$SEQFU_BIN" stats -t -b "$THOUSANDS_FASTA")"
thousands_count="$(printf '%s\n' "$out_thousands" | awk -F'\t' 'NR==2 {print $2}')"
thousands_total="$(printf '%s\n' "$out_thousands" | awk -F'\t' 'NR==2 {print $3}')"
assert_eq "stats -t formats count with thousands separators" "1,001" "$thousands_count"
assert_eq "stats -t formats total bp with thousands separators" "1,001" "$thousands_total"

out_thousands_nice="$("$SEQFU_BIN" stats -nt -b "$THOUSANDS_FASTA")"
assert_contains "stats -nt preserves full count value" "$out_thousands_nice" "1,001"

out_t1="$("$SEQFU_BIN" stats --threads 1 "$FASTQ" "$FASTA")"
out_t2="$("$SEQFU_BIN" stats --threads 2 "$FASTQ" "$FASTA")"
assert_eq "stats --threads 1 and 2 produce identical output" "$out_t1" "$out_t2"
out_t2_short="$("$SEQFU_BIN" stats -T 2 "$FASTQ" "$FASTA")"
assert_eq "stats -T alias matches --threads output" "$out_t2" "$out_t2_short"

sorted_tot="$("$SEQFU_BIN" stats -b --sort-by tot \
  "$BASES_DIR/base_g.fa" "$BASES_DIR/base_at.fa" | awk -F'\t' 'NR==2 || NR==3 {print $1}')"
assert_eq "stats --sort-by tot sorts descending by default" $'base_at\nbase_g' "$sorted_tot"

sorted_tot_rev="$("$SEQFU_BIN" stats -b --sort-by tot --reverse \
  "$BASES_DIR/base_g.fa" "$BASES_DIR/base_at.fa" | awk -F'\t' 'NR==2 || NR==3 {print $1}')"
assert_eq "stats --sort-by tot --reverse flips order" $'base_g\nbase_at' "$sorted_tot_rev"

assert_exit_code "stats rejects invalid sort key" 1 \
  "$SEQFU_BIN" stats --sort-by invalid "$FASTQ"

json_out="$("$SEQFU_BIN" stats --json "$FASTQ")"
assert_contains "stats --json contains numeric Count field" "$json_out" '"Count":5'
assert_contains "stats --json contains numeric N50 field" "$json_out" '"N50":4'

markdown_out="$("$SEQFU_BIN" stats --markdown -b "$FASTQ")"
markdown_header="$(printf '%s\n' "$markdown_out" | sed -n '1p')"
markdown_sep="$(printf '%s\n' "$markdown_out" | sed -n '2p')"
markdown_row="$(printf '%s\n' "$markdown_out" | sed -n '3p')"
assert_eq "stats --markdown header row" \
  '| File | #Seq | Total bp | Avg | N50 | N75 | N90 | auN | Min | Max |' \
  "$markdown_header"
assert_eq "stats --markdown separator row" \
  '| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |' \
  "$markdown_sep"
assert_eq "stats --markdown data row" \
  '| simple | 5 | 20 | 4.00 | 4 | 4 | 4 | 4.00 | 4 | 4 |' \
  "$markdown_row"

help_text="$("$SEQFU_BIN" stats --help)"
assert_contains "stats help documents --tab-viewer" "$help_text" "--tab-viewer"
assert_contains "stats help documents --interactive-table alias" "$help_text" "--interactive-table"
assert_contains "stats help documents --abspath alias" "$help_text" "--abspath"
assert_contains "stats help documents --markdown" "$help_text" "--markdown"
assert_contains "stats help documents --full-help" "$help_text" "--full-help"

assert_exit_code "stats rejects --tab-viewer with --nice" 1 \
  "$SEQFU_BIN" stats -V -n "$FASTQ"
assert_exit_code "stats accepts --interactive-table alias in conflict checks" 1 \
  "$SEQFU_BIN" stats --interactive-table -n "$FASTQ"
assert_exit_code "stats rejects --markdown with --json" 1 \
  "$SEQFU_BIN" stats --markdown --json "$FASTQ"
assert_exit_code "stats rejects --markdown with --noheader" 1 \
  "$SEQFU_BIN" stats --markdown --noheader "$FASTQ"
assert_exit_code "stats rejects --basename with --abspath alias" 1 \
  "$SEQFU_BIN" stats --abspath -b "$FASTQ"

set +e
partial_out="$("$SEQFU_BIN" stats "$FASTQ" "$ROOT/tests/data/fastq/missing.fastq" 2>/dev/null)"
partial_status=$?
set -e
assert_eq "stats returns non-zero when one input is missing" "1" "$partial_status"
partial_rows="$(printf '%s\n' "$partial_out" | awk 'END{print NR}')"
assert_eq "stats still prints valid rows for existing files" "2" "$partial_rows"

finish_tests
