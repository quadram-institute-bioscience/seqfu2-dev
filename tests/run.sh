#!/usr/bin/env bash
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." >/dev/null 2>&1 && pwd)"

FAILED=0
SUITES_TOTAL=0
SUITES_FAILED=0
TESTS_TOTAL=0
TESTS_FAILED=0

for test_script in "$ROOT"/tests/tools/*.sh; do
  SUITES_TOTAL=$((SUITES_TOTAL + 1))
  echo "==> $(basename "$test_script")"
  set +e
  output="$(bash "$test_script" 2>&1)"
  status=$?
  set -e
  printf '%s\n' "$output"

  run_count="$(printf '%s\n' "$output" | grep -Ec '^(ok|not ok) - ' || true)"
  fail_count="$(printf '%s\n' "$output" | grep -Ec '^not ok - ' || true)"
  TESTS_TOTAL=$((TESTS_TOTAL + run_count))
  TESTS_FAILED=$((TESTS_FAILED + fail_count))

  if [[ "$status" -ne 0 ]]; then
    FAILED=1
    SUITES_FAILED=$((SUITES_FAILED + 1))
  fi
  echo
done

echo "Grand total: ${TESTS_TOTAL} run, ${TESTS_FAILED} failed (across ${SUITES_TOTAL} suite(s), ${SUITES_FAILED} failed)."

if [[ "$FAILED" -ne 0 ]]; then
  echo "One or more test suites failed."
  exit 1
fi

echo "All test suites passed."
