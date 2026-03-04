#!/usr/bin/env bash

TESTS_TOTAL=0
TESTS_FAILED=0

pass() {
  TESTS_TOTAL=$((TESTS_TOTAL + 1))
  printf 'ok - %s\n' "$1"
}

fail() {
  TESTS_TOTAL=$((TESTS_TOTAL + 1))
  TESTS_FAILED=$((TESTS_FAILED + 1))
  printf 'not ok - %s\n' "$1"
  if [[ $# -gt 1 ]]; then
    printf '  %s\n' "$2"
  fi
}

assert_eq() {
  local label="$1"
  local expected="$2"
  local actual="$3"
  if [[ "$actual" == "$expected" ]]; then
    pass "$label"
  else
    fail "$label" "expected: [$expected] actual: [$actual]"
  fi
}

assert_contains() {
  local label="$1"
  local haystack="$2"
  local needle="$3"
  if [[ "$haystack" == *"$needle"* ]]; then
    pass "$label"
  else
    fail "$label" "did not find [$needle] in [$haystack]"
  fi
}

assert_file_equals() {
  local label="$1"
  local expected_file="$2"
  local actual_file="$3"

  local diff_out
  diff_out="$(diff -u "$expected_file" "$actual_file" || true)"
  if [[ -z "$diff_out" ]]; then
    pass "$label"
  else
    fail "$label" "$diff_out"
  fi
}

assert_exit_code() {
  local label="$1"
  local expected_code="$2"
  shift 2

  set +e
  "$@" >/dev/null 2>&1
  local actual_code=$?
  set -e

  if [[ "$actual_code" -eq "$expected_code" ]]; then
    pass "$label"
  else
    fail "$label" "expected exit $expected_code, got $actual_code"
  fi
}

finish_tests() {
  printf '\nsummary: %d run, %d failed\n' "$TESTS_TOTAL" "$TESTS_FAILED"
  [[ "$TESTS_FAILED" -eq 0 ]]
}
