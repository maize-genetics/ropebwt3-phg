#!/usr/bin/env bash
# Test suite of the pangenome variant caller (regsnp): see README.md, section "Tests".
#
#   run_tests.sh [--fast | --all] [-k SUBSTRING] [--tsv FILE] [-v]
#
# --fast (default)  tier 1 (unit fixtures, exact rows) and tier 2 (invariants, determinism): about a second
# --all             adds tier 3: simulated panel with planted biology, mutation tests, private pilot hook: a few minutes
# Environment: REGSNP_BIN (caller binary, default ../../ropebwt3-dev), REGSNP_TEST_THREADS (default 8, the most used),
# REGSNP_TEST_TMP (keep the work files there; default a temporary directory removed at exit),
# REGSNP_RUNNER (another caller: an executable called as RUNNER DIR PREFIX THREADS BED [options], see README),
# REGSNP_PRIVATE_PILOT (directory with pilot.conf and bands.tsv of a private data set; tier 3c is skipped without it).
# Prints a table (test, expected, measured, result) and exits non-zero when a test fails.
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
exec python3 "$HERE/tests/harness.py" "$@"
