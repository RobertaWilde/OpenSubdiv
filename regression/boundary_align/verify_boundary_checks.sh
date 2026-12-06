#!/usr/bin/env bash
#
# One-command verification for the OpenSubdiv boundary/corner alignment feature:
# configures a CPU-only Release build, builds the boundary_align test suite, the
# 1M-point performance gate and the diff CLI, then runs all three.
#
# Usage:
#   regression/boundary_align/verify_boundary_checks.sh [build_dir]
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
BUILD_DIR="${1:-/tmp/osd-boundary-verify-build}"

CMAKE="${CMAKE:-cmake}"
BUILD_JOBS="${BUILD_JOBS:-$(nproc 2>/dev/null || echo 4)}"

echo "== repo root : ${REPO_ROOT}"
echo "== build dir : ${BUILD_DIR}"

"${CMAKE}" -S "${REPO_ROOT}" -B "${BUILD_DIR}" \
    -DCMAKE_BUILD_TYPE=Release \
    -DNO_EXAMPLES=ON \
    -DNO_TUTORIALS=ON \
    -DNO_DOC=ON \
    -DNO_OPENGL=ON \
    -DNO_PTEX=ON \
    -DNO_OMP=ON

"${CMAKE}" --build "${BUILD_DIR}" --parallel "${BUILD_JOBS}" \
    --target boundary_align_test boundary_perf osd_boundary_diff

BIN_DIR="${BUILD_DIR}/bin"

echo
echo "== [1/3] functional regression (277 checks, four boundary cases + OSD cross-check)"
"${BIN_DIR}/boundary_align_test"

echo
echo "== [2/3] performance gate: 1,000,000 control points, one evaluation <= 3 s"
"${BIN_DIR}/boundary_perf"

echo
echo "== [3/3] difference comparison CLI against real OpenSubdiv Far"
"${BIN_DIR}/osd_boundary_diff" >/tmp/osd_boundary_diff_verify.log
tail -n 6 /tmp/osd_boundary_diff_verify.log

echo
echo "ALL BOUNDARY ALIGNMENT CHECKS PASSED"
