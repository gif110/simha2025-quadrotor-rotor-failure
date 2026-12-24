#!/usr/bin/env bash
set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUILD_DIR="${REPO_ROOT}/build"

echo "=== [1/4] Configuring & Building C++17 Targets ==="
cmake -S "${REPO_ROOT}" -B "${BUILD_DIR}"
cmake --build "${BUILD_DIR}" -j

echo ""
echo "=== [2/4] Running CTest Unit & Regression Suite ==="
(cd "${BUILD_DIR}" && ctest --output-on-failure -V)

echo ""
echo "=== [3/4] Running All 6 Paper Simulation Scenarios ==="
"${BUILD_DIR}/simha2025_sim" \
  --scenario all \
  --out-dir "${REPO_ROOT}/results" \
  "$@"

echo ""
echo "=== [4/4] Generating Figs. 3-19 & 3D Flight Animation ==="
(cd "${REPO_ROOT}" && \
  python3 scripts/plot_figures.py --results-dir results --curated-dir figures && \
  python3 scripts/make_animation.py --csv results/nominal_figure8.csv \
    --out results/plots/inverted_recovery_figure8.gif \
    --curated-out figures/inverted_recovery_figure8.gif \
    --stride 12 --fps 12)

echo ""
echo "All done! Full plots in ${REPO_ROOT}/results/plots/, curated showcase in ${REPO_ROOT}/figures/."
