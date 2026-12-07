#!/usr/bin/env bash
set -euo pipefail

# End-to-end verification suite for daksha-sentinel.

SKIP_CARGO_TESTS=0
for arg in "$@"; do
  case "$arg" in
    --skip-cargo-tests) SKIP_CARGO_TESTS=1 ;;
    -h|--help)
      echo "Usage: $(basename "$0") [--skip-cargo-tests]"
      echo "Set DAKSHA_DATA_ROOT=/path/to/data to also run full archival 4-obs catalog & independent NumPy checks."
      exit 0
      ;;
    *) echo "Unknown option: $arg" >&2; exit 2 ;;
  esac
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
DATA_ROOT="${DAKSHA_DATA_ROOT:-}"
PY="${PYTHON:-$(command -v python3 || command -v python || true)}"
VERIFY_TMP="${VERIFY_TMP:-${TMPDIR:-/tmp}/daksha_sentinel_verify}"
FRESH_PREFIX="${FRESH_PREFIX:-${TMPDIR:-/tmp}/daksha_sentinel_install}"

rm -rf "${VERIFY_TMP}" "${FRESH_PREFIX}"
mkdir -p "${VERIFY_TMP}"

echo "=== [1/5] Toolchain & Environment Check ==="
rustc --version
cargo --version
echo "ROOT_DIR=${ROOT_DIR}"
echo "DAKSHA_DATA_ROOT=${DATA_ROOT:-<unset>}"
echo "CARGO_TARGET_DIR=${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"

echo "=== [2/5] Formatting, Clippy, Rustdoc, Tests & Release Build ==="
cd "${ROOT_DIR}"
cargo fmt --all --check
cargo clippy --workspace --all-targets -- -D warnings
cargo doc --workspace --no-deps
if [[ "${SKIP_CARGO_TESTS}" -eq 0 ]]; then
  cargo test --workspace
else
  echo "SKIPPED cargo test --workspace (--skip-cargo-tests)"
fi
cargo build --release -p daksha-cli

TARGET_DIR="${CARGO_TARGET_DIR:-${ROOT_DIR}/target}"
BIN="${TARGET_DIR}/release/daksha-sentinel"
if [[ ! -x "${BIN}" && -x "${TARGET_DIR}/release/daksha-sentinel.exe" ]]; then
  BIN="${TARGET_DIR}/release/daksha-sentinel.exe"
fi
if [[ ! -x "${BIN}" ]]; then
  echo "FAIL: Missing standalone binary at ${BIN}" >&2
  exit 1
fi

echo "=== [3/5] Zero-C/Fortran Dependency Audit & Fresh Installer Smoke Test ==="
PREFIX="${FRESH_PREFIX}" bash "${ROOT_DIR}/scripts/install.sh" --prefix "${FRESH_PREFIX}"
INSTALLED_BIN="${FRESH_PREFIX}/bin/daksha-sentinel"
if [[ ! -x "${INSTALLED_BIN}" && -x "${FRESH_PREFIX}/bin/daksha-sentinel.exe" ]]; then
  INSTALLED_BIN="${FRESH_PREFIX}/bin/daksha-sentinel.exe"
fi

echo "=== [4/5] Offline Synthetic-Truth Self-Test (Zero External Data) ==="
(cd "${VERIFY_TMP}" && "${INSTALLED_BIN}" self-test)

echo "=== [5/5] Optional Archival 4-Obs Full Run & Independent NumPy Cross-Check ==="
if [[ -n "${DATA_ROOT}" && -d "${DATA_ROOT}" ]]; then
  RESULTS_JSON="${VERIFY_TMP}/daksha_results.json"
  SUMMARY_JSON="${VERIFY_TMP}/daksha_verification_summary.json"
  "${INSTALLED_BIN}" full-run --data-root "${DATA_ROOT}" --output "${RESULTS_JSON}"
  if [[ -n "${PY}" ]] && "${PY}" -c "import numpy" >/dev/null 2>&1; then
    "${PY}" "${ROOT_DIR}/verification/verify_daksha_independent.py" \
      --results "${RESULTS_JSON}" \
      --data-root "${DATA_ROOT}" \
      --output "${SUMMARY_JSON}"
  else
    echo "SKIPPED verify_daksha_independent.py (python3 with numpy not available)"
  fi
else
  echo "SKIPPED: Set DAKSHA_DATA_ROOT to run full archival 4-observation catalog verification."
fi

echo "ALL VERIFICATION CHECKS PASSED!"
