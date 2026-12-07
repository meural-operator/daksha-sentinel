#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"

PREFIX="${PREFIX:-${HOME}/.local}"
SKIP_SMOKE=0

usage() {
  cat <<EOF
Zero-patch standalone installer for daksha-sentinel.

Usage: $(basename "$0") [--prefix <dir>] [--skip-smoke]

Options:
  --prefix <dir>   Install directory prefix (default: \$PREFIX or \$HOME/.local)
  --skip-smoke     Skip post-install binary verification & offline self-test
  -h, --help       Show this help

Environment variables:
  PREFIX           Alternative way to specify installation prefix (no sudo required)
EOF
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --prefix)
      if [[ $# -lt 2 ]]; then
        echo "ERROR: --prefix requires a directory argument" >&2
        usage; exit 1
      fi
      PREFIX="$2"; shift 2 ;;
    --prefix=*) PREFIX="${1#*=}"; shift ;;
    --skip-smoke) SKIP_SMOKE=1; shift ;;
    -h|--help) usage; exit 0 ;;
    *) echo "Unknown argument: $1" >&2; usage; exit 1 ;;
  esac
done

if ! command -v cargo >/dev/null 2>&1; then
  echo "ERROR: cargo not found on PATH. Install Rust (https://rustup.rs) and retry." >&2
  exit 1
fi

echo "==> Building standalone daksha-sentinel binary (--release, zero C/CFITSIO/HEASoft deps)..."
cargo build --release -p daksha-cli --manifest-path "$ROOT_DIR/Cargo.toml"

TARGET_DIR="${CARGO_TARGET_DIR:-$ROOT_DIR/target}"
SRC_BIN="$TARGET_DIR/release/daksha-sentinel"
EXE_EXT=""
if [[ ! -x "$SRC_BIN" && -x "$TARGET_DIR/release/daksha-sentinel.exe" ]]; then
  SRC_BIN="$TARGET_DIR/release/daksha-sentinel.exe"
  EXE_EXT=".exe"
fi
if [[ ! -x "$SRC_BIN" ]]; then
  echo "ERROR: built binary not found at $SRC_BIN" >&2
  exit 1
fi

BIN_DIR="$PREFIX/bin"
DST_BIN="$BIN_DIR/daksha-sentinel${EXE_EXT}"
mkdir -p "$BIN_DIR"
install -m 0755 "$SRC_BIN" "$DST_BIN"
echo "==> Installed: $DST_BIN"

if [[ "$SKIP_SMOKE" -eq 0 ]]; then
  echo "==> Verifying standalone binary..."
  "$DST_BIN" --version
  "$DST_BIN" --help >/dev/null
  "$DST_BIN" self-test --help >/dev/null
  "$DST_BIN" full-run --help >/dev/null

  FORBIDDEN_LIBS='cfitsio|heasoft|glog|pil|gfortran|lapack|openssl|libssl|libcrypto'
  if command -v ldd >/dev/null 2>&1; then
    echo "==> Shared library audit (ldd):"
    LDD_OUT="$(ldd "$DST_BIN" 2>&1 || true)"
    echo "$LDD_OUT" | sed 's/^/    /'
    if echo "$LDD_OUT" | grep -qiE "$FORBIDDEN_LIBS"; then
      echo "ERROR: unexpected external C/Fortran/OpenSSL runtime dependency detected!" >&2
      exit 1
    fi
  elif command -v otool >/dev/null 2>&1; then
    echo "==> Shared library audit (otool -L):"
    OTOOL_OUT="$(otool -L "$DST_BIN" 2>&1 || true)"
    echo "$OTOOL_OUT" | sed 's/^/    /'
    if echo "$OTOOL_OUT" | grep -qiE "$FORBIDDEN_LIBS"; then
      echo "ERROR: unexpected external C/Fortran/OpenSSL runtime dependency detected!" >&2
      exit 1
    fi
  else
    echo "==> Skipping POSIX shared-library audit (neither ldd nor otool found)."
  fi

  echo "==> Running offline synthetic-truth self-test..."
  "$DST_BIN" self-test
  echo "==> Verification passed (zero external CFITSIO/HEASoft/glog/OpenSSL dependencies)."
fi

case ":${PATH}:" in
  *":${BIN_DIR}:"*) ;;
  *)
    echo ""
    echo "NOTE: Add $BIN_DIR to your PATH to invoke 'daksha-sentinel' directly:"
    echo "  export PATH=\"$BIN_DIR:\$PATH\""
    ;;
esac
