# Contributing to `daksha-sentinel`

Thank you for your interest in contributing to `daksha-sentinel`!

## Prerequisites & Toolchain

- **Rust MSRV**: `1.88` or newer (`rustup` via [https://rustup.rs](https://rustup.rs)) with `rustfmt` and `clippy`.
- **Zero External C/Fortran/OpenSSL Policy**: `daksha-sentinel` builds into a standalone pure-Rust binary with zero external C/C++/Fortran scientific libraries (`cfitsio`, `heasoft`, `glog`, `pil`, `gfortran`, OpenSSL).

## Development & Verification Workflow

1. **Formatting & Strict Linting**
   ```bash
   cargo fmt --all --check
   cargo clippy --workspace --all-targets -- -D warnings
   cargo doc --workspace --no-deps
   ```
2. **Offline Unit Tests & Synthetic Self-Test** (zero external FITS files required)
   ```bash
   cargo test --workspace
   cargo run --release -p daksha-cli -- self-test
   ```
3. **Full End-to-End Verification Script**
   ```bash
   ./scripts/verify_all.sh
   ```
4. **Archival Flight Data & Independent NumPy Cross-Check** (optional, requires ISSDC CZTI observations + CALDB)
   ```bash
   cargo run --release -p daksha-cli -- full-run --data-root /path/to/data --output ./daksha_results.json
   python3 verification/verify_daksha_independent.py --results ./daksha_results.json --data-root /path/to/data
   ```

## Pull Request Guidelines

- Keep changes focused and well-tested; add unit or synthetic-truth regression tests covering edge cases.
- Any modification to polarimetry, GRB duration, or coded-mask imaging algorithms must preserve deterministic output and independent Python/NumPy parity (`< 1e-9` algebraic / raw-FITS agreement).
- Never commit FITS data products, CALDB files, or hardcoded local workstation paths.
