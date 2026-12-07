## Summary

<!-- Briefly describe what this PR changes and why. -->

## Checklist

- [ ] `cargo fmt --all --check` passes
- [ ] `cargo clippy --workspace --all-targets -- -D warnings` passes (`0` warnings)
- [ ] `cargo doc --workspace --no-deps` builds cleanly
- [ ] `cargo test --workspace` passes offline
- [ ] `cargo run --release -p daksha-cli -- self-test` passes offline with zero external FITS files
- [ ] If archival CZTI data is available, `daksha-sentinel full-run` and `verification/verify_daksha_independent.py` pass
- [ ] Zero external C/C++/Fortran/OpenSSL runtime dependencies or hardcoded local paths introduced
