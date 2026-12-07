# Changelog

All notable changes to `daksha-sentinel` will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.1.0] - 2026-12-07

### Added
- **2-crate pure-Rust workspace**: `daksha-core` and `daksha-cli` (`daksha-sentinel` binary), built on [`astrosat-fits`](https://github.com/meural-operator/astrosat-rs) and `rustfft` with zero external C/C++/Fortran/OpenSSL runtime dependencies.
- **Constant-memory CZTI telemetry streaming (`daksha_core::io`)**: Single-pass `1 MB` buffered `Q0–Q3` event streaming (`33`-byte OGIP rows) with `O(log N)` binary-search epoch seeking, `TZERO = 32768` unsigned 16-bit FITS decoding, integer-second `VETOSPECTRUM` frame-collision averaging, ISRO `64 × 64` coded-aperture mask reader, and a deterministic 50%-open `64 × 64` synthetic coded mask for offline CI verification.
- **Blind all-sky CsI(Tl) Veto GRB sentinel & Daksha BNS trade (`daksha_core::grb_sentinel`)**: Multi-timescale (`1 s`, `5 s`, `20 s`) two-sided quiescent background trigger rejecting `56/56` orbital artifacts (`50` SAA ramps + `6` isolated `~59 ms` timestamp-boundary collisions) while blindly recovering cosmological `GRB 180120A` (`2018-01-20T04:58:13Z`, `31.7σ`), automatic standard-GTI burst-excision forensics, unclipped cumulative-fluence `T90`/`T50` with 500-trial bootstrap, and symmetric real-background Bhalerao et al. (2024) ISRO Daksha vs. AstroSat CZTI short-GRB completeness curves.
- **Hard X-ray `100–380 keV` Compton polarimetry (`daksha_core::polarimetry`)**: 3D polarized Klein–Nishina CdZnTe Monte Carlo transport (`10^6` photons, tabulated NIST XCOM attenuation with Cd/Te K-edges and Leg-2 photo + secondary Compton attenuation), strictly isolated 2-pixel cluster extraction with shared/union bad-pixel masking, 4-parameter orthogonal dual-baseline Stokes WLS eliminating `cos(4φ)` charge-sharing mismatch, exact Laplace-marginalized 2D Bayes Factor, exact finite-$T_B$ Weisskopf `MDP_99`, and interleaved 60 s real-flight split-half null control.
- **2D coded-aperture sky imaging (`daksha_core::imaging`)**: `4×` Fourier-oversampled `BalCC` with verified `Q2/Q3` hardware registration (`δy = −1` px), iterative Högbom-style coded-mask CLEAN sidelobe deconvolution, and parabolic sub-pixel centroiding resolving the legacy `cztimage` crash on `GX 339–4` (`ObsID 9000004222`).
- **Verification & Documentation**: Flagship technical report (`docs/technical_report.md`) with five 300-DPI figures, standalone Python/NumPy verification script (`verification/verify_daksha_independent.py`), zero-patch installer (`scripts/install.sh`), end-to-end verification harness (`scripts/verify_all.sh`), and cross-platform GitHub Actions CI.
