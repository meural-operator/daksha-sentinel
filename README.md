<p align="center">
  <img src="assets/banner.svg" alt="daksha-sentinel — Pure-Rust ISRO AstroSat CZTI &amp; Daksha GRB Sentinel, Compton Polarimeter, and Coded-Mask Sky Imager" width="100%">
</p>

<h1 align="center"><code>daksha-sentinel</code></h1>

<p align="center">
  <strong>Pure-Rust autonomous all-sky Gamma-Ray Burst sentinel, 3D NIST-XCOM 100–380 keV Compton scattering polarimeter, and 2D coded-aperture sky imager for ISRO AstroSat CZTI &amp; Daksha.</strong>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25067498"><img src="https://zenodo.org/badge/DOI/10.5281/zenodo.25067498.svg" alt="DOI"></a>
  <a href="https://github.com/meural-operator/daksha-sentinel/actions/workflows/ci.yml"><img src="https://github.com/meural-operator/daksha-sentinel/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
  <a href="LICENSE-MIT"><img src="https://img.shields.io/badge/license-MIT%20%2F%20Apache--2.0-blue.svg" alt="License: MIT OR Apache-2.0"></a>
</p>

---

## Overview

Identifying hard X-ray transients, measuring prompt Gamma-Ray Burst (GRB) polarization, and reconstructing coded-aperture sky maps from AstroSat CZTI telemetry requires combining active-veto light-curve screening, unclipped Compton scatter extraction, and mask deconvolution.

`daksha-sentinel` implements all three stages in a **standalone ~3.3 MB Rust binary** built on [`astrosat-fits`](https://github.com/meural-operator/astrosat-rs) and `rustfft`, linked only against standard system libraries (no HEASoft, CFITSIO, or Fortran dependencies):

- **All-Sky Two-Sided Quiescent CsI(Tl) Veto GRB Sentinel:** Multi-timescale (`1 s`, `5 s`, `20 s`) 4-quadrant trigger with integer-second frame-collision averaging and strict pre/post quiescent orbital wings, rejecting **`56/56`** artifacts produced by a naive single-sided baseline (`50` South Atlantic Anomaly ramps + `6` isolated `~59 ms` timestamp-boundary collisions) across `157.3 ks` (`43.7 hr`) in **`4.85 s`** (`28,430×` real time).
- **Unclipped Multi-Band Burst Recovery & GTI Forensics:** Constant-memory (`1 MB`) streaming with `O(log N)` binary-search epoch seeking over multi-GB `level2_bc.evt` files (`289 ms`), exposing and bypassing standard-pipeline Good Time Interval (GTI) rate screening that excised **both** bright prompt pulses of `GRB 180120A` (`[-2, +8] s` and `[+14, +23] s`).
- **3D NIST-XCOM Klein–Nishina & Dual-Baseline Stokes Polarimetry (`100–380 keV`):** First-principles 3D CdZnTe Monte Carlo transport (`10^6` photons per spectrum using NIST XCOM attenuation with Cd `26.71 keV` / Te `31.81 keV` K-edges and full Leg-2 photo + secondary Compton attenuation) calibrating edge ($\mu_{100,\mathrm{edge}} = 0.342$) vs. diagonal ($\mu_{100,\mathrm{diag}} = 0.542$) responses, paired with 4-parameter orthogonal dual-baseline Stokes fitting (`B_edge`, `B_diag`) eliminating `cos(4φ)` charge-sharing bias, exact Laplace-marginalized 2D Bayes Factor, and finite-$T_B$ $\mathrm{MDP}_{99}$.
- **Memory-Safe `4×` Fourier-Oversampled `BalCC` + Iterative CLEAN Imaging:** Pure-Rust 2D coded-aperture reconstruction on ISRO's official `64 × 64` tantalum mask with verified `Q2/Q3` hardware registration (`δy = −1` pixel), delivering sub-pixel **`1.8'`** Crab astrometry, **`1.47×`** CLEAN sidelobe suppression, and **`18.9σ`** recovery of **`GX 339–4`** (`ObsID 9000004222`) where legacy C++ `cztimage` crashes with a segmentation fault.
- **Real-Background ISRO Daksha BNS Counterpart Trade Engine:** Symmetric local over-dispersion (`1.15`, `8σ`) completeness Monte Carlo anchored on live orbital background (`1,572 ± 186 counts s⁻¹`) benchmarking AstroSat CZTI Veto (`1.0 s`) against ISRO's proposed **Daksha** Medium Energy Package (`1,300 cm²`, `4.5×` background, `1 µs` photon tagging; Bhalerao et al. 2024).

---

## Quickstart

### Prerequisites
Only a Rust toolchain (`rustc >= 1.88` + `cargo` via [rustup.rs](https://rustup.rs)) — **no C/C++/Fortran scientific libraries required**.

### Install (No `sudo` Required)

```bash
git clone https://github.com/meural-operator/daksha-sentinel.git
cd daksha-sentinel

# Installs to $HOME/.local/bin/daksha-sentinel, audits linkage, and runs offline self-test
./scripts/install.sh

# Or build directly with Cargo
cargo build --release -p daksha-cli
./target/release/daksha-sentinel self-test
```

---

## CLI Usage

<details open>
<summary><strong>Offline Synthetic Self-Test, Full Archival Catalog Run &amp; Independent Verification</strong></summary>

```bash
# 1. Offline synthetic-truth self-test (zero external FITS files required;
#    uses a deterministic 50%-open 64x64 coded mask if CALDB is absent)
daksha-sentinel self-test

# Optionally verify coded-mask shift localization on ISRO's official CZTI CALDB mask
daksha-sentinel self-test --data-root /path/to/astrosat/data

# 2. Full 4-observation archival ISRO AstroSat CZTI catalog run & JSON export
daksha-sentinel full-run \
  --data-root /path/to/astrosat/data \
  --output ./daksha_results.json

# 3. Independent Python/NumPy cross-verification (Stokes WLS, Laplace BF, MDP_99,
#    unclipped T90/T50, plus optional raw-FITS 2D FFT BalCC + CLEAN maps)
python3 verification/verify_daksha_independent.py \
  --results ./daksha_results.json \
  --data-root /path/to/astrosat/data \
  --output ./daksha_verification_summary.json
```

</details>

---

## Science Validation on Real AstroSat Flight Telemetry

`daksha-sentinel` was validated end-to-end across **four archival ISRO AstroSat CZTI observations** totaling **`157.3 ks` (`43.7 hr`, `~27` low-Earth orbits; `137.9 ks` live 4-quadrant Veto coverage)** and **`14.9 million` imaged hard X-ray photons**. See the complete [Technical Report](docs/technical_report.md) for derivations, methodology, limitations, and full verification tables.

### 1. Multi-Observation Flight Discovery, Polarimetry & Coded-Mask Summary

| Archival Target | ObsID | Elapsed / Live (ks) | Blind GRB Sentinel (`Naive FA Rejected`) | Coded-Mask Imaging (`BalCC` $\to$ `CLEAN`) | Centroid Offset | Hard X-Ray Polarimetry (`100–380 keV`, Dual-Baseline) |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Mrk 421 + GRB 180120A** | `9000001852` | `85.5 / 73.6` | **1 (`GRB 180120A`, `31.7σ`)**<br>(`35/35` FA rejected) | `2.7σ` (off-burst blank sky) | Undetected control | **GRB 180120A:** `+655.9` pairs (`16.7σ`), $PF = 30.8 \pm 20.4\%$ (`BF = 0.76`, on-axis)<br>**Split-Half Null (`639,409` pairs):** $PF_{\mathrm{sys}} = 0.38 \pm 1.06\%$ (**`BF = 0.012`**) |
| **Crab Nebula & Pulsar** | `9000002432` | `11.1 / 10.6` | `0` (`4/4` FA rejected) | `43.9σ` $\to$ **`53.5σ`** (`20–100 keV`)<br>`28.1σ` $\to$ **`30.5σ`** (`50–100 keV`) | **`1.8'`** (`0.10` px)<br>**`2.1'`** (`0.12` px) | **Single `9.86 ks` Orbit:** `+9,124` pairs (`15.6σ`)<br>$PF = 67.4 \pm 39.9\text{ (stat)} \pm 25.2\text{ (sys)}\%$ (`BF = 1.78`, `0.73σ` vs. Vadawale+18) |
| **Centaurus X–3** | `9000000954` | `32.3 / 30.3` | `0` (`10/10` FA rejected) | **`7.0σ`** (`20–40 keV`) | **`3.3'`** (`0.19` px) | Persistent soft-cutoff pulsar (`27.6 keV` cyclotron cutoff) |
| **GX 339–4** | `9000004222` | `28.5 / 23.5` | `0` (`7/7` FA rejected) | `18.5σ` $\to$ **`18.9σ`** (`20–100 keV`) | **`16.2'`** (`11.30'` hdr) | Rising low-hard-state BH (resolves legacy `cztimage` SIGSEGV) |

- **Blind `GRB 180120A` Discovery & Duration Parity:** Triggered blindly at **`2018-01-20T04:58:13Z`** (`MET 254,120,293 s`, **exact `0.0 s` match** to `GCN 22367 / 22370`), recovering **`+10,137`** net `20–380 keV` CZT photons (`58.7σ` det / `50.7σ` net SNR), **`+655.9`** unified isolated `100–380 keV` Compton pairs (`16.7σ` net / `22.1σ` det), and unclipped cumulative-fluence **$T_{90} = 22.50 \pm 0.50\text{ s}$** ($T_{50} = 16.43\text{ s}$; `0.58σ` agreement with `GCN 22370`: `24.9 ± 4.1 s`).
- **Independent Raw-FITS NumPy Verification & Throughput:** Independent Python/NumPy recalculation directly from raw archival FITS event tables matches all five `4×`-oversampled `BalCC` and `CLEAN` sky maps (`14,896,847` photons, `0` photon discrepancy) to **`≤ 1.24 × 10⁻¹³`** (`BalCC`) and **`≤ 1.07 × 10⁻¹³`** (`CLEAN`), dual-baseline Stokes/Laplace `BF` to `< 1.5 × 10⁻¹⁴`, and finite-$T_B$ `MDP_99` / $T_{90}$ to `< 10⁻¹⁶`. Complete 4-observation end-to-end execution takes **`58.02 s`** (`2,378×` faster than real-time acquisition).

### 2. Symmetric Real-Background ISRO Daksha vs. AstroSat CZTI BNS Trade Study

Anchored on archival non-SAA Veto background (`1,572 ± 186 counts s⁻¹`, symmetric `1.15` over-dispersion, `8.0σ` trigger) using Bhalerao et al. (2024) single-satellite Daksha MEP parameters (`1,300 cm²`, `4.5×` dome background, `1 µs` event-mode photon tagging vs. AstroSat `1.0 s` Veto cadence):

| Burst Duration Class | AstroSat CZTI Veto $F_{90}$ ($\text{erg cm}^{-2}$) | Daksha 1-Sat MEP $F_{90}$ ($\text{erg cm}^{-2}$) | 1-Sat Fluence Gain | 1-Sat BNS Horizon ($d_L$) | 1-Sat Volume ($d_L^3$) | Twin-Sat All-Sky Reach (`×1.9` Sky) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **`0.2 s` Short GRB** (BNS Merger Class) | **`2.42 × 10⁻⁷`** | **`7.25 × 10⁻⁸`** | **`3.34×`** | **`1.83×`** | **`6.1×`** | **`~11.6×`** |
| **`1.0 s` Short/Medium GRB** (Matched) | `2.49 × 10⁻⁷` | `1.67 × 10⁻⁷` | `1.49×` | `1.22×` | `1.82×` | `~3.5×` |
| **`5.0 s` Long GRB** (Matched) | `5.45 × 10⁻⁷` | `3.53 × 10⁻⁷` | `1.54×` | `1.24×` | `1.92×` | `~3.6×` |

### 3. Selected Validation Figures

| Blind Discovery & Unclipped Recovery of `GRB 180120A` | `100–380 keV` Dual-Baseline Compton Polarimetry |
| :---: | :---: |
| <img src="assets/daksha_fig1_grb180120a_discovery.png" alt="Blind discovery and unclipped recovery of cosmological GRB 180120A" width="100%"> | <img src="assets/daksha_fig2_compton_polarimetry.png" alt="100-380 keV dual-baseline Compton polarimetry on GRB 180120A, Crab, and Null Control" width="100%"> |

| 2D Coded-Aperture Sky Imaging (`BalCC` + `CLEAN`) | Real-Orbit False-Alarm Rejection & Daksha BNS Trade |
| :---: | :---: |
| <img src="assets/daksha_fig3_coded_mask_sky_imaging.png" alt="2D coded-aperture hard X-ray sky imaging across Crab, Cen X-3, GX 339-4, and Mrk 421" width="100%"> | <img src="assets/daksha_fig4_daksha_gw_trade_study.png" alt="Multi-orbit artifact suppression and symmetric ISRO Daksha BNS counterpart trade study" width="100%"> |

> [!NOTE]
> Read the full [**Technical Report**](docs/technical_report.md) for mathematical derivations, NIST-XCOM transport physics, literature comparisons, verification benchmarks ([Figure 5](assets/daksha_fig5_verification_and_benchmarks.png)), and the operational mission roadmap.

---

## Architecture (2 Crates)

| Crate | Modules / Responsibility | Source |
| :--- | :--- | :--- |
| `daksha-core` | Constant-memory FITS streaming & `O(log N)` epoch seeking (`io`), two-sided quiescent CsI Veto GRB sentinel & Daksha BNS trade study (`grb_sentinel`), 3D NIST-XCOM Klein–Nishina MC & orthogonal dual-baseline Stokes polarimeter with Laplace BF (`polarimetry`), `4×` Fourier-oversampled `BalCC` + Iterative CLEAN coded-mask sky imager (`imaging`) | [`crates/daksha-core`](crates/daksha-core/src/lib.rs) |
| `daksha-cli` | Standalone `daksha-sentinel` CLI exposing `self-test` (100% offline synthetic-truth suite) and `full-run` (4-observation archival catalog + JSON export) | [`crates/daksha-cli`](crates/daksha-cli/src/main.rs) |

FITS GTI ingestion relies on the pure-Rust [`astrosat-fits`](https://github.com/meural-operator/astrosat-rs) engine pinned at an immutable commit in `Cargo.toml`.

---

## Data & CALDB

`daksha-sentinel` includes **zero bundled mission data or calibration archives**. All unit tests and `daksha-sentinel self-test` run 100% offline with zero external files. To reproduce the archival 4-observation `full-run` analysis, obtain public ISRO data from the official portals below:

1. **Public AstroSat CZTI Observations (ISSDC AstroBrowse)**:
   - Download public observations from the ISRO **ISSDC AstroBrowse Archive** ([astrobrowse.issdc.gov.in](https://astrobrowse.issdc.gov.in/astro_archive/archive/Home.jsp)):
     - `9000001852` — **Mrk 421** (contains cosmological **`GRB 180120A`** at `2018-01-20T04:58:13Z`)
     - `9000002432` — **Crab Nebula & Pulsar** (`Oct 2018`, imaging & polarimetry calibrator)
     - `9000000954` — **Centaurus X–3** (`20–40 keV` accretion-powered pulsar)
     - `9000004222` — **GX 339–4** (rising low-hard-state black hole X-ray binary)
   - Reduce Level-1 bundles to `level2_bc.evt` and `level2_quad_clean.evt` cleanly in pure Rust with [`astrosat-rs`](https://github.com/meural-operator/astrosat-rs).
2. **Official CZTI Coded-Aperture Mask CALDB**:
   - Download `AS1cztmask_pattern20150707v01.fits` from the [CZTI Payload Operations Centre / IUCAA ASSC](http://astrosat-ssc.iucaa.in/cztiData) and unpack under `<DATA_ROOT>/data/caldb/czti/data/as1/czti/bcf/`.

---

## Running Tests

```bash
# Offline unit & synthetic-truth verification suite (zero external FITS files required)
cargo test --workspace
cargo run --release -p daksha-cli -- self-test

# Full formatting, Clippy, rustdoc, build, linkage audit, and self-test script
./scripts/verify_all.sh

# Optional: include archival 4-observation catalog + independent NumPy raw-FITS check
DAKSHA_DATA_ROOT=/path/to/astrosat/data ./scripts/verify_all.sh
```

---

## Acknowledgments

This project builds upon public observations, calibration data, and published methodologies from the **Indian Space Research Organisation (ISRO)** AstroSat mission, the **Indian Space Science Data Centre (ISSDC)**, the **CZTI Payload Operations Centre** (IUCAA, TIFR, PRL, and VSSC), the **Daksha High Energy Transients Mission** team (Bhalerao et al. 2024), the AstroSat CZTI polarimetry group (Chattopadhyay et al. 2014, 2022; Vadawale et al. 2018), **Fermi GBM / GCN** (`GCN 22367 / 22370`), and the **NIST XCOM** photon cross-sections database.

---

## Citation

If you use `daksha-sentinel` in academic work, GRB pipelines, or high-energy transient studies, please cite it using [CITATION.cff](CITATION.cff) or the Zenodo archival record (Concept DOI [`10.5281/zenodo.25067498`](https://doi.org/10.5281/zenodo.25067498); `v0.1.1` DOI [`10.5281/zenodo.25067499`](https://doi.org/10.5281/zenodo.25067499)):

```bibtex
@software{musale2026dakshasentinel,
  author       = {Musale, Ashish Madhukar},
  title        = {daksha-sentinel: Pure-Rust All-Sky GRB Sentinel, 100-380 keV Compton Polarimeter, and 2D Coded-Aperture Sky Imager for ISRO AstroSat CZTI \& Daksha},
  year         = 2026,
  publisher    = {Zenodo},
  version      = {v0.1.1},
  doi          = {10.5281/zenodo.25067498},
  url          = {https://doi.org/10.5281/zenodo.25067498}
}
```

---

## License

Dual-licensed under either **MIT** ([LICENSE-MIT](LICENSE-MIT)) or **Apache-2.0** ([LICENSE-APACHE](LICENSE-APACHE)), at your option.
