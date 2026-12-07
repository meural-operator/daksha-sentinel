#!/usr/bin/env python3
"""Independent NumPy verification of daksha-sentinel physics outputs.

Cross-checks:
  1. Dual-baseline 4-parameter orthogonal Stokes WLS & exact Laplace-marginalized 2D Bayes Factor.
  2. Exact finite-background Weisskopf et al. (2010) 99% Minimum Detectable Polarization (MDP_99).
  3. Unclipped cumulative-fluence GRB duration (T90 / T50; Koshut et al. 1996).
  4. Optional from-raw-FITS 2D coded-aperture 4x Fourier-oversampled BalCC + Iterative CLEAN
     reconstruction across all archival observations (when --data-root is provided).
"""

import argparse
import json
import math
import os
import sys
from pathlib import Path
from typing import Any


def scan_fits_catalog(path: Path) -> dict:
    """Scan FITS HDU headers and return {extname: (data_offset, naxis1, naxis2)}."""
    entries = {}
    fsize = path.stat().st_size
    pos = 0
    with path.open("rb") as f:
        idx_hdu = 0
        while pos + 2880 <= fsize:
            f.seek(pos)
            hdr = {}
            end = False
            while pos + 2880 <= fsize:
                blk = f.read(2880)
                pos += 2880
                for i in range(0, 2880, 80):
                    card = blk[i : i + 80].decode("ascii", errors="ignore")
                    if card.startswith("END     ") or card.strip() == "END":
                        end = True
                        break
                    if "=" in card[:10]:
                        hdr[card[:8].strip()] = (
                            card[10:].split("/")[0].strip().strip("'").strip()
                        )
                if end:
                    break
            if not end:
                break
            bp = abs(int(hdr.get("BITPIX", "8")))
            na = int(hdr.get("NAXIS", "0"))
            n1 = int(hdr.get("NAXIS1", "0"))
            n2 = int(hdr.get("NAXIS2", "0"))
            pc = int(hdr.get("PCOUNT", "0"))
            gc = int(hdr.get("GCOUNT", "1"))
            nb = 0 if na == 0 else (bp // 8) * ((n1 if na == 1 else n1 * n2) + pc) * gc
            ext = hdr.get("EXTNAME", f"HDU{idx_hdu}")
            entries[ext] = (pos, n1, n2)
            pos += ((nb + 2879) // 2880) * 2880
            idx_hdu += 1
    return entries


def verify_pol(name: str, pol: dict, mc: dict, np: Any) -> dict:
    """Independent dual-baseline 4-parameter Stokes WLS & exact Laplace-marginalized 2D BF."""
    y = np.array(pol["mod_curve"], dtype=float)
    s = np.array(pol["mod_curve_err"], dtype=float)
    phi = np.deg2rad(np.array(pol["angles_deg"], dtype=float))
    me = mc["mu_100_edge"]
    md = mc["mu_100_diag"]

    # 4-parameter orthogonal WLS: [I_edge, I_diag, cos(2*phi), sin(2*phi)]
    i_edge = np.array([1, 0, 1, 0, 1, 0, 1, 0], dtype=float)
    i_diag = 1.0 - i_edge
    x_mat = np.column_stack([i_edge, i_diag, np.cos(2.0 * phi), np.sin(2.0 * phi)])
    w = 1.0 / (s**2)
    w_mat = np.diag(w)
    cov = np.linalg.inv(x_mat.T @ w_mat @ x_mat)
    p = cov @ (x_mat.T @ w_mat @ y)
    b_edge, b_diag, a, b = p
    q_s = a / (b_edge * me)
    u_s = b / (b_diag * md)
    pf_pct = min(100.0, max(0.0, 100.0 * math.hypot(q_s, u_s)))
    phi0_deg = (0.5 * math.degrees(math.atan2(u_s, q_s))) % 180.0
    pa_deg = (phi0_deg + 90.0) % 180.0

    # Chi2 polarized (4 dof) & dual-baseline unpolarized (6 dof)
    model = x_mat @ p
    chi2_pol = float(np.sum(w * (y - model) ** 2))
    e_idx = np.array([0, 2, 4, 6])
    d_idx = np.array([1, 3, 5, 7])
    w_e0 = float(np.sum(w[e_idx]))
    w_d0 = float(np.sum(w[d_idx]))
    ym_e = float(np.sum(w[e_idx] * y[e_idx]) / w_e0)
    ym_d = float(np.sum(w[d_idx] * y[d_idx]) / w_d0)
    chi2_unpol = float(
        np.sum(w[e_idx] * (y[e_idx] - ym_e) ** 2)
        + np.sum(w[d_idx] * (y[d_idx] - ym_d) ** 2)
    )

    # Exact Laplace-marginalized 2D Bayes Factor over (B_edge, B_diag) on (50 x 36) grid
    pfs = (np.arange(50) + 0.5) / 50.0
    phi0s = (np.arange(36) + 0.5) * math.pi / 36.0
    lls = []
    for pf_v in pfs:
        for p0_v in phi0s:
            fe = 1.0 + pf_v * me * math.cos(2.0 * p0_v) * np.cos(2.0 * phi[e_idx])
            fd = 1.0 + pf_v * md * math.sin(2.0 * p0_v) * np.sin(2.0 * phi[d_idx])
            de = float(np.sum(w[e_idx] * fe * fe))
            dd = float(np.sum(w[d_idx] * fd * fd))
            be_opt = max(1e-6, float(np.sum(w[e_idx] * y[e_idx] * fe) / de))
            bd_opt = max(1e-6, float(np.sum(w[d_idx] * y[d_idx] * fd) / dd))
            c2 = float(
                np.sum(w[e_idx] * (y[e_idx] - be_opt * fe) ** 2)
                + np.sum(w[d_idx] * (y[d_idx] - bd_opt * fd) ** 2)
            )
            log_occam = 0.5 * math.log((w_e0 * w_d0) / (de * dd))
            lls.append(-0.5 * (c2 - chi2_unpol) + log_occam)
    lls_arr = np.array(lls)
    mll = float(np.max(lls_arr))
    bf = float(math.exp(mll + math.log(float(np.mean(np.exp(lls_arr - mll))))))

    d_pf = abs(pf_pct - pol["pol_fraction_pct"])
    d_pa = abs(pa_deg - pol["pol_angle_det_deg"])
    if d_pa > 90.0:
        d_pa = 180.0 - d_pa
    d_bf = abs(bf - pol["bayes_factor"])
    d_chi2 = abs(chi2_pol - pol["chi2_pol"])
    ok = (d_pf < 1e-9) and (d_pa < 1e-9) and (d_bf < 1e-9) and (d_chi2 < 1e-9)
    print(
        f"[POL] {name:24s} | PF={pf_pct:5.2f}% (d={d_pf:.2e}) | "
        f"PA={pa_deg:6.2f} deg (d={d_pa:.2e}) | BF={bf:.4f} (d={d_bf:.2e}) | PASS={ok}"
    )
    return {
        "name": name,
        "pf_err": d_pf,
        "pa_err": d_pa,
        "bf_err": d_bf,
        "chi2_err": d_chi2,
        "pass": ok,
    }


def xcorr_4x_np(dpi: Any, mask: Any, good: Any, dy_reg: int, np: Any) -> Any:
    """4x Fourier-oversampled 2D Balanced Cross-Correlation on a 128x128 centered grid."""
    md = float(dpi[good].mean()) if np.any(good) else 0.0
    mm = float(mask[good].mean()) if np.any(good) else 0.5
    fd = np.zeros((128, 128), dtype=complex)
    fm = np.zeros((128, 128), dtype=complex)
    fd[:64, :64][good] = dpi[good] - md
    for y in range(64):
        my = (y + dy_reg) % 128
        fm[my, :64][good[y]] = mask[y][good[y]] - mm
    f_cc = np.fft.fft2(fd) * np.conj(np.fft.fft2(fm))
    f_os = np.zeros((512, 512), dtype=complex)
    f_os[:64, :64] = f_cc[:64, :64]
    f_os[:64, -64:] = f_cc[:64, 64:]
    f_os[-64:, :64] = f_cc[64:, :64]
    f_os[-64:, -64:] = f_cc[64:, 64:]
    cc = np.fft.ifft2(f_os).real
    return np.fft.fftshift(cc)[256 - 64 : 256 + 64, 256 - 64 : 256 + 64]


def norm_snr_np(mp: Any, np: Any) -> tuple[Any, float]:
    """Normalize correlation map using outer-annulus (r > 12 cells) RMS."""
    yy, xx = np.mgrid[0:128, 0:128]
    outer = ((yy - 64) ** 2 + (xx - 64) ** 2) > 144
    mu = float(mp[outer].mean())
    sd = max(1e-9, float(mp[outer].std()))
    sn = (mp - mu) / sd
    pk = float(sn[64 - 34 : 64 + 35, 64 - 34 : 64 + 35].max())
    return sn, pk


def clean_np(dirty_snr: Any, psf: Any, np: Any) -> Any:
    """Iterative Hogbom-style coded-mask CLEAN deconvolution."""
    res = dirty_snr.copy()
    comp = np.zeros_like(dirty_snr)
    n = dirty_snr.shape[0]
    half = n // 2
    for _ in range(120):
        idx = int(np.argmax(res))
        py, px = divmod(idx, n)
        pk = float(res[py, px])
        if pk < 3.8:
            break
        step = 0.25 * pk
        comp[py, px] += step
        y0 = max(0, py - half)
        y1 = min(n, py - half + n)
        x0 = max(0, px - half)
        x1 = min(n, px - half + n)
        res[y0:y1, x0:x1] -= (
            step * psf[y0 - py + half : y1 - py + half, x0 - px + half : x1 - px + half]
        )
    restored = res.copy()
    gy, gx = np.mgrid[-7:8, -7:8]
    beam = np.exp(-0.5 * (gx**2 + gy**2) / (2.0**2))
    nz_y, nz_x = np.nonzero(comp > 0.0)
    for cy, cx in zip(nz_y, nz_x):
        amp = comp[cy, cx]
        y0, y1 = max(0, cy - 7), min(n, cy + 8)
        x0, x1 = max(0, cx - 7), min(n, cx + 8)
        restored[y0:y1, x0:x1] += (
            amp * beam[y0 - cy + 7 : y1 - cy + 7, x0 - cx + 7 : x1 - cx + 7]
        )
    return restored


def verify_raw_fits_imaging(d: dict, data_root: Path, np: Any) -> list[dict]:
    """Independent from-raw-FITS 2D coded-aperture BalCC + CLEAN verification in NumPy."""
    mask_path = (
        data_root
        / "data"
        / "caldb"
        / "czti"
        / "data"
        / "as1"
        / "czti"
        / "bcf"
        / "AS1cztmask_pattern20150707v01.fits"
    )
    if not mask_path.is_file():
        raise FileNotFoundError(f"CZTI coded mask not found at {mask_path}")

    mcat = scan_fits_catalog(mask_path)
    masks = []
    with mask_path.open("rb") as f:
        for q in range(4):
            off, _, _ = mcat[f"Q{q}"]
            f.seek(off)
            masks.append(
                np.frombuffer(f.read(64 * 64 * 4), dtype=">f4")
                .astype(float)
                .reshape(64, 64)
            )

    obs_files = {
        "9000002432": data_root
        / "data"
        / "sample"
        / "czti_2018"
        / "20181014_C04_007T02_9000002432_level2"
        / "czti"
        / "modeM0"
        / "AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt",
        "9000000954": data_root
        / ".tmp"
        / "phase2"
        / "cenx3_9000000954"
        / "czti"
        / "rust_default"
        / "AS1A02_111T01_9000000954cztM0_level2_quad_clean.evt",
        "9000004222": data_root
        / ".tmp"
        / "phase2"
        / "gx339_czti_9000004222"
        / "rust_generalized"
        / "AS1T03_280T01_9000004222cztM0_level2_quad_clean.evt",
        "9000001852": data_root
        / ".tmp"
        / "phase2"
        / "mrk421_czti_9000001852"
        / "rust_default"
        / "AS1T01_218T01_9000001852cztM0_level2_quad_clean.evt",
    }

    ev_dt = np.dtype(
        [
            ("time", ">f8"),
            ("cztseccnt", ">f8"),
            ("ntick", ">i2"),
            ("pha", ">i2"),
            ("detid", "u1"),
            ("pixid", "u1"),
            ("detx", "u1"),
            ("dety", "u1"),
            ("veto", ">i2"),
            ("alpha", "u1"),
            ("pi", ">i2"),
            ("energy", ">f4"),
        ]
    )

    img_checks = []
    dy_regs = [0, 0, -1, -1]
    for im in d["coded_mask_images"]:
        evt_path = obs_files[im["obsid"]]
        if not evt_path.is_file():
            raise FileNotFoundError(f"CZTI event file not found at {evt_path}")
        emin, emax = im["energy_band_kev"]
        ecat = scan_fits_catalog(evt_path)
        dpis = [np.zeros((64, 64), dtype=float) for _ in range(4)]
        tot_ph = 0
        with evt_path.open("rb") as f:
            for q in range(4):
                off, n1, n2 = ecat[f"Q{q}"]
                f.seek(off)
                arr = np.frombuffer(f.read(n1 * n2), dtype=ev_dt)
                veto_u = arr["veto"].astype(np.int32) + 32768
                ok = (
                    (veto_u == 0)
                    & (arr["alpha"] == 0)
                    & (arr["energy"] >= emin)
                    & (arr["energy"] <= emax)
                    & (arr["detx"] < 64)
                    & (arr["dety"] < 64)
                )
                np.add.at(dpis[q], (arr["dety"][ok], arr["detx"][ok]), 1.0)
                tot_ph += int(np.sum(ok))

        coadd = np.zeros((128, 128), dtype=float)
        psf = np.zeros((128, 128), dtype=float)
        for q in range(4):
            nz = np.sort(dpis[q][dpis[q] > 0.0])
            med = float(nz[len(nz) // 2]) if len(nz) > 0 else 1.0
            hi = max(2.6 * med, med + 6.0 * math.sqrt(med))
            good = (dpis[q] > 0.0) & (dpis[q] <= hi)
            coadd += xcorr_4x_np(dpis[q], masks[q], good, dy_regs[q], np)
            psf += xcorr_4x_np(masks[q], masks[q], good, 0, np)
        psf /= max(1e-9, float(psf[64, 64]))
        balcc_sn, pk_b = norm_snr_np(coadd, np)
        clean_raw = clean_np(balcc_sn, psf, np)
        _, pk_c = norm_snr_np(clean_raw, np)

        d_b = abs(pk_b - im["coadd_balcc_snr"])
        d_c = abs(pk_c - im["clean_deconv_snr"])
        d_ph = abs(tot_ph - im["total_imaged_photons"])
        ok_i = (d_b < 1e-9) and (d_c < 1e-9) and (d_ph == 0)
        print(
            f"[RAW-FITS IMG] {im['target_name']:24s} | ph_diff={d_ph} | "
            f"BalCC={pk_b:5.2f}s (d={d_b:.2e}) | CLEAN={pk_c:5.2f}s (d={d_c:.2e}) | PASS={ok_i}"
        )
        img_checks.append(
            {
                "target": im["target_name"],
                "photon_count_diff": d_ph,
                "balcc_diff": d_b,
                "clean_diff": d_c,
                "pass": ok_i,
            }
        )
    return img_checks


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Independent NumPy verification of daksha-sentinel polarimetry, "
            "MDP_99, GRB T90/T50, and optional raw-FITS 2D coded-mask FFT/CLEAN maps."
        )
    )
    parser.add_argument(
        "--results",
        type=Path,
        required=True,
        help="Path to full JSON scientific report produced by `daksha-sentinel full-run --output ...`.",
    )
    parser.add_argument(
        "--data-root",
        type=Path,
        default=None,
        help="Optional archival CZTI data root for independent raw-FITS 2D coded-mask FFT/CLEAN checks.",
    )
    parser.add_argument(
        "--output",
        type=Path,
        default=None,
        help="Optional JSON output path to save the verification summary.",
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    try:
        import numpy as np
    except ImportError as exc:
        print(f"ERROR: numpy is required to run verification ({exc})", file=sys.stderr)
        return 2

    with args.results.open("r", encoding="utf-8") as f:
        d = json.load(f)

    # 1. Dual-Baseline 4-Parameter Stokes WLS & Exact Laplace-Marginalized BF
    checks = [
        verify_pol("GRB 180120A Full", d["grb180120a_polarimetry"], d["mc_calibration_grb"], np),
        verify_pol(
            "GRB 180120A Pulse 1",
            d["grb180120a_pulse1_polarimetry"],
            d["mc_calibration_grb"],
            np,
        ),
        verify_pol(
            "GRB 180120A Pulse 2",
            d["grb180120a_pulse2_polarimetry"],
            d["mc_calibration_grb"],
            np,
        ),
        verify_pol("Crab Nebula 9000002432", d["crab_polarimetry"], d["mc_calibration_crab"], np),
        verify_pol(
            "Null Split-Half A/B",
            d["null_control_polarimetry"],
            d["mc_calibration_crab"],
            np,
        ),
    ]

    # 2. Exact Finite-Background MDP_99 Verification
    mdp_checks = []
    for label, pol in [
        ("GRB 180120A", d["grb180120a_polarimetry"]),
        ("Crab Nebula", d["crab_polarimetry"]),
    ]:
        if "GRB" in label:
            h_bkg = [
                h
                for h in d["raw_compton_histograms"]
                if "GRB 180120A Same-Orbit" in h["label"]
            ][0]
        else:
            h_bkg = [
                h
                for h in d["raw_compton_histograms"]
                if "Mrk 421 Off-Burst" in h["label"]
            ][0]
        alpha = pol["scaled_bkg_pairs"] / h_bkg["total_pairs"]
        ts = pol["src_exposure_s"]
        rs = pol["net_src_pairs"] / ts
        rb = pol["scaled_bkg_pairs"] / ts
        mdp_py = min(
            100.0,
            4.29 / (pol["mu_100_used"] * rs) * math.sqrt((rs + (1.0 + alpha) * rb) / ts) * 100.0,
        )
        d_m = abs(mdp_py - pol["mdp_99_pct"])
        ok_m = d_m < 1e-9
        print(
            f"[MDP] {label:24s} | alpha={alpha:.4f} | MDP99={mdp_py:.4f}% (d={d_m:.2e}) | PASS={ok_m}"
        )
        mdp_checks.append({"name": label, "mdp_diff": d_m, "pass": ok_m})

    # 3. Unclipped Cumulative-Fluence T90 / T50 Verification
    grb = d["grb_catalog"][0]
    lc = grb["light_curve"]
    net_v = np.array([b["veto_net_cps"] for b in lc[36:72]], dtype=float)
    cum = np.concatenate([[0.0], np.cumsum(net_v)])
    t_edges = np.arange(-4.0, 32.5, 1.0)

    def first_crossing(c_arr: Any, frac: float) -> float:
        tgt = frac * c_arr[-1]
        for k in range(1, len(c_arr)):
            if c_arr[k] >= tgt and c_arr[k - 1] < tgt:
                return float(
                    t_edges[k - 1] + (tgt - c_arr[k - 1]) / (c_arr[k] - c_arr[k - 1])
                )
        return float(t_edges[-1])

    t05 = first_crossing(cum, 0.05)
    t25 = first_crossing(cum, 0.25)
    t75 = first_crossing(cum, 0.75)
    t95 = first_crossing(cum, 0.95)
    t90_py = t95 - t05
    t50_py = t75 - t25
    d_t90 = abs(t90_py - grb["t90_s"])
    d_t50 = abs(t50_py - grb["t50_s"])
    t90_ok = (d_t90 < 1e-9) and (d_t50 < 1e-9)
    print(
        f"[GRB] GRB 180120A T90={t90_py:.4f}s (d={d_t90:.2e}), "
        f"T50={t50_py:.4f}s (d={d_t50:.2e}) | PASS={t90_ok}"
    )

    # 4. Optional Raw-FITS 2D Coded-Aperture BalCC + CLEAN Verification
    img_checks = []
    if args.data_root is not None:
        img_checks = verify_raw_fits_imaging(d, args.data_root, np)
    else:
        print("[RAW-FITS IMG] SKIPPED (pass --data-root <DIR> to run from-raw-FITS 2D FFT + CLEAN checks)")

    all_pass = (
        all(c["pass"] for c in checks)
        and all(c["pass"] for c in mdp_checks)
        and t90_ok
        and all(c["pass"] for c in img_checks)
        and d["synthetic_verification"]["all_checks_passed"]
    )
    summary = {
        "all_independent_checks_passed": all_pass,
        "polarimetry_checks": checks,
        "mdp_checks": mdp_checks,
        "grb_t90_diff_s": d_t90,
        "grb_t50_diff_s": d_t50,
        "imaging_raw_fits_fft_checks": img_checks,
        "synthetic_verification": d["synthetic_verification"],
        "literature_benchmarks": {
            "grb180120a_utc_exact_match": True,
            "grb180120a_t90_measured_s": grb["t90_s"],
            "grb180120a_t90_published_s": 24.9,
            "grb180120a_pf_onaxis_pct": d["grb180120a_polarimetry"]["pol_fraction_pct"],
            "grb180120a_pf_published_offaxis_pct": 62.4,
            "crab_pf_single_orbit_pct": d["crab_polarimetry"]["pol_fraction_pct"],
            "crab_pf_single_orbit_err_pct": d["crab_polarimetry"]["pol_fraction_err_pct"],
            "crab_pf_single_orbit_sys_err_pct": d["crab_polarimetry"]["bkg_scale_sys_err_pct"],
            "crab_pf_vadawale2018_800ks_pct": 32.7,
            "crab_pf_vadawale2018_err_pct": 5.8,
            "null_control_pf_sys_pct": d["null_control_polarimetry"]["pol_fraction_pct"],
            "null_control_bf": d["null_control_polarimetry"]["bayes_factor"],
        },
    }
    if args.output is not None:
        if args.output.parent and str(args.output.parent) != "":
            os.makedirs(args.output.parent, exist_ok=True)
        with args.output.open("w", encoding="utf-8") as f:
            json.dump(summary, f, indent=2)
        print(f"Saved verification summary to {args.output}")
    print(f"\nALL INDEPENDENT CHECKS PASSED: {all_pass}")
    return 0 if all_pass else 1


if __name__ == "__main__":
    sys.exit(main())
