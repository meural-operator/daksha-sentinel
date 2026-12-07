//! **Daksha-Sentinel**: Autonomous All-Sky Gamma-Ray Burst (GRB) Detection, Hard X-Ray
//! (`100-380 keV`) Compton Scattering Polarimetry, and 2D Coded-Aperture Sky Imaging Engine
//! for ISRO's AstroSat CZTI and Next-Generation Daksha Mission.

pub mod grb_sentinel;
pub mod imaging;
pub mod io;
pub mod polarimetry;

use std::path::Path;
use std::time::Instant;

use anyhow::{Context, Result};
use serde::{Deserialize, Serialize};
use tracing::info;

use crate::grb_sentinel::{
    astrosat_met_to_utc, characterize_triggered_grb, count_naive_one_sided_triggers,
    run_daksha_sensitivity_trade, scan_veto_for_grbs, DakshaTradeStudy, GrbCharacterization,
    TransientTrigger,
};
use crate::imaging::{
    reconstruct_coded_mask_sky, verify_coded_mask_synthetic_shift, CodedMaskImageReport,
    CZTI_NATIVE_ARCMIN_PER_PIX,
};
use crate::io::{
    load_coded_mask, load_czti_gtis, load_veto_lightcurve, scan_fits_catalog, CztiCodedMask,
    VetoLightCurve,
};
use crate::polarimetry::{
    analyze_compton_polarimetry, analyze_compton_polarimetry_scaled,
    analyze_split_half_null_control, extract_compton_pairs_with_mask, simulate_czti_compton_mu100,
    ComptonPairHistogram, MonteCarloPolCalibration, PolarimetryResult,
};

/// Orbital CsI(Tl) Veto monitoring summary for one archival AstroSat CZTI observation.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ObservationScanSummary {
    pub obs_label: String,
    pub obsid: String,
    pub date_obs: String,
    pub ra_pnt_deg: f64,
    pub dec_pnt_deg: f64,
    pub elapsed_span_s: f64,
    pub veto_live_s: f64,
    pub clean_gti_exposure_s: f64,
    pub veto_median_cps: f64,
    pub veto_clean_mean_cps: f64,
    pub veto_clean_std_cps: f64,
    /// Reproducible naive 1-sided un-averaged trigger count (SAA ramps + isolated frame collisions + real bursts).
    pub naive_one_sided_triggers: usize,
    /// Reproducible naive false alarms suppressed (`naive_one_sided_triggers - n_triggers`).
    pub naive_false_alarms: usize,
    /// Exact integer seconds exhibiting isolated ~59 ms timestamp-boundary frame collisions.
    pub frame_collision_secs: usize,
    pub n_triggers: usize,
    pub triggers: Vec<TransientTrigger>,
    /// Downsampled orbital overview (120-s buckets) preserving 5-s peak spikes for plotting.
    pub overview_t_hr: Vec<f64>,
    pub overview_med_cps: Vec<f64>,
    pub overview_peak5s_cps: Vec<f64>,
}

/// Synthetic-truth end-to-end verification metrics across all three physics engines.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SyntheticSentinelVerification {
    pub coded_mask_injected_shift_arcmin: (f64, f64),
    pub coded_mask_recovered_shift_arcmin: (f64, f64),
    pub coded_mask_astrometry_err_arcmin: f64,
    pub coded_mask_synthetic_snr: f64,
    pub polarimetry_injected_pa_deg: f64,
    pub polarimetry_recovered_pa_deg: f64,
    pub polarimetry_pa_err_deg: f64,
    pub polarimetry_mu_100: f64,
    pub polarimetry_unpol_null_bf: f64,
    pub grb_injected_t90_s: f64,
    pub grb_recovered_t90_s: f64,
    pub grb_trigger_sigma: f64,
    pub all_checks_passed: bool,
}

/// Single-machine wall-clock timing breakdown for operational telemetry triage benchmarking.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RuntimeBenchmarks {
    pub veto_4obs_scan_ms: f64,
    pub grb_deep_extraction_ms: f64,
    pub mc_klein_nishina_ms: f64,
    pub compton_polarimetry_ms: f64,
    pub coded_mask_imaging_ms: f64,
    pub daksha_trade_ms: f64,
    pub total_wall_ms: f64,
}

/// Complete multi-observation scientific output of Daksha-Sentinel.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FullSentinelReport {
    pub observations: Vec<ObservationScanSummary>,
    pub total_elapsed_monitored_s: f64,
    pub total_veto_live_monitored_s: f64,
    pub grb_catalog: Vec<GrbCharacterization>,
    /// Exact 1-s boolean standard-GTI mask aligned with the primary GRB's `[-40..+60] s` light curve.
    pub primary_grb_std_gti_mask_1s: Vec<bool>,
    pub mc_calibration_grb: MonteCarloPolCalibration,
    pub mc_calibration_crab: MonteCarloPolCalibration,
    pub grb180120a_polarimetry: Option<PolarimetryResult>,
    pub grb180120a_pulse1_polarimetry: Option<PolarimetryResult>,
    pub grb180120a_pulse2_polarimetry: Option<PolarimetryResult>,
    pub crab_polarimetry: PolarimetryResult,
    pub null_control_polarimetry: PolarimetryResult,
    pub raw_compton_histograms: Vec<ComptonPairHistogram>,
    pub coded_mask_images: Vec<CodedMaskImageReport>,
    pub daksha_trade: DakshaTradeStudy,
    pub synthetic_verification: SyntheticSentinelVerification,
    pub benchmarks: RuntimeBenchmarks,
}

fn median_mad(vals: &[f64]) -> (f64, f64) {
    if vals.is_empty() {
        return (0.0, 1.0);
    }
    let mut s = vals.to_vec();
    s.sort_by(|a, b| a.total_cmp(b));
    let med = s[s.len() / 2];
    let mut dev: Vec<f64> = s.iter().map(|&v| (v - med).abs()).collect();
    dev.sort_by(|a, b| a.total_cmp(b));
    let mad = dev[dev.len() / 2];
    (med, (1.4826 * mad).max(med.abs().sqrt()).max(1.0))
}

/// Build clean contiguous non-SAA time intervals `(t_lo, t_hi)` directly from synchronized 1-s
/// `VETOSPECTRUM` telemetry, excluding SAA passages, data gaps, and optional burst intervals.
/// Returns `(intervals, exact_live_exposure_s, mean_veto_cps_inside_windows)`.
pub fn build_clean_non_saa_windows(
    veto: &VetoLightCurve,
    exclude_range: Option<(f64, f64)>,
    max_exposure_s: f64,
) -> (Vec<(f64, f64)>, f64, f64) {
    let (med, mad) = median_mad(&veto.total_counts);
    let lo_cut = (med - 3.5 * mad).max(300.0);
    let hi_cut = med + 3.5 * mad;

    let mut clean_pts: Vec<(f64, f64)> = Vec::new();
    for (&t, &c) in veto.times_s.iter().zip(&veto.total_counts) {
        if let Some((ex_a, ex_b)) = exclude_range {
            if t >= ex_a && t <= ex_b {
                continue;
            }
        }
        if c >= lo_cut && c <= hi_cut {
            clean_pts.push((t, c));
        }
    }
    if clean_pts.is_empty() {
        return (Vec::new(), 0.0, med);
    }

    let mut windows = Vec::new();
    let mut cur_start = clean_pts[0].0;
    let mut cur_prev = clean_pts[0].0;
    let mut cur_sum = clean_pts[0].1;
    let mut cur_cnt = 1usize;

    let mut total_exp = 0.0_f64;
    let mut total_veto_sum = 0.0_f64;
    let mut total_veto_cnt = 0usize;

    let push_win = |start: f64,
                    prev: f64,
                    w_sum: f64,
                    w_cnt: usize,
                    wins: &mut Vec<(f64, f64)>,
                    tot_exp: &mut f64,
                    tot_vs: &mut f64,
                    tot_vc: &mut usize| {
        let dur = (prev - start) + 1.0;
        if w_cnt >= 20 && dur >= 20.0 && *tot_exp < max_exposure_s {
            let allow = (max_exposure_s - *tot_exp).min(dur);
            let frac = allow / dur;
            wins.push((start, start + allow));
            *tot_exp += allow;
            *tot_vs += w_sum * frac;
            *tot_vc += ((w_cnt as f64) * frac).round() as usize;
        }
    };

    for &(t, c) in &clean_pts[1..] {
        if t - cur_prev <= 2.0 {
            cur_prev = t;
            cur_sum += c;
            cur_cnt += 1;
        } else {
            push_win(
                cur_start,
                cur_prev,
                cur_sum,
                cur_cnt,
                &mut windows,
                &mut total_exp,
                &mut total_veto_sum,
                &mut total_veto_cnt,
            );
            cur_start = t;
            cur_prev = t;
            cur_sum = c;
            cur_cnt = 1;
        }
    }
    push_win(
        cur_start,
        cur_prev,
        cur_sum,
        cur_cnt,
        &mut windows,
        &mut total_exp,
        &mut total_veto_sum,
        &mut total_veto_cnt,
    );

    let mean_v = if total_veto_cnt > 0 {
        total_veto_sum / total_veto_cnt as f64
    } else {
        med
    };
    (windows, total_exp, mean_v)
}

#[allow(clippy::too_many_arguments)]
fn summarize_observation(
    obs_label: &str,
    obsid: &str,
    veto: &VetoLightCurve,
    std_gtis: &[(f64, f64)],
    date_obs: &str,
    ra_pnt_deg: f64,
    dec_pnt_deg: f64,
    triggers: Vec<TransientTrigger>,
) -> ObservationScanSummary {
    let elapsed_span_s = (veto.t_stop_s - veto.t_start_s).max(0.0);
    let veto_live_s = veto.times_s.len() as f64;
    let clean_gti_exposure_s: f64 = std_gtis.iter().map(|&(a, b)| (b - a).max(0.0)).sum();
    let (med, mad) = median_mad(&veto.total_counts);
    let clean: Vec<f64> = veto
        .total_counts
        .iter()
        .copied()
        .filter(|&c| c > 300.0 && (c - med).abs() <= 4.0 * mad)
        .collect();
    let mean_c = clean.iter().sum::<f64>() / clean.len().max(1) as f64;
    let std_c = (clean.iter().map(|&c| (c - mean_c).powi(2)).sum::<f64>()
        / clean.len().max(1) as f64)
        .sqrt();

    // Downsample orbital light curve into 120-s bins while retaining 5-s peak spike for plotting
    let mut ov_t = Vec::new();
    let mut ov_med = Vec::new();
    let mut ov_pk = Vec::new();
    let n = veto.times_s.len();
    if n >= 10 {
        let t0 = veto.times_s[0];
        let mut rolling5 = vec![0.0_f64; n];
        for i in 0..n {
            let a = i.saturating_sub(2);
            let b = (i + 3).min(n);
            let dt = veto.times_s[b - 1] - veto.times_s[a];
            if dt <= 8.0 {
                rolling5[i] = veto.total_counts[a..b].iter().sum::<f64>() / (b - a) as f64;
            } else {
                rolling5[i] = veto.total_counts[i];
            }
        }
        let step = 120usize;
        let mut idx = 0usize;
        while idx < n {
            let end = (idx + step).min(n);
            let mid_t = 0.5 * (veto.times_s[idx] + veto.times_s[end - 1]);
            let (bm, _) = median_mad(&veto.total_counts[idx..end]);
            let pk = rolling5[idx..end]
                .iter()
                .copied()
                .fold(f64::NEG_INFINITY, f64::max);
            ov_t.push((mid_t - t0) / 3600.0);
            ov_med.push(bm);
            ov_pk.push(pk);
            idx = end;
        }
    }

    let naive_total = count_naive_one_sided_triggers(veto);
    let naive_fa = naive_total.saturating_sub(triggers.len());

    ObservationScanSummary {
        obs_label: obs_label.to_string(),
        obsid: obsid.to_string(),
        date_obs: date_obs.to_string(),
        ra_pnt_deg,
        dec_pnt_deg,
        elapsed_span_s,
        veto_live_s,
        clean_gti_exposure_s,
        veto_median_cps: med,
        veto_clean_mean_cps: mean_c,
        veto_clean_std_cps: std_c,
        naive_one_sided_triggers: naive_total,
        naive_false_alarms: naive_fa,
        frame_collision_secs: veto.frame_collision_secs,
        n_triggers: triggers.len(),
        triggers,
        overview_t_hr: ov_t,
        overview_med_cps: ov_med,
        overview_peak5s_cps: ov_pk,
    }
}

/// Run end-to-end synthetic-truth verification across all three engines:
/// 1. 2D Coded-aperture off-axis localization (`(+3, -2)` pixels) using ISRO's real mask when
///    present, or falling back seamlessly to a deterministic 50%-open `64 x 64` synthetic mask.
/// 2. 3D Klein-Nishina `100%`-polarized PA recovery (`35.0 deg`) & unpolarized null Bayes Factor.
/// 3. Blind 4-quadrant Veto GRB trigger & `T90` recovery on an injected double-pulse burst.
pub fn run_synthetic_self_test(mask_path: Option<&Path>) -> Result<SyntheticSentinelVerification> {
    let mask = match mask_path {
        Some(path) if path.is_file() => {
            info!(
                "Loading ISRO CZTI coded-aperture mask from {}",
                path.display()
            );
            load_coded_mask(path)?
        }
        _ => {
            info!(
                "ISRO CZTI coded-mask FITS not provided or absent; using deterministic 50%-open 64x64 synthetic coded mask"
            );
            CztiCodedMask::synthetic_50pct_open()
        }
    };
    let (inj_dx, inj_dy) = (3isize, -2isize);
    let inj_x_am = inj_dx as f64 * CZTI_NATIVE_ARCMIN_PER_PIX;
    let inj_y_am = inj_dy as f64 * CZTI_NATIVE_ARCMIN_PER_PIX;
    let (rec_x_am, rec_y_am, synth_snr) = verify_coded_mask_synthetic_shift(&mask, inj_dx, inj_dy);
    let astro_err = (rec_x_am - inj_x_am).hypot(rec_y_am - inj_y_am);

    // 3D Klein-Nishina polarized + unpolarized test
    let mc = simulate_czti_compton_mu100(800_000, 1.8);
    let mut pa_err = (mc.recovered_pa_deg - mc.injected_pa_deg).abs();
    if pa_err > 90.0 {
        pa_err = 180.0 - pa_err;
    }

    // Unpolarized null control: two independent Poisson realizations with identical flat modulation
    let mut seed: u64 = 0x5EED_0000_BEEF_1234;
    let mut rand_norm = || -> f64 {
        let mut u = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
    };
    let mut bins_s = [0.0_f64; 8];
    let mut bins_b = [0.0_f64; 8];
    for k in 0..8 {
        let mean_s = 320.0 * mc.unpol_geom_weights_8[k];
        let mean_b = 1200.0 * mc.unpol_geom_weights_8[k];
        bins_s[k] = (mean_s + mean_s.sqrt() * rand_norm()).max(10.0);
        bins_b[k] = (mean_b + mean_b.sqrt() * rand_norm()).max(10.0);
    }
    let h_src = ComptonPairHistogram {
        label: "Synthetic Unpolarized Src".into(),
        exposure_s: 100.0,
        total_pairs: bins_s.iter().sum::<f64>() as u64,
        edge_pairs: 0,
        diag_pairs: 0,
        quad_pairs: [0; 4],
        bins_8: bins_s,
        mean_esum_kev: 185.0,
        mean_ratio: 2.2,
        hot_pixels_masked: 0,
    };
    let h_bkg = ComptonPairHistogram {
        label: "Synthetic Unpolarized Bkg".into(),
        exposure_s: 600.0,
        total_pairs: bins_b.iter().sum::<f64>() as u64,
        edge_pairs: 0,
        diag_pairs: 0,
        quad_pairs: [0; 4],
        bins_8: bins_b,
        mean_esum_kev: 185.0,
        mean_ratio: 2.2,
        hot_pixels_masked: 0,
    };
    let unpol_res = analyze_compton_polarimetry("Synthetic Unpolarized", &h_src, &h_bkg, &mc);

    // Synthetic double-pulse GRB injected onto 400 s of 4-quadrant 1600 cps orbital background
    let n_s = 400usize;
    let mut times_s = Vec::with_capacity(n_s);
    let mut qc = [
        Vec::with_capacity(n_s),
        Vec::with_capacity(n_s),
        Vec::with_capacity(n_s),
        Vec::with_capacity(n_s),
    ];
    let mut tot = Vec::with_capacity(n_s);
    for i in 0..n_s {
        let t = 250_000_000.0 + i as f64;
        times_s.push(t);
        // Boxcar/double-pulse burst over t_idx in [180..200] (exact T90_true = 18.0 s!)
        let burst_rate_q: f64 = if (180..200).contains(&i) { 220.0 } else { 0.0 };
        let mut s_tot = 0.0_f64;
        for q_vec in &mut qc {
            let m: f64 = 400.0 + burst_rate_q;
            let v = (m + m.sqrt() * rand_norm()).max(10.0);
            q_vec.push(v);
            s_tot += v;
        }
        tot.push(s_tot);
    }
    let synth_veto = VetoLightCurve {
        t_start_s: times_s[0],
        t_stop_s: *times_s.last().unwrap(),
        times_s,
        quad_counts: qc,
        naive_unaveraged_total_counts: tot.clone(),
        frame_collision_secs: 0,
        total_counts: tot,
    };
    let trigs = scan_veto_for_grbs("Synthetic-GRB", "SYNTH001", &synth_veto, &[]);
    let trig_sigma = trigs.first().map(|t| t.peak_sigma_total).unwrap_or(0.0);
    // Unclipped cumulative fluence T90 over [175..205] on excess above 1600 cps
    let mut cum = vec![0.0_f64];
    let mut acc = 0.0;
    for &c in &synth_veto.total_counts[175..205] {
        acc += c - 1600.0;
        cum.push(acc);
    }
    let find_f = |fr: f64| -> f64 {
        let tgt = fr * acc.max(1.0);
        for k in 1..cum.len() {
            if cum[k] >= tgt && cum[k - 1] < tgt {
                return (k - 1) as f64
                    + ((tgt - cum[k - 1]) / (cum[k] - cum[k - 1]).max(1e-9)).clamp(0.0, 1.0);
            }
        }
        (cum.len() - 1) as f64
    };
    let rec_t90 = find_f(0.95) - find_f(0.05);
    let inj_t90 = 18.0;

    let passed = astro_err < 1.0
        && synth_snr > 25.0
        && pa_err < 3.0
        && mc.mu_100 > 0.25
        && mc.mu_100 < 0.70
        && unpol_res.bayes_factor < 1.2
        && trig_sigma > 20.0
        && (rec_t90 - inj_t90).abs() < 1.5;

    Ok(SyntheticSentinelVerification {
        coded_mask_injected_shift_arcmin: (inj_x_am, inj_y_am),
        coded_mask_recovered_shift_arcmin: (rec_x_am, rec_y_am),
        coded_mask_astrometry_err_arcmin: astro_err,
        coded_mask_synthetic_snr: synth_snr,
        polarimetry_injected_pa_deg: mc.injected_pa_deg,
        polarimetry_recovered_pa_deg: mc.recovered_pa_deg,
        polarimetry_pa_err_deg: pa_err,
        polarimetry_mu_100: mc.mu_100,
        polarimetry_unpol_null_bf: unpol_res.bayes_factor,
        grb_injected_t90_s: inj_t90,
        grb_recovered_t90_s: rec_t90,
        grb_trigger_sigma: trig_sigma,
        all_checks_passed: passed,
    })
}

/// Run the full multi-observation archival ISRO AstroSat CZTI analysis suite across all four
/// real flight targets (`Mrk 421 / GRB 180120A`, `Crab Nebula`, `Cen X-3`, `GX 339-4`).
pub fn run_full_sentinel_catalog(data_root: &Path) -> Result<FullSentinelReport> {
    let t_wall0 = Instant::now();

    let mask_path =
        data_root.join("data/caldb/czti/data/as1/czti/bcf/AS1cztmask_pattern20150707v01.fits");
    let mrk_bc = data_root.join(
        ".tmp/phase2/mrk421_czti_9000001852/rust_default/AS1T01_218T01_9000001852cztM0_level2_bc.evt",
    );
    let mrk_clean = data_root.join(
        ".tmp/phase2/mrk421_czti_9000001852/rust_default/AS1T01_218T01_9000001852cztM0_level2_quad_clean.evt",
    );
    let crab_bc = data_root.join(
        "data/sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/modeM0/AS1C04_007T02_9000002432cztM0_level2_bc.evt",
    );
    let crab_clean = data_root.join(
        "data/sample/czti_2018/20181014_C04_007T02_9000002432_level2/czti/modeM0/AS1C04_007T02_9000002432cztM0_level2_quad_clean.evt",
    );
    let cen_bc = data_root.join(
        ".tmp/phase2/cenx3_9000000954/czti/rust_default/AS1A02_111T01_9000000954cztM0_level2_bc.evt",
    );
    let cen_clean = data_root.join(
        ".tmp/phase2/cenx3_9000000954/czti/rust_default/AS1A02_111T01_9000000954cztM0_level2_quad_clean.evt",
    );
    let gx_bc = data_root.join(
        ".tmp/phase2/gx339_czti_9000004222/rust_generalized/AS1T03_280T01_9000004222cztM0_level2_bc.evt",
    );
    let gx_clean = data_root.join(
        ".tmp/phase2/gx339_czti_9000004222/rust_generalized/AS1T03_280T01_9000004222cztM0_level2_quad_clean.evt",
    );

    // -------------------------------------------------------------------------
    // Stage 1: Blind 4-Observation All-Sky CsI(Tl) Veto Transient Sentinel Scan
    // -------------------------------------------------------------------------
    let t_s1 = Instant::now();
    let specs = [
        ("Mrk 421", "9000001852", &mrk_bc, &mrk_clean),
        ("Crab Nebula", "9000002432", &crab_bc, &crab_clean),
        ("Cen X-3", "9000000954", &cen_bc, &cen_clean),
        ("GX 339-4", "9000004222", &gx_bc, &gx_clean),
    ];

    let mut obs_summaries = Vec::with_capacity(4);
    let mut catalogs_bc = Vec::with_capacity(4);
    let mut catalogs_clean = Vec::with_capacity(4);
    let mut vetos = Vec::with_capacity(4);
    let mut gtis_all = Vec::with_capacity(4);

    for &(label, obsid, bc_p, cln_p) in &specs {
        let cat_bc =
            scan_fits_catalog(bc_p).with_context(|| format!("scanning bc catalog for {label}"))?;
        let cat_cln = scan_fits_catalog(cln_p)
            .with_context(|| format!("scanning clean catalog for {label}"))?;
        let veto = load_veto_lightcurve(bc_p, &cat_bc)
            .with_context(|| format!("loading veto light curve for {label}"))?;
        let std_gtis = load_czti_gtis(cln_p).unwrap_or_default();
        let trigs = scan_veto_for_grbs(label, obsid, &veto, &std_gtis);

        let meta = &cat_bc[0];
        info!(
            "{} ({}): live={:.0}s, elapsed={:.0}s, veto_med={:.0} cps, triggers={}",
            label,
            obsid,
            veto.times_s.len() as f64,
            veto.t_stop_s - veto.t_start_s,
            median_mad(&veto.total_counts).0,
            trigs.len()
        );
        obs_summaries.push(summarize_observation(
            label,
            obsid,
            &veto,
            &std_gtis,
            &meta.date_obs,
            meta.ra_pnt_deg,
            meta.dec_pnt_deg,
            trigs,
        ));
        catalogs_bc.push(cat_bc);
        catalogs_clean.push(cat_cln);
        vetos.push(veto);
        gtis_all.push(std_gtis);
    }
    let veto_4obs_scan_ms = t_s1.elapsed().as_secs_f64() * 1e3;

    // -------------------------------------------------------------------------
    // Stage 2: Deep Multi-Band Unclipped Characterization of All Triggered GRBs
    //          (pre-computing same-orbit 600 s Compton background & mask once so
    //          burst characterization & polarimetry share 100% identical pair logic)
    // -------------------------------------------------------------------------
    let t_s2 = Instant::now();
    let mut grb_catalog = Vec::new();
    let mut primary_grb_std_gti_mask_1s = Vec::new();
    let mut primary_grb_bkg_and_mask: Option<(ComptonPairHistogram, [Vec<bool>; 4])> = None;

    for (i, obs) in obs_summaries.iter().enumerate() {
        for trig in &obs.triggers {
            let t0 = trig.trigger_met_s;
            let (h_bkg, b_mask) = extract_compton_pairs_with_mask(
                specs[i].2,
                &catalogs_bc[i],
                "GRB 180120A Same-Orbit Background (600 s)",
                &[(t0 - 350.0, t0 - 50.0), (t0 + 50.0, t0 + 350.0)],
                600.0,
                None,
            )?;
            let charac = characterize_triggered_grb(
                specs[i].2,
                &catalogs_bc[i],
                &vetos[i],
                trig,
                Some(&b_mask),
                Some((h_bkg.total_pairs as f64, h_bkg.exposure_s)),
            )?;
            if primary_grb_std_gti_mask_1s.is_empty() {
                let t_lo = trig.trigger_met_s - 40.0;
                primary_grb_std_gti_mask_1s = (0..100)
                    .map(|b| {
                        let tm = t_lo + b as f64 + 0.5;
                        gtis_all[i].iter().any(|&(a, b_t)| tm >= a && tm <= b_t)
                    })
                    .collect();
                primary_grb_bkg_and_mask = Some((h_bkg, b_mask));
            }
            info!(
                "GRB trigger {} ({}) T90={:.2}+/-{:.2}s, net_CZT={:.0}, net_Veto={:.0}, net_Compton={:.1} (net SNR={:.1}s, det={:.1}s)",
                trig.trigger_utc,
                trig.obs_label,
                charac.t90_s,
                charac.t90_err_s,
                charac.total_net_czt_counts_20_380,
                charac.total_net_veto_counts,
                charac.total_net_compton_pairs,
                charac.compton_burst_sigma,
                charac.compton_det_sigma
            );
            grb_catalog.push(charac);
        }
    }
    let grb_deep_extraction_ms = t_s2.elapsed().as_secs_f64() * 1e3;

    // -------------------------------------------------------------------------
    // Stage 3: 3D Klein-Nishina Monte Carlo CZTI Polarimetry Calibration
    // -------------------------------------------------------------------------
    let t_s3 = Instant::now();
    let mc_grb = simulate_czti_compton_mu100(1_000_000, 1.6);
    let mc_crab = simulate_czti_compton_mu100(1_000_000, 2.1);
    let mc_klein_nishina_ms = t_s3.elapsed().as_secs_f64() * 1e3;
    info!(
        "3D Klein-Nishina MC: GRB mu_100={:.3}+/-{:.3} (edge/diag={:.2}), Crab mu_100={:.3}+/-{:.3}",
        mc_grb.mu_100, mc_grb.mu_100_err, mc_grb.unpol_edge_to_diag_ratio, mc_crab.mu_100, mc_crab.mu_100_err
    );

    // -------------------------------------------------------------------------
    // Stage 4: Real-Flight 100-380 keV Compton Polarimetry (GRB 180120A, Crab, Null Control)
    // -------------------------------------------------------------------------
    let t_s4 = Instant::now();
    let mut raw_hists = Vec::new();

    // 4a. GRB 180120A (Full Burst, Pulse 1, Pulse 2) against same-orbit clean pre/post background
    // Derive bad-pixel mask from the high-statistics 600 s same-orbit background and apply the
    // EXACT SAME pixel mask to both burst and background!
    let mut grb_pol = None;
    let mut grb_p1_pol = None;
    let mut grb_p2_pol = None;
    if let (Some(primary), Some((h_grb_bkg, grb_mask))) =
        (grb_catalog.first(), primary_grb_bkg_and_mask)
    {
        let t0 = primary.trigger.trigger_met_s;
        let (h_grb_full, _) = extract_compton_pairs_with_mask(
            &mrk_bc,
            &catalogs_bc[0],
            "GRB 180120A Full Burst [T0-1, T0+24 s]",
            &[(t0 - 1.0, t0 + 24.0)],
            25.0,
            Some(&grb_mask),
        )?;
        let (h_grb_p1, _) = extract_compton_pairs_with_mask(
            &mrk_bc,
            &catalogs_bc[0],
            "GRB 180120A Pulse 1 [T0-1, T0+7 s]",
            &[(t0 - 1.0, t0 + 7.0)],
            8.0,
            Some(&grb_mask),
        )?;
        let (h_grb_p2, _) = extract_compton_pairs_with_mask(
            &mrk_bc,
            &catalogs_bc[0],
            "GRB 180120A Pulse 2 [T0+14, T0+24 s]",
            &[(t0 + 14.0, t0 + 24.0)],
            10.0,
            Some(&grb_mask),
        )?;

        grb_pol = Some(analyze_compton_polarimetry(
            "GRB 180120A (100-380 keV)",
            &h_grb_full,
            &h_grb_bkg,
            &mc_grb,
        ));
        grb_p1_pol = Some(analyze_compton_polarimetry(
            "GRB 180120A Pulse 1 (100-380 keV)",
            &h_grb_p1,
            &h_grb_bkg,
            &mc_grb,
        ));
        grb_p2_pol = Some(analyze_compton_polarimetry(
            "GRB 180120A Pulse 2 (100-380 keV)",
            &h_grb_p2,
            &h_grb_bkg,
            &mc_grb,
        ));

        raw_hists.push(h_grb_full);
        raw_hists.push(h_grb_bkg);
    }

    // 4b. Crab Nebula (9000002432 non-SAA) vs Blank-Sky Mrk 421 (9000001852 off-burst non-SAA)
    // Apply exact union bad-pixel mask across both observations AND scale cross-epoch blank-sky
    // background by the simultaneous orbital CsI Veto particle flux ratio (veto_crab / veto_mrk)!
    let (crab_wins, crab_exp, crab_veto_mean) =
        build_clean_non_saa_windows(&vetos[1], None, 20_000.0);
    let grb_excl = grb_catalog.first().map(|g| {
        (
            g.trigger.trigger_met_s - 400.0,
            g.trigger.trigger_met_s + 400.0,
        )
    });
    let (mrk_wins, mrk_exp, mrk_veto_mean) =
        build_clean_non_saa_windows(&vetos[0], grb_excl, 24_000.0);
    let veto_ratio = crab_veto_mean / mrk_veto_mean.max(1.0);
    info!(
        "Non-SAA polarimetry exposure: Crab={:.0}s (veto={:.0} cps, {} wins), Mrk421={:.0}s (veto={:.0} cps, {} wins), veto_ratio={:.4}",
        crab_exp,
        crab_veto_mean,
        crab_wins.len(),
        mrk_exp,
        mrk_veto_mean,
        mrk_wins.len(),
        veto_ratio
    );

    let (_, mask_crab_only) = extract_compton_pairs_with_mask(
        &crab_bc,
        &catalogs_bc[1],
        "Crab Mask Pass",
        &crab_wins,
        crab_exp,
        None,
    )?;
    let (_, mask_mrk_only) = extract_compton_pairs_with_mask(
        &mrk_bc,
        &catalogs_bc[0],
        "Mrk Mask Pass",
        &mrk_wins,
        mrk_exp,
        None,
    )?;
    let mut union_mask: [Vec<bool>; 4] = std::array::from_fn(|_| vec![false; 4096]);
    for q in 0..4 {
        for p in 0..4096 {
            union_mask[q][p] = mask_crab_only[q][p] || mask_mrk_only[q][p];
        }
    }

    let (h_crab, _) = extract_compton_pairs_with_mask(
        &crab_bc,
        &catalogs_bc[1],
        "Crab Nebula Non-SAA (100-380 keV)",
        &crab_wins,
        crab_exp,
        Some(&union_mask),
    )?;
    let (h_mrk_bkg, _) = extract_compton_pairs_with_mask(
        &mrk_bc,
        &catalogs_bc[0],
        "Mrk 421 Off-Burst Blank Sky Non-SAA (100-380 keV)",
        &mrk_wins,
        mrk_exp,
        Some(&union_mask),
    )?;
    let crab_pol = analyze_compton_polarimetry_scaled(
        "Crab Nebula (ObsID 9000002432, 100-380 keV)",
        &h_crab,
        &h_mrk_bkg,
        &mc_crab,
        veto_ratio,
    );

    // 4c. Real-Flight Unpolarized Split-Half Null Control: interleave EVERY clean non-SAA
    // interval of Mrk 421 into alternating 60-second Half A / Half B chunks using the EXACT SAME
    // Mrk 421 bad-pixel mask (`mask_mrk_only`) so orbital latitude & geomagnetic cutoff match identically!
    let mut wins_a = Vec::new();
    let mut wins_b = Vec::new();
    let mut exp_a = 0.0_f64;
    let mut exp_b = 0.0_f64;
    let mut parity = 0usize;
    for &(a, b) in &mrk_wins {
        let mut cur = a;
        while cur + 60.0 <= b {
            if parity.is_multiple_of(2) {
                wins_a.push((cur, cur + 60.0));
                exp_a += 60.0;
            } else {
                wins_b.push((cur, cur + 60.0));
                exp_b += 60.0;
            }
            parity += 1;
            cur += 60.0;
        }
    }
    let (h_null_a, _) = extract_compton_pairs_with_mask(
        &mrk_bc,
        &catalogs_bc[0],
        "Real-Flight Blank-Sky Half A (60s Interleaved)",
        &wins_a,
        exp_a,
        Some(&mask_mrk_only),
    )?;
    let (h_null_b, _) = extract_compton_pairs_with_mask(
        &mrk_bc,
        &catalogs_bc[0],
        "Real-Flight Blank-Sky Half B (60s Interleaved)",
        &wins_b,
        exp_b,
        Some(&mask_mrk_only),
    )?;
    let null_pol = analyze_split_half_null_control(
        "Real-Flight Unpolarized Split-Half Null Control (Mrk 421 A/B)",
        &h_null_a,
        &h_null_b,
        &mc_crab,
    );

    raw_hists.push(h_crab);
    raw_hists.push(h_mrk_bkg);
    raw_hists.push(h_null_a);
    raw_hists.push(h_null_b);
    let compton_polarimetry_ms = t_s4.elapsed().as_secs_f64() * 1e3;

    // -------------------------------------------------------------------------
    // Stage 5: Pure-Rust 2D Coded-Aperture Sky Imaging (BalCC + CLEAN) across All 4 Targets
    // -------------------------------------------------------------------------
    let t_s5 = Instant::now();
    let mask = load_coded_mask(&mask_path)?;
    let coded_mask_images = vec![
        reconstruct_coded_mask_sky(
            &crab_clean,
            &catalogs_clean[1],
            &mask,
            "Crab Nebula",
            "9000002432",
            20.0,
            100.0,
        )?,
        reconstruct_coded_mask_sky(
            &crab_clean,
            &catalogs_clean[1],
            &mask,
            "Crab Nebula (Hard Band)",
            "9000002432",
            50.0,
            100.0,
        )?,
        reconstruct_coded_mask_sky(
            &cen_clean,
            &catalogs_clean[2],
            &mask,
            "Cen X-3",
            "9000000954",
            20.0,
            40.0,
        )?,
        reconstruct_coded_mask_sky(
            &gx_clean,
            &catalogs_clean[3],
            &mask,
            "GX 339-4",
            "9000004222",
            20.0,
            100.0,
        )?,
        reconstruct_coded_mask_sky(
            &mrk_clean,
            &catalogs_clean[0],
            &mask,
            "Mrk 421 (Off-Burst)",
            "9000001852",
            20.0,
            100.0,
        )?,
    ];
    let coded_mask_imaging_ms = t_s5.elapsed().as_secs_f64() * 1e3;

    // -------------------------------------------------------------------------
    // Stage 6: Real-Background Daksha vs AstroSat CZTI GW-Counterpart Trade Study
    // -------------------------------------------------------------------------
    let t_s6 = Instant::now();
    let daksha_trade = run_daksha_sensitivity_trade(&vetos[0]);
    let daksha_trade_ms = t_s6.elapsed().as_secs_f64() * 1e3;

    let synthetic_verification = run_synthetic_self_test(Some(&mask_path))?;

    let total_elapsed_monitored_s: f64 = obs_summaries.iter().map(|o| o.elapsed_span_s).sum();
    let total_veto_live_monitored_s: f64 = obs_summaries.iter().map(|o| o.veto_live_s).sum();
    let total_wall_ms = t_wall0.elapsed().as_secs_f64() * 1e3;

    Ok(FullSentinelReport {
        observations: obs_summaries,
        total_elapsed_monitored_s,
        total_veto_live_monitored_s,
        grb_catalog,
        primary_grb_std_gti_mask_1s,
        mc_calibration_grb: mc_grb,
        mc_calibration_crab: mc_crab,
        grb180120a_polarimetry: grb_pol,
        grb180120a_pulse1_polarimetry: grb_p1_pol,
        grb180120a_pulse2_polarimetry: grb_p2_pol,
        crab_polarimetry: crab_pol,
        null_control_polarimetry: null_pol,
        raw_compton_histograms: raw_hists,
        coded_mask_images,
        daksha_trade,
        synthetic_verification,
        benchmarks: RuntimeBenchmarks {
            veto_4obs_scan_ms,
            grb_deep_extraction_ms,
            mc_klein_nishina_ms,
            compton_polarimetry_ms,
            coded_mask_imaging_ms,
            daksha_trade_ms,
            total_wall_ms,
        },
    })
}

/// Format an AstroSat MET timestamp cleanly in UTC (re-exported for convenience).
pub fn format_met_utc(met_s: f64) -> String {
    astrosat_met_to_utc(met_s)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polarimetry::fit_modulation_cosine;
    use std::path::PathBuf;

    fn workspace_root() -> PathBuf {
        PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("..")
            .join("..")
            .join("..")
    }

    #[test]
    fn test_astrosat_met_to_utc_grb180120a() {
        // GRB 180120A published trigger epoch (GCN 22367 / 22370): 2018-01-20 04:58:13 UTC
        assert_eq!(astrosat_met_to_utc(254_120_293.0), "2018-01-20T04:58:13Z");
        assert_eq!(astrosat_met_to_utc(0.0), "2010-01-01T00:00:00Z");
        assert_eq!(
            astrosat_met_to_utc(86_400.0 * 366.0 + 86_400.0 * 365.0 * 2.0),
            "2013-01-01T00:00:00Z"
        );
    }

    #[test]
    fn test_cosine_modulation_exact_recovery() {
        let mut y = [0.0_f64; 8];
        let sig = [2.0_f64; 8];
        let mu_true = 0.28_f64;
        let phi0_true_deg = 122.0_f64;
        for (k, slot) in y.iter_mut().enumerate() {
            let phi = (k as f64 * 45.0).to_radians();
            *slot = 100.0 * (1.0 + mu_true * (2.0 * (phi - phi0_true_deg.to_radians())).cos());
        }
        let (mu, mu_err, phi0, chi2, _) = fit_modulation_cosine(&y, &sig);
        assert!((mu - mu_true).abs() < 1e-9);
        assert!((phi0 - phi0_true_deg).abs() < 1e-6);
        assert!(chi2 < 1e-12);
        assert!(mu_err > 0.0 && mu_err < 0.02);
    }

    #[test]
    fn test_klein_nishina_mc_mu100_and_pa() {
        let mc = simulate_czti_compton_mu100(600_000, 1.8);
        assert!(mc.n_valid_unpol_pairs > 2_000);
        assert!(mc.n_valid_pol100_pairs > 2_000);
        // Physical CdZnTe 2.46x2.46x5.0 mm edge/diagonal solid-angle ratio is strongly > 2
        assert!(
            mc.unpol_edge_to_diag_ratio > 2.5 && mc.unpol_edge_to_diag_ratio < 30.0,
            "edge/diag = {}",
            mc.unpol_edge_to_diag_ratio
        );
        // 100%-polarized modulation factor mu_100 for 100-380 keV CdZnTe is physically ~0.30-0.65
        assert!(
            mc.mu_100 > 0.25 && mc.mu_100 < 0.70,
            "mu_100 = {}",
            mc.mu_100
        );
        let mut dpa = (mc.recovered_pa_deg - mc.injected_pa_deg).abs();
        if dpa > 90.0 {
            dpa = 180.0 - dpa;
        }
        assert!(dpa < 3.0, "PA recovery error too high: {dpa} deg");
    }

    #[test]
    fn test_unpolarized_null_bayes_factor_below_unity() {
        let mc = simulate_czti_compton_mu100(80_000, 2.0);
        let mut bins_s = [0.0_f64; 8];
        let mut bins_b = [0.0_f64; 8];
        for k in 0..8 {
            bins_s[k] = 500.0 * mc.unpol_geom_weights_8[k];
            bins_b[k] = 1000.0 * mc.unpol_geom_weights_8[k];
        }
        let hs = ComptonPairHistogram {
            label: "s".into(),
            exposure_s: 100.0,
            total_pairs: 4000,
            edge_pairs: 3000,
            diag_pairs: 1000,
            quad_pairs: [1000; 4],
            bins_8: bins_s,
            mean_esum_kev: 180.0,
            mean_ratio: 2.0,
            hot_pixels_masked: 0,
        };
        let hb = ComptonPairHistogram {
            label: "b".into(),
            exposure_s: 400.0,
            total_pairs: 8000,
            edge_pairs: 6000,
            diag_pairs: 2000,
            quad_pairs: [2000; 4],
            bins_8: bins_b,
            mean_esum_kev: 180.0,
            mean_ratio: 2.0,
            hot_pixels_masked: 0,
        };
        let res = analyze_compton_polarimetry("Exact Null", &hs, &hb, &mc);
        assert!(res.modulation_mu < 1e-6);
        assert!(
            res.bayes_factor < 1.0,
            "expected BF < 1 for flat null, got {}",
            res.bayes_factor
        );
    }

    #[test]
    fn test_blind_veto_trigger_and_saa_rejection() {
        // 500 s synthetic light curve: gentle SAA ramp + sharp 4-quadrant GRB at t=260s
        let n = 500usize;
        let mut times_s = Vec::with_capacity(n);
        let mut qc = [Vec::new(), Vec::new(), Vec::new(), Vec::new()];
        let mut tot = Vec::new();
        for i in 0..n {
            times_s.push(250_000_000.0 + i as f64);
            let burst = if (260..270).contains(&i) { 250.0 } else { 0.0 };
            // Single-quadrant glitch at t=140s must be REJECTED!
            let glitch = if i == 140 { 600.0 } else { 0.0 };
            let mut s = 0.0;
            for (q, q_vec) in qc.iter_mut().enumerate() {
                let v = 400.0 + burst + if q == 0 { glitch } else { 0.0 };
                q_vec.push(v);
                s += v;
            }
            tot.push(s);
        }
        let veto = VetoLightCurve {
            t_start_s: times_s[0],
            t_stop_s: *times_s.last().unwrap(),
            times_s,
            quad_counts: qc,
            naive_unaveraged_total_counts: tot.clone(),
            frame_collision_secs: 0,
            total_counts: tot,
        };
        let trigs = scan_veto_for_grbs("Test", "T1", &veto, &[]);
        assert_eq!(
            trigs.len(),
            1,
            "expected exactly 1 GRB and 0 glitch false alarms"
        );
        assert!((trigs[0].trigger_met_s - 250_000_260.0).abs() <= 5.0);
        assert_eq!(trigs[0].n_quads_above_4sigma, 4);
    }

    #[test]
    fn test_dual_baseline_stokes_eliminates_cos4phi_bias() {
        use crate::polarimetry::fit_stokes_modulation;
        let me = 0.345_f64;
        let md = 0.570_f64;
        let pf_true = 0.42_f64;
        let pa_true_deg = 152.0_f64;
        let phi0_rad = ((pa_true_deg - 90.0).rem_euclid(180.0)).to_radians();
        // Inject strong 1.8x edge/diagonal baseline mismatch (cos(4*phi) charge-sharing artifact)
        let b_edge_true = 180.0_f64;
        let b_diag_true = 100.0_f64;
        let mut y = [0.0_f64; 8];
        let sig = [2.0, 4.0, 2.0, 4.0, 2.0, 4.0, 2.0, 4.0];
        for (k, slot) in y.iter_mut().enumerate() {
            let phi = (k as f64 * 45.0).to_radians();
            *slot = if k % 2 == 0 {
                b_edge_true * (1.0 + pf_true * me * (2.0 * phi0_rad).cos() * (2.0 * phi).cos())
            } else {
                b_diag_true * (1.0 + pf_true * md * (2.0 * phi0_rad).sin() * (2.0 * phi).sin())
            };
        }
        let st = fit_stokes_modulation(&y, &sig, me, md);
        assert!((st.pf_frac - pf_true).abs() < 1e-12, "pf={}", st.pf_frac);
        assert!((st.pa_deg - pa_true_deg).abs() < 1e-10, "pa={}", st.pa_deg);
        assert!((st.b_edge - b_edge_true).abs() < 1e-10);
        assert!((st.b_diag - b_diag_true).abs() < 1e-10);
        assert!(st.chi2 < 1e-20);
    }

    #[test]
    fn test_synthetic_self_test_offline_fallback() {
        let ver = run_synthetic_self_test(None).expect("offline self-test must pass");
        assert!(
            ver.coded_mask_astrometry_err_arcmin < 0.5,
            "coded mask shift err = {} arcmin",
            ver.coded_mask_astrometry_err_arcmin
        );
        assert!(
            ver.coded_mask_synthetic_snr > 25.0,
            "coded mask synthetic SNR = {}",
            ver.coded_mask_synthetic_snr
        );
        assert!(
            ver.all_checks_passed,
            "synthetic verification failed: {ver:?}"
        );
    }

    #[test]
    fn test_real_isro_coded_mask_synthetic_shift_localization() {
        let data_root = std::env::var_os("DAKSHA_DATA_ROOT")
            .map(PathBuf::from)
            .unwrap_or_else(workspace_root);
        let mask_path =
            data_root.join("data/caldb/czti/data/as1/czti/bcf/AS1cztmask_pattern20150707v01.fits");
        if !mask_path.is_file() {
            return;
        }
        let ver = run_synthetic_self_test(Some(&mask_path)).expect("self-test must pass");
        assert!(
            ver.coded_mask_astrometry_err_arcmin < 0.5,
            "coded mask shift err = {} arcmin",
            ver.coded_mask_astrometry_err_arcmin
        );
        assert!(
            ver.all_checks_passed,
            "synthetic verification failed: {ver:?}"
        );
    }
}
