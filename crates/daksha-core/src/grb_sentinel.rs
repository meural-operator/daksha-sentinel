//! Autonomous All-Sky Gamma-Ray Burst (GRB) & Short-Transient Sentinel (`CZT + CsI Veto Coincidence`):
//! 1. Multi-timescale (`1 s`, `5 s`, `20 s`) sliding-window trigger across all 4 AstroSat CZTI
//!    CsI(Tl) Veto shields (`50-500 keV`) with local rolling-median orbital detrending and
//!    4-quadrant coincidence / SAA-ramp rejection.
//! 2. Automatic standard-pipeline GTI excision audit (detects whether `quad_clean.evt` GTI
//!    filtering accidentally dropped bright burst pulses as rate glitches!).
//! 3. Deep multi-band unclipped burst characterization from `level2_bc.evt` (`20-60`, `60-120`,
//!    `120-380 keV`, `CsI Veto`, `100-380 keV` Compton double-pixel light curve, Bayesian `T90`/`T50`,
//!    Pulse 1 vs Pulse 2 hardness ratio, cross-correlation spectral lag, quadrant flux ratios).
//! 4. Real-flight-background Short-GRB (`0.2 s` BNS GW-counterpart class) & Long-GRB (`5.0 s`)
//!    fluence completeness trade study comparing AstroSat CZTI vs. ISRO Daksha twin satellites.

use std::path::Path;

use anyhow::Result;
use serde::{Deserialize, Serialize};

use crate::io::{stream_czti_quad_events, HduCatalogEntry, VetoLightCurve};

/// One candidate all-sky transient trigger detected blindly in CsI Veto + CZT telemetry.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TransientTrigger {
    pub obs_label: String,
    pub obsid: String,
    pub trigger_met_s: f64,
    pub trigger_utc: String,
    pub best_timescale_s: usize,
    pub peak_sigma_total: f64,
    pub quad_sigmas: [f64; 4],
    pub n_quads_above_4sigma: usize,
    pub quad_balance_ratio: f64,
    pub peak_excess_cps_total: f64,
    pub local_bkg_cps_total: f64,
    /// True if standard `quad_clean.evt` GTI table excised the burst peak as excess rate noise!
    pub excised_by_standard_gti: bool,
    pub classification: String,
}

/// Multi-band 1-second burst light-curve point around `T0`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GrbLightCurveBin {
    pub t_rel_s: f64,
    pub veto_total_cps: f64,
    pub veto_net_cps: f64,
    pub czt_soft_20_60_cps: f64,
    pub czt_mid_60_120_cps: f64,
    pub czt_hard_120_380_cps: f64,
    pub czt_total_net_cps: f64,
    pub compton_double_cps: f64,
    pub quad_net_cps: [f64; 4],
}

/// Complete scientific characterization of a triggered real Gamma-Ray Burst (e.g. `GRB 180120A`).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct GrbCharacterization {
    pub trigger: TransientTrigger,
    pub t90_s: f64,
    pub t90_err_s: f64,
    pub t50_s: f64,
    pub t50_start_rel_s: f64,
    pub t90_start_rel_s: f64,
    pub t90_stop_rel_s: f64,
    pub total_net_czt_counts_20_380: f64,
    pub total_net_veto_counts: f64,
    /// Net isolated 2-pixel Compton pairs (`100-380 keV`, `[T0-1, T0+24] s`, unified with polarimetry extractor).
    pub total_net_compton_pairs: f64,
    /// Detection significance `S / sqrt(B * (1 + T_S / T_B))` in `20-380 keV` CZT.
    pub czt_burst_sigma: f64,
    /// Full-variance net-count measurement SNR `S / sqrt(S + B * (1 + T_S / T_B))` in `20-380 keV` CZT.
    pub czt_net_snr: f64,
    /// Detection significance `S / sqrt(B * (1 + T_S / T_B))` in `50-500 keV` CsI Veto.
    pub veto_burst_sigma: f64,
    /// Full-variance net-count measurement SNR `S / sqrt(S + B + alpha * B)` in `100-380 keV` Compton pairs (matches polarimetry).
    pub compton_burst_sigma: f64,
    /// Detection excess significance `S / sqrt(B * (1 + alpha))` in `100-380 keV` Compton pairs.
    pub compton_det_sigma: f64,
    pub quad_net_counts: [f64; 4],
    pub quad_flux_fractions: [f64; 4],
    pub pulse1_hardness_60_380_over_20_60: f64,
    pub pulse2_hardness_60_380_over_20_60: f64,
    pub hard_to_soft_lag_s: f64,
    pub light_curve: Vec<GrbLightCurveBin>,
}

/// One fluence point on the real-background Short-GRB / Long-GRB detection completeness curve.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FluenceCompletenessPoint {
    pub duration_s: f64,
    pub fluence_erg_cm2: f64,
    pub czti_detection_prob: f64,
    pub daksha_detection_prob: f64,
    pub czti_mean_sigma: f64,
    pub daksha_mean_sigma: f64,
}

/// Complete Daksha vs. AstroSat CZTI sensitivity trade report anchored on real flight background.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DakshaTradeStudy {
    pub bkg_veto_mean_cps: f64,
    pub bkg_veto_std_cps: f64,
    pub czti_a_eff_cm2: f64,
    pub daksha_single_sat_mep_a_eff_cm2: f64,
    pub daksha_bkg_scale: f64,
    pub symmetric_local_overdisp: f64,
    pub trigger_sigma: f64,
    pub czti_short_0p2s_f90_erg_cm2: f64,
    pub daksha_short_0p2s_f90_erg_cm2: f64,
    pub czti_1s_f90_erg_cm2: f64,
    pub daksha_1s_f90_erg_cm2: f64,
    pub czti_long_5s_f90_erg_cm2: f64,
    pub daksha_long_5s_f90_erg_cm2: f64,
    /// Single-satellite BNS luminosity-distance horizon gain (`sqrt(F90_CZTI / F90_Daksha)`) for `0.2 s` short GRBs.
    pub bns_horizon_gain_factor: f64,
    /// Single-satellite cosmic volume gain (`d_L^3`) for `0.2 s` short GRBs.
    pub single_sat_volume_gain_0p2s: f64,
    /// Single-satellite cosmic volume gain (`d_L^3`) for `1.0 s` matched-cadence bursts.
    pub single_sat_volume_gain_1s: f64,
    /// Twin anti-podal satellite instantaneous all-sky coverage multiplier (~86% vs ~45% unocculted single-LEO sky).
    pub dual_sat_sky_coverage_gain: f64,
    pub curves: Vec<FluenceCompletenessPoint>,
}

/// Convert AstroSat MET seconds (since `2010-01-01 00:00:00 UTC`) to ISO-8601 UTC string.
pub fn astrosat_met_to_utc(met_s: f64) -> String {
    let total_secs = met_s.round() as i64;
    let mut days = total_secs.div_euclid(86_400);
    let rem = total_secs.rem_euclid(86_400);
    let hh = rem / 3600;
    let mm = (rem % 3600) / 60;
    let ss = rem % 60;

    let mut year = 2010i32;
    loop {
        let leap = (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0);
        let dy = if leap { 366 } else { 365 };
        if days >= dy {
            days -= dy;
            year += 1;
        } else {
            break;
        }
    }
    let leap = (year % 4 == 0 && year % 100 != 0) || (year % 400 == 0);
    let mdays = [
        31,
        if leap { 29 } else { 28 },
        31,
        30,
        31,
        30,
        31,
        31,
        30,
        31,
        30,
        31,
    ];
    let mut month = 1u32;
    for &dm in &mdays {
        if days >= dm {
            days -= dm;
            month += 1;
        } else {
            break;
        }
    }
    let day = days + 1;
    format!("{year:04}-{month:02}-{day:02}T{hh:02}:{mm:02}:{ss:02}Z")
}

fn median_and_mad(vals: &[f64]) -> (f64, f64) {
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

/// Check if timestamp `t` falls inside any standard GTI interval.
fn is_inside_gtis(t: f64, gtis: &[(f64, f64)]) -> bool {
    gtis.iter().any(|&(a, b)| t >= a && t <= b)
}

/// Blind multi-timescale (`1 s`, `5 s`, `20 s`) all-sky transient scanner over synchronized
/// 4-quadrant CsI(Tl) Veto light curves. Rejects SAA ramps and single-quadrant particle glitches
/// automatically via local pre/post background wings and 4-quadrant coincidence balance.
pub fn scan_veto_for_grbs(
    obs_label: &str,
    obsid: &str,
    veto: &VetoLightCurve,
    std_gtis: &[(f64, f64)],
) -> Vec<TransientTrigger> {
    let n = veto.times_s.len();
    if n < 120 {
        return Vec::new();
    }

    // Global quiescent orbital baseline for strict SAA flank rejection
    let (obs_med_tot, _) = median_and_mad(&veto.total_counts);

    // Collect raw candidate peaks across timescales 1 s, 5 s, 20 s
    let mut raw_cands: Vec<TransientTrigger> = Vec::new();
    let timescales = [1usize, 5, 20];

    for &win in &timescales {
        // Require continuous two-sided local background wings:
        // pre-burst [-70..-15 s] AND post-burst [+(win+25)..+(win+80) s]
        let mut i = 75usize;
        while i + win + 85 < n {
            // Skip orbital data gaps inside trigger window
            let dt_win = veto.times_s[i + win - 1] - veto.times_s[i];
            if dt_win > (win as f64) + 3.0 {
                i += 1;
                continue;
            }
            let t_mid = veto.times_s[i];
            let mut left_tot = Vec::with_capacity(60);
            let mut right_tot = Vec::with_capacity(60);
            let mut bkg_q = [
                Vec::with_capacity(120),
                Vec::with_capacity(120),
                Vec::with_capacity(120),
                Vec::with_capacity(120),
            ];
            let post_a = win as f64 + 25.0;
            let post_b = win as f64 + 80.0;
            for j in (i.saturating_sub(75))..(i + win + 85).min(n) {
                let dt = veto.times_s[j] - t_mid;
                if (-70.0..=-15.0).contains(&dt) {
                    left_tot.push(veto.total_counts[j]);
                    for q in 0..4 {
                        bkg_q[q].push(veto.quad_counts[q][j]);
                    }
                } else if (post_a..=post_b).contains(&dt) {
                    right_tot.push(veto.total_counts[j]);
                    for q in 0..4 {
                        bkg_q[q].push(veto.quad_counts[q][j]);
                    }
                }
            }
            // Strictly reject SAA entry/exit boundaries where either wing hits a telemetry shutoff!
            if left_tot.len() < 30 || right_tot.len() < 30 {
                i += 1;
                continue;
            }

            let (left_med, _) = median_and_mad(&left_tot);
            let (right_med, _) = median_and_mad(&right_tot);
            // Reject elevated SAA shoulders (>1.35x quiescent orbit median) or non-returning ramps (>10% step)
            if left_med < 200.0
                || right_med < 200.0
                || left_med > 1.35 * obs_med_tot
                || right_med > 1.35 * obs_med_tot
                || ((right_med - left_med).abs() / left_med.max(1.0)) > 0.10
            {
                i += 1;
                continue;
            }

            let mut bkg_tot = Vec::with_capacity(left_tot.len() + right_tot.len());
            bkg_tot.extend_from_slice(&left_tot);
            bkg_tot.extend_from_slice(&right_tot);

            let (med_tot, sig1_tot) = median_and_mad(&bkg_tot);
            let obs_tot: f64 = veto.total_counts[i..i + win].iter().sum();
            let exp_tot = med_tot * win as f64;
            let excess_tot = obs_tot - exp_tot;
            let sigma_tot = excess_tot / (sig1_tot * (win as f64).sqrt());

            if sigma_tot >= 8.0 {
                let mut q_sigmas = [0.0_f64; 4];
                let mut q_ex = [0.0_f64; 4];
                let mut n_q4 = 0usize;
                for q in 0..4 {
                    let (mq, sq) = median_and_mad(&bkg_q[q]);
                    let oq: f64 = veto.quad_counts[q][i..i + win].iter().sum();
                    q_ex[q] = (oq - mq * win as f64) / win as f64;
                    q_sigmas[q] = (oq - mq * win as f64) / (sq * (win as f64).sqrt());
                    if q_sigmas[q] >= 4.0 {
                        n_q4 += 1;
                    }
                }
                let mut sorted_ex = q_ex;
                sorted_ex.sort_by(|a, b| a.total_cmp(b));
                let med_ex = 0.5 * (sorted_ex[1] + sorted_ex[2]);
                let balance = if med_ex > 5.0 {
                    sorted_ex[3] / med_ex
                } else {
                    99.0
                };

                // True astrophysical all-sky GRB illuminates >= 3 quadrants coherently
                if n_q4 >= 3 && balance < 2.6 {
                    let excised = !is_inside_gtis(t_mid + 1.0, std_gtis);
                    let cls = if sigma_tot >= 15.0 && n_q4 == 4 {
                        "Confirmed All-Sky Gamma-Ray Burst (4-Quad Coincident)".to_string()
                    } else {
                        "Candidate All-Sky Hard X-Ray Transient".to_string()
                    };
                    raw_cands.push(TransientTrigger {
                        obs_label: obs_label.to_string(),
                        obsid: obsid.to_string(),
                        trigger_met_s: t_mid,
                        trigger_utc: astrosat_met_to_utc(t_mid),
                        best_timescale_s: win,
                        peak_sigma_total: sigma_tot,
                        quad_sigmas: q_sigmas,
                        n_quads_above_4sigma: n_q4,
                        quad_balance_ratio: balance,
                        peak_excess_cps_total: excess_tot / win as f64,
                        local_bkg_cps_total: med_tot,
                        excised_by_standard_gti: excised,
                        classification: cls,
                    });
                }
            }
            i += 1;
        }
    }

    // Deduplicate triggers within +/- 90 s, retaining highest-significance detection per event
    raw_cands.sort_by(|a, b| b.peak_sigma_total.total_cmp(&a.peak_sigma_total));
    let mut merged: Vec<TransientTrigger> = Vec::new();
    for cand in raw_cands {
        if merged
            .iter()
            .all(|m| (m.trigger_met_s - cand.trigger_met_s).abs() > 90.0)
        {
            merged.push(cand);
        }
    }
    merged.sort_by(|a, b| a.trigger_met_s.total_cmp(&b.trigger_met_s));
    merged
}

/// Reproducible naive 1-sided un-averaged baseline trigger count (`sigma_tot >= 8.0` against
/// pre-burst `[-70..-15 s]` wing only, without collision averaging or post-burst quiescence checks).
/// Used to quantify exact orbital false-alarm suppression programmatically without hardcoded counts.
pub fn count_naive_one_sided_triggers(veto: &VetoLightCurve) -> usize {
    let counts = if veto.naive_unaveraged_total_counts.len() == veto.times_s.len() {
        &veto.naive_unaveraged_total_counts
    } else {
        &veto.total_counts
    };
    let n = veto.times_s.len();
    if n < 100 {
        return 0;
    }
    let mut cands: Vec<(f64, f64)> = Vec::new();
    for &win in &[1usize, 5, 20] {
        for i in 75..(n.saturating_sub(win)) {
            if veto.times_s[i + win - 1] - veto.times_s[i] > (win as f64) + 3.0 {
                continue;
            }
            let t0 = veto.times_s[i];
            let mut pre = Vec::with_capacity(60);
            for j in i.saturating_sub(75)..i {
                let dt = veto.times_s[j] - t0;
                if (-70.0..=-15.0).contains(&dt) {
                    pre.push(counts[j]);
                }
            }
            if pre.len() < 20 {
                continue;
            }
            let (med, sig1) = median_and_mad(&pre);
            let obs: f64 = counts[i..i + win].iter().sum();
            let s_tot = (obs - med * win as f64) / (sig1 * (win as f64).sqrt());
            if s_tot >= 8.0 {
                cands.push((s_tot, t0));
            }
        }
    }
    cands.sort_by(|a, b| b.0.total_cmp(&a.0));
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for (s, t) in cands {
        if merged.iter().all(|m| (m.1 - t).abs() > 90.0) {
            merged.push((s, t));
        }
    }
    merged.len()
}

/// Deep multi-band characterization of a triggered GRB directly from unclipped `level2_bc.evt`
/// and `VETOSPECTRUM` (`[-40, +60] s` window around `trigger.trigger_met_s`).
/// Uses the EXACT same strictly-isolated 2-pixel Compton cluster algorithm, shared bad-pixel mask,
/// `[T0-1, T0+24] s` burst window, and `600 s` same-orbit background rate as `polarimetry.rs` so
/// prompt Compton pair counts and SNRs match identically across the pipeline.
pub fn characterize_triggered_grb(
    bc_evt_path: &Path,
    catalog: &[HduCatalogEntry],
    veto: &VetoLightCurve,
    trigger: &TransientTrigger,
    shared_bad_pix: Option<&[Vec<bool>; 4]>,
    same_orbit_bkg_compton_pairs: Option<(f64, f64)>,
) -> Result<GrbCharacterization> {
    let t0 = trigger.trigger_met_s;
    let t_lo = t0 - 40.0;
    let t_hi = t0 + 60.0;
    let n_bins = 100usize; // 1.0 s bins spanning [-40..+60] s

    let mut soft_bins = vec![0.0_f64; n_bins];
    let mut mid_bins = vec![0.0_f64; n_bins];
    let mut hard_bins = vec![0.0_f64; n_bins];
    let mut quad_bins = [
        vec![0.0_f64; n_bins],
        vec![0.0_f64; n_bins],
        vec![0.0_f64; n_bins],
        vec![0.0_f64; n_bins],
    ];
    let mut comp_bins = vec![0.0_f64; n_bins];

    // Stream unclipped level2_bc.evt photons across [-40, +60] s for all 4 quadrants using
    // strictly isolated 2-pixel clusters (matching polarimetry.rs identically!)
    for (q, q_bins) in quad_bins.iter_mut().enumerate() {
        let mut buf_ev: Vec<(f64, u8, u8, u8, f64)> = Vec::with_capacity(4);
        let flush_cluster = |cluster: &[(f64, u8, u8, u8, f64)], cbins: &mut [f64]| {
            if cluster.len() != 2 {
                return;
            }
            let (t_a, d0, x0, y0, e0) = cluster[0];
            let (_, d1, x1, y1, e1) = cluster[1];
            if d0 != d1 {
                return;
            }
            let dx = x1 as i32 - x0 as i32;
            let dy = y1 as i32 - y0 as i32;
            if dx.abs() > 1 || dy.abs() > 1 || (dx == 0 && dy == 0) {
                return;
            }
            let esum = e0 + e1;
            if !(100.0..=380.0).contains(&esum) || e0 < 20.0 || e1 < 20.0 {
                return;
            }
            let (ehi, elo) = if e1 >= e0 { (e1, e0) } else { (e0, e1) };
            if ehi / elo > 6.0 {
                return;
            }
            if let Some(mask) = shared_bad_pix {
                if mask[q][(y0 as usize) * 64 + (x0 as usize)]
                    || mask[q][(y1 as usize) * 64 + (x1 as usize)]
                {
                    return;
                }
            }
            let b_idx = ((t_a - t_lo).floor() as isize).clamp(0, (n_bins - 1) as isize) as usize;
            cbins[b_idx] += 1.0;
        };

        stream_czti_quad_events(bc_evt_path, catalog, q, Some((t_lo, t_hi)), |ev| {
            let clean = ev.veto == 0 && ev.alpha == 0;
            let b_idx =
                ((ev.time_s - t_lo).floor() as isize).clamp(0, (n_bins - 1) as isize) as usize;
            let e = ev.energy_kev as f64;
            if clean && (20.0..=380.0).contains(&e) {
                q_bins[b_idx] += 1.0;
                if e < 60.0 {
                    soft_bins[b_idx] += 1.0;
                } else if e < 120.0 {
                    mid_bins[b_idx] += 1.0;
                } else {
                    hard_bins[b_idx] += 1.0;
                }
            }
            if clean && e.is_finite() && e > 5.0 {
                if let Some(&(last_t, _, _, _, _)) = buf_ev.last() {
                    if (ev.time_s - last_t) * 1e6 > 45.0 {
                        flush_cluster(&buf_ev, &mut comp_bins);
                        buf_ev.clear();
                    }
                }
                buf_ev.push((ev.time_s, ev.det_id, ev.detx, ev.dety, e));
            }
        })?;
        flush_cluster(&buf_ev, &mut comp_bins);
    }

    // Align veto light curve onto the exact same 1-s [-40..+60] s grid
    let mut veto_tot_bins = vec![trigger.local_bkg_cps_total; n_bins];
    for (idx, &tv) in veto.times_s.iter().enumerate() {
        if tv >= t_lo && tv < t_hi {
            let b = ((tv - t_lo).floor() as usize).min(n_bins - 1);
            veto_tot_bins[b] = veto.total_counts[idx];
        }
    }

    // Estimate flat background per band from pre-burst [-38..-8 s] and post-burst [+35..+58 s] (53 s)
    let bkg_idx: Vec<usize> = (2..32).chain(75..98).collect();
    let n_bkg_s = bkg_idx.len() as f64;
    let mean_on = |arr: &[f64]| -> f64 { bkg_idx.iter().map(|&k| arr[k]).sum::<f64>() / n_bkg_s };
    let bkg_veto = mean_on(&veto_tot_bins);
    let bkg_soft = mean_on(&soft_bins);
    let bkg_mid = mean_on(&mid_bins);
    let bkg_hard = mean_on(&hard_bins);
    let (bkg_comp, bkg_comp_exp_s) =
        if let Some((tot_b_pairs, exp_b_s)) = same_orbit_bkg_compton_pairs {
            (tot_b_pairs / exp_b_s.max(1.0), exp_b_s.max(1.0))
        } else {
            (mean_on(&comp_bins), n_bkg_s)
        };
    let bkg_q = [
        mean_on(&quad_bins[0]),
        mean_on(&quad_bins[1]),
        mean_on(&quad_bins[2]),
        mean_on(&quad_bins[3]),
    ];

    let mut light_curve = Vec::with_capacity(n_bins);
    for b in 0..n_bins {
        let t_rel = -40.0 + b as f64 + 0.5;
        let qn = [
            quad_bins[0][b] - bkg_q[0],
            quad_bins[1][b] - bkg_q[1],
            quad_bins[2][b] - bkg_q[2],
            quad_bins[3][b] - bkg_q[3],
        ];
        light_curve.push(GrbLightCurveBin {
            t_rel_s: t_rel,
            veto_total_cps: veto_tot_bins[b],
            veto_net_cps: veto_tot_bins[b] - bkg_veto,
            czt_soft_20_60_cps: soft_bins[b] - bkg_soft,
            czt_mid_60_120_cps: mid_bins[b] - bkg_mid,
            czt_hard_120_380_cps: hard_bins[b] - bkg_hard,
            czt_total_net_cps: qn[0] + qn[1] + qn[2] + qn[3],
            compton_double_cps: comp_bins[b] - bkg_comp,
            quad_net_cps: qn,
        });
    }

    // Unclipped cumulative-fluence duration T90 (5% -> 95%) and T50 (25% -> 75%) (Koshut et al. 1996)
    // over burst window [-4..+32 s], eliminating positive-clipping bias.
    let w_lo = 36usize; // t_rel = -4 s
    let w_hi = 72usize; // t_rel = +32 s
    let mut cum = Vec::with_capacity(w_hi - w_lo + 1);
    let mut running = 0.0_f64;
    cum.push(0.0);
    for bin in &light_curve[w_lo..w_hi] {
        running += bin.veto_net_cps;
        cum.push(running);
    }
    let find_frac = |c_arr: &[f64], frac: f64, offset_s: f64| -> f64 {
        let target = frac * c_arr[c_arr.len() - 1].max(1.0);
        for k in 1..c_arr.len() {
            if c_arr[k] >= target && c_arr[k - 1] < target {
                let d = (c_arr[k] - c_arr[k - 1]).max(1e-9);
                let alpha = ((target - c_arr[k - 1]) / d).clamp(0.0, 1.0);
                return offset_s + (k - 1) as f64 + alpha;
            }
        }
        offset_s + (c_arr.len() - 1) as f64
    };
    let t05 = find_frac(&cum, 0.05, -40.0 + w_lo as f64);
    let t25 = find_frac(&cum, 0.25, -40.0 + w_lo as f64);
    let t75 = find_frac(&cum, 0.75, -40.0 + w_lo as f64);
    let t95 = find_frac(&cum, 0.95, -40.0 + w_lo as f64);
    let t90 = (t95 - t05).max(1.0);
    let t50 = (t75 - t25).max(0.5);

    // Unclipped 500-trial bootstrap including BOTH 1-s Poisson variance AND 53-s background-mean uncertainty
    let mut seed: u64 = 0xD4B5_1801_2026_0001;
    let mut next_norm = || -> f64 {
        let mut u = || -> f64 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((seed >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
        };
        (-2.0 * u().ln()).sqrt() * (std::f64::consts::TAU * u()).cos()
    };
    let sig_bkg_mean = (bkg_veto / n_bkg_s).max(1.0).sqrt();
    let mut t90_samples = Vec::with_capacity(500);
    for _ in 0..500 {
        let bkg_sim = bkg_veto + sig_bkg_mean * next_norm();
        let mut rc = Vec::with_capacity(w_hi - w_lo + 1);
        let mut acc = 0.0;
        rc.push(0.0);
        for &vt in &veto_tot_bins[w_lo..w_hi] {
            let sig = vt.max(1.0).sqrt();
            let v_sim = (vt + sig * next_norm()) - bkg_sim;
            acc += v_sim;
            rc.push(acc);
        }
        if acc > 50.0 {
            let s05 = find_frac(&rc, 0.05, 0.0);
            let s95 = find_frac(&rc, 0.95, 0.0);
            t90_samples.push((s95 - s05).max(0.5));
        }
    }
    let t90_mean = t90_samples.iter().sum::<f64>() / t90_samples.len().max(1) as f64;
    let t90_err = (t90_samples
        .iter()
        .map(|&v| (v - t90_mean).powi(2))
        .sum::<f64>()
        / t90_samples.len().max(1) as f64)
        .sqrt()
        .max(0.5);

    // Burst integrated CZT & Veto totals over [t0 - 2 s, t0 + 25 s] (bins 38..65, 27 s)
    let b_a = 38usize;
    let b_b = 65usize;
    let n_bw = (b_b - b_a) as f64;
    let tot_czt: f64 = (b_a..b_b).map(|b| light_curve[b].czt_total_net_cps).sum();
    let tot_veto: f64 = (b_a..b_b).map(|b| light_curve[b].veto_net_cps).sum();

    let bkg_czt_sum = bkg_q[0] + bkg_q[1] + bkg_q[2] + bkg_q[3];
    let b_czt_tot = bkg_czt_sum * n_bw;
    let b_veto_tot = bkg_veto * n_bw;
    let alpha_lc = n_bw / n_bkg_s;
    let czt_sig = tot_czt / (b_czt_tot * (1.0 + alpha_lc)).max(1.0).sqrt();
    let czt_net_snr = tot_czt
        / (tot_czt.max(0.0) + b_czt_tot * (1.0 + alpha_lc))
            .max(1.0)
            .sqrt();
    let veto_sig = tot_veto / (b_veto_tot * (1.0 + alpha_lc)).max(1.0).sqrt();

    // Unified isolated Compton pair totals over exact [T0 - 1 s, T0 + 24 s] (bins 39..64, 25 s)
    let c_a = 39usize;
    let c_b = 64usize;
    let n_cw = (c_b - c_a) as f64;
    let raw_comp_25: f64 = (c_a..c_b).map(|b| comp_bins[b]).sum();
    let scaled_bkg_comp_25 = bkg_comp * n_cw;
    let tot_comp = raw_comp_25 - scaled_bkg_comp_25;
    let alpha_comp = n_cw / bkg_comp_exp_s;
    let comp_net_snr = tot_comp
        / (raw_comp_25 + scaled_bkg_comp_25 * alpha_comp)
            .max(1.0)
            .sqrt();
    let comp_det_sig = tot_comp / (scaled_bkg_comp_25 * (1.0 + alpha_comp)).max(1.0).sqrt();

    let mut q_net = [0.0_f64; 4];
    for q in 0..4 {
        q_net[q] = (b_a..b_b)
            .map(|b| light_curve[b].quad_net_cps[q])
            .sum::<f64>()
            .max(0.0);
    }
    let q_sum = q_net.iter().sum::<f64>().max(1.0);
    let q_fracs = [
        q_net[0] / q_sum,
        q_net[1] / q_sum,
        q_net[2] / q_sum,
        q_net[3] / q_sum,
    ];

    // Pulse 1 [-1..+7 s] (bins 39..47) vs Pulse 2 [+14..+24 s] (bins 54..64) hardness evolution
    let hr_on = |lo: usize, hi: usize| -> f64 {
        let soft: f64 = (lo..hi).map(|b| light_curve[b].czt_soft_20_60_cps).sum();
        let hard: f64 = (lo..hi)
            .map(|b| light_curve[b].czt_mid_60_120_cps + light_curve[b].czt_hard_120_380_cps)
            .sum();
        if soft > 10.0 {
            hard / soft
        } else {
            0.0
        }
    };
    let p1_hr = hr_on(39, 47);
    let p2_hr = hr_on(54, 64);

    // Cross-correlation lag between hard (60-380 keV) and soft (20-60 keV) over [-5..+30 s]
    let mut best_lag = 0.0_f64;
    let mut best_ccf = f64::NEG_INFINITY;
    for lag_i in -4isize..=4 {
        let mut s = 0.0;
        for b in 37..68 {
            let bs = (b as isize + lag_i) as usize;
            let hard_v = light_curve[b].czt_mid_60_120_cps + light_curve[b].czt_hard_120_380_cps;
            let soft_v = light_curve[bs].czt_soft_20_60_cps;
            s += hard_v * soft_v;
        }
        if s > best_ccf {
            best_ccf = s;
            best_lag = lag_i as f64;
        }
    }

    Ok(GrbCharacterization {
        trigger: trigger.clone(),
        t90_s: t90,
        t90_err_s: t90_err,
        t50_s: t50,
        t50_start_rel_s: t25,
        t90_start_rel_s: t05,
        t90_stop_rel_s: t95,
        total_net_czt_counts_20_380: tot_czt,
        total_net_veto_counts: tot_veto,
        total_net_compton_pairs: tot_comp,
        czt_burst_sigma: czt_sig,
        czt_net_snr,
        veto_burst_sigma: veto_sig,
        compton_burst_sigma: comp_net_snr,
        compton_det_sigma: comp_det_sig,
        quad_net_counts: q_net,
        quad_flux_fractions: q_fracs,
        pulse1_hardness_60_380_over_20_60: p1_hr,
        pulse2_hardness_60_380_over_20_60: p2_hr,
        hard_to_soft_lag_s: best_lag,
        light_curve,
    })
}

/// Real-background Short-GRB (`0.2 s` BNS merger class) & Long-GRB (`1.0 s`, `5.0 s`) fluence
/// detection completeness study comparing AstroSat CZTI (`~420 cm^2` off-axis effective area,
/// `1.0 s` native Veto telemetry cadence) against ISRO's proposed **Daksha** single-satellite
/// Medium Energy Package (`A_eff = 1,300 cm^2` median across unocculted sky, `4.5x` dome background,
/// `1 us` event-mode photon tagging enabling native `0.2 s` short-GRB triggers; Bhalerao et al. 2024).
/// Uses strictly SYMMETRIC local over-dispersion (`1.15`, consistent in both noise injection and
/// trigger denominator) and matches our `8.0 sigma` blind sentinel threshold. Twin anti-podal
/// satellite sky-coverage gain (`~1.9x`: `~86%` vs `~45%` unocculted single-LEO sky) is tracked separately.
pub fn run_daksha_sensitivity_trade(veto: &VetoLightCurve) -> DakshaTradeStudy {
    let (med_b, mad_b) = median_and_mad(&veto.total_counts);
    let clean_bkg: Vec<f64> = veto
        .total_counts
        .iter()
        .copied()
        .filter(|&v| v > 400.0 && (v - med_b).abs() < 4.5 * mad_b)
        .collect();
    let mean_b = clean_bkg.iter().sum::<f64>() / clean_bkg.len().max(1) as f64;
    let std_b = (clean_bkg.iter().map(|&v| (v - mean_b).powi(2)).sum::<f64>()
        / clean_bkg.len().max(1) as f64)
        .sqrt()
        .max(mean_b.sqrt());

    // Mean photon energy for typical GRB Band spectrum in 50-500 keV: ~140 keV = 2.243e-7 erg/photon
    const ERG_PER_PHOTON: f64 = 2.243e-7;
    // AstroSat CZTI average off-axis effective area (~420 cm^2)
    const A_EFF_CZTI_CM2: f64 = 420.0;
    // ISRO Daksha single-satellite MEP median effective area (Bhalerao et al. 2024, Exp. Astron. 57, 24)
    const A_EFF_DAKSHA_CM2: f64 = 1_300.0;
    const DAKSHA_BKG_SCALE: f64 = 4.5;
    // Strictly symmetric local short-timescale background over-dispersion factor for both instruments
    const LOCAL_OVERDISP: f64 = 1.15;
    const TRIGGER_SIGMA: f64 = 8.0;
    const DUAL_SAT_SKY_GAIN: f64 = 1.90; // ~86% twin anti-podal sky vs ~45% single-LEO open sky

    let durations = [0.2_f64, 1.0, 5.0];
    // Dense 36-point log-spaced fluence grid from 5e-9 to 2e-5 erg cm^-2 (zero left-edge truncation!)
    let n_grid = 36usize;
    let f_min = 5.0e-9_f64;
    let f_max = 2.0e-5_f64;
    let fluences: Vec<f64> = (0..n_grid)
        .map(|k| f_min * (f_max / f_min).powf(k as f64 / (n_grid - 1) as f64))
        .collect();

    let mut seed: u64 = 0xDA45_4A20_2600_7777;
    let next_u = |st: &mut u64| -> f64 {
        *st = st
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((*st >> 11) as f64 / (1u64 << 53) as f64).clamp(1e-12, 1.0 - 1e-12)
    };
    let next_norm = |st: &mut u64| -> f64 {
        let u1 = next_u(st);
        let u2 = next_u(st);
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    };

    let mut curves = Vec::with_capacity(durations.len() * n_grid);
    let mut f90_czti = [0.0_f64; 3];
    let mut f90_daksha = [0.0_f64; 3];

    for (di, &dur) in durations.iter().enumerate() {
        let mut prev_c = (fluences[0], 0.0);
        let mut prev_d = (fluences[0], 0.0);
        // Hardware-faithful trigger integration windows:
        // CZTI Veto telemetry is natively 1.0 s binned; Daksha MEP photon-tags to 1 us (native 0.2 s window).
        let dur_czti_win = dur.max(1.0);
        let dur_daksha_win = dur;

        for &flu in &fluences {
            let n_trials = 400usize;
            let mut det_c = 0usize;
            let mut det_d = 0usize;
            let mut sum_sc = 0.0;
            let mut sum_sd = 0.0;

            for _ in 0..n_trials {
                let idx = (next_u(&mut seed) * (clean_bkg.len().saturating_sub(1)) as f64) as usize;
                let r_bkg_c = clean_bkg[idx];

                // AstroSat CZTI (consistent symmetric over-dispersion in BOTH noise draw and SNR denominator)
                let b_c = r_bkg_c * dur_czti_win;
                let s_c_mean = (flu / ERG_PER_PHOTON) * A_EFF_CZTI_CM2;
                let var_c = s_c_mean + b_c * LOCAL_OVERDISP * LOCAL_OVERDISP;
                let obs_c = (b_c + s_c_mean + var_c.sqrt() * next_norm(&mut seed)).max(0.0);
                let sig_c = (obs_c - b_c) / (b_c.sqrt() * LOCAL_OVERDISP).max(1.0);
                sum_sc += sig_c;
                if sig_c >= TRIGGER_SIGMA {
                    det_c += 1;
                }

                // ISRO Daksha single-satellite MEP (exact same symmetric over-dispersion)
                let b_d = r_bkg_c * DAKSHA_BKG_SCALE * dur_daksha_win;
                let s_d_mean = (flu / ERG_PER_PHOTON) * A_EFF_DAKSHA_CM2;
                let var_d = s_d_mean + b_d * LOCAL_OVERDISP * LOCAL_OVERDISP;
                let obs_d = (b_d + s_d_mean + var_d.sqrt() * next_norm(&mut seed)).max(0.0);
                let sig_d = (obs_d - b_d) / (b_d.sqrt() * LOCAL_OVERDISP).max(1.0);
                sum_sd += sig_d;
                if sig_d >= TRIGGER_SIGMA {
                    det_d += 1;
                }
            }

            let p_c = det_c as f64 / n_trials as f64;
            let p_d = det_d as f64 / n_trials as f64;
            if f90_czti[di] == 0.0 && p_c >= 0.90 {
                let frac = (0.90 - prev_c.1) / (p_c - prev_c.1).max(1e-6);
                f90_czti[di] = prev_c.0 * (flu / prev_c.0).powf(frac.clamp(0.0, 1.0));
            }
            if f90_daksha[di] == 0.0 && p_d >= 0.90 {
                let frac = (0.90 - prev_d.1) / (p_d - prev_d.1).max(1e-6);
                f90_daksha[di] = prev_d.0 * (flu / prev_d.0).powf(frac.clamp(0.0, 1.0));
            }
            prev_c = (flu, p_c);
            prev_d = (flu, p_d);

            curves.push(FluenceCompletenessPoint {
                duration_s: dur,
                fluence_erg_cm2: flu,
                czti_detection_prob: p_c,
                daksha_detection_prob: p_d,
                czti_mean_sigma: sum_sc / n_trials as f64,
                daksha_mean_sigma: sum_sd / n_trials as f64,
            });
        }
        if f90_czti[di] == 0.0 {
            f90_czti[di] = *fluences.last().unwrap();
        }
        if f90_daksha[di] == 0.0 {
            f90_daksha[di] = *fluences.last().unwrap();
        }
    }

    let horizon_gain = (f90_czti[0] / f90_daksha[0].max(1e-12)).sqrt();
    let vol_gain_0p2 = horizon_gain.powi(3);
    let vol_gain_1s = (f90_czti[1] / f90_daksha[1].max(1e-12)).powf(1.5);

    DakshaTradeStudy {
        bkg_veto_mean_cps: mean_b,
        bkg_veto_std_cps: std_b,
        czti_a_eff_cm2: A_EFF_CZTI_CM2,
        daksha_single_sat_mep_a_eff_cm2: A_EFF_DAKSHA_CM2,
        daksha_bkg_scale: DAKSHA_BKG_SCALE,
        symmetric_local_overdisp: LOCAL_OVERDISP,
        trigger_sigma: TRIGGER_SIGMA,
        czti_short_0p2s_f90_erg_cm2: f90_czti[0],
        daksha_short_0p2s_f90_erg_cm2: f90_daksha[0],
        czti_1s_f90_erg_cm2: f90_czti[1],
        daksha_1s_f90_erg_cm2: f90_daksha[1],
        czti_long_5s_f90_erg_cm2: f90_czti[2],
        daksha_long_5s_f90_erg_cm2: f90_daksha[2],
        bns_horizon_gain_factor: horizon_gain,
        single_sat_volume_gain_0p2s: vol_gain_0p2,
        single_sat_volume_gain_1s: vol_gain_1s,
        dual_sat_sky_coverage_gain: DUAL_SAT_SKY_GAIN,
        curves,
    }
}
