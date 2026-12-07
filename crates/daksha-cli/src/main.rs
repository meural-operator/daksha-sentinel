//! CLI entry point for **daksha-sentinel**: Autonomous All-Sky Gamma-Ray Burst Sentinel,
//! Hard X-Ray Compton Polarimeter, and 2D Coded-Aperture Sky Imager for AstroSat CZTI & Daksha.

use std::fs;
use std::path::PathBuf;

use anyhow::Result;
use clap::{Parser, Subcommand};
use tracing_subscriber::EnvFilter;

use daksha_core::{run_full_sentinel_catalog, run_synthetic_self_test};

#[derive(Parser)]
#[command(
    name = "daksha-sentinel",
    version,
    about = "Autonomous All-Sky GRB Detection, 100-380 keV Compton Polarimetry & 2D Coded-Aperture Imaging for AstroSat CZTI & Daksha"
)]
struct Cli {
    #[command(subcommand)]
    command: Commands,
}

#[derive(Subcommand)]
enum Commands {
    /// Run synthetic-truth end-to-end verification across coded-mask, Klein-Nishina MC & GRB engines.
    ///
    /// Executes 100% offline using a deterministic 50%-open 64x64 synthetic coded mask when the
    /// optional ISRO CZTI mask CALDB FITS file is absent.
    SelfTest {
        /// Optional path to a data root containing ISRO CZTI CALDB (`AS1cztmask_pattern20150707v01.fits`).
        #[arg(long, default_value = ".")]
        data_root: PathBuf,
    },
    /// Run the complete 4-observation archival ISRO AstroSat CZTI catalog & export JSON results.
    FullRun {
        /// Path to the data root containing archival CZTI datasets and CALDB.
        #[arg(long, default_value = ".")]
        data_root: PathBuf,
        /// Optional output path for full JSON scientific report.
        #[arg(long)]
        output: Option<PathBuf>,
    },
}

fn locate_coded_mask(data_root: &std::path::Path) -> Option<PathBuf> {
    let candidates = [
        data_root.join("data/caldb/czti/data/as1/czti/bcf/AS1cztmask_pattern20150707v01.fits"),
        data_root.join("caldb/czti/data/as1/czti/bcf/AS1cztmask_pattern20150707v01.fits"),
        data_root.join("AS1cztmask_pattern20150707v01.fits"),
    ];
    candidates.into_iter().find(|p| p.is_file())
}

fn main() -> Result<()> {
    tracing_subscriber::fmt()
        .with_env_filter(
            EnvFilter::try_from_default_env().unwrap_or_else(|_| EnvFilter::new("info")),
        )
        .init();

    let cli = Cli::parse();
    match cli.command {
        Commands::SelfTest { data_root } => {
            let mask_path = locate_coded_mask(&data_root);
            let ver = run_synthetic_self_test(mask_path.as_deref())?;
            println!("{}", serde_json::to_string_pretty(&ver)?);
            anyhow::ensure!(ver.all_checks_passed, "Daksha-Sentinel self-test failed!");
        }
        Commands::FullRun { data_root, output } => {
            let report = run_full_sentinel_catalog(&data_root)?;

            println!("\n==================== DAKSHA-SENTINEL SUMMARY ====================");
            println!(
                "Monitored Archival Telemetry: {:.1} ks elapsed ({:.1} ks live 4-quad CsI Veto) across {} observations",
                report.total_elapsed_monitored_s / 1e3,
                report.total_veto_live_monitored_s / 1e3,
                report.observations.len()
            );
            for obs in &report.observations {
                println!(
                    "  * {:12} ({}) | live={:7.1}s | veto_med={:6.0} cps | triggers={}",
                    obs.obs_label, obs.obsid, obs.veto_live_s, obs.veto_median_cps, obs.n_triggers
                );
            }

            println!("\n--- Blindly Triggered Gamma-Ray Bursts ---");
            for g in &report.grb_catalog {
                println!(
                    "  * {} ({}) | peak={:.1}σ (win={}s) | T90={:.2}±{:.2}s | T50={:.2}s | net_CZT={:.0} ({:.1}σ) | net_Compton={:.0} ({:.1}σ) | ExcisedByStdGTI={}",
                    g.trigger.trigger_utc,
                    g.trigger.obs_label,
                    g.trigger.peak_sigma_total,
                    g.trigger.best_timescale_s,
                    g.t90_s,
                    g.t90_err_s,
                    g.t50_s,
                    g.total_net_czt_counts_20_380,
                    g.czt_burst_sigma,
                    g.total_net_compton_pairs,
                    g.compton_burst_sigma,
                    g.trigger.excised_by_standard_gti
                );
                println!(
                    "    Pulse1 HR={:.2}, Pulse2 HR={:.2}, Hard->Soft lag={:.1}s, Quad fracs=[{:.2}, {:.2}, {:.2}, {:.2}]",
                    g.pulse1_hardness_60_380_over_20_60,
                    g.pulse2_hardness_60_380_over_20_60,
                    g.hard_to_soft_lag_s,
                    g.quad_flux_fractions[0],
                    g.quad_flux_fractions[1],
                    g.quad_flux_fractions[2],
                    g.quad_flux_fractions[3]
                );
            }

            println!("\n--- 100-380 keV Hard X-Ray Compton Polarimetry ---");
            let mut pols: Vec<&daksha_core::polarimetry::PolarimetryResult> = Vec::new();
            if let Some(p) = &report.grb180120a_polarimetry {
                pols.push(p);
            }
            if let Some(p) = &report.grb180120a_pulse1_polarimetry {
                pols.push(p);
            }
            if let Some(p) = &report.grb180120a_pulse2_polarimetry {
                pols.push(p);
            }
            pols.push(&report.crab_polarimetry);
            pols.push(&report.null_control_polarimetry);
            for p in pols {
                println!(
                    "  * {:48} | net={:7.1} ({:5.1}σ) | PF={:5.1}±{:4.1}% | PA_det={:5.1}±{:4.1}° | MDP99={:5.1}% | BF={:6.2}",
                    p.target_name,
                    p.net_src_pairs,
                    p.net_pair_snr,
                    p.pol_fraction_pct,
                    p.pol_fraction_err_pct,
                    p.pol_angle_det_deg,
                    p.pol_angle_err_deg,
                    p.mdp_99_pct,
                    p.bayes_factor
                );
            }

            println!("\n--- Pure-Rust 2D Coded-Aperture Sky Imaging (BalCC + CLEAN) ---");
            for im in &report.coded_mask_images {
                println!(
                    "  * {:24} ({:3.0}-{:3.0} keV) | ph={:8} | BalCC={:5.1}σ | CLEAN={:5.1}σ | SidelobeSupp={:.2}x | Off=({:+.1}',{:+.1}') r={:.1}' | FWHM={:.1}'",
                    im.target_name,
                    im.energy_band_kev.0,
                    im.energy_band_kev.1,
                    im.total_imaged_photons,
                    im.coadd_balcc_snr,
                    im.clean_deconv_snr,
                    im.sidelobe_suppression_factor,
                    im.peak_offset_x_arcmin,
                    im.peak_offset_y_arcmin,
                    im.peak_radial_offset_arcmin,
                    im.psf_fwhm_arcmin
                );
            }

            println!("\n--- Daksha vs. AstroSat CZTI Real-Background Short-GRB Trade ---");
            println!(
                "  * 0.2s Short GRB F90: CZTI={:.2e} vs Daksha MEP={:.2e} erg/cm^2 (Single-Sat Horizon={:.2}x, Vol={:.1}x, Twin-Sat Sky={:.1}x)",
                report.daksha_trade.czti_short_0p2s_f90_erg_cm2,
                report.daksha_trade.daksha_short_0p2s_f90_erg_cm2,
                report.daksha_trade.bns_horizon_gain_factor,
                report.daksha_trade.single_sat_volume_gain_0p2s,
                report.daksha_trade.dual_sat_sky_coverage_gain
            );
            println!(
                "  * End-to-End Runtime: {:.1} ms ({:.2} s) | Self-Test Passed: {}",
                report.benchmarks.total_wall_ms,
                report.benchmarks.total_wall_ms / 1e3,
                report.synthetic_verification.all_checks_passed
            );

            if let Some(out_p) = output {
                if let Some(parent) = out_p.parent() {
                    if !parent.as_os_str().is_empty() {
                        fs::create_dir_all(parent)?;
                    }
                }
                fs::write(&out_p, serde_json::to_string_pretty(&report)?)?;
                println!("Saved full scientific JSON report to {}", out_p.display());
            }
        }
    }
    Ok(())
}
