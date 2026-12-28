//! Export genuine compiled Rust `EnkfSystem` OSSE and `verify_swe_adjoint_dot_product`
//! verification metrics for Chapter 9 (`ch09-assimilation`) documentation.
//!
//! Usage:
//!   cargo run --release --manifest-path src/wasm-engine/Cargo.toml --example export_ch09_assimilation

use std::fs::{self, File};
use std::io::Write;
use std::path::Path;

use shel_wasm_engine::assimilation::adjoint::verify_swe_adjoint_dot_product;
use shel_wasm_engine::assimilation::enkf::{gaspari_cohn, EnkfConfig, EnkfSystem, ObsSite, ObsVariable};
use shel_wasm_engine::config::ScenarioConfig;
use shel_wasm_engine::ShelEngine;

fn osse_scenario() -> ScenarioConfig {
    let json = r#"{
      "schemaVersion": "shel-scenario/v1",
      "id": "osse-ch09",
      "name": "OSSE Geostrophic Bump",
      "grid": { "nx": 32, "ny": 32, "dx": 2000.0, "dy": 2000.0 },
      "time": { "dt": 4.0, "numSteps": 200, "integrator": "rk2_heun" },
      "physics": {
        "gravity": 9.81,
        "rho0": 1025.0,
        "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4 },
        "viscosity": { "enabled": true, "nu": 40.0 },
        "advection": { "enabled": true },
        "bottomFriction": { "scheme": "none" },
        "wind": { "enabled": false }
      },
      "boundaryConditions": {
        "sides": {
          "north": { "kind": "closed_freeslip" },
          "south": { "kind": "closed_freeslip" },
          "east": { "kind": "closed_freeslip" },
          "west": { "kind": "closed_freeslip" }
        }
      },
      "wettingDrying": { "enabled": false },
      "bathymetry": { "preset": "flat", "params": { "depth0": 100.0 } },
      "initialElevation": { "preset": "gaussian", "params": { "amp": 0.5, "sigma": 10000.0 } },
      "initialVelocity": { "preset": "zero" },
      "tracer": { "enabled": true, "diffusivityK": 200.0, "initPreset": "gaussian" }
    }"#;
    serde_json::from_str(json).expect("valid OSSE config")
}

fn main() {
    let out_dir = Path::new("docs/scientific/v6.3.0/scripts/data");
    fs::create_dir_all(out_dir).expect("create data dir");

    let sc = osse_scenario();
    let cfg = EnkfConfig {
        ensemble_size: 16,
        obs_sigma: 0.015,
        loc_radius_cells: 9.0,
        inflation: 1.05,
        initial_bias_eta: -0.08,
        initial_spread_eta: 0.14,
        initial_shift_x_cells: 4,
        initial_shift_y_cells: -3,
        satellite_swath: true,
        seed: 42,
    };
    let mut sys = EnkfSystem::new(&sc, cfg);
    sys.obs_sites.clear();
    for &iy in &[8, 16, 24] {
        for &ix in &[8, 16, 24] {
            sys.obs_sites.push(ObsSite {
                ix,
                iy,
                var: ObsVariable::Eta,
            });
        }
    }

    let mut times_s = Vec::new();
    let mut rmse_free_eta = Vec::new();
    let mut rmse_enkf_eta = Vec::new();
    let mut rmse_free_u = Vec::new();
    let mut rmse_enkf_u = Vec::new();
    let mut is_analysis = Vec::new();

    let t0 = sys.telemetry();
    times_s.push(t0.time);
    rmse_free_eta.push(t0.rmse_free_eta);
    rmse_enkf_eta.push(t0.rmse_enkf_eta);
    rmse_free_u.push(t0.rmse_free_u);
    rmse_enkf_u.push(t0.rmse_enkf_u);
    is_analysis.push(false);

    for _cycle in 0..12 {
        assert!(sys.step_n(12));
        let tf = sys.telemetry();
        times_s.push(tf.time);
        rmse_free_eta.push(tf.rmse_free_eta);
        rmse_enkf_eta.push(tf.rmse_enkf_eta);
        rmse_free_u.push(tf.rmse_free_u);
        rmse_enkf_u.push(tf.rmse_enkf_u);
        is_analysis.push(false);

        sys.assimilate_now();
        let ta = sys.telemetry();
        times_s.push(ta.time);
        rmse_free_eta.push(ta.rmse_free_eta);
        rmse_enkf_eta.push(ta.rmse_enkf_eta);
        rmse_free_u.push(ta.rmse_free_u);
        rmse_enkf_u.push(ta.rmse_enkf_u);
        is_analysis.push(true);
    }

    let t_end = sys.telemetry();
    println!(
        "  EnKF OSSE (12 cycles, N=16, 9 eta buoys): RMSE_eta {:.4} -> {:.4} m ({:.1}% drop), RMSE_u {:.4} -> {:.4} m/s",
        t_end.rmse_free_eta, t_end.rmse_enkf_eta, t_end.error_reduction_pct, t_end.rmse_free_u, t_end.rmse_enkf_u
    );

    // Gaspari-Cohn curve
    let gc_r: Vec<f64> = (0..=100).map(|k| 2.4 * (k as f64) / 100.0).collect();
    let gc_val: Vec<f64> = gc_r.iter().map(|&r| gaspari_cohn(r, 1.0)).collect();

    // Exact discrete SWE adjoint dot-product verification across horizon lengths
    let eng = ShelEngine::from_config(sc);
    let grid = eng.grid_ref();
    let d = eng.d_slice();
    let adj_steps = vec![1usize, 5, 10, 15, 25, 40];
    let mut adj_errs = Vec::new();
    for &n in &adj_steps {
        let err = verify_swe_adjoint_dot_product(d, grid, 9.81, 1e-5, 4.0, n);
        println!("  SWE Adjoint Dot-Product (N={n:2} steps): rel_err = {err:.3e}");
        adj_errs.push(err);
    }

    let payload = serde_json::json!({
        "times_s": times_s,
        "rmse_free_eta": rmse_free_eta,
        "rmse_enkf_eta": rmse_enkf_eta,
        "rmse_free_u": rmse_free_u,
        "rmse_enkf_u": rmse_enkf_u,
        "is_analysis": is_analysis,
        "final_reduction_pct": t_end.error_reduction_pct,
        "gc_r": gc_r,
        "gc_val": gc_val,
        "adj_steps": adj_steps,
        "adj_errs": adj_errs,
    });
    let out_path = out_dir.join("ch09_assimilation.json");
    let mut f = File::create(&out_path).expect("create json");
    f.write_all(serde_json::to_string(&payload).unwrap().as_bytes())
        .expect("write json");
    println!("Wrote {}", out_path.display());
}
