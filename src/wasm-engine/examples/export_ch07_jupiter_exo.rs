//! Export genuine compiled Rust `PlanetaryState` outputs for Jupiter Banded Jets
//! + Great Red Spot (`jupiter_jets`) and Tidally Locked Exoplanet (`tidally_locked`)
//! for Chapter 7 (`2d_planetary/benchmarks.md`).
//!
//! Usage:
//!   cargo run --release --manifest-path src/wasm-engine/Cargo.toml --example export_ch07_jupiter_exo

use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::thread;

use shel_wasm_engine::config::PlanetaryConfig;
use shel_wasm_engine::planetary::PlanetaryState;

fn export_equirect(state: &PlanetaryState, core_field_id: u32, nx: usize, ny: usize) -> Vec<f32> {
    let mut buf = vec![0.0_f32; nx * ny];
    state.project_equirectangular_f32(core_field_id, nx, ny, &mut buf);
    buf
}

fn run_jupiter_grs() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 36,
        preset: "jupiter_jets".to_string(),
        radius_m: 6.9911e7,
        omega_rad_s: 1.7585e-4,
        gravity_ms2: 24.79,
        mean_depth_m: 8000.0,
        hyperdiff_coeff: 0.035,
        ..PlanetaryConfig::default()
    };
    let dt = 600.0;
    let steps = 600usize; // 100 hours (~10 Jovian days)
    let mut st = PlanetaryState::new(&cfg, dt).expect("jupiter init");
    st.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let tracer = export_equirect(&st, 12, nx, ny);
    let h = export_equirect(&st, 1, nx, ny);
    let u = export_equirect(&st, 3, nx, ny);
    let v = export_equirect(&st, 4, nx, ny);
    let t = &st.telemetry;
    println!(
        "  Jupiter GRS (C36, 100h): mass_drift={:.2e}, max_spd={:.1} m/s",
        t.rel_mass_drift, t.max_speed
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": 36,
        "hours": 100.0,
        "rel_mass_drift": t.rel_mass_drift,
        "max_speed": t.max_speed,
        "tracer": tracer,
        "h": h,
        "u": u,
        "v": v,
    })
}

fn run_tidally_locked() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 32,
        preset: "tidally_locked".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 3.2e-5,
        gravity_ms2: 10.0,
        mean_depth_m: 4000.0,
        rayleigh_drag_s1: 1.0 / (4.0 * 86400.0),
        rad_relax_tau_s: 0.5 * 86400.0,
        day_night_delta_h_m: 2400.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let dt = 240.0;
    let steps = (5 * 86400 / 240) as usize; // 5 days = 1800 steps
    let mut st = PlanetaryState::new(&cfg, dt).expect("exo init");
    st.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let h = export_equirect(&st, 1, nx, ny);
    let u = export_equirect(&st, 3, nx, ny);
    let v = export_equirect(&st, 4, nx, ny);
    let t = &st.telemetry;
    println!(
        "  Tidally Locked Exoplanet (C32, 5d): mass_drift={:.2e}, max_spd={:.1} m/s",
        t.rel_mass_drift, t.max_speed
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": 32,
        "days": 5.0,
        "rel_mass_drift": t.rel_mass_drift,
        "max_speed": t.max_speed,
        "h": h,
        "u": u,
        "v": v,
    })
}

fn main() {
    let out_dir = Path::new("docs/scientific/v6.3.0/scripts/data");
    fs::create_dir_all(out_dir).expect("create data dir");

    println!("Running Jupiter GRS & Tidally Locked Exoplanet in parallel...");
    let (jup, exo) = thread::scope(|s| {
        let h1 = s.spawn(run_jupiter_grs);
        let h2 = s.spawn(run_tidally_locked);
        (h1.join().unwrap(), h2.join().unwrap())
    });

    let payload = serde_json::json!({
        "jupiter_jets": jup,
        "tidally_locked": exo,
    });
    let out_path = out_dir.join("ch07_jupiter_exo.json");
    let mut f = File::create(&out_path).expect("create json");
    f.write_all(serde_json::to_string(&payload).unwrap().as_bytes())
        .expect("write json");
    println!("Wrote {}", out_path.display());
}
