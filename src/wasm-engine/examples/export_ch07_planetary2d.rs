//! Export genuine compiled Rust `PlanetaryState` (Equiangular Gnomonic
//! Cubed-Sphere) outputs for Chapter 7 (`2d_planetary`) documentation:
//!   1. Williamson #6 (1992) Rossby-Haurwitz m=4 wave (C32, Day 7)
//!   2. Galewsky, Scott & Polvani (2004) barotropic jet roll-up (C36, Day 6)
//!   3. Earth Global M2 Lunar Tides with continents (C32, Day 5)
//!
//! Usage:
//!   cargo run --release --manifest-path src/wasm-engine/Cargo.toml --example export_ch07_planetary2d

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

fn run_williamson6() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 32,
        preset: "williamson_6".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 8000.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let dt = 150.0;
    let steps = (7 * 86400 / 150) as usize; // 7 days = 4032 steps
    let mut st = PlanetaryState::new(&cfg, dt).expect("w6 init");
    st.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let h = export_equirect(&st, 1, nx, ny);
    let vort = export_equirect(&st, 6, nx, ny);
    let u = export_equirect(&st, 3, nx, ny);
    let v = export_equirect(&st, 4, nx, ny);
    let t = &st.telemetry;
    println!(
        "  W6 (C32, Day 7): mass_drift={:.2e}, energy_drift={:.2e}, max_spd={:.1} m/s",
        t.rel_mass_drift, t.rel_energy_drift, t.max_speed
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": 32,
        "days": 7.0,
        "rel_mass_drift": t.rel_mass_drift,
        "rel_energy_drift": t.rel_energy_drift,
        "max_speed": t.max_speed,
        "h": h,
        "vort": vort,
        "u": u,
        "v": v,
    })
}

fn run_galewsky() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 36,
        preset: "galewsky_jet".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 10_000.0,
        hyperdiff_coeff: 0.025,
        ..PlanetaryConfig::default()
    };
    let dt = 120.0;
    let steps = (6 * 86400 / 120) as usize; // 6 days = 4320 steps
    let mut st = PlanetaryState::new(&cfg, dt).expect("galewsky init");
    st.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let vort = export_equirect(&st, 6, nx, ny);
    let h = export_equirect(&st, 1, nx, ny);
    let u = export_equirect(&st, 3, nx, ny);
    let t = &st.telemetry;
    println!(
        "  Galewsky (C36, Day 6): mass_drift={:.2e}, energy_drift={:.2e}, max_spd={:.1} m/s",
        t.rel_mass_drift, t.rel_energy_drift, t.max_speed
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": 36,
        "days": 6.0,
        "rel_mass_drift": t.rel_mass_drift,
        "rel_energy_drift": t.rel_energy_drift,
        "max_speed": t.max_speed,
        "vort": vort,
        "h": h,
        "u": u,
    })
}

fn run_earth_m2() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 32,
        preset: "earth_m2_tides".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 4000.0,
        rayleigh_drag_s1: 1.5e-5,
        quadratic_drag_cd: 0.0025,
        hyperdiff_coeff: 0.03,
        use_earth_continents: true,
        enable_m2_tides: true,
        ..PlanetaryConfig::default()
    };
    let dt = 150.0;
    let steps = (5 * 86400 / 150) as usize; // 5 days = 2880 steps
    let mut st = PlanetaryState::new(&cfg, dt).expect("earth m2 init");
    st.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let eta = export_equirect(&st, 0, nx, ny);
    let mask = export_equirect(&st, 13, nx, ny);
    let t = &st.telemetry;
    println!(
        "  Earth M2 (C32, Day 5): mass_drift={:.2e}, eta=[{:.2}, {:.2}] m, ocean={:.1}%",
        t.rel_mass_drift, t.min_eta, t.max_eta, t.ocean_fraction * 100.0
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": 32,
        "days": 5.0,
        "rel_mass_drift": t.rel_mass_drift,
        "min_eta": t.min_eta,
        "max_eta": t.max_eta,
        "ocean_fraction": t.ocean_fraction,
        "eta": eta,
        "mask": mask,
    })
}

fn main() {
    let out_dir = Path::new("docs/scientific/v6.3.0/scripts/data");
    fs::create_dir_all(out_dir).expect("create data dir");

    println!("Running Chapter 7 Planetary 2D Cubed-Sphere benchmarks in parallel...");
    let (w6, gal, m2) = thread::scope(|s| {
        let h1 = s.spawn(run_williamson6);
        let h2 = s.spawn(run_galewsky);
        let h3 = s.spawn(run_earth_m2);
        (h1.join().unwrap(), h2.join().unwrap(), h3.join().unwrap())
    });

    let payload = serde_json::json!({
        "williamson_6": w6,
        "galewsky_jet": gal,
        "earth_m2_tides": m2,
    });
    let out_path = out_dir.join("ch07_planetary2d.json");
    let mut f = File::create(&out_path).expect("create json");
    f.write_all(serde_json::to_string(&payload).unwrap().as_bytes())
        .expect("write json");
    println!("Wrote {}", out_path.display());
}
