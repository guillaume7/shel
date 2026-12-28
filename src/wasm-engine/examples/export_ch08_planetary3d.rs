//! Export genuine compiled Rust `Planetary3DState` (3D Cubed-Sphere GCM & OGCM)
//! outputs for Chapter 8 (`3d_planetary`) documentation:
//!   1. Held & Suarez (1994) 3D Atmospheric sigma-coordinate GCM (C20x8, 20 days)
//!   2. Earth 3D Global Baroclinic Ocean OGCM with ETOPO1 & Semi-Implicit
//!      Barotropic Helmholtz PCG (C24x6, 40 days @ dt = 1200 s)
//!
//! Usage:
//!   cargo run --release --manifest-path src/wasm-engine/Cargo.toml --example export_ch08_planetary3d

use std::fs::{self, File};
use std::io::Write;
use std::path::Path;
use std::thread;

use shel_wasm_engine::config::PlanetaryConfig;
use shel_wasm_engine::planetary::baroclinic3d::Planetary3DState;

fn export_layer(st: &Planetary3DState, core_id: u32, k: usize, nx: usize, ny: usize) -> Vec<f32> {
    let mut buf = vec![0.0_f32; nx * ny];
    st.project_equirectangular_f32(core_id, k, nx, ny, &mut buf);
    buf
}

fn run_held_suarez() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 20,
        nz: 8,
        baroclinic_mode: "atmosphere_sigma".to_string(),
        preset: "held_suarez_3d".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        hyperdiff_coeff: 0.04,
        delta_temp_y_k: 60.0,
        delta_theta_z_k: 10.0,
        ..PlanetaryConfig::default()
    };
    let dt = 240.0;
    let steps = (20 * 86400 / 240) as usize; // 20 days = 7200 steps
    let mut gcm = Planetary3DState::new(&cfg, dt).expect("HS init");
    gcm.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let k_mid = 4usize; // mid-troposphere
    let t_mid = export_layer(&gcm, 12, k_mid, nx, ny);
    let u_mid = export_layer(&gcm, 3, k_mid, nx, ny);
    let v_mid = export_layer(&gcm, 4, k_mid, nx, ny);
    let t = &gcm.telemetry;
    println!(
        "  Held-Suarez 3D (C20x8, 20d): mass_drift={:.2e}, max_spd={:.1} m/s, T=[{:.1},{:.1}] K, max_psi={:.1}e9 kg/s",
        t.rel_mass_drift, t.max_speed, t.min_temp, t.max_temp, t.max_overturning_psi
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": t.nc,
        "nz": t.nz,
        "days": 20.0,
        "k_mid": k_mid,
        "sigma_mid": t.level_coords[k_mid],
        "rel_mass_drift": t.rel_mass_drift,
        "max_speed": t.max_speed,
        "max_overturning_psi": t.max_overturning_psi,
        "lat_deg": t.lat_deg,
        "level_coords": t.level_coords,
        "zonal_mean_u_2d": t.zonal_mean_u_2d,
        "zonal_mean_t_2d": t.zonal_mean_t_2d,
        "zonal_mean_psi_2d": t.zonal_mean_psi_2d,
        "t_mid": t_mid,
        "u_mid": u_mid,
        "v_mid": v_mid,
    })
}

fn run_earth_ogcm() -> serde_json::Value {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 24,
        nz: 6,
        baroclinic_mode: "ocean_boussinesq".to_string(),
        preset: "earth_3d_ocean".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 4000.0,
        delta_temp_y_k: 28.0,
        wind_stress_pa: 0.14,
        hyperdiff_coeff: 0.04,
        use_earth_continents: true,
        semi_implicit_barotropic: true,
        ..PlanetaryConfig::default()
    };
    let dt = 1200.0;
    let steps = (40 * 86400 / 1200) as usize; // 40 days = 2880 steps
    let mut ogcm = Planetary3DState::new(&cfg, dt).expect("OGCM init");
    ogcm.step_n(steps, dt);

    let nx = 240usize;
    let ny = 120usize;
    let sst = export_layer(&ogcm, 12, 0, nx, ny);
    let u0 = export_layer(&ogcm, 3, 0, nx, ny);
    let v0 = export_layer(&ogcm, 4, 0, nx, ny);
    let mask = export_layer(&ogcm, 13, 0, nx, ny);
    let t = &ogcm.telemetry;
    println!(
        "  Earth 3D OGCM (C24x6, 40d @ dt=1200s): mass_drift={:.2e}, max_spd={:.3} m/s, T=[{:.1},{:.1}] C, max_MOC={:.1} Sv, CFL={:.2}",
        t.rel_mass_drift, t.max_speed, t.min_temp, t.max_temp, t.max_overturning_psi, t.cfl
    );
    serde_json::json!({
        "nx": nx,
        "ny": ny,
        "nc": t.nc,
        "nz": t.nz,
        "days": 40.0,
        "dt": dt,
        "rel_mass_drift": t.rel_mass_drift,
        "max_speed": t.max_speed,
        "max_overturning_psi": t.max_overturning_psi,
        "cfl": t.cfl,
        "ocean_fraction": t.ocean_fraction,
        "lat_deg": t.lat_deg,
        "level_coords": t.level_coords,
        "zonal_mean_t_2d": t.zonal_mean_t_2d,
        "zonal_mean_psi_2d": t.zonal_mean_psi_2d,
        "sst": sst,
        "u0": u0,
        "v0": v0,
        "mask": mask,
    })
}

fn main() {
    let out_dir = Path::new("docs/scientific/v6.3.0/scripts/data");
    fs::create_dir_all(out_dir).expect("create data dir");

    println!("Running Chapter 8 Planetary 3D GCM & Global OGCM benchmarks in parallel...");
    let (hs, ogcm) = thread::scope(|s| {
        let h1 = s.spawn(run_held_suarez);
        let h2 = s.spawn(run_earth_ogcm);
        (h1.join().unwrap(), h2.join().unwrap())
    });

    let payload = serde_json::json!({
        "held_suarez_3d": hs,
        "earth_3d_ocean": ogcm,
    });
    let out_path = out_dir.join("ch08_planetary3d.json");
    let mut f = File::create(&out_path).expect("create json");
    f.write_all(serde_json::to_string(&payload).unwrap().as_bytes())
        .expect("write json");
    println!("Wrote {}", out_path.display());
}
