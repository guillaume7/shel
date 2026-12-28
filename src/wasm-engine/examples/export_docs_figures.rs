//! Export genuine SHEL Rust engine simulation data for Official Scientific Documentation (v6.3.0).
//!
//! Runs actual `ShelEngine` experiments in compiled Rust (`f64`):
//!   1. `ekman_3d_spiral.json`     — Mode 1 (`1d_column`, 3×3×80 rotating column at 50°N)
//!   2. `ows_papa_1961.json`       — Mode 1 (`1d_column`, 3×3×150, exact GOTM 1961–1962 forcing)
//!   3. `dambreak_fv_hll.json`     — Mode 2 (`2d_barotropic`, `fv_hll` Audusse + HLL partial dam break)
//!   4. `stommel_munk_gyre.json`   — Mode 2 (`2d_barotropic`, β-plane Stommel vs. Munk gyre)

use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;

use shel_wasm_engine::config::{
    Baroclinic3DConfig, FiniteVolumeConfig, ScenarioConfig, Stage2Config, VerticalGridConfig,
    VerticalMixingConfig, WindPatternConfig,
};
use shel_wasm_engine::ShelEngine;

fn base_cfg(nx: usize, ny: usize, dx: f64, dy: f64, dt: f64, depth0: f64, integrator: &str) -> ScenarioConfig {
    let closed = serde_json::json!({
        "kind": "closed_freeslip",
        "tangentialRadiation": false,
        "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }
    });
    let val = serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "docs-export",
        "name": "Docs Export",
        "description": "",
        "grid": { "nx": nx, "ny": ny, "dx": dx, "dy": dy, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": dt, "numSteps": 100, "asselinNu": 0.1, "integrator": integrator },
        "physics": {
            "gravity": 9.81,
            "rho0": 1026.0,
            "coriolis": { "enabled": false, "mode": "f_plane", "f0": 0.0, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": { "north": closed, "south": closed, "east": closed, "west": closed }
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-4, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": depth0 } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} }
    });
    serde_json::from_value(val).expect("deserialize base ScenarioConfig")
}

fn write_json(path: &Path, val: &serde_json::Value) {
    let f = File::create(path).expect("create json");
    let mut w = BufWriter::new(f);
    serde_json::to_writer(&mut w, val).expect("write json");
    w.flush().expect("flush");
}

/// Exact inverse of `constant_cd` (C_d = 1.3e-3): convert wind stress (tau_x, tau_y) [Pa] -> (u_wind, v_wind) [m/s].
fn stress_to_wind_uv(tau_x: f64, tau_y: f64, rho_air: f64) -> (f64, f64) {
    let tau = tau_x.hypot(tau_y);
    if tau < 1e-12 {
        return (0.0, 0.0);
    }
    let u = (tau / (rho_air * 1.3e-3)).sqrt();
    (u * tau_x / tau, u * tau_y / tau)
}

/// 1. Mode 1 — 3D Ekman Spiral on a 3×3×80 rotating column at 50°N (exact ShelEngine Hydro3D).
fn run_ekman_3d(out_dir: &Path) {
    let f0 = 1.117e-4_f64;
    let h_depth = 100.0_f64;
    let nz = 80usize;
    let nu_v = 0.025_f64;
    let dt = 300.0_f64;
    let rho0 = 1026.0_f64;
    let tau_y_target = 0.20_f64; // Pure northward wind stress [Pa]
    let (uw, vw) = stress_to_wind_uv(0.0, tau_y_target, 1.225);

    let mut cfg = base_cfg(3, 3, 2000.0, 2000.0, dt, h_depth, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = f0;
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.scheme = "constant_cd".to_string();
    cfg.physics.wind.u_wind = uw;
    cfg.physics.wind.v_wind = vw;
    cfg.physics.bottom_friction.scheme = "none".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: h_depth,
        layers: Vec::new(),
        nz,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: nu_v,
        nu_v_max: nu_v,
        kv_bg: 1.0e-5,
        implicit_thomas_vertical: true,
    };
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(2800)); // 9.7 days -> steady Ekman spiral
    let prof = eng.hydro3d_column_profile(1, 1).expect("center column profile");
    let (ktau_x, ktau_y) = shel_wasm_engine::momentum::compute_wind_stress(
        uw, vw, rho0, 1.225, "constant_cd",
    );

    let json = serde_json::json!({
        "f0": f0,
        "nu_v": nu_v,
        "rho0": rho0,
        "h_depth": h_depth,
        "nz": nz,
        "tau_x": ktau_x * rho0,
        "tau_y": ktau_y * rho0,
        "z_mid_m": prof.z_mid_m,
        "u_ms": prof.u_ms,
        "v_ms": prof.v_ms,
    });
    write_json(&out_dir.join("ekman_3d_spiral.json"), &json);
    println!(
        "[Rust ShelEngine] Exported ekman_3d_spiral.json (tau_y = {:.4} Pa, u_surf = ({:.4}, {:.4}) m/s)",
        ktau_y * rho0, prof.u_ms[nz - 1], prof.v_ms[nz - 1]
    );
}

fn ymd_hms_to_days_since_1961_03_25(date_str: &str, time_str: &str) -> Option<f64> {
    let dp: Vec<i32> = date_str.split('/').filter_map(|s| s.parse().ok()).collect();
    let tp: Vec<i32> = time_str.split(':').filter_map(|s| s.parse().ok()).collect();
    if dp.len() != 3 || tp.len() != 3 {
        return None;
    }
    fn days_from_civil(y: i32, m: i32, d: i32) -> i64 {
        let y = y as i64 - if m <= 2 { 1 } else { 0 };
        let era = if y >= 0 { y } else { y - 399 } / 400;
        let yoe = (y - era * 400) as u64;
        let doy = (153 * (m as u64 + if m > 2 { 0 } else { 12 } - 3) + 2) / 5 + d as u64 - 1;
        let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
        era * 146097 + doe as i64
    }
    let d0 = days_from_civil(1961, 3, 25);
    let d1 = days_from_civil(dp[0], dp[1], dp[2]);
    let frac = (tp[0] as f64 * 3600.0 + tp[1] as f64 * 60.0 + tp[2] as f64) / 86400.0;
    Some((d1 - d0) as f64 + frac)
}

fn load_gotm_series(path: &Path, ncols: usize) -> Vec<(f64, Vec<f64>)> {
    let f = File::open(path).expect("open gotm forcing");
    let mut out = Vec::new();
    for line in BufReader::new(f).lines().map_while(Result::ok) {
        let parts: Vec<&str> = line.split_whitespace().collect();
        if parts.len() < 2 + ncols {
            continue;
        }
        if let Some(day) = ymd_hms_to_days_since_1961_03_25(parts[0], parts[1]) {
            if (-2.0..=368.0).contains(&day) {
                let vals: Vec<f64> = (0..ncols)
                    .filter_map(|k| parts[2 + k].parse::<f64>().ok())
                    .collect();
                if vals.len() == ncols {
                    out.push((day, vals));
                }
            }
        }
    }
    out
}

fn interp_series(series: &[(f64, Vec<f64>)], day: f64, col: usize) -> f64 {
    if series.is_empty() {
        return 0.0;
    }
    if day <= series[0].0 {
        return series[0].1[col];
    }
    let last = series.len() - 1;
    if day >= series[last].0 {
        return series[last].1[col];
    }
    let idx = series.partition_point(|&(t, _)| t < day).max(1);
    let (t0, ref v0) = series[idx - 1];
    let (t1, ref v1) = series[idx];
    let w = ((day - t0) / (t1 - t0).max(1e-12)).clamp(0.0, 1.0);
    v0[col] * (1.0 - w) + v1[col] * w
}

fn load_first_gotm_profile(path: &Path, z_mid: &[f64]) -> Vec<f64> {
    let f = File::open(path).expect("open gotm profile");
    let mut lines = BufReader::new(f).lines().map_while(Result::ok);
    let mut best_dist = f64::INFINITY;
    let mut best_prof = vec![5.0; z_mid.len()];
    while let Some(header) = lines.next() {
        let hp: Vec<&str> = header.split_whitespace().collect();
        if hp.len() < 4 {
            continue;
        }
        let npts: usize = hp[2].parse().unwrap_or(0);
        let day_opt = ymd_hms_to_days_since_1961_03_25(hp[0], hp[1]);
        let mut pts = Vec::with_capacity(npts);
        for _ in 0..npts {
            if let Some(row) = lines.next() {
                let rp: Vec<&str> = row.split_whitespace().collect();
                if rp.len() >= 2 {
                    if let (Ok(z), Ok(val)) = (rp[0].parse::<f64>(), rp[1].parse::<f64>()) {
                        pts.push((z, val));
                    }
                }
            }
        }
        if let Some(day) = day_opt {
            if day.abs() < best_dist && pts.len() >= 5 {
                best_dist = day.abs();
                pts.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
                best_prof = z_mid
                    .iter()
                    .map(|&z| {
                        if z <= pts[0].0 {
                            pts[0].1
                        } else if z >= pts[pts.len() - 1].0 {
                            pts[pts.len() - 1].1
                        } else {
                            let idx = pts.partition_point(|&(zp, _)| zp < z).max(1);
                            let (z0, v0) = pts[idx - 1];
                            let (z1, v1) = pts[idx];
                            let w = (z - z0) / (z1 - z0).max(1e-12);
                            v0 * (1.0 - w) + v1 * w
                        }
                    })
                    .collect();
            }
        }
    }
    best_prof
}

/// 2. Mode 1 — OWS Papa 1961–1962 365-day run using exact ShelEngine Hydro3D + GOTM forcings.
fn run_ows_papa_1961(gotm_dir: &Path, out_dir: &Path) {
    let h_depth = 150.0_f64;
    let nz = 150usize; // dz = 1.0 m
    let dt = 1800.0_f64;
    let f0 = 1.117e-4_f64;

    let hf = load_gotm_series(&gotm_dir.join("heatflux.dat"), 1);
    let swr = load_gotm_series(&gotm_dir.join("swr.dat"), 1);
    let mom = load_gotm_series(&gotm_dir.join("momentumflux.dat"), 2);

    let mut cfg = base_cfg(3, 3, 2000.0, 2000.0, dt, h_depth, "semi_implicit_adi");
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = f0;
    cfg.physics.wind.enabled = true;
    cfg.physics.wind.scheme = "constant_cd".to_string();
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 0.002;

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: h_depth,
        layers: Vec::new(),
        nz,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "gotm_keps".to_string(),
        nu_v0: 1.0e-5,
        nu_v_max: 8.0e-2,
        kv_bg: 1.0e-6,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "unesco_1983".to_string(),
        initial_3d_preset: "ows_papa".to_string(),
        coare_heat_flux: true,
        surface_heat_flux_w_m2: 0.0,
        solar_irradiance_w_m2: 0.0,
        advection_enabled: false,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);

    let mut eng = ShelEngine::from_config(cfg);
    let z_mid = eng.hydro3d_column_profile(1, 1).unwrap().z_mid_m;
    let t_init = load_first_gotm_profile(&gotm_dir.join("tprof.dat"), &z_mid);
    let s_init = load_first_gotm_profile(&gotm_dir.join("sprof.dat"), &z_mid);
    if let Some(h3d) = eng.hydro3d_state_mut() {
        h3d.set_uniform_ts_profile(&t_init, &s_init, 1026.0, "unesco_1983");
    }

    let n_days = 365usize;
    let steps_per_day = (86400.0 / dt) as usize;
    let mut t_daily: Vec<Vec<f64>> = Vec::with_capacity(n_days);

    for d in 0..n_days {
        let prof = eng.hydro3d_column_profile(1, 1).unwrap();
        t_daily.push(prof.temp_c);
        for s in 0..steps_per_day {
            let day = d as f64 + (s as f64) / (steps_per_day as f64);
            let q_ns = interp_series(&hf, day, 0);
            let i0 = interp_series(&swr, day, 0).max(0.0);
            let tx = interp_series(&mom, day, 0);
            let ty = interp_series(&mom, day, 1);
            let (uw, vw) = stress_to_wind_uv(tx, ty, 1.225);
            {
                let c = eng.cfg_mut();
                c.physics.wind.u_wind = uw;
                c.physics.wind.v_wind = vw;
                if let Some(ref mut st2) = c.stage2 {
                    if let Some(ref mut bc) = st2.baroclinic_3d {
                        bc.surface_heat_flux_w_m2 = q_ns;
                        bc.solar_irradiance_w_m2 = i0;
                    }
                }
            }
            assert!(eng.step_n(1));
        }
    }

    let json = serde_json::json!({
        "h_depth": h_depth,
        "nz": nz,
        "z_mid_m": z_mid,
        "t_daily": t_daily,
    });
    write_json(&out_dir.join("ows_papa_1961.json"), &json);
    println!("[Rust ShelEngine] Exported ows_papa_1961.json ({} days × {} layers)", n_days, nz);
}

/// 3. Mode 2 — Partial Dam Break via SHEL's genuine Godunov FV `fv_hll` (Audusse + HLL).
fn run_dambreak_fv_hll(out_dir: &Path) {
    let nx = 120usize;
    let ny = 90usize;
    let dx = 200.0 / nx as f64;
    let dy = 150.0 / ny as f64;
    let dt = 0.03_f64;

    let mut cfg = base_cfg(nx, ny, dx, dy, dt, 1.5, "fv_hll");
    cfg.finite_volume = Some(FiniteVolumeConfig {
        reconstruction: "muscl_minmod".to_string(),
        well_balanced: true,
        dry_tolerance: 1.0e-4,
    });

    let nt = nx * ny;
    let mut eta0 = vec![0.0_f64; nt];
    let mut d0 = vec![1.5_f64; nt];
    let u0 = vec![0.0_f64; (nx + 1) * ny];
    let v0 = vec![0.0_f64; nx * (ny + 1)];

    let dam_i = (0.45 * nx as f64) as usize;
    let mut wall_mask = vec![0u8; nt];
    for j in 0..ny {
        let y = (j as f64 + 0.5) * dy;
        for i in 0..nx {
            let idx = j * nx + i;
            if (i == dam_i || i == dam_i + 1) && !(52.0..=98.0).contains(&y) {
                d0[idx] = -99.0;
                eta0[idx] = 0.0;
                wall_mask[idx] = 1;
            } else if i < dam_i {
                eta0[idx] = 8.5; // Total depth H = 10.0 m
            } else {
                eta0[idx] = 0.0; // Total depth H = 1.5 m
            }
        }
    }
    cfg.bathymetry.preset = "custom".to_string();
    cfg.bathymetry.custom_depth = Some(d0.clone());
    let mut eng = ShelEngine::from_config(cfg);
    eng.set_initial_fields(&eta0, &u0, &v0, None);
    assert!(eng.step_n(245)); // t = 7.35 s

    let h = eng.h_slice().to_vec();
    let u_f = eng.u_slice();
    let v_f = eng.v_slice();
    let mut u_c = vec![0.0_f64; nt];
    let mut v_c = vec![0.0_f64; nt];
    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            u_c[idx] = 0.5 * (u_f[j * (nx + 1) + i] + u_f[j * (nx + 1) + i + 1]);
            v_c[idx] = 0.5 * (v_f[j * nx + i] + v_f[(j + 1) * nx + i]);
        }
    }

    let json = serde_json::json!({
        "nx": nx,
        "ny": ny,
        "dx": dx,
        "dy": dy,
        "time_s": eng.sim_time(),
        "dam_x_m": (dam_i as f64 + 0.5) * dx,
        "h": h,
        "u_c": u_c,
        "v_c": v_c,
        "wall_mask": wall_mask,
    });
    write_json(&out_dir.join("dambreak_fv_hll.json"), &json);
    println!("[Rust ShelEngine] Exported dambreak_fv_hll.json (t = {:.2} s)", eng.sim_time());
}

/// 4. Mode 2 — Stommel (1948) & Munk (1950) β-Plane Wind-Driven Gyres via genuine `ShelEngine`.
fn run_stommel_munk_gyre(out_dir: &Path) {
    let nx = 64usize;
    let ny = 48usize;
    let lx = 4000.0e3_f64;
    let ly = 3000.0e3_f64;
    let dx = lx / nx as f64;
    let dy = ly / ny as f64;
    let depth0 = 1000.0_f64;
    let beta = 2.0e-11_f64;
    let f0 = 7.0e-5_f64;
    let dt = 300.0_f64;

    let run_one = |is_munk: bool| -> (Vec<f64>, Vec<f64>, Vec<f64>) {
        let mut cfg = base_cfg(nx, ny, dx, dy, dt, depth0, "semi_implicit_adi");
        cfg.physics.coriolis.enabled = true;
        cfg.physics.coriolis.mode = "beta_plane".to_string();
        cfg.physics.coriolis.f0 = f0;
        cfg.physics.coriolis.beta = beta;
        cfg.physics.wind.enabled = true;
        cfg.wind_pattern = Some(WindPatternConfig {
            kind: "single_gyre_cosine".to_string(),
            tau0: 0.12,
            gyre_lobes: Some(1),
        });
        if is_munk {
            cfg.physics.bottom_friction.scheme = "linear".to_string();
            cfg.physics.bottom_friction.linear_drag_r = 2.0e-7 * depth0;
            cfg.physics.viscosity.enabled = true;
            cfg.physics.viscosity.nu = 2.5e5; // δ_M = (ν/β)^(1/3) ≈ 232 km
            cfg.physics.viscosity.scheme = "laplacian_matlab".to_string();
            cfg.physics.viscosity.noslip_wall_stress = true;
            cfg.boundary_conditions.noslip_walls = true;
        } else {
            cfg.physics.bottom_friction.scheme = "linear".to_string();
            cfg.physics.bottom_friction.linear_drag_r = 4.4e-6 * depth0; // δ_S = r/(β H0) = 220 km
            cfg.physics.viscosity.enabled = true;
            cfg.physics.viscosity.nu = 1.0e4;
        }
        let mut eng = ShelEngine::from_config(cfg);
        assert!(eng.step_n(2800)); // ~9.7 days spin-up -> crisp western boundary intensification
        let nt = nx * ny;
        let eta = eng.eta_slice().to_vec();
        let u_f = eng.u_slice();
        let v_f = eng.v_slice();
        let mut u_c = vec![0.0_f64; nt];
        let mut v_c = vec![0.0_f64; nt];
        for j in 0..ny {
            for i in 0..nx {
                let idx = j * nx + i;
                u_c[idx] = 0.5 * (u_f[j * (nx + 1) + i] + u_f[j * (nx + 1) + i + 1]);
                v_c[idx] = 0.5 * (v_f[j * nx + i] + v_f[(j + 1) * nx + i]);
            }
        }
        (eta, u_c, v_c)
    };

    let (eta_s, u_s, v_s) = run_one(false);
    let (eta_m, u_m, v_m) = run_one(true);

    let json = serde_json::json!({
        "nx": nx,
        "ny": ny,
        "dx": dx,
        "dy": dy,
        "depth0": depth0,
        "stommel": { "eta": eta_s, "u_c": u_s, "v_c": v_s, "delta_km": 220.0 },
        "munk":    { "eta": eta_m, "u_c": u_m, "v_c": v_m, "delta_km": 232.0 },
    });
    write_json(&out_dir.join("stommel_munk_gyre.json"), &json);
    println!("[Rust ShelEngine] Exported stommel_munk_gyre.json");
}

fn main() {
    let out_dir = Path::new("../../output/docs-sim-data");
    fs::create_dir_all(out_dir).expect("mkdir out_dir");
    let gotm_dir = Path::new("../../docs/scientific/v6.3.0/scripts/gotm_ows_papa");

    run_ekman_3d(out_dir);
    if gotm_dir.exists() {
        run_ows_papa_1961(gotm_dir, out_dir);
    }
    run_dambreak_fv_hll(out_dir);
    run_stommel_munk_gyre(out_dir);
    println!("All Rust ShelEngine documentation datasets exported cleanly!");
}
