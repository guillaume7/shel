//! Export genuine SHEL Rust engine 3D Baroclinic & Non-Hydrostatic simulation data for Chapter 6.
//!   1. `ch06_lock_exchange_nh.json` — 2DV Non-Hydrostatic Lock-Exchange Kelvin–Helmholtz Billows
//!   2. `ch06_verzicco_vortex.json`  — 3D Baroclinic Vortex Collapse (Verzicco et al., 1997)

use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;

use shel_wasm_engine::config::ScenarioConfig;
use shel_wasm_engine::ShelEngine;

fn write_json(path: &Path, val: &serde_json::Value) {
    let f = File::create(path).expect("create json");
    let mut w = BufWriter::new(f);
    serde_json::to_writer(&mut w, val).expect("write json");
    w.flush().expect("flush");
}

fn closed_side() -> serde_json::Value {
    serde_json::json!({
        "kind": "closed_freeslip",
        "tangentialRadiation": false,
        "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }
    })
}

/// 1. 2DV Non-Hydrostatic Lock-Exchange Kelvin–Helmholtz Billows (Line-PCG Poisson).
fn run_lock_exchange_nh(out_dir: &Path) {
    let nx = 180usize;
    let ny = 1usize;
    let nz = 56usize;
    let lx = 60.0_f64;
    let dx = lx / nx as f64;
    let depth = 10.0_f64;
    let dt = 0.08_f64;

    let closed = closed_side();
    let cfg: ScenarioConfig = serde_json::from_value(serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "ch06-lock-exchange-nh",
        "name": "2DV Non-Hydrostatic Lock-Exchange K-H Billows",
        "description": "",
        "grid": { "nx": nx, "ny": ny, "dx": dx, "dy": dx, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": dt, "numSteps": 1000, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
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
        "bathymetry": { "preset": "flat", "params": { "depth0": depth } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} },
        "stage2": {
            "enabled": true,
            "precisionMode": "strict_f64",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "nonHydrostatic": true,
            "horizontalViscosityNu": 3.0e-4,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "verticalGrid": {
                "kind": "sigma",
                "domainDepthM": depth,
                "layers": [],
                "nz": nz,
                "removeLandBottomLayers": true
            },
            "verticalMixing": {
                "scheme": "constant",
                "nuV0": 2.0e-4,
                "nuVMax": 2.0e-4,
                "kvBg": 1.0e-5,
                "implicitThomasVertical": true
            },
            "baroclinic3D": {
                "enabled": true,
                "eos": "unesco_1983",
                "initial3dPreset": "lock_exchange",
                "initialTempC": 18.0,
                "tempStratDeltaC": 8.0,
                "initialSaltPsu": 30.0,
                "saltStratDeltaPsu": 4.0,
                "horizontalDiffusivityK": 0.0,
                "advectionEnabled": true
            }
        }
    })).expect("lock_exchange cfg");

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(450)); // t = 36 s -> crisp Kelvin-Helmholtz billows!
    let t_tel = eng.hydro3d_telemetry().unwrap();

    let mut temp_xz = vec![0.0_f64; nz * nx];
    let mut u_xz = vec![0.0_f64; nz * nx];
    let mut w_xz = vec![0.0_f64; nz * nx];
    let mut z_mid = vec![0.0_f64; nz];
    for ix in 0..nx {
        let p = eng.hydro3d_column_profile(0, ix).unwrap();
        if ix == 0 {
            z_mid = p.z_mid_m.clone();
        }
        for k in 0..nz {
            temp_xz[k * nx + ix] = p.temp_c[k];
            u_xz[k * nx + ix] = p.u_ms[k];
            w_xz[k * nx + ix] = p.w_ms[k];
        }
    }

    let val = serde_json::json!({
        "nx": nx, "nz": nz, "dx": dx, "depth": depth,
        "time_s": eng.sim_time(),
        "nh_div_linf": t_tel.nh_last_div_linf,
        "z_mid_m": z_mid,
        "temp_xz": temp_xz,
        "u_xz": u_xz,
        "w_xz": w_xz,
    });
    write_json(&out_dir.join("ch06_lock_exchange_nh.json"), &val);
    println!("[Rust ShelEngine] Exported ch06_lock_exchange_nh.json (t = {:.1} s, div_linf = {:.2e})",
        eng.sim_time(), t_tel.nh_last_div_linf);
}

/// 2. 3D Baroclinic Vortex Collapse (Verzicco et al., 1997 / Griffiths–Linden) with Track 4 Cor4 + U5.
fn run_verzicco_vortex(out_dir: &Path) {
    let nx = 36usize;
    let ny = 36usize;
    let nz = 12usize;
    let dx = 1200.0_f64;
    let depth = 120.0_f64;
    let dt = 45.0_f64;

    let closed = closed_side();
    let cfg: ScenarioConfig = serde_json::from_value(serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "verzicco-1997-baroclinic-vortex",
        "name": "Verzicco et al. (1997) 3D Vortex Collapse",
        "description": "",
        "grid": { "nx": nx, "ny": ny, "dx": dx, "dy": dx, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": dt, "numSteps": 600, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81,
            "rho0": 1026.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "linear", "linearDragR": 0.001, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": { "north": closed, "south": closed, "east": closed, "west": closed }
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-4, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": depth } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} },
        "stage2": {
            "enabled": true,
            "precisionMode": "strict_f64",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "nonHydrostatic": false,
            "cubicSplinePg": true,
            "horizontalViscosityNu": 10.0,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 4,
            "verticalGrid": {
                "kind": "sigma",
                "domainDepthM": depth,
                "layers": [],
                "nz": nz,
                "removeLandBottomLayers": true
            },
            "verticalMixing": {
                "scheme": "constant",
                "nuV0": 1.0e-4,
                "nuVMax": 1.0e-4,
                "kvBg": 1.0e-5,
                "implicitThomasVertical": true
            },
            "baroclinic3D": {
                "enabled": true,
                "eos": "linear",
                "initial3dPreset": "verzicco_cylinder",
                "initialTempC": 14.0,
                "tempStratDeltaC": 2.0,
                "initialSaltPsu": 35.0,
                "saltStratDeltaPsu": 0.0,
                "vortexRadiusM": 4500.0,
                "vortexThicknessM": 60.0,
                "vortexDeltaTC": 3.5,
                "perturbMode": 2,
                "perturbEps": 0.06,
                "horizontalDiffusivityK": 0.0,
                "advectionEnabled": true
            }
        }
    })).expect("verzicco cfg");

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(450)); // t = 5.625 hr -> crisp anticyclonic buoyant lens + mode-2 arms

    let mut temp_surf = vec![0.0_f64; ny * nx];
    let mut u_surf = vec![0.0_f64; ny * nx];
    let mut v_surf = vec![0.0_f64; ny * nx];
    let mut temp_xz = vec![0.0_f64; nz * nx];
    let mut z_mid = vec![0.0_f64; nz];
    let j_mid = ny / 2;

    for j in 0..ny {
        for i in 0..nx {
            let p = eng.hydro3d_column_profile(j, i).unwrap();
            if j == 0 && i == 0 {
                z_mid = p.z_mid_m.clone();
            }
            temp_surf[j * nx + i] = p.temp_c[nz - 1];
            u_surf[j * nx + i] = p.u_ms[nz - 1];
            v_surf[j * nx + i] = p.v_ms[nz - 1];
            if j == j_mid {
                for k in 0..nz {
                    temp_xz[k * nx + i] = p.temp_c[k];
                }
            }
        }
    }

    let val = serde_json::json!({
        "nx": nx, "ny": ny, "nz": nz, "dx": dx, "depth": depth,
        "time_hr": eng.sim_time() / 3600.0,
        "z_mid_m": z_mid,
        "temp_surf": temp_surf,
        "u_surf": u_surf,
        "v_surf": v_surf,
        "temp_xz": temp_xz,
    });
    write_json(&out_dir.join("ch06_verzicco_vortex.json"), &val);
    println!("[Rust ShelEngine] Exported ch06_verzicco_vortex.json (t = {:.2} hr)", eng.sim_time() / 3600.0);
}

fn main() {
    let out_dir = Path::new("../../output/docs-sim-data");
    fs::create_dir_all(out_dir).expect("mkdir");
    run_lock_exchange_nh(out_dir);
    run_verzicco_vortex(out_dir);
}
