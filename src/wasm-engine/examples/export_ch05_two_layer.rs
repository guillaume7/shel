//! Export genuine SHEL Rust engine 2.5D two-layer simulation data for Chapter 5 (v6.3.0).
//!   1. `ch05_baroclinic_shear.json` — Phillips Baroclinic Shear Jet (`b4-baroclinic-shear`)
//!   2. `ch05_internal_kelvin.json`  — Coastally Trapped Internal Kelvin Wave (`b4-internal-kelvin`)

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

fn side_json(kind: &str) -> serde_json::Value {
    serde_json::json!({
        "kind": kind,
        "tangentialRadiation": kind == "flather" || kind == "radiative",
        "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }
    })
}

fn run_baroclinic_shear(out_dir: &Path) {
    let nx = 96usize;
    let ny = 48usize;
    let dx = 2000.0_f64;
    let dy = 2000.0_f64;
    let dt = 18.0_f64;
    let cfg: ScenarioConfig = serde_json::from_value(serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "b4-baroclinic-shear",
        "name": "B4-3: Baroclinic Shear Jet",
        "description": "",
        "grid": { "nx": nx, "ny": ny, "dx": dx, "dy": dy, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": dt, "numSteps": 3200, "asselinNu": 0.1, "integrator": "rk2_heun" },
        "physics": {
            "gravity": 9.81,
            "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": true, "nu": 5.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": true, "scheme": "beckers_u5" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "matlab_piecewise", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": side_json("closed_freeslip"),
                "south": side_json("closed_freeslip"),
                "east": side_json("flather"),
                "west": side_json("flather")
            }
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-3, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": 220.0 } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} },
        "twoLayer": {
            "enabled": true,
            "rho1": 1025.0,
            "rho2": 1028.0,
            "upperLayerRestDepth": 60.0,
            "interfacialDrag": 5.0e-7,
            "initialInterfacePreset": "shear_jet",
            "interfaceAmp": 1.5,
            "interfaceSigma": 14000.0
        }
    })).expect("shear cfg");

    let mut eng = ShelEngine::from_config(cfg);
    let mut t_hr = Vec::new();
    let mut ape_hist = Vec::new();
    let mut ke1_hist = Vec::new();
    let mut ke2_hist = Vec::new();

    for chunk in 0..45 {
        if chunk > 0 {
            assert!(eng.step_n(50));
        }
        let tl_json: serde_json::Value = serde_json::from_str(&eng.baroclinic_telemetry_json()).unwrap();
        t_hr.push(eng.sim_time() / 3600.0);
        ape_hist.push(tl_json["apeInternal"].as_f64().unwrap_or(0.0));
        ke1_hist.push(tl_json["ke1"].as_f64().unwrap_or(0.0));
        ke2_hist.push(tl_json["ke2"].as_f64().unwrap_or(0.0));
    }

    let tl = eng.two_layer_state().expect("two_layer");
    let nt = nx * ny;
    let mut u1_c = vec![0.0_f64; nt];
    let mut v1_c = vec![0.0_f64; nt];
    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            u1_c[idx] = 0.5 * (tl.u1[j * (nx + 1) + i] + tl.u1[j * (nx + 1) + i + 1]);
            v1_c[idx] = 0.5 * (tl.v1[j * nx + i] + tl.v1[(j + 1) * nx + i]);
        }
    }

    let val = serde_json::json!({
        "nx": nx, "ny": ny, "dx": dx, "dy": dy,
        "time_hr": eng.sim_time() / 3600.0,
        "g_prime": tl.g_prime,
        "eta2": tl.eta2,
        "shear": tl.baroclinic_shear,
        "u1_c": u1_c,
        "v1_c": v1_c,
        "t_hr": t_hr,
        "ape_hist": ape_hist,
        "ke1_hist": ke1_hist,
        "ke2_hist": ke2_hist,
    });
    write_json(&out_dir.join("ch05_baroclinic_shear.json"), &val);
    println!("[Rust ShelEngine] Exported ch05_baroclinic_shear.json (t = {:.2} hr)", eng.sim_time() / 3600.0);
}

fn run_internal_kelvin(out_dir: &Path) {
    let nx = 128usize;
    let ny = 48usize;
    let dx = 1500.0_f64;
    let dy = 1500.0_f64;
    let dt = 15.0_f64;
    let cfg: ScenarioConfig = serde_json::from_value(serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "b4-internal-kelvin",
        "name": "B4-2: Coastal Internal Kelvin Wave",
        "description": "",
        "grid": { "nx": nx, "ny": ny, "dx": dx, "dy": dy, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": dt, "numSteps": 3000, "asselinNu": 0.1, "integrator": "rk2_heun" },
        "physics": {
            "gravity": 9.81,
            "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": true, "scheme": "beckers_u5" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "matlab_piecewise", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": side_json("closed_freeslip"),
                "south": side_json("closed_freeslip"),
                "east": side_json("flather"),
                "west": side_json("flather")
            }
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-3, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": 180.0 } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} },
        "twoLayer": {
            "enabled": true,
            "rho1": 1025.0,
            "rho2": 1028.0,
            "upperLayerRestDepth": 40.0,
            "interfacialDrag": 0.0,
            "initialInterfacePreset": "internal_kelvin",
            "interfaceAmp": 14.0,
            "interfaceSigma": 14000.0
        }
    })).expect("kelvin cfg");

    let mut eng = ShelEngine::from_config(cfg);
    let eta2_t0 = eng.two_layer_state().unwrap().eta2.clone();
    assert!(eng.step_n(2200)); // 33,000 s (~9.17 hr -> ~31 km eastward propagation!)
    let tl_json: serde_json::Value = serde_json::from_str(&eng.baroclinic_telemetry_json()).unwrap();
    let tl = eng.two_layer_state().unwrap();

    let val = serde_json::json!({
        "nx": nx, "ny": ny, "dx": dx, "dy": dy,
        "time_s": eng.sim_time(),
        "c1_ms": tl_json["c1Ms"].as_f64().unwrap_or(0.94),
        "rd_internal_m": tl_json["rdInternal"].as_f64().unwrap_or(9400.0),
        "eta2_t0": eta2_t0,
        "eta2": tl.eta2,
    });
    write_json(&out_dir.join("ch05_internal_kelvin.json"), &val);
    println!("[Rust ShelEngine] Exported ch05_internal_kelvin.json (t = {:.2} hr)", eng.sim_time() / 3600.0);
}

fn main() {
    let out_dir = Path::new("../../output/docs-sim-data");
    fs::create_dir_all(out_dir).expect("mkdir");
    run_baroclinic_shear(out_dir);
    run_internal_kelvin(out_dir);
}
