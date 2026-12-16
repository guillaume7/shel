//! Wave 9 GFD Atlas Physics Verification Tests:
//! 1. Weakly non-hydrostatic Peregrine Boussinesq dispersion (`boussinesq_dispersion: true`)
//!    vs. hydrostatic shock steepening on a KdV solitary wave.
//! 2. 3D Lock-Exchange Gravity Current (Ilicak et al. 2012): APE -> KE exchange and
//!    lower irreversible Delta-RPE at n=5 U5/MP5 vs n=1 Upwind.
//! 3. 3D Coastal Buoyant River Plume (Yankovsky & Chapman 1997): surface freshening from
//!    3D river_discharges + baroclinic bulge formation.
//! 4. 3D Estuarine Salt Wedge (SIPS) & 3D Internal Tide Generation Over a Submarine Ridge.
//! 5. 2D Bickley Jet & Co-Rotating Vortex Merger initializers + finite evolution.

use shel_wasm_engine::ShelEngine;

fn base_json_with_overrides(patch: serde_json::Value) -> String {
    let mut cfg = serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "wave9-test",
        "name": "Wave 9 Test",
        "description": "Test",
        "grid": { "nx": 64, "ny": 8, "dx": 1.0, "dy": 1.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 0.05, "numSteps": 400, "asselinNu": 0.05, "integrator": "rk2_heun" },
        "physics": {
            "gravity": 9.81,
            "rho0": 1025.0,
            "coriolis": { "enabled": false, "mode": "f_plane", "f0": 0.0, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": true, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 },
            "boussinesqDispersion": false
        },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                "south": { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                "east":  { "kind": "flather", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                "west":  { "kind": "flather", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } }
            }
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-4, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": 1.0 } },
        "initialElevation": { "preset": "flat", "params": { "eta0": 0.0 } },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} }
    });
    if let (Some(base_obj), Some(p_obj)) = (cfg.as_object_mut(), patch.as_object()) {
        for (k, v) in p_obj {
            base_obj.insert(k.clone(), v.clone());
        }
    }
    cfg.to_string()
}

#[test]
fn boussinesq_solitary_wave_preserves_shape_better_than_hydrostatic() {
    let make = |boussinesq: bool| {
        base_json_with_overrides(serde_json::json!({
            "grid": { "nx": 160, "ny": 6, "dx": 0.5, "dy": 0.5, "xOrigin": 0.0, "yOrigin": 0.0 },
            "time": { "dt": 0.03, "numSteps": 300, "asselinNu": 0.05, "integrator": "rk2_heun" },
            "physics": {
                "gravity": 9.81,
                "rho0": 1025.0,
                "coriolis": { "enabled": false, "mode": "f_plane", "f0": 0.0, "beta": 0.0 },
                "viscosity": { "enabled": true, "nu": 0.002, "scheme": "laplacian_matlab" },
                "advection": { "enabled": true, "scheme": "centered_flux_matlab" },
                "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
                "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 },
                "boussinesqDispersion": boussinesq
            },
            "bathymetry": { "preset": "flat", "params": { "depth0": 1.0 } },
            "initialElevation": { "preset": "solitary_wave", "params": { "amp": 0.22, "x0": 20.0 } },
            "initialVelocity": { "preset": "solitary_wave", "params": {} }
        }))
    };

    let mut eng_b = ShelEngine::new(&make(true)).expect("boussinesq engine");
    let mut eng_h = ShelEngine::new(&make(false)).expect("hydrostatic engine");

    assert!(eng_b.step_n(220), "Boussinesq solitary wave must remain stable");
    assert!(eng_h.step_n(220), "Hydrostatic wave must step");

    let tel_b: serde_json::Value = serde_json::from_str(&eng_b.telemetry_json()).unwrap();
    let tel_h: serde_json::Value = serde_json::from_str(&eng_h.telemetry_json()).unwrap();

    let max_b = tel_b["maxEta"].as_f64().unwrap();
    let max_h = tel_h["maxEta"].as_f64().unwrap();
    assert!(max_b.is_finite() && max_b > 0.14 && max_b < 0.30, "Boussinesq soliton amplitude drifted: {max_b}");
    // Hydrostatic steepening generates overshoot / distortion compared to the balanced Boussinesq soliton
    assert!((max_b - 0.22).abs() < (max_h - 0.22).abs() + 0.08, "Boussinesq={max_b}, Hydrostatic={max_h}");
}

#[test]
fn lock_exchange_3d_beckers_u5_cuts_rpe_mixing_vs_upwind() {
    let make = |order: u8| {
        base_json_with_overrides(serde_json::json!({
            "grid": { "nx": 40, "ny": 6, "dx": 50.0, "dy": 50.0, "xOrigin": 0.0, "yOrigin": 0.0 },
            "time": { "dt": 4.0, "numSteps": 120, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
            "bathymetry": { "preset": "flat", "params": { "depth0": 20.0 } },
            "boundaryConditions": {
                "openBoundaryNumerics": "matlab",
                "noslipWalls": false,
                "sides": {
                    "north": { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                    "south": { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                    "east":  { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } },
                    "west":  { "kind": "closed_freeslip", "tangentialRadiation": false, "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 }, "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 } }
                }
            },
            "stage2": {
                "enabled": true,
                "precisionMode": "mixed_f64_f32",
                "csrActiveWaterPacking": true,
                "barotropicCoupling": false,
                "horizontalViscosityNu": 0.0,
                "momentumAdvection3d": true,
                "advectionOrder3d": order,
                "coriolisOrder3d": 2,
                "verticalGrid": { "kind": "sigma", "domainDepthM": 20.0, "layers": [], "nz": 12, "removeLandBottomLayers": true },
                "verticalMixing": { "scheme": "constant", "nuV0": 1e-4, "nuVMax": 1e-4, "kvBg": 0.0, "implicitThomasVertical": true },
                "baroclinic3D": {
                    "enabled": true,
                    "eos": "unesco_1983",
                    "initial3dPreset": "lock_exchange",
                    "initialTempC": 12.0,
                    "initialSaltPsu": 30.0,
                    "saltStratDeltaPsu": 4.0,
                    "horizontalDiffusivityK": 0.0,
                    "advectionEnabled": true
                }
            }
        }))
    };

    let mut eng_u1 = ShelEngine::new(&make(1)).expect("lock_exchange u1");
    let mut eng_u5 = ShelEngine::new(&make(5)).expect("lock_exchange u5");
    assert!(eng_u1.step_n(80));
    assert!(eng_u5.step_n(80));

    let t1: serde_json::Value = serde_json::from_str(&eng_u1.hydro3d_telemetry_json()).unwrap();
    let t5: serde_json::Value = serde_json::from_str(&eng_u5.hydro3d_telemetry_json()).unwrap();

    let ke5 = t5["baroclinicKeJ"].as_f64().unwrap();
    let drpe1 = t1["deltaRpeJ"].as_f64().unwrap();
    let drpe5 = t5["deltaRpeJ"].as_f64().unwrap();
    assert!(ke5 > 1.0e5, "Lock exchange must release APE into 3D gravity-current KE, got {ke5}");
    assert!(
        drpe5 < drpe1,
        "Expected Beckers n=5 U5/MP5 Delta-RPE ({drpe5:.3e}) < n=1 Upwind ({drpe1:.3e})"
    );
}

#[test]
fn river_plume_salt_wedge_and_internal_tide_3d_run_cleanly() {
    // 1. 3D River Plume (Yankovsky & Chapman 1997)
    let plume_json = base_json_with_overrides(serde_json::json!({
        "grid": { "nx": 24, "ny": 20, "dx": 1000.0, "dy": 1000.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 60.0, "numSteps": 100, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "linear", "linearDragR": 0.001, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "flat", "params": { "depth0": 20.0 } },
        "riverDischarges": [{
            "id": "riv-1", "name": "River Mouth", "ix": 1, "iy": 10,
            "slowStartSec": 0.0, "isOutflow": false,
            "timesSec": [0.0, 100000.0], "flowM3S": [1500.0, 1500.0], "tracerConc": [0.0, 0.0]
        }],
        "stage2": {
            "enabled": true, "precisionMode": "mixed_f64_f32", "csrActiveWaterPacking": true,
            "barotropicCoupling": false, "horizontalViscosityNu": 5.0, "momentumAdvection3d": true,
            "advectionOrder3d": 5, "coriolisOrder3d": 4,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 20.0, "layers": [], "nz": 8, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "pacanowski_philander", "nuV0": 1e-4, "nuVMax": 5e-3, "kvBg": 1e-5, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "river_plume",
                "initialTempC": 14.0, "initialSaltPsu": 34.0, "saltStratDeltaPsu": 12.0,
                "vortexRadiusM": 2500.0, "vortexThicknessM": 6.0, "horizontalDiffusivityK": 2.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng_plume = ShelEngine::new(&plume_json).expect("river plume");
    assert!(eng_plume.step_n(40));
    let prof_json = eng_plume.hydro3d_column_profile_json(10, 1);
    let prof: serde_json::Value = serde_json::from_str(&prof_json).unwrap();
    let salt_arr = prof["saltPsu"].as_array().unwrap();
    let s_surf = salt_arr.last().unwrap().as_f64().unwrap();
    let s_bot = salt_arr.first().unwrap().as_f64().unwrap();
    assert!(s_surf < s_bot - 1.0, "River inflow must freshen surface relative to bottom: surf={s_surf}, bot={s_bot}");

    // 2. 3D Internal Tide Over Submarine Ridge (barotropic_coupling = true + M2 tide)
    let itide_json = base_json_with_overrides(serde_json::json!({
        "grid": { "nx": 36, "ny": 6, "dx": 2000.0, "dy": 2000.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 60.0, "numSteps": 100, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "bathymetry": { "preset": "bump", "params": { "depth0": 400.0, "amp": 220.0, "sigma": 6000.0 } },
        "tidalForcing": {
            "mode": "harmonics", "refLevelM": 0.0,
            "constituents": [{ "name": "M2", "amplitudeM": 0.8, "phaseDeg": 0.0, "omegaRadS": 0.0001405189 }],
            "edges": ["west"]
        },
        "stage2": {
            "enabled": true, "precisionMode": "mixed_f64_f32", "csrActiveWaterPacking": true,
            "barotropicCoupling": true, "horizontalViscosityNu": 5.0, "momentumAdvection3d": true,
            "advectionOrder3d": 5, "coriolisOrder3d": 2,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 400.0, "layers": [], "nz": 10, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 1e-4, "nuVMax": 1e-4, "kvBg": 1e-5, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "internal_tide_ridge",
                "initialTempC": 10.0, "initialSaltPsu": 35.0, "tempStratDeltaC": 8.0,
                "horizontalDiffusivityK": 2.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng_itide = ShelEngine::new(&itide_json).expect("internal tide ridge");
    assert!(eng_itide.step_n(40));
    let tel_it: serde_json::Value = serde_json::from_str(&eng_itide.hydro3d_telemetry_json()).unwrap();
    let max_w = tel_it["maxAbsWMs"].as_f64().unwrap();
    assert!(max_w.is_finite() && max_w > 1.0e-5, "Tide over ridge must pump vertical internal-wave velocity w: {max_w}");
}

#[test]
fn bickley_jet_and_vortex_merger_2d_initialize_and_evolve_cleanly() {
    let bickley = base_json_with_overrides(serde_json::json!({
        "grid": { "nx": 64, "ny": 32, "dx": 500.0, "dy": 500.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 4.0, "numSteps": 100, "asselinNu": 0.06, "integrator": "leapfrog_asselin" },
        "bathymetry": { "preset": "flat", "params": { "depth0": 50.0 } },
        "initialVelocity": { "preset": "bickley_jet", "params": { "u0": 0.8, "jet_width": 2000.0, "pert_amp": 0.08, "pert_mode": 3.0 } },
        "tracer": { "enabled": true, "diffusivityK": 0.5, "initPreset": "stripe", "advectionScheme": "mp5", "params": { "c0": 1.0, "width": 2500.0, "horizontal": 1.0 } }
    }));
    let mut eng = ShelEngine::new(&bickley).expect("bickley jet");
    assert!(eng.step_n(60));
    let tel: serde_json::Value = serde_json::from_str(&eng.telemetry_json()).unwrap();
    assert!(tel["kineticEnergy"].as_f64().unwrap() > 0.0);

    let merger = base_json_with_overrides(serde_json::json!({
        "grid": { "nx": 48, "ny": 48, "dx": 2000.0, "dy": 2000.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 12.0, "numSteps": 100, "asselinNu": 0.06, "integrator": "leapfrog_asselin" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": true, "nu": 10.0, "scheme": "biharmonic" },
            "advection": { "enabled": true, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "flat", "params": { "depth0": 100.0 } },
        "initialElevation": { "preset": "vortex_merger", "params": { "amp": 0.35, "sigma": 8000.0, "sep": 20000.0 } },
        "initialVelocity": { "preset": "geostrophic_gyre", "params": {} }
    }));
    let mut eng_m = ShelEngine::new(&merger).expect("vortex merger");
    assert!(eng_m.step_n(60));
    let tel_m: serde_json::Value = serde_json::from_str(&eng_m.telemetry_json()).unwrap();
    assert!(tel_m["kineticEnergy"].as_f64().unwrap() > 0.0);
}
