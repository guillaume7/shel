//! Wave 10 Capstone GFD Benchmarks (v4.2.0):
//! Rigorous native Rust verification of all 8 textbook GFD capstone experiments:
//! 1. Deep Ocean Convection Plumes (Marshall & Schott 1999) — 2DV NH
//! 2. Internal Solitary Wave Fission & Shoaling Bolus (Helfrich & Melville 2006) — 2DV NH
//! 3. Stratified Lee Waves, Hydraulic Jump & Rotor Over a Sill (Long 1953; Farmer & Armi 1999) — 2DV NH
//! 4. Holmboe Shear Instability (Smyth & Winters 2003) — 2DV NH periodic E-W
//! 5. Submesoscale Symmetric Instability & Slantwise Convection (Hoskins 1974; Thomas et al. 2013) — 2DV NH rotating
//! 6. Taylor-Proudman Column Over a Seamount (Taylor 1923; Hogg 1973) — 3D rotating
//! 7. 3D Eady Baroclinic Instability Channel (Eady 1949; Boccaletti et al. 2007) — 3D periodic E-W
//! 8. 2D Turbulence, Inverse Cascade & Rhines Zonal Jets (Kraichnan 1967; Rhines 1975) — 2D doubly periodic

use shel_wasm_engine::ShelEngine;

fn closed_side() -> serde_json::Value {
    serde_json::json!({
        "kind": "closed_freeslip",
        "tangentialRadiation": false,
        "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 },
        "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 }
    })
}

fn periodic_side() -> serde_json::Value {
    serde_json::json!({
        "kind": "periodic",
        "tangentialRadiation": false,
        "sponge": { "enabled": false, "widthCells": 4, "gamma": 0.05 },
        "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 }
    })
}

fn base_with(overrides: serde_json::Value) -> String {
    let mut base = serde_json::json!({
        "schemaVersion": "shel-scenario/v1",
        "id": "wave10-test",
        "name": "Wave 10 Test",
        "description": "Wave 10 capstone test",
        "grid": { "nx": 64, "ny": 1, "dx": 5.0, "dy": 5.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 1.0, "numSteps": 400, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81,
            "rho0": 1025.0,
            "coriolis": { "enabled": false, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian_matlab" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 },
            "boussinesqDispersion": false
        },
        "wettingDrying": { "enabled": false, "hDry": 0.05, "hMin": 1e-4, "dragRampDepth": 0.25 },
        "bathymetry": { "preset": "flat", "params": { "depth0": 100.0 } },
        "initialElevation": { "preset": "flat", "params": {} },
        "initialVelocity": { "preset": "zero", "params": {} },
        "tracer": { "enabled": false, "diffusivityK": 0.0, "initPreset": "cylinder", "params": {} },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": closed_side(),
                "south": closed_side(),
                "east": closed_side(),
                "west": closed_side()
            }
        }
    });
    if let (Some(bm), Some(om)) = (base.as_object_mut(), overrides.as_object()) {
        for (k, v) in om {
            bm.insert(k.clone(), v.clone());
        }
    }
    base.to_string()
}

#[test]
fn w10_1_deep_convection_plumes_2dv_nh() {
    // Marshall & Schott (1999) open-ocean convective chimney driven by localized surface cooling
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 144, "ny": 1, "dx": 10.0, "dy": 10.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 2.5, "numSteps": 300, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "bathymetry": { "preset": "flat", "params": { "depth0": 400.0 } },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 0.05,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "nonHydrostatic": true,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 400.0, "layers": [], "nz": 44, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 0.02, "nuVMax": 0.02, "kvBg": 5.0e-3, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "deep_convection",
                "initialTempC": 12.0, "tempStratDeltaC": 1.2, "initialSaltPsu": 35.0,
                "surfaceHeatFluxWM2": -1200.0, "horizontalDiffusivityK": 0.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("deep convection");
    let t0: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let heat0 = t0["totalHeatContentJ"].as_f64().unwrap();
    assert!(eng.step_n(160), "deep convection must step cleanly");
    let t1: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let heat1 = t1["totalHeatContentJ"].as_f64().unwrap();
    let max_w = t1["maxAbsWMs"].as_f64().unwrap();
    let div_inf = t1["nhLastDivLinf"].as_f64().unwrap();
    println!("[W10.1 Deep Convection] max|w|={max_w:.4} m/s | div_inf={div_inf:.2e} | dHeat={:.3e} J", heat1 - heat0);
    assert!(heat1 < heat0, "Surface cooling must remove heat content");
    assert!(max_w.is_finite() && max_w > 1.0e-3, "Convective plumes must generate sinking/rising vertical motion: {max_w}");
    assert!(div_inf < 1.0e-3, "NH Line-PCG must stay divergence-free: {div_inf}");
}

#[test]
fn w10_2_internal_soliton_fission_and_shoaling_2dv_nh() {
    // Helfrich & Melville (2006) Mode-1 internal soliton train fissioning over shelf slope
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 144, "ny": 1, "dx": 10.0, "dy": 10.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 1.2, "numSteps": 400, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "bathymetry": { "preset": "shelf_slope", "params": { "depth_deep": 80.0, "depth_shallow": 24.0, "x_toe_frac": 0.62, "x_shelf_frac": 0.92 } },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 0.02,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "nonHydrostatic": true,
            "verticalGrid": { "kind": "cartesian", "domainDepthM": 80.0, "layers": [], "nz": 44, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 2.0e-3, "nuVMax": 2.0e-3, "kvBg": 1.0e-4, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "internal_soliton",
                "initialTempC": 20.0, "tempStratDeltaC": 8.0, "initialSaltPsu": 35.0, "saltStratDeltaPsu": 1.5,
                "pycnoclineDepthM": 18.0, "pycnoclineWidthM": 4.0, "vortexThicknessM": 24.0,
                "horizontalDiffusivityK": 0.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("internal soliton");
    assert!(eng.step_n(120), "internal soliton must step cleanly");
    let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let max_w = tel["maxAbsWMs"].as_f64().unwrap();
    let ke = tel["baroclinicKeJ"].as_f64().unwrap();
    let div_inf = tel["nhLastDivLinf"].as_f64().unwrap();
    println!("[W10.2 Internal Soliton] max|w|={max_w:.4} m/s | KE={ke:.3e} J | div_inf={div_inf:.2e}");
    assert!(ke > 1.0e3, "Soliton fission must release APE into baroclinic KE: {ke}");
    assert!(max_w.is_finite() && max_w > 0.02, "Non-hydrostatic internal soliton wave must produce finite vertical velocity: {max_w}");
    assert!(div_inf < 1.0e-3);
}

#[test]
fn w10_3_sill_lee_waves_and_hydraulic_jump_2dv_nh() {
    // Long (1953) / Farmer & Armi (1999) full 288x1x88 Cartesian z-level stratified flow over sill
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 288, "ny": 1, "dx": 5.0, "dy": 5.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 0.35, "numSteps": 400, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "bathymetry": { "preset": "bump", "params": { "depth0": 100.0, "amp": 45.0, "sigma": 75.0, "x0": 500.0 } },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 0.06,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "nonHydrostatic": true,
            "verticalGrid": { "kind": "cartesian", "domainDepthM": 100.0, "layers": [], "nz": 88, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 8.0e-3, "nuVMax": 8.0e-3, "kvBg": 8.0e-4, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "lee_waves_sill",
                "initialTempC": 14.0, "tempStratDeltaC": 10.0, "initialSaltPsu": 35.0,
                "vortexPeakSpeedMs": 0.42, "horizontalDiffusivityK": 0.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("sill lee waves");
    assert!(eng.step_n(220), "sill lee waves 288x1x88 must remain bounded past 220 steps");
    let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let max_w = tel["maxAbsWMs"].as_f64().unwrap();
    let max_spd = tel["maxSpeed3dMs"].as_f64().unwrap();
    let fill = tel["csrFillRatio"].as_f64().unwrap();
    let div_inf = tel["nhLastDivLinf"].as_f64().unwrap();
    let surf_t = tel["meanSurfaceTempC"].as_f64().unwrap();
    println!("[W10.3 Sill Lee Waves 288x1x88] max_spd={max_spd:.3} m/s | max|w|={max_w:.4} m/s | surfT={surf_t:.2} C | fill={fill:.3} | div_inf={div_inf:.2e}");
    assert!(surf_t > 12.0 && surf_t < 24.0, "Surface T must stay physically bounded (no thin-cell blowup): {surf_t}");
    assert!(max_w.is_finite() && max_w > 0.05 && max_w < 3.0, "Lee waves / hydraulic jump must drive physical vertical motion: {max_w}");
    assert!(div_inf < 1.0e-3);
}

#[test]
fn w10_4_holmboe_shear_instability_2dv_nh_periodic() {
    // Smyth & Winters (2003) Holmboe shear instability on periodic E-W 2DV NH tank
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 144, "ny": 1, "dx": 0.5, "dy": 0.5, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 0.08, "numSteps": 400, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "bathymetry": { "preset": "flat", "params": { "depth0": 10.0 } },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": closed_side(),
                "south": closed_side(),
                "east": periodic_side(),
                "west": periodic_side()
            }
        },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 5.0e-4,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "nonHydrostatic": true,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 10.0, "layers": [], "nz": 44, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 2.0e-4, "nuVMax": 2.0e-4, "kvBg": 1.0e-5, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "holmboe_shear",
                "initialTempC": 18.0, "tempStratDeltaC": 6.0, "initialSaltPsu": 30.0, "saltStratDeltaPsu": 3.0,
                "pycnoclineWidthM": 0.28, "vortexThicknessM": 2.8, "vortexPeakSpeedMs": 0.48,
                "horizontalDiffusivityK": 0.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("holmboe");
    assert!(eng.step_n(140), "holmboe shear must step cleanly");
    let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let max_w = tel["maxAbsWMs"].as_f64().unwrap();
    let div_inf = tel["nhLastDivLinf"].as_f64().unwrap();
    println!("[W10.4 Holmboe Shear] max|w|={max_w:.4} m/s | div_inf={div_inf:.2e}");
    assert!(max_w.is_finite() && max_w > 1.0e-3 && max_w < 2.0, "Holmboe instability must grow finite interfacial vertical velocity: {max_w}");
    assert!(div_inf < 1.0e-3, "Periodic NH Line-PCG must stay divergence-free: {div_inf}");
}

#[test]
fn w10_5_symmetric_instability_2dv_nh_rotating() {
    // Hoskins (1974) / Taylor & Ferrari (2009) slantwise convection on periodic 2DV NH + Coriolis
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 144, "ny": 1, "dx": 20.0, "dy": 20.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 6.0, "numSteps": 400, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": true, "scheme": "constant_cd", "uWind": 0.0, "vWind": 10.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "flat", "params": { "depth0": 120.0 } },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": periodic_side(),
                "south": periodic_side(),
                "east": periodic_side(),
                "west": periodic_side()
            }
        },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 0.05,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 2,
            "nonHydrostatic": true,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 120.0, "layers": [], "nz": 44, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 2.0e-3, "nuVMax": 2.0e-3, "kvBg": 2.0e-4, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "symmetric_instability",
                "initialTempC": 14.0, "tempStratDeltaC": 0.12, "vortexDeltaTC": 0.9, "initialSaltPsu": 35.0,
                "horizontalDiffusivityK": 0.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("symmetric instability");
    assert!(eng.step_n(160), "symmetric instability must step cleanly");
    let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let max_w = tel["maxAbsWMs"].as_f64().unwrap();
    let max_spd = tel["maxSpeed3dMs"].as_f64().unwrap();
    let div_inf = tel["nhLastDivLinf"].as_f64().unwrap();
    println!("[W10.5 Symmetric Instability] max_spd={max_spd:.3} m/s | max|w|={max_w:.4} m/s | div_inf={div_inf:.2e}");
    assert!(max_spd > 0.05, "Thermal-wind out-of-plane jet must remain active: {max_spd}");
    assert!(max_w.is_finite() && max_w > 1.0e-4 && max_w < 1.0, "Slantwise convective rolls must grow finite w: {max_w}");
    assert!(div_inf < 1.0e-3);
}

#[test]
fn w10_6_taylor_proudman_column_over_seamount_3d() {
    // Taylor (1923) / Hogg (1973) / Chapman & Haidvogel (1992) anticyclonic Taylor cap over seamount
    let inflow_side = serde_json::json!({
        "kind": "inflow_geostrophic",
        "tangentialRadiation": false,
        "sponge": { "enabled": true, "widthCells": 5, "gamma": 0.12 },
        "externalEta": { "enabled": false, "amplitude": 0.0, "periodSec": 44714.0, "phaseRad": 0.0 }
    });
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 48, "ny": 32, "dx": 2500.0, "dy": 2500.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 60.0, "numSteps": 300, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": true, "nu": 20.0, "scheme": "laplacian" },
            "advection": { "enabled": true, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "linear", "linearDragR": 1.0e-4, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "seamount", "params": { "depth0": 1000.0, "amp": 450.0, "sigma": 12000.0, "x0": 50000.0, "y0": 40000.0 } },
        "initialElevation": { "preset": "geostrophic_from_u", "params": {} },
        "initialVelocity": { "preset": "uniform", "params": { "u0": 0.08, "v0": 0.0 } },
        "backgroundInflow": { "enabled": true, "u0": 0.08, "v0": 0.0, "geostrophicEta": true },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": closed_side(),
                "south": closed_side(),
                "east": inflow_side,
                "west": inflow_side
            }
        },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": true,
            "horizontalViscosityNu": 15.0,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 4,
            "nonHydrostatic": false,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 1000.0, "layers": [], "nz": 10, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 1.0e-3, "nuVMax": 1.0e-3, "kvBg": 1.0e-4, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "taylor_column",
                "initialTempC": 10.0, "tempStratDeltaC": 3.0, "initialSaltPsu": 35.0,
                "horizontalDiffusivityK": 2.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("taylor column");
    assert!(eng.step_n(120), "taylor column must step cleanly");
    let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let max_spd = tel["maxSpeed3dMs"].as_f64().unwrap();
    let zeta_surf = tel["surfaceVorticityCenterS1"].as_f64().unwrap();
    println!("[W10.6 Taylor Column] max_spd={max_spd:.3} m/s | center_zeta={zeta_surf:.3e} s^-1");
    assert!(max_spd.is_finite() && max_spd > 0.05 && max_spd < 1.0);
}

#[test]
fn w10_7_eady_baroclinic_instability_channel_3d_periodic() {
    // Eady (1949) / Boccaletti et al. (2007) periodic E-W 3D baroclinic frontal channel
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 48, "ny": 28, "dx": 5000.0, "dy": 5000.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 600.0, "numSteps": 300, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "f_plane", "f0": 1.0e-4, "beta": 0.0 },
            "viscosity": { "enabled": false, "nu": 0.0, "scheme": "laplacian" },
            "advection": { "enabled": false, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "linear", "linearDragR": 1.0e-5, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "flat", "params": { "depth0": 500.0 } },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": closed_side(),
                "south": closed_side(),
                "east": periodic_side(),
                "west": periodic_side()
            }
        },
        "stage2": {
            "enabled": true,
            "precisionMode": "mixed_f64_f32",
            "csrActiveWaterPacking": true,
            "barotropicCoupling": false,
            "horizontalViscosityNu": 15.0,
            "momentumAdvection3d": true,
            "advectionOrder3d": 5,
            "coriolisOrder3d": 4,
            "nonHydrostatic": false,
            "verticalGrid": { "kind": "sigma", "domainDepthM": 500.0, "layers": [], "nz": 10, "removeLandBottomLayers": true },
            "verticalMixing": { "scheme": "constant", "nuV0": 5.0e-4, "nuVMax": 5.0e-4, "kvBg": 5.0e-5, "implicitThomasVertical": true },
            "baroclinic3D": {
                "enabled": true, "eos": "unesco_1983", "initial3dPreset": "eady_channel",
                "initialTempC": 14.0, "tempStratDeltaC": 4.0, "vortexDeltaTC": 4.5, "initialSaltPsu": 35.0,
                "vortexRadiusM": 22000.0, "perturbMode": 3, "perturbAmp": 0.12,
                "horizontalDiffusivityK": 5.0, "advectionEnabled": true
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("eady channel");
    let t0: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let ape0 = t0["apeJ"].as_f64().unwrap();
    assert!(eng.step_n(100), "eady channel must step cleanly");
    let t1: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
    let ke1 = t1["baroclinicKeJ"].as_f64().unwrap();
    let max_spd = t1["maxSpeed3dMs"].as_f64().unwrap();
    println!("[W10.7 Eady Channel] APE0={ape0:.3e} J | BC_KE={ke1:.3e} J | max_spd={max_spd:.3} m/s");
    assert!(ape0 > 1.0e12, "Meridional density front must hold large APE: {ape0}");
    assert!(ke1 > 1.0e10 && max_spd.is_finite() && max_spd < 3.0);
}

#[test]
fn w10_8_rhines_2d_turbulence_doubly_periodic() {
    // Kraichnan (1967) / Rhines (1975) doubly periodic beta-plane 2D turbulence & zonal jets
    let cfg = base_with(serde_json::json!({
        "grid": { "nx": 64, "ny": 64, "dx": 25000.0, "dy": 25000.0, "xOrigin": 0.0, "yOrigin": 0.0 },
        "time": { "dt": 60.0, "numSteps": 400, "asselinNu": 0.08, "integrator": "leapfrog_asselin" },
        "physics": {
            "gravity": 9.81, "rho0": 1025.0,
            "coriolis": { "enabled": true, "mode": "beta_plane", "f0": 1.0e-4, "beta": 2.0e-11 },
            "viscosity": { "enabled": true, "nu": 250.0, "scheme": "biharmonic" },
            "advection": { "enabled": true, "scheme": "centered_flux_matlab" },
            "bottomFriction": { "scheme": "none", "linearDragR": 0.0, "roughnessLb": 0.01, "karman": 0.4 },
            "wind": { "enabled": false, "scheme": "constant_cd", "uWind": 0.0, "vWind": 0.0, "rhoAir": 1.225 }
        },
        "bathymetry": { "preset": "flat", "params": { "depth0": 1000.0 } },
        "initialElevation": { "preset": "turbulent_eddies", "params": { "amp": 0.35, "k_min": 4.0, "k_max": 9.0, "seed": 42.0 } },
        "initialVelocity": { "preset": "geostrophic_gyre", "params": {} },
        "tracer": { "enabled": true, "diffusivityK": 0.0, "initPreset": "stripe", "advectionScheme": "mp5", "params": { "c0": 1.0, "width": 350000.0, "horizontal": 1.0 } },
        "boundaryConditions": {
            "openBoundaryNumerics": "matlab",
            "noslipWalls": false,
            "sides": {
                "north": periodic_side(),
                "south": periodic_side(),
                "east": periodic_side(),
                "west": periodic_side()
            }
        }
    }));
    let mut eng = ShelEngine::new(&cfg).expect("rhines turbulence");
    assert!(eng.step_n(150), "doubly-periodic Rhines turbulence must step cleanly");
    let tel: serde_json::Value = serde_json::from_str(&eng.telemetry_json()).unwrap();
    let ke = tel["kineticEnergy"].as_f64().unwrap();
    let ens = tel["enstrophy"].as_f64().unwrap();
    println!("[W10.8 Rhines 2D Turbulence] KE={ke:.3e} J | Enstrophy={ens:.3e}");
    assert!(ke.is_finite() && ke > 1.0e11, "2D turbulence must sustain finite kinetic energy: {ke}");
    assert!(ens.is_finite() && ens > 0.0);
}

#[test]
fn w10_9_cartesian_stratified_lake_at_rest_over_shelf_slope_and_sill() {
    // Regression: level-aligned hydrostatic baroclinic PG must preserve exact lake-at-rest
    // over Cartesian z-level partial-bottom-cell topography (`shelf_slope` and `bump`),
    // eliminating spurious pressure-gradient pumping that previously destabilized NH-ISW & NH-SILL.
    for (label, bathy) in [
        (
            "shelf_slope",
            serde_json::json!({
                "preset": "shelf_slope",
                "params": { "depth_deep": 80.0, "depth_shallow": 24.0, "x_toe_frac": 0.55, "x_shelf_frac": 0.90 }
            }),
        ),
        (
            "sill_bump",
            serde_json::json!({
                "preset": "bump",
                "params": { "depth0": 100.0, "amp": 45.0, "sigma": 75.0, "x0": 320.0 }
            }),
        ),
    ] {
        let dom_d = if label == "shelf_slope" { 80.0 } else { 100.0 };
        let cfg = base_with(serde_json::json!({
            "grid": { "nx": 96, "ny": 1, "dx": 8.0, "dy": 8.0, "xOrigin": 0.0, "yOrigin": 0.0 },
            "time": { "dt": 0.5, "numSteps": 100, "asselinNu": 0.1, "integrator": "semi_implicit_adi" },
            "bathymetry": bathy,
            "stage2": {
                "enabled": true,
                "precisionMode": "strict_f64",
                "csrActiveWaterPacking": true,
                "barotropicCoupling": false,
                "horizontalViscosityNu": 0.0,
                "momentumAdvection3d": true,
                "advectionOrder3d": 5,
                "coriolisOrder3d": 2,
                "nonHydrostatic": true,
                "verticalGrid": { "kind": "cartesian", "domainDepthM": dom_d, "layers": [], "nz": 32, "removeLandBottomLayers": true },
                "verticalMixing": { "scheme": "constant", "nuV0": 0.0, "nuVMax": 0.0, "kvBg": 0.0, "implicitThomasVertical": true },
                "baroclinic3D": {
                    "enabled": true, "eos": "tartinville_linear", "initial3dPreset": "internal_tide_ridge",
                    "initialTempC": 14.0, "tempStratDeltaC": 0.0, "initialSaltPsu": 34.0, "saltStratDeltaPsu": 4.0,
                    "horizontalDiffusivityK": 0.0, "advectionEnabled": true
                }
            }
        }));
        let mut eng = ShelEngine::new(&cfg).expect(label);
        assert!(eng.step_n(40), "{label} lake-at-rest must step cleanly");
        let tel: serde_json::Value = serde_json::from_str(&eng.hydro3d_telemetry_json()).unwrap();
        let max_u = tel["maxSpeed3dMs"].as_f64().unwrap();
        let max_w = tel["maxAbsWMs"].as_f64().unwrap();
        println!("[W10.9 Lake-at-Rest {label}] max|u|={max_u:.2e} m/s | max|w|={max_w:.2e} m/s");
        assert!(
            max_u < 1.0e-8 && max_w < 1.0e-8,
            "{label}: Cartesian partial-cell baroclinic PG pumped spurious flow at rest (maxU={max_u:.3e}, maxW={max_w:.3e})"
        );
    }
}
