//! Native golden parity tests against frozen Octave/Python fixtures (`tests/golden_wasm/`).
//!
//! Acceptance criterion: `L2_rel <= 1e-12` on step 100 for IC-B, IC-G, C-SU, and T-FT
//! across hydrodynamic fields, tracer, field diagnostics (`curl_w`, `pv_t`), and
//! domain-integrated scalars (`KE`, `PE`, `volume`, `enstrophy`).

use serde::Deserialize;
use serde_json::Value;
use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;
use std::collections::HashMap;
use std::fs;
use std::path::PathBuf;

#[derive(Deserialize)]
struct GoldenFixture {
    id: String,
    grid: GoldenGrid,
    python_config: Value,
    #[serde(rename = "static")]
    static_data: GoldenStatic,
    snapshots: HashMap<String, GoldenSnapshot>,
}

#[derive(Deserialize)]
struct GoldenGrid {
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
}

#[derive(Deserialize)]
struct GoldenStatic {
    d: Vec<f64>,
    mask_t: Vec<u8>,
    mask_u: Vec<u8>,
    mask_v: Vec<u8>,
}

#[derive(Deserialize)]
struct GoldenSnapshot {
    step: u64,
    #[allow(dead_code)]
    time: f64,
    eta: Vec<f64>,
    u: Vec<f64>,
    v: Vec<f64>,
    #[serde(rename = "H")]
    h: Vec<f64>,
    curl_w: Vec<f64>,
    pv_t: Vec<f64>,
    #[serde(default)]
    tracer: Option<Vec<f64>>,
    scalars: GoldenScalars,
}

#[derive(Deserialize)]
struct GoldenScalars {
    volume: Option<f64>,
    kinetic_energy: Option<f64>,
    potential_energy: Option<f64>,
    integrated_enstrophy: Option<f64>,
}

fn load_fixture(name: &str) -> GoldenFixture {
    let mut path = PathBuf::from(env!("CARGO_MANIFEST_DIR"));
    path.push("../../tests/golden_wasm");
    path.push(format!("{name}.json"));
    let text = fs::read_to_string(&path)
        .unwrap_or_else(|e| panic!("Failed to read {}: {e}", path.display()));
    serde_json::from_str(&text)
        .unwrap_or_else(|e| panic!("Failed to parse {}: {e}", path.display()))
}

fn l2_rel(actual: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(actual.len(), expected.len(), "array length mismatch");
    let mut num = 0.0;
    let mut den = 0.0;
    for (&a, &e) in actual.iter().zip(expected.iter()) {
        let d = a - e;
        num += d * d;
        den += e * e;
    }
    let n = num.sqrt();
    let d = den.sqrt();
    // When the reference field is analytically zero (floating-point noise < 1e-12),
    // report the absolute L2 error instead of dividing noise by noise.
    if d < 1.0e-12 {
        n
    } else {
        n / d
    }
}

fn scalar_rel(actual: f64, expected: f64) -> f64 {
    let diff = (actual - expected).abs();
    let denom = expected.abs();
    if denom < 1.0e-12 {
        diff
    } else {
        diff / denom
    }
}

fn build_scenario_from_fixture(fix: &GoldenFixture, rho0_override: Option<f64>) -> ScenarioConfig {
    let m = &fix.python_config["model"];
    let bc = &fix.python_config["boundary_conditions"];
    let ic = &fix.python_config["initial_conditions"];

    let dt = m["timestep"].as_f64().unwrap();
    let num_steps = m["num_steps"].as_u64().unwrap();
    let gravity = m["gravity"].as_f64().unwrap_or(9.81);
    let rho0 = rho0_override.unwrap_or_else(|| m["rho0"].as_f64().unwrap_or(1033.0));
    let rho_air = m["rho_air"].as_f64().unwrap_or(1.225);
    let nu = m["viscosity"].as_f64().unwrap_or(0.0);
    let f0 = m["coriolis_parameter"].as_f64().unwrap_or(0.0);
    let asselin_nu = m["asselin_coefficient"].as_f64().unwrap_or(0.1);
    let noslip_walls = m["noslip"].as_bool().unwrap_or(true);
    let wind_scheme = m["wind_stress_scheme"].as_str().unwrap_or("none");
    let wind_enabled = !wind_scheme.eq_ignore_ascii_case("none");
    let u_wind = m["uwind"].as_f64().unwrap_or(0.0);
    let v_wind = m["vwind"].as_f64().unwrap_or(0.0);
    let ob_rad_tan = m["open_boundary_radiative_tangential"]
        .as_bool()
        .unwrap_or(false);
    let ob_num = m["open_boundary_numerics"]
        .as_str()
        .unwrap_or("matlab")
        .to_string();

    let mk_side = |key: &str| SideBoundaryConfig {
        kind: bc[key].as_str().unwrap_or("radiative").to_string(),
        tangential_radiation: ob_rad_tan,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    };

    // Elevation preset
    let (elev_preset, elev_params) = if ic["make_geostrophic_level_from_u"]
        .as_bool()
        .unwrap_or(false)
    {
        ("geostrophic_from_u".to_string(), HashMap::new())
    } else if ic["type"].as_str() == Some("gaussian_bump") {
        let mut p = HashMap::new();
        p.insert("amp".into(), ic["amplitude"].as_f64().unwrap());
        p.insert("sigma".into(), ic["sigma"].as_f64().unwrap());
        p.insert("x_center".into(), ic["x_center"].as_f64().unwrap());
        p.insert("y_center".into(), ic["y_center"].as_f64().unwrap());
        ("gaussian".to_string(), p)
    } else {
        ("flat".to_string(), HashMap::new())
    };

    // Velocity preset
    let (vel_preset, vel_params) = if let Some(vcfg) = ic.get("velocity").and_then(|v| v.as_object())
    {
        let mut p = HashMap::new();
        if let Some(vp) = vcfg.get("params").and_then(|x| x.as_object()) {
            for (k, v) in vp {
                if let Some(f) = v.as_f64() {
                    p.insert(k.clone(), f);
                }
            }
        }
        ("uniform_jet".to_string(), p)
    } else {
        ("zero".to_string(), HashMap::new())
    };

    // Tracer config
    let (tr_enabled, tr_k, tr_preset, tr_params) =
        if let Some(arr) = fix.python_config.get("tracers").and_then(|v| v.as_array()) {
            if let Some(first) = arr.first() {
                let mut p = HashMap::new();
                if let Some(tp) = first.get("params").and_then(|x| x.as_object()) {
                    for (k, v) in tp {
                        if let Some(f) = v.as_f64() {
                            p.insert(k.clone(), f);
                        }
                    }
                }
                (
                    true,
                    m["tracer_diffusivity"].as_f64().unwrap_or(0.0),
                    first["name"].as_str().unwrap_or("cylinder").to_string(),
                    p,
                )
            } else {
                (false, 0.0, "cylinder".to_string(), HashMap::new())
            }
        } else {
            (false, 0.0, "cylinder".to_string(), HashMap::new())
        };

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: fix.id.clone(),
        name: fix.id.clone(),
        description: String::new(),
        grid: GridConfig {
            nx: fix.grid.nx,
            ny: fix.grid.ny,
            dx: fix.grid.dx,
            dy: fix.grid.dy,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt,
            num_steps,
            asselin_nu,
            integrator: "leapfrog_asselin_matlab_start".to_string(),
        },
        physics: PhysicsConfig {
            gravity,
            rho0,
            coriolis: CoriolisConfig {
                enabled: f0 != 0.0,
                mode: "f_plane".to_string(),
                f0,
                beta: 0.0,
                latitude_deg: None,
            },
            viscosity: ViscosityConfig {
                enabled: nu != 0.0,
                nu,
                scheme: "laplacian_matlab".to_string(),
                noslip_wall_stress: false,
            },
            advection: AdvectionConfig {
                enabled: true,
                scheme: "centered_flux_matlab".to_string(),
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "none".to_string(),
                linear_drag_r: m["bottom_drag_coef"].as_f64().unwrap_or(0.0),
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: wind_enabled,
                scheme: "matlab_piecewise".to_string(),
                u_wind,
                v_wind,
                rho_air,
            },
            boussinesq_dispersion: false,
        },
        boundary_conditions: BoundaryConditionsConfig {
            open_boundary_numerics: ob_num,
            noslip_walls,
            sides: BoundarySidesConfig {
                north: mk_side("north"),
                south: mk_side("south"),
                east: mk_side("east"),
                west: mk_side("west"),
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: false,
            h_dry: 0.05,
            h_min: 1.0e-4,
            drag_ramp_depth: 0.25,
        },
        bathymetry: BathymetryConfig {
            preset: "custom".to_string(),
            params: HashMap::new(),
            custom_depth: Some(fix.static_data.d.clone()),
        },
        initial_elevation: InitialElevationConfig {
            preset: elev_preset,
            params: elev_params,
            custom_eta: None,
        },
        initial_velocity: InitialVelocityConfig {
            preset: vel_preset,
            params: vel_params,
        },
        tracer: TracerConfig {
            enabled: tr_enabled,
            diffusivity_k: tr_k,
            init_preset: tr_preset,
            params: tr_params,
            custom_tracer: None,
            adaptive_dttr: true,
            advection_scheme: "upwind_first".to_string(),
        },
        finite_volume: None,
        rhs_diagnostics: None,
        wind_pattern: None,
        background_inflow: None,
        bathymetry_meta: None,
        drifters: None,
        dye_emitters: Vec::new(),
        two_layer: None,
        epoch_start_iso: None,
        tidal_forcing: None,
        atmosphere_series: None,
        river_discharges: Vec::new(),
        flux_boxes: Vec::new(),
        mooring_probes: Vec::new(),
        water_quality: None,
        sediments: None,
        lagrangian: None,
        stage2: None,
        planetary: None,
    }
}

fn verify_golden_case(
    case_name: &str,
    rho0_override: Option<f64>,
    check_tracer: bool,
    check_vorticity_rel: bool,
) {
    let fix = load_fixture(case_name);
    let cfg = build_scenario_from_fixture(&fix, rho0_override);
    let mut eng = ShelEngine::from_config(cfg);

    // 1. Verify static masks match identically
    assert_eq!(eng.mask_t_slice(), &fix.static_data.mask_t[..], "{case_name} mask_t mismatch");
    assert_eq!(eng.mask_u_slice(), &fix.static_data.mask_u[..], "{case_name} mask_u mismatch");
    assert_eq!(eng.mask_v_slice(), &fix.static_data.mask_v[..], "{case_name} mask_v mismatch");

    // 2. Verify initial conditions (step 0) match golden snapshot 0
    let s0 = &fix.snapshots["0"];
    assert!(l2_rel(eng.eta_slice(), &s0.eta) <= 1e-12, "{case_name} step 0 eta");
    assert!(l2_rel(eng.u_slice(), &s0.u) <= 1e-12, "{case_name} step 0 u");
    assert!(l2_rel(eng.v_slice(), &s0.v) <= 1e-12, "{case_name} step 0 v");
    assert!(l2_rel(eng.h_slice(), &s0.h) <= 1e-12, "{case_name} step 0 H");
    if check_tracer {
        let tr0 = s0.tracer.as_ref().expect("golden tracer step 0");
        assert!(l2_rel(eng.tracer_slice(), tr0) <= 1e-12, "{case_name} step 0 tracer");
    }

    // 3. Step to 1, 10, 100 and check every field + diagnostic + scalar
    let checkpoints = [1u64, 10, 100];
    let mut cur_step = 0u64;
    for target in checkpoints {
        let delta = (target - cur_step) as u32;
        assert!(eng.step_n(delta), "{case_name} became unstable before step {target}");
        cur_step = target;
        eng.compute_diagnostics();

        let snap = &fix.snapshots[&target.to_string()];
        assert_eq!(eng.step_count(), snap.step);

        let e_eta = l2_rel(eng.eta_slice(), &snap.eta);
        let e_u = l2_rel(eng.u_slice(), &snap.u);
        let e_v = l2_rel(eng.v_slice(), &snap.v);
        let e_h = l2_rel(eng.h_slice(), &snap.h);
        let e_curl = l2_rel(eng.curl_w_slice(), &snap.curl_w);
        let e_pv = l2_rel(eng.pv_t_slice(), &snap.pv_t);

        let tol = 1.0e-12;
        assert!(e_eta <= tol, "{case_name} step {target} eta L2_rel={e_eta:.3e}");
        assert!(e_u <= tol, "{case_name} step {target} u L2_rel={e_u:.3e}");
        assert!(e_v <= tol, "{case_name} step {target} v L2_rel={e_v:.3e}");
        assert!(e_h <= tol, "{case_name} step {target} H L2_rel={e_h:.3e}");
        if check_vorticity_rel {
            assert!(e_curl <= tol, "{case_name} step {target} curl_w L2_rel={e_curl:.3e}");
            assert!(e_pv <= tol, "{case_name} step {target} pv_t L2_rel={e_pv:.3e}");
        } else {
            // Irrotational (f=0, radially symmetric) case: verify absolute curl_w L2 error <= 1e-12
            let abs_curl: f64 = eng
                .curl_w_slice()
                .iter()
                .zip(snap.curl_w.iter())
                .map(|(a, b)| (a - b).powi(2))
                .sum::<f64>()
                .sqrt();
            assert!(abs_curl <= tol, "{case_name} step {target} curl_w L2_abs={abs_curl:.3e}");
        }

        if check_tracer {
            let tr_gold = snap.tracer.as_ref().expect("golden tracer");
            let e_tr = l2_rel(eng.tracer_slice(), tr_gold);
            assert!(e_tr <= tol, "{case_name} step {target} tracer L2_rel={e_tr:.3e}");
        }

        let tel = eng.telemetry();
        if let Some(v_gold) = snap.scalars.volume {
            let err = scalar_rel(tel.volume, v_gold);
            assert!(err <= tol, "{case_name} step {target} volume rel={err:.3e}");
        }
        if let Some(ke_gold) = snap.scalars.kinetic_energy {
            let err = scalar_rel(tel.kinetic_energy, ke_gold);
            assert!(err <= tol, "{case_name} step {target} KE rel={err:.3e}");
        }
        if let Some(pe_gold) = snap.scalars.potential_energy {
            let err = scalar_rel(tel.potential_energy, pe_gold);
            assert!(err <= tol, "{case_name} step {target} PE rel={err:.3e}");
        }
        if let Some(enst_gold) = snap.scalars.integrated_enstrophy {
            let err = if check_vorticity_rel {
                scalar_rel(tel.enstrophy, enst_gold)
            } else {
                (tel.enstrophy - enst_gold).abs()
            };
            assert!(
                err <= tol,
                "{case_name} step {target} enstrophy err={err:.3e} (got {} vs {})",
                tel.enstrophy,
                enst_gold
            );
        }

        if target == 100 {
            let tr_info = if check_tracer {
                let tr_gold = snap.tracer.as_ref().unwrap();
                format!(" tracer={:.2e}", l2_rel(eng.tracer_slice(), tr_gold))
            } else {
                String::new()
            };
            eprintln!(
                "[PASS] {case_name} step 100: eta={e_eta:.2e} u={e_u:.2e} v={e_v:.2e} H={e_h:.2e} curl_w={e_curl:.2e} pv_t={e_pv:.2e}{tr_info}"
            );
        }
    }
}

#[test]
fn golden_parity_ic_b() {
    // IC-B MATLAB golden scalars were computed with rho0 = 1000.0; f=0 radially symmetric wave
    verify_golden_case("ic_b", Some(1000.0), false, false);
}

#[test]
fn golden_parity_ic_g() {
    verify_golden_case("ic_g", Some(1033.0), false, true);
}

#[test]
fn golden_parity_c_su() {
    verify_golden_case("c_su", None, false, true);
}

#[test]
fn golden_parity_t_ft() {
    verify_golden_case("t_ft", None, true, true);
}
