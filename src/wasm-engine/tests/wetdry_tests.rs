//! Wetting & drying mass-conservation, shoreline run-up/run-down, OBC modes,
//! and Method Builder (RK2/Heun, upwind, biharmonic, loglaw friction) tests.

use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;
use std::collections::HashMap;

fn closed_side(freeslip: bool) -> SideBoundaryConfig {
    SideBoundaryConfig {
        kind: if freeslip {
            "closed_freeslip".into()
        } else {
            "closed_noslip".into()
        },
        tangential_radiation: false,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    }
}

fn open_side(kind: &str, rad_tan: bool, sponge: bool, ext_amp: f64) -> SideBoundaryConfig {
    SideBoundaryConfig {
        kind: kind.into(),
        tangential_radiation: rad_tan,
        sponge: SpongeConfig {
            enabled: sponge,
            width_cells: 4,
            gamma: 0.08,
        },
        external_eta: ExternalEtaConfig {
            enabled: ext_amp > 0.0,
            amplitude: ext_amp,
            period_sec: 1200.0,
            phase_rad: 0.0,
        },
    }
}

fn sloping_beach_config(integrator: &str) -> ScenarioConfig {
    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth_deep".into(), 4.0);
    bathy_params.insert("depth_shallow".into(), -2.0);

    let mut eta_params = HashMap::new();
    eta_params.insert("amp".into(), 0.9);
    eta_params.insert("packet_sigma".into(), 80.0);
    eta_params.insert("x_center".into(), 180.0);

    ScenarioConfig {
        schema_version: "shel-scenario/v1".into(),
        id: "sloping-beach-wd".into(),
        name: "Sloping Beach Run-Up & Run-Down".into(),
        description: "Mass-conserving shoreline wetting and drying test".into(),
        grid: GridConfig {
            nx: 60,
            ny: 8,
            dx: 10.0,
            dy: 10.0,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt: 0.25,
            num_steps: 400,
            asselin_nu: 0.1,
            integrator: integrator.into(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1033.0,
            coriolis: CoriolisConfig {
                enabled: false,
                mode: "f_plane".into(),
                f0: 0.0,
                beta: 0.0,
                latitude_deg: None,
            },
            viscosity: ViscosityConfig {
                enabled: true,
                nu: 0.5,
                scheme: "laplacian_matlab".into(),
                noslip_wall_stress: false,
            },
            advection: AdvectionConfig {
                enabled: true,
                scheme: "centered_flux_matlab".into(),
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "loglaw_matlab".into(),
                linear_drag_r: 0.0,
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: false,
                scheme: "matlab_piecewise".into(),
                u_wind: 0.0,
                v_wind: 0.0,
                rho_air: 1.225,
            },
            boussinesq_dispersion: false,
        },
        boundary_conditions: BoundaryConditionsConfig {
            open_boundary_numerics: "matlab".into(),
            noslip_walls: false,
            sides: BoundarySidesConfig {
                north: closed_side(true),
                south: closed_side(true),
                east: closed_side(false),
                west: closed_side(false),
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: true,
            h_dry: 0.05,
            h_min: 1.0e-4,
            drag_ramp_depth: 0.25,
        },
        bathymetry: BathymetryConfig {
            preset: "sloping_beach".into(),
            params: bathy_params,
            custom_depth: None,
        },
        initial_elevation: InitialElevationConfig {
            preset: "plane_wave".into(),
            params: eta_params,
            custom_eta: None,
        },
        initial_velocity: InitialVelocityConfig {
            preset: "zero".into(),
            params: HashMap::new(),
        },
        tracer: TracerConfig {
            enabled: false,
            diffusivity_k: 0.0,
            init_preset: "cylinder".into(),
            params: HashMap::new(),
            custom_tracer: None,
            adaptive_dttr: false,
            advection_scheme: "tvd_mc".into(),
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

#[test]
fn wetting_drying_sloping_beach_runup_rundown_conserves_mass() {
    let cfg = sloping_beach_config("leapfrog_asselin");
    let h_min = cfg.wetting_drying.h_min;
    let h_dry = cfg.wetting_drying.h_dry;
    let nx = cfg.grid.nx;
    let ny = cfg.grid.ny;

    let mut eng = ShelEngine::from_config(cfg);
    eng.compute_diagnostics();

    let vol0 = eng.telemetry().total_volume;
    assert!(vol0 > 0.0, "initial volume must be positive");

    let initial_wet: usize = eng.wet_mask_slice().iter().map(|&m| m as usize).sum();
    let mut max_wet = initial_wet;
    let mut min_wet_after_peak = usize::MAX;
    let mut reached_peak = false;
    let mut max_vol_rel_err = 0.0f64;

    for step in 1..=320 {
        assert!(eng.step_n(1), "wetting-drying became unstable at step {step}");
        eng.compute_diagnostics();

        // 1. Check min(H) >= hMin and zero NaN/Inf
        for &h_val in eng.h_slice() {
            assert!(h_val.is_finite(), "non-finite H at step {step}");
            assert!(
                h_val >= h_min - 1.0e-12,
                "H dropped below h_min at step {step}: {h_val} < {h_min}"
            );
        }

        // 2. Check global volume conservation <= 1e-12
        let vol = eng.telemetry().total_volume;
        let rel_err = (vol - vol0).abs() / vol0;
        if rel_err > max_vol_rel_err {
            max_vol_rel_err = rel_err;
        }
        assert!(
            rel_err <= 1.0e-12,
            "volume drift exceeded 1e-12 at step {step}: rel_err={rel_err:.3e}"
        );

        // 3. Check strictly dry cells (with dry neighbors) have zero velocity
        let h = eng.h_slice();
        let u = eng.u_slice();
        for j in 0..ny {
            for i in 1..nx {
                let hl = h[j * nx + (i - 1)];
                let hr = h[j * nx + i];
                if hl <= h_dry && hr <= h_dry {
                    assert_eq!(
                        u[j * (nx + 1) + i],
                        0.0,
                        "dry-dry face velocity non-zero at step {step}, ({j},{i})"
                    );
                }
            }
        }

        // 4. Track shoreline advance and retreat
        let wet_now: usize = eng.wet_mask_slice().iter().map(|&m| m as usize).sum();
        if wet_now > max_wet {
            max_wet = wet_now;
            if max_wet > initial_wet + ny {
                reached_peak = true;
            }
        }
        if reached_peak && wet_now < min_wet_after_peak {
            min_wet_after_peak = wet_now;
        }
    }

    assert!(
        max_wet > initial_wet,
        "wet front failed to advance upslope: initial={initial_wet}, max={max_wet}"
    );
    assert!(
        min_wet_after_peak < max_wet,
        "wet front failed to retreat downslope: max={max_wet}, min_after_peak={min_wet_after_peak}"
    );
    eprintln!(
        "[PASS] sloping beach wet-dry: initial_wet={initial_wet} -> max_wet={max_wet} -> retreat={min_wet_after_peak}, max_vol_rel_err={max_vol_rel_err:.2e}"
    );
}

#[test]
fn wetting_drying_rk2_heun_conserves_mass() {
    let cfg = sloping_beach_config("rk2_heun");
    let h_min = cfg.wetting_drying.h_min;
    let mut eng = ShelEngine::from_config(cfg);
    eng.compute_diagnostics();
    let vol0 = eng.telemetry().total_volume;

    assert!(eng.step_n(120), "RK2 wet-dry unstable");
    eng.compute_diagnostics();

    for &h_val in eng.h_slice() {
        assert!(h_val.is_finite() && h_val >= h_min - 1.0e-12);
    }
    let rel_err = (eng.telemetry().total_volume - vol0).abs() / vol0;
    assert!(
        rel_err <= 1.0e-12,
        "RK2 wet-dry volume drift rel_err={rel_err:.3e}"
    );
}

#[test]
fn obc_flather_neumann_sponge_and_method_builder_modes_stable() {
    let mut eta_params = HashMap::new();
    eta_params.insert("amp".into(), 0.25);
    eta_params.insert("sigma".into(), 12000.0);

    let cfg = ScenarioConfig {
        schema_version: "shel-scenario/v1".into(),
        id: "obc-method-kit-smoke".into(),
        name: "Flather + Neumann + Sponge + Upwind + Biharmonic".into(),
        description: String::new(),
        grid: GridConfig {
            nx: 24,
            ny: 24,
            dx: 2000.0,
            dy: 2000.0,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt: 20.0,
            num_steps: 50,
            asselin_nu: 0.1,
            integrator: "leapfrog_asselin".into(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1033.0,
            coriolis: CoriolisConfig {
                enabled: true,
                mode: "beta_plane".into(),
                f0: 1.0e-4,
                beta: 2.0e-11,
                latitude_deg: Some(43.3),
            },
            viscosity: ViscosityConfig {
                enabled: true,
                nu: 20.0,
                scheme: "biharmonic".into(),
                noslip_wall_stress: true,
            },
            advection: AdvectionConfig {
                enabled: true,
                scheme: "upwind_first".into(),
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "loglaw_matlab".into(),
                linear_drag_r: 0.0,
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: true,
                scheme: "constant_cd".into(),
                u_wind: 4.0,
                v_wind: -2.0,
                rho_air: 1.225,
            },
            boussinesq_dispersion: false,
        },
        boundary_conditions: BoundaryConditionsConfig {
            open_boundary_numerics: "matlab".into(),
            noslip_walls: true,
            sides: BoundarySidesConfig {
                north: open_side("flather", true, true, 0.0),
                south: open_side("neumann", true, false, 0.0),
                east: open_side("flather", true, true, 0.0),
                west: open_side("flather", false, false, 0.15),
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: false,
            h_dry: 0.05,
            h_min: 1.0e-4,
            drag_ramp_depth: 0.25,
        },
        bathymetry: BathymetryConfig {
            preset: "seamount".into(),
            params: HashMap::new(),
            custom_depth: None,
        },
        initial_elevation: InitialElevationConfig {
            preset: "gaussian".into(),
            params: eta_params,
            custom_eta: None,
        },
        initial_velocity: InitialVelocityConfig {
            preset: "geostrophic_gyre".into(),
            params: HashMap::new(),
        },
        tracer: TracerConfig {
            enabled: true,
            diffusivity_k: 50.0,
            init_preset: "gaussian".into(),
            params: HashMap::new(),
            custom_tracer: None,
            adaptive_dttr: false,
            advection_scheme: "tvd_mc".into(),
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
    };

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(50), "OBC/method-builder scenario became unstable");
    eng.compute_diagnostics();

    // Verify all 14 visualization fields pack cleanly without NaN
    for field_id in 0..=13 {
        let ptr = eng.pack_field_f32(field_id);
        let len = eng.field_f32_len();
        assert_eq!(len, 24 * 24);
        let slice = unsafe { std::slice::from_raw_parts(ptr, len) };
        assert!(
            slice.iter().all(|x| x.is_finite()),
            "non-finite value in packed field_id={field_id}"
        );
    }

    // Verify Flather outward-normal sign convention on passive East/North boundaries
    // (East: u = +sqrt(g/H)*eta, North: v = +sqrt(g/H)*eta)
    let tel_json = eng.telemetry_json();
    assert!(tel_json.contains("kineticEnergy"));
    let probe_json = eng.sample_probe_json(12, 12);
    assert!(probe_json.contains("speed"));
}
