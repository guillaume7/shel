//! Stage 1 MOHID Forcings & Flux Boxes Headless Verification Suite (Wave 5B, Epic E5.1).
//!
//! Tier 1–3 headless tests covering:
//! 1. Multi-constituent tidal harmonics (M2 + S2 + K1) + ADI Flather open-boundary response
//! 2. Piecewise-linear tidal time series interpolation & clamping + OBC response
//! 3. Atmospheric barometric pressure + hydrostatic inverted barometer equilibrium
//! 4. Time-varying atmospheric wind series setup & mass conservation
//! 5. River discharges (slow-start ramp, outflow, exact volume balance across ADI/RK2/Leapfrog, tracer dilution)
//! 6. Polygon flux boxes (rasterization, inter-box antisymmetry, discrete divergence theorem)
//! 7. Batch mooring probes & zero-heap-overhead check when disabled

mod common;

use common::{assert_all_finite, assert_mass_conserved, minimal_basin_config, total_water_volume};
use serde_json::Value;
use shel_wasm_engine::atmosphere::{
    inverted_barometer_eta, sample_pressure_pa, sample_wind_ms,
};
use shel_wasm_engine::config::{
    AtmosphereSeriesConfig, ExternalEtaConfig, FluxBoxPolygonConfig, MooringProbeConfig,
    RiverDischargeConfig, SideBoundaryConfig, SpongeConfig, TidalBoundaryForcingConfig,
    TidalConstituentConfig,
};
use shel_wasm_engine::discharges::eval_discharge_flow_m3s;
use shel_wasm_engine::tidal_forcing::{
    eval_tidal_boundary_eta, standard_constituent_omega_rad_s,
};
use shel_wasm_engine::ShelEngine;

fn open_flather_side() -> SideBoundaryConfig {
    SideBoundaryConfig {
        kind: "flather".to_string(),
        tangential_radiation: true,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    }
}

#[test]
fn multi_harmonic_tide_superposition_and_adi_flather_response() {
    let tf = TidalBoundaryForcingConfig {
        mode: "harmonics".to_string(),
        ref_level_m: 0.25,
        constituents: vec![
            TidalConstituentConfig {
                name: "M2".to_string(),
                amplitude_m: 0.80,
                phase_deg: 30.0,
                omega_rad_s: 0.0, // lookup standard M2 speed
            },
            TidalConstituentConfig {
                name: "S2".to_string(),
                amplitude_m: 0.30,
                phase_deg: 75.0,
                omega_rad_s: 0.0,
            },
            TidalConstituentConfig {
                name: "K1".to_string(),
                amplitude_m: 0.20,
                phase_deg: 120.0,
                omega_rad_s: 0.0,
            },
        ],
        series_times_sec: Vec::new(),
        series_eta_m: Vec::new(),
        edges: vec!["west".to_string()],
    };

    // Analytical synthesis verification at multiple phases
    for &t in &[0.0_f64, 1800.0, 14_400.0, 44_714.0] {
        let got = eval_tidal_boundary_eta(&tf, t);
        let expected = 0.25
            + 0.80 * (standard_constituent_omega_rad_s("M2").unwrap() * t - 30.0_f64.to_radians()).cos()
            + 0.30 * (standard_constituent_omega_rad_s("S2").unwrap() * t - 75.0_f64.to_radians()).cos()
            + 0.20 * (standard_constituent_omega_rad_s("K1").unwrap() * t - 120.0_f64.to_radians()).cos();
        assert!(
            (got - expected).abs() <= 1.0e-14,
            "harmonic synthesis mismatch at t={t}: got={got}, expected={expected}"
        );
    }

    // Drive embayment open on West with ADI at CFL > 3 (c = sqrt(9.81*25) = 15.66 m/s, dx=500, dt=120 -> CFL=3.76)
    let mut cfg = minimal_basin_config(16, 4, 500.0, 500.0, 120.0, 150, 25.0, "semi_implicit_adi");
    cfg.boundary_conditions.sides.west = open_flather_side();
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 1.0e-3;
    cfg.tidal_forcing = Some(tf.clone());

    let mut eng = ShelEngine::from_config(cfg);
    let mut min_eta = f64::INFINITY;
    let mut max_eta = f64::NEG_INFINITY;
    for _ in 0..150 {
        assert!(eng.step_n(1), "ADI multi-harmonic tidal forcing became unstable");
        let e_mid = eng.eta_slice()[4];
        min_eta = min_eta.min(e_mid);
        max_eta = max_eta.max(e_mid);
    }
    assert_all_finite(eng.eta_slice(), "eta");
    assert_all_finite(eng.u_slice(), "u");
    assert!(
        max_eta - min_eta > 1.2,
        "interior tidal range too small: [{min_eta}, {max_eta}]"
    );
    assert!(
        max_eta < 2.2 && min_eta > -1.7,
        "unexpected tidal amplification overshoot: [{min_eta}, {max_eta}]"
    );
}

#[test]
fn timeseries_tide_interpolation_clamping_and_obc() {
    let tf = TidalBoundaryForcingConfig {
        mode: "timeseries".to_string(),
        ref_level_m: 0.10,
        constituents: Vec::new(),
        series_times_sec: vec![0.0, 100.0, 300.0],
        series_eta_m: vec![0.0, 0.40, 0.20],
        edges: vec!["west".to_string()],
    };

    assert!((eval_tidal_boundary_eta(&tf, -50.0) - 0.10).abs() <= 1.0e-14);
    assert!((eval_tidal_boundary_eta(&tf, 50.0) - 0.30).abs() <= 1.0e-14);
    assert!((eval_tidal_boundary_eta(&tf, 200.0) - 0.40).abs() <= 1.0e-14);
    assert!((eval_tidal_boundary_eta(&tf, 500.0) - 0.30).abs() <= 1.0e-14);

    // Drive Leapfrog open West channel and verify interior level tracks the 0.30 m target
    let mut cfg = minimal_basin_config(12, 4, 500.0, 500.0, 5.0, 200, 20.0, "leapfrog_asselin");
    cfg.boundary_conditions.sides.west = open_flather_side();
    cfg.tidal_forcing = Some(tf);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(200), "Leapfrog time-series tide unstable");
    let e_in = eng.eta_slice()[1 * 12 + 3];
    assert!(
        e_in > 0.15 && e_in < 0.55,
        "interior elevation did not respond to boundary series: e_in={e_in}"
    );
}

#[test]
fn inverted_barometer_hydrostatic_equilibrium() {
    let mut cfg = minimal_basin_config(16, 4, 1000.0, 1000.0, 100.0, 180, 20.0, "semi_implicit_adi");
    cfg.boundary_conditions.sides.west = open_flather_side();
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 5.0e-3;
    cfg.atmosphere_series = Some(AtmosphereSeriesConfig {
        times_sec: vec![0.0, 3600.0],
        u_wind_ms: vec![0.0, 0.0],
        v_wind_ms: vec![0.0, 0.0],
        pressure_pa: Some(vec![99_325.0, 99_325.0]), // -2000 Pa low-pressure anomaly
        inverted_barometer: true,
        ref_pressure_pa: 101_325.0,
    });

    let atm = cfg.atmosphere_series.as_ref().unwrap();
    let p_sample = sample_pressure_pa(atm, 1000.0).unwrap();
    let expected_eta = inverted_barometer_eta(p_sample, 101_325.0, cfg.physics.rho0, cfg.physics.gravity);
    assert!(
        (expected_eta - 2000.0 / (1033.0 * 9.81)).abs() <= 1.0e-14,
        "exact inverted barometer formula mismatch: {expected_eta}"
    );

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(200), "ADI inverted barometer unstable");
    assert_all_finite(eng.eta_slice(), "eta");

    // Mean interior water level must equilibrate to Delta eta_IB within 1%
    let mean_eta: f64 = eng.eta_slice().iter().sum::<f64>() / (eng.eta_slice().len() as f64);
    let rel_err = (mean_eta - expected_eta).abs() / expected_eta;
    assert!(
        rel_err < 0.01,
        "inverted barometer equilibrium mismatch: mean_eta={mean_eta:.6}, expected={expected_eta:.6}, rel_err={rel_err:.4}"
    );
}

#[test]
fn atmosphere_timeseries_wind_setup() {
    for integrator in ["semi_implicit_adi", "rk2_heun"] {
        let mut cfg = minimal_basin_config(16, 4, 1000.0, 1000.0, 20.0, 180, 20.0, integrator);
        cfg.atmosphere_series = Some(AtmosphereSeriesConfig {
            times_sec: vec![0.0, 1800.0],
            u_wind_ms: vec![0.0, 15.0],
            v_wind_ms: vec![0.0, 0.0],
            pressure_pa: None,
            inverted_barometer: false,
            ref_pressure_pa: 101_325.0,
        });

        let (uw_mid, vw_mid) = sample_wind_ms(cfg.atmosphere_series.as_ref().unwrap(), 900.0);
        assert!((uw_mid - 7.5).abs() <= 1.0e-14 && vw_mid.abs() <= 1.0e-14);

        let mut eng = ShelEngine::from_config(cfg);
        let v0 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), 1000.0, 1000.0);
        assert!(eng.step_n(180), "{integrator} time-varying wind unstable");
        let v1 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), 1000.0, 1000.0);
        assert_mass_conserved(v0, v1, 1.0e-12);

        let eta_west = eng.eta_slice()[1 * 16 + 1];
        let eta_east = eng.eta_slice()[1 * 16 + 14];
        assert!(
            eta_east > eta_west + 1.0e-3,
            "{integrator} downwind setup missing: eta_east={eta_east}, eta_west={eta_west}"
        );
    }
}

#[test]
fn river_discharge_exact_volume_balance_and_tracer_mixing() {
    let river = RiverDischargeConfig {
        id: "riv-1".to_string(),
        name: "Test River".to_string(),
        ix: 2,
        iy: 4,
        slow_start_sec: 600.0,
        is_outflow: false,
        times_sec: vec![0.0, 3600.0],
        flow_m3_s: vec![500.0, 500.0],
        tracer_conc: Some(vec![0.0, 0.0]), // freshwater diluting 35 PSU ocean
        wq_loads: None,
    };

    // Verify ramp curve and outflow sign flip
    assert!((eval_discharge_flow_m3s(&river, 0.0) - 0.0).abs() <= 1.0e-14);
    assert!((eval_discharge_flow_m3s(&river, 300.0) - 250.0).abs() <= 1.0e-14);
    assert!((eval_discharge_flow_m3s(&river, 1200.0) - 500.0).abs() <= 1.0e-14);
    let mut intake = river.clone();
    intake.is_outflow = true;
    assert!((eval_discharge_flow_m3s(&intake, 1200.0) + 500.0).abs() <= 1.0e-14);

    // Exact integral of 500 m^3/s ramped over [0, 600] then constant over [600, 1200]:
    // 0.5 * 500 * 600 + 500 * 600 = 150,000 + 300,000 = 450,000 m^3.
    let expected_added_vol = 450_000.0;

    for (integrator, dt, steps) in [
        ("semi_implicit_adi", 40.0_f64, 30u32),
        ("rk2_heun", 10.0_f64, 120u32),
    ] {
        let mut cfg = minimal_basin_config(20, 8, 1000.0, 1000.0, dt, steps as u64, 20.0, integrator);
        cfg.tracer.enabled = true;
        cfg.tracer.init_preset = "custom".to_string();
        cfg.tracer.custom_tracer = Some(vec![35.0; 20 * 8]);
        cfg.tracer.diffusivity_k = 10.0;
        cfg.river_discharges = vec![river.clone()];

        let mut eng = ShelEngine::from_config(cfg);
        let v0 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), 1000.0, 1000.0);
        assert!(eng.step_n(steps), "{integrator} river inflow failed");
        let v1 = total_water_volume(eng.h_slice(), eng.mask_t_slice(), 1000.0, 1000.0);

        let dv_err = ((v1 - v0) - expected_added_vol).abs() / v0;
        assert!(
            dv_err <= 1.0e-12,
            "{integrator} river volume error too high: dv={}, expected={expected_added_vol}, rel={dv_err:.3e}",
            v1 - v0
        );

        // River mouth must be diluted (< 35.0 PSU), finite, non-negative, and bounded
        // (note: SHEL's single-H `tracer.rs` advection has O(dh/H) ~ 1e-4 compressive drift
        // when sea level rises; full continuity-coupled multi-tracer closure arrives in E6.0).
        let tr = eng.tracer_slice();
        let c_mouth = tr[4 * 20 + 2];
        assert!(
            c_mouth < 34.99 && c_mouth >= 0.0,
            "{integrator} river mouth salinity did not dilute cleanly: c_mouth={c_mouth}"
        );
        for &c in tr {
            assert!(
                c.is_finite() && c >= -1.0e-12 && c <= 35.05,
                "tracer out of bounds: {c}"
            );
        }
    }

    // Leapfrog steady inflow & outflow checks (allow initial Robert-Asselin mode decay)
    let const_in = RiverDischargeConfig {
        id: "riv-const".to_string(),
        name: "Const".to_string(),
        ix: 5,
        iy: 4,
        slow_start_sec: 0.0,
        is_outflow: false,
        times_sec: vec![0.0, 3600.0],
        flow_m3_s: vec![500.0, 500.0],
        tracer_conc: None,
        wq_loads: None,
    };
    let mut cfg_lf = minimal_basin_config(16, 8, 1000.0, 1000.0, 10.0, 120, 20.0, "leapfrog_asselin");
    cfg_lf.river_discharges = vec![const_in.clone()];
    let mut eng_lf = ShelEngine::from_config(cfg_lf);
    assert!(eng_lf.step_n(100));
    let v_a = total_water_volume(eng_lf.h_slice(), eng_lf.mask_t_slice(), 1000.0, 1000.0);
    assert!(eng_lf.step_n(20));
    let v_b = total_water_volume(eng_lf.h_slice(), eng_lf.mask_t_slice(), 1000.0, 1000.0);
    let rate = (v_b - v_a) / (20.0 * 10.0);
    assert!(
        (rate - 500.0).abs() / 500.0 <= 1.0e-4,
        "leapfrog steady inflow rate mismatch: rate={rate}, expected=500"
    );

    // Outflow intake sign check in ADI (`V(T) = V0 - 500 * T`)
    let mut cfg_out = minimal_basin_config(16, 8, 1000.0, 1000.0, 20.0, 10, 20.0, "semi_implicit_adi");
    cfg_out.river_discharges = vec![RiverDischargeConfig {
        is_outflow: true,
        ..const_in
    }];
    let mut eng_out = ShelEngine::from_config(cfg_out);
    let v0_out = total_water_volume(eng_out.h_slice(), eng_out.mask_t_slice(), 1000.0, 1000.0);
    assert!(eng_out.step_n(10));
    let v1_out = total_water_volume(eng_out.h_slice(), eng_out.mask_t_slice(), 1000.0, 1000.0);
    let dv_out_err = ((v1_out - v0_out) + 500.0 * 200.0).abs() / v0_out;
    assert!(dv_out_err <= 1.0e-12, "ADI outflow intake mass error={dv_out_err:.3e}");
}

#[test]
fn flux_boxes_polygon_rasterization_and_divergence_theorem() {
    let nx = 20usize;
    let ny = 8usize;
    let mut cfg = minimal_basin_config(nx, ny, 500.0, 500.0, 20.0, 40, 20.0, "semi_implicit_adi");
    cfg.initial_elevation.preset = "custom".to_string();
    let mut eta0 = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let x_norm = (i as f64 + 0.5) / (nx as f64);
            eta0[j * nx + i] = 0.20 * (std::f64::consts::PI * x_norm).cos();
        }
    }
    cfg.initial_elevation.custom_eta = Some(eta0);
    cfg.tracer.enabled = true;
    cfg.tracer.init_preset = "custom".to_string();
    cfg.tracer.custom_tracer = Some(vec![10.0; nx * ny]);

    // Domain spans x in [0, 10000], y in [0, 4000]
    cfg.flux_boxes = vec![
        FluxBoxPolygonConfig {
            id: 1,
            name: "West Half".to_string(),
            vertices_xy: vec![[0.0, 0.0], [5000.0, 0.0], [5000.0, 4000.0], [0.0, 4000.0]],
        },
        FluxBoxPolygonConfig {
            id: 2,
            name: "East Half".to_string(),
            vertices_xy: vec![[5000.0, 0.0], [10_000.0, 0.0], [10_000.0, 4000.0], [5000.0, 4000.0]],
        },
    ];

    let mut eng = ShelEngine::from_config(cfg);
    eng.compute_diagnostics();
    let t0 = eng.flux_boxes_telemetry().expect("flux boxes initialized");
    assert_eq!(t0.boxes.len(), 2);
    assert_eq!(t0.boxes[0].cell_count, 80);
    assert_eq!(t0.boxes[1].cell_count, 80);

    // Advance 5 steps to spin up velocity, then measure discrete divergence theorem over dt = 20 s
    assert!(eng.step_n(5));
    eng.compute_diagnostics();
    let prev = eng.flux_boxes_telemetry().unwrap();
    let q12_prev = prev.interfaces[0].volume_flux_m3_s;
    assert!(
        (prev.boxes[0].net_flux_in_m3_s + prev.boxes[1].net_flux_in_m3_s).abs() <= 1.0e-12,
        "inter-box net fluxes not antisymmetric"
    );
    assert!(
        (prev.boxes[0].net_flux_in_m3_s + q12_prev).abs() <= 1.0e-12,
        "box1 net_flux_in ({}) != -q12 ({})",
        prev.boxes[0].net_flux_in_m3_s,
        -q12_prev
    );

    assert!(eng.step_n(1));
    eng.compute_diagnostics();
    let next = eng.flux_boxes_telemetry().unwrap();
    let q12_next = next.interfaces[0].volume_flux_m3_s;

    let dv1_dt = (next.boxes[0].volume_m3 - prev.boxes[0].volume_m3) / 20.0;
    let q_in_mid = -0.5 * (q12_prev + q12_next);
    let flux_rel = (dv1_dt - q_in_mid).abs() / q_in_mid.abs().max(1.0);
    assert!(
        flux_rel < 0.05 && q_in_mid.abs() > 1.0e3,
        "discrete divergence theorem mismatch: dV1/dt={dv1_dt:.3e}, -q12_mid={q_in_mid:.3e}, rel={flux_rel:.4}"
    );

    // JSON export sanity check
    let raw_json = eng.flux_boxes_telemetry_json();
    let parsed: Value = serde_json::from_str(&raw_json).expect("valid flux boxes telemetry JSON");
    assert_eq!(parsed["boxes"].as_array().unwrap().len(), 2);
    assert_eq!(parsed["interfaces"].as_array().unwrap().len(), 1);
    assert_eq!(parsed["interfaces"][0]["fromBoxId"], 1);
    assert_eq!(parsed["interfaces"][0]["toBoxId"], 2);
}

#[test]
fn mooring_probes_and_zero_overhead_when_disabled() {
    let base_cfg = minimal_basin_config(16, 8, 500.0, 500.0, 10.0, 10, 20.0, "leapfrog_asselin");
    let base_eng = ShelEngine::from_config(base_cfg.clone());
    assert!(base_eng.flux_boxes_state().is_none());
    assert_eq!(base_eng.mooring_probes_json(), "[]");
    let empty_fb_json: Value = serde_json::from_str(&base_eng.flux_boxes_telemetry_json()).unwrap();
    assert_eq!(empty_fb_json["boxes"].as_array().unwrap().len(), 0);
    let baseline_bytes = base_eng.memory_bytes_estimate();

    // Enabling mooringProbes alone allocates 0 extra persistent heap bytes on ShelEngine
    let mut probe_cfg = base_cfg;
    probe_cfg.mooring_probes = vec![
        MooringProbeConfig {
            name: "Buoy-West".to_string(),
            ix: 2,
            iy: 4,
        },
        MooringProbeConfig {
            name: "Buoy-East".to_string(),
            ix: 12,
            iy: 4,
        },
    ];
    let mut probe_eng = ShelEngine::from_config(probe_cfg);
    assert_eq!(probe_eng.memory_bytes_estimate(), baseline_bytes);
    assert!(probe_eng.step_n(5));
    probe_eng.compute_diagnostics();

    let probes: Value = serde_json::from_str(&probe_eng.mooring_probes_json()).unwrap();
    let arr = probes.as_array().unwrap();
    assert_eq!(arr.len(), 2);
    assert_eq!(arr[0]["name"], "Buoy-West");
    assert_eq!(arr[1]["name"], "Buoy-East");

    let single: Value = serde_json::from_str(&probe_eng.sample_probe_json(4, 2)).unwrap();
    assert!(
        (arr[0]["eta"].as_f64().unwrap() - single["eta"].as_f64().unwrap()).abs() <= 1.0e-14
    );
    assert!(
        (arr[0]["h"].as_f64().unwrap() - single["h"].as_f64().unwrap()).abs() <= 1.0e-14
    );
}
