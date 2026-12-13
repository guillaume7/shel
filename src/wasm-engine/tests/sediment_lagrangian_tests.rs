//! Wave 7 (Epic E7.0): Cohesive Sediments, Benthic–Pelagic Coupling & `MOHID-Lagrangian`
//! Verification Suite (Tiers 1–3).
//!
//! Verifies:
//! 1. Exact analytical Krone exponential settling `C(t) = C0 * exp(-ws * t / H)` (`<= 1e-13`)
//!    & exact water + bed sediment mass conservation (`<= 1e-13`) + zero-cost disabled guard
//! 2. Partheniades erosion analytical rate, supply-limited non-negative bed (`M_b >= 0`),
//!    & exact water + bed mass conservation (`<= 1e-13`)
//! 3. Benthic–pelagic coupling with `WaterQualityState`: benthic SOD DO depletion, NH4/PO4
//!    regeneration, hypoxic PO4 enhancement, and local SPM turbidity shading of phyto bloom
//! 4. 3D Brownian random walk ensemble variance `<dx^2> = 2 Kh t`, `<dy^2> = 2 Kh t`,
//!    and reflective vertical bounds `z in [-H, 0]`
//! 5. Surface windage leeway, shoreline beaching stranding, and offshore resuspension
//! 6. Exact 1st-order `T90` decay (`<= 1e-13`) & MOHID `ModuleOil_0D` evaporation + Mackay
//!    emulsification (`<= 1e-12`) + natural dispersion
//! 7. Full `ShelEngine` coupled ADI + Sediments + WaterQuality + Lagrangian oil slick +
//!    `pack_field_f32(80..=84)` & JSON telemetry ABI

mod common;

use std::collections::HashMap;

use common::{assert_all_finite, minimal_basin_config};
use serde_json::Value;
use shel_wasm_engine::config::{
    CoriolisConfig, DriftersConfig, GridConfig, LagrangianConfig, OilWeatheringConfig,
    RiverDischargeConfig, SedimentConfig, WaterQualityConfig,
};
use shel_wasm_engine::drifters::DrifterEnsemble;
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::ShelEngine;

#[test]
fn sed_krone_exponential_settling_exact_analytical_and_mass_conservation() {
    let base_cfg = minimal_basin_config(10, 8, 500.0, 500.0, 600.0, 30, 10.0, "semi_implicit_adi");

    // Zero-cost check when disabled
    let disabled = ShelEngine::from_config(base_cfg.clone());
    assert!(disabled.sediment_state().is_none());
    assert_eq!(disabled.sediment_telemetry_json(), "null");
    let baseline_bytes = disabled.memory_bytes_estimate();

    // Quiescent basin (u=v=0 -> tau_b=0 -> pd=1.0): exact exponential settling C(t) = C0 * exp(-ws*t/H)
    let mut cfg = base_cfg;
    let h0 = 10.0_f64;
    let ws = 1.0e-3_f64; // 1 mm/s
    let c0 = 0.50_f64;
    let mb0 = 2.0_f64;
    let mut sed = SedimentConfig::default();
    sed.enabled = true;
    sed.settling_velocity_ms = ws;
    sed.critical_deposition_pa = 0.15;
    sed.critical_erosion_pa = 0.30;
    sed.initial_spm_kg_m3 = c0;
    sed.initial_bed_mass_kg_m2 = mb0;
    sed.benthic_coupling = false;
    cfg.sediments = Some(sed);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.memory_bytes_estimate() > baseline_bytes);
    let t0 = eng.sediment_telemetry().expect("sediment telemetry active");

    let n_steps = 30u32;
    let dt = 600.0_f64;
    assert!(eng.step_n(n_steps));
    let t1 = eng.sediment_telemetry().unwrap();

    let total_t = (n_steps as f64) * dt;
    let c_exact = c0 * (-ws * total_t / h0).exp();
    let mb_exact = mb0 + h0 * (c0 - c_exact);

    assert!(
        (t1.mean_spm_kg_m3 - c_exact).abs() <= 1.0e-13,
        "Krone settling mismatch: got={}, exact={c_exact}",
        t1.mean_spm_kg_m3
    );
    assert!(
        (t1.mean_bed_mass_kg_m2 - mb_exact).abs() <= 1.0e-13,
        "Deposited bed mass mismatch: got={}, exact={mb_exact}",
        t1.mean_bed_mass_kg_m2
    );

    let mass_rel = (t1.total_mass_kg - t0.total_mass_kg).abs() / t0.total_mass_kg;
    assert!(
        mass_rel <= 1.0e-13,
        "Total water+bed mass conservation violated: rel={mass_rel:.3e}"
    );
    assert!(t1.net_erosion_kg_s < 0.0, "Net deposition expected in quiescent basin");
}

#[test]
fn sed_partheniades_erosion_supply_limit_and_mass_conservation() {
    // Periodic channel with steady energetic flow u = 1.0 m/s -> tau_b = 1033 * 0.003 * 1^2 = 3.099 Pa >> tau_ce
    let mut cfg = minimal_basin_config(12, 6, 500.0, 500.0, 10.0, 50, 10.0, "semi_implicit_adi");
    cfg.boundary_conditions.sides.west.kind = "periodic".to_string();
    cfg.boundary_conditions.sides.east.kind = "periodic".to_string();
    cfg.physics.bottom_friction.scheme = "none".to_string();
    cfg.initial_velocity.preset = "uniform_jet".to_string();
    cfg.initial_velocity.params.insert("u0".to_string(), 1.0);
    cfg.initial_velocity.params.insert("v0".to_string(), 0.0);

    let cd = 0.003_f64;
    let tau_expected = 1033.0 * cd * 1.0; // 3.099 Pa
    let tau_ce = 0.25_f64;
    let m_e = 5.0e-4_f64;
    let mb0 = 0.08_f64; // Small finite bed mass so erosion exhausts supply cleanly

    let mut sed = SedimentConfig::default();
    sed.enabled = true;
    sed.transport_enabled = true;
    sed.diffusivity_k = 2.0;
    sed.critical_deposition_pa = 0.10;
    sed.critical_erosion_pa = tau_ce;
    sed.erosion_rate_kg_m2_s = m_e;
    sed.drag_cd_override = Some(cd);
    sed.initial_spm_kg_m3 = 0.01;
    sed.initial_bed_mass_kg_m2 = mb0;
    sed.benthic_coupling = false;
    cfg.sediments = Some(sed);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.sediment_telemetry().unwrap();

    // Single step: check exact Partheniades erosion rate before supply exhaustion
    assert!(eng.step_n(1));
    let t_step1 = eng.sediment_telemetry().unwrap();
    let e_expected_flux = m_e * (tau_expected / tau_ce - 1.0);
    let dm_expected = e_expected_flux * 10.0;
    assert!(
        (t_step1.mean_tau_bed_pa - tau_expected).abs() < 1.0e-3,
        "tau_bed mismatch: got={}, expected={tau_expected}",
        t_step1.mean_tau_bed_pa
    );
    assert!(
        ((mb0 - t_step1.mean_bed_mass_kg_m2) - dm_expected).abs() < 1.0e-4,
        "Partheniades step-1 erosion mismatch: got={}, expected={dm_expected}",
        mb0 - t_step1.mean_bed_mass_kg_m2
    );

    // Run 49 more steps until bed is completely exhausted
    assert!(eng.step_n(49));
    let t_end = eng.sediment_telemetry().unwrap();
    let state = eng.sediment_state().unwrap();
    assert_all_finite(&state.spm, "sed_spm");
    assert_all_finite(&state.bed_mass, "sed_bed_mass");
    for &mb in &state.bed_mass {
        assert!(mb >= 0.0, "Bed mass went negative: {mb}");
    }
    assert!(
        t_end.mean_bed_mass_kg_m2 < 1.0e-12,
        "Finite bed should be exhausted under sustained 3.1 Pa shear: {}",
        t_end.mean_bed_mass_kg_m2
    );
    assert!(
        t_end.mean_spm_kg_m3 > t0.mean_spm_kg_m3 + 0.007,
        "Eroded mass should enter water column SPM"
    );

    let mass_rel = (t_end.total_mass_kg - t0.total_mass_kg).abs() / t0.total_mass_kg;
    assert!(
        mass_rel <= 1.0e-13,
        "Water+bed sediment conservation violated during Partheniades erosion: rel={mass_rel:.3e}"
    );
}

#[test]
fn sed_benthic_pelagic_coupling_sod_nutrients_and_spm_turbidity() {
    let make_coupled = |spm_kg_m3: f64, do0: f64, enable_sed: bool| {
        let mut cfg = minimal_basin_config(6, 4, 500.0, 500.0, 1800.0, 96, 6.0, "semi_implicit_adi");
        let mut wq = WaterQualityConfig::default();
        wq.enabled = true;
        wq.denit_enabled = false;
        wq.reaeration_enabled = false;
        wq.surface_irradiance_w_m2 = 220.0;
        wq.ke_background = 0.2;
        wq.ke_spm = 0.08;
        wq.spm_mg_l = 5.0;
        wq.zoo_ing_max = 0.0;
        wq.initial.temperature = 20.0;
        wq.initial.oxygen = do0;
        wq.initial.nh4 = 0.20;
        wq.initial.no3 = 0.40;
        wq.initial.po4 = 0.08;
        wq.initial.phyto = 0.15;
        cfg.water_quality = Some(wq);

        if enable_sed {
            let mut sed = SedimentConfig::default();
            sed.enabled = true;
            sed.settling_velocity_ms = 0.0; // Hold SPM suspended to isolate turbidity & benthic fluxes
            sed.initial_spm_kg_m3 = spm_kg_m3;
            sed.initial_bed_mass_kg_m2 = 5.0;
            sed.benthic_coupling = true;
            sed.benthic_sod_20_g_m2_day = 2.5;
            sed.benthic_nh4_flux_g_m2_day = 0.15;
            sed.benthic_po4_flux_g_m2_day = 0.02;
            sed.benthic_anoxic_po4_mult = 5.0;
            cfg.sediments = Some(sed);
        }
        let mut eng = ShelEngine::from_config(cfg);
        assert!(eng.step_n(96)); // 2 days
        eng
    };

    // Clear vs turbid comparison (0.005 kg/m^3 = 5 mg/L vs 0.150 kg/m^3 = 150 mg/L)
    let eng_clear = make_coupled(0.005, 8.0, true);
    let eng_turbid = make_coupled(0.150, 8.0, true);
    let eng_no_benthic = make_coupled(0.005, 8.0, false);

    let wq_clear = eng_clear.water_quality_telemetry().unwrap();
    let wq_turbid = eng_turbid.water_quality_telemetry().unwrap();
    let wq_plain = eng_no_benthic.water_quality_telemetry().unwrap();

    // 1. High SPM turbidity shades phytoplankton bloom via cell-local Beer-Lambert k_e
    assert!(
        wq_clear.mean_phyto_mg_c_l > wq_turbid.mean_phyto_mg_c_l * 1.4,
        "Expected turbid SPM shading to reduce bloom: clear={}, turbid={}",
        wq_clear.mean_phyto_mg_c_l,
        wq_turbid.mean_phyto_mg_c_l
    );

    // 2. Benthic SOD lowers DO and benthic fluxes enrich total N and P relative to uncoupled run
    assert!(
        wq_clear.mean_do_mg_l < wq_plain.mean_do_mg_l - 0.3,
        "Benthic SOD should consume DO: coupled={}, plain={}",
        wq_clear.mean_do_mg_l,
        wq_plain.mean_do_mg_l
    );
    assert!(
        wq_clear.total_nitrogen_kg > wq_plain.total_nitrogen_kg,
        "Benthic NH4 regeneration should enrich total N"
    );
    assert!(
        wq_clear.total_phosphorus_kg > wq_plain.total_phosphorus_kg,
        "Benthic PO4 regeneration should enrich total P"
    );

    // 3. Hypoxic basin triggers enhanced anaerobic benthic PO4 release
    let eng_oxic = make_coupled(0.150, 8.0, true);
    let eng_hypoxic = make_coupled(0.150, 0.05, true);
    let p_oxic = eng_oxic.water_quality_telemetry().unwrap().total_phosphorus_kg;
    let p_hypoxic = eng_hypoxic.water_quality_telemetry().unwrap().total_phosphorus_kg;
    assert!(
        p_hypoxic > p_oxic * 1.15,
        "Hypoxia should amplify anaerobic benthic PO4 release: hypoxic={p_hypoxic}, oxic={p_oxic}"
    );
}

#[test]
fn lag_brownian_3d_random_walk_variance_convergence_and_z_reflection() {
    let gcfg = GridConfig {
        nx: 40,
        ny: 40,
        dx: 200.0,
        dy: 200.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: false,
        mode: "f_plane".to_string(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    let grid = Grid::new(&gcfg, &cor);
    let u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    let h_depth = 10.0_f64;
    let h = vec![h_depth; grid.nt()];
    let ow = vec![0.0; grid.nt()];

    let n_particles = 2000usize;
    let kh = 25.0_f64; // m^2/s
    let kv = 0.02_f64; // m^2/s
    let mut lag = LagrangianConfig::default();
    lag.enabled = true;
    lag.kh_m2_s = kh;
    lag.kv_m2_s = kv;
    lag.initial_z_m = -5.0;
    lag.random_seed = 0x1234_5678_9ABC_DEF0;

    let mut ens = DrifterEnsemble::new_with_cap(n_particles, lag.random_seed, 1.0, lag.initial_z_m);
    let x_c = 4000.0;
    let y_c = 4000.0;
    let pts = vec![(x_c, y_c); n_particles];
    assert_eq!(ens.spawn_points(&pts, &grid, &grid.mask_t), n_particles);

    let dt = 10.0_f64;
    let n_steps = 200usize; // total t = 2000 s -> expected 2*Kh*t = 100,000 m^2 (sigma ~ 316 m << 4000 m domain half-width)
    for _ in 0..n_steps {
        ens.advance_lagrangian(dt, &u, &v, &h, &ow, &grid.mask_t, (0.0, 0.0), 18.0, &lag, &grid);
    }

    let tel = ens.compute_telemetry();
    assert_eq!(tel.alive_count, n_particles);
    let expected_var = 2.0 * kh * (n_steps as f64) * dt;
    let rel_x = (tel.var_x - expected_var).abs() / expected_var;
    let rel_y = (tel.var_y - expected_var).abs() / expected_var;
    assert!(
        rel_x < 0.06 && rel_y < 0.06,
        "Brownian variance failed 2*Kh*t convergence: var_x={:.1}, var_y={:.1}, expected={expected_var:.1} (rel={rel_x:.3}, {rel_y:.3})",
        tel.var_x,
        tel.var_y
    );
    assert!(
        (tel.mean_x - x_c).abs() < 30.0 && (tel.mean_y - y_c).abs() < 30.0,
        "Brownian ensemble mean drifted: ({}, {}) vs ({x_c}, {y_c})",
        tel.mean_x,
        tel.mean_y
    );

    // Every particle vertical coordinate z must stay strictly inside reflective column [-H, 0]
    let mut z_var = 0.0;
    for d in ens.points() {
        assert!(
            d.z >= -h_depth && d.z <= 0.0,
            "Vertical coordinate escaped column [-H, 0]: z={}",
            d.z
        );
        z_var += (d.z - tel.mean_z).powi(2);
    }
    z_var /= n_particles as f64;
    assert!(z_var > 2.0, "Vertical turbulent random walk should spread particles across column: z_var={z_var}");
}

#[test]
fn lag_beaching_resuspension_and_windage_leeway() {
    let gcfg = GridConfig {
        nx: 20,
        ny: 10,
        dx: 100.0,
        dy: 100.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: false,
        mode: "f_plane".to_string(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    let mut grid = Grid::new(&gcfg, &cor);
    let mut d = vec![10.0; grid.nt()];
    // Eastern shoreline wall at i >= 16 (x >= 1600 m)
    for j in 0..grid.ny {
        for i in 16..grid.nx {
            d[grid.idx_t(j, i)] = -99.0;
        }
    }
    grid.rebuild_masks_from_depth(&d, false, false);
    let u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    let ow = vec![0.0; grid.nt()];

    let mut lag = LagrangianConfig::default();
    lag.enabled = true;
    lag.windage = 0.03; // 3% leeway -> 10 m/s wind = 0.30 m/s eastward drift
    lag.beaching_enabled = true;
    lag.beaching_prob = 1.0;
    lag.resuspension_prob = 0.0;

    let mut ens = DrifterEnsemble::new(32);
    ens.configure_lagrangian(&lag);
    let pts: Vec<(f64, f64)> = (0..10).map(|k| (1450.0, 200.0 + (k as f64) * 50.0)).collect();
    assert_eq!(ens.spawn_points(&pts, &grid, &grid.mask_t), 10);

    // Blow onshore (+10 m/s east) for 800 s -> 240 m drift into x=1600 m shoreline -> all 10 beach
    for _ in 0..80 {
        ens.advance_lagrangian(10.0, &u, &v, &d, &ow, &grid.mask_t, (10.0, 0.0), 18.0, &lag, &grid);
    }
    let t_beached = ens.compute_telemetry();
    assert_eq!(t_beached.beached_count, 10, "All onshore windage particles should beach");
    let x_strand = t_beached.mean_x;

    // Reverse wind offshore (-10 m/s west) with resuspension enabled -> all 10 re-float & drift west
    lag.resuspension_prob = 1.0;
    for _ in 0..40 {
        ens.advance_lagrangian(10.0, &u, &v, &d, &ow, &grid.mask_t, (-10.0, 0.0), 18.0, &lag, &grid);
    }
    let t_resusp = ens.compute_telemetry();
    assert_eq!(t_resusp.beached_count, 0, "Particles should resuspend cleanly");
    assert!(
        t_resusp.mean_x < x_strand - 80.0,
        "Resuspended particles should drift offshore: before={x_strand}, after={}",
        t_resusp.mean_x
    );
}

#[test]
fn lag_first_order_t90_decay_and_mohid_oil_weathering() {
    let gcfg = GridConfig {
        nx: 10,
        ny: 10,
        dx: 100.0,
        dy: 100.0,
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: false,
        mode: "f_plane".to_string(),
        f0: 0.0,
        beta: 0.0,
        latitude_deg: None,
    };
    let grid = Grid::new(&gcfg, &cor);
    let u = vec![0.0; grid.nu()];
    let v = vec![0.0; grid.nv()];
    let h = vec![15.0; grid.nt()];
    let ow = vec![0.0; grid.nt()];

    // 1. Exact T90 = 1 day decay check: m(1d) = 0.1 * m0
    let mut lag_decay = LagrangianConfig::default();
    lag_decay.enabled = true;
    lag_decay.decay_rate_day = 10.0_f64.ln(); // T90 = 1.0 day
    lag_decay.initial_mass_kg = 5.0;

    let mut ens1 = DrifterEnsemble::new(8);
    ens1.configure_lagrangian(&lag_decay);
    ens1.spawn_points(&[(500.0, 500.0)], &grid, &grid.mask_t);
    for _ in 0..24 {
        ens1.advance_lagrangian(3600.0, &u, &v, &h, &ow, &grid.mask_t, (0.0, 0.0), 20.0, &lag_decay, &grid);
    }
    let m1 = ens1.points()[0].mass;
    assert!((m1 - 0.5).abs() <= 1.0e-13, "T90=1d decay mismatch: got={m1}, expected=0.5");

    // 2. MOHID ModuleOil_0D: evaporation + Mackay emulsification + wind-wave dispersion
    let f_max = 0.35_f64;
    let k_evap = 1.2_f64;
    let y_max = 0.75_f64;
    let k_em = 2.0e-6_f64;
    let wind = 5.0_f64; // reference wind where ((W+1)/6)^0.78 == 1.0 exactly

    let mut lag_oil = LagrangianConfig::default();
    lag_oil.enabled = true;
    lag_oil.initial_mass_kg = 100.0;
    lag_oil.oil = Some(OilWeatheringConfig {
        enabled: true,
        evap_max_frac: f_max,
        evap_rate_day: k_evap,
        temperature_c: 20.0,
        emulsification_enabled: true,
        max_water_content: y_max,
        emulsification_k: k_em,
        dispersion_rate_day: 0.20,
    });

    let mut ens2 = DrifterEnsemble::new(8);
    ens2.configure_lagrangian(&lag_oil);
    ens2.spawn_points(&[(500.0, 500.0)], &grid, &grid.mask_t);

    let total_days = 2.0_f64;
    let steps = 48usize;
    let dt = 3600.0_f64;
    for _ in 0..steps {
        ens2.advance_lagrangian(dt, &u, &v, &h, &ow, &grid.mask_t, (wind, 0.0), 20.0, &lag_oil, &grid);
    }

    let p = &ens2.points()[0];
    let evap_exact = f_max * (1.0 - (-k_evap * total_days).exp());
    let yw_exact = y_max * (1.0 - (-k_em * (wind + 1.0).powi(2) * (total_days * 86_400.0) / y_max).exp());
    let disp_exact = (-0.20 * (wind / 10.0).powi(2) * total_days).exp();
    let mass_exact = 100.0 * (1.0 - evap_exact) * disp_exact;

    assert!(
        (p.evap_frac - evap_exact).abs() <= 1.0e-12,
        "Oil evap mismatch: got={}, exact={evap_exact}",
        p.evap_frac
    );
    assert!(
        (p.water_content - yw_exact).abs() <= 1.0e-12,
        "Mackay emulsification Yw mismatch: got={}, exact={yw_exact}",
        p.water_content
    );
    assert!(
        (p.mass - mass_exact).abs() <= 1.0e-10,
        "Weathered oil mass mismatch: got={}, exact={mass_exact}",
        p.mass
    );
}

#[test]
fn e7_end_to_end_engine_pack_and_json_telemetry() {
    let mut cfg = minimal_basin_config(10, 8, 400.0, 400.0, 300.0, 20, 12.0, "semi_implicit_adi");

    let mut loads = HashMap::new();
    loads.insert("spm".to_string(), 0.25);
    loads.insert("nh4".to_string(), 1.2);
    cfg.river_discharges = vec![RiverDischargeConfig {
        id: "riv-sed".to_string(),
        name: "Turbid-River".to_string(),
        ix: 2,
        iy: 4,
        slow_start_sec: 0.0,
        is_outflow: false,
        times_sec: vec![0.0, 86_400.0],
        flow_m3_s: vec![200.0, 200.0],
        tracer_conc: None,
        wq_loads: Some(loads),
    }];

    let mut wq = WaterQualityConfig::default();
    wq.enabled = true;
    cfg.water_quality = Some(wq);

    let mut sed = SedimentConfig::default();
    sed.enabled = true;
    cfg.sediments = Some(sed);

    cfg.drifters = Some(DriftersConfig {
        enabled: true,
        max_count: 64,
        trail_length: 20,
        init_pattern: "grid_5x5".to_string(),
    });
    let mut lag = LagrangianConfig::default();
    lag.enabled = true;
    lag.kh_m2_s = 10.0;
    lag.windage = 0.03;
    lag.wind_u_ms = 6.0;
    lag.oil = Some(OilWeatheringConfig {
        enabled: true,
        ..OilWeatheringConfig::default()
    });
    cfg.lagrangian = Some(lag);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(20));
    eng.compute_diagnostics();

    // Verify all 5 packed sediment WebGL fields (80..=84) are finite
    for fid in 80..=84 {
        let ptr = eng.pack_field_f32(fid);
        let len = eng.field_f32_len();
        assert_eq!(len, 80);
        let slice = unsafe { std::slice::from_raw_parts(ptr, len) };
        assert!(slice.iter().all(|v| v.is_finite()), "Non-finite packed sediment field {fid}");
    }

    let sed_json: Value = serde_json::from_str(&eng.sediment_telemetry_json()).expect("valid sediment JSON");
    assert!(sed_json["totalMassKg"].as_f64().unwrap() > 0.0);
    assert!(sed_json["meanBenthicSodGM2Day"].as_f64().unwrap() > 0.0);

    let lag_json: Value = serde_json::from_str(&eng.lagrangian_telemetry_json()).expect("valid lagrangian JSON");
    assert_eq!(lag_json["totalCount"].as_u64().unwrap(), 25);
    assert!(lag_json["meanEvapFrac"].as_f64().unwrap() > 0.0);
    assert!(lag_json["meanWaterContent"].as_f64().unwrap() > 0.0);
}
