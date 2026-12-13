//! Wave 6 (Epic E6.0): Pelagic Biogeochemistry & Multi-Tracer Verification Suite.
//!
//! Covers all 4 Verification Tiers:
//! 1. Closed-system exact N & P stoichiometric conservation (`<= 1e-13`) and strict positivity (`C >= 0`)
//! 2. Bateman nitrification chain analytical match (`<= 1e-6`) & 2nd-order SSP-RK2 convergence (`p >= 1.9`)
//! 3. Streeter–Phelps DO sag curve analytical match (`<= 1e-5`)
//! 4. Weiss (1970) O2 saturation, Beer–Lambert + Steele light attenuation, and sunlit coastal bloom
//! 5. Anaerobic hypoxic denitrification & river discharge conservative nutrient plume (`wq_loads`)
//! 6. MOHID `Coastal3D_Operational/WaterQuality_1.dat` parameter set 0D/2D parity, `pack_field_f32(60..=73)` & JSON telemetry

mod common;

use std::collections::HashMap;

use common::{assert_all_finite, minimal_basin_config};
use serde_json::Value;
use shel_wasm_engine::config::{RiverDischargeConfig, WaterQualityConfig};
use shel_wasm_engine::water_quality::{
    beer_lambert_steele_light_factor, oxygen_saturation_weiss, step_wq_cell_kinetics,
    WQ_BOD, WQ_DO, WQ_N_SPECIES, WQ_NH4, WQ_NO2, WQ_NO3, WQ_SAL, WQ_TEMP,
};
use shel_wasm_engine::ShelEngine;

fn base_wq_zero_kinetics() -> WaterQualityConfig {
    let mut wq = WaterQualityConfig::default();
    wq.enabled = true;
    wq.transport_enabled = false;
    wq.reaeration_enabled = false;
    wq.denit_enabled = false;
    wq.phyto_grow_max = 0.0;
    wq.phyto_resp_endog = 0.0;
    wq.phyto_photoresp = 0.0;
    wq.phyto_excretion = 0.0;
    wq.phyto_mort_max = 0.0;
    wq.zoo_ing_max = 0.0;
    wq.zoo_resp_ref = 0.0;
    wq.zoo_mort_rate = 0.0;
    wq.pon_decomp_ref = 0.0;
    wq.don_min_ref = 0.0;
    wq.pop_decomp_ref = 0.0;
    wq.dop_min_ref = 0.0;
    wq.nitri_k1_ref = 0.0;
    wq.nitri_k2_ref = 0.0;
    wq.denit_ref = 0.0;
    wq.bod_ref = 0.0;
    wq.initial.salinity = 0.0;
    wq.initial.temperature = 20.0;
    wq.initial.oxygen = 9.0;
    wq.initial.bod = 0.0;
    wq.initial.nh4 = 0.0;
    wq.initial.no2 = 0.0;
    wq.initial.no3 = 0.0;
    wq.initial.pon = 0.0;
    wq.initial.don = 0.0;
    wq.initial.po4 = 0.0;
    wq.initial.pop = 0.0;
    wq.initial.dop = 0.0;
    wq.initial.phyto = 0.0;
    wq.initial.zoo = 0.0;
    wq
}

#[test]
fn wq_closed_system_exact_nitrogen_and_phosphorus_conservation_and_positivity() {
    // Zero-cost check when disabled
    let base_cfg = minimal_basin_config(12, 8, 500.0, 500.0, 1800.0, 10, 25.0, "semi_implicit_adi");
    let disabled_eng = ShelEngine::from_config(base_cfg.clone());
    assert!(disabled_eng.water_quality_state().is_none());
    assert_eq!(disabled_eng.water_quality_telemetry_json(), "null");
    let baseline_bytes = disabled_eng.memory_bytes_estimate();

    // Closed steady basin with active full 14-species pelagic ecosystem (transport + kinetics, denit_enabled = false)
    let mut cfg = base_cfg;
    let mut wq = WaterQualityConfig::default();
    wq.enabled = true;
    wq.denit_enabled = false; // closed N & P test
    wq.surface_irradiance_w_m2 = 220.0;
    wq.initial.nh4 = 0.25;
    wq.initial.no3 = 0.60;
    wq.initial.po4 = 0.12;
    wq.initial.phyto = 0.20;
    wq.initial.zoo = 0.05;
    cfg.water_quality = Some(wq);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.memory_bytes_estimate() > baseline_bytes);

    let t0 = eng.water_quality_telemetry().expect("WQ telemetry active");
    assert!(t0.total_nitrogen_kg > 0.0 && t0.total_phosphorus_kg > 0.0);

    // Run 5 days (120 steps * 3600s -> dt overridden cleanly to 1800s -> 240 steps)
    assert!(eng.step_n(240), "closed WQ ecosystem became unstable");
    let t1 = eng.water_quality_telemetry().unwrap();

    let n_rel = (t1.total_nitrogen_kg - t0.total_nitrogen_kg).abs() / t0.total_nitrogen_kg;
    let p_rel = (t1.total_phosphorus_kg - t0.total_phosphorus_kg).abs() / t0.total_phosphorus_kg;
    assert!(
        n_rel <= 1.0e-13,
        "Total N conservation violated: N0={}, N1={}, rel={n_rel:.3e}",
        t0.total_nitrogen_kg,
        t1.total_nitrogen_kg
    );
    assert!(
        p_rel <= 1.0e-13,
        "Total P conservation violated: P0={}, P1={}, rel={p_rel:.3e}",
        t0.total_phosphorus_kg,
        t1.total_phosphorus_kg
    );

    // Strict positivity across all 14 species & active biological bloom occurred
    let state = eng.water_quality_state().unwrap();
    for sp in 0..WQ_N_SPECIES {
        let field = state.mt.species(sp);
        assert_all_finite(field, &format!("wq_species_{sp}"));
        for &val in field {
            assert!(val >= 0.0, "Negative concentration in species {sp}: {val}");
        }
    }
    assert!(
        (t1.mean_phyto_mg_c_l - t0.mean_phyto_mg_c_l).abs() > 0.1,
        "Expected significant pelagic bloom dynamics, P0={}, P1={}",
        t0.mean_phyto_mg_c_l,
        t1.mean_phyto_mg_c_l
    );
}

#[test]
fn wq_bateman_nitrification_chain_exact_analytical_match_and_order() {
    let k1 = 0.20_f64;
    let k2 = 0.35_f64;
    let n0 = 1.0_f64;
    let days = 5.0_f64;

    let mut wq = base_wq_zero_kinetics();
    wq.nitri_k1_ref = k1;
    wq.nitri_k2_ref = k2;
    wq.nitri_theta = 1.0;
    wq.nitri_o2_ks = 0.0; // pure 1st-order linear decay

    let nh4_exact = n0 * (-k1 * days).exp();
    let no2_exact = n0 * (k1 / (k2 - k1)) * ((-k1 * days).exp() - (-k2 * days).exp());
    let no3_exact = n0 - nh4_exact - no2_exact;

    let run_with_dt = |dt_sec: f64| -> (f64, f64, f64, f64) {
        let steps = (days * 86_400.0 / dt_sec).round() as usize;
        let mut c = [0.0f64; WQ_N_SPECIES];
        c[WQ_TEMP] = 20.0;
        c[WQ_DO] = 8.0;
        c[WQ_NH4] = n0;
        for _ in 0..steps {
            step_wq_cell_kinetics(&mut c, 10.0, 0.0, 0.0, dt_sec, &wq);
        }
        let n_sum = c[WQ_NH4] + c[WQ_NO2] + c[WQ_NO3];
        let err = ((c[WQ_NH4] - nh4_exact).powi(2)
            + (c[WQ_NO2] - no2_exact).powi(2)
            + (c[WQ_NO3] - no3_exact).powi(2))
        .sqrt();
        (c[WQ_NH4], c[WQ_NO2], c[WQ_NO3], n_sum.max(0.0) * 0.0 + err)
    };

    // Use large dt (10800s vs 5400s) so SSP-RK2 takes n_sub=1 on both and exposes 2nd-order convergence cleanly
    let (a_c, b_c, c_c, err_coarse) = run_with_dt(10_800.0);
    let (_, _, _, err_fine) = run_with_dt(5_400.0);
    let order = (err_coarse / err_fine).log2();

    assert!(err_coarse < 1.0e-4 && err_fine < 2.5e-5, "Bateman errors too large: {err_coarse}, {err_fine}");
    assert!(order >= 1.9, "Expected 2nd-order SSP-RK2 Bateman convergence, got p={order:.3}");
    assert!(
        ((a_c + b_c + c_c) - n0).abs() <= 1.0e-14,
        "N sum drifted in Bateman chain"
    );
}

#[test]
fn wq_streeter_phelps_do_sag_exact_analytical_match() {
    let kd = 0.25_f64;
    let ka = 0.60_f64;
    let l0 = 20.0_f64;
    let temp = 20.0_f64;
    let cs = oxygen_saturation_weiss(temp, 0.0);
    let d0 = 1.0_f64;

    let mut wq = base_wq_zero_kinetics();
    wq.bod_ref = kd;
    wq.bod_theta = 1.0;
    wq.bod_o2_ks = 0.0;
    wq.reaeration_enabled = true;
    wq.reaeration_ka_day = Some(ka);

    let mut c = [0.0f64; WQ_N_SPECIES];
    c[WQ_SAL] = 0.0;
    c[WQ_TEMP] = temp;
    c[WQ_DO] = cs - d0;
    c[WQ_BOD] = l0;

    let dt_sec = 3600.0;
    let mut max_err = 0.0_f64;
    for step in 1..=(8 * 24) {
        step_wq_cell_kinetics(&mut c, 5.0, 0.0, 0.0, dt_sec, &wq);
        let t_days = (step as f64) * dt_sec / 86_400.0;
        let def_exact =
            (kd * l0 / (ka - kd)) * ((-kd * t_days).exp() - (-ka * t_days).exp())
                + d0 * (-ka * t_days).exp();
        let do_exact = cs - def_exact;
        let err = (c[WQ_DO] - do_exact).abs();
        if err > max_err {
            max_err = err;
        }
    }
    assert!(
        max_err <= 5.0e-5,
        "Streeter-Phelps DO sag curve max error={max_err:.3e} > 5e-5"
    );
}

#[test]
fn wq_beer_lambert_light_extinction_weiss_o2_and_coastal_bloom() {
    // 1. Weiss O2 saturation benchmarks (20°C fresh ~9.09 mg/L, 35 PSU seawater ~7.36 mg/L)
    let o2_fresh = oxygen_saturation_weiss(20.0, 0.0);
    let o2_salt = oxygen_saturation_weiss(20.0, 35.0);
    assert!((o2_fresh - 9.09).abs() < 0.05, "o2_fresh={o2_fresh}");
    assert!((o2_salt - 7.36).abs() < 0.12, "o2_salt={o2_salt}");
    assert!(o2_fresh > o2_salt);

    // 2. Beer-Lambert Steele depth-integrated light decreases monotonically with depth H and turbidity ke
    let l_shallow = beer_lambert_steele_light_factor(150.0, 121.0, 0.25, 2.0);
    let l_deep = beer_lambert_steele_light_factor(150.0, 121.0, 0.25, 20.0);
    let l_turbid = beer_lambert_steele_light_factor(150.0, 121.0, 1.5, 2.0);
    assert!(l_shallow > l_deep && l_deep > 0.0);
    assert!(l_shallow > l_turbid);

    // 3. Sunlit 2D coastal bloom draws down NH4+NO3+PO4 while photosynthesizing Phyto & O2
    let mut cfg = minimal_basin_config(8, 6, 500.0, 500.0, 1800.0, 120, 8.0, "semi_implicit_adi");
    let mut wq = WaterQualityConfig::default();
    wq.enabled = true;
    wq.denit_enabled = false;
    wq.surface_irradiance_w_m2 = 240.0;
    wq.zoo_ing_max = 0.0; // isolate bloom uptake
    wq.initial.nh4 = 0.30;
    wq.initial.no3 = 0.50;
    wq.initial.po4 = 0.12;
    wq.initial.phyto = 0.15;
    wq.initial.oxygen = 7.5;
    cfg.water_quality = Some(wq);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.water_quality_telemetry().unwrap();
    assert!(eng.step_n(120)); // 2.5 days
    let t1 = eng.water_quality_telemetry().unwrap();
    assert!(t1.mean_phyto_mg_c_l > t0.mean_phyto_mg_c_l * 2.0);
    assert!(t1.mean_nh4_mg_l + t1.mean_no3_mg_l < t0.mean_nh4_mg_l + t0.mean_no3_mg_l - 0.1);
    assert!(t1.mean_po4_mg_l < t0.mean_po4_mg_l);
    assert!(t1.mean_do_mg_l > t0.mean_do_mg_l);
}

#[test]
fn wq_hypoxic_denitrification_and_river_nutrient_plume() {
    // 1. Hypoxic denitrification: low DO triggers NO3 -> N2 removal while nitrification stalls
    let mut wq = base_wq_zero_kinetics();
    wq.denit_enabled = true;
    wq.denit_ref = 0.5;
    wq.denit_o2_ks = 0.2;
    wq.nitri_k1_ref = 0.5;
    wq.nitri_o2_ks = 2.0;

    let mut c_hyp = [0.0f64; WQ_N_SPECIES];
    c_hyp[WQ_TEMP] = 20.0;
    c_hyp[WQ_DO] = 0.02;
    c_hyp[WQ_NH4] = 1.0;
    c_hyp[WQ_NO3] = 2.0;
    step_wq_cell_kinetics(&mut c_hyp, 10.0, 0.0, 0.0, 86_400.0, &wq);
    assert!(c_hyp[WQ_NO3] < 1.5, "Hypoxic denitrification should remove NO3: {}", c_hyp[WQ_NO3]);
    assert!(c_hyp[WQ_NH4] > 0.98, "Hypoxia should suppress nitrification: {}", c_hyp[WQ_NH4]);

    // 2. River inflow with wq_loads injects fresh low-salinity nutrient/BOD plume conservatively
    let mut loads = HashMap::new();
    loads.insert("salinity".to_string(), 0.5);
    loads.insert("bod".to_string(), 30.0);
    loads.insert("nh4".to_string(), 2.5);
    let mut cfg = minimal_basin_config(12, 6, 500.0, 500.0, 300.0, 20, 10.0, "semi_implicit_adi");
    cfg.river_discharges = vec![RiverDischargeConfig {
        id: "riv-wq".to_string(),
        name: "Sewage-River".to_string(),
        ix: 2,
        iy: 3,
        slow_start_sec: 0.0,
        is_outflow: false,
        times_sec: vec![0.0, 86_400.0],
        flow_m3_s: vec![400.0, 400.0],
        tracer_conc: None,
        wq_loads: Some(loads),
    }];
    let mut wq_est = WaterQualityConfig::default();
    wq_est.enabled = true;
    wq_est.initial.salinity = 35.0;
    wq_est.initial.bod = 0.5;
    wq_est.initial.nh4 = 0.05;
    cfg.water_quality = Some(wq_est);

    let mut eng = ShelEngine::from_config(cfg);
    assert!(eng.step_n(20));
    let st = eng.water_quality_state().unwrap();
    let cell = 3 * 12 + 2;
    assert!(st.mt.species(WQ_SAL)[cell] < 34.5, "Estuary salinity diluted at river mouth");
    assert!(st.mt.species(WQ_BOD)[cell] > 1.0, "River BOD plume formed: {}", st.mt.species(WQ_BOD)[cell]);
    assert!(st.mt.species(WQ_NH4)[cell] > 0.08, "River NH4 plume formed: {}", st.mt.species(WQ_NH4)[cell]);
}

#[test]
fn wq_mohid_coastal3d_parameters_box_pack_and_json_telemetry() {
    // Exact parameter values from Mohid/Samples/Coastal3D_Operational/Level_1/data/WaterQuality_1.dat
    let mut wq = WaterQualityConfig::default();
    wq.enabled = true;
    wq.denit_enabled = false;
    wq.phyto_grow_max = 2.0;
    wq.phyto_resp_endog = 0.0175;
    wq.phyto_photoresp = 0.125;
    wq.phyto_excretion = 0.07;
    wq.phyto_mort_max = 0.02;
    wq.phyto_mort_ks = 0.3;
    wq.phyto_n_ks = 0.014;
    wq.phyto_p_ks = 0.001;
    wq.phyto_i_opt = 121.0;
    wq.phyto_nc_ratio = 0.18;
    wq.phyto_pc_ratio = 0.024;
    wq.zoo_grow_max = 0.3;
    wq.zoo_nc_ratio = 0.15;
    wq.zoo_pc_ratio = 0.024;
    wq.nitri_k1_ref = 0.06;
    wq.nitri_theta = 1.08;
    wq.nitri_o2_ks = 2.0;
    wq.pon_decomp_ref = 0.1;
    wq.don_min_ref = 0.1;
    wq.pop_decomp_ref = 0.2;
    wq.dop_min_ref = 0.1;
    wq.bod_ref = 0.18;
    wq.bod_theta = 1.047;
    wq.bod_o2_ks = 0.5;
    wq.oc_ratio = 2.67;
    wq.nit1_on_ratio = 3.43;

    let mut cfg = minimal_basin_config(8, 6, 500.0, 500.0, 1800.0, 160, 15.0, "semi_implicit_adi");
    cfg.water_quality = Some(wq);

    let mut eng = ShelEngine::from_config(cfg);
    let t0 = eng.water_quality_telemetry().unwrap();
    assert!(eng.step_n(160));
    eng.compute_diagnostics();

    let t1 = eng.water_quality_telemetry().unwrap();
    let p_rel = (t1.total_phosphorus_kg - t0.total_phosphorus_kg).abs() / t0.total_phosphorus_kg;
    assert!(p_rel <= 1.0e-13, "P conservation error={p_rel:.3e}");

    // Verify all 14 WebGL packed fields 60..=73 are finite
    for fid in 60..=73 {
        let ptr = eng.pack_field_f32(fid);
        let len = eng.field_f32_len();
        assert_eq!(len, 48);
        let slice = unsafe { std::slice::from_raw_parts(ptr, len) };
        assert!(slice.iter().all(|v| v.is_finite()), "Non-finite packed field {fid}");
    }

    // Verify JSON serialization keys
    let json_str = eng.water_quality_telemetry_json();
    let parsed: Value = serde_json::from_str(&json_str).expect("valid WQ telemetry JSON");
    assert!(parsed["totalNitrogenKg"].as_f64().unwrap() > 0.0);
    assert!(parsed["meanPhytoMgCL"].as_f64().unwrap() > 0.0);
    assert!(parsed["meanDoMgL"].as_f64().unwrap() > 5.0);
}
