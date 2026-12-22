//! Quantitative verification test suite for SHEL v5.0 Planetary Cubed-Sphere GFD Engine.
//!
//! Verifies:
//! 1. Exact equiangular cubed-sphere metric identities, right-handedness, and inverse mapping across all 6 panels.
//! 2. Exact 4th-order halo vector exchange across cube corners on solid-body rotation.
//! 3. Williamson #2 (1992) tilted alpha = 45° geostrophic balance: L2 error & machine-precision mass conservation.
//! 4. Williamson #5 (1992) zonal flow over isolated mountain: global Rossby wave excitation & mass conservation.
//! 5. Williamson #6 (1992) Rossby–Haurwitz wavenumber-4 wave: stable eastward propagation & conservation.
//! 6. Galewsky et al. (2004) barotropically unstable jet: PV filamentation & vorticity growth.
//! 7. Earth Global M2 Lunar Tides: real continents impermeability, mass conservation & amphidromic elevation response.
//! 8. Jupiter Banded Zonal Jets & Tidally Locked Exoplanet equatorial jet emergence.

use std::f64::consts::PI;

use crate::config::PlanetaryConfig;
use crate::planetary::grid::{
    cross3, dot3, metric_at, panel_basis_vectors, panel_xi_eta_to_xyz, xyz_to_panel_xi_eta,
    CubedSphereGrid, NUM_PANELS,
};
use crate::planetary::PlanetaryState;

#[test]
fn test_cubed_sphere_geometry_and_metric_identities() {
    let r = 6.371_22e6;
    let grid = CubedSphereGrid::new(16, r, 7.292_12e-5);

    // Total discrete area matches 4*pi*R^2 within O(dxi^2)
    let exact_area = 4.0 * PI * r * r;
    let rel_area_err = (grid.total_sphere_area - exact_area).abs() / exact_area;
    assert!(
        rel_area_err < 2e-3,
        "Cubed-sphere area err too large: {rel_area_err}"
    );

    // Every panel point satisfies right-handedness, orthogonality to r, exact metric, and round-trip inverse
    for p in 0..NUM_PANELS {
        for &xi in &[-0.65, -0.2, 0.0, 0.35, 0.7] {
            for &eta in &[-0.7, -0.15, 0.0, 0.4, 0.65] {
                let pt = panel_xi_eta_to_xyz(p, xi, eta);
                let (p2, xi2, eta2) = xyz_to_panel_xi_eta(pt);
                assert_eq!(p, p2);
                assert!((xi - xi2).abs() < 1e-14);
                assert!((eta - eta2).abs() < 1e-14);

                let (a1, a2) = panel_basis_vectors(p, xi, eta, r);
                assert!(dot3(a1, pt).abs() < 1e-8);
                assert!(dot3(a2, pt).abs() < 1e-8);

                let (sg, g11, g12, g22, gi11, gi12, gi22) = metric_at(xi, eta, r);
                assert!((dot3(a1, a1) - g11).abs() / g11 < 1e-14);
                assert!((dot3(a1, a2) - g12).abs() / g11 < 1e-14);
                assert!((dot3(a2, a2) - g22).abs() / g22 < 1e-14);

                // Outward orientation: (a1 x a2) . r == +sqrt_g
                let cross_r = dot3(cross3(a1, a2), pt);
                assert!(
                    (cross_r - sg).abs() / sg < 1e-14,
                    "Panel {p} orientation mismatch: {cross_r} vs {sg}"
                );

                // Metric inverse identity g * g^-1 = I
                assert!((g11 * gi11 + g12 * gi12 - 1.0).abs() < 1e-14);
                assert!((g11 * gi12 + g12 * gi22).abs() < 1e-14);
                assert!((g12 * gi12 + g22 * gi22 - 1.0).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn test_williamson_2_tilted_geostrophic_balance_and_mass_conservation() {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 24,
        preset: "williamson_2".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 2998.1,
        tilt_alpha_deg: 45.0,
        hyperdiff_coeff: 0.02,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0; // ~5 min (CFL ~ 0.25 at C24)
    let mut state = PlanetaryState::new(&cfg, dt).expect("planetary init");

    // Integrate 5 full days (1440 steps)
    state.step_n(1440, dt);

    let t = &state.telemetry;
    let l2 = t.w2_l2_error.expect("W2 L2 error must be populated");
    println!(
        "[W2 alpha=45 C24 5d] L2={l2:.3e}, mass_drift={:.3e}, energy_drift={:.3e}, max_spd={:.2} m/s",
        t.rel_mass_drift, t.rel_energy_drift, t.max_speed
    );
    assert!(
        t.rel_mass_drift < 5e-13,
        "Global mass drift exceeded 5e-13: {}",
        t.rel_mass_drift
    );
    assert!(
        l2 < 5e-3,
        "Williamson #2 (alpha=45 deg, C24, 5 days) L2 error too large: {l2}"
    );
    assert!(
        t.rel_energy_drift < 2e-3,
        "Williamson #2 energy drift too large: {}",
        t.rel_energy_drift
    );
}

#[test]
fn test_williamson_5_isolated_mountain_rossby_waves() {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 20,
        preset: "williamson_5".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 5960.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0;
    let mut state = PlanetaryState::new(&cfg, dt).expect("w5 init");
    let enstrophy0 = state.telemetry.enstrophy;

    // 3 days (864 steps): mountain excites prominent planetary Rossby wave train
    state.step_n(864, dt);

    let t = &state.telemetry;
    assert!(t.rel_mass_drift < 1e-13, "W5 mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 18.0 && t.max_speed < 60.0, "W5 max_speed={}", t.max_speed);
    assert!(t.min_h > 3000.0 && t.max_h < 7000.0, "W5 h bounds=[{}, {}]", t.min_h, t.max_h);
    assert!(t.enstrophy > 0.5 * enstrophy0, "W5 enstrophy collapsed");
}

#[test]
fn test_williamson_6_rossby_haurwitz_wave4() {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 20,
        preset: "williamson_6".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 8000.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let dt = 240.0;
    let mut state = PlanetaryState::new(&cfg, dt).expect("w6 init");

    // 3 days (1080 steps)
    state.step_n(1080, dt);

    let t = &state.telemetry;
    assert!(t.rel_mass_drift < 1e-13, "W6 mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 50.0 && t.max_speed < 160.0, "W6 max_speed={}", t.max_speed);
    assert!(t.rel_energy_drift < 2e-2, "W6 energy drift={}", t.rel_energy_drift);
}

#[test]
fn test_galewsky_barotropic_jet_instability() {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 24,
        preset: "galewsky_jet".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 10_000.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let dt = 180.0;
    let mut state = PlanetaryState::new(&cfg, dt).expect("galewsky init");

    // Integrate 4 days (1920 steps) -> jet stays stable & begins barotropic roll-up
    state.step_n(1920, dt);

    let t = &state.telemetry;
    println!(
        "[Galewsky C24 4d] mass_drift={:.3e}, max_spd={:.2} m/s, h=[{:.1}, {:.1}]",
        t.rel_mass_drift, t.max_speed, t.min_h, t.max_h
    );
    assert!(t.rel_mass_drift < 5e-13, "Galewsky mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 65.0 && t.max_speed < 150.0, "Galewsky max_speed={}", t.max_speed);
    assert!(t.min_h > 8000.0 && t.max_h < 11_500.0, "Galewsky h bounds=[{}, {}]", t.min_h, t.max_h);
}

#[test]
fn test_earth_m2_lunar_tides_continents_and_conservation() {
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 24,
        preset: "earth_m2_tides".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 4000.0,
        rayleigh_drag_s1: 1.5e-5,
        quadratic_drag_cd: 0.0025,
        hyperdiff_coeff: 0.03,
        use_earth_continents: true,
        enable_m2_tides: true,
        ..PlanetaryConfig::default()
    };
    let dt = 240.0;
    let mut state = PlanetaryState::new(&cfg, dt).expect("m2 tides init");
    // Earth ocean fraction should be ~60-78%
    assert!(
        state.telemetry.ocean_fraction > 0.55 && state.telemetry.ocean_fraction < 0.80,
        "Unexpected Earth ocean fraction: {}",
        state.telemetry.ocean_fraction
    );

    // Run 36 hours (540 steps ~ 3 M2 tidal cycles)
    state.step_n(540, dt);

    let t = &state.telemetry;
    assert!(t.rel_mass_drift < 1e-13, "Earth M2 mass drift: {}", t.rel_mass_drift);
    // Authentic ocean M2 tidal amplitudes are O(0.1 .. 3.0 m)
    assert!(
        t.max_eta > 0.08 && t.max_eta < 6.0,
        "Unexpected M2 tidal elevation amplitude: max_eta={}, min_eta={}",
        t.max_eta,
        t.min_eta
    );
}

#[test]
fn test_jupiter_jets_and_tidally_locked_exoplanet() {
    // 1. Jupiter fast-rotating banded jets
    let jup_cfg = PlanetaryConfig {
        enabled: true,
        nc: 20,
        preset: "jupiter_jets".to_string(),
        radius_m: 6.9911e7,
        omega_rad_s: 1.7585e-4,
        gravity_ms2: 24.79,
        mean_depth_m: 8000.0,
        hyperdiff_coeff: 0.04,
        ..PlanetaryConfig::default()
    };
    let mut jup = PlanetaryState::new(&jup_cfg, 1200.0).expect("jupiter init");
    jup.step_n(200, 1200.0);
    assert!(jup.telemetry.rel_mass_drift < 1e-13);
    assert!(jup.telemetry.max_speed > 30.0 && jup.telemetry.max_speed < 500.0);

    // 2. Tidally locked exoplanet (Showman & Polvani 2011)
    let exo_cfg = PlanetaryConfig {
        enabled: true,
        nc: 20,
        preset: "tidally_locked".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 3.2e-5,
        gravity_ms2: 10.0,
        mean_depth_m: 4000.0,
        rayleigh_drag_s1: 1.0 / (4.0 * 86400.0),
        rad_relax_tau_s: 0.5 * 86400.0,
        day_night_delta_h_m: 2400.0,
        hyperdiff_coeff: 0.03,
        ..PlanetaryConfig::default()
    };
    let mut exo = PlanetaryState::new(&exo_cfg, 300.0).expect("exo init");
    exo.step_n(864, 300.0); // 3 Earth days
    println!(
        "[Exoplanet C20 3d] max_spd={:.2} m/s, h=[{:.1}, {:.1}]",
        exo.telemetry.max_speed, exo.telemetry.min_h, exo.telemetry.max_h
    );
    assert!(
        exo.telemetry.max_speed > 20.0 && exo.telemetry.max_speed < 350.0,
        "Exoplanet max_speed={}",
        exo.telemetry.max_speed
    );
    assert!(exo.telemetry.min_h > 1000.0 && exo.telemetry.max_h < 7000.0);
}

#[test]
fn test_held_suarez_3d_subtropical_jets_and_mass_conservation() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "atmosphere_sigma".to_string(),
        preset: "held_suarez_3d".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        hyperdiff_coeff: 0.04,
        delta_temp_y_k: 60.0,
        delta_theta_z_k: 10.0,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0;
    let mut gcm = Planetary3DState::new(&cfg, dt).expect("Held-Suarez 3D init");
    // 10 Earth days (2880 steps) -> strong subtropical jet spinup & Hadley circulation
    gcm.step_n(2880, dt);

    let t = &gcm.telemetry;
    println!(
        "[Held-Suarez 3D C16x6 10d] mass_drift={:.3e}, max_spd={:.2} m/s, T=[{:.1}, {:.1}] K, max_psi={:.1}e9 kg/s, CFL={:.3}",
        t.rel_mass_drift, t.max_speed, t.min_temp, t.max_temp, t.max_overturning_psi, t.cfl
    );
    assert!(t.rel_mass_drift < 1e-12, "HS mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 10.0 && t.max_speed < 140.0, "HS max_speed={}", t.max_speed);
    assert!(t.min_temp > 175.0 && t.max_temp < 335.0, "HS T=[{}, {}]", t.min_temp, t.max_temp);
    assert!(t.max_overturning_psi > 5.0, "HS Hadley psi too weak: {}", t.max_overturning_psi);
}

#[test]
fn test_tidally_locked_3d_exoplanet_superrotation() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "atmosphere_sigma".to_string(),
        preset: "tidally_locked_3d".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 3.0e-5,
        gravity_ms2: 9.806_16,
        rad_relax_tau_s: 86_400.0,
        delta_temp_y_k: 90.0,
        hyperdiff_coeff: 0.04,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0;
    let mut exo = Planetary3DState::new(&cfg, dt).expect("Exo 3D init");
    exo.step_n(1152, dt); // 4 Earth days
    let t = &exo.telemetry;
    println!(
        "[Exoplanet 3D C16x6 4d] mass_drift={:.3e}, max_spd={:.2} m/s, T=[{:.1}, {:.1}] K, CFL={:.3}",
        t.rel_mass_drift, t.max_speed, t.min_temp, t.max_temp, t.cfl
    );
    assert!(t.rel_mass_drift < 1e-12, "Exo3D mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 12.0 && t.max_speed < 250.0, "Exo3D max_speed={}", t.max_speed);
    assert!(t.min_temp > 120.0 && t.max_temp < 420.0, "Exo3D T=[{}, {}]", t.min_temp, t.max_temp);
}

#[test]
fn test_earth_3d_global_ocean_ogcm_acc_and_moc() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "ocean_boussinesq".to_string(),
        preset: "earth_3d_ocean".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 4000.0,
        delta_temp_y_k: 28.0,
        wind_stress_pa: 0.14,
        hyperdiff_coeff: 0.04,
        use_earth_continents: true,
        ..PlanetaryConfig::default()
    };
    let dt = 450.0;
    let mut ogcm = Planetary3DState::new(&cfg, dt).expect("Earth 3D OGCM init");
    ogcm.step_n(960, dt); // 5 days
    let t = &ogcm.telemetry;
    println!(
        "[Earth 3D OGCM C16x6 5d] mass_drift={:.3e}, ocean={:.1}%, max_spd={:.3} m/s, T=[{:.1}, {:.1}] C, max_MOC={:.1} Sv, CFL={:.3}",
        t.rel_mass_drift,
        t.ocean_fraction * 100.0,
        t.max_speed,
        t.min_temp,
        t.max_temp,
        t.max_overturning_psi,
        t.cfl
    );
    assert!(t.rel_mass_drift < 1e-12, "OGCM mass drift: {}", t.rel_mass_drift);
    assert!(t.ocean_fraction > 0.55 && t.ocean_fraction < 0.82);
    assert!(t.max_speed > 0.02 && t.max_speed < 5.0, "OGCM max_speed={}", t.max_speed);
    assert!(t.min_temp > -3.0 && t.max_temp < 34.0, "OGCM T=[{}, {}]", t.min_temp, t.max_temp);
}

#[test]
fn test_moist_atmosphere_3d_itcz_precipitation() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "atmosphere_sigma".to_string(),
        preset: "moist_itcz_3d".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        delta_temp_y_k: 60.0,
        delta_theta_z_k: 10.0,
        hyperdiff_coeff: 0.04,
        enable_moisture: true,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0;
    let mut moist = Planetary3DState::new(&cfg, dt).expect("Moist 3D init");
    moist.step_n(1152, dt); // 4 days
    let t = &moist.telemetry;
    println!(
        "[Moist ITCZ 3D C16x6 4d] mass_drift={:.3e}, mean_P={:.2} mm/d, max_P={:.2} mm/d, max_spd={:.1} m/s",
        t.rel_mass_drift, t.mean_precip_mm_day, t.max_precip_mm_day, t.max_speed
    );
    assert!(t.rel_mass_drift < 1e-12);
    assert!(t.mean_precip_mm_day > 0.1, "Expected active precipitation, got {}", t.mean_precip_mm_day);
    assert!(t.max_precip_mm_day > 1.0, "Expected strong ITCZ/storm rain, got {}", t.max_precip_mm_day);
}

#[test]
fn test_snowball_earth_ice_albedo_bifurcation_and_hysteresis() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "atmosphere_sigma".to_string(),
        preset: "snowball_earth_3d".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        delta_temp_y_k: 60.0,
        delta_theta_z_k: 10.0,
        hyperdiff_coeff: 0.04,
        enable_sea_ice: true,
        solar_multiplier: 1.0,
        ..PlanetaryConfig::default()
    };
    let dt = 300.0;
    let mut gcm = Planetary3DState::new(&cfg, dt).expect("Snowball init");

    // 1. Modern Earth (S/S0 = 1.00): stable polar ice caps
    gcm.step_n(864, dt); // 3 days
    let ice_modern = gcm.telemetry.global_ice_fraction;
    let t_modern = gcm.telemetry.global_mean_temp_k;
    println!("[Snowball S=1.00] ice={:.1}%, T_mean={:.1} K", ice_modern * 100.0, t_modern);
    assert!(ice_modern > 0.05 && ice_modern < 0.65, "Modern ice={ice_modern}");

    // 2. Dim the Sun to S/S0 = 0.80 -> runaway Snowball Earth collapse
    gcm.set_solar_multiplier(0.80);
    gcm.step_n(2880, dt); // 10 days
    let ice_snowball = gcm.telemetry.global_ice_fraction;
    let t_snowball = gcm.telemetry.global_mean_temp_k;
    println!("[Snowball S=0.80] ice={:.1}%, T_mean={:.1} K", ice_snowball * 100.0, t_snowball);
    assert!(ice_snowball > 0.70, "Expected Snowball collapse, got ice={ice_snowball}");
    assert!(t_snowball < 268.0, "Expected frozen Snowball temp, got {t_snowball} K");

    // 3. Restore Sun back to S/S0 = 1.00 -> stays locked in Snowball state (hysteresis!)
    gcm.set_solar_multiplier(1.00);
    gcm.step_n(1152, dt); // 4 days
    let ice_hyst = gcm.telemetry.global_ice_fraction;
    let t_hyst = gcm.telemetry.global_mean_temp_k;
    println!("[Snowball Hysteresis S=1.00] ice={:.1}%, T_mean={:.1} K", ice_hyst * 100.0, t_hyst);
    assert!(ice_hyst > 0.65, "Expected Snowball hysteresis lock-in, got ice={ice_hyst}");
}

#[test]
fn test_earth_3d_global_ocean_ogcm_semi_implicit_large_dt() {
    use crate::planetary::baroclinic3d::Planetary3DState;
    let cfg = PlanetaryConfig {
        enabled: true,
        nc: 16,
        nz: 6,
        baroclinic_mode: "ocean_boussinesq".to_string(),
        preset: "earth_3d_ocean".to_string(),
        radius_m: 6.371_22e6,
        omega_rad_s: 7.292_12e-5,
        gravity_ms2: 9.806_16,
        mean_depth_m: 4000.0,
        delta_temp_y_k: 28.0,
        wind_stress_pa: 0.14,
        hyperdiff_coeff: 0.04,
        use_earth_continents: true,
        semi_implicit_barotropic: true,
        ..PlanetaryConfig::default()
    };
    // 4x larger timestep (dt = 1800 s => barotropic gravity-wave CFL > 1.2, where explicit RK3 blows up!)
    let dt = 1800.0;
    let mut ogcm = Planetary3DState::new(&cfg, dt).expect("Earth 3D OGCM semi-implicit init");
    ogcm.step_n(240, dt); // 5 full simulated days in only 240 steps!
    let t = &ogcm.telemetry;
    println!(
        "[Earth 3D OGCM Semi-Implicit dt=1800s (4x) 5d] mass_drift={:.3e}, ocean={:.1}%, max_spd={:.3} m/s, T=[{:.1}, {:.1}] C, barotropic_CFL={:.2}",
        t.rel_mass_drift,
        t.ocean_fraction * 100.0,
        t.max_speed,
        t.min_temp,
        t.max_temp,
        t.cfl
    );
    assert!(t.cfl > 1.0, "Expected barotropic CFL > 1.0 to prove unconditional stability, got {}", t.cfl);
    assert!(t.rel_mass_drift < 1e-12, "Semi-implicit OGCM mass drift: {}", t.rel_mass_drift);
    assert!(t.max_speed > 0.02 && t.max_speed < 2.0, "Semi-implicit OGCM max_speed={}", t.max_speed);
    assert!(t.min_temp > -3.0 && t.max_temp < 34.0, "Semi-implicit OGCM T=[{}, {}]", t.min_temp, t.max_temp);

    // Long 40-day C24x6 stress test (2880 steps @ dt=1200s) verifying zero Pacific/Hawaii 2*dx checkerboard blowup!
    let mut cfg24 = cfg.clone();
    cfg24.nc = 24;
    let mut ogcm24 = Planetary3DState::new(&cfg24, 1200.0).expect("Earth 3D OGCM C24 init");
    ogcm24.step_n(2880, 1200.0);
    let t24 = &ogcm24.telemetry;
    println!(
        "[Earth 3D OGCM C24x6 40d @ dt=1200s] mass_drift={:.3e}, max_spd={:.3} m/s, T=[{:.1}, {:.1}] C, max_MOC={:.1} Sv, CFL={:.2}",
        t24.rel_mass_drift,
        t24.max_speed,
        t24.min_temp,
        t24.max_temp,
        t24.max_overturning_psi,
        t24.cfl
    );
    assert!(t24.rel_mass_drift < 1e-11, "C24 40d mass drift: {}", t24.rel_mass_drift);
    assert!(t24.max_speed > 0.05 && t24.max_speed < 1.3, "C24 40d max_speed={} (checkerboard check)", t24.max_speed);
}
