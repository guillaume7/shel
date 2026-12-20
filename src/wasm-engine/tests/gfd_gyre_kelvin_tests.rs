//! Wave 4 Stream B1 integration & physics tests:
//! 1. Stommel western boundary intensification (`max|v|_west > 2.5 * max|v|_east`)
//! 2. Coastal Kelvin wave propagation speed (±8% of sqrt(gH)), direction (NH vs SH), & offshore trapping
//! 3. Equatorial Kelvin wave strictly eastward propagation & negligible westward leakage
//! 4. Uniform wind bit-for-bit parity with `momentum::compute_wind_stress` & `ShelEngine`
//! 5. Periodic E-W channel wrapping & active geostrophic inflow OBC preserving background U0 & eta_geo(y)

use std::collections::HashMap;

use shel_wasm_engine::config::{
    AdvectionConfig, BackgroundInflowConfig, BathymetryConfig, BottomFrictionConfig,
    BoundaryConditionsConfig, BoundarySidesConfig, CoriolisConfig, ExternalEtaConfig, GridConfig,
    InitialElevationConfig, InitialVelocityConfig, PhysicsConfig, ScenarioConfig,
    SideBoundaryConfig, SpongeConfig, TimeConfig, TracerConfig, WettingDryingConfig, WindConfig,
    WindPatternConfig, ViscosityConfig,
};
use shel_wasm_engine::forcing_presets::{
    apply_periodic_ew_eta, apply_periodic_ew_uv, build_coastal_kelvin_ic,
    build_equatorial_kelvin_ic, compute_geostrophic_eta_profile, run_gfd_step_with_forcing,
    wind_stress_u_at, wind_stress_v_at,
};
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::momentum::compute_wind_stress;
use shel_wasm_engine::stepper::SolverWorkspace;
use shel_wasm_engine::ShelEngine;

fn make_side(kind: &str) -> SideBoundaryConfig {
    SideBoundaryConfig {
        kind: kind.to_string(),
        tangential_radiation: kind == "radiative" || kind == "flather",
        sponge: SpongeConfig {
            enabled: false,
            width_cells: 4,
            gamma: 0.05,
        },
        external_eta: ExternalEtaConfig::default(),
    }
}

fn base_scenario(nx: usize, ny: usize, dx: f64, dy: f64, dt: f64, depth0: f64) -> ScenarioConfig {
    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth0".to_string(), depth0);

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: "b1-test".to_string(),
        name: "B1 Test".to_string(),
        description: String::new(),
        grid: GridConfig {
            nx,
            ny,
            dx,
            dy,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt,
            num_steps: 100,
            asselin_nu: 0.1,
            integrator: "leapfrog_asselin".to_string(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1033.0,
            coriolis: CoriolisConfig {
                enabled: true,
                mode: "f_plane".to_string(),
                f0: 1.0e-4,
                beta: 0.0,
                latitude_deg: None,
            },
            viscosity: ViscosityConfig {
                enabled: false,
                nu: 0.0,
                scheme: "laplacian_matlab".to_string(),
                noslip_wall_stress: false,
            },
            advection: AdvectionConfig {
                enabled: false,
                scheme: "centered_flux_matlab".to_string(),
            },
            bottom_friction: BottomFrictionConfig {
                scheme: "none".to_string(),
                linear_drag_r: 0.0,
                roughness_lb: 0.01,
                karman: 0.4,
            },
            wind: WindConfig {
                enabled: false,
                scheme: "matlab_piecewise".to_string(),
                u_wind: 0.0,
                v_wind: 0.0,
                rho_air: 1.225,
            },
            boussinesq_dispersion: false,
        },
        boundary_conditions: BoundaryConditionsConfig {
            open_boundary_numerics: "matlab".to_string(),
            noslip_walls: false,
            sides: BoundarySidesConfig {
                north: make_side("closed_freeslip"),
                south: make_side("closed_freeslip"),
                east: make_side("closed_freeslip"),
                west: make_side("closed_freeslip"),
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: false,
            h_dry: 0.05,
            h_min: 1.0e-4,
            drag_ramp_depth: 0.25,
        },
        bathymetry: BathymetryConfig {
            preset: "flat".to_string(),
            params: bathy_params,
            custom_depth: None,
        },
        initial_elevation: InitialElevationConfig {
            preset: "flat".to_string(),
            params: HashMap::new(),
            custom_eta: None,
        },
        initial_velocity: InitialVelocityConfig {
            preset: "zero".to_string(),
            params: HashMap::new(),
        },
        tracer: TracerConfig {
            enabled: false,
            diffusivity_k: 0.0,
            init_preset: "cylinder".to_string(),
            params: HashMap::new(),
            custom_tracer: None,
            adaptive_dttr: false,
            advection_scheme: "tvd_mc".to_string(),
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

/// 1. Stommel Western Boundary Intensification Proof:
/// Single-gyre cosine wind curl on a closed beta-plane basin with linear bottom drag
/// must crowd meridional transport into the Western wall (`max|v|_west > 2.5 * max|v|_east`),
/// whereas an identical f-plane (`beta = 0`) basin remains symmetric!
#[test]
fn stommel_western_boundary_intensification() {
    let run_basin = |beta: f64| -> (f64, f64, f64, f64) {
        let mut cfg = base_scenario(48, 48, 50_000.0, 50_000.0, 180.0, 500.0);
        cfg.physics.coriolis = CoriolisConfig {
            enabled: true,
            mode: if beta != 0.0 {
                "beta_plane".to_string()
            } else {
                "f_plane".to_string()
            },
            f0: 7.0e-5,
            beta,
            latitude_deg: Some(28.7),
        };
        cfg.physics.bottom_friction.scheme = "linear".to_string();
        cfg.physics.bottom_friction.linear_drag_r = 2.0e-3; // delta_S = r/(beta*H) = 200 km = 4*dx
        cfg.physics.viscosity.enabled = true;
        cfg.physics.viscosity.nu = 4_000.0;
        cfg.physics.wind.enabled = true;
        cfg.wind_pattern = Some(WindPatternConfig {
            kind: "single_gyre_cosine".to_string(),
            tau0: 0.12,
            gyre_lobes: Some(1),
        });

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![500.0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);

        let mut eta = vec![0.0; grid.nt()];
        let mut h = d.clone();
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);

        let steps = 2200;
        for step in 1..=steps {
            let t_next = (step as f64) * cfg.time.dt;
            assert!(
                run_gfd_step_with_forcing(&mut eta, &mut h, &mut u, &mut v, &d, &mut ws, &grid, &cfg, t_next),
                "Stommel run blew up at step {step}"
            );
        }

        let nx = grid.nx;
        let ny = grid.ny;
        let mut max_v_west = 0.0_f64;
        let mut max_v_east = 0.0_f64;
        let mut signed_west_peak = 0.0_f64;
        let mut signed_east_mean = 0.0_f64;
        let mut east_count = 0usize;

        for j in (ny / 4)..(3 * ny / 4) {
            for i in 1..(nx / 4) {
                let val = v[grid.idx_v(j, i)];
                if val.abs() > max_v_west {
                    max_v_west = val.abs();
                    signed_west_peak = val;
                }
            }
            for i in (3 * nx / 4)..(nx - 1) {
                let val = v[grid.idx_v(j, i)];
                max_v_east = max_v_east.max(val.abs());
                signed_east_mean += val;
                east_count += 1;
            }
        }
        signed_east_mean /= east_count.max(1) as f64;
        (max_v_west, max_v_east, signed_west_peak, signed_east_mean)
    };

    let (w_beta, e_beta, w_signed, e_mean) = run_basin(2.0e-11);
    let ratio_beta = w_beta / e_beta.max(1.0e-12);
    assert!(
        w_beta > 2.5 * e_beta,
        "Expected Stommel western intensification > 2.5x: max|v|_west={w_beta:.5}, max|v|_east={e_beta:.5}, ratio={ratio_beta:.2}"
    );
    assert!(
        w_signed > 0.0 && e_mean < 0.0,
        "Expected northward WBC (v>0) and southward eastern Sverdrup return (v<0): west_peak={w_signed:.5}, east_mean={e_mean:.5}"
    );

    // Control: beta = 0 f-plane basin must remain symmetric
    let (w_f, e_f, _, _) = run_basin(0.0);
    let sym_ratio = w_f / e_f.max(1.0e-12);
    assert!(
        (sym_ratio - 1.0).abs() < 0.15,
        "Expected symmetric f-plane gyre (beta=0): max|v|_west={w_f:.5}, max|v|_east={e_f:.5}, ratio={sym_ratio:.3}"
    );
}

/// 2. Coastal Kelvin Wave Direction, Speed (±8% of sqrt(gH)), & Offshore Trapping.
#[test]
fn coastal_kelvin_wave_speed_direction_and_trapping() {
    let run_coastal = |f0: f64, x0: f64| -> (f64, f64, f64, f64) {
        let depth0 = 10.0;
        let dx = 10_000.0;
        let dt = 300.0;
        let mut cfg = base_scenario(120, 48, dx, dx, dt, depth0);
        cfg.physics.coriolis = CoriolisConfig {
            enabled: true,
            mode: "f_plane".to_string(),
            f0,
            beta: 0.0,
            latitude_deg: None,
        };
        cfg.boundary_conditions.sides = BoundarySidesConfig {
            south: make_side("closed_freeslip"),
            north: make_side("flather"),
            east: make_side("flather"),
            west: make_side("flather"),
        };
        cfg.initial_elevation.preset = "coastal_kelvin_pulse".to_string();
        cfg.initial_elevation.params.insert("amp".to_string(), 0.10);
        cfg.initial_elevation.params.insert("x0".to_string(), x0);
        cfg.initial_elevation
            .params
            .insert("sigma_x".to_string(), 80_000.0);

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![depth0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);

        let (mut eta, mut u, mut v) = build_coastal_kelvin_ic(&grid, &cfg, &d);
        let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, dt);

        let centroid_x = |eta_arr: &[f64]| -> f64 {
            let mut num = 0.0;
            let mut den = 0.0;
            // Measure along near-coast strip j = 0..3 where Kelvin energy is concentrated
            for j in 0..3 {
                for i in 2..(grid.nx - 2) {
                    let e = eta_arr[grid.idx_t(j, i)].max(0.0);
                    let w = e * e;
                    num += w * grid.x_t[grid.idx_t(j, i)];
                    den += w;
                }
            }
            num / den.max(1.0e-18)
        };

        let x_start = centroid_x(&eta);
        let steps = 150;
        for step in 1..=steps {
            let t_next = (step as f64) * dt;
            assert!(
                run_gfd_step_with_forcing(&mut eta, &mut h, &mut u, &mut v, &d, &mut ws, &grid, &cfg, t_next),
                "Coastal Kelvin run blew up at step {step}"
            );
        }
        let x_end = centroid_x(&eta);
        let elapsed = (steps as f64) * dt;
        let speed = (x_end - x_start) / elapsed;

        // Check offshore trapping: max coastal |eta| (j=0..2) vs offshore (j >= 32, y > 3.2 Rd)
        let mut coast_max = 0.0_f64;
        let mut offshore_max = 0.0_f64;
        for i in 2..(grid.nx - 2) {
            for j in 0..3 {
                coast_max = coast_max.max(eta[grid.idx_t(j, i)].abs());
            }
            for j in 32..(grid.ny - 2) {
                offshore_max = offshore_max.max(eta[grid.idx_t(j, i)].abs());
            }
        }
        (speed, (cfg.physics.gravity * depth0).sqrt(), coast_max, offshore_max)
    };

    // Northern Hemisphere (f > 0): Eastward along Southern wall (coast on right)
    let (c_nh, c_exact, coast_max, offshore_max) = run_coastal(1.0e-4, 250_000.0);
    let rel_err_nh = ((c_nh - c_exact) / c_exact).abs();
    assert!(
        c_nh > 0.0 && rel_err_nh <= 0.08,
        "NH Coastal Kelvin speed mismatch: c_meas={c_nh:.3} m/s, c_exact={c_exact:.3} m/s, rel_err={:.2}%",
        rel_err_nh * 100.0
    );
    assert!(
        coast_max > 0.03 && offshore_max < 0.15 * coast_max,
        "Coastal Kelvin wave failed offshore trapping: coast_max={coast_max:.4}, offshore_max={offshore_max:.4}"
    );

    // Southern Hemisphere (f < 0): Westward along Southern wall (coast on left)
    let (c_sh, _, _, _) = run_coastal(-1.0e-4, 950_000.0);
    let rel_err_sh = ((c_sh + c_exact) / c_exact).abs();
    assert!(
        c_sh < 0.0 && rel_err_sh <= 0.08,
        "SH Coastal Kelvin speed mismatch: c_meas={c_sh:.3} m/s, expected=-{c_exact:.3} m/s, rel_err={:.2}%",
        rel_err_sh * 100.0
    );
}

/// 3. Equatorial Kelvin Wave Strictly Eastward Propagation (f0 = 0, beta > 0).
#[test]
fn equatorial_kelvin_wave_strictly_eastward() {
    let depth0 = 10.0;
    let dx = 80_000.0;
    let dt = 2_500.0;
    let x0 = 2_400_000.0;
    let sigma_x = 640_000.0;

    let mut cfg = base_scenario(120, 48, dx, dx, dt, depth0);
    cfg.physics.coriolis = CoriolisConfig {
        enabled: true,
        mode: "beta_plane".to_string(),
        f0: 0.0,
        beta: 2.28e-11,
        latitude_deg: Some(0.0),
    };
    cfg.boundary_conditions.sides = BoundarySidesConfig {
        south: make_side("closed_freeslip"),
        north: make_side("closed_freeslip"),
        east: make_side("flather"),
        west: make_side("flather"),
    };
    cfg.initial_elevation.preset = "equatorial_kelvin".to_string();
    cfg.initial_elevation.params.insert("amp".to_string(), 0.15);
    cfg.initial_elevation.params.insert("x0".to_string(), x0);
    cfg.initial_elevation
        .params
        .insert("sigma_x".to_string(), sigma_x);

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![depth0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);

    let (mut eta, mut u, mut v) = build_equatorial_kelvin_ic(&grid, &cfg, &d);
    let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
    let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, dt);

    let j_eq = grid.ny / 2;
    let centroid_eq = |eta_arr: &[f64]| -> f64 {
        let mut num = 0.0;
        let mut den = 0.0;
        for j in (j_eq - 2)..=(j_eq + 2) {
            for i in 2..(grid.nx - 2) {
                let e = eta_arr[grid.idx_t(j, i)].max(0.0);
                let w = e * e;
                num += w * grid.x_t[grid.idx_t(j, i)];
                den += w;
            }
        }
        num / den.max(1.0e-18)
    };

    let x_start = centroid_eq(&eta);
    let steps = 160;
    for step in 1..=steps {
        let t_next = (step as f64) * dt;
        assert!(
            run_gfd_step_with_forcing(&mut eta, &mut h, &mut u, &mut v, &d, &mut ws, &grid, &cfg, t_next),
            "Equatorial Kelvin run blew up at step {step}"
        );
    }
    let x_end = centroid_eq(&eta);
    let elapsed = (steps as f64) * dt;
    let c_meas = (x_end - x_start) / elapsed;
    let c_exact = (cfg.physics.gravity * depth0).sqrt();
    let rel_err = ((c_meas - c_exact) / c_exact).abs();

    assert!(
        c_meas > 0.0 && rel_err <= 0.08,
        "Equatorial Kelvin speed mismatch: c_meas={c_meas:.3} m/s, c_exact={c_exact:.3} m/s, rel_err={:.2}%",
        rel_err * 100.0
    );

    // Verify negligible westward energy leakage (west of initial x0)
    let mut energy_total = 0.0;
    let mut energy_west = 0.0;
    let mut eq_peak = 0.0_f64;
    let mut wall_peak = 0.0_f64;
    for j in 0..grid.ny {
        for i in 0..grid.nx {
            let idx = grid.idx_t(j, i);
            let e2 = eta[idx] * eta[idx];
            energy_total += e2;
            if grid.x_t[idx] < x0 {
                energy_west += e2;
            }
            if (j as isize - j_eq as isize).abs() <= 2 {
                eq_peak = eq_peak.max(eta[idx].abs());
            }
            if j <= 1 || j >= grid.ny - 2 {
                wall_peak = wall_peak.max(eta[idx].abs());
            }
        }
    }
    let west_frac = energy_west / energy_total.max(1.0e-18);
    assert!(
        west_frac < 0.05,
        "Equatorial Kelvin leaked too much energy westward: west_frac={:.2}%",
        west_frac * 100.0
    );
    assert!(
        eq_peak > 0.05 && wall_peak < 0.10 * eq_peak,
        "Equatorial Kelvin failed equatorial trapping: eq_peak={eq_peak:.4}, wall_peak={wall_peak:.4}"
    );
}

/// 4. Uniform Wind Pattern Bit-for-Bit Parity with `momentum::compute_wind_stress` & `ShelEngine`.
#[test]
fn uniform_wind_matches_momentum_bit_for_bit() {
    for &(scheme, uw, vw) in &[
        ("matlab_piecewise", 4.5, -2.1),
        ("matlab_piecewise", 14.0, 6.0),
        ("constant_cd", 10.0, -5.0),
    ] {
        let mut cfg = base_scenario(16, 12, 1000.0, 1000.0, 5.0, 50.0);
        cfg.physics.wind = WindConfig {
            enabled: true,
            scheme: scheme.to_string(),
            u_wind: uw,
            v_wind: vw,
            rho_air: 1.225,
        };
        let grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);

        let (ref_tu, ref_tv) = compute_wind_stress(uw, vw, cfg.physics.rho0, 1.225, scheme);

        // Case A: wind_pattern = None
        cfg.wind_pattern = None;
        for j in 0..grid.ny {
            for i in 0..=grid.nx {
                assert_eq!(
                    wind_stress_u_at(j, i, &grid, &cfg).to_bits(),
                    ref_tu.to_bits(),
                    "wind_pattern=None U mismatch at ({j},{i})"
                );
            }
        }
        for j in 0..=grid.ny {
            for i in 0..grid.nx {
                assert_eq!(
                    wind_stress_v_at(j, i, &grid, &cfg).to_bits(),
                    ref_tv.to_bits(),
                    "wind_pattern=None V mismatch at ({j},{i})"
                );
            }
        }

        // Case B: wind_pattern = Some("uniform")
        cfg.wind_pattern = Some(WindPatternConfig {
            kind: "uniform".to_string(),
            tau0: 0.0,
            gyre_lobes: None,
        });
        for j in 0..grid.ny {
            for i in 0..=grid.nx {
                assert_eq!(
                    wind_stress_u_at(j, i, &grid, &cfg).to_bits(),
                    ref_tu.to_bits(),
                    "wind_pattern=uniform U mismatch at ({j},{i})"
                );
            }
        }
        for j in 0..=grid.ny {
            for i in 0..grid.nx {
                assert_eq!(
                    wind_stress_v_at(j, i, &grid, &cfg).to_bits(),
                    ref_tv.to_bits(),
                    "wind_pattern=uniform V mismatch at ({j},{i})"
                );
            }
        }
    }

    // End-to-end bit-for-bit parity against ShelEngine::step_n on a wind-driven basin
    let mut cfg = base_scenario(16, 12, 1000.0, 1000.0, 4.0, 50.0);
    cfg.physics.wind = WindConfig {
        enabled: true,
        scheme: "matlab_piecewise".to_string(),
        u_wind: 12.0,
        v_wind: -4.0,
        rho_air: 1.225,
    };
    cfg.wind_pattern = Some(WindPatternConfig {
        kind: "uniform".to_string(),
        tau0: 0.0,
        gyre_lobes: None,
    });

    let mut engine = ShelEngine::from_config(cfg.clone());
    assert!(engine.step_n(20));

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![50.0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, false, false);
    let mut eta = vec![0.0; grid.nt()];
    let mut h = d.clone();
    let mut u = vec![0.0; grid.nu()];
    let mut v = vec![0.0; grid.nv()];
    let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);
    for step in 1..=20 {
        assert!(run_gfd_step_with_forcing(
            &mut eta,
            &mut h,
            &mut u,
            &mut v,
            &d,
            &mut ws,
            &grid,
            &cfg,
            (step as f64) * cfg.time.dt
        ));
    }

    for k in 0..grid.nt() {
        assert_eq!(eta[k].to_bits(), engine.eta_slice()[k].to_bits());
    }
    for k in 0..grid.nu() {
        assert_eq!(u[k].to_bits(), engine.u_slice()[k].to_bits());
    }
    for k in 0..grid.nv() {
        assert_eq!(v[k].to_bits(), engine.v_slice()[k].to_bits());
    }
}

/// 5. Periodic E-W Wrapping & Active Geostrophic Inflow OBC Preserve Background Speed U0 & eta_geo(y).
#[test]
fn periodic_ew_and_geostrophic_inflow_preserve_background_u0() {
    let u0 = 0.5;
    let depth0 = 20.0;

    // --- Part A: Periodic E-W rotating geostrophic channel preserves U0 and eta_geo(y) ---
    {
        let mut cfg = base_scenario(40, 20, 1000.0, 1000.0, 20.0, depth0);
        cfg.physics.coriolis = CoriolisConfig {
            enabled: true,
            mode: "f_plane".to_string(),
            f0: 1.0e-4,
            beta: 0.0,
            latitude_deg: Some(43.3),
        };
        cfg.physics.advection.enabled = true;
        cfg.boundary_conditions.sides = BoundarySidesConfig {
            north: make_side("closed_freeslip"),
            south: make_side("closed_freeslip"),
            east: make_side("periodic"),
            west: make_side("periodic"),
        };
        cfg.background_inflow = Some(BackgroundInflowConfig {
            enabled: true,
            u0,
            v0: Some(0.0),
            geostrophic_eta: true,
        });

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![depth0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);

        let mut eta = vec![0.0; grid.nt()];
        for j in 0..grid.ny {
            let e_geo = compute_geostrophic_eta_profile(j, &grid, &cfg);
            for i in 0..grid.nx {
                eta[grid.idx_t(j, i)] = e_geo;
            }
        }
        let mut u = vec![u0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        apply_periodic_ew_eta(&mut eta, &grid);
        apply_periodic_ew_uv(&mut u, &mut v, &grid);
        let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);

        for step in 1..=120 {
            assert!(run_gfd_step_with_forcing(
                &mut eta,
                &mut h,
                &mut u,
                &mut v,
                &d,
                &mut ws,
                &grid,
                &cfg,
                (step as f64) * cfg.time.dt
            ));
        }

        let max_u_err = u.iter().map(|&val| (val - u0).abs()).fold(0.0_f64, f64::max);
        let max_v = v.iter().map(|&val| val.abs()).fold(0.0_f64, f64::max);
        assert!(
            max_u_err < 1.0e-10,
            "Periodic E-W geostrophic channel drifted from U0={u0}: max_u_err={max_u_err:.3e}"
        );
        assert!(
            max_v < 1.0e-10,
            "Periodic E-W geostrophic channel developed spurious v: max_v={max_v:.3e}"
        );
    }

    // --- Part B: Periodic E-W wave wrap conserves interior volume ---
    {
        let mut cfg = base_scenario(40, 12, 1000.0, 1000.0, 15.0, depth0);
        cfg.physics.coriolis.enabled = false;
        cfg.boundary_conditions.sides = BoundarySidesConfig {
            north: make_side("closed_freeslip"),
            south: make_side("closed_freeslip"),
            east: make_side("periodic"),
            west: make_side("periodic"),
        };

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![depth0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);

        // Place eastward-moving 1D gravity wave near the East boundary so it wraps into West
        let c = (cfg.physics.gravity * depth0).sqrt();
        let x0 = (grid.nx as f64 - 6.0) * grid.dx;
        let sx = 3.0 * grid.dx;
        let mut eta = vec![0.0; grid.nt()];
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        for j in 0..grid.ny {
            for i in 1..(grid.nx - 1) {
                let dx_c = grid.x_t[grid.idx_t(j, i)] - x0;
                eta[grid.idx_t(j, i)] = 0.2 * (-dx_c * dx_c / (2.0 * sx * sx)).exp();
            }
            for i in 1..grid.nx {
                let x_u = (i as f64) * grid.dx;
                let dx_c = x_u - x0;
                u[grid.idx_u(j, i)] = (c / depth0) * 0.2 * (-dx_c * dx_c / (2.0 * sx * sx)).exp();
            }
        }
        apply_periodic_ew_eta(&mut eta, &grid);
        apply_periodic_ew_uv(&mut u, &mut v, &grid);
        let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);

        let interior_vol = |e: &[f64]| -> f64 {
            let mut s = 0.0;
            for j in 0..grid.ny {
                for i in 1..(grid.nx - 1) {
                    s += e[grid.idx_t(j, i)];
                }
            }
            s * grid.dx * grid.dy
        };
        let vol0 = interior_vol(&eta);

        // Run ~120 steps (~1800 s -> ~25 km, wraps cleanly across the East seam into West interior!)
        for step in 1..=120 {
            assert!(run_gfd_step_with_forcing(
                &mut eta,
                &mut h,
                &mut u,
                &mut v,
                &d,
                &mut ws,
                &grid,
                &cfg,
                (step as f64) * cfg.time.dt
            ));
        }
        let vol1 = interior_vol(&eta);
        let rel_vol_err = ((vol1 - vol0) / vol0.abs().max(1.0)).abs();
        assert!(
            rel_vol_err < 1.0e-3,
            "Periodic E-W wrap lost volume: vol0={vol0:.2}, vol1={vol1:.2}, rel_err={rel_vol_err:.4e}"
        );
        // Verify wrapped peak has arrived in western half of domain
        let west_peak = (1..(grid.nx / 2))
            .map(|i| eta[grid.idx_t(grid.ny / 2, i)])
            .fold(0.0_f64, f64::max);
        assert!(
            west_peak > 0.08,
            "Pulse did not wrap cleanly across East->West periodic seam: west_peak={west_peak:.4}"
        );
    }

    // --- Part C: Active inflow_geostrophic OBC + sponge preserves U0 & eta_geo(y) ---
    {
        let mut cfg = base_scenario(48, 24, 1000.0, 1000.0, 20.0, depth0);
        cfg.physics.coriolis = CoriolisConfig {
            enabled: true,
            mode: "f_plane".to_string(),
            f0: 1.0e-4,
            beta: 0.0,
            latitude_deg: Some(43.3),
        };
        cfg.physics.advection.enabled = true;
        let mut west = make_side("inflow_geostrophic");
        west.sponge = SpongeConfig {
            enabled: true,
            width_cells: 5,
            gamma: 0.08,
        };
        let mut east = make_side("inflow_geostrophic");
        east.sponge = SpongeConfig {
            enabled: true,
            width_cells: 5,
            gamma: 0.08,
        };
        cfg.boundary_conditions.sides = BoundarySidesConfig {
            north: make_side("closed_freeslip"),
            south: make_side("closed_freeslip"),
            east,
            west,
        };
        cfg.background_inflow = Some(BackgroundInflowConfig {
            enabled: true,
            u0,
            v0: Some(0.0),
            geostrophic_eta: true,
        });

        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let d = vec![depth0; grid.nt()];
        grid.rebuild_masks_from_depth(&d, false, false);

        let mut eta = vec![0.0; grid.nt()];
        for j in 0..grid.ny {
            let e_geo = compute_geostrophic_eta_profile(j, &grid, &cfg);
            for i in 0..grid.nx {
                eta[grid.idx_t(j, i)] = e_geo;
            }
        }
        let mut u = vec![u0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut h: Vec<f64> = eta.iter().zip(d.iter()).map(|(&e, &b)| e + b).collect();
        let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);

        for step in 1..=150 {
            assert!(run_gfd_step_with_forcing(
                &mut eta,
                &mut h,
                &mut u,
                &mut v,
                &d,
                &mut ws,
                &grid,
                &cfg,
                (step as f64) * cfg.time.dt
            ));
        }

        let max_u_err = u.iter().map(|&val| (val - u0).abs()).fold(0.0_f64, f64::max);
        let mut max_eta_err = 0.0_f64;
        for j in 0..grid.ny {
            let e_geo = compute_geostrophic_eta_profile(j, &grid, &cfg);
            for i in 0..grid.nx {
                max_eta_err = max_eta_err.max((eta[grid.idx_t(j, i)] - e_geo).abs());
            }
        }
        assert!(
            max_u_err < 1.0e-8,
            "Active geostrophic inflow OBC failed to sustain U0={u0}: max_u_err={max_u_err:.3e}"
        );
        assert!(
            max_eta_err < 1.0e-8,
            "Active geostrophic inflow OBC failed to preserve eta_geo(y): max_eta_err={max_eta_err:.3e}"
        );
    }
}

/// 6. Double-Gyre Sinusoidal & Zonal Channel Jet wind-stress profiles & Munk spin-up stability.
#[test]
fn double_gyre_and_zonal_jet_wind_profiles_and_munk_stability() {
    let mut cfg = base_scenario(48, 48, 50_000.0, 50_000.0, 180.0, 500.0);
    cfg.physics.coriolis = CoriolisConfig {
        enabled: true,
        mode: "beta_plane".to_string(),
        f0: 7.0e-5,
        beta: 2.0e-11,
        latitude_deg: Some(28.7),
    };
    cfg.physics.viscosity.enabled = true;
    cfg.physics.viscosity.nu = 50_000.0;
    cfg.physics.bottom_friction.scheme = "linear".to_string();
    cfg.physics.bottom_friction.linear_drag_r = 3.0e-4;
    cfg.physics.wind.enabled = true;
    cfg.wind_pattern = Some(WindPatternConfig {
        kind: "double_gyre_sinusoidal".to_string(),
        tau0: 0.16,
        gyre_lobes: Some(2),
    });

    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let d = vec![500.0; grid.nt()];
    grid.rebuild_masks_from_depth(&d, true, false);

    // Check double-gyre sign pattern: trades (<0) at South & North, westerlies (>0) at mid-basin
    let tau_south = wind_stress_u_at(0, 10, &grid, &cfg);
    let tau_mid = wind_stress_u_at(grid.ny / 2, 10, &grid, &cfg);
    let tau_north = wind_stress_u_at(grid.ny - 1, 10, &grid, &cfg);
    assert!(tau_south < 0.0, "Expected westward trades near South wall: {tau_south}");
    assert!(tau_mid > 0.0, "Expected eastward westerlies near mid-basin: {tau_mid}");
    assert!(tau_north < 0.0, "Expected westward polar easterlies near North wall: {tau_north}");
    assert_eq!(wind_stress_v_at(10, 10, &grid, &cfg), 0.0);

    // Check zonal_channel_jet profile peaks at channel center and tapers toward walls
    let mut jet_cfg = cfg.clone();
    jet_cfg.wind_pattern = Some(WindPatternConfig {
        kind: "zonal_channel_jet".to_string(),
        tau0: 0.10,
        gyre_lobes: None,
    });
    let jet_edge = wind_stress_u_at(0, 10, &grid, &jet_cfg);
    let jet_center = wind_stress_u_at(grid.ny / 2, 10, &grid, &jet_cfg);
    assert!(jet_center > 0.0 && jet_edge > 0.0 && jet_center > 50.0 * jet_edge);

    // Run 400 steps of Munk double-gyre and verify stability & opposing WBC currents in S/N halves
    let mut eta = vec![0.0; grid.nt()];
    let mut h = d.clone();
    let mut u = vec![0.0; grid.nu()];
    let mut v = vec![0.0; grid.nv()];
    let mut ws = SolverWorkspace::new(&grid, &eta, &h, &u, &v, cfg.time.dt);
    for step in 1..=400 {
        assert!(run_gfd_step_with_forcing(
            &mut eta,
            &mut h,
            &mut u,
            &mut v,
            &d,
            &mut ws,
            &grid,
            &cfg,
            (step as f64) * cfg.time.dt
        ));
    }
    let v_sw = v[grid.idx_v(grid.ny / 4, 2)];
    let v_nw = v[grid.idx_v(3 * grid.ny / 4, 2)];
    assert!(
        v_sw > 0.0 && v_nw < 0.0,
        "Expected opposing subtropical (v>0) and subpolar (v<0) WBCs: v_sw={v_sw:.5}, v_nw={v_nw:.5}"
    );
}

