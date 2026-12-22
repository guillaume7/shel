//! Verification suite for Wave 3 Stream A3:
//! Shock-Capturing Finite-Volume Godunov Solver (HLL / Rusanov + Audusse Hydrostatic Reconstruction).

use shel_wasm_engine::config::{
    AdvectionConfig, BathymetryConfig, BottomFrictionConfig, BoundaryConditionsConfig,
    BoundarySidesConfig, CoriolisConfig, ExternalEtaConfig, FiniteVolumeConfig, GridConfig,
    InitialElevationConfig, InitialVelocityConfig, PhysicsConfig, ScenarioConfig,
    SideBoundaryConfig, SpongeConfig, TimeConfig, TracerConfig, ViscosityConfig,
    WettingDryingConfig, WindConfig,
};
use shel_wasm_engine::fv_riemann::{step_fv_riemann, FvFluxScheme, FvWorkspace};
use shel_wasm_engine::grid::Grid;
use std::collections::HashMap;

fn make_side(kind: &str) -> SideBoundaryConfig {
    SideBoundaryConfig {
        kind: kind.to_string(),
        tangential_radiation: false,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    }
}

fn make_base_config(
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
    dt: f64,
    reconstruction: &str,
    well_balanced: bool,
    side_kind: &str,
) -> ScenarioConfig {
    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: "fv-test".to_string(),
        name: "FV Test".to_string(),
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
            num_steps: 200,
            asselin_nu: 0.1,
            integrator: "fv_hll".to_string(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1033.0,
            coriolis: CoriolisConfig {
                enabled: false,
                mode: "f_plane".to_string(),
                f0: 0.0,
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
                enabled: true,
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
                north: make_side(side_kind),
                south: make_side(side_kind),
                east: make_side(side_kind),
                west: make_side(side_kind),
            },
        },
        wetting_drying: WettingDryingConfig {
            enabled: true,
            h_dry: 1.0e-4,
            h_min: 0.0,
            drag_ramp_depth: 0.0,
        },
        bathymetry: BathymetryConfig {
            preset: "flat".to_string(),
            params: HashMap::new(),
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
        finite_volume: Some(FiniteVolumeConfig {
            reconstruction: reconstruction.to_string(),
            well_balanced,
            dry_tolerance: 1.0e-6,
        }),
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

/// Test 1: Lake-at-Rest Well-Balancing over a steep submerged seamount + emergent dry island.
/// Verifies `max|eta| < 1e-14` (wet cells) and `max|u|, max|v| < 1e-14` over 200 steps
/// for both Rusanov and HLL (and both MUSCL minmod and piecewise constant).
#[test]
fn test_lake_at_rest_well_balancing() {
    let nx = 32;
    let ny = 24;
    let dx = 10.0;
    let dy = 10.0;
    let dt = 0.2;

    for scheme in [FvFluxScheme::Rusanov, FvFluxScheme::Hll] {
        for recon in ["piecewise_constant", "muscl_minmod"] {
            let cfg = make_base_config(nx, ny, dx, dy, dt, recon, true, "closed_freeslip");
            let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
            let nt = grid.nt();

            // Steep submerged seamount (left) + emergent dry island (right)
            let mut d = vec![0.0; nt];
            for j in 0..ny {
                for i in 0..nx {
                    let k = grid.idx_t(j, i);
                    let x = grid.x_t[k];
                    let y = grid.y_t[k];
                    let r1_sq = (x - 100.0).powi(2) + (y - 120.0).powi(2);
                    let r2_sq = (x - 220.0).powi(2) + (y - 120.0).powi(2);
                    let seamount = 8.5 * (-r1_sq / (2.0 * 25.0_f64.powi(2))).exp();
                    let island = 14.0 * (-r2_sq / (2.0 * 22.0_f64.powi(2))).exp();
                    d[k] = 10.0 - seamount - island; // negative d => emergent dry island (zb > 0)
                }
            }
            grid.rebuild_masks_from_depth(&d, false, true);

            // Flat lake at eta = 0 on wet cells; dry island cells have H = 0, eta = -d = zb > 0
            let mut h = vec![0.0; nt];
            let mut eta = vec![0.0; nt];
            let mut wet_initial = vec![false; nt];
            for k in 0..nt {
                if d[k] > 0.0 {
                    h[k] = d[k];
                    eta[k] = 0.0;
                    wet_initial[k] = true;
                } else {
                    h[k] = 0.0;
                    eta[k] = -d[k];
                    wet_initial[k] = false;
                }
            }
            assert!(
                wet_initial.iter().any(|&w| !w),
                "Test bathymetry must include emergent dry island cells"
            );

            let mut u = vec![0.0; grid.nu()];
            let mut v = vec![0.0; grid.nv()];
            let mut ws = FvWorkspace::new(&grid);

            for step in 0..200 {
                let ok = step_fv_riemann(
                    &mut eta, &mut h, &mut u, &mut v, &d, &grid, &cfg, &mut ws, scheme, 0.0,
                );
                assert!(ok, "NaN/Inf at step {step} for {scheme:?}/{recon}");
            }

            let mut max_eta_err = 0.0_f64;
            for k in 0..nt {
                if wet_initial[k] {
                    max_eta_err = max_eta_err.max(eta[k].abs());
                } else {
                    assert_eq!(h[k], 0.0, "Emergent dry cell got wet for {scheme:?}/{recon}");
                }
            }
            let max_u = u.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));
            let max_v = v.iter().fold(0.0_f64, |acc, &x| acc.max(x.abs()));

            assert!(
                max_eta_err < 1.0e-14,
                "Lake-at-rest violated for {scheme:?}/{recon}: max|eta| = {max_eta_err:.3e}"
            );
            assert!(
                max_u < 1.0e-14 && max_v < 1.0e-14,
                "Lake-at-rest velocity nonzero for {scheme:?}/{recon}: max|u|={max_u:.3e}, max|v|={max_v:.3e}"
            );
        }
    }
}

/// Test 2: Mass Conservation in a closed basin across a violent dam-break with wetting & drying.
/// Verifies `|sum(H(t)) - sum(H(0))| / sum(H(0)) < 1e-13`.
#[test]
fn test_mass_conservation_closed_basin_dambreak() {
    let nx = 64;
    let ny = 12;
    let dx = 5.0;
    let dy = 5.0;
    let dt = 0.1;

    for scheme in [FvFluxScheme::Rusanov, FvFluxScheme::Hll] {
        let cfg = make_base_config(nx, ny, dx, dy, dt, "muscl_minmod", true, "closed_freeslip");
        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let nt = grid.nt();

        // Sloping bed transitioning from submerged to dry beach + violent dam-break
        let mut d = vec![0.0; nt];
        let mut h = vec![0.0; nt];
        let mut eta = vec![0.0; nt];
        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                let frac = (i as f64) / ((nx - 1) as f64);
                d[k] = 2.0 - 3.0 * frac; // +2m on West -> -1m dry beach on East
                h[k] = if i < nx / 3 {
                    (5.0 + d[k]).max(0.0)
                } else {
                    0.0
                };
                eta[k] = h[k] - d[k];
            }
        }
        grid.rebuild_masks_from_depth(&d, false, true);

        let initial_mass: f64 = h.iter().sum();
        assert!(initial_mass > 0.0);

        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut ws = FvWorkspace::new(&grid);

        for step in 0..150 {
            let ok = step_fv_riemann(
                &mut eta, &mut h, &mut u, &mut v, &d, &grid, &cfg, &mut ws, scheme, 0.0,
            );
            assert!(ok, "NaN/Inf at step {step} for {scheme:?}");
        }

        let final_mass: f64 = h.iter().sum();
        let rel_err = (final_mass - initial_mass).abs() / initial_mass;
        assert!(
            rel_err < 1.0e-13,
            "Mass conservation violated for {scheme:?}: rel_err = {rel_err:.3e}"
        );
    }
}

/// Test 3: Positivity Preservation on a dry-bed Ritter dam-break (`H_L = 5m, H_R = 0m`).
/// Verifies `H >= 0` everywhere, zero NaNs, and realistic bore/rarefaction front propagation.
#[test]
fn test_positivity_dry_bed_ritter_dambreak() {
    let nx = 120;
    let ny = 4;
    let dx = 2.0;
    let dy = 2.0;
    let dt = 0.04; // CFL < 0.35 even at Ritter tip speed 2*sqrt(g*5) ~ 14 m/s
    let g = 9.81;
    let h_left = 5.0;

    let cfg = make_base_config(nx, ny, dx, dy, dt, "muscl_minmod", true, "closed_freeslip");
    let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
    let nt = grid.nt();
    let d = vec![0.0; nt]; // Flat bed zb = 0
    grid.rebuild_masks_from_depth(&d, false, true);

    let split_i = nx / 3;
    let x_dam = (split_i as f64) * dx;
    let mut h = vec![0.0; nt];
    let mut eta = vec![0.0; nt];
    for j in 0..ny {
        for i in 0..nx {
            let k = grid.idx_t(j, i);
            h[k] = if i < split_i { h_left } else { 0.0 };
            eta[k] = h[k] - d[k];
        }
    }

    let mut u = vec![0.0; grid.nu()];
    let mut v = vec![0.0; grid.nv()];
    let mut ws = FvWorkspace::new(&grid);

    let n_steps = 125; // t = 5.0 s
    for step in 0..n_steps {
        let ok = step_fv_riemann(
            &mut eta,
            &mut h,
            &mut u,
            &mut v,
            &d,
            &grid,
            &cfg,
            &mut ws,
            FvFluxScheme::Hll,
            0.0,
        );
        assert!(ok, "NaN/Inf at step {step}");
        for &hk in &h {
            assert!(hk >= 0.0 && hk.is_finite(), "Negative/non-finite H = {hk} at step {step}");
        }
    }

    // Check Ritter analytical rarefaction front propagation:
    // Analytical wet front tip is at x_dam + 2*sqrt(g*H_L)*t
    let t_end = (n_steps as f64) * dt;
    let c0 = (g * h_left).sqrt();
    let expected_front = x_dam + 2.0 * c0 * t_end;
    let j_mid = ny / 2;

    // Find rightmost cell with H > 1e-3 m
    let mut rightmost_wet_x = x_dam;
    for i in 0..nx {
        let k = grid.idx_t(j_mid, i);
        if h[k] > 1.0e-3 {
            rightmost_wet_x = grid.x_t[k];
        }
    }

    // Analytical depth at x = x_dam is (4/9)*H_L = 2.222 m
    let h_at_dam = h[grid.idx_t(j_mid, split_i)];
    let expected_h_dam = (4.0 / 9.0) * h_left;

    assert!(
        rightmost_wet_x > x_dam + 0.6 * (expected_front - x_dam)
            && rightmost_wet_x < expected_front + 6.0 * dx,
        "Ritter dry-bed front position out of bounds: got {rightmost_wet_x:.2}m, expected near {expected_front:.2}m"
    );
    assert!(
        (h_at_dam - expected_h_dam).abs() < 0.35,
        "Depth at dam x_dam should match Ritter (4/9)*H_L={expected_h_dam:.3}m, got {h_at_dam:.3}m"
    );
}

/// Test 4: HLL vs Rusanov Sharpness on an identical 1D wet-bed dam-break.
/// Asserts HLL produces a steeper (less diffused) shock front than Rusanov.
#[test]
fn test_hll_sharper_than_rusanov_on_dambreak() {
    let nx = 140;
    let ny = 4;
    let dx = 2.0;
    let dy = 2.0;
    let dt = 0.05;
    let n_steps = 120;

    let run_case = |scheme: FvFluxScheme| -> Vec<f64> {
        let cfg = make_base_config(
            nx,
            ny,
            dx,
            dy,
            dt,
            "piecewise_constant",
            true,
            "closed_freeslip",
        );
        let mut grid = Grid::new(&cfg.grid, &cfg.physics.coriolis);
        let nt = grid.nt();
        let d = vec![0.0; nt];
        grid.rebuild_masks_from_depth(&d, false, true);

        let split_i = nx / 2;
        let mut h = vec![0.0; nt];
        let mut eta = vec![0.0; nt];
        for j in 0..ny {
            for i in 0..nx {
                let k = grid.idx_t(j, i);
                h[k] = if i < split_i { 4.0 } else { 1.0 };
                eta[k] = h[k] - d[k];
            }
        }
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut ws = FvWorkspace::new(&grid);

        for _ in 0..n_steps {
            let ok = step_fv_riemann(
                &mut eta, &mut h, &mut u, &mut v, &d, &grid, &cfg, &mut ws, scheme, 0.0,
            );
            assert!(ok);
        }

        let j_mid = ny / 2;
        (0..nx).map(|i| h[grid.idx_t(j_mid, i)]).collect()
    };

    let h_rus = run_case(FvFluxScheme::Rusanov);
    let h_hll = run_case(FvFluxScheme::Hll);

    // Measure peak shock steepness max_i |dH/dx| in the right-going bore region (i > nx/2)
    let shock_slope = |profile: &[f64]| -> f64 {
        let mut max_grad = 0.0_f64;
        for i in (nx / 2 + 2)..(nx - 2) {
            let grad = (profile[i - 1] - profile[i]).abs() / dx;
            max_grad = max_grad.max(grad);
        }
        max_grad
    };

    let slope_rus = shock_slope(&h_rus);
    let slope_hll = shock_slope(&h_hll);

    assert!(
        slope_hll > slope_rus,
        "Expected HLL shock front to be steeper than Rusanov: slope_hll={slope_hll:.4}, slope_rus={slope_rus:.4}"
    );
}
