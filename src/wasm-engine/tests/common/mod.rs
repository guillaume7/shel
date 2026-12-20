//! Reusable 4-Tier Headless Numerical Verification Harness for SHEL WASM Engine.
//!
//! Used by Epic E5.0+ tests for Tier 1 (conservation, positivity, well-balancing),
//! Tier 2 (analytical benchmarks, MMS, convergence order), and Tier 4 (oracle parity).
#![allow(dead_code)]

use shel_wasm_engine::config::*;
use std::collections::HashMap;

/// Relative L2 norm `||actual - expected||_2 / ||expected||_2`
/// (falls back to absolute L2 norm when `||expected||_2 < 1e-12`).
pub fn l2_rel(actual: &[f64], expected: &[f64]) -> f64 {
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
    if d < 1.0e-12 { n } else { n / d }
}

/// Maximum pointwise absolute difference `max_i |actual[i] - expected[i]|`.
pub fn linf_abs(actual: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(actual.len(), expected.len(), "array length mismatch");
    actual
        .iter()
        .zip(expected.iter())
        .map(|(&a, &e)| (a - e).abs())
        .fold(0.0_f64, f64::max)
}

/// Observed convergence order `p = log2(err_coarse / err_fine)` under 2x refinement.
pub fn observed_order(err_coarse: f64, err_fine: f64) -> f64 {
    assert!(err_coarse > 0.0 && err_fine > 0.0, "errors must be positive");
    (err_coarse / err_fine).log2()
}

/// Exact discrete water volume `sum(H[k] * mask[k]) * dx * dy`.
pub fn total_water_volume(h: &[f64], mask: &[u8], dx: f64, dy: f64) -> f64 {
    h.iter()
        .zip(mask.iter())
        .filter(|(_, &m)| m != 0)
        .map(|(&hi, _)| hi)
        .sum::<f64>()
        * dx
        * dy
}

/// Assert relative volume drift `|v1 - v0| / max(|v0|, 1e-12) <= tol`.
pub fn assert_mass_conserved(v0: f64, v1: f64, tol: f64) {
    let rel = (v1 - v0).abs() / v0.abs().max(1.0e-12);
    assert!(
        rel <= tol,
        "Mass conservation violated: v0={v0:.15e}, v1={v1:.15e}, rel_err={rel:.3e} > tol={tol:.3e}"
    );
}

/// Assert every value in `slice` is finite (no NaN or Inf).
pub fn assert_all_finite(slice: &[f64], label: &str) {
    for (idx, &val) in slice.iter().enumerate() {
        assert!(
            val.is_finite(),
            "Non-finite value in {label} at index {idx}: {val}"
        );
    }
}

/// Construct a minimal clean `ScenarioConfig` for headless numerical tests.
pub fn minimal_basin_config(
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
    dt: f64,
    num_steps: u64,
    depth: f64,
    integrator: &str,
) -> ScenarioConfig {
    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth0".to_string(), depth);

    let closed = SideBoundaryConfig {
        kind: "closed_noslip".to_string(),
        tangential_radiation: false,
        sponge: SpongeConfig::default(),
        external_eta: ExternalEtaConfig::default(),
    };

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: format!("test-{integrator}"),
        name: format!("Test {integrator}"),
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
            num_steps,
            asselin_nu: 0.1,
            integrator: integrator.to_string(),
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
            noslip_walls: true,
            sides: BoundarySidesConfig {
                north: closed.clone(),
                south: closed.clone(),
                east: closed.clone(),
                west: closed,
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
