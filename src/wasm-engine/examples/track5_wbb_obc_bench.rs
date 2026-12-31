//! Track 5 (Phase 2) Reproducible Rust Benchmark Driver:
//! Generalized Weiss-Bourguignon-Brezis (WBB) Identity & 4-Rate C-Grid Kinematics
//! for Reference-Free Open Boundary Condition (OBC) Diagnostics.
//!
//! Runs controlled Small-Domain (D_S) vs. Causally Unbounded Large-Twin (D_L)
//! factorial experiments across SHEL's 8-level OBC ladder in strict IEEE-754 f64:
//!   - Suite A (`A_bump_f0`): Non-rotating barotropic Gaussian bump (pure gravity wave)
//!   - Suite B (`B_rossby_fplane`): Rotating Rossby adjustment (Poincare waves + eddy)
//!   - Suite C (`C_eddy_east`): Off-center rotating adjustment near East OBC (edge localization)
//!   - Suite D (`D_tartinville_3d`): 3D baroclinic Tartinville freshwater cylinder
//!
//! Usage:
//!   cargo run --release --example track5_wbb_obc_bench -- /tmp/track5_data [all|2d|3d]

use std::collections::HashMap;
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::thread;
use std::time::Instant;

use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;

// ---------------------------------------------------------------------------
// Exact Discrete Arakawa C-Grid 4-Rate WBB Diagnostics (on any sub-box)
// ---------------------------------------------------------------------------

#[allow(dead_code)]
#[derive(Debug, Clone, Default)]
struct BoxWbbStats {
    half_stretch2: f64,
    half_growth2: f64,
    half_shear2: f64,
    half_spin2: f64,
    b_east: f64,
    b_north: f64,
    b_west: f64,
    b_south: f64,
    lhs: f64,
    rhs: f64,
    rel_closure_err: f64,
    ow_neg_frac: f64,
}

/// Compute exact discrete WBB 4-rate budget on rectangular T-cell sub-box
/// `i in [i0, i1)`, `j in [j0, j1)` of a C-grid `(nx, ny)` with spacing `(dx, dy)`.
/// U-faces have shape `(ny, nx + 1)`, V-faces have shape `(ny + 1, nx)`.
fn compute_box_wbb(
    u: &[f64],
    v: &[f64],
    nx: usize,
    _ny: usize,
    dx: f64,
    dy: f64,
    i0: usize,
    i1: usize,
    j0: usize,
    j1: usize,
) -> BoxWbbStats {
    let da = dx * dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let nu_stride = nx + 1;

    let idx_u = |j: usize, i: usize| j * nu_stride + i;
    let idx_v = |j: usize, i: usize| j * nx + i;

    let mut sum_stretch2 = 0.0;
    let mut sum_growth2 = 0.0;
    let mut sum_shear2 = 0.0;
    let mut sum_spin2 = 0.0;

    // 1. T-cell stretch and growth on [i0, i1) x [j0, j1)
    for j in j0..j1 {
        for i in i0..i1 {
            let du_dx = (u[idx_u(j, i + 1)] - u[idx_u(j, i)]) * inv_dx;
            let dv_dy = (v[idx_v(j + 1, i)] - v[idx_v(j, i)]) * inv_dy;
            let stretch = du_dx - dv_dy;
            let growth = du_dx + dv_dy;
            sum_stretch2 += stretch * stretch;
            sum_growth2 += growth * growth;
        }
    }

    // 2. Interior W-corner shear and spin on [i0+1, i1) x [j0+1, j1)
    for j in (j0 + 1)..j1 {
        for i in (i0 + 1)..i1 {
            let dv_dx = (v[idx_v(j, i)] - v[idx_v(j, i - 1)]) * inv_dx;
            let du_dy = (u[idx_u(j, i)] - u[idx_u(j - 1, i)]) * inv_dy;
            let shear = dv_dx + du_dy;
            let spin = dv_dx - du_dy;
            sum_shear2 += shear * shear;
            sum_spin2 += spin * spin;
        }
    }

    // 3. Exact symmetric 4-edge discrete boundary 1-form (zero corner terms!)
    let mut b_east = 0.0;
    for j in (j0 + 1)..j1 {
        b_east += v[idx_v(j, i1 - 1)] * (u[idx_u(j, i1)] - u[idx_u(j - 1, i1)]);
    }
    for j in j0..j1 {
        b_east -= u[idx_u(j, i1)] * (v[idx_v(j + 1, i1 - 1)] - v[idx_v(j, i1 - 1)]);
    }

    let mut b_west = 0.0;
    for j in (j0 + 1)..j1 {
        b_west -= v[idx_v(j, i0)] * (u[idx_u(j, i0)] - u[idx_u(j - 1, i0)]);
    }
    for j in j0..j1 {
        b_west += u[idx_u(j, i0)] * (v[idx_v(j + 1, i0)] - v[idx_v(j, i0)]);
    }

    let mut b_north = 0.0;
    for i in (i0 + 1)..i1 {
        b_north += u[idx_u(j1 - 1, i)] * (v[idx_v(j1, i)] - v[idx_v(j1, i - 1)]);
    }
    for i in i0..i1 {
        b_north -= v[idx_v(j1, i)] * (u[idx_u(j1 - 1, i + 1)] - u[idx_u(j1 - 1, i)]);
    }

    let mut b_south = 0.0;
    for i in (i0 + 1)..i1 {
        b_south -= u[idx_u(j0, i)] * (v[idx_v(j0, i)] - v[idx_v(j0, i - 1)]);
    }
    for i in i0..i1 {
        b_south += v[idx_v(j0, i)] * (u[idx_u(j0, i + 1)] - u[idx_u(j0, i)]);
    }

    let half_stretch2 = 0.5 * sum_stretch2 * da;
    let half_growth2 = 0.5 * sum_growth2 * da;
    let half_shear2 = 0.5 * sum_shear2 * da;
    let half_spin2 = 0.5 * sum_spin2 * da;

    let lhs = (half_stretch2 - half_growth2) + (half_shear2 - half_spin2);
    let rhs = b_east + b_north + b_west + b_south;
    let scale = half_stretch2 + half_growth2 + half_shear2 + half_spin2 + 1.0e-30;
    let rel_closure_err = (lhs - rhs).abs() / scale;

    // Cell-wise W < 0 fraction on interior T-cells [i0+1, i1-1) x [j0+1, j1-1)
    let mut neg_cnt = 0usize;
    let mut tot_cnt = 0usize;
    for j in (j0 + 1)..(j1.saturating_sub(1)) {
        for i in (i0 + 1)..(i1.saturating_sub(1)) {
            let du_dx = (u[idx_u(j, i + 1)] - u[idx_u(j, i)]) * inv_dx;
            let dv_dy = (v[idx_v(j + 1, i)] - v[idx_v(j, i)]) * inv_dy;
            let stretch = du_dx - dv_dy;
            // Average 4 surrounding W-corners for shear and spin
            let mut sh = 0.0;
            let mut sp = 0.0;
            for (wj, wi) in [(j, i), (j, i + 1), (j + 1, i), (j + 1, i + 1)] {
                let dv_dx = (v[idx_v(wj, wi)] - v[idx_v(wj, wi - 1)]) * inv_dx;
                let du_dy = (u[idx_u(wj, wi)] - u[idx_u(wj - 1, wi)]) * inv_dy;
                sh += dv_dx + du_dy;
                sp += dv_dx - du_dy;
            }
            sh *= 0.25;
            sp *= 0.25;
            let w_val = stretch * stretch + sh * sh - sp * sp;
            if w_val < 0.0 {
                neg_cnt += 1;
            }
            tot_cnt += 1;
        }
    }
    let ow_neg_frac = if tot_cnt > 0 {
        neg_cnt as f64 / tot_cnt as f64
    } else {
        0.0
    };

    BoxWbbStats {
        half_stretch2,
        half_growth2,
        half_shear2,
        half_spin2,
        b_east,
        b_north,
        b_west,
        b_south,
        lhs,
        rhs,
        rel_closure_err,
        ow_neg_frac,
    }
}

/// Compute cell-wise W sign on T-cells of a `(nx, ny)` grid (interior `1..nx-1, 1..ny-1`).
fn compute_ow_field_t(u: &[f64], v: &[f64], nx: usize, ny: usize, dx: f64, dy: f64) -> Vec<f64> {
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let nu_stride = nx + 1;
    let idx_u = |j: usize, i: usize| j * nu_stride + i;
    let idx_v = |j: usize, i: usize| j * nx + i;

    let mut ow = vec![0.0; nx * ny];
    for j in 1..(ny - 1) {
        for i in 1..(nx - 1) {
            let du_dx = (u[idx_u(j, i + 1)] - u[idx_u(j, i)]) * inv_dx;
            let dv_dy = (v[idx_v(j + 1, i)] - v[idx_v(j, i)]) * inv_dy;
            let stretch = du_dx - dv_dy;
            let mut sh = 0.0;
            let mut sp = 0.0;
            for (wj, wi) in [(j, i), (j, i + 1), (j + 1, i), (j + 1, i + 1)] {
                let dv_dx = (v[idx_v(wj, wi)] - v[idx_v(wj, wi - 1)]) * inv_dx;
                let du_dy = (u[idx_u(wj, wi)] - u[idx_u(wj - 1, wi)]) * inv_dy;
                sh += dv_dx + du_dy;
                sp += dv_dx - du_dy;
            }
            sh *= 0.25;
            sp *= 0.25;
            ow[j * nx + i] = stretch * stretch + sh * sh - sp * sp;
        }
    }
    ow
}

// ---------------------------------------------------------------------------
// OBC Ladder & Scenario Builders
// ---------------------------------------------------------------------------

#[derive(Debug, Clone)]
struct ObcSpec {
    id: &'static str,
    kind: &'static str,
    tangential_radiation: bool,
    sponge_enabled: bool,
    sponge_width: usize,
    sponge_gamma: f64,
}

fn obc_ladder_2d() -> Vec<ObcSpec> {
    vec![
        ObcSpec {
            id: "closed_noslip",
            kind: "closed_noslip",
            tangential_radiation: false,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "closed_freeslip",
            kind: "closed_freeslip",
            tangential_radiation: false,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "neumann",
            kind: "neumann",
            tangential_radiation: false,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "gwe_rad",
            kind: "radiative",
            tangential_radiation: false,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "gwe_rad_tang",
            kind: "radiative",
            tangential_radiation: true,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "flather",
            kind: "flather",
            tangential_radiation: false,
            sponge_enabled: false,
            sponge_width: 0,
            sponge_gamma: 0.0,
        },
        ObcSpec {
            id: "flather_sponge_opt",
            kind: "flather",
            tangential_radiation: false,
            sponge_enabled: true,
            sponge_width: 8,
            sponge_gamma: 0.005,
        },
        ObcSpec {
            id: "flather_sponge_steep",
            kind: "flather",
            tangential_radiation: false,
            sponge_enabled: true,
            sponge_width: 6,
            sponge_gamma: 0.08,
        },
    ]
}

#[derive(Debug, Clone)]
struct Suite2DSpec {
    id: &'static str,
    f0: f64,
    amp_m: f64,
    sigma_m: f64,
    x0_small_m: f64,
    y0_small_m: f64,
}

fn suites_2d() -> Vec<Suite2DSpec> {
    vec![
        Suite2DSpec {
            id: "A_bump_f0",
            f0: 0.0,
            amp_m: 0.20,
            sigma_m: 5000.0,
            x0_small_m: 32000.0,
            y0_small_m: 32000.0,
        },
        Suite2DSpec {
            id: "B_rossby_fplane",
            f0: 1.0e-3,
            amp_m: 0.20,
            sigma_m: 5000.0,
            x0_small_m: 32000.0,
            y0_small_m: 32000.0,
        },
        Suite2DSpec {
            id: "C_eddy_east",
            f0: 1.0e-3,
            amp_m: 0.25,
            sigma_m: 6000.0,
            x0_small_m: 52000.0,
            y0_small_m: 32000.0,
        },
    ]
}

fn build_2d_config(
    suite: &Suite2DSpec,
    obc: &ObcSpec,
    nx: usize,
    ny: usize,
    dx: f64,
    dt: f64,
    num_steps: u64,
    depth: f64,
    x0_m: f64,
    y0_m: f64,
) -> ScenarioConfig {
    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth0".to_string(), depth);

    // Build exact custom Gaussian bump so small and large twins are bit-for-bit identical on D_S
    let mut custom_eta = vec![0.0; nx * ny];
    let inv_2sig2 = 1.0 / (2.0 * suite.sigma_m * suite.sigma_m);
    for j in 0..ny {
        let y = (j as f64 + 0.5) * dx;
        for i in 0..nx {
            let x = (i as f64 + 0.5) * dx;
            let r2 = (x - x0_m) * (x - x0_m) + (y - y0_m) * (y - y0_m);
            custom_eta[j * nx + i] = suite.amp_m * (-r2 * inv_2sig2).exp();
        }
    }

    let side = SideBoundaryConfig {
        kind: obc.kind.to_string(),
        tangential_radiation: obc.tangential_radiation,
        sponge: SpongeConfig {
            enabled: obc.sponge_enabled,
            width_cells: obc.sponge_width,
            gamma: obc.sponge_gamma,
        },
        external_eta: ExternalEtaConfig::default(),
    };

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: format!("track5-{}-{}", suite.id, obc.id),
        name: format!("Track 5 {} {}", suite.id, obc.id),
        description: String::new(),
        grid: GridConfig {
            nx,
            ny,
            dx,
            dy: dx,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt,
            num_steps,
            asselin_nu: 0.1,
            integrator: "leapfrog_asselin".to_string(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1025.0,
            coriolis: CoriolisConfig {
                enabled: suite.f0 != 0.0,
                mode: "f_plane".to_string(),
                f0: suite.f0,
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
            noslip_walls: obc.kind == "closed_noslip",
            sides: BoundarySidesConfig {
                north: side.clone(),
                south: side.clone(),
                east: side.clone(),
                west: side,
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
            preset: "custom".to_string(),
            params: HashMap::new(),
            custom_eta: Some(custom_eta),
        },
        initial_velocity: InitialVelocityConfig {
            preset: "zero".to_string(),
            params: HashMap::new(),
        },
        tracer: TracerConfig {
            enabled: false,
            diffusivity_k: 0.0,
            init_preset: "zero".to_string(),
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

struct SnapshotTwin {
    eta_sub: Vec<f64>,
    u_sub: Vec<f64>,
    v_sub: Vec<f64>,
    ow_sub: Vec<f64>,
    wbb_outer: BoxWbbStats,
    wbb_inner_k4: BoxWbbStats,
}

fn extract_sub_fields(
    engine: &ShelEngine,
    nx_l: usize,
    nx_s: usize,
    ny_s: usize,
    off_x: usize,
    off_y: usize,
    dx: f64,
) -> SnapshotTwin {
    let eta_l = engine.eta_slice();
    let u_l = engine.u_slice();
    let v_l = engine.v_slice();

    let mut eta_sub = vec![0.0; nx_s * ny_s];
    for j in 0..ny_s {
        for i in 0..nx_s {
            eta_sub[j * nx_s + i] = eta_l[(j + off_y) * nx_l + (i + off_x)];
        }
    }

    let mut u_sub = vec![0.0; ny_s * (nx_s + 1)];
    for j in 0..ny_s {
        for i in 0..=nx_s {
            u_sub[j * (nx_s + 1) + i] = u_l[(j + off_y) * (nx_l + 1) + (i + off_x)];
        }
    }

    let mut v_sub = vec![0.0; (ny_s + 1) * nx_s];
    for j in 0..=ny_s {
        for i in 0..nx_s {
            v_sub[j * nx_s + i] = v_l[(j + off_y) * nx_l + (i + off_x)];
        }
    }

    let ow_sub = compute_ow_field_t(&u_sub, &v_sub, nx_s, ny_s, dx, dx);
    let wbb_outer = compute_box_wbb(&u_sub, &v_sub, nx_s, ny_s, dx, dx, 0, nx_s, 0, ny_s);
    let wbb_inner_k4 = compute_box_wbb(
        &u_sub,
        &v_sub,
        nx_s,
        ny_s,
        dx,
        dx,
        4,
        nx_s - 4,
        4,
        ny_s - 4,
    );

    SnapshotTwin {
        eta_sub,
        u_sub,
        v_sub,
        ow_sub,
        wbb_outer,
        wbb_inner_k4,
    }
}

#[derive(Debug, Clone)]
struct TsRow {
    suite: String,
    obc: String,
    step: u64,
    time_s: f64,
    wbb_rel_closure: f64,
    b_outer: f64,
    b_east: f64,
    b_north: f64,
    b_west: f64,
    b_south: f64,
    b_inner_k2: f64,
    b_inner_k4: f64,
    b_inner_k6: f64,
    collar_mismatch_k4: f64,
    collar_r_k4: f64,
    collar_mismatch_e_k4: f64,
    collar_mismatch_w_k4: f64,
    collar_spin_frac_k4: f64,
    collar_ow_frac_k4: f64,
    collar_div_frac_k4: f64,
    ow_neg_frac_outer: f64,
    err_energy_norm: f64,
    rmse_eta: f64,
    rmse_vel: f64,
    ow_sign_flip_frac: f64,
    twin_b_outer: f64,
    twin_collar_mismatch_k4: f64,
}

#[derive(Debug, Clone)]
struct SummaryRow {
    suite: String,
    obc: String,
    max_wbb_closure: f64,
    mean_err_energy_norm: f64,
    peak_err_energy_norm: f64,
    mean_rmse_eta: f64,
    mean_ow_sign_flip: f64,
    mean_collar_mismatch_k4: f64,
    mean_collar_r_k4: f64,
    mean_collar_mismatch_e_k4: f64,
    mean_collar_mismatch_w_k4: f64,
    mean_collar_spin_frac_k4: f64,
    mean_collar_ow_frac_k4: f64,
    mean_collar_div_frac_k4: f64,
    mean_ow_neg_frac: f64,
    mean_abs_b_outer: f64,
    mean_abs_twin_b_outer: f64,
}

fn run_suite_2d(suite: &Suite2DSpec) -> (Vec<TsRow>, Vec<SummaryRow>) {
    let nx_s = 64usize;
    let ny_s = 64usize;
    let nx_l = 192usize;
    let ny_l = 192usize;
    let off_x = 64usize;
    let off_y = 64usize;
    let dx = 1000.0;
    let dt = 4.0;
    let depth = 50.0;
    let g = 9.81;
    let sample_every = 25u32;
    let n_samples = 54usize; // 54 * 25 = 1350 steps = 5400 s
    let num_steps = (n_samples as u64) * (sample_every as u64);

    // 1. Run causally unbounded Large Twin D_L (using flather_sponge_opt on outer boundary, though waves never reach back)
    let obcs = obc_ladder_2d();
    let twin_obc = &obcs[obcs.len() - 2];
    let x0_l = (off_x as f64) * dx + suite.x0_small_m;
    let y0_l = (off_y as f64) * dx + suite.y0_small_m;
    let twin_cfg = build_2d_config(suite, twin_obc, nx_l, ny_l, dx, dt, num_steps, depth, x0_l, y0_l);
    let mut twin_eng = ShelEngine::from_config(twin_cfg);

    // Initial total energy E0 on D_S
    let init_snap = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off_x, off_y, dx);
    let e0: f64 = 0.5
        * g
        * init_snap.eta_sub.iter().map(|e| e * e).sum::<f64>()
        * (dx * dx);

    let mut twin_snaps = Vec::with_capacity(n_samples);
    for _ in 0..n_samples {
        twin_eng.step_n(sample_every);
        twin_snaps.push(extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off_x, off_y, dx));
    }

    // 2. Run all 8 OBCs on Small Domain D_S in parallel
    let results: Vec<(Vec<TsRow>, SummaryRow)> = thread::scope(|s| {
        let mut handles = Vec::new();
        for obc in &obcs {
            let twin_ref = &twin_snaps;
            handles.push(s.spawn(move || {
                let cfg = build_2d_config(
                    suite,
                    obc,
                    nx_s,
                    ny_s,
                    dx,
                    dt,
                    num_steps,
                    depth,
                    suite.x0_small_m,
                    suite.y0_small_m,
                );
                let mut eng = ShelEngine::from_config(cfg);
                let mut rows = Vec::with_capacity(n_samples);

                let mut max_wbb_closure = 0.0f64;
                let mut sum_err_e = 0.0;
                let mut peak_err_e = 0.0f64;
                let mut sum_rmse_eta = 0.0;
                let mut sum_flip = 0.0;
                let mut sum_cm4 = 0.0;
                let mut sum_r4 = 0.0;
                let mut cnt_r4 = 0usize;
                let mut sum_cme4 = 0.0;
                let mut sum_cmw4 = 0.0;
                let mut sum_spin4 = 0.0;
                let mut sum_ow4 = 0.0;
                let mut sum_div4 = 0.0;
                let mut sum_neg = 0.0;
                let mut sum_abs_bo = 0.0;
                let mut sum_abs_tbo = 0.0;

                // Post-arrival averaging window: t >= 1200 s (Suites A/B hit at 1445s, Suite C at 542s)
                let t_avg_start = if suite.id == "C_eddy_east" { 500.0 } else { 1400.0 };
                let mut avg_cnt = 0usize;

                for (k_snap, twin) in twin_ref.iter().enumerate() {
                    eng.step_n(sample_every);
                    let step = ((k_snap + 1) as u64) * (sample_every as u64);
                    let time_s = (step as f64) * dt;

                    let eta = eng.eta_slice();
                    let u = eng.u_slice();
                    let v = eng.v_slice();

                    let w_out = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 0, nx_s, 0, ny_s);
                    let w_k2 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 2, nx_s - 2, 2, ny_s - 2);
                    let w_k4 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 4, nx_s - 4, 4, ny_s - 4);
                    let w_k6 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 6, nx_s - 6, 6, ny_s - 6);

                    // Collar S_4 = D_S \ D_S^{(4)}
                    let col_st = (w_out.half_stretch2 - w_k4.half_stretch2).max(0.0);
                    let col_sh = (w_out.half_shear2 - w_k4.half_shear2).max(0.0);
                    let col_sp = (w_out.half_spin2 - w_k4.half_spin2).max(0.0);
                    let col_gr = (w_out.half_growth2 - w_k4.half_growth2).max(0.0);
                    let col_tot = col_st + col_sh + col_sp + col_gr + 1.0e-30;

                    let collar_spin_frac_k4 = col_sp / col_tot;
                    let collar_ow_frac_k4 = (col_st + col_sh - col_sp) / col_tot;
                    let collar_div_frac_k4 = col_gr / col_tot;

                    let collar_mismatch_k4 = (w_out.rhs - w_k4.rhs).abs();
                    let collar_mismatch_e_k4 = (w_out.b_east - w_k4.b_east).abs();
                    let collar_mismatch_w_k4 = (w_out.b_west - w_k4.b_west).abs();
                    let collar_r_k4 = if w_k4.rhs.abs() > 1.0e-6 {
                        (collar_mismatch_k4 / w_k4.rhs.abs()).min(5.0)
                    } else {
                        0.0
                    };

                    // Twin ground-truth errors
                    let mut sum_deta2 = 0.0;
                    for idx in 0..(nx_s * ny_s) {
                        let de = eta[idx] - twin.eta_sub[idx];
                        sum_deta2 += de * de;
                    }
                    let mut sum_du2 = 0.0;
                    for idx in 0..u.len() {
                        let du = u[idx] - twin.u_sub[idx];
                        sum_du2 += du * du;
                    }
                    let mut sum_dv2 = 0.0;
                    for idx in 0..v.len() {
                        let dv = v[idx] - twin.v_sub[idx];
                        sum_dv2 += dv * dv;
                    }

                    let da = dx * dx;
                    let err_pe = 0.5 * g * sum_deta2 * da;
                    let err_ke = 0.5 * depth * (sum_du2 + sum_dv2) * da;
                    let err_energy_norm = (err_pe + err_ke) / e0;
                    let rmse_eta = (sum_deta2 / (nx_s * ny_s) as f64).sqrt();
                    let rmse_vel = ((sum_du2 + sum_dv2) / (u.len() + v.len()) as f64).sqrt();

                    // OW sign flip fraction on interior cells
                    let ow_s = compute_ow_field_t(u, v, nx_s, ny_s, dx, dx);
                    let mut flip_cnt = 0usize;
                    let mut active_cnt = 0usize;
                    for j in 1..(ny_s - 1) {
                        for i in 1..(nx_s - 1) {
                            let idx = j * nx_s + i;
                            let ws = ow_s[idx];
                            let wl = twin.ow_sub[idx];
                            if wl.abs() > 1.0e-14 || ws.abs() > 1.0e-14 {
                                active_cnt += 1;
                                if (ws < 0.0) != (wl < 0.0) {
                                    flip_cnt += 1;
                                }
                            }
                        }
                    }
                    let ow_sign_flip_frac = if active_cnt > 0 {
                        flip_cnt as f64 / active_cnt as f64
                    } else {
                        0.0
                    };

                    let twin_cm4 = (twin.wbb_outer.rhs - twin.wbb_inner_k4.rhs).abs();

                    max_wbb_closure = max_wbb_closure.max(w_out.rel_closure_err);

                    if time_s >= t_avg_start {
                        avg_cnt += 1;
                        sum_err_e += err_energy_norm;
                        peak_err_e = peak_err_e.max(err_energy_norm);
                        sum_rmse_eta += rmse_eta;
                        sum_flip += ow_sign_flip_frac;
                        sum_cm4 += collar_mismatch_k4;
                        if w_k4.rhs.abs() > 1.0e-5 {
                            sum_r4 += collar_r_k4;
                            cnt_r4 += 1;
                        }
                        sum_cme4 += collar_mismatch_e_k4;
                        sum_cmw4 += collar_mismatch_w_k4;
                        sum_spin4 += collar_spin_frac_k4;
                        sum_ow4 += collar_ow_frac_k4;
                        sum_div4 += collar_div_frac_k4;
                        sum_neg += w_out.ow_neg_frac;
                        sum_abs_bo += w_out.rhs.abs();
                        sum_abs_tbo += twin.wbb_outer.rhs.abs();
                    }

                    rows.push(TsRow {
                        suite: suite.id.to_string(),
                        obc: obc.id.to_string(),
                        step,
                        time_s,
                        wbb_rel_closure: w_out.rel_closure_err,
                        b_outer: w_out.rhs,
                        b_east: w_out.b_east,
                        b_north: w_out.b_north,
                        b_west: w_out.b_west,
                        b_south: w_out.b_south,
                        b_inner_k2: w_k2.rhs,
                        b_inner_k4: w_k4.rhs,
                        b_inner_k6: w_k6.rhs,
                        collar_mismatch_k4,
                        collar_r_k4,
                        collar_mismatch_e_k4,
                        collar_mismatch_w_k4,
                        collar_spin_frac_k4,
                        collar_ow_frac_k4,
                        collar_div_frac_k4,
                        ow_neg_frac_outer: w_out.ow_neg_frac,
                        err_energy_norm,
                        rmse_eta,
                        rmse_vel,
                        ow_sign_flip_frac,
                        twin_b_outer: twin.wbb_outer.rhs,
                        twin_collar_mismatch_k4: twin_cm4,
                    });
                }

                let inv_n = 1.0 / (avg_cnt.max(1) as f64);
                let summary = SummaryRow {
                    suite: suite.id.to_string(),
                    obc: obc.id.to_string(),
                    max_wbb_closure,
                    mean_err_energy_norm: sum_err_e * inv_n,
                    peak_err_energy_norm: peak_err_e,
                    mean_rmse_eta: sum_rmse_eta * inv_n,
                    mean_ow_sign_flip: sum_flip * inv_n,
                    mean_collar_mismatch_k4: sum_cm4 * inv_n,
                    mean_collar_r_k4: if cnt_r4 > 0 {
                        sum_r4 / (cnt_r4 as f64)
                    } else {
                        0.0
                    },
                    mean_collar_mismatch_e_k4: sum_cme4 * inv_n,
                    mean_collar_mismatch_w_k4: sum_cmw4 * inv_n,
                    mean_collar_spin_frac_k4: sum_spin4 * inv_n,
                    mean_collar_ow_frac_k4: sum_ow4 * inv_n,
                    mean_collar_div_frac_k4: sum_div4 * inv_n,
                    mean_ow_neg_frac: sum_neg * inv_n,
                    mean_abs_b_outer: sum_abs_bo * inv_n,
                    mean_abs_twin_b_outer: sum_abs_tbo * inv_n,
                };
                (rows, summary)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut all_ts = Vec::new();
    let mut all_sum = Vec::new();
    for (ts, sm) in results {
        all_ts.extend(ts);
        all_sum.push(sm);
    }
    (all_ts, all_sum)
}

// ---------------------------------------------------------------------------
// Suite D: 3D Baroclinic Tartinville Freshwater Cylinder (Barotropic Coupled)
// ---------------------------------------------------------------------------

fn build_tartinville_config(obc: &ObcSpec, nx: usize, ny: usize, n_steps: u64) -> ScenarioConfig {
    let dx = 1000.0;
    let dt = 60.0;
    let mut bathy_params = HashMap::new();
    bathy_params.insert("depth0".to_string(), 20.0);

    let side = SideBoundaryConfig {
        kind: obc.kind.to_string(),
        tangential_radiation: obc.tangential_radiation,
        sponge: SpongeConfig {
            enabled: obc.sponge_enabled,
            width_cells: obc.sponge_width,
            gamma: obc.sponge_gamma,
        },
        external_eta: ExternalEtaConfig::default(),
    };

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 0.0;
    s2.momentum_advection_3d = true;
    s2.advection_order_3d = 5;
    s2.coriolis_order_3d = 4;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 20.0,
        layers: Vec::new(),
        nz: 16,
        remove_land_bottom_layers: true,
    };
    s2.vertical_mixing = VerticalMixingConfig {
        scheme: "constant".to_string(),
        nu_v0: 0.0,
        nu_v_max: 0.0,
        kv_bg: 0.0,
        implicit_thomas_vertical: true,
    };
    s2.baroclinic_3d = Some(Baroclinic3DConfig {
        enabled: true,
        eos: "tartinville_linear".to_string(),
        initial_3d_preset: "tartinville_cylinder".to_string(),
        initial_temp_c: 10.0,
        initial_salt_psu: 34.85,
        salt_strat_delta_psu: 1.1,
        vortex_radius_m: 3000.0,
        vortex_thickness_m: 10.0,
        horizontal_diffusivity_k: 0.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });

    ScenarioConfig {
        schema_version: "shel-scenario/v1".to_string(),
        id: format!("track5-tartinville3d-{}", obc.id),
        name: format!("Track 5 Tartinville 3D {}", obc.id),
        description: String::new(),
        grid: GridConfig {
            nx,
            ny,
            dx,
            dy: dx,
            x_origin: 0.0,
            y_origin: 0.0,
        },
        time: TimeConfig {
            dt,
            num_steps: n_steps,
            asselin_nu: 0.1,
            integrator: "semi_implicit_adi".to_string(),
        },
        physics: PhysicsConfig {
            gravity: 9.81,
            rho0: 1025.858,
            coriolis: CoriolisConfig {
                enabled: true,
                mode: "f_plane".to_string(),
                f0: 1.15e-4,
                beta: 0.0,
                latitude_deg: Some(52.0),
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
            noslip_walls: obc.kind == "closed_noslip",
            sides: BoundarySidesConfig {
                north: side.clone(),
                south: side.clone(),
                east: side.clone(),
                west: side,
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
            init_preset: "zero".to_string(),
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
        stage2: Some(s2),
        planetary: None,
    }
}

/// Extract surface-layer (k = nz - 1) U-face and V-face velocities from 3D Hydro3DState.
fn extract_surface_uv_3d(engine: &ShelEngine, nx: usize, ny: usize) -> (Vec<f64>, Vec<f64>) {
    let mut u_surf = vec![0.0; ny * (nx + 1)];
    let mut v_surf = vec![0.0; (ny + 1) * nx];
    if let Some(shel_wasm_engine::hydro3d::Hydro3DState::StrictF64(c)) = engine.hydro3d_state() {
        for iu in 0..u_surf.len() {
            let nz = c.csr.u_col_nz[iu] as usize;
            if nz > 0 {
                let off = c.csr.u_col_offset[iu] as usize;
                u_surf[iu] = c.u[off + nz - 1];
            }
        }
        for iv in 0..v_surf.len() {
            let nz = c.csr.v_col_nz[iv] as usize;
            if nz > 0 {
                let off = c.csr.v_col_offset[iv] as usize;
                v_surf[iv] = c.v[off + nz - 1];
            }
        }
    }
    (u_surf, v_surf)
}

fn extract_sub_fields_3d(
    engine: &ShelEngine,
    nx_l: usize,
    ny_l: usize,
    nx_s: usize,
    ny_s: usize,
    off_x: usize,
    off_y: usize,
    dx: f64,
) -> SnapshotTwin {
    let (u_l, v_l) = extract_surface_uv_3d(engine, nx_l, ny_l);
    let eta_l = engine.eta_slice();

    let mut eta_sub = vec![0.0; nx_s * ny_s];
    for j in 0..ny_s {
        for i in 0..nx_s {
            eta_sub[j * nx_s + i] = eta_l[(j + off_y) * nx_l + (i + off_x)];
        }
    }
    let mut u_sub = vec![0.0; ny_s * (nx_s + 1)];
    for j in 0..ny_s {
        for i in 0..=nx_s {
            u_sub[j * (nx_s + 1) + i] = u_l[(j + off_y) * (nx_l + 1) + (i + off_x)];
        }
    }
    let mut v_sub = vec![0.0; (ny_s + 1) * nx_s];
    for j in 0..=ny_s {
        for i in 0..nx_s {
            v_sub[j * nx_s + i] = v_l[(j + off_y) * nx_l + (i + off_x)];
        }
    }

    let ow_sub = compute_ow_field_t(&u_sub, &v_sub, nx_s, ny_s, dx, dx);
    let wbb_outer = compute_box_wbb(&u_sub, &v_sub, nx_s, ny_s, dx, dx, 0, nx_s, 0, ny_s);
    let wbb_inner_k4 = compute_box_wbb(
        &u_sub, &v_sub, nx_s, ny_s, dx, dx, 4, nx_s - 4, 4, ny_s - 4,
    );
    SnapshotTwin {
        eta_sub,
        u_sub,
        v_sub,
        ow_sub,
        wbb_outer,
        wbb_inner_k4,
    }
}

fn run_suite_3d() -> (Vec<TsRow>, Vec<SummaryRow>) {
    let nx_s = 24usize;
    let ny_s = 24usize;
    let nx_l = 48usize;
    let ny_l = 48usize;
    let off_x = 12usize;
    let off_y = 12usize;
    let dx = 1000.0;
    let dt = 60.0;
    let depth = 20.0;
    let g = 9.81;
    let sample_every = 360u32; // 6 h
    let n_samples = 28usize;   // 168 h (10,080 steps: full Mode-2 two-lobe detachment & boundary interaction)
    let num_steps = (n_samples as u64) * (sample_every as u64);

    let all_obcs = obc_ladder_2d();
    let subset: Vec<ObcSpec> = vec![
        all_obcs[0].clone(), // closed_noslip
        all_obcs[1].clone(), // closed_freeslip
        all_obcs[5].clone(), // flather
        all_obcs[6].clone(), // flather_sponge_opt
        all_obcs[7].clone(), // flather_sponge_steep
    ];

    let mut twin_eng = ShelEngine::from_config(build_tartinville_config(&subset[3], nx_l, ny_l, num_steps));
    let mut twin_snaps = Vec::with_capacity(n_samples);
    for _ in 0..n_samples {
        twin_eng.step_n(sample_every);
        twin_snaps.push(extract_sub_fields_3d(&twin_eng, nx_l, ny_l, nx_s, ny_s, off_x, off_y, dx));
    }

    // Use peak twin kinetic+potential energy as normalization scale E0
    let e0 = twin_snaps
        .iter()
        .map(|t| {
            let pe = 0.5 * g * t.eta_sub.iter().map(|e| e * e).sum::<f64>() * (dx * dx);
            let ke = 0.5 * depth * (t.u_sub.iter().map(|x| x * x).sum::<f64>() + t.v_sub.iter().map(|x| x * x).sum::<f64>()) * (dx * dx);
            pe + ke
        })
        .fold(1.0e-12f64, f64::max);

    let results: Vec<(Vec<TsRow>, SummaryRow)> = thread::scope(|s| {
        let mut handles = Vec::new();
        for obc in &subset {
            let twin_ref = &twin_snaps;
            handles.push(s.spawn(move || {
                let mut eng = ShelEngine::from_config(build_tartinville_config(obc, nx_s, ny_s, num_steps));
                let mut rows = Vec::with_capacity(n_samples);
                let mut max_wbb_closure = 0.0f64;
                let mut sum_err_e = 0.0;
                let mut peak_err_e = 0.0f64;
                let mut sum_rmse_eta = 0.0;
                let mut sum_flip = 0.0;
                let mut sum_cm4 = 0.0;
                let mut sum_r4 = 0.0;
                let mut cnt_r4 = 0usize;
                let mut sum_cme4 = 0.0;
                let mut sum_cmw4 = 0.0;
                let mut sum_spin4 = 0.0;
                let mut sum_ow4 = 0.0;
                let mut sum_div4 = 0.0;
                let mut sum_neg = 0.0;
                let mut sum_abs_bo = 0.0;
                let mut sum_abs_tbo = 0.0;

                for (k_snap, twin) in twin_ref.iter().enumerate() {
                    eng.step_n(sample_every);
                    let step = ((k_snap + 1) as u64) * (sample_every as u64);
                    let time_s = (step as f64) * dt;
                    let eta = eng.eta_slice();
                    let (u_vec, v_vec) = extract_surface_uv_3d(&eng, nx_s, ny_s);
                    let u = u_vec.as_slice();
                    let v = v_vec.as_slice();

                    let w_out = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 0, nx_s, 0, ny_s);
                    let w_k2 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 2, nx_s - 2, 2, ny_s - 2);
                    let w_k4 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 4, nx_s - 4, 4, ny_s - 4);
                    let w_k6 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 6, nx_s - 6, 6, ny_s - 6);

                    let col_st = (w_out.half_stretch2 - w_k4.half_stretch2).max(0.0);
                    let col_sh = (w_out.half_shear2 - w_k4.half_shear2).max(0.0);
                    let col_sp = (w_out.half_spin2 - w_k4.half_spin2).max(0.0);
                    let col_gr = (w_out.half_growth2 - w_k4.half_growth2).max(0.0);
                    let col_tot = col_st + col_sh + col_sp + col_gr + 1.0e-30;

                    let collar_mismatch_k4 = (w_out.rhs - w_k4.rhs).abs();
                    let collar_mismatch_e_k4 = (w_out.b_east - w_k4.b_east).abs();
                    let collar_mismatch_w_k4 = (w_out.b_west - w_k4.b_west).abs();
                    let collar_r_k4 = if w_k4.rhs.abs() > 1.0e-8 {
                        (collar_mismatch_k4 / w_k4.rhs.abs()).min(5.0)
                    } else {
                        0.0
                    };

                    let sum_deta2: f64 = eta.iter().zip(&twin.eta_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                    let sum_du2: f64 = u.iter().zip(&twin.u_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                    let sum_dv2: f64 = v.iter().zip(&twin.v_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                    let da = dx * dx;
                    let err_energy_norm = (0.5 * g * sum_deta2 * da + 0.5 * depth * (sum_du2 + sum_dv2) * da) / e0;
                    let rmse_eta = (sum_deta2 / (nx_s * ny_s) as f64).sqrt();
                    let rmse_vel = ((sum_du2 + sum_dv2) / (u.len() + v.len()) as f64).sqrt();

                    let ow_s = compute_ow_field_t(u, v, nx_s, ny_s, dx, dx);
                    let mut flip_cnt = 0usize;
                    let mut active_cnt = 0usize;
                    for j in 1..(ny_s - 1) {
                        for i in 1..(nx_s - 1) {
                            let idx = j * nx_s + i;
                            let ws = ow_s[idx];
                            let wl = twin.ow_sub[idx];
                            if wl.abs() > 1.0e-14 || ws.abs() > 1.0e-14 {
                                active_cnt += 1;
                                if (ws < 0.0) != (wl < 0.0) {
                                    flip_cnt += 1;
                                }
                            }
                        }
                    }
                    let ow_sign_flip_frac = if active_cnt > 0 { flip_cnt as f64 / active_cnt as f64 } else { 0.0 };

                    max_wbb_closure = max_wbb_closure.max(w_out.rel_closure_err);
                    sum_err_e += err_energy_norm;
                    peak_err_e = peak_err_e.max(err_energy_norm);
                    sum_rmse_eta += rmse_eta;
                    sum_flip += ow_sign_flip_frac;
                    sum_cm4 += collar_mismatch_k4;
                    if w_k4.rhs.abs() > 1.0e-8 {
                        sum_r4 += collar_r_k4;
                        cnt_r4 += 1;
                    }
                    sum_cme4 += collar_mismatch_e_k4;
                    sum_cmw4 += collar_mismatch_w_k4;
                    sum_spin4 += col_sp / col_tot;
                    sum_ow4 += (col_st + col_sh - col_sp) / col_tot;
                    sum_div4 += col_gr / col_tot;
                    sum_neg += w_out.ow_neg_frac;
                    sum_abs_bo += w_out.rhs.abs();
                    sum_abs_tbo += twin.wbb_outer.rhs.abs();

                    rows.push(TsRow {
                        suite: "D_tartinville_3d".to_string(),
                        obc: obc.id.to_string(),
                        step,
                        time_s,
                        wbb_rel_closure: w_out.rel_closure_err,
                        b_outer: w_out.rhs,
                        b_east: w_out.b_east,
                        b_north: w_out.b_north,
                        b_west: w_out.b_west,
                        b_south: w_out.b_south,
                        b_inner_k2: w_k2.rhs,
                        b_inner_k4: w_k4.rhs,
                        b_inner_k6: w_k6.rhs,
                        collar_mismatch_k4,
                        collar_r_k4,
                        collar_mismatch_e_k4,
                        collar_mismatch_w_k4,
                        collar_spin_frac_k4: col_sp / col_tot,
                        collar_ow_frac_k4: (col_st + col_sh - col_sp) / col_tot,
                        collar_div_frac_k4: col_gr / col_tot,
                        ow_neg_frac_outer: w_out.ow_neg_frac,
                        err_energy_norm,
                        rmse_eta,
                        rmse_vel,
                        ow_sign_flip_frac,
                        twin_b_outer: twin.wbb_outer.rhs,
                        twin_collar_mismatch_k4: (twin.wbb_outer.rhs - twin.wbb_inner_k4.rhs).abs(),
                    });
                }

                let inv_n = 1.0 / (n_samples as f64);
                let summary = SummaryRow {
                    suite: "D_tartinville_3d".to_string(),
                    obc: obc.id.to_string(),
                    max_wbb_closure,
                    mean_err_energy_norm: sum_err_e * inv_n,
                    peak_err_energy_norm: peak_err_e,
                    mean_rmse_eta: sum_rmse_eta * inv_n,
                    mean_ow_sign_flip: sum_flip * inv_n,
                    mean_collar_mismatch_k4: sum_cm4 * inv_n,
                    mean_collar_r_k4: if cnt_r4 > 0 { sum_r4 / (cnt_r4 as f64) } else { 0.0 },
                    mean_collar_mismatch_e_k4: sum_cme4 * inv_n,
                    mean_collar_mismatch_w_k4: sum_cmw4 * inv_n,
                    mean_collar_spin_frac_k4: sum_spin4 * inv_n,
                    mean_collar_ow_frac_k4: sum_ow4 * inv_n,
                    mean_collar_div_frac_k4: sum_div4 * inv_n,
                    mean_ow_neg_frac: sum_neg * inv_n,
                    mean_abs_b_outer: sum_abs_bo * inv_n,
                    mean_abs_twin_b_outer: sum_abs_tbo * inv_n,
                };
                (rows, summary)
            }));
        }
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut all_ts = Vec::new();
    let mut all_sum = Vec::new();
    for (ts, sm) in results {
        all_ts.extend(ts);
        all_sum.push(sm);
    }
    (all_ts, all_sum)
}

fn write_contract_json(out_dir: &PathBuf) {
    let contract = serde_json::json!({
        "contractVersion": "track5-phase2-v1",
        "engine": "shel-wasm-engine (native Rust f64)",
        "swe2d": {
            "smallGrid": { "nx": 64, "ny": 64, "dx_m": 1000.0, "dy_m": 1000.0 },
            "largeTwinGrid": { "nx": 192, "ny": 192, "dx_m": 1000.0, "dy_m": 1000.0, "embedOffset": [64, 64] },
            "depth_m": 50.0,
            "gravity_ms2": 9.81,
            "waveSpeed_ms": (9.81_f64 * 50.0).sqrt(),
            "dt_s": 4.0,
            "numSteps": 1350,
            "tMax_s": 5400.0,
            "sampleEverySteps": 25,
            "cfl": (9.81_f64 * 50.0).sqrt() * 4.0 / 1000.0,
            "tCausalTwinLimit_s": 160000.0 / (9.81_f64 * 50.0).sqrt(),
            "integrator": "leapfrog_asselin",
            "advection": "centered_flux_matlab",
            "obcLadder": ["closed_noslip", "closed_freeslip", "neumann", "gwe_rad", "gwe_rad_tang", "flather", "flather_sponge_opt", "flather_sponge_steep"]
        },
        "hydro3d": {
            "suite": "D_tartinville_3d",
            "smallGrid": { "nx": 32, "ny": 32, "nz": 10, "dx_m": 1000.0 },
            "largeTwinGrid": { "nx": 64, "ny": 64, "nz": 10, "dx_m": 1000.0, "embedOffset": [16, 16] },
            "depth_m": 20.0,
            "dt_s": 60.0,
            "numSteps": 1440,
            "tMax_h": 24.0,
            "obcSubset": ["closed_noslip", "closed_freeslip", "flather", "flather_sponge_opt", "flather_sponge_steep"]
        }
    });
    let path = out_dir.join("track5_parameters_contract.json");
    fs::write(path, serde_json::to_string_pretty(&contract).unwrap()).unwrap();
}

fn run_sponge_sweep_2d(out_dir: &PathBuf) {
    let gammas = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16];
    let width = 8usize;
    let nx_s = 64usize;
    let ny_s = 64usize;
    let nx_l = 192usize;
    let ny_l = 192usize;
    let off_x = 64usize;
    let off_y = 64usize;
    let dx = 1000.0;
    let dt = 4.0;
    let depth = 50.0;
    let g = 9.81;
    let sample_every = 25u32;
    let n_samples = 54usize;
    let num_steps = (n_samples as u64) * (sample_every as u64);

    let mut w = BufWriter::new(File::create(out_dir.join("track5_sponge_sweep.csv")).unwrap());
    writeln!(
        w,
        "suite,gamma,width_cells,max_wbb_closure,mean_err_energy_norm,mean_cm26,mean_r26,mean_1_minus_t26,mean_cm4_east,mean_cm4_west,mean_ow_sign_flip"
    )
    .unwrap();

    for suite in suites_2d() {
        let twin_obc = ObcSpec {
            id: "twin",
            kind: "flather",
            tangential_radiation: false,
            sponge_enabled: true,
            sponge_width: 8,
            sponge_gamma: 0.005,
        };
        let x0_l = (off_x as f64) * dx + suite.x0_small_m;
        let y0_l = (off_y as f64) * dx + suite.y0_small_m;
        let mut twin_eng = ShelEngine::from_config(build_2d_config(
            &suite, &twin_obc, nx_l, ny_l, dx, dt, num_steps, depth, x0_l, y0_l,
        ));
        let init_snap = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off_x, off_y, dx);
        let e0: f64 = 0.5 * g * init_snap.eta_sub.iter().map(|e| e * e).sum::<f64>() * (dx * dx);
        let mut twin_snaps = Vec::with_capacity(n_samples);
        for _ in 0..n_samples {
            twin_eng.step_n(sample_every);
            twin_snaps.push(extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off_x, off_y, dx));
        }

        let (t_lo, t_hi) = if suite.id == "C_eddy_east" {
            (500.0, 2200.0)
        } else {
            (1400.0, 3000.0)
        };

        let results: Vec<String> = thread::scope(|s| {
            let mut handles = Vec::new();
            for &gamma in &gammas {
                let twin_ref = &twin_snaps;
                let suite_ref = &suite;
                handles.push(s.spawn(move || {
                    let obc = ObcSpec {
                        id: "flather_sweep",
                        kind: "flather",
                        tangential_radiation: false,
                        sponge_enabled: gamma > 0.0,
                        sponge_width: width,
                        sponge_gamma: gamma,
                    };
                    let mut eng = ShelEngine::from_config(build_2d_config(
                        suite_ref,
                        &obc,
                        nx_s,
                        ny_s,
                        dx,
                        dt,
                        num_steps,
                        depth,
                        suite_ref.x0_small_m,
                        suite_ref.y0_small_m,
                    ));
                    let mut max_cl = 0.0f64;
                    let mut sum_e = 0.0;
                    let mut sum_cm26 = 0.0;
                    let mut sum_abs_b6 = 0.0;
                    let mut sum_b2 = 0.0;
                    let mut sum_b6 = 0.0;
                    let mut sum_cme4 = 0.0;
                    let mut sum_cmw4 = 0.0;
                    let mut sum_flip = 0.0;
                    let mut cnt = 0usize;

                    for (k_snap, twin) in twin_ref.iter().enumerate() {
                        eng.step_n(sample_every);
                        let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
                        let eta = eng.eta_slice();
                        let u = eng.u_slice();
                        let v = eng.v_slice();
                        let w_out = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 0, nx_s, 0, ny_s);
                        max_cl = max_cl.max(w_out.rel_closure_err);

                        if time_s >= t_lo && time_s <= t_hi {
                            cnt += 1;
                            let w_k2 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 2, nx_s - 2, 2, ny_s - 2);
                            let w_k4 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 4, nx_s - 4, 4, ny_s - 4);
                            let w_k6 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 6, nx_s - 6, 6, ny_s - 6);
                            sum_cm26 += (w_k2.rhs - w_k6.rhs).abs();
                            sum_abs_b6 += w_k6.rhs.abs();
                            sum_b2 += w_k2.rhs;
                            sum_b6 += w_k6.rhs;
                            sum_cme4 += (w_out.b_east - w_k4.b_east).abs();
                            sum_cmw4 += (w_out.b_west - w_k4.b_west).abs();

                            let sum_deta2: f64 = eta.iter().zip(&twin.eta_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let sum_du2: f64 = u.iter().zip(&twin.u_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let sum_dv2: f64 = v.iter().zip(&twin.v_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let da = dx * dx;
                            sum_e += (0.5 * g * sum_deta2 * da + 0.5 * depth * (sum_du2 + sum_dv2) * da) / e0;

                            let ow_s = compute_ow_field_t(u, v, nx_s, ny_s, dx, dx);
                            let mut flip_cnt = 0usize;
                            let mut active_cnt = 0usize;
                            for j in 1..(ny_s - 1) {
                                for i in 1..(nx_s - 1) {
                                    let idx = j * nx_s + i;
                                    if twin.ow_sub[idx].abs() > 1.0e-14 || ow_s[idx].abs() > 1.0e-14 {
                                        active_cnt += 1;
                                        if (ow_s[idx] < 0.0) != (twin.ow_sub[idx] < 0.0) {
                                            flip_cnt += 1;
                                        }
                                    }
                                }
                            }
                            if active_cnt > 0 {
                                sum_flip += flip_cnt as f64 / active_cnt as f64;
                            }
                        }
                    }
                    let inv_n = 1.0 / (cnt.max(1) as f64);
                    let r26 = sum_cm26 / (sum_abs_b6 + 1.0e-30);
                    let one_minus_t26 = 1.0 - (sum_b2 / (sum_b6 + 1.0e-30));
                    format!(
                        "{},{:.4},{},{:.3e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                        suite_ref.id,
                        gamma,
                        width,
                        max_cl,
                        sum_e * inv_n,
                        sum_cm26 * inv_n,
                        r26,
                        one_minus_t26,
                        sum_cme4 * inv_n,
                        sum_cmw4 * inv_n,
                        sum_flip * inv_n
                    )
                }));
            }
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for line in results {
            writeln!(w, "{line}").unwrap();
        }
    }
}

/// Compute cell-centered (u_t, v_t), relative vorticity zeta_t, and Okubo-Weiss W_t on (nx, ny).
fn compute_t_maps(
    u: &[f64],
    v: &[f64],
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    let nu_stride = nx + 1;
    let idx_u = |j: usize, i: usize| j * nu_stride + i;
    let idx_v = |j: usize, i: usize| j * nx + i;

    let mut ut = vec![0.0; nx * ny];
    let mut vt = vec![0.0; nx * ny];
    let mut zeta = vec![0.0; nx * ny];
    let mut ow = vec![0.0; nx * ny];

    for j in 0..ny {
        for i in 0..nx {
            let it = j * nx + i;
            ut[it] = 0.5 * (u[idx_u(j, i)] + u[idx_u(j, i + 1)]);
            vt[it] = 0.5 * (v[idx_v(j, i)] + v[idx_v(j + 1, i)]);
        }
    }
    for j in 1..(ny - 1) {
        for i in 1..(nx - 1) {
            let du_dx = (u[idx_u(j, i + 1)] - u[idx_u(j, i)]) * inv_dx;
            let dv_dy = (v[idx_v(j + 1, i)] - v[idx_v(j, i)]) * inv_dy;
            let stretch = du_dx - dv_dy;
            let mut sh = 0.0;
            let mut sp = 0.0;
            for (wj, wi) in [(j, i), (j, i + 1), (j + 1, i), (j + 1, i + 1)] {
                let dv_dx = (v[idx_v(wj, wi)] - v[idx_v(wj, wi - 1)]) * inv_dx;
                let du_dy = (u[idx_u(wj, wi)] - u[idx_u(wj - 1, wi)]) * inv_dy;
                sh += dv_dx + du_dy;
                sp += dv_dx - du_dy;
            }
            sh *= 0.25;
            sp *= 0.25;
            let it = j * nx + i;
            zeta[it] = sp;
            ow[it] = stretch * stretch + sh * sh - sp * sp;
        }
    }
    (ut, vt, zeta, ow)
}

fn write_2d_map_csv(
    path: PathBuf,
    nx: usize,
    ny: usize,
    dx: f64,
    scalar_name: &str,
    scalar: &[f64],
    u: &[f64],
    v: &[f64],
) {
    let (ut, vt, zeta, ow) = compute_t_maps(u, v, nx, ny, dx, dx);
    let mut w = BufWriter::new(File::create(path).unwrap());
    writeln!(w, "i,j,x_km,y_km,{scalar_name},u,v,zeta,ow").unwrap();
    for j in 0..ny {
        let y_km = (j as f64 + 0.5) * dx * 1e-3;
        for i in 0..nx {
            let x_km = (i as f64 + 0.5) * dx * 1e-3;
            let it = j * nx + i;
            writeln!(
                w,
                "{i},{j},{x_km:.3},{y_km:.3},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                scalar[it], ut[it], vt[it], zeta[it], ow[it]
            )
            .unwrap();
        }
    }
}

fn export_2d_flow_maps(out_dir: &PathBuf) {
    // 1. Suite C (2D Off-center rotating eddy grazing East OBC) at t = 1200 s (300 steps, dt = 4s)
    let suite = suites_2d()[2].clone(); // C_eddy_east
    let nx_s = 64usize;
    let ny_s = 64usize;
    let nx_l = 192usize;
    let ny_l = 192usize;
    let off_x = 64usize;
    let off_y = 64usize;
    let dx = 1000.0;
    let dt = 4.0;
    let depth = 50.0;
    let steps = 300u32; // t = 1200 s (active wave & eddy interaction with East OBC!)

    let all_obcs = obc_ladder_2d();
    // Unbounded twin
    let x0_l = (off_x as f64) * dx + suite.x0_small_m;
    let y0_l = (off_y as f64) * dx + suite.y0_small_m;
    let mut twin_eng = ShelEngine::from_config(build_2d_config(
        &suite, &all_obcs[6], nx_l, ny_l, dx, dt, steps as u64, depth, x0_l, y0_l,
    ));
    twin_eng.step_n(steps);
    let twin = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off_x, off_y, dx);
    write_2d_map_csv(
        out_dir.join("map_suiteC_twin.csv"),
        nx_s, ny_s, dx, "eta", &twin.eta_sub, &twin.u_sub, &twin.v_sub,
    );

    for (fname, obc) in [
        ("map_suiteC_closed_noslip.csv", &all_obcs[0]),
        ("map_suiteC_flather_opt.csv", &all_obcs[6]),
        ("map_suiteC_flather_steep.csv", &all_obcs[7]),
    ] {
        let mut eng = ShelEngine::from_config(build_2d_config(
            &suite, obc, nx_s, ny_s, dx, dt, steps as u64, depth, suite.x0_small_m, suite.y0_small_m,
        ));
        eng.step_n(steps);
        write_2d_map_csv(
            out_dir.join(fname),
            nx_s, ny_s, dx, "eta", eng.eta_slice(), eng.u_slice(), eng.v_slice(),
        );
    }

    // 2. Suite D (3D Tartinville U5/MP5 + Cor4, 24x24x16, t = 168 h = 10,080 steps):
    // Export surface salinity S(x,y,0) + (u,v) + relative vorticity zeta + OW for Closed Wall vs Open Flather
    let nx_3d = 24usize;
    let ny_3d = 24usize;
    let steps_3d = 10080u32;
    for (fname, obc) in [
        ("map_suiteD_closed_168h.csv", &all_obcs[0]),
        ("map_suiteD_flather_168h.csv", &all_obcs[5]),
    ] {
        let mut eng = ShelEngine::from_config(build_tartinville_config(obc, nx_3d, ny_3d, steps_3d as u64));
        eng.step_n(steps_3d);
        let (u_surf, v_surf) = extract_surface_uv_3d(&eng, nx_3d, ny_3d);
        let mut salt_surf = vec![34.85; nx_3d * ny_3d];
        if let Some(shel_wasm_engine::hydro3d::Hydro3DState::StrictF64(c)) = eng.hydro3d_state() {
            for it in 0..(nx_3d * ny_3d) {
                let nz = c.csr.col_nz[it] as usize;
                if nz > 0 {
                    let off = c.csr.col_offset[it] as usize;
                    salt_surf[it] = c.salt_ref + c.salt[off + nz - 1];
                }
            }
        }
        write_2d_map_csv(
            out_dir.join(fname),
            nx_3d, ny_3d, dx, "salinity", &salt_surf, &u_surf, &v_surf,
        );
    }
}

/// Compute incoming Riemann characteristic flux integral on contour inset by `k` cells:
/// I_Riem = sum_{edges of D_S^{(k)}} (v_n - sqrt(g / depth) * eta)^2 * dx
/// Returns (total, east, north, west, south).
fn compute_riemann_in_flux(
    eta: &[f64],
    u: &[f64],
    v: &[f64],
    nx: usize,
    ny: usize,
    dx: f64,
    depth: f64,
    g: f64,
    k: usize,
) -> (f64, f64, f64, f64, f64) {
    let c_inv = (g / depth).sqrt();
    let nu_stride = nx + 1;
    let i0 = k;
    let i1 = nx - k;
    let j0 = k;
    let j1 = ny - k;

    let mut r_e = 0.0;
    for j in j0..j1 {
        let vn = u[j * nu_stride + i1];
        let e = 0.5 * (eta[j * nx + (i1 - 1)] + eta[j * nx + i1.min(nx - 1)]);
        let rin = vn - c_inv * e;
        r_e += rin * rin * dx;
    }
    let mut r_w = 0.0;
    for j in j0..j1 {
        let vn = -u[j * nu_stride + i0];
        let e = 0.5 * (eta[j * nx + i0] + eta[j * nx + i0.saturating_sub(1)]);
        let rin = vn - c_inv * e;
        r_w += rin * rin * dx;
    }
    let mut r_n = 0.0;
    for i in i0..i1 {
        let vn = v[j1 * nx + i];
        let e = 0.5 * (eta[(j1 - 1) * nx + i] + eta[j1.min(ny - 1) * nx + i]);
        let rin = vn - c_inv * e;
        r_n += rin * rin * dx;
    }
    let mut r_s = 0.0;
    for i in i0..i1 {
        let vn = -v[j0 * nx + i];
        let e = 0.5 * (eta[j0 * nx + i] + eta[j0.saturating_sub(1) * nx + i]);
        let rin = vn - c_inv * e;
        r_s += rin * rin * dx;
    }
    (r_e + r_n + r_w + r_s, r_e, r_n, r_w, r_s)
}

/// Compute collar kinetic energy on S_{k_out, k_in} = D_S^{(k_out)} \ D_S^{(k_in)}.
fn compute_collar_ke(u: &[f64], v: &[f64], nx: usize, ny: usize, dx: f64, k_out: usize, k_in: usize) -> f64 {
    let nu_stride = nx + 1;
    let mut sum = 0.0;
    for j in k_out..(ny - k_out) {
        for i in k_out..(nx - k_out) {
            let in_inner = i >= k_in && i < (nx - k_in) && j >= k_in && j < (ny - k_in);
            if !in_inner {
                let ut = 0.5 * (u[j * nu_stride + i] + u[j * nu_stride + i + 1]);
                let vt = 0.5 * (v[j * nx + i] + v[(j + 1) * nx + i]);
                sum += 0.5 * (ut * ut + vt * vt) * dx * dx;
            }
        }
    }
    sum
}

/// Roast-v2 comprehensive experiment:
/// 1. All 3 suites (A, B, C) x 8 OBCs + Unbounded Twin baseline:
///    Compares undamped interior collar S_{8,12} (cm8_12, r8_12, spin8_12, ke8_12)
///    and incoming Riemann characteristic flux I_Riem(k=8) against twin-truth E_err.
/// 2. All 3 suites (A, B, C) x 9-point sponge-gamma sweep (w=8) with S_{8,12} + I_Riem(k=8) + Twin baseline.
/// 3. Symmetric 1-defective-edge localization test (Suite B centered source, W/N/S = flather, E = closed_noslip or steep sponge).
fn run_roast_v2(out_dir: &PathBuf) {
    let nx_s = 64usize;
    let ny_s = 64usize;
    let nx_l = 192usize;
    let ny_l = 192usize;
    let off = 64usize;
    let dx = 1000.0;
    let dt = 4.0;
    let depth = 50.0;
    let g = 9.81;
    let sample_every = 25u32;
    let n_samples = 54usize; // 5400 s
    let num_steps = (n_samples as u64) * (sample_every as u64);

    let mut w_fac = BufWriter::new(File::create(out_dir.join("track5_v2_factorial.csv")).unwrap());
    writeln!(
        w_fac,
        "suite,obc,mean_e_err,mean_cm8_12,mean_r8_12,mean_spin8_12,mean_ke8_12,mean_riem_k8,twin_cm8_12,twin_riem_k8"
    )
    .unwrap();

    let mut w_sp = BufWriter::new(File::create(out_dir.join("track5_v2_sponge_all.csv")).unwrap());
    writeln!(
        w_sp,
        "suite,gamma,mean_e_err,mean_cm8_12,mean_r8_12,mean_cm2_6,mean_spin8_12,mean_ke8_12,mean_riem_k8,twin_cm8_12,twin_riem_k8"
    )
    .unwrap();

    let obcs = obc_ladder_2d();
    let gammas = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16];

    for suite in suites_2d() {
        let x0_l = (off as f64) * dx + suite.x0_small_m;
        let y0_l = (off as f64) * dx + suite.y0_small_m;
        let mut twin_eng = ShelEngine::from_config(build_2d_config(
            &suite, &obcs[6], nx_l, ny_l, dx, dt, num_steps, depth, x0_l, y0_l,
        ));
        let init_snap = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off, off, dx);
        let e0: f64 = 0.5 * g * init_snap.eta_sub.iter().map(|e| e * e).sum::<f64>() * (dx * dx);

        let mut twin_snaps = Vec::with_capacity(n_samples);
        let mut twin_cm8_12_sum = 0.0;
        let mut twin_riem_sum = 0.0;
        let mut twin_cnt = 0usize;
        let (t_lo, t_hi) = if suite.id == "C_eddy_east" { (500.0, 5400.0) } else { (1400.0, 5400.0) };

        for k_snap in 0..n_samples {
            twin_eng.step_n(sample_every);
            let snap = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off, off, dx);
            let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
            if time_s >= t_lo && time_s <= t_hi {
                twin_cnt += 1;
                let w8 = compute_box_wbb(&snap.u_sub, &snap.v_sub, nx_s, ny_s, dx, dx, 8, nx_s - 8, 8, ny_s - 8);
                let w12 = compute_box_wbb(&snap.u_sub, &snap.v_sub, nx_s, ny_s, dx, dx, 12, nx_s - 12, 12, ny_s - 12);
                twin_cm8_12_sum += (w8.rhs - w12.rhs).abs();
                let (rtot, _, _, _, _) = compute_riemann_in_flux(&snap.eta_sub, &snap.u_sub, &snap.v_sub, nx_s, ny_s, dx, depth, g, 8);
                twin_riem_sum += rtot;
            }
            twin_snaps.push(snap);
        }
        let twin_cm8_12 = twin_cm8_12_sum / (twin_cnt as f64);
        let twin_riem_k8 = twin_riem_sum / (twin_cnt as f64);

        // 1. 8-OBC Factorial (over FULL post-arrival window t_lo..5400s — no cherry-picked end cutoff!)
        let fac_lines: Vec<String> = thread::scope(|s| {
            let mut hs = Vec::new();
            for obc in &obcs {
                let twin_ref = &twin_snaps;
                let suite_ref = &suite;
                hs.push(s.spawn(move || {
                    let mut eng = ShelEngine::from_config(build_2d_config(
                        suite_ref, obc, nx_s, ny_s, dx, dt, num_steps, depth, suite_ref.x0_small_m, suite_ref.y0_small_m,
                    ));
                    let (mut se, mut scm, mut sb12, mut ssp, mut ske, mut sri) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    let mut cnt = 0usize;
                    for (k_snap, twin) in twin_ref.iter().enumerate() {
                        eng.step_n(sample_every);
                        let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
                        if time_s >= t_lo && time_s <= t_hi {
                            cnt += 1;
                            let eta = eng.eta_slice();
                            let u = eng.u_slice();
                            let v = eng.v_slice();
                            let w8 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 8, nx_s - 8, 8, ny_s - 8);
                            let w12 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 12, nx_s - 12, 12, ny_s - 12);
                            scm += (w8.rhs - w12.rhs).abs();
                            sb12 += w12.rhs.abs();
                            ssp += (w8.half_spin2 - w12.half_spin2).max(0.0);
                            ske += compute_collar_ke(u, v, nx_s, ny_s, dx, 8, 12);
                            let (rtot, _, _, _, _) = compute_riemann_in_flux(eta, u, v, nx_s, ny_s, dx, depth, g, 8);
                            sri += rtot;

                            let de2: f64 = eta.iter().zip(&twin.eta_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let du2: f64 = u.iter().zip(&twin.u_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let dv2: f64 = v.iter().zip(&twin.v_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            se += (0.5 * g * de2 * dx * dx + 0.5 * depth * (du2 + dv2) * dx * dx) / e0;
                        }
                    }
                    let inv = 1.0 / (cnt as f64);
                    format!(
                        "{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                        suite_ref.id, obc.id, se * inv, scm * inv, scm / (sb12 + 1e-30),
                        ssp * inv, ske * inv, sri * inv, twin_cm8_12, twin_riem_k8
                    )
                }));
            }
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for l in fac_lines {
            writeln!(w_fac, "{l}").unwrap();
        }

        // 2. 9-point Sponge Sweep on ALL 3 SUITES with S_{8,12} (outside w=8 sponge!) + I_Riem(k=8)
        let sp_lines: Vec<String> = thread::scope(|s| {
            let mut hs = Vec::new();
            for &gamma in &gammas {
                let twin_ref = &twin_snaps;
                let suite_ref = &suite;
                hs.push(s.spawn(move || {
                    let obc = ObcSpec {
                        id: "sweep",
                        kind: "flather",
                        tangential_radiation: false,
                        sponge_enabled: gamma > 0.0,
                        sponge_width: 8,
                        sponge_gamma: gamma,
                    };
                    let mut eng = ShelEngine::from_config(build_2d_config(
                        suite_ref, &obc, nx_s, ny_s, dx, dt, num_steps, depth, suite_ref.x0_small_m, suite_ref.y0_small_m,
                    ));
                    let (mut se, mut scm8, mut sb12, mut scm26, mut ssp, mut ske, mut sri) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    let mut cnt = 0usize;
                    for (k_snap, twin) in twin_ref.iter().enumerate() {
                        eng.step_n(sample_every);
                        let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
                        if time_s >= t_lo && time_s <= t_hi {
                            cnt += 1;
                            let eta = eng.eta_slice();
                            let u = eng.u_slice();
                            let v = eng.v_slice();
                            let w2 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 2, nx_s - 2, 2, ny_s - 2);
                            let w6 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 6, nx_s - 6, 6, ny_s - 6);
                            let w8 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 8, nx_s - 8, 8, ny_s - 8);
                            let w12 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 12, nx_s - 12, 12, ny_s - 12);
                            scm8 += (w8.rhs - w12.rhs).abs();
                            sb12 += w12.rhs.abs();
                            scm26 += (w2.rhs - w6.rhs).abs();
                            ssp += (w8.half_spin2 - w12.half_spin2).max(0.0);
                            ske += compute_collar_ke(u, v, nx_s, ny_s, dx, 8, 12);
                            let (rtot, _, _, _, _) = compute_riemann_in_flux(eta, u, v, nx_s, ny_s, dx, depth, g, 8);
                            sri += rtot;

                            let de2: f64 = eta.iter().zip(&twin.eta_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let du2: f64 = u.iter().zip(&twin.u_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let dv2: f64 = v.iter().zip(&twin.v_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            se += (0.5 * g * de2 * dx * dx + 0.5 * depth * (du2 + dv2) * dx * dx) / e0;
                        }
                    }
                    let inv = 1.0 / (cnt as f64);
                    format!(
                        "{},{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                        suite_ref.id, gamma, se * inv, scm8 * inv, scm8 / (sb12 + 1e-30), scm26 * inv,
                        ssp * inv, ske * inv, sri * inv, twin_cm8_12, twin_riem_k8
                    )
                }));
            }
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for l in sp_lines {
            writeln!(w_sp, "{l}").unwrap();
        }
    }

    // 3. Symmetric 1-Defective-Edge Localization Test (Suite B centered source: W/N/S = flather, E = defective!)
    let mut w_loc = BufWriter::new(File::create(out_dir.join("track5_v2_symmetric_loc.csv")).unwrap());
    writeln!(w_loc, "defect_east,cm_e_8_12,cm_w_8_12,cm_n_8_12,cm_s_8_12,riem_e_k8,riem_w_k8,e_over_w_wbb,e_over_w_riem").unwrap();
    let suite_b = suites_2d()[1].clone();
    for (label, east_obc) in [
        ("flather_clean", &obcs[5]),
        ("east_closed_noslip", &obcs[0]),
        ("east_closed_freeslip", &obcs[1]),
        ("east_steep_sponge", &obcs[7]),
    ] {
        let mut cfg = build_2d_config(&suite_b, &obcs[5], nx_s, ny_s, dx, dt, num_steps, depth, suite_b.x0_small_m, suite_b.y0_small_m);
        cfg.boundary_conditions.sides.east = SideBoundaryConfig {
            kind: east_obc.kind.to_string(),
            tangential_radiation: east_obc.tangential_radiation,
            sponge: SpongeConfig { enabled: east_obc.sponge_enabled, width_cells: east_obc.sponge_width, gamma: east_obc.sponge_gamma },
            external_eta: ExternalEtaConfig::default(),
        };
        if east_obc.kind == "closed_noslip" {
            cfg.boundary_conditions.noslip_walls = true;
        }
        let mut eng = ShelEngine::from_config(cfg);
        let (mut cme, mut cmw, mut cmn, mut cms, mut re, mut rw) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
        let mut cnt = 0usize;
        for k_snap in 0..n_samples {
            eng.step_n(sample_every);
            let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
            if time_s >= 1400.0 {
                cnt += 1;
                let eta = eng.eta_slice();
                let u = eng.u_slice();
                let v = eng.v_slice();
                let w8 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 8, nx_s - 8, 8, ny_s - 8);
                let w12 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 12, nx_s - 12, 12, ny_s - 12);
                cme += (w8.b_east - w12.b_east).abs();
                cmw += (w8.b_west - w12.b_west).abs();
                cmn += (w8.b_north - w12.b_north).abs();
                cms += (w8.b_south - w12.b_south).abs();
                let (_, r_e, _, r_w, _) = compute_riemann_in_flux(eta, u, v, nx_s, ny_s, dx, depth, g, 8);
                re += r_e;
                rw += r_w;
            }
        }
        let inv = 1.0 / (cnt as f64);
        writeln!(
            w_loc,
            "{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.3},{:.3}",
            label, cme * inv, cmw * inv, cmn * inv, cms * inv, re * inv, rw * inv,
            cme / (cmw + 1e-30), re / (rw + 1e-30)
        )
        .unwrap();
    }
}

fn run_regime_gate(out_dir: &PathBuf) {
    let nx_s = 64usize;
    let ny_s = 64usize;
    let nx_l = 192usize;
    let ny_l = 192usize;
    let off = 64usize;
    let dx = 1000.0;
    let dt = 4.0;
    let depth = 50.0;
    let g = 9.81;
    let sample_every = 25u32;
    let n_samples = 54usize; // 5400 s
    let num_steps = (n_samples as u64) * (sample_every as u64);

    // Collar and interior areas (in W-corner counts for enstrophy density)
    // D_S^(8) has (48-1)^2 = 47^2 = 2209 interior W-corners; D_S^(12) has (40-1)^2 = 39^2 = 1521
    let area_d12 = (39.0 * 39.0) * dx * dx;
    let area_s8_12 = (47.0 * 47.0 - 39.0 * 39.0) * dx * dx;

    let obcs = obc_ladder_2d();
    let gammas = [0.0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.04, 0.08, 0.16];

    let cases: Vec<(&str, f64, f64)> = vec![
        ("A_f0_x32", 0.0, 32_000.0),
        ("R_f1e3_x32", 1.0e-3, 32_000.0),
        ("R_f1e3_x36", 1.0e-3, 36_000.0),
        ("R_f1e3_x40", 1.0e-3, 40_000.0),
        ("R_f1e3_x44", 1.0e-3, 44_000.0),
        ("R_f1e3_x48", 1.0e-3, 48_000.0),
        ("R_f1e3_x52", 1.0e-3, 52_000.0),
    ];

    let mut w = BufWriter::new(File::create(out_dir.join("track5_regime_gate_sweep.csv")).unwrap());
    writeln!(
        w,
        "case_id,f0,x0_km,gamma,mean_e_err,mean_r8_12,mean_cm8_12,mean_riem_k8,mean_spin8_12,mean_ke8_12,collar_ow_index,collar_div_frac,vortex_intrusion_pi_z,collar_signed_wbb"
    )
    .unwrap();

    for (case_id, f0, x0_m) in cases {
        let suite = Suite2DSpec {
            id: case_id,
            f0,
            x0_small_m: x0_m,
            y0_small_m: 32_000.0,
            amp_m: 0.25,
            sigma_m: 6_000.0,
        };
        let x0_l = (off as f64) * dx + suite.x0_small_m;
        let y0_l = (off as f64) * dx + suite.y0_small_m;
        let mut twin_eng = ShelEngine::from_config(build_2d_config(
            &suite, &obcs[6], nx_l, ny_l, dx, dt, num_steps, depth, x0_l, y0_l,
        ));
        let init_snap = extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off, off, dx);
        let e0: f64 = 0.5 * g * init_snap.eta_sub.iter().map(|e| e * e).sum::<f64>() * (dx * dx);

        let mut twin_snaps = Vec::with_capacity(n_samples);
        for _ in 0..n_samples {
            twin_eng.step_n(sample_every);
            twin_snaps.push(extract_sub_fields(&twin_eng, nx_l, nx_s, ny_s, off, off, dx));
        }

        // Distance from bump center to nearest outer boundary x=64km; use consistent post-arrival window
        let dist_east_m = (nx_s as f64) * dx - x0_m;
        let t_lo = if dist_east_m <= 16_000.0 { 500.0 } else { 1400.0 };
        let t_hi = 5400.0;

        let lines: Vec<String> = thread::scope(|s| {
            let mut hs = Vec::new();
            for &gamma in &gammas {
                let twin_ref = &twin_snaps;
                let suite_ref = &suite;
                hs.push(s.spawn(move || {
                    let obc = ObcSpec {
                        id: "sweep",
                        kind: "flather",
                        tangential_radiation: false,
                        sponge_enabled: gamma > 0.0,
                        sponge_width: 8,
                        sponge_gamma: gamma,
                    };
                    let mut eng = ShelEngine::from_config(build_2d_config(
                        suite_ref, &obc, nx_s, ny_s, dx, dt, num_steps, depth, suite_ref.x0_small_m, suite_ref.y0_small_m,
                    ));
                    let (mut se, mut scm, mut sb12, mut ssp, mut ske, mut sri) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
                    let (mut s_str, mut s_shr, mut s_grw, mut s_spn_int, mut s_signed_b) = (0.0, 0.0, 0.0, 0.0, 0.0);
                    let mut cnt = 0usize;
                    for (k_snap, twin) in twin_ref.iter().enumerate() {
                        eng.step_n(sample_every);
                        let time_s = (((k_snap + 1) as u64) * (sample_every as u64)) as f64 * dt;
                        if time_s >= t_lo && time_s <= t_hi {
                            cnt += 1;
                            let eta = eng.eta_slice();
                            let u = eng.u_slice();
                            let v = eng.v_slice();
                            let w8 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 8, nx_s - 8, 8, ny_s - 8);
                            let w12 = compute_box_wbb(u, v, nx_s, ny_s, dx, dx, 12, nx_s - 12, 12, ny_s - 12);
                            let d_b = w8.rhs - w12.rhs;
                            scm += d_b.abs();
                            s_signed_b += d_b;
                            sb12 += w12.rhs.abs();

                            let str_c = (w8.half_stretch2 - w12.half_stretch2).max(0.0);
                            let shr_c = (w8.half_shear2 - w12.half_shear2).max(0.0);
                            let spn_c = (w8.half_spin2 - w12.half_spin2).max(0.0);
                            let grw_c = (w8.half_growth2 - w12.half_growth2).max(0.0);
                            s_str += str_c;
                            s_shr += shr_c;
                            ssp += spn_c;
                            s_grw += grw_c;
                            s_spn_int += w12.half_spin2;

                            ske += compute_collar_ke(u, v, nx_s, ny_s, dx, 8, 12);
                            let (rtot, _, _, _, _) = compute_riemann_in_flux(eta, u, v, nx_s, ny_s, dx, depth, g, 8);
                            sri += rtot;

                            let de2: f64 = eta.iter().zip(&twin.eta_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let du2: f64 = u.iter().zip(&twin.u_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            let dv2: f64 = v.iter().zip(&twin.v_sub).map(|(a, b)| (a - b) * (a - b)).sum();
                            se += (0.5 * g * de2 * dx * dx + 0.5 * depth * (du2 + dv2) * dx * dx) / e0;
                        }
                    }
                    let inv = 1.0 / (cnt as f64);
                    let ow_idx = (s_str + s_shr - ssp) / (s_str + s_shr + ssp + 1e-30);
                    let div_frac = s_grw / (s_grw + ssp + 1e-30);
                    let pi_z = (ssp / area_s8_12) / (s_spn_int / area_d12 + 1e-30);
                    let signed_wbb = s_signed_b / (s_str + s_shr + ssp + s_grw + 1e-30);
                    format!(
                        "{},{:.1e},{:.1},{:.4},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                        case_id, f0, x0_m * 1e-3, gamma,
                        se * inv, scm / (sb12 + 1e-30), scm * inv, sri * inv, ssp * inv, ske * inv,
                        ow_idx, div_frac, pi_z, signed_wbb
                    )
                }));
            }
            hs.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for l in lines {
            writeln!(w, "{l}").unwrap();
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let out_dir = PathBuf::from(args.get(1).map(|s| s.as_str()).unwrap_or("/tmp/track5_data"));
    let mode = args.get(2).map(|s| s.as_str()).unwrap_or("all");
    fs::create_dir_all(&out_dir).unwrap();
    write_contract_json(&out_dir);

    let t0 = Instant::now();
    let mut all_ts = Vec::new();
    let mut all_sum = Vec::new();

    if mode == "regime_gate" {
        let ts0 = Instant::now();
        println!("[Track 5] Running vortex-proximity transition & prognostic regime-gate sweep ...");
        run_regime_gate(&out_dir);
        println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
        return;
    }

    if mode == "roast_v2" {
        let ts0 = Instant::now();
        println!("[Track 5] Running Roast-v2 undamped-interior collar S_{{8,12}}, Riemann baseline, and symmetric localization ...");
        run_roast_v2(&out_dir);
        println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
        return;
    }

    if mode == "maps" {
        let ts0 = Instant::now();
        println!("[Track 5] Exporting 2D spatial flow maps (Suite C @ 1200s + Suite D 3D @ 168h) ...");
        export_2d_flow_maps(&out_dir);
        println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
        return;
    }

    if mode == "all" || mode == "2d" || mode == "sponge" {
        if mode == "all" || mode == "2d" {
            for suite in suites_2d() {
                let ts0 = Instant::now();
                println!("[Track 5] Running 2D suite: {} ...", suite.id);
                let (ts, sm) = run_suite_2d(&suite);
                println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
                all_ts.extend(ts);
                all_sum.extend(sm);
            }
        }
        let ts0 = Instant::now();
        println!("[Track 5] Running 2D sponge-gamma U-curve sweep ...");
        run_sponge_sweep_2d(&out_dir);
        println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
    }

    if mode == "all" || mode == "3d" {
        let ts0 = Instant::now();
        println!("[Track 5] Running 3D suite: D_tartinville_3d ...");
        let (ts, sm) = run_suite_3d();
        println!("  -> finished in {:.2}s", ts0.elapsed().as_secs_f64());
        all_ts.extend(ts);
        all_sum.extend(sm);
    }

    // Write timeseries CSV
    {
        let mut w = BufWriter::new(File::create(out_dir.join("track5_timeseries.csv")).unwrap());
        writeln!(
            w,
            "suite,obc,step,time_s,wbb_rel_closure,b_outer,b_east,b_north,b_west,b_south,b_inner_k2,b_inner_k4,b_inner_k6,collar_mismatch_k4,collar_r_k4,collar_mismatch_e_k4,collar_mismatch_w_k4,collar_spin_frac_k4,collar_ow_frac_k4,collar_div_frac_k4,ow_neg_frac_outer,err_energy_norm,rmse_eta,rmse_vel,ow_sign_flip_frac,twin_b_outer,twin_collar_mismatch_k4"
        )
        .unwrap();
        for r in &all_ts {
            writeln!(
                w,
                "{},{},{},{:.1},{:.3e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                r.suite, r.obc, r.step, r.time_s, r.wbb_rel_closure,
                r.b_outer, r.b_east, r.b_north, r.b_west, r.b_south,
                r.b_inner_k2, r.b_inner_k4, r.b_inner_k6,
                r.collar_mismatch_k4, r.collar_r_k4,
                r.collar_mismatch_e_k4, r.collar_mismatch_w_k4,
                r.collar_spin_frac_k4, r.collar_ow_frac_k4, r.collar_div_frac_k4,
                r.ow_neg_frac_outer, r.err_energy_norm, r.rmse_eta, r.rmse_vel,
                r.ow_sign_flip_frac, r.twin_b_outer, r.twin_collar_mismatch_k4
            )
            .unwrap();
        }
    }

    // Write summary CSV
    {
        let mut w = BufWriter::new(File::create(out_dir.join("track5_summary.csv")).unwrap());
        writeln!(
            w,
            "suite,obc,max_wbb_closure,mean_err_energy_norm,peak_err_energy_norm,mean_rmse_eta,mean_ow_sign_flip,mean_collar_mismatch_k4,mean_collar_r_k4,mean_collar_mismatch_e_k4,mean_collar_mismatch_w_k4,mean_collar_spin_frac_k4,mean_collar_ow_frac_k4,mean_collar_div_frac_k4,mean_ow_neg_frac,mean_abs_b_outer,mean_abs_twin_b_outer"
        )
        .unwrap();
        for s in &all_sum {
            writeln!(
                w,
                "{},{},{:.3e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
                s.suite, s.obc, s.max_wbb_closure, s.mean_err_energy_norm, s.peak_err_energy_norm,
                s.mean_rmse_eta, s.mean_ow_sign_flip, s.mean_collar_mismatch_k4, s.mean_collar_r_k4,
                s.mean_collar_mismatch_e_k4, s.mean_collar_mismatch_w_k4,
                s.mean_collar_spin_frac_k4, s.mean_collar_ow_frac_k4, s.mean_collar_div_frac_k4,
                s.mean_ow_neg_frac, s.mean_abs_b_outer, s.mean_abs_twin_b_outer
            )
            .unwrap();
        }
    }

    println!(
        "\n[Track 5] Complete in {:.2}s! Wrote {} timeseries rows & {} summary rows to {}",
        t0.elapsed().as_secs_f64(),
        all_ts.len(),
        all_sum.len(),
        out_dir.display()
    );
}
