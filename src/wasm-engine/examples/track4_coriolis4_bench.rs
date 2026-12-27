//! Track 4 Reproducible Benchmark Suite (Multi-Core Parallel via std::thread::scope):
//! 4th-Order Skew-Symmetric Kronecker Coriolis (I_x^(4) (x) I_y^(4)) +
//! Physics-Split Beckers Vandermonde (U5/MP5) Advection on 3D Arakawa C-Grids.
//!
//! Runs 5 reproducible suites in strict IEEE-754 `f64` precision and emits CSV datasets:
//!   1. `track4_tartinville_factorial_summary.csv`, `track4_tartinville_timeseries.csv`,
//!      `track4_tartinville_snapshots.csv` (8-cell 4x2 factorial on 144h Tartinville 1998)
//!   2. `track4_grid_convergence.csv` (38x38, 52x52, 64x64 grid convergence oracle)
//!   3. `track4_burger_sweep.csv` & `track4_vortex_generality.csv`
//!      (R0 = 2..5 km Burger-number sweep + Verzicco 1997 & Mahdinia 2017)
//!   4. `track4_skew_and_timing.csv` (Exact discrete Coriolis work audit + uncontended n=10 timing)
//!   5. `track4_dispersion_theory.csv` (Analytical C-grid Fourier symbol & dispersion anisotropy)
//!
//! Usage:
//!   cargo run --release --example track4_coriolis4_bench -- /tmp/track4_data [all|1|2|3|4|5]

use std::collections::HashMap;
use std::env;
use std::f64::consts::PI;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::PathBuf;
use std::thread;
use std::time::Instant;

use shel_wasm_engine::config::*;
use shel_wasm_engine::ShelEngine;

fn minimal_basin_config(
    nx: usize,
    ny: usize,
    dx: f64,
    dy: f64,
    dt: f64,
    num_steps: u64,
    depth: f64,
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
        id: "track4-bench".to_string(),
        name: "Track 4 Bench".to_string(),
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

fn tartinville_config(
    nx: usize,
    ny: usize,
    dx: f64,
    dt: f64,
    n_steps: usize,
    adv_order: u8,
    cor_order: u8,
    r0_m: f64,
) -> ScenarioConfig {
    let mut cfg = minimal_basin_config(nx, ny, dx, dx, dt, n_steps as u64, 20.0);
    cfg.physics.rho0 = 1025.858;
    cfg.physics.coriolis.enabled = true;
    cfg.physics.coriolis.f0 = 1.15e-4;
    cfg.physics.bottom_friction.scheme = "none".to_string();

    let mut s2 = Stage2Config::default();
    s2.enabled = true;
    s2.precision_mode = "strict_f64".to_string();
    s2.barotropic_coupling = false;
    s2.horizontal_viscosity_nu = 0.0;
    s2.momentum_advection_3d = true;
    s2.advection_order_3d = adv_order;
    s2.coriolis_order_3d = cor_order;
    s2.vertical_grid = VerticalGridConfig {
        kind: "sigma".to_string(),
        domain_depth_m: 20.0,
        layers: Vec::new(),
        nz: 20,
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
        vortex_radius_m: r0_m,
        vortex_thickness_m: 10.0,
        horizontal_diffusivity_k: 0.0,
        advection_enabled: true,
        ..Baroclinic3DConfig::default()
    });
    cfg.stage2 = Some(s2);
    cfg
}

struct AzimuthalModes {
    m1_rel: f64,
    m2_rel: f64,
    m3_rel: f64,
    m4_rel: f64,
    m6_rel: f64,
    m8_rel: f64,
    s_min: f64,
    enstrophy: f64,
}

fn compute_surface_modes_and_enstrophy(
    eng: &mut ShelEngine,
    nx: usize,
    ny: usize,
    dx: f64,
    s_amb: f64,
    use_temp_anomaly: bool,
    t_amb: f64,
) -> (AzimuthalModes, Vec<f64>) {
    let ic = nx / 2;
    let jc = ny / 2;
    let mut surf_field = vec![0.0_f64; ny * nx];
    let mut u_surf = vec![0.0_f64; ny * nx];
    let mut v_surf = vec![0.0_f64; ny * nx];
    let mut s_min = f64::INFINITY;

    for j in 0..ny {
        for i in 0..nx {
            let prof = eng.hydro3d_column_profile(j, i).unwrap();
            let k_top = prof.nz - 1;
            let s = prof.salt_psu[k_top];
            let t = prof.temp_c[k_top];
            s_min = s_min.min(s);
            surf_field[j * nx + i] = if use_temp_anomaly { t } else { s };
            u_surf[j * nx + i] = prof.u_ms[k_top];
            v_surf[j * nx + i] = prof.v_ms[k_top];
        }
    }

    let mut m0 = 0.0_f64;
    let modes = [1usize, 2, 3, 4, 6, 8];
    let mut cos_sum = [0.0_f64; 6];
    let mut sin_sum = [0.0_f64; 6];

    for j in 0..ny {
        for i in 0..nx {
            let val = surf_field[j * nx + i];
            let a = if use_temp_anomaly {
                (val - t_amb).abs()
            } else {
                (s_amb - val).max(0.0)
            };
            m0 += a;
            let rx = (i as f64) - (ic as f64);
            let ry = (j as f64) - (jc as f64);
            if rx == 0.0 && ry == 0.0 {
                continue;
            }
            let theta = ry.atan2(rx);
            for (idx, &m) in modes.iter().enumerate() {
                let ang = (m as f64) * theta;
                cos_sum[idx] += a * ang.cos();
                sin_sum[idx] += a * ang.sin();
            }
        }
    }

    let denom = m0.max(1e-30);
    let m_rel = |idx: usize| cos_sum[idx].hypot(sin_sum[idx]) / denom;

    let mut enstrophy = 0.0_f64;
    for j in 1..(ny - 1) {
        for i in 1..(nx - 1) {
            let dv_dx = (v_surf[j * nx + (i + 1)] - v_surf[j * nx + (i - 1)]) / (2.0 * dx);
            let du_dy = (u_surf[(j + 1) * nx + i] - u_surf[(j - 1) * nx + i]) / (2.0 * dx);
            let zeta = dv_dx - du_dy;
            enstrophy += 0.5 * zeta * zeta * dx * dx;
        }
    }

    (
        AzimuthalModes {
            m1_rel: m_rel(0),
            m2_rel: m_rel(1),
            m3_rel: m_rel(2),
            m4_rel: m_rel(3),
            m6_rel: m_rel(4),
            m8_rel: m_rel(5),
            s_min,
            enstrophy,
        },
        surf_field,
    )
}

fn run_suite1_tartinville_factorial(out_dir: &PathBuf) {
    println!("=== Suite 1: 144h Tartinville (1998) 4x2 Factorial (strict_f64, 8 parallel threads) ===");
    let combos: Vec<(u8, u8)> = [1u8, 2, 3, 5]
        .iter()
        .flat_map(|&adv| [2u8, 4].iter().map(move |&cor| (adv, cor)))
        .collect();

    let results: Vec<(String, Vec<String>, Vec<String>, String)> = thread::scope(|s| {
        let handles: Vec<_> = combos
            .iter()
            .map(|&(adv, cor)| {
                s.spawn(move || {
                    let nx = 38usize;
                    let ny = 38usize;
                    let dx = 1000.0;
                    let dt = 60.0;
                    let steps_per_6h = 360usize;
                    let total_blocks = 24usize;
                    let label = match adv {
                        1 => format!("U1_Cor{cor}"),
                        2 => format!("MC2_Cor{cor}"),
                        3 => format!("U3Koren_Cor{cor}"),
                        _ => format!("U5MP5_Cor{cor}"),
                    };

                    let cfg = tartinville_config(nx, ny, dx, dt, steps_per_6h * total_blocks, adv, cor, 3000.0);
                    let mut eng = ShelEngine::from_config(cfg);
                    let t0 = eng.hydro3d_telemetry().unwrap();
                    let salt0 = t0.total_salt_mass_kg;

                    let mut ke_6h_gj = 0.0;
                    let mut ke_sum = 0.0;
                    let mut ape_sum = 0.0;
                    let mut m2_peak = 0.0_f64;
                    let mut m4_peak = 0.0_f64;
                    let mut ts_rows = Vec::with_capacity(25);
                    let mut snap_rows = Vec::new();

                    let (m0_init, _) = compute_surface_modes_and_enstrophy(&mut eng, nx, ny, dx, 34.85, false, 10.0);
                    ts_rows.push(format!(
                        "{adv},{cor},{label},0,{:.6},{:.6},{:.6},{:.6},{:.4},{:.6e},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6}",
                        (t0.baroclinic_ke_j + t0.barotropic_ke_j) * 1e-9,
                        t0.ape_j * 1e-9,
                        t0.delta_rpe_j * 1e-9,
                        m0_init.s_min,
                        t0.max_speed_3d_ms * 100.0,
                        m0_init.enstrophy,
                        m0_init.m1_rel,
                        m0_init.m2_rel,
                        m0_init.m3_rel,
                        m0_init.m4_rel,
                        m0_init.m6_rel,
                        m0_init.m8_rel,
                        m0_init.m2_rel / m0_init.m4_rel.max(1e-12),
                    ));

                    let mut last_modes = m0_init;
                    let mut last_tel = t0;

                    for blk in 1..=total_blocks {
                        assert!(eng.step_n(steps_per_6h as u32));
                        let hour = blk * 6;
                        let tel = eng.hydro3d_telemetry().unwrap();
                        let ke_gj = (tel.baroclinic_ke_j + tel.barotropic_ke_j) * 1e-9;
                        let ape_gj = tel.ape_j * 1e-9;
                        let drpe_gj = tel.delta_rpe_j * 1e-9;
                        if blk == 1 {
                            ke_6h_gj = ke_gj;
                        }
                        ke_sum += ke_gj;
                        ape_sum += ape_gj;

                        let (modes, surf) =
                            compute_surface_modes_and_enstrophy(&mut eng, nx, ny, dx, 34.85, false, 10.0);
                        m2_peak = m2_peak.max(modes.m2_rel);
                        m4_peak = m4_peak.max(modes.m4_rel);
                        let ratio = modes.m2_rel / modes.m4_rel.max(1e-12);

                        ts_rows.push(format!(
                            "{adv},{cor},{label},{hour},{ke_gj:.6},{ape_gj:.6},{drpe_gj:.6},{:.6},{:.4},{:.6e},{:.6},{:.6},{:.6},{:.6},{:.6},{:.6},{ratio:.6}",
                            modes.s_min,
                            tel.max_speed_3d_ms * 100.0,
                            modes.enstrophy,
                            modes.m1_rel,
                            modes.m2_rel,
                            modes.m3_rel,
                            modes.m4_rel,
                            modes.m6_rel,
                            modes.m8_rel,
                        ));

                        if hour == 48 || hour == 96 || hour == 144 {
                            for j in 0..ny {
                                for i in 0..nx {
                                    snap_rows.push(format!(
                                        "{adv},{cor},{label},{hour},{j},{i},{:.6}",
                                        surf[j * nx + i]
                                    ));
                                }
                            }
                        }
                        last_modes = modes;
                        last_tel = tel;
                    }

                    let ke_avg = ke_sum / (total_blocks as f64);
                    let ape_avg = ape_sum / (total_blocks as f64);
                    let drpe_144 = last_tel.delta_rpe_j * 1e-9;
                    let salt_drift = (last_tel.total_salt_mass_kg - salt0).abs() / salt0;
                    let ratio_144 = last_modes.m2_rel / last_modes.m4_rel.max(1e-12);
                    let dom = if ratio_144 >= 1.5 {
                        "Mode2"
                    } else if ratio_144 <= 0.67 {
                        "Mode4"
                    } else {
                        "Mixed"
                    };

                    let log_line = format!(
                        "  {label:<12} | KE6h={ke_6h_gj:.3} GJ | KEavg={ke_avg:.3} GJ | dRPE={drpe_144:.4} GJ | Smin={:.4} | m2={:.4} m4={:.4} (m2/m4={ratio_144:.2}x, {dom}) | drift={salt_drift:.2e}",
                        last_modes.s_min, last_modes.m2_rel, last_modes.m4_rel
                    );
                    let sum_row = format!(
                        "{adv},{cor},{label},{ke_6h_gj:.6},{ke_avg:.6},{ape_avg:.6},{drpe_144:.6},{:.6},{:.4},{:.6e},{:.6},{:.6},{ratio_144:.6},{m2_peak:.6},{m4_peak:.6},{salt_drift:.3e},{dom}",
                        last_modes.s_min,
                        last_tel.max_speed_3d_ms * 100.0,
                        last_modes.enstrophy,
                        last_modes.m2_rel,
                        last_modes.m4_rel,
                    );
                    (sum_row, ts_rows, snap_rows, log_line)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut f_sum = BufWriter::new(
        File::create(out_dir.join("track4_tartinville_factorial_summary.csv")).unwrap(),
    );
    let mut f_ts = BufWriter::new(
        File::create(out_dir.join("track4_tartinville_timeseries.csv")).unwrap(),
    );
    let mut f_snap = BufWriter::new(
        File::create(out_dir.join("track4_tartinville_snapshots.csv")).unwrap(),
    );

    writeln!(
        f_sum,
        "adv_order,cor_order,label,ke_6h_gj,ke_144h_avg_gj,ape_144h_avg_gj,drpe_144h_gj,s_min_144h,u_max_144h_cms,enstrophy_144h,m2_rel_144h,m4_rel_144h,m2_over_m4_144h,m2_rel_peak,m4_rel_peak,salt_rel_drift,dominant_mode"
    )
    .unwrap();
    writeln!(
        f_ts,
        "adv_order,cor_order,label,hour,ke_gj,ape_gj,drpe_gj,s_min,u_max_cms,enstrophy,m1_rel,m2_rel,m3_rel,m4_rel,m6_rel,m8_rel,m2_over_m4"
    )
    .unwrap();
    writeln!(f_snap, "adv_order,cor_order,label,hour,iy,ix,salt_psu").unwrap();

    for (sum_row, ts_rows, snap_rows, log_line) in results {
        println!("{log_line}");
        writeln!(f_sum, "{sum_row}").unwrap();
        for r in ts_rows {
            writeln!(f_ts, "{r}").unwrap();
        }
        for r in snap_rows {
            writeln!(f_snap, "{r}").unwrap();
        }
    }
}

fn run_suite2_grid_convergence(out_dir: &PathBuf) {
    println!("\n=== Suite 2: Tartinville (1998) Grid-Convergence Oracle (38^2, 52^2, 64^2, parallel) ===");
    // Keep physical domain 38 km x 38 km constant:
    // 38x38 @ dx=1000.0m (dt=60s, 8640 steps = 144h)
    // 52x52 @ dx=730.77m (dt=45s, 11520 steps = 144h)
    // 64x64 @ dx=593.75m (dt=36s, 14400 steps = 144h)
    let jobs: Vec<(usize, f64, f64, usize, usize, u8)> = [
        (38usize, 1000.0_f64, 60.0_f64, 360usize, 8640usize),
        (52usize, 38000.0 / 52.0, 45.0_f64, 480usize, 11520usize),
        (64usize, 38000.0 / 64.0, 36.0_f64, 600usize, 14400usize),
    ]
    .iter()
    .flat_map(|&(nx, dx, dt, s6, s144)| [2u8, 4u8].iter().map(move |&cor| (nx, dx, dt, s6, s144, cor)))
    .collect();

    let rows: Vec<(String, String)> = thread::scope(|s| {
        let handles: Vec<_> = jobs
            .iter()
            .map(|&(nx, dx, dt, steps_6h, steps_144h, cor)| {
                s.spawn(move || {
                    let label = format!("N{nx}_U5MP5_Cor{cor}");
                    let cfg = tartinville_config(nx, nx, dx, dt, steps_144h, 5, cor, 3000.0);
                    let mut eng = ShelEngine::from_config(cfg);
                    let salt0 = eng.hydro3d_telemetry().unwrap().total_salt_mass_kg;

                    assert!(eng.step_n(steps_6h as u32));
                    let t6 = eng.hydro3d_telemetry().unwrap();
                    let ke_6h_gj = (t6.baroclinic_ke_j + t6.barotropic_ke_j) * 1e-9;

                    assert!(eng.step_n((steps_144h - steps_6h) as u32));
                    let t144 = eng.hydro3d_telemetry().unwrap();
                    let (modes, _) =
                        compute_surface_modes_and_enstrophy(&mut eng, nx, nx, dx, 34.85, false, 10.0);
                    let drpe = t144.delta_rpe_j * 1e-9;
                    let ratio = modes.m2_rel / modes.m4_rel.max(1e-12);
                    let salt_drift = (t144.total_salt_mass_kg - salt0).abs() / salt0;

                    let log_line = format!(
                        "  {label:<18} (R0/dx={:.2}) | dRPE={drpe:.4} GJ | m2={:.4} m4={:.4} (m2/m4={ratio:.2}x)",
                        3000.0 / dx,
                        modes.m2_rel,
                        modes.m4_rel
                    );
                    let csv_row = format!(
                        "{nx},{dx:.3},{dt:.1},{:.3},5,{cor},{label},{ke_6h_gj:.6},{drpe:.6},{:.6},{:.4},{:.6},{:.6},{ratio:.6},{salt_drift:.3e}",
                        3000.0 / dx,
                        modes.s_min,
                        t144.max_speed_3d_ms * 100.0,
                        modes.m2_rel,
                        modes.m4_rel,
                    );
                    (csv_row, log_line)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut f = BufWriter::new(File::create(out_dir.join("track4_grid_convergence.csv")).unwrap());
    writeln!(
        f,
        "nx,dx_m,dt_s,r0_over_dx,adv_order,cor_order,label,ke_6h_gj,drpe_144h_gj,s_min_144h,u_max_144h_cms,m2_rel_144h,m4_rel_144h,m2_over_m4_144h,salt_rel_drift"
    )
    .unwrap();
    for (csv_row, log_line) in rows {
        println!("{log_line}");
        writeln!(f, "{csv_row}").unwrap();
    }
}

fn run_suite3_burger_and_generality(out_dir: &PathBuf) {
    println!("\n=== Suite 3a: Burger-Number Sweep (R0 = 2.0..5.0 km, U5/MP5, 10 parallel threads) ===");
    let bu_jobs: Vec<(f64, u8)> = [2000.0_f64, 2500.0, 3000.0, 4000.0, 5000.0]
        .iter()
        .flat_map(|&r0| [2u8, 4u8].iter().map(move |&cor| (r0, cor)))
        .collect();

    let bu_rows: Vec<(String, String)> = thread::scope(|s| {
        let handles: Vec<_> = bu_jobs
            .iter()
            .map(|&(r0, cor)| {
                s.spawn(move || {
                    let cfg = tartinville_config(38, 38, 1000.0, 60.0, 8640, 5, cor, r0);
                    let mut eng = ShelEngine::from_config(cfg);
                    let t0 = eng.hydro3d_telemetry().unwrap();
                    let rd = t0.analytical_cylinder.as_ref().map(|a| a.rd_m).unwrap_or(2491.0);
                    let bu = (rd / r0).powi(2);
                    let theta_gl = 2.0 * bu;

                    assert!(eng.step_n(8640));
                    let t144 = eng.hydro3d_telemetry().unwrap();
                    let (modes, _) =
                        compute_surface_modes_and_enstrophy(&mut eng, 38, 38, 1000.0, 34.85, false, 10.0);
                    let drpe = t144.delta_rpe_j * 1e-9;
                    let ratio = modes.m2_rel / modes.m4_rel.max(1e-12);
                    let dom = if modes.m2_rel >= modes.m3_rel && modes.m2_rel >= modes.m4_rel {
                        "Mode2"
                    } else if modes.m3_rel >= modes.m4_rel {
                        "Mode3"
                    } else {
                        "Mode4"
                    };

                    let log_line = format!(
                        "  R0={r0:4.0}m (Bu={bu:.3}) Cor{cor} | dRPE={drpe:.4} GJ | m2={:.4} m3={:.4} m4={:.4} (m2/m4={ratio:.2}x, {dom})",
                        modes.m2_rel, modes.m3_rel, modes.m4_rel
                    );
                    let csv_row = format!(
                        "{r0:.1},{rd:.2},{bu:.5},{theta_gl:.5},{cor},{drpe:.6},{:.6},{:.6},{:.6},{ratio:.6},{dom}",
                        modes.m2_rel, modes.m3_rel, modes.m4_rel
                    );
                    (csv_row, log_line)
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut f_bu = BufWriter::new(File::create(out_dir.join("track4_burger_sweep.csv")).unwrap());
    writeln!(
        f_bu,
        "r0_m,rd_m,burger_num,theta_gl,cor_order,drpe_144h_gj,m2_rel_144h,m3_rel_144h,m4_rel_144h,m2_over_m4_144h,dominant_mode"
    )
    .unwrap();
    for (csv_row, log_line) in bu_rows {
        println!("{log_line}");
        writeln!(f_bu, "{csv_row}").unwrap();
    }

    println!("\n=== Suite 3b: Cross-Benchmark Generality (Verzicco 1997 & Mahdinia 2017, 12 parallel threads) ===");
    let gen_jobs: Vec<(bool, u8, u8)> = [true, false]
        .iter()
        .flat_map(|&is_verz| {
            [2u8, 3u8, 5u8]
                .iter()
                .flat_map(move |&adv| [2u8, 4u8].iter().map(move |&cor| (is_verz, adv, cor)))
        })
        .collect();

    let gen_results: Vec<(String, u8, u8, f64, f64, f64, f64, f64)> = thread::scope(|s| {
        let handles: Vec<_> = gen_jobs
            .iter()
            .map(|&(is_verz, adv, cor)| {
                s.spawn(move || {
                    if is_verz {
                        let mut cfg = minimal_basin_config(28, 28, 1500.0, 1500.0, 45.0, 1920, 80.0);
                        cfg.physics.rho0 = 1025.0;
                        cfg.physics.coriolis.f0 = 1.0e-4;
                        cfg.physics.bottom_friction.scheme = "linear".to_string();
                        cfg.physics.bottom_friction.linear_drag_r = 0.005;
                        let mut s2 = Stage2Config::default();
                        s2.enabled = true;
                        s2.precision_mode = "strict_f64".to_string();
                        s2.barotropic_coupling = false;
                        s2.horizontal_viscosity_nu = 0.0;
                        s2.momentum_advection_3d = true;
                        s2.advection_order_3d = adv;
                        s2.coriolis_order_3d = cor;
                        s2.vertical_grid = VerticalGridConfig {
                            kind: "sigma".to_string(),
                            domain_depth_m: 80.0,
                            layers: Vec::new(),
                            nz: 12,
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
                            eos: "unesco_1983".to_string(),
                            initial_3d_preset: "verzicco_cylinder".to_string(),
                            initial_temp_c: 12.0,
                            initial_salt_psu: 35.0,
                            vortex_radius_m: 4500.0,
                            vortex_thickness_m: 40.0,
                            vortex_delta_t_c: 3.5,
                            perturb_mode: 0,
                            perturb_amp: 0.0,
                            horizontal_diffusivity_k: 0.0,
                            advection_enabled: true,
                            ..Baroclinic3DConfig::default()
                        });
                        cfg.stage2 = Some(s2);
                        let mut eng = ShelEngine::from_config(cfg);
                        assert!(eng.step_n(1920));
                        let tel = eng.hydro3d_telemetry().unwrap();
                        let (modes, _) =
                            compute_surface_modes_and_enstrophy(&mut eng, 28, 28, 1500.0, 35.0, true, 12.0);
                        (
                            "verzicco_1997".to_string(),
                            adv,
                            cor,
                            (tel.baroclinic_ke_j + tel.barotropic_ke_j) * 1e-9,
                            tel.delta_rpe_j * 1e-9,
                            tel.max_speed_3d_ms * 100.0,
                            modes.m2_rel,
                            modes.m4_rel,
                        )
                    } else {
                        let mut cfg = minimal_basin_config(28, 28, 2000.0, 2000.0, 45.0, 1920, 200.0);
                        cfg.physics.rho0 = 1025.0;
                        cfg.physics.coriolis.f0 = 1.0e-4;
                        cfg.physics.bottom_friction.scheme = "none".to_string();
                        let mut s2 = Stage2Config::default();
                        s2.enabled = true;
                        s2.precision_mode = "strict_f64".to_string();
                        s2.barotropic_coupling = false;
                        s2.horizontal_viscosity_nu = 0.0;
                        s2.momentum_advection_3d = true;
                        s2.advection_order_3d = adv;
                        s2.coriolis_order_3d = cor;
                        s2.vertical_grid = VerticalGridConfig {
                            kind: "sigma".to_string(),
                            domain_depth_m: 200.0,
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
                            eos: "unesco_1983".to_string(),
                            initial_3d_preset: "mahdinia_gaussian".to_string(),
                            initial_temp_c: 12.0,
                            initial_salt_psu: 35.0,
                            temp_strat_delta_c: 6.0,
                            vortex_radius_m: 10000.0,
                            vortex_thickness_m: 70.0,
                            vortex_z_center_m: -100.0,
                            vortex_peak_speed_ms: 0.15,
                            perturb_mode: 0,
                            perturb_amp: 0.0,
                            horizontal_diffusivity_k: 0.0,
                            advection_enabled: true,
                            ..Baroclinic3DConfig::default()
                        });
                        cfg.stage2 = Some(s2);
                        let mut eng = ShelEngine::from_config(cfg);
                        assert!(eng.step_n(1920));
                        let tel = eng.hydro3d_telemetry().unwrap();
                        let edge_t = eng.hydro3d_column_profile(2, 2).unwrap().temp_c[11];
                        let ic = 14usize;
                        let jc = 14usize;
                        let mut m0 = 0.0_f64;
                        let mut c2 = 0.0_f64;
                        let mut s2_sum = 0.0_f64;
                        let mut c4 = 0.0_f64;
                        let mut s4_sum = 0.0_f64;
                        for j in 0..28 {
                            for i in 0..28 {
                                let t_k = eng.hydro3d_column_profile(j, i).unwrap().temp_c[11];
                                let a = (t_k - edge_t).abs();
                                m0 += a;
                                let rx = (i as f64) - (ic as f64);
                                let ry = (j as f64) - (jc as f64);
                                if rx == 0.0 && ry == 0.0 {
                                    continue;
                                }
                                let th = ry.atan2(rx);
                                c2 += a * (2.0 * th).cos();
                                s2_sum += a * (2.0 * th).sin();
                                c4 += a * (4.0 * th).cos();
                                s4_sum += a * (4.0 * th).sin();
                            }
                        }
                        (
                            "mahdinia_2017".to_string(),
                            adv,
                            cor,
                            (tel.baroclinic_ke_j + tel.barotropic_ke_j) * 1e-9,
                            tel.delta_rpe_j * 1e-9,
                            tel.max_speed_3d_ms * 100.0,
                            c2.hypot(s2_sum) / m0.max(1e-30),
                            c4.hypot(s4_sum) / m0.max(1e-30),
                        )
                    }
                })
            })
            .collect();
        handles.into_iter().map(|h| h.join().unwrap()).collect()
    });

    let mut f_gen =
        BufWriter::new(File::create(out_dir.join("track4_vortex_generality.csv")).unwrap());
    writeln!(
        f_gen,
        "benchmark,adv_order,cor_order,ke_final_gj,drpe_final_gj,u_max_cms,m2_rel,m4_rel,m4_reduction_vs_cor2"
    )
    .unwrap();
    let mut m4_ref = 1.0_f64;
    for (bench, adv, cor, ke, drpe, umax, m2, m4) in gen_results {
        if cor == 2 {
            m4_ref = m4.max(1e-12);
        }
        let red = m4_ref / m4.max(1e-12);
        println!(
            "  {bench:<13} adv={adv} Cor{cor} | dRPE={drpe:.4} GJ | m2={m2:.5} m4={m4:.5} (m4_red={red:.2}x)"
        );
        writeln!(
            f_gen,
            "{bench},{adv},{cor},{ke:.6},{drpe:.6},{umax:.4},{m2:.6},{m4:.6},{red:.4}"
        )
        .unwrap();
    }
}

fn run_suite4_skew_and_timing(out_dir: &PathBuf) {
    println!("\n=== Suite 4: Exact Skew-Symmetry Audit & Uncontended n=10 Median ± IQR/2 Timing ===");
    let mut f = BufWriter::new(File::create(out_dir.join("track4_skew_and_timing.csv")).unwrap());
    writeln!(f, "metric,cor_order,value,iqr_half,unit,notes").unwrap();

    let nx = 38usize;
    let ny = 38usize;
    let w4 = [-0.0625_f64, 0.5625, 0.5625, -0.0625];
    let mut u = vec![0.0_f64; ny * (nx + 1)];
    let mut v = vec![0.0_f64; (ny + 1) * nx];
    let mut seed: u64 = 0x9E37_79B9_7F4A_7C15;
    let mut next_f = || -> f64 {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        ((seed >> 11) as f64) / ((1u64 << 53) as f64) - 0.5
    };
    for j in 3..(ny - 3) {
        for i in 3..(nx - 2) {
            u[j * (nx + 1) + i] = next_f();
        }
    }
    for j in 3..(ny - 2) {
        for i in 3..(nx - 3) {
            v[j * nx + i] = next_f();
        }
    }

    let mut work_u4 = 0.0_f64;
    let mut work_v4 = 0.0_f64;
    let mut norm_u = 0.0_f64;
    let mut norm_v = 0.0_f64;
    for j in 1..(ny - 1) {
        for i in 2..(nx - 1) {
            let mut vat = 0.0;
            for (dj, &wy) in w4.iter().enumerate() {
                for (di, &wx) in w4.iter().enumerate() {
                    vat += wy * wx * v[(j + dj - 1) * nx + (i + di - 2)];
                }
            }
            let uv = u[j * (nx + 1) + i];
            work_u4 += uv * vat;
            norm_u += uv * uv;
        }
    }
    for j in 2..(ny - 1) {
        for i in 1..(nx - 1) {
            let mut uat = 0.0;
            for (dj, &wy) in w4.iter().enumerate() {
                for (di, &wx) in w4.iter().enumerate() {
                    uat += wy * wx * u[(j + dj - 2) * (nx + 1) + (i + di - 1)];
                }
            }
            let vv = v[j * nx + i];
            work_v4 += vv * uat;
            norm_v += vv * vv;
        }
    }
    let rel_skew_err = (work_u4 - work_v4).abs() / (norm_u.sqrt() * norm_v.sqrt());
    println!("  Interior Cor4 exact skew-symmetry residual: {rel_skew_err:.3e}");
    writeln!(
        f,
        "interior_skew_residual,4,{rel_skew_err:.6e},0.0,dimensionless,exact_palindromic_transpose"
    )
    .unwrap();

    // Uncontended single-threaded n=10 timing: 120 steps (2h) of Tartinville U5/MP5 Cor2 vs Cor4
    let mut medians = [0.0_f64; 2];
    for (ci, &cor) in [2u8, 4u8].iter().enumerate() {
        let mut times_ms = Vec::with_capacity(10);
        {
            let mut eng = ShelEngine::from_config(tartinville_config(38, 38, 1000.0, 60.0, 120, 5, cor, 3000.0));
            assert!(eng.step_n(40));
        }
        for _ in 0..10 {
            let mut eng = ShelEngine::from_config(tartinville_config(38, 38, 1000.0, 60.0, 120, 5, cor, 3000.0));
            let t0 = Instant::now();
            assert!(eng.step_n(120));
            times_ms.push(t0.elapsed().as_secs_f64() * 1000.0);
        }
        times_ms.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let median = 0.5 * (times_ms[4] + times_ms[5]);
        let q1 = times_ms[2];
        let q3 = times_ms[7];
        let iqr_half = 0.5 * (q3 - q1);
        medians[ci] = median;
        println!("  U5/MP5 Cor{cor} (120 steps, 38x38x20, n=10): {median:.2} ± {iqr_half:.2} ms");
        writeln!(
            f,
            "runtime_120steps_ms,{cor},{median:.4},{iqr_half:.4},ms,n10_median_iqr_half"
        )
        .unwrap();
    }
    let overhead_pct = 100.0 * (medians[1] - medians[0]) / medians[0];
    println!("  Cor4 wall-clock overhead vs Cor2: {overhead_pct:+.2}%");
    writeln!(
        f,
        "cor4_overhead_pct,4,{overhead_pct:.4},0.0,percent,relative_to_cor2"
    )
    .unwrap();
}

fn run_suite5_dispersion_theory(out_dir: &PathBuf) {
    println!("\n=== Suite 5: Analytical C-Grid Fourier Symbol & Dispersion Anisotropy ===");
    let mut f = BufWriter::new(File::create(out_dir.join("track4_dispersion_theory.csv")).unwrap());
    writeln!(
        f,
        "k_dx,lambda_over_dx,i2_axial,i2_diag,i4_axial,i4_diag,err_i2_axial,err_i4_axial,aniso_i2,aniso_i4,rd_over_dx,omega_aniso_cor2,omega_aniso_cor4"
    )
    .unwrap();

    let i2 = |tx: f64, ty: f64| (0.5 * tx).cos() * (0.5 * ty).cos();
    let i4_1d = |t: f64| 1.125 * (0.5 * t).cos() - 0.125 * (1.5 * t).cos();
    let i4 = |tx: f64, ty: f64| i4_1d(tx) * i4_1d(ty);

    let omega_cgrid = |tx: f64, ty: f64, i_hat: f64, rd_dx: f64| -> f64 {
        let k2_disc = 4.0 * (0.5 * tx).sin().powi(2) + 4.0 * (0.5 * ty).sin().powi(2);
        (i_hat * i_hat + rd_dx * rd_dx * k2_disc).sqrt()
    };

    for &rd_dx in &[0.5_f64, 1.0, 2.5, 5.0] {
        for step in 1..=64 {
            let k_dx = PI * (step as f64) / 64.0;
            let lam_dx = 2.0 * PI / k_dx;
            let s2 = std::f64::consts::FRAC_1_SQRT_2;

            let i2_ax = i2(k_dx, 0.0);
            let i2_dg = i2(k_dx * s2, k_dx * s2);
            let i4_ax = i4(k_dx, 0.0);
            let i4_dg = i4(k_dx * s2, k_dx * s2);

            let w_ex = (1.0 + rd_dx * rd_dx * k_dx * k_dx).sqrt();
            let w2_ax = omega_cgrid(k_dx, 0.0, i2_ax, rd_dx);
            let w2_dg = omega_cgrid(k_dx * s2, k_dx * s2, i2_dg, rd_dx);
            let w4_ax = omega_cgrid(k_dx, 0.0, i4_ax, rd_dx);
            let w4_dg = omega_cgrid(k_dx * s2, k_dx * s2, i4_dg, rd_dx);

            writeln!(
                f,
                "{k_dx:.6},{lam_dx:.4},{i2_ax:.6},{i2_dg:.6},{i4_ax:.6},{i4_dg:.6},{:.6},{:.6},{:.6},{:.6},{rd_dx:.2},{:.6},{:.6}",
                (1.0 - i2_ax).abs(),
                (1.0 - i4_ax).abs(),
                (i2_dg - i2_ax).abs(),
                (i4_dg - i4_ax).abs(),
                (w2_dg - w2_ax).abs() / w_ex,
                (w4_dg - w4_ax).abs() / w_ex,
            )
            .unwrap();
        }
    }
    println!("  Wrote 256 analytical dispersion rows to track4_dispersion_theory.csv");
}

fn main() {
    let out_str = env::args()
        .nth(1)
        .unwrap_or_else(|| "/tmp/track4_data".to_string());
    let suite = env::args().nth(2).unwrap_or_else(|| "all".to_string());
    let out_dir = PathBuf::from(out_str);
    fs::create_dir_all(&out_dir).expect("failed to create output directory");

    let t_start = Instant::now();
    if suite == "all" || suite == "5" {
        run_suite5_dispersion_theory(&out_dir);
    }
    if suite == "all" || suite == "4" {
        run_suite4_skew_and_timing(&out_dir);
    }
    if suite == "all" || suite == "1" {
        run_suite1_tartinville_factorial(&out_dir);
    }
    if suite == "all" || suite == "3" {
        run_suite3_burger_and_generality(&out_dir);
    }
    if suite == "all" || suite == "2" {
        run_suite2_grid_convergence(&out_dir);
    }

    println!(
        "\nTrack 4 benchmark ({suite}) completed in {:.2} s -> {}",
        t_start.elapsed().as_secs_f64(),
        out_dir.display()
    );
}
