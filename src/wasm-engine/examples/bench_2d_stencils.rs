//! Comprehensive Release Benchmark: 1D Dimension-by-Dimension vs. Full 2D Finite-Volume Stencils
//! (`U1`, `MUSCL`, `U3`, `U5` vs. `U1-2D/CTU`, `MUSCL-2D`, `U3-2D`, `U5-2D`).
//!
//! Run with:
//!   cargo run --manifest-path src/wasm-engine/Cargo.toml --release --example bench_2d_stencils

use shel_wasm_engine::advection_2d::{
    add_momentum_advection_recipe, eval_tracer_rhs_recipe, step_tracer_recipe, AdvectionRecipe,
};
use shel_wasm_engine::config::{
    AdvectionConfig, BottomFrictionConfig, BoundaryConditionsConfig, BoundarySidesConfig,
    CoriolisConfig, ExternalEtaConfig, GridConfig, PhysicsConfig, SideBoundaryConfig, SpongeConfig,
    ViscosityConfig, WindConfig,
};
use shel_wasm_engine::continuity::compute_continuity_rhs;
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::momentum::compute_momentum_rhs;
use std::f64::consts::{PI, TAU};
use std::time::Instant;

fn make_grid(nx: usize, ny: usize, lx: f64, ly: f64, f0: f64) -> Grid {
    let gcfg = GridConfig {
        nx,
        ny,
        dx: lx / (nx as f64),
        dy: ly / (ny as f64),
        x_origin: 0.0,
        y_origin: 0.0,
    };
    let cor = CoriolisConfig {
        enabled: f0 != 0.0,
        mode: "f_plane".to_string(),
        f0,
        beta: 0.0,
        latitude_deg: None,
    };
    Grid::new(&gcfg, &cor)
}

fn l2_rel(a: &[f64], b: &[f64]) -> f64 {
    let mut num = 0.0;
    let mut den = 0.0;
    for (&x, &y) in a.iter().zip(b.iter()) {
        let d = x - y;
        num += d * d;
        den += y * y;
    }
    if den > 0.0 {
        (num / den).sqrt()
    } else {
        num.sqrt()
    }
}

fn linf_err(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b.iter())
        .map(|(&x, &y)| (x - y).abs())
        .fold(0.0f64, f64::max)
}

// ============================================================================
// BENCHMARK 1: Spatial Convergence & Throughput on Sheared 2D Vortex (f = 0)
// ============================================================================
fn bench_1_spatial_convergence() {
    println!("\n================================================================================");
    println!("BENCHMARK 1: 2D Sheared Divergence-Free Vortex Operator Convergence (f = 0)");
    println!("  psi = (1/2pi) sin(2pi x) sin(2pi y),  q = cos(2pi x) cos(2pi y)");
    println!("================================================================================");
    println!(
        "{:<14} | {:>10} {:>10} {:>10} | {:>6} {:>6} | {:>9} {:>9}",
        "Recipe", "L2(N=32)", "L2(N=64)", "L2(N=128)", "p32-64", "p64-128", "ns/cell", "cost_x"
    );
    println!("{}", "-".repeat(88));

    let recipes = [
        AdvectionRecipe::U1_1d,
        AdvectionRecipe::U1_2dCtu,
        AdvectionRecipe::Muscl1d,
        AdvectionRecipe::Muscl2d,
        AdvectionRecipe::U3_1d { limited: false },
        AdvectionRecipe::U3_2d { limited: false },
        AdvectionRecipe::U3_1d { limited: true },
        AdvectionRecipe::U3_2d { limited: true },
        AdvectionRecipe::U5_1d { limited: false },
        AdvectionRecipe::U5_2d { limited: false },
        AdvectionRecipe::U5_1d { limited: true },
        AdvectionRecipe::U5_2d { limited: true },
    ];

    let mut base_ns_per_cell = 0.0f64;

    for &recipe in &recipes {
        let mut errs = [0.0; 3];
        let mut ns_cell_128 = 0.0;

        for (idx_n, &n) in [32usize, 64, 128].iter().enumerate() {
            let grid = make_grid(n, n, 1.0, 1.0, 0.0);
            let nt = grid.nt();
            let dx = grid.dx;
            let dy = grid.dy;
            let sx = (TAU * 0.5 * dx).sin() / (TAU * 0.5 * dx);
            let sy = (TAU * 0.5 * dy).sin() / (TAU * 0.5 * dy);

            let mut q = vec![0.0; nt];
            let h = vec![1.0; nt];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..n {
                    let x = grid.x_t[i];
                    q[grid.idx_t(j, i)] = (TAU * x).cos() * (TAU * y).cos() * sx * sy;
                }
            }
            let mut u = vec![0.0; grid.nu()];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..=n {
                    let x = (i as f64) * dx;
                    u[grid.idx_u(j, i)] = -(TAU * x).sin() * (TAU * y).cos() * sy;
                }
            }
            let mut v = vec![0.0; grid.nv()];
            for j in 0..=n {
                let y = (j as f64) * dy;
                for i in 0..n {
                    let x = grid.x_t[i];
                    v[grid.idx_v(j, i)] = (TAU * x).cos() * (TAU * y).sin() * sx;
                }
            }

            let mut rhs = vec![0.0; nt];
            let mut fu = vec![0.0; grid.nu()];
            let mut fv = vec![0.0; grid.nv()];
            let dt_ctu = 0.2 * dx;

            // Warmup + timing at N = 128
            let iters = if n == 128 { 40 } else { 1 };
            let t0 = Instant::now();
            for _ in 0..iters {
                eval_tracer_rhs_recipe(
                    &q,
                    &mut rhs,
                    &mut fu,
                    &mut fv,
                    &h,
                    &u,
                    &v,
                    &grid.mask_t,
                    &grid.mask_u,
                    &grid.mask_v,
                    0.0,
                    dt_ctu,
                    recipe,
                    [false; 4],
                    true,
                    true,
                    false,
                    &grid,
                );
            }
            let elapsed_ns = t0.elapsed().as_nanos() as f64;
            if n == 128 {
                ns_cell_128 = elapsed_ns / ((iters * nt) as f64);
            }

            let sx2 = (2.0 * TAU * 0.5 * dx).sin() / (2.0 * TAU * 0.5 * dx);
            let sy2 = (2.0 * TAU * 0.5 * dy).sin() / (2.0 * TAU * 0.5 * dy);
            let mut exact = vec![0.0; nt];
            for j in 0..n {
                let y = grid.y_t[j * n];
                for i in 0..n {
                    let x = grid.x_t[i];
                    exact[grid.idx_t(j, i)] =
                        PI * ((2.0 * TAU * x).cos() * sx2 - (2.0 * TAU * y).cos() * sy2);
                }
            }
            errs[idx_n] = l2_rel(&rhs, &exact);
        }

        if recipe == AdvectionRecipe::U1_1d {
            base_ns_per_cell = ns_cell_128;
        }
        let p1 = (errs[0] / errs[1]).log2();
        let p2 = (errs[1] / errs[2]).log2();
        println!(
            "{:<14} | {:>10.3e} {:>10.3e} {:>10.3e} | {:>6.2} {:>6.2} | {:>9.1} {:>8.2}x",
            recipe.name(),
            errs[0],
            errs[1],
            errs[2],
            p1,
            p2,
            ns_cell_128,
            ns_cell_128 / base_ns_per_cell.max(1e-9)
        );
    }
}

// ============================================================================
// BENCHMARK 2: Oblique 45-deg Translation + LeVeque Reversible Swirl (f = 0)
// ============================================================================
fn bench_2_oblique_and_swirl() {
    println!("\n================================================================================");
    println!("BENCHMARK 2A: 45-deg Oblique Translation of Gaussian Blob (N=64, 1 full wrap)");
    println!("================================================================================");
    println!(
        "{:<14} | {:>10} {:>10} {:>8} {:>9} {:>10}",
        "Recipe", "L2_rel", "Linf", "PeakRet", "Aniso45/0", "Time(ms)"
    );
    println!("{}", "-".repeat(74));

    let recipes = [
        AdvectionRecipe::U1_1d,
        AdvectionRecipe::U1_2dCtu,
        AdvectionRecipe::Muscl1d,
        AdvectionRecipe::Muscl2d,
        AdvectionRecipe::U3_1d { limited: true },
        AdvectionRecipe::U3_2d { limited: true },
        AdvectionRecipe::U5_1d { limited: true },
        AdvectionRecipe::U5_2d { limited: true },
        AdvectionRecipe::U5_1d { limited: false },
        AdvectionRecipe::U5_2d { limited: false },
    ];

    let n = 64usize;
    let grid = make_grid(n, n, 1.0, 1.0, 0.0);
    let nt = grid.nt();
    let h = vec![1.0; nt];

    let mut q0 = vec![0.0; nt];
    let sigma = 0.08;
    for j in 0..n {
        let y = grid.y_t[j * n] - 0.5;
        for i in 0..n {
            let x = grid.x_t[i] - 0.5;
            q0[grid.idx_t(j, i)] = (-(x * x + y * y) / (2.0 * sigma * sigma)).exp();
        }
    }
    let peak0 = q0.iter().cloned().fold(0.0f64, f64::max);

    let run_translation = |recipe: AdvectionRecipe, ux: f64, vy: f64, t_end: f64| -> (f64, f64, f64, f64) {
        let mut q = q0.clone();
        let mut stage = vec![0.0; nt];
        let mut rhs = vec![0.0; nt];
        let mut fu = vec![0.0; grid.nu()];
        let mut fv = vec![0.0; grid.nv()];
        let u = vec![ux; grid.nu()];
        let v = vec![vy; grid.nv()];
        let nsteps = 256usize;
        let dt = t_end / (nsteps as f64);
        let t0 = Instant::now();
        for _ in 0..nsteps {
            step_tracer_recipe(
                &mut q,
                &mut stage,
                &mut rhs,
                &mut fu,
                &mut fv,
                &h,
                &u,
                &v,
                &grid.mask_t,
                &grid.mask_u,
                &grid.mask_v,
                0.0,
                recipe,
                [false; 4],
                true,
                true,
                false,
                dt,
                &grid,
            );
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let peak = q.iter().cloned().fold(0.0f64, f64::max);
        (l2_rel(&q, &q0), linf_err(&q, &q0), peak / peak0, ms)
    };

    for &recipe in &recipes {
        let (e45, linf45, peak45, ms45) = run_translation(recipe, 1.0, 1.0, 1.0);
        let (e0, _, _, _) = run_translation(recipe, 1.0, 0.0, 1.0);
        let aniso = e45 / e0.max(1e-15);
        println!(
            "{:<14} | {:>10.3e} {:>10.3e} {:>7.2}% {:>8.2}x {:>9.2}",
            recipe.name(),
            e45,
            linf45,
            100.0 * peak45,
            aniso,
            ms45
        );
    }

    // 2B: LeVeque (1996) Reversible Swirling Deformation (Strong 2D Shear, f = 0)
    println!("\n================================================================================");
    println!("BENCHMARK 2B: LeVeque (1996) Reversible Swirling Vortex (Strong Shear, N=64, T=1.5)");
    println!("  u = -sin^2(pi x) sin(2pi y) cos(pi t/T), v = sin(2pi x) sin^2(pi y) cos(pi t/T)");
    println!("================================================================================");
    println!(
        "{:<14} | {:>10} {:>10} {:>8} {:>10} {:>12}",
        "Recipe", "L2_rel", "Linf", "PeakRet", "Time(ms)", "Err*Time"
    );
    println!("{}", "-".repeat(76));

    let mut q_swirl0 = vec![0.0; nt];
    for j in 0..n {
        let y = grid.y_t[j * n] - 0.75;
        for i in 0..n {
            let x = grid.x_t[i] - 0.50;
            let r2 = x * x + y * y;
            q_swirl0[grid.idx_t(j, i)] = (-r2 / (2.0 * 0.09 * 0.09)).exp();
        }
    }
    let peak_s0 = q_swirl0.iter().cloned().fold(0.0f64, f64::max);

    // Precompute spatial velocity basis (exact face averages along transverse direction!)
    let dx = grid.dx;
    let dy = grid.dy;
    let mut u_base = vec![0.0; grid.nu()];
    for j in 0..n {
        let y = grid.y_t[j * n];
        let sy = (TAU * 0.5 * dy).sin() / (TAU * 0.5 * dy);
        for i in 0..=n {
            let x = (i as f64) * dx;
            let sx = (PI * x).sin();
            u_base[grid.idx_u(j, i)] = -(sx * sx) * (TAU * y).sin() * sy;
        }
    }
    let mut v_base = vec![0.0; grid.nv()];
    for j in 0..=n {
        let y = (j as f64) * dy;
        let sy = (PI * y).sin();
        for i in 0..n {
            let x = grid.x_t[i];
            let sx = (TAU * 0.5 * dx).sin() / (TAU * 0.5 * dx);
            v_base[grid.idx_v(j, i)] = (TAU * x).sin() * sx * (sy * sy);
        }
    }

    let t_period = 1.5;
    let nsteps = 300usize;
    let dt = t_period / (nsteps as f64);

    for &recipe in &recipes {
        let mut q = q_swirl0.clone();
        let mut stage = vec![0.0; nt];
        let mut rhs = vec![0.0; nt];
        let mut fu = vec![0.0; grid.nu()];
        let mut fv = vec![0.0; grid.nv()];
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];

        let t0 = Instant::now();
        for step in 0..nsteps {
            let t_mid = (step as f64 + 0.5) * dt;
            let fac = (PI * t_mid / t_period).cos();
            for k in 0..u.len() {
                u[k] = fac * u_base[k];
            }
            for k in 0..v.len() {
                v[k] = fac * v_base[k];
            }
            step_tracer_recipe(
                &mut q,
                &mut stage,
                &mut rhs,
                &mut fu,
                &mut fv,
                &h,
                &u,
                &v,
                &grid.mask_t,
                &grid.mask_u,
                &grid.mask_v,
                0.0,
                recipe,
                [false; 4],
                true,
                true,
                false,
                dt,
                &grid,
            );
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let e2 = l2_rel(&q, &q_swirl0);
        let einf = linf_err(&q, &q_swirl0);
        let peak = q.iter().cloned().fold(0.0f64, f64::max) / peak_s0;
        println!(
            "{:<14} | {:>10.3e} {:>10.3e} {:>7.2}% {:>9.2} {:>12.3e}",
            recipe.name(),
            e2,
            einf,
            100.0 * peak,
            ms,
            e2 * ms
        );
    }
}

// ============================================================================
// BENCHMARK 3: Geostrophically Balanced Barotropic Eddy (f = 1e-4 s^-1)
//   3A: Passive Tracer Advected by Exact Geostrophic Eddy (Differential Rotation)
//   3B: Full Nonlinear 2D Barotropic SWE (Low Ro = 0.05 vs High Ro = 0.65)
// ============================================================================
fn bench_3_geostrophic_eddy() {
    println!("\n================================================================================");
    println!("BENCHMARK 3A: Tracer in Geostrophically Balanced Barotropic Eddy (f = 1e-4 s^-1)");
    println!("  L = 200 km, N = 64, R = 25 km, eta0 = 0.25 m, exact geostrophic (u_g, v_g)");
    println!("  Off-center tracer patch sheared by geostrophic eddy; compared vs N=128 U5-2D ref");
    println!("================================================================================");

    let lx = 200_000.0;
    let ly = 200_000.0;
    let f0 = 1.0e-4;
    let g = 9.81;
    let h0 = 100.0;
    let r_eddy = 25_000.0;
    let eta0 = 0.25; // u_max ~ g*eta0/(f0*R*sqrt(e)) ~ 0.60 m/s, Ro ~ 0.24

    let build_geostrophic_state = |n: usize| -> (Grid, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let grid = make_grid(n, n, lx, ly, f0);
        let nt = grid.nt();
        let xc = 0.5 * lx;
        let yc = 0.5 * ly;
        let mut h = vec![h0; nt];
        let mut q = vec![0.0; nt];
        for j in 0..n {
            let y = grid.y_t[j * n];
            for i in 0..n {
                let x = grid.x_t[i];
                let dx_c = x - xc;
                let dy_c = y - yc;
                let r2 = dx_c * dx_c + dy_c * dy_c;
                let eta = eta0 * (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                h[grid.idx_t(j, i)] = h0 + eta;
                // Off-center tracer blob at (xc + 0.8*R, yc)
                let tx = x - (xc + 0.8 * r_eddy);
                let ty = y - yc;
                let rt2 = tx * tx + ty * ty;
                q[grid.idx_t(j, i)] = (-rt2 / (2.0 * (0.45 * r_eddy).powi(2))).exp();
            }
        }
        // Exact geostrophic velocity: u_g = -(g/f0)*deta/dy, v_g = +(g/f0)*deta/dx
        let mut u = vec![0.0; grid.nu()];
        for j in 0..n {
            let y = grid.y_t[j * n] - yc;
            for i in 0..=n {
                let x = (i as f64) * grid.dx - xc;
                let r2 = x * x + y * y;
                let e = (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                u[grid.idx_u(j, i)] = (g / f0) * eta0 * (y / (r_eddy * r_eddy)) * e;
            }
        }
        let mut v = vec![0.0; grid.nv()];
        for j in 0..=n {
            let y = (j as f64) * grid.dy - yc;
            for i in 0..n {
                let x = grid.x_t[i] - xc;
                let r2 = x * x + y * y;
                let e = (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                v[grid.idx_v(j, i)] = -(g / f0) * eta0 * (x / (r_eddy * r_eddy)) * e;
            }
        }
        (grid, h, u, v, q)
    };

    // High-res reference at N=128 with U5-2D, then coarsen 2x2 to N=64
    let t_total = 1.5e5; // ~41.7 hours (~1 eddy turnover)
    let (grid_ref, h_ref, u_ref, v_ref, mut q_ref) = build_geostrophic_state(128);
    {
        let mut stage = vec![0.0; grid_ref.nt()];
        let mut rhs = vec![0.0; grid_ref.nt()];
        let mut fu = vec![0.0; grid_ref.nu()];
        let mut fv = vec![0.0; grid_ref.nv()];
        let nsteps_ref = 300usize;
        let dt_ref = t_total / (nsteps_ref as f64);
        for _ in 0..nsteps_ref {
            step_tracer_recipe(
                &mut q_ref,
                &mut stage,
                &mut rhs,
                &mut fu,
                &mut fv,
                &h_ref,
                &u_ref,
                &v_ref,
                &grid_ref.mask_t,
                &grid_ref.mask_u,
                &grid_ref.mask_v,
                0.0,
                AdvectionRecipe::U5_2d { limited: false },
                [false; 4],
                true,
                true,
                false,
                dt_ref,
                &grid_ref,
            );
        }
    }
    let mut q_ref_64 = vec![0.0; 64 * 64];
    for j in 0..64 {
        for i in 0..64 {
            q_ref_64[j * 64 + i] = 0.25
                * (q_ref[(2 * j) * 128 + (2 * i)]
                    + q_ref[(2 * j) * 128 + (2 * i + 1)]
                    + q_ref[(2 * j + 1) * 128 + (2 * i)]
                    + q_ref[(2 * j + 1) * 128 + (2 * i + 1)]);
        }
    }

    println!(
        "{:<14} | {:>10} {:>10} {:>8} {:>9}",
        "Recipe", "L2_vs_Ref", "Linf", "Peak", "Time(ms)"
    );
    println!("{}", "-".repeat(62));

    let (grid64, h64, u64, v64, q0_64) = build_geostrophic_state(64);
    for recipe in [
        AdvectionRecipe::U1_1d,
        AdvectionRecipe::U1_2dCtu,
        AdvectionRecipe::Muscl1d,
        AdvectionRecipe::Muscl2d,
        AdvectionRecipe::U3_1d { limited: true },
        AdvectionRecipe::U3_2d { limited: true },
        AdvectionRecipe::U5_1d { limited: true },
        AdvectionRecipe::U5_2d { limited: true },
        AdvectionRecipe::U5_1d { limited: false },
        AdvectionRecipe::U5_2d { limited: false },
    ] {
        let mut q = q0_64.clone();
        let mut stage = vec![0.0; grid64.nt()];
        let mut rhs = vec![0.0; grid64.nt()];
        let mut fu = vec![0.0; grid64.nu()];
        let mut fv = vec![0.0; grid64.nv()];
        let nsteps = 150usize;
        let dt = t_total / (nsteps as f64);
        let t0 = Instant::now();
        for _ in 0..nsteps {
            step_tracer_recipe(
                &mut q,
                &mut stage,
                &mut rhs,
                &mut fu,
                &mut fv,
                &h64,
                &u64,
                &v64,
                &grid64.mask_t,
                &grid64.mask_u,
                &grid64.mask_v,
                0.0,
                recipe,
                [false; 4],
                true,
                true,
                false,
                dt,
                &grid64,
            );
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let peak = q.iter().cloned().fold(0.0f64, f64::max);
        println!(
            "{:<14} | {:>10.3e} {:>10.3e} {:>8.4} {:>8.2}",
            recipe.name(),
            l2_rel(&q, &q_ref_64),
            linf_err(&q, &q_ref_64),
            peak,
            ms
        );
    }

    // ------------------------------------------------------------------------
    // BENCHMARK 3B: Full Nonlinear 2D Barotropic SWE (RK2-Heun)
    //   Compare Low-Ro Geostrophic Eddy (Ro ~ 0.05) vs High-Ro Submesoscale Eddy (Ro ~ 0.65)
    // ------------------------------------------------------------------------
    for &(label, f_val, eta_amp, nsteps, dt) in &[
        (
            "3B-i: Full 2D SWE — Strongly Geostrophic Eddy (f=1e-4, Ro ~ 0.06)",
            1.0e-4,
            0.06,
            400usize,
            25.0,
        ),
        (
            "3B-ii: Full 2D SWE — Ageostrophic / Submesoscale Eddy (f=1e-5, Ro ~ 0.70)",
            1.0e-5,
            0.07,
            400usize,
            25.0,
        ),
    ] {
        println!("\n================================================================================");
        println!("BENCHMARK {}", label);
        println!("  N = 48x48 closed basin (L = 200 km, H0 = 100 m), 400 RK2-Heun steps");
        println!("================================================================================");
        println!(
            "{:<16} | {:>10} {:>10} {:>10} {:>9}",
            "Mom. Scheme", "KE_ret(%)", "PeakEta_r", "L2(eta-0)", "Time(ms)"
        );
        println!("{}", "-".repeat(66));

        let n = 48usize;
        let grid = make_grid(n, n, lx, ly, f_val);
        let nt = grid.nt();
        let nu = grid.nu();
        let nv = grid.nv();
        let xc = 0.5 * lx;
        let yc = 0.5 * ly;

        let mut eta_init = vec![0.0; nt];
        let mut h_init = vec![h0; nt];
        for j in 0..n {
            let y = grid.y_t[j * n];
            for i in 0..n {
                let x = grid.x_t[i];
                let r2 = (x - xc).powi(2) + (y - yc).powi(2);
                let eta = eta_amp * (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                eta_init[grid.idx_t(j, i)] = eta;
                h_init[grid.idx_t(j, i)] = h0 + eta;
            }
        }
        // Gradient-wind balanced velocity for circular eddy:
        // v_theta^2 / r + f * v_theta = g * d(eta)/dr = -g * eta0 * (r / R^2) * exp(-r^2/2R^2)
        // For anticyclonic (eta0 > 0), use geostrophic velocity (or gradient wind)
        let mut u_init = vec![0.0; nu];
        for j in 0..n {
            let y = grid.y_t[j * n] - yc;
            for i in 1..n {
                let x = (i as f64) * grid.dx - xc;
                let r2 = x * x + y * y;
                let e = (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                let u_geo = (g / f_val) * eta_amp * (y / (r_eddy * r_eddy)) * e;
                u_init[grid.idx_u(j, i)] = u_geo;
            }
        }
        let mut v_init = vec![0.0; nv];
        for j in 1..n {
            let y = (j as f64) * grid.dy - yc;
            for i in 0..n {
                let x = grid.x_t[i] - xc;
                let r2 = x * x + y * y;
                let e = (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                let v_geo = -(g / f_val) * eta_amp * (x / (r_eddy * r_eddy)) * e;
                v_init[grid.idx_v(j, i)] = v_geo;
            }
        }

        let calc_ke = |h: &[f64], u: &[f64], v: &[f64]| -> f64 {
            let mut ke = 0.0;
            for j in 0..n {
                for i in 0..n {
                    let it = grid.idx_t(j, i);
                    let uc = 0.5 * (u[grid.idx_u(j, i)] + u[grid.idx_u(j, i + 1)]);
                    let vc = 0.5 * (v[grid.idx_v(j, i)] + v[grid.idx_v(j + 1, i)]);
                    ke += 0.5 * h[it] * (uc * uc + vc * vc) * grid.dx * grid.dy;
                }
            }
            ke
        };
        let ke0 = calc_ke(&h_init, &u_init, &v_init);

        for scheme in [
            "centered",
            "upwind_first",
            "u1_2d",
            "muscl",
            "muscl_2d",
            "u3",
            "u3_2d",
            "u5",
            "u5_2d",
        ] {
            let physics = PhysicsConfig {
                gravity: g,
                rho0: 1025.0,
                coriolis: CoriolisConfig {
                    enabled: true,
                    mode: "f_plane".to_string(),
                    f0: f_val,
                    beta: 0.0,
                    latitude_deg: None,
                },
                advection: AdvectionConfig {
                    enabled: true,
                    scheme: scheme.to_string(),
                },
                viscosity: ViscosityConfig {
                    enabled: false,
                    scheme: "laplacian".to_string(),
                    nu: 0.0,
                    noslip_wall_stress: false,
                },
                bottom_friction: BottomFrictionConfig {
                    scheme: "none".to_string(),
                    linear_drag_r: 0.0,
                    roughness_lb: 0.01,
                    karman: 0.4,
                },
                wind: WindConfig {
                    enabled: false,
                    scheme: "constant_cd".to_string(),
                    u_wind: 0.0,
                    v_wind: 0.0,
                    rho_air: 1.225,
                },
                boussinesq_dispersion: false,
            };
            let closed_side = SideBoundaryConfig {
                kind: "closed_freeslip".to_string(),
                tangential_radiation: false,
                sponge: SpongeConfig::default(),
                external_eta: ExternalEtaConfig::default(),
            };
            let bc = BoundaryConditionsConfig {
                open_boundary_numerics: "matlab".to_string(),
                noslip_walls: false,
                sides: BoundarySidesConfig {
                    north: closed_side.clone(),
                    south: closed_side.clone(),
                    east: closed_side.clone(),
                    west: closed_side,
                },
            };

            let mut eta = eta_init.clone();
            let mut h = h_init.clone();
            let mut u = u_init.clone();
            let mut v = v_init.clone();
            let mut eta_p = vec![0.0; nt];
            let mut h_p = vec![0.0; nt];
            let mut u_p = vec![0.0; nu];
            let mut v_p = vec![0.0; nv];
            let mut rhs_eta = vec![0.0; nt];
            let mut rhs_u = vec![0.0; nu];
            let mut rhs_v = vec![0.0; nv];
            let mut rhs_eta2 = vec![0.0; nt];
            let mut rhs_u2 = vec![0.0; nu];
            let mut rhs_v2 = vec![0.0; nv];
            let mut lap_u = vec![0.0; nu];
            let mut lap_v = vec![0.0; nv];

            let t0 = Instant::now();
            for _ in 0..nsteps {
                // Stage 1
                compute_continuity_rhs(&mut rhs_eta, &h, &u, &v, &grid, &bc);
                compute_momentum_rhs(
                    &mut rhs_u,
                    &mut rhs_v,
                    &mut lap_u,
                    &mut lap_v,
                    &eta,
                    &h,
                    &u,
                    &v,
                    &h,
                    &u,
                    &v,
                    &grid.mask_u,
                    &grid.mask_v,
                    &grid,
                    &physics,
                );
                for k in 0..nt {
                    eta_p[k] = eta[k] + dt * rhs_eta[k];
                    h_p[k] = h0 + eta_p[k];
                }
                for j in 0..n {
                    for i in 1..n {
                        let iu = grid.idx_u(j, i);
                        let hu0 = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j, i - 1)]);
                        let hu1 = 0.5 * (h_p[grid.idx_t(j, i)] + h_p[grid.idx_t(j, i - 1)]);
                        u_p[iu] = (hu0 * u[iu] + dt * rhs_u[iu]) / hu1.max(1e-6);
                    }
                }
                for j in 1..n {
                    for i in 0..n {
                        let iv = grid.idx_v(j, i);
                        let hv0 = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j - 1, i)]);
                        let hv1 = 0.5 * (h_p[grid.idx_t(j, i)] + h_p[grid.idx_t(j - 1, i)]);
                        v_p[iv] = (hv0 * v[iv] + dt * rhs_v[iv]) / hv1.max(1e-6);
                    }
                }

                // Stage 2 (Heun)
                compute_continuity_rhs(&mut rhs_eta2, &h_p, &u_p, &v_p, &grid, &bc);
                compute_momentum_rhs(
                    &mut rhs_u2,
                    &mut rhs_v2,
                    &mut lap_u,
                    &mut lap_v,
                    &eta_p,
                    &h_p,
                    &u_p,
                    &v_p,
                    &h_p,
                    &u_p,
                    &v_p,
                    &grid.mask_u,
                    &grid.mask_v,
                    &grid,
                    &physics,
                );
                for k in 0..nt {
                    eta[k] += 0.5 * dt * (rhs_eta[k] + rhs_eta2[k]);
                    h[k] = h0 + eta[k];
                }
                for j in 0..n {
                    for i in 1..n {
                        let iu = grid.idx_u(j, i);
                        let hu0 = 0.5 * (h_init[grid.idx_t(j, i)] + h_init[grid.idx_t(j, i - 1)]);
                        let _ = hu0;
                        let h_old_u = 0.5 * ((h[grid.idx_t(j, i)] - 0.5 * dt * (rhs_eta[grid.idx_t(j, i)] + rhs_eta2[grid.idx_t(j, i)]))
                            + (h[grid.idx_t(j, i - 1)] - 0.5 * dt * (rhs_eta[grid.idx_t(j, i - 1)] + rhs_eta2[grid.idx_t(j, i - 1)])));
                        let hu_new = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j, i - 1)]);
                        u[iu] = (h_old_u * u[iu] + 0.5 * dt * (rhs_u[iu] + rhs_u2[iu])) / hu_new.max(1e-6);
                    }
                }
                for j in 1..n {
                    for i in 0..n {
                        let iv = grid.idx_v(j, i);
                        let h_old_v = 0.5 * ((h[grid.idx_t(j, i)] - 0.5 * dt * (rhs_eta[grid.idx_t(j, i)] + rhs_eta2[grid.idx_t(j, i)]))
                            + (h[grid.idx_t(j - 1, i)] - 0.5 * dt * (rhs_eta[grid.idx_t(j - 1, i)] + rhs_eta2[grid.idx_t(j - 1, i)])));
                        let hv_new = 0.5 * (h[grid.idx_t(j, i)] + h[grid.idx_t(j - 1, i)]);
                        v[iv] = (h_old_v * v[iv] + 0.5 * dt * (rhs_v[iv] + rhs_v2[iv])) / hv_new.max(1e-6);
                    }
                }
            }
            let ms = t0.elapsed().as_secs_f64() * 1e3;
            let ke = calc_ke(&h, &u, &v);
            let peak_eta = eta.iter().cloned().fold(f64::NEG_INFINITY, f64::max);
            println!(
                "{:<16} | {:>9.3}% {:>10.4} {:>10.3e} {:>8.2}",
                scheme,
                100.0 * ke / ke0,
                peak_eta / eta_amp,
                l2_rel(&eta, &eta_init),
                ms
            );
        }
    }

    // ------------------------------------------------------------------------
    // BENCHMARK 4: Pure Nonlinear Momentum Advection Operator Throughput & Accuracy
    // ------------------------------------------------------------------------
    println!("\n================================================================================");
    println!("BENCHMARK 4: Nonlinear Momentum Advection -div(H u u) Cost & Accuracy (N=64)");
    println!("================================================================================");
    let n = 64usize;
    let grid = make_grid(n, n, 1.0, 1.0, 0.0);
    let h = vec![10.0; grid.nt()];
    let mut u = vec![0.0; grid.nu()];
    let mut v = vec![0.0; grid.nv()];
    for j in 0..n {
        let y = grid.y_t[j * n];
        for i in 0..=n {
            let x = (i as f64) * grid.dx;
            u[grid.idx_u(j, i)] = -(TAU * x).sin() * (TAU * y).cos();
        }
    }
    for j in 0..=n {
        let y = (j as f64) * grid.dy;
        for i in 0..n {
            let x = grid.x_t[i];
            v[grid.idx_v(j, i)] = (TAU * x).cos() * (TAU * y).sin();
        }
    }
    // Exact interior -div(H u u) at U-points (i = 4..n-4, j = 4..n-4):
    // u = -sin(2pi x)cos(2pi y), v = cos(2pi x)sin(2pi y) -> div(u) = 0
    // -H*(u u_x + v u_y) = -H * [ (-sin(2pi x)cos(2pi y))*(-2pi cos(2pi x)cos(2pi y))
    //                             + (cos(2pi x)sin(2pi y))*(2pi sin(2pi x)sin(2pi y)) ]
    //                    = -H * 2pi * sin(2pi x)cos(2pi x) * (cos^2(2pi y) + sin^2(2pi y))
    //                    = -H * pi * sin(4pi x)
    let mut exact_u = vec![0.0; grid.nu()];
    for j in 4..(n - 4) {
        for i in 4..(n - 4) {
            let x = (i as f64) * grid.dx;
            exact_u[grid.idx_u(j, i)] = -10.0 * PI * (2.0 * TAU * x).sin();
        }
    }
    println!("{:<14} | {:>12} {:>10}", "Mom. Recipe", "L2_rel(int)", "us/call");
    println!("{}", "-".repeat(42));
    for recipe in [
        AdvectionRecipe::U1_1d,
        AdvectionRecipe::U1_2dCtu,
        AdvectionRecipe::Muscl1d,
        AdvectionRecipe::Muscl2d,
        AdvectionRecipe::U3_1d { limited: false },
        AdvectionRecipe::U3_2d { limited: false },
        AdvectionRecipe::U5_1d { limited: false },
        AdvectionRecipe::U5_2d { limited: false },
    ] {
        let mut rhs_u = vec![0.0; grid.nu()];
        let mut rhs_v = vec![0.0; grid.nv()];
        let iters = 30usize;
        let t0 = Instant::now();
        for _ in 0..iters {
            rhs_u.fill(0.0);
            rhs_v.fill(0.0);
            add_momentum_advection_recipe(
                &mut rhs_u,
                &mut rhs_v,
                &h,
                &u,
                &v,
                &grid.mask_u,
                &grid.mask_v,
                &grid,
                recipe,
            );
        }
        let us = (t0.elapsed().as_secs_f64() * 1e6) / (iters as f64);
        let mut num = 0.0;
        let mut den = 0.0;
        for j in 4..(n - 4) {
            for i in 4..(n - 4) {
                let iu = grid.idx_u(j, i);
                let d = rhs_u[iu] - exact_u[iu];
                num += d * d;
                den += exact_u[iu] * exact_u[iu];
            }
        }
        println!(
            "{:<14} | {:>12.3e} {:>10.1}",
            recipe.name(),
            (num / den).sqrt(),
            us
        );
    }
}

fn main() {
    println!("SHEL 2D Barotropic Solver — 1D vs. Full 2D Finite-Volume Advection Benchmark");
    bench_1_spatial_convergence();
    bench_2_oblique_and_swirl();
    bench_3_geostrophic_eddy();
}
