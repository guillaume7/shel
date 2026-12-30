//! Export 2D maps & quantitative benchmarks comparing:
//! 1. Tracer evolution & error maps: 1D vs 2D stencils (geostrophic eddy + sheared vortex)
//! 2. Full High-Order 2D Barotropic SWE (O(2) vs O(4) vs O(6)+U5-2D+RK4) under Geostrophic Balance
//! 3. Complex Dry-Land Archipelago (jagged islands, peninsula, shoals) with mask-adaptive HO-2D SWE + tracer
//!
//! Run with:
//!   cargo run --manifest-path src/wasm-engine/Cargo.toml --release --example export_2d_maps

use serde::Serialize;
use shel_wasm_engine::advection_2d::{eval_tracer_rhs_recipe, step_tracer_recipe, AdvectionRecipe};
use shel_wasm_engine::config::{
    AdvectionConfig, BottomFrictionConfig, CoriolisConfig, GridConfig, PhysicsConfig,
    ViscosityConfig, WindConfig,
};
use shel_wasm_engine::grid::Grid;
use shel_wasm_engine::high_order_2d::{
    add_coriolis_ho2d, add_pgf_ho2d, step_swe_ho2d_rk4,
};
use std::f64::consts::{PI, TAU};
use std::fs;
use std::time::Instant;

#[derive(Serialize)]
struct ExportBundle {
    // Case 1: Sheared vortex 2D error maps (N=64)
    vortex_n: usize,
    vortex_q: Vec<f64>,
    vortex_err_u3_1d: Vec<f64>,
    vortex_err_u3_2d: Vec<f64>,
    vortex_err_u5_1d: Vec<f64>,
    vortex_err_u5_2d: Vec<f64>,

    // Case 2: Geostrophic eddy tracer evolution 2D maps (N=64)
    eddy_n: usize,
    eddy_q0: Vec<f64>,
    eddy_q_ref: Vec<f64>,
    eddy_q_u1_1d: Vec<f64>,
    eddy_q_u1_2d: Vec<f64>,
    eddy_q_u3_1d: Vec<f64>,
    eddy_q_u3_2d: Vec<f64>,
    eddy_q_u5_1d: Vec<f64>,
    eddy_q_u5_2d: Vec<f64>,

    // Case 3: Full HO-2D Geostrophic SWE (O2 vs O4 vs O6+U5-2D+RK4)
    geo_swe_n: usize,
    geo_eta0: Vec<f64>,
    geo_eta_o2_err: Vec<f64>,
    geo_eta_o4_err: Vec<f64>,
    geo_eta_o6_err: Vec<f64>,
    geo_orders_n: Vec<usize>,
    geo_res_o2: Vec<f64>,
    geo_res_o4: Vec<f64>,
    geo_res_o6: Vec<f64>,

    // Case 4: Complex Dry-Land Archipelago (N=64)
    arch_n: usize,
    arch_mask: Vec<u8>,
    arch_stencil_order: Vec<u8>,
    arch_eta_ho6: Vec<f64>,
    arch_u_ho6: Vec<f64>,
    arch_v_ho6: Vec<f64>,
    arch_q_u1_1d: Vec<f64>,
    arch_q_u1_2d: Vec<f64>,
    arch_q_u5_1d: Vec<f64>,
    arch_q_u5_2d: Vec<f64>,
}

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

fn make_physics(f0: f64, adv_scheme: &str) -> PhysicsConfig {
    PhysicsConfig {
        gravity: 9.81,
        rho0: 1025.0,
        coriolis: CoriolisConfig {
            enabled: f0 != 0.0,
            mode: "f_plane".to_string(),
            f0,
            beta: 0.0,
            latitude_deg: None,
        },
        advection: AdvectionConfig {
            enabled: true,
            scheme: adv_scheme.to_string(),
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
    }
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

fn main() {
    println!("Running Full High-Order 2D SWE + Dry-Land Archipelago Benchmarks & Exporting Maps...");

    // =========================================================================
    // CASE 1: Sheared 2D Vortex Spatial Error Maps (N=64, f=0)
    // =========================================================================
    let vortex_n = 64usize;
    let vg = make_grid(vortex_n, vortex_n, 1.0, 1.0, 0.0);
    let sx = (TAU * 0.5 * vg.dx).sin() / (TAU * 0.5 * vg.dx);
    let sy = (TAU * 0.5 * vg.dy).sin() / (TAU * 0.5 * vg.dy);
    let sx2 = (2.0 * TAU * 0.5 * vg.dx).sin() / (2.0 * TAU * 0.5 * vg.dx);
    let sy2 = (2.0 * TAU * 0.5 * vg.dy).sin() / (2.0 * TAU * 0.5 * vg.dy);
    let mut vortex_q = vec![0.0; vg.nt()];
    let vh = vec![1.0; vg.nt()];
    let mut v_exact = vec![0.0; vg.nt()];
    for j in 0..vortex_n {
        let y = vg.y_t[j * vortex_n];
        for i in 0..vortex_n {
            let x = vg.x_t[i];
            vortex_q[vg.idx_t(j, i)] = (TAU * x).cos() * (TAU * y).cos() * sx * sy;
            v_exact[vg.idx_t(j, i)] =
                PI * ((2.0 * TAU * x).cos() * sx2 - (2.0 * TAU * y).cos() * sy2);
        }
    }
    let mut vu = vec![0.0; vg.nu()];
    for j in 0..vortex_n {
        let y = vg.y_t[j * vortex_n];
        for i in 0..=vortex_n {
            let x = (i as f64) * vg.dx;
            vu[vg.idx_u(j, i)] = -(TAU * x).sin() * (TAU * y).cos() * sy;
        }
    }
    let mut vv = vec![0.0; vg.nv()];
    for j in 0..=vortex_n {
        let y = (j as f64) * vg.dy;
        for i in 0..vortex_n {
            let x = vg.x_t[i];
            vv[vg.idx_v(j, i)] = (TAU * x).cos() * (TAU * y).sin() * sx;
        }
    }
    let eval_vortex_err = |recipe: AdvectionRecipe| -> Vec<f64> {
        let mut rhs = vec![0.0; vg.nt()];
        let mut fu = vec![0.0; vg.nu()];
        let mut fv = vec![0.0; vg.nv()];
        eval_tracer_rhs_recipe(
            &vortex_q, &mut rhs, &mut fu, &mut fv, &vh, &vu, &vv, &vg.mask_t, &vg.mask_u,
            &vg.mask_v, 0.0, 0.0, recipe, [false; 4], true, true, false, &vg,
        );
        rhs.iter().zip(v_exact.iter()).map(|(a, b)| (a - b).abs()).collect()
    };
    let vortex_err_u3_1d = eval_vortex_err(AdvectionRecipe::U3_1d { limited: false });
    let vortex_err_u3_2d = eval_vortex_err(AdvectionRecipe::U3_2d { limited: false });
    let vortex_err_u5_1d = eval_vortex_err(AdvectionRecipe::U5_1d { limited: false });
    let vortex_err_u5_2d = eval_vortex_err(AdvectionRecipe::U5_2d { limited: false });

    // =========================================================================
    // CASE 2: Geostrophic Eddy Tracer Evolution Maps (N=64, f=1e-4)
    // =========================================================================
    let eddy_n = 64usize;
    let lx = 200_000.0;
    let ly = 200_000.0;
    let f0 = 1.0e-4;
    let g = 9.81;
    let h0 = 100.0;
    let r_eddy = 25_000.0;
    let eta0 = 0.25;
    let t_total = 1.5e5;

    let build_eddy = |n: usize| -> (Grid, Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
        let grid = make_grid(n, n, lx, ly, f0);
        let xc = 0.5 * lx;
        let yc = 0.5 * ly;
        let mut h = vec![h0; grid.nt()];
        let mut q = vec![0.0; grid.nt()];
        for j in 0..n {
            let y = grid.y_t[j * n];
            for i in 0..n {
                let x = grid.x_t[i];
                let r2 = (x - xc).powi(2) + (y - yc).powi(2);
                h[grid.idx_t(j, i)] = h0 + eta0 * (-r2 / (2.0 * r_eddy * r_eddy)).exp();
                let tx = x - (xc + 0.8 * r_eddy);
                let ty = y - yc;
                q[grid.idx_t(j, i)] = (-(tx * tx + ty * ty) / (2.0 * (0.45 * r_eddy).powi(2))).exp();
            }
        }
        let mut u = vec![0.0; grid.nu()];
        for j in 0..n {
            let y = grid.y_t[j * n] - yc;
            for i in 0..=n {
                let x = (i as f64) * grid.dx - xc;
                let e = (-(x * x + y * y) / (2.0 * r_eddy * r_eddy)).exp();
                u[grid.idx_u(j, i)] = (g / f0) * eta0 * (y / (r_eddy * r_eddy)) * e;
            }
        }
        let mut v = vec![0.0; grid.nv()];
        for j in 0..=n {
            let y = (j as f64) * grid.dy - yc;
            for i in 0..n {
                let x = grid.x_t[i] - xc;
                let e = (-(x * x + y * y) / (2.0 * r_eddy * r_eddy)).exp();
                v[grid.idx_v(j, i)] = -(g / f0) * eta0 * (x / (r_eddy * r_eddy)) * e;
            }
        }
        (grid, h, u, v, q)
    };

    // High-res reference at N=128
    let (g_ref, h_ref, u_ref, v_ref, mut q_ref_hi) = build_eddy(128);
    {
        let mut st = vec![0.0; g_ref.nt()];
        let mut rh = vec![0.0; g_ref.nt()];
        let mut fu = vec![0.0; g_ref.nu()];
        let mut fv = vec![0.0; g_ref.nv()];
        let dt = t_total / 300.0;
        for _ in 0..300 {
            step_tracer_recipe(
                &mut q_ref_hi, &mut st, &mut rh, &mut fu, &mut fv, &h_ref, &u_ref, &v_ref,
                &g_ref.mask_t, &g_ref.mask_u, &g_ref.mask_v, 0.0,
                AdvectionRecipe::U5_2d { limited: false }, [false; 4], true, true, false, dt, &g_ref,
            );
        }
    }
    let mut eddy_q_ref = vec![0.0; eddy_n * eddy_n];
    for j in 0..eddy_n {
        for i in 0..eddy_n {
            eddy_q_ref[j * eddy_n + i] = 0.25
                * (q_ref_hi[(2 * j) * 128 + 2 * i]
                    + q_ref_hi[(2 * j) * 128 + 2 * i + 1]
                    + q_ref_hi[(2 * j + 1) * 128 + 2 * i]
                    + q_ref_hi[(2 * j + 1) * 128 + 2 * i + 1]);
        }
    }

    let (eg, eh, eu, ev, eddy_q0) = build_eddy(eddy_n);
    let run_eddy_tracer = |recipe: AdvectionRecipe| -> Vec<f64> {
        let mut q = eddy_q0.clone();
        let mut st = vec![0.0; eg.nt()];
        let mut rh = vec![0.0; eg.nt()];
        let mut fu = vec![0.0; eg.nu()];
        let mut fv = vec![0.0; eg.nv()];
        let dt = t_total / 150.0;
        for _ in 0..150 {
            step_tracer_recipe(
                &mut q, &mut st, &mut rh, &mut fu, &mut fv, &eh, &eu, &ev, &eg.mask_t, &eg.mask_u,
                &eg.mask_v, 0.0, recipe, [false; 4], true, true, false, dt, &eg,
            );
        }
        q
    };
    let eddy_q_u1_1d = run_eddy_tracer(AdvectionRecipe::U1_1d);
    let eddy_q_u1_2d = run_eddy_tracer(AdvectionRecipe::U1_2dCtu);
    let eddy_q_u3_1d = run_eddy_tracer(AdvectionRecipe::U3_1d { limited: true });
    let eddy_q_u3_2d = run_eddy_tracer(AdvectionRecipe::U3_2d { limited: true });
    let eddy_q_u5_1d = run_eddy_tracer(AdvectionRecipe::U5_1d { limited: true });
    let eddy_q_u5_2d = run_eddy_tracer(AdvectionRecipe::U5_2d { limited: true });

    // =========================================================================
    // CASE 3: Full High-Order 2D Barotropic SWE (All Terms Upgraded!)
    //   Compare O(2) vs O(4) vs O(6)+U5-2D+RK4 on Geostrophic Balance!
    // =========================================================================
    println!("\n=== CASE 3A: Geostrophic Balance Residual Convergence (PGF + Coriolis) ===");
    println!("{:<8} | {:>12} {:>12} {:>12}", "N", "O(2) C-grid", "O(4) HO-2D", "O(6) HO-2D");
    let geo_orders_n = vec![16usize, 32, 64, 128];
    let mut geo_res_o2 = Vec::new();
    let mut geo_res_o4 = Vec::new();
    let mut geo_res_o6 = Vec::new();

    for &n in &geo_orders_n {
        let grid = make_grid(n, n, 1.0e5, 1.0e5, f0);
        let k = TAU / 1.0e5;
        let mut eta = vec![0.0; grid.nt()];
        let h = vec![h0; grid.nt()];
        for j in 0..n {
            let y = grid.y_t[j * n];
            for i in 0..n {
                let x = grid.x_t[i];
                eta[grid.idx_t(j, i)] = 0.05 * (k * x).cos() * (k * y).cos();
            }
        }
        let mut u = vec![0.0; grid.nu()];
        for j in 0..n {
            let y = grid.y_t[j * n];
            for i in 0..=n {
                let x = (i as f64) * grid.dx;
                u[grid.idx_u(j, i)] = (g / f0) * k * 0.05 * (k * x).cos() * (k * y).sin();
            }
        }
        let mut v = vec![0.0; grid.nv()];
        for j in 0..=n {
            let y = (j as f64) * grid.dy;
            for i in 0..n {
                let x = grid.x_t[i];
                v[grid.idx_v(j, i)] = -(g / f0) * k * 0.05 * (k * x).sin() * (k * y).cos();
            }
        }
        let eval_res = |ord: u8| -> f64 {
            let mut ru = vec![0.0; grid.nu()];
            let mut rv = vec![0.0; grid.nv()];
            add_pgf_ho2d(&mut ru, &mut rv, &eta, &h, &grid.mask_t, &grid.mask_u, &grid.mask_v, g, &grid, true, true, ord);
            add_coriolis_ho2d(&mut ru, &mut rv, &h, &u, &v, &grid.mask_t, &grid.mask_u, &grid.mask_v, &grid, true, true, ord);
            (ru.iter().map(|x| x * x).sum::<f64>() / (ru.len() as f64)).sqrt()
        };
        let r2 = eval_res(2);
        let r4 = eval_res(4);
        let r6 = eval_res(6);
        geo_res_o2.push(r2);
        geo_res_o4.push(r4);
        geo_res_o6.push(r6);
        println!("{:<8} | {:>12.3e} {:>12.3e} {:>12.3e}", n, r2, r4, r6);
    }

    // Time-dependent Geostrophic Eddy SWE (N=48, 200 RK4 steps, doubly-periodic, small Ro = 0.05)
    println!("\n=== CASE 3B: Time-Dependent Geostrophic Eddy SWE (N=48, 200 RK4 steps, Ro=0.05) ===");
    let geo_swe_n = 48usize;
    let gg = make_grid(geo_swe_n, geo_swe_n, lx, ly, f0);
    let depth_geo = vec![h0; gg.nt()];
    let mut geo_eta0 = vec![0.0; gg.nt()];
    let mut geo_h0 = vec![h0; gg.nt()];
    let xc = 0.5 * lx;
    let yc = 0.5 * ly;
    let eta_g = 0.05;
    for j in 0..geo_swe_n {
        let y = gg.y_t[j * geo_swe_n];
        for i in 0..geo_swe_n {
            let x = gg.x_t[i];
            let r2 = (x - xc).powi(2) + (y - yc).powi(2);
            let e = eta_g * (-r2 / (2.0 * r_eddy * r_eddy)).exp();
            geo_eta0[gg.idx_t(j, i)] = e;
            geo_h0[gg.idx_t(j, i)] = h0 + e;
        }
    }
    let mut geo_u0 = vec![0.0; gg.nu()];
    for j in 0..geo_swe_n {
        let y = gg.y_t[j * geo_swe_n] - yc;
        for i in 0..=geo_swe_n {
            let x = (i as f64) * gg.dx - xc;
            let e = (-(x * x + y * y) / (2.0 * r_eddy * r_eddy)).exp();
            geo_u0[gg.idx_u(j, i)] = (g / f0) * eta_g * (y / (r_eddy * r_eddy)) * e;
        }
    }
    let mut geo_v0 = vec![0.0; gg.nv()];
    for j in 0..=geo_swe_n {
        let y = (j as f64) * gg.dy - yc;
        for i in 0..geo_swe_n {
            let x = gg.x_t[i] - xc;
            let e = (-(x * x + y * y) / (2.0 * r_eddy * r_eddy)).exp();
            geo_v0[gg.idx_v(j, i)] = -(g / f0) * eta_g * (x / (r_eddy * r_eddy)) * e;
        }
    }
    let phys_geo = make_physics(f0, "u5_2d");
    let run_geo_swe = |max_ord: u8, recipe: AdvectionRecipe, label: &str| -> Vec<f64> {
        let mut eta = geo_eta0.clone();
        let mut h = geo_h0.clone();
        let mut u = geo_u0.clone();
        let mut v = geo_v0.clone();
        let t0 = Instant::now();
        for _ in 0..200 {
            step_swe_ho2d_rk4(
                &mut eta, &mut h, &mut u, &mut v, &depth_geo, &gg.mask_t, &gg.mask_u, &gg.mask_v,
                &gg, &phys_geo, true, true, max_ord, recipe, 25.0,
            );
        }
        let ms = t0.elapsed().as_secs_f64() * 1e3;
        let err = l2_rel(&eta, &geo_eta0);
        println!("  {:<22} | L2(eta-eta0) = {:.4e} | Time = {:>7.2} ms", label, err, ms);
        eta.iter().zip(geo_eta0.iter()).map(|(a, b)| a - b).collect()
    };
    let geo_eta_o2_err = run_geo_swe(2, AdvectionRecipe::U1_1d, "O(2) All + U1-1D");
    let _ = run_geo_swe(2, AdvectionRecipe::U5_1d { limited: false }, "O(2) PGF/Cor + U5-1D");
    let geo_eta_o4_err = run_geo_swe(4, AdvectionRecipe::U3_2d { limited: false }, "O(4) All + U3-2D");
    let geo_eta_o6_err = run_geo_swe(6, AdvectionRecipe::U5_2d { limited: false }, "O(6) All + U5-2D");

    // =========================================================================
    // CASE 4: Complex Dry-Land Archipelago & Peninsula (N=64, f=1e-4)
    // =========================================================================
    println!("\n=== CASE 4: Complex Dry-Land Archipelago (Jagged Islands + Peninsula + Shoals) ===");
    let arch_n = 64usize;
    let mut ag = make_grid(arch_n, arch_n, 160_000.0, 160_000.0, f0);
    for j in 0..arch_n {
        for i in 0..arch_n {
            let x = (i as f64) / (arch_n as f64);
            let y = (j as f64) / (arch_n as f64);
            // Island 1: rugged elliptical island
            let r1 = ((x - 0.38) / 0.085).powi(2) + ((y - 0.52) / 0.065).powi(2);
            // Island 2: smaller rocky islet downstream
            let r2 = ((x - 0.62) / 0.055).powi(2) + ((y - 0.38) / 0.055).powi(2);
            // Peninsula jutting from north wall
            let pen = x >= 0.52 && x <= 0.60 && y >= 0.78;
            // Jagged cape on south wall
            let cape = x >= 0.22 && x <= 0.34 && y <= 0.14 + 0.04 * ((x * 40.0).sin());
            // Isolated 2x2 dry shoal
            let shoal = (i == 46 || i == 47) && (j == 42 || j == 43);
            if r1 <= 1.0 || r2 <= 1.0 || pen || cape || shoal {
                let it = ag.idx_t(j, i);
                ag.mask_t[it] = 0;
            }
        }
    }
    // Build U/V wet masks (periodic E-W channel, closed N-S walls)
    for j in 0..arch_n {
        for i in 0..=arch_n {
            let il = if i == 0 { arch_n - 1 } else { i - 1 };
            let ir = if i == arch_n { 0 } else { i };
            let iu = ag.idx_u(j, i);
            ag.mask_u[iu] = if ag.mask_t[ag.idx_t(j, il)] != 0 && ag.mask_t[ag.idx_t(j, ir)] != 0 {
                1
            } else {
                0
            };
        }
    }
    for j in 0..=arch_n {
        for i in 0..arch_n {
            let iv = ag.idx_v(j, i);
            ag.mask_v[iv] = if j > 0
                && j < arch_n
                && ag.mask_t[ag.idx_t(j - 1, i)] != 0
                && ag.mask_t[ag.idx_t(j, i)] != 0
            {
                1
            } else {
                0
            };
        }
    }

    // Compute local active stencil order map (6, 4, 2, or 0 for dry land) for visualization!
    let mut arch_stencil_order = vec![0u8; ag.nt()];
    for j in 0..arch_n {
        for i in 0..arch_n {
            if ag.mask_t[ag.idx_t(j, i)] == 0 {
                arch_stencil_order[ag.idx_t(j, i)] = 0;
                continue;
            }
            let check_radius = |rad: isize| -> bool {
                for dj in -rad..=rad {
                    let jj = j as isize + dj;
                    if jj < 0 || jj >= arch_n as isize {
                        return false;
                    }
                    for di in -rad..=rad {
                        let ii = (i as isize + di).rem_euclid(arch_n as isize) as usize;
                        if ag.mask_t[ag.idx_t(jj as usize, ii)] == 0 {
                            return false;
                        }
                    }
                }
                true
            };
            arch_stencil_order[ag.idx_t(j, i)] = if check_radius(2) {
                6
            } else if check_radius(1) {
                4
            } else {
                2
            };
        }
    }

    // Geostrophically balanced zonal jet flowing through the archipelago (u0 = 0.6 m/s)
    let u0_jet = 0.6;
    let depth_arch = vec![80.0; ag.nt()];
    let mut arch_eta = vec![0.0; ag.nt()];
    let mut arch_h = vec![80.0; ag.nt()];
    for j in 0..arch_n {
        let y = ag.y_t[j * arch_n] - 80_000.0;
        let eta_g_val = -(f0 * u0_jet / g) * y;
        for i in 0..arch_n {
            let it = ag.idx_t(j, i);
            if ag.mask_t[it] != 0 {
                arch_eta[it] = eta_g_val;
                arch_h[it] = 80.0 + eta_g_val;
            }
        }
    }
    let mut arch_u = vec![0.0; ag.nu()];
    for j in 0..arch_n {
        for i in 0..=arch_n {
            let iu = ag.idx_u(j, i);
            if ag.mask_u[iu] != 0 {
                arch_u[iu] = u0_jet;
            }
        }
    }
    let mut arch_v = vec![0.0; ag.nv()];
    let phys_arch = make_physics(f0, "u5_2d");

    // Spin up 120 RK4 steps with full HO-6 / U5-2D mask-adaptive SWE!
    let t0_arch = Instant::now();
    for _ in 0..120 {
        step_swe_ho2d_rk4(
            &mut arch_eta, &mut arch_h, &mut arch_u, &mut arch_v, &depth_arch,
            &ag.mask_t, &ag.mask_u, &ag.mask_v, &ag, &phys_arch, true, false,
            6, AdvectionRecipe::U5_2d { limited: false }, 20.0,
        );
    }
    let arch_ms = t0_arch.elapsed().as_secs_f64() * 1e3;
    let max_eta_arch = arch_eta.iter().map(|x| x.abs()).fold(0.0f64, f64::max);
    let all_finite = arch_eta.iter().all(|x| x.is_finite()) && arch_u.iter().all(|x| x.is_finite());
    println!(
        "  HO-6 / U5-2D Archipelago SWE (120 RK4 steps): finite={}, max|eta|={:.4} m, time={:.1} ms",
        all_finite, max_eta_arch, arch_ms
    );

    // Advect a tracer patch released upstream of the islands through the spun-up flow
    let mut arch_q0 = vec![0.0; ag.nt()];
    for j in 0..arch_n {
        let y = (j as f64 + 0.5) / (arch_n as f64);
        for i in 0..arch_n {
            let x = (i as f64 + 0.5) / (arch_n as f64);
            let it = ag.idx_t(j, i);
            if ag.mask_t[it] != 0 {
                let r2 = ((x - 0.16) / 0.06).powi(2) + ((y - 0.50) / 0.09).powi(2);
                arch_q0[it] = (-r2).exp();
            }
        }
    }
    let run_arch_tracer = |recipe: AdvectionRecipe| -> Vec<f64> {
        let mut q = arch_q0.clone();
        let mut st = vec![0.0; ag.nt()];
        let mut rh = vec![0.0; ag.nt()];
        let mut fu = vec![0.0; ag.nu()];
        let mut fv = vec![0.0; ag.nv()];
        for _ in 0..160 {
            step_tracer_recipe(
                &mut q, &mut st, &mut rh, &mut fu, &mut fv, &arch_h, &arch_u, &arch_v,
                &ag.mask_t, &ag.mask_u, &ag.mask_v, 0.0, recipe, [false; 4], true, false, false,
                700.0, &ag,
            );
        }
        q
    };
    let arch_q_u1_1d = run_arch_tracer(AdvectionRecipe::U1_1d);
    let arch_q_u1_2d = run_arch_tracer(AdvectionRecipe::U1_2dCtu);
    let arch_q_u5_1d = run_arch_tracer(AdvectionRecipe::U5_1d { limited: true });
    let arch_q_u5_2d = run_arch_tracer(AdvectionRecipe::U5_2d { limited: true });

    // Cell-centered velocities for quiver/speed plotting
    let mut arch_u_c = vec![0.0; ag.nt()];
    let mut arch_v_c = vec![0.0; ag.nt()];
    for j in 0..arch_n {
        for i in 0..arch_n {
            let it = ag.idx_t(j, i);
            if ag.mask_t[it] != 0 {
                arch_u_c[it] = 0.5 * (arch_u[ag.idx_u(j, i)] + arch_u[ag.idx_u(j, i + 1)]);
                arch_v_c[it] = 0.5 * (arch_v[ag.idx_v(j, i)] + arch_v[ag.idx_v(j + 1, i)]);
            }
        }
    }

    let bundle = ExportBundle {
        vortex_n,
        vortex_q,
        vortex_err_u3_1d,
        vortex_err_u3_2d,
        vortex_err_u5_1d,
        vortex_err_u5_2d,
        eddy_n,
        eddy_q0,
        eddy_q_ref,
        eddy_q_u1_1d,
        eddy_q_u1_2d,
        eddy_q_u3_1d,
        eddy_q_u3_2d,
        eddy_q_u5_1d,
        eddy_q_u5_2d,
        geo_swe_n,
        geo_eta0,
        geo_eta_o2_err,
        geo_eta_o4_err,
        geo_eta_o6_err,
        geo_orders_n,
        geo_res_o2,
        geo_res_o4,
        geo_res_o6,
        arch_n,
        arch_mask: ag.mask_t.clone(),
        arch_stencil_order,
        arch_eta_ho6: arch_eta,
        arch_u_ho6: arch_u_c,
        arch_v_ho6: arch_v_c,
        arch_q_u1_1d,
        arch_q_u1_2d,
        arch_q_u5_1d,
        arch_q_u5_2d,
    };

    let out_path = "/home/guillaume-riflet/.gemini/antigravity/brain/6647a89b-5924-41d7-a18e-1e3f628a8d84/scratch/maps_2d_bundle.json";
    fs::write(out_path, serde_json::to_string(&bundle).unwrap()).unwrap();
    println!("Exported 2D map bundle to {}", out_path);
}
