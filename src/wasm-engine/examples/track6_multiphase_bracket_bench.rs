//! SHEL Track 6 Reproducible Benchmark Suite:
//! Multi-Frame Pair-Groupoid Transport Bracket Algebra, Diffusive Control Volumes,
//! and Q-Phase ALE Finite-Volume Schemes.
//!
//! Outputs CSV-formatted tables for Regimes A, B, C, D, and E to stdout.
//! Run with:
//!   cargo run --release --example track6_multiphase_bracket_bench

use std::f64::consts::PI;
use std::time::Instant;

use shel_wasm_engine::multiphase_bracket::{
    FrameId, LinearFaceBracket1D, MultiPhaseAle2D, MultiPhaseAleColumn, MultiphaseFluxMode,
    TransportBracket,
};

fn median_and_iqr_half(mut vals: Vec<f64>) -> (f64, f64) {
    vals.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = vals.len();
    let median = if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    };
    let q1 = vals[n / 4];
    let q3 = vals[(3 * n) / 4];
    (median, 0.5 * (q3 - q1))
}

fn regime_a_gcl_and_cocycle() {
    println!("# REGIME_A0: Exact Linear Face Bracket 1-Cocycle & Antisymmetry Verification (LinearFaceBracket1D)");
    println!("operator,nz,max_cocycle_res,max_antisym_res,max_gcl_res");
    let nz = 32;
    let dt = 0.05;
    let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
    let z1: Vec<f64> = (0..=nz)
        .map(|k| {
            let s = k as f64 / nz as f64;
            -10.0 + 10.0 * s + 0.5 * (PI * s).sin()
        })
        .collect();
    let h0: Vec<f64> = (0..nz).map(|k| z0[k + 1] - z0[k]).collect();
    let h1: Vec<f64> = (0..nz).map(|k| z1[k + 1] - z1[k]).collect();
    let op = LinearFaceBracket1D {
        nz,
        w_b: (0..=nz).map(|f| (z1[f] - z0[f]) / dt).collect(),
        w_v: (0..=nz).map(|f| 0.02 * (f as f64 / nz as f64)).collect(),
        w_m: (0..=nz).map(|f| 0.015 * (f as f64 / nz as f64)).collect(),
        w_a: vec![
            (0..=nz).map(|f| 0.03 * (f as f64 / nz as f64)).collect(),
            (0..=nz).map(|f| -0.01 * (f as f64 / nz as f64)).collect(),
        ],
        w_c: vec![
            (0..=nz).map(|f| 0.04 * (f as f64 / nz as f64)).collect(),
            (0..=nz).map(|f| -0.025 * (f as f64 / nz as f64)).collect(),
        ],
    };
    let field: Vec<f64> = (0..nz).map(|k| 0.5 + 0.2 * (k as f64 * 0.3).cos()).collect();
    let cocycle_res = op.cocycle_residual(
        FrameId::DiffusiveC(0),
        FrameId::PhaseA(0),
        FrameId::AleMeshB,
        &field,
    );
    let antisym_res = op.antisymmetry_residual(FrameId::DiffusiveC(0), FrameId::AleMeshB, &field);
    let gcl_res = op.gcl_residual(&h0, &h1, dt);
    println!(
        "LinearFaceBracket1D,{},{:.6e},{:.6e},{:.6e}",
        nz, cocycle_res, antisym_res, gcl_res
    );

    println!("\n# REGIME_A: Nonlinear ALE Free-Stream GCL Preservation (200 steps, oscillating mesh)");
    println!("mode,steps,max_gcl_error,max_pou_error,min_alpha,max_alpha,rel_mass_err");

    let n_steps = 200;
    let rho = vec![1025.0, 2650.0, 2650.0];
    let w_slip = vec![0.0, 0.0, 0.0];
    let k_diff = vec![0.0; 9];
    let k_indep = vec![0.0; 3];
    let w_v = vec![0.0; nz + 1];

    for &(name, mode) in &[
        ("BracketCocycle", MultiphaseFluxMode::BracketCocycle),
        ("NonGclBaseline", MultiphaseFluxMode::NonGclBaseline),
    ] {
        let mut col = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            rho.clone(),
            w_slip.clone(),
            k_diff.clone(),
            k_indep.clone(),
        );
        for k in 0..nz {
            col.set_alpha(0, k, 0.70);
            col.set_alpha(1, k, 0.20);
            col.set_alpha(2, k, 0.10);
        }
        let d0 = col.diagnostics();
        for step in 1..=n_steps {
            let t = step as f64 * dt;
            let z_new: Vec<f64> = (0..=nz)
                .map(|k| {
                    let s = k as f64 / nz as f64;
                    -10.0 + 10.0 * s + 0.5 * (2.0 * PI * t * 0.2).sin() * (PI * s).sin()
                })
                .collect();
            col.step(&z_new, &w_v, dt, mode);
        }
        let mut max_gcl_err = 0.0_f64;
        for k in 0..nz {
            max_gcl_err = max_gcl_err.max((col.alpha_at(0, k) - 0.70).abs());
            max_gcl_err = max_gcl_err.max((col.alpha_at(1, k) - 0.20).abs());
            max_gcl_err = max_gcl_err.max((col.alpha_at(2, k) - 0.10).abs());
        }
        let d1 = col.diagnostics();
        let rel_mass_err = (d1.total_mass - d0.total_mass).abs() / d0.total_mass;
        println!(
            "{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
            name, n_steps, max_gcl_err, d1.max_pou_error, d1.min_alpha, d1.max_alpha, rel_mass_err
        );
    }
}

fn regime_b_diffusion_convergence() {
    println!("\n# REGIME_B: Spatial Convergence of Log-Mean Diffusive Bracket (Fixed Eulerian Grid, Q=2, SSP-RK2)");
    println!("nz,dz,l2_error,linf_error,order_l2,max_pou_error,entropy_delta");

    let k_val = 0.05;
    let t_end = 0.2;
    let nzs = [16_usize, 32, 64, 128, 256];
    let mut prev_l2: Option<f64> = None;

    for &nz in &nzs {
        let dz = 1.0 / (nz as f64);
        let z0: Vec<f64> = (0..=nz).map(|k| k as f64 * dz).collect();
        let rho = vec![1000.0, 2000.0];
        let w_slip = vec![0.0, 0.0];
        let k_diff = vec![0.0, k_val, k_val, 0.0];
        let k_indep = vec![k_val, k_val];
        let mut col = MultiPhaseAleColumn::new(z0.clone(), 2, rho, w_slip, k_diff, k_indep);
        col.ssp_rk2 = true;

        for k in 0..nz {
            let zc = (k as f64 + 0.5) * dz;
            let a1 = 0.5 + 0.3 * (PI * zc).cos();
            col.set_alpha(0, k, 1.0 - a1);
            col.set_alpha(1, k, a1);
        }
        let h_init = col.diagnostics().mixing_entropy;

        let dt_max = 0.2 * dz * dz / k_val;
        let n_steps = (t_end / dt_max).ceil() as usize;
        let dt = t_end / (n_steps as f64);
        let w_v = vec![0.0; nz + 1];

        for _ in 0..n_steps {
            col.step(&z0, &w_v, dt, MultiphaseFluxMode::BracketCocycle);
        }

        let decay = (-k_val * PI * PI * t_end).exp();
        let mut l2_sq = 0.0;
        let mut linf = 0.0_f64;
        for k in 0..nz {
            let zc = (k as f64 + 0.5) * dz;
            let exact = 0.5 + 0.3 * (PI * zc).cos() * decay;
            let err = (col.alpha_at(1, k) - exact).abs();
            l2_sq += dz * err * err;
            linf = linf.max(err);
        }
        let l2 = l2_sq.sqrt();
        let order = match prev_l2 {
            Some(p) => (p / l2).log2(),
            None => 0.0,
        };
        prev_l2 = Some(l2);
        let d = col.diagnostics();
        println!(
            "{},{:.6e},{:.6e},{:.6e},{:.3},{:.6e},{:.6e}",
            nz,
            dz,
            l2,
            linf,
            order,
            d.max_pou_error,
            d.mixing_entropy - h_init
        );
    }
}

fn regime_c_three_phase_coastal_column() {
    println!("\n# REGIME_C: 3-Phase Coastal Hindered Settling & Unequal Diffusivities on Oscillating ALE Column");
    println!("mode,max_pou_error,min_alpha,max_alpha,rel_mass_err,max_phase_vol_err,entropy_init,entropy_final");

    let nz = 40;
    let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
    let rho = vec![1025.0, 2650.0, 2650.0];
    let w_slip = vec![0.0, -0.002, -0.015];
    // Matched physical diffusivities: K_01 = 2e-3 (clay-water), K_02 = 5e-4 (sand-water), K_12 = 1e-3
    let k_diff = vec![
        0.0, 2.0e-3, 5.0e-4,
        2.0e-3, 0.0, 1.0e-3,
        5.0e-4, 1.0e-3, 0.0,
    ];
    let k_indep = vec![1.0e-3, 2.0e-3, 5.0e-4];
    let dt = 1.5;
    let n_steps = 200;
    let w_v = vec![0.0; nz + 1];

    for &(name, mode) in &[
        ("BracketCocycle", MultiphaseFluxMode::BracketCocycle),
        (
            "EliminatedWaterBaseline",
            MultiphaseFluxMode::EliminatedWaterBaseline,
        ),
        (
            "IndependentSplitBaseline",
            MultiphaseFluxMode::IndependentSplitBaseline,
        ),
    ] {
        let mut col = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            rho.clone(),
            w_slip.clone(),
            k_diff.clone(),
            k_indep.clone(),
        );
        // Dense sediment settling into benthic lutocline (initial sediment in upper half)
        for k in 0..nz {
            if k >= nz / 2 {
                col.set_alpha(0, k, 0.55);
                col.set_alpha(1, k, 0.25);
                col.set_alpha(2, k, 0.20);
            } else {
                col.set_alpha(0, k, 1.0);
                col.set_alpha(1, k, 0.0);
                col.set_alpha(2, k, 0.0);
            }
        }
        let d0 = col.diagnostics();
        for step in 1..=n_steps {
            let t = step as f64 * dt;
            let z_new: Vec<f64> = (0..=nz)
                .map(|k| {
                    let s = k as f64 / nz as f64;
                    -10.0 + 10.0 * s + 0.4 * (2.0 * PI * t / 300.0).sin() * (PI * s).sin()
                })
                .collect();
            col.step(&z_new, &w_v, dt, mode);
        }
        let d1 = col.diagnostics();
        let rel_mass_err = (d1.total_mass - d0.total_mass).abs() / d0.total_mass;
        let max_phase_err = (0..3)
            .map(|q| (d1.phase_volumes[q] - d0.phase_volumes[q]).abs())
            .fold(0.0_f64, f64::max);
        println!(
            "{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
            name,
            d1.max_pou_error,
            d1.min_alpha,
            d1.max_alpha,
            rel_mass_err,
            max_phase_err,
            d0.mixing_entropy,
            d1.mixing_entropy
        );
    }
}

fn regime_d_2d_sloping_turbidity_plume() {
    println!("\n# REGIME_D: 2D (x,z) Sloping-Bathymetry Sigma-ALE 3-Phase Turbidity Plume (n=10 timing replicates)");
    println!("mode,nx,nz,steps,max_pou_error,min_alpha,max_alpha,rel_mass_err,entropy_init,entropy_final,median_ms,iqr_half_ms");

    let nx = 48;
    let nz = 20;
    let dx = 10.0;
    let n_steps = 100;
    let dt = 0.5;
    let zb: Vec<f64> = (0..nx).map(|i| -5.0 - 0.25 * i as f64).collect();
    let eta0 = vec![0.0; nx];
    let rho = vec![1025.0, 2650.0, 2650.0];
    let w_slip = vec![0.0, -0.002, -0.012];
    // Strictly matched physical diffusivities between pairwise K_{0,q} and baseline K_q
    let kv_diff = vec![0.0, 1e-3, 4e-4, 1e-3, 0.0, 6e-4, 4e-4, 6e-4, 0.0];
    let kh_diff = vec![0.0, 0.2, 0.1, 0.2, 0.0, 0.15, 0.1, 0.15, 0.0];
    let kv_indep = vec![1e-3, 1e-3, 4e-4];
    let kh_indep = vec![0.15, 0.2, 0.1];

    let mut u_v = vec![0.0; (nx + 1) * nz];
    for i in 1..nx {
        for k in 0..nz {
            let s = (k as f64 + 0.5) / nz as f64 - 0.5;
            u_v[i * nz + k] = -0.2 * s;
        }
    }

    for &(name, mode) in &[
        ("BracketCocycle", MultiphaseFluxMode::BracketCocycle),
        (
            "EliminatedWaterBaseline",
            MultiphaseFluxMode::EliminatedWaterBaseline,
        ),
        (
            "IndependentSplitBaseline",
            MultiphaseFluxMode::IndependentSplitBaseline,
        ),
    ] {
        let mut times_ms = Vec::with_capacity(10);
        let mut last_diag = None;
        let mut init_mass = 0.0;
        let mut init_ent = 0.0;

        for _rep in 0..10 {
            let mut sim = MultiPhaseAle2D::new(
                nx,
                nz,
                dx,
                zb.clone(),
                eta0.clone(),
                rho.clone(),
                w_slip.clone(),
                kv_diff.clone(),
                kh_diff.clone(),
                kv_indep.clone(),
                kh_indep.clone(),
            );
            for i in 0..nx / 3 {
                for k in 0..nz {
                    let i0 = sim.idx(0, i, k);
                    let i1 = sim.idx(1, i, k);
                    let i2 = sim.idx(2, i, k);
                    sim.alpha[i0] = 0.60;
                    sim.alpha[i1] = 0.25;
                    sim.alpha[i2] = 0.15;
                }
            }
            let d0 = sim.diagnostics();
            init_mass = d0.total_mass;
            init_ent = d0.mixing_entropy;

            let t0 = Instant::now();
            for step in 1..=n_steps {
                let t = step as f64 * dt;
                let mut u_step = u_v.clone();
                for i in 1..nx {
                    let u_bt = 0.08 * (0.12 * t).sin() * (PI * i as f64 / nx as f64).sin();
                    for k in 0..nz {
                        u_step[i * nz + k] += u_bt;
                    }
                }
                sim.step(&u_step, dt, mode);
            }
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            times_ms.push(elapsed_ms);
            last_diag = Some(sim.diagnostics());
        }

        let (med_ms, iqr_half_ms) = median_and_iqr_half(times_ms);
        let d1 = last_diag.unwrap();
        let rel_mass_err = (d1.total_mass - init_mass).abs() / init_mass;
        println!(
            "{},{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.3},{:.3}",
            name,
            nx,
            nz,
            n_steps,
            d1.max_pou_error,
            d1.min_alpha,
            d1.max_alpha,
            rel_mass_err,
            init_ent,
            d1.mixing_entropy,
            med_ms,
            iqr_half_ms
        );
    }
}

fn regime_e_buoyancy_coupled_turbidity_current() {
    println!("\n# REGIME_E: Buoyancy-Coupled 2D (x,z) Sloping-Bathymetry Turbidity Current (zb = -6 - 0.02*x, HPGE-Consistent)");
    println!("mode,use_tvd,steps,max_pou_error,min_alpha,max_alpha,rel_mass_err,rpe_init_jm,rpe_final_jm,rpe_delta_jm,ape_init_jm,ape_final_jm,entropy_init,entropy_final");

    let nx = 48;
    let nz = 16;
    let dx = 10.0;
    let n_steps = 120;
    let dt = 0.5;
    let g = 9.81;
    let rho0 = 1025.0;
    let drag_r = 0.04;
    let zb: Vec<f64> = (0..nx).map(|i| -6.0 - 0.20 * i as f64).collect();
    let eta0 = vec![0.0; nx];
    let rho = vec![1025.0, 2650.0, 2650.0];
    let w_slip = vec![0.0, -0.002, -0.010];
    // Strictly matched physical diffusivities
    let kv_diff = vec![0.0, 1e-3, 4e-4, 1e-3, 0.0, 6e-4, 4e-4, 6e-4, 0.0];
    let kh_diff = vec![0.0, 0.15, 0.08, 0.15, 0.0, 0.10, 0.08, 0.10, 0.0];
    let kv_indep = vec![1e-3, 1e-3, 4e-4];
    let kh_indep = vec![0.12, 0.15, 0.08];

    let configs = [
        ("BracketCocycle_Upwind", MultiphaseFluxMode::BracketCocycle, false),
        ("BracketCocycle_SharedTVD", MultiphaseFluxMode::BracketCocycle, true),
        (
            "EliminatedWater_Upwind",
            MultiphaseFluxMode::EliminatedWaterBaseline,
            false,
        ),
        (
            "EliminatedWater_IndepTVD",
            MultiphaseFluxMode::EliminatedWaterBaseline,
            true,
        ),
        (
            "IndependentSplit_Upwind",
            MultiphaseFluxMode::IndependentSplitBaseline,
            false,
        ),
        (
            "IndependentSplit_IndepTVD",
            MultiphaseFluxMode::IndependentSplitBaseline,
            true,
        ),
    ];

    for &(name, mode, use_tvd) in &configs {
        let mut sim = MultiPhaseAle2D::new(
            nx,
            nz,
            dx,
            zb.clone(),
            eta0.clone(),
            rho.clone(),
            w_slip.clone(),
            kv_diff.clone(),
            kh_diff.clone(),
            kv_indep.clone(),
            kh_indep.clone(),
        );
        sim.use_tvd = use_tvd;

        // Dense sediment lock on shallow left shelf
        for i in 0..nx / 4 {
            for k in 0..nz {
                let i0 = sim.idx(0, i, k);
                let i1 = sim.idx(1, i, k);
                let i2 = sim.idx(2, i, k);
                sim.alpha[i0] = 0.85;
                sim.alpha[i1] = 0.10;
                sim.alpha[i2] = 0.05;
            }
        }
        let d0 = sim.diagnostics();
        let (_pe0, rpe0, ape0) = sim.potential_energy_diagnostics(g);
        let mut u_v = vec![0.0; (nx + 1) * nz];

        for _ in 0..n_steps {
            sim.step_buoyancy_coupled(&mut u_v, dt, g, rho0, drag_r, mode);
        }

        let d1 = sim.diagnostics();
        let (_pe1, rpe1, ape1) = sim.potential_energy_diagnostics(g);
        let rel_mass_err = (d1.total_mass - d0.total_mass).abs() / d0.total_mass;

        println!(
            "{},{},{},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e},{:.6e}",
            name,
            use_tvd,
            n_steps,
            d1.max_pou_error,
            d1.min_alpha,
            d1.max_alpha,
            rel_mass_err,
            rpe0,
            rpe1,
            rpe1 - rpe0,
            ape0,
            ape1,
            d0.mixing_entropy,
            d1.mixing_entropy
        );
    }
}

fn regime_c2_dense_benthic_packing() {
    println!("\n# REGIME_C2: Dense Benthic Lutocline Packing (EliminatedWater Negative-Water Failure vs BracketCocycle)");
    println!("mode,max_pou_error,min_alpha,max_alpha,rel_mass_err");

    let nz = 20;
    let z0: Vec<f64> = (0..=nz).map(|k| -10.0 + 10.0 * (k as f64 / nz as f64)).collect();
    let rho = vec![1025.0, 2650.0, 2650.0];
    let w_slip = vec![0.0, -0.005, -0.020];
    let k_diff = vec![0.0, 5e-4, 5e-4, 5e-4, 0.0, 5e-4, 5e-4, 5e-4, 0.0];
    let k_indep = vec![5e-4, 5e-4, 5e-4];
    let w_v = vec![0.0; nz + 1];

    for &(name, mode) in &[
        ("BracketCocycle", MultiphaseFluxMode::BracketCocycle),
        (
            "EliminatedWaterBaseline",
            MultiphaseFluxMode::EliminatedWaterBaseline,
        ),
        (
            "IndependentSplitBaseline",
            MultiphaseFluxMode::IndependentSplitBaseline,
        ),
    ] {
        let mut col = MultiPhaseAleColumn::new(
            z0.clone(),
            3,
            rho.clone(),
            w_slip.clone(),
            k_diff.clone(),
            k_indep.clone(),
        );
        for k in 0..nz {
            col.set_alpha(0, k, 0.50);
            col.set_alpha(1, k, 0.25);
            col.set_alpha(2, k, 0.25);
        }
        let d0 = col.diagnostics();
        for _ in 0..100 {
            col.step(&z0, &w_v, 2.0, mode);
        }
        let d1 = col.diagnostics();
        let rel_mass_err = (d1.total_mass - d0.total_mass).abs() / d0.total_mass;
        println!(
            "{},{:.6e},{:.6e},{:.6e},{:.6e}",
            name, d1.max_pou_error, d1.min_alpha, d1.max_alpha, rel_mass_err
        );
    }
}

fn main() {
    regime_a_gcl_and_cocycle();
    regime_b_diffusion_convergence();
    regime_c_three_phase_coastal_column();
    regime_c2_dense_benthic_packing();
    regime_d_2d_sloping_turbidity_plume();
    regime_e_buoyancy_coupled_turbidity_current();
}
