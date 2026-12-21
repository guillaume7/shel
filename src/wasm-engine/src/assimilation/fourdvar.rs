//! Real-Time 4D-Var Variational Data Assimilation using SHEL's exact discrete SWE
//! tangent linear model (`swe_tangent_step`) and exact discrete adjoint (`swe_adjoint_step`).
//!
//! Solves the strictly convex quadratic 4D-Var cost function via Preconditioned Conjugate Gradient:
//!   J(eta_0) = 0.5 * sum_{m,j} (H_j M_m(eta_0) - y_{m,j})^2 + 0.5 * gamma * ||eta_0||^2
//! where each Hessian-vector product A*p = M^T H^T H M p + gamma * p uses one forward SWE sweep
//! and one exact backward discrete adjoint sweep!

use serde::Serialize;

use crate::assimilation::adjoint::{swe_adjoint_step, swe_tangent_step};
use crate::grid::Grid;

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct FourDVarSummary {
    pub iteration: usize,
    pub cost_j: f64,
    pub initial_cost_j: f64,
    pub cost_reduction_pct: f64,
    pub grad_norm: f64,
    pub rmse_init: f64,
    pub rmse_init_initial: f64,
    pub init_reduction_pct: f64,
    pub n_obs_sites: usize,
    pub window_steps: usize,
    pub cost_history: Vec<f64>,
}

/// Self-adjoint 2D spatial smoothing operator `S = B^{1/2}` (3 passes of symmetric 5-point stencil).
/// Because `S^T == S` identically, working in control space `eta_0 = S v` preserves exact SPD CG
/// while enforcing physical spatial correlation length scales (just like operational ECMWF 4D-Var!).
fn apply_b_sqrt(field: &[f64], grid: &Grid, passes: usize) -> Vec<f64> {
    let nx = grid.nx;
    let ny = grid.ny;
    let mut cur = field.to_vec();
    let mut nxt = vec![0.0; grid.nt()];
    for _ in 0..passes {
        for j in 0..ny {
            for i in 0..nx {
                let idx = grid.idx_t(j, i);
                if grid.mask_t[idx] == 0 {
                    nxt[idx] = 0.0;
                    continue;
                }
                let mut sum = 0.5 * cur[idx];
                let mut w_other = 0.0;
                for (di, dj) in [(-1isize, 0isize), (1, 0), (0, -1), (0, 1)] {
                    let ni = i as isize + di;
                    let nj = j as isize + dj;
                    if ni >= 0 && ni < nx as isize && nj >= 0 && nj < ny as isize {
                        let nidx = grid.idx_t(nj as usize, ni as usize);
                        if grid.mask_t[nidx] != 0 {
                            sum += 0.125 * cur[nidx];
                            w_other += 0.125;
                        }
                    }
                }
                // Keep exact symmetry at walls by putting missing neighbor weight on diagonal
                sum += (0.5 - w_other) * cur[idx];
                nxt[idx] = sum;
            }
        }
        std::mem::swap(&mut cur, &mut nxt);
    }
    cur
}

pub struct FourDVarSystem {
    pub nx: usize,
    pub ny: usize,
    pub window_steps: usize,
    pub obs_every: usize,
    pub gamma_reg: f64,
    pub smooth_passes: usize,
    pub obs_indices: Vec<usize>,
    /// Synthetic observations `obs_y[obs_time_idx][site_idx]`.
    pub obs_y: Vec<Vec<f64>>,
    pub eta0_true: Vec<f64>,
    /// Control-space vector `v` such that `eta0_guess = B^{1/2} v`.
    ctrl_v: Vec<f64>,
    pub eta0_guess: Vec<f64>,
    /// CG state vectors in control space `v`
    cg_r: Vec<f64>,
    cg_p: Vec<f64>,
    cg_rr: f64,
    pub iteration: usize,
    pub initial_cost_j: f64,
    pub cost_j: f64,
    pub rmse_init_initial: f64,
    pub cost_history: Vec<f64>,
}

impl FourDVarSystem {
    pub fn new(d: &[f64], grid: &Grid, g: f64, r_drag: f64, dt: f64) -> Self {
        let nx = grid.nx;
        let ny = grid.ny;
        let nt = grid.nt();
        let window_steps = 24;
        let obs_every = 3;

        // Hidden true initial condition: coastal dipole (positive tsunami crest + negative trough)
        let mut eta0_true = vec![0.0; nt];
        let cx1 = (nx as f64) * 0.36;
        let cy1 = (ny as f64) * 0.56;
        let cx2 = (nx as f64) * 0.64;
        let cy2 = (ny as f64) * 0.42;
        let sig2 = ((nx.min(ny) as f64) * 0.13).powi(2).max(4.0);
        for j in 0..ny {
            for i in 0..nx {
                let idx = grid.idx_t(j, i);
                if grid.mask_t[idx] == 0 {
                    continue;
                }
                let d1 = ((i as f64 - cx1).powi(2) + (j as f64 - cy1).powi(2)) / (2.0 * sig2);
                let d2 = ((i as f64 - cx2).powi(2) + (j as f64 - cy2).powi(2)) / (2.0 * sig2);
                eta0_true[idx] = 0.55 * (-d1).exp() - 0.42 * (-d2).exp();
            }
        }

        // Distributed 4x4 buoy array (16 sparse sensors across the basin)
        let mut obs_indices = Vec::new();
        for bj in 0..4 {
            let iy = ((bj as f64 + 0.5) / 4.0 * (ny as f64)).floor() as usize;
            for bi in 0..4 {
                let ix = ((bi as f64 + 0.5) / 4.0 * (nx as f64)).floor() as usize;
                let idx = grid.idx_t(iy.min(ny - 1), ix.min(nx - 1));
                if grid.mask_t[idx] != 0 {
                    obs_indices.push(idx);
                }
            }
        }

        // Generate truth trajectory observations across the window
        let mut obs_y = Vec::new();
        let mut e = eta0_true.clone();
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        for step in 1..=window_steps {
            swe_tangent_step(&mut e, &mut u, &mut v, d, grid, g, r_drag, dt);
            if step % obs_every == 0 {
                let mut sample = Vec::with_capacity(obs_indices.len());
                for &oidx in &obs_indices {
                    sample.push(e[oidx]);
                }
                obs_y.push(sample);
            }
        }

        let eta0_guess = vec![0.0; nt];
        let mut sys = Self {
            nx,
            ny,
            window_steps,
            obs_every,
            gamma_reg: 1.5e-3,
            smooth_passes: 8,
            obs_indices,
            obs_y,
            eta0_true,
            ctrl_v: vec![0.0; nt],
            eta0_guess,
            cg_r: vec![0.0; nt],
            cg_p: vec![0.0; nt],
            cg_rr: 0.0,
            iteration: 0,
            initial_cost_j: 0.0,
            cost_j: 0.0,
            rmse_init_initial: 0.0,
            cost_history: Vec::new(),
        };

        // Compute initial cost J(0) and initial negative gradient r_0 = -grad_v J(0)
        let (j0, grad0) = sys.eval_cost_and_grad(&sys.ctrl_v, d, grid, g, r_drag, dt);
        sys.initial_cost_j = j0;
        sys.cost_j = j0;
        sys.rmse_init_initial = sys.compute_init_rmse(grid);
        sys.cost_history.push(j0);
        for k in 0..nt {
            sys.cg_r[k] = -grad0[k];
            sys.cg_p[k] = -grad0[k];
        }
        sys.cg_rr = sys.cg_r.iter().map(|v| v * v).sum();
        sys
    }

    /// Evaluate exact cost J(v) and exact gradient grad_v J via B^{1/2} + 1 forward + 1 backward adjoint sweep.
    fn eval_cost_and_grad(
        &self,
        ctrl_v: &[f64],
        d: &[f64],
        grid: &Grid,
        g: f64,
        r_drag: f64,
        dt: f64,
    ) -> (f64, Vec<f64>) {
        let nt = grid.nt();
        let mut e = apply_b_sqrt(ctrl_v, grid, self.smooth_passes);
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];

        let mut misfits: Vec<Vec<f64>> = Vec::with_capacity(self.obs_y.len());
        let mut cost = 0.0;
        let mut obs_slot = 0;

        for step in 1..=self.window_steps {
            swe_tangent_step(&mut e, &mut u, &mut v, d, grid, g, r_drag, dt);
            if step % self.obs_every == 0 {
                let y_ref = &self.obs_y[obs_slot];
                let mut r_vec = Vec::with_capacity(self.obs_indices.len());
                for (j, &oidx) in self.obs_indices.iter().enumerate() {
                    let diff = e[oidx] - y_ref[j];
                    cost += 0.5 * diff * diff;
                    r_vec.push(diff);
                }
                misfits.push(r_vec);
                obs_slot += 1;
            }
        }
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                cost += 0.5 * self.gamma_reg * ctrl_v[k] * ctrl_v[k];
            }
        }

        // Exact backward adjoint sweep injecting misfits at each observation step
        let mut adj_e = vec![0.0; nt];
        let mut adj_u = vec![0.0; grid.nu()];
        let mut adj_v = vec![0.0; grid.nv()];
        let mut m_slot = misfits.len();
        for step in (1..=self.window_steps).rev() {
            if step % self.obs_every == 0 {
                m_slot -= 1;
                let r_vec = &misfits[m_slot];
                for (j, &oidx) in self.obs_indices.iter().enumerate() {
                    adj_e[oidx] += r_vec[j];
                }
            }
            swe_adjoint_step(&mut adj_e, &mut adj_u, &mut adj_v, d, grid, g, r_drag, dt);
        }
        // Apply exact self-adjoint B^{1/2} transpose
        let mut grad_v = apply_b_sqrt(&adj_e, grid, self.smooth_passes);
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                grad_v[k] += self.gamma_reg * ctrl_v[k];
            } else {
                grad_v[k] = 0.0;
            }
        }
        (cost, grad_v)
    }

    /// Exact SPD Hessian-vector product `A * p = B^{1/2} M^T H^T H M B^{1/2} p + gamma * p`.
    fn apply_hessian(
        &self,
        p: &[f64],
        d: &[f64],
        grid: &Grid,
        g: f64,
        r_drag: f64,
        dt: f64,
    ) -> Vec<f64> {
        let nt = grid.nt();
        let mut e = apply_b_sqrt(p, grid, self.smooth_passes);
        let mut u = vec![0.0; grid.nu()];
        let mut v = vec![0.0; grid.nv()];
        let mut obs_proj: Vec<Vec<f64>> = Vec::with_capacity(self.obs_y.len());

        for step in 1..=self.window_steps {
            swe_tangent_step(&mut e, &mut u, &mut v, d, grid, g, r_drag, dt);
            if step % self.obs_every == 0 {
                let mut sample = Vec::with_capacity(self.obs_indices.len());
                for &oidx in &self.obs_indices {
                    sample.push(e[oidx]);
                }
                obs_proj.push(sample);
            }
        }

        let mut adj_e = vec![0.0; nt];
        let mut adj_u = vec![0.0; grid.nu()];
        let mut adj_v = vec![0.0; grid.nv()];
        let mut m_slot = obs_proj.len();
        for step in (1..=self.window_steps).rev() {
            if step % self.obs_every == 0 {
                m_slot -= 1;
                let sample = &obs_proj[m_slot];
                for (j, &oidx) in self.obs_indices.iter().enumerate() {
                    adj_e[oidx] += sample[j];
                }
            }
            swe_adjoint_step(&mut adj_e, &mut adj_u, &mut adj_v, d, grid, g, r_drag, dt);
        }
        let mut hp = apply_b_sqrt(&adj_e, grid, self.smooth_passes);
        for k in 0..nt {
            if grid.mask_t[k] != 0 {
                hp[k] += self.gamma_reg * p[k];
            } else {
                hp[k] = 0.0;
            }
        }
        hp
    }

    /// Perform `n_iters` exact Conjugate-Gradient 4D-Var iterations in B-preconditioned control space.
    pub fn iterate(
        &mut self,
        n_iters: usize,
        d: &[f64],
        grid: &Grid,
        g: f64,
        r_drag: f64,
        dt: f64,
    ) -> FourDVarSummary {
        let nt = grid.nt();
        for _ in 0..n_iters {
            if self.cg_rr < 1e-24 {
                break;
            }
            let ap = self.apply_hessian(&self.cg_p, d, grid, g, r_drag, dt);
            let pap: f64 = self.cg_p.iter().zip(&ap).map(|(a, b)| a * b).sum();
            if pap <= 1e-24 {
                break;
            }
            let alpha = self.cg_rr / pap;
            for k in 0..nt {
                self.ctrl_v[k] += alpha * self.cg_p[k];
                self.cg_r[k] -= alpha * ap[k];
            }
            let rr_new: f64 = self.cg_r.iter().map(|v| v * v).sum();
            let beta = rr_new / self.cg_rr.max(1e-30);
            for k in 0..nt {
                self.cg_p[k] = self.cg_r[k] + beta * self.cg_p[k];
            }
            self.cg_rr = rr_new;
            self.iteration += 1;

            self.eta0_guess = apply_b_sqrt(&self.ctrl_v, grid, self.smooth_passes);
            let (j_val, _) = self.eval_cost_and_grad(&self.ctrl_v, d, grid, g, r_drag, dt);
            self.cost_j = j_val;
            self.cost_history.push(j_val);
        }
        self.summary(grid)
    }

    pub fn compute_init_rmse(&self, grid: &Grid) -> f64 {
        let mut s2 = 0.0;
        let mut cnt = 0usize;
        for k in 0..grid.nt() {
            if grid.mask_t[k] != 0 {
                let diff = self.eta0_guess[k] - self.eta0_true[k];
                s2 += diff * diff;
                cnt += 1;
            }
        }
        (s2 / cnt.max(1) as f64).sqrt()
    }

    pub fn summary(&self, grid: &Grid) -> FourDVarSummary {
        let rmse_init = self.compute_init_rmse(grid);
        let cost_red = if self.initial_cost_j > 1e-18 {
            ((self.initial_cost_j - self.cost_j) / self.initial_cost_j) * 100.0
        } else {
            0.0
        };
        let init_red = if self.rmse_init_initial > 1e-18 {
            ((self.rmse_init_initial - rmse_init) / self.rmse_init_initial) * 100.0
        } else {
            0.0
        };
        FourDVarSummary {
            iteration: self.iteration,
            cost_j: self.cost_j,
            initial_cost_j: self.initial_cost_j,
            cost_reduction_pct: cost_red,
            grad_norm: self.cg_rr.sqrt(),
            rmse_init,
            rmse_init_initial: self.rmse_init_initial,
            init_reduction_pct: init_red,
            n_obs_sites: self.obs_indices.len(),
            window_steps: self.window_steps,
            cost_history: self.cost_history.clone(),
        }
    }
}
