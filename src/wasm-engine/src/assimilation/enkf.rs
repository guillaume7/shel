//! Pure-Rust Serial Ensemble Kalman Filter (EnKF) with Gaspari–Cohn (1999) compact-support
//! covariance localization and multiplicative inflation for SHEL Observing System Simulation
//! Experiments (OSSEs).
//!
//! Runs a hidden Nature Run (`truth`), an unassimilated biased forecast (`free_run`), and an
//! ensemble of `M` perturbed `ShelEngine` instances. Observing only sea-surface elevation `eta`
//! (and/or tracer `c`) at sparse virtual moorings or along a sweeping satellite altimetry swath
//! cross-variately updates `(eta, u, v, tracer)` via flow-dependent background error covariances.

use serde::{Deserialize, Serialize};

use crate::config::ScenarioConfig;
use crate::ShelEngine;

/// Observation type sampled from the Nature Run.
#[derive(Debug, Clone, Copy, Serialize, Deserialize, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum ObsVariable {
    Eta,
    Tracer,
}

/// Single virtual mooring or satellite-track observation site `(ix, iy)`.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ObsSite {
    pub ix: usize,
    pub iy: usize,
    pub var: ObsVariable,
}

/// Configuration for the EnKF OSSE.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnkfConfig {
    /// Ensemble size `M` (clamped to `4..=32`). Default: `12`.
    #[serde(default = "default_m")]
    pub ensemble_size: usize,
    /// Observation error standard deviation `sigma_obs` [m for eta, conc for tracer].
    #[serde(default = "default_sigma_obs")]
    pub obs_sigma: f64,
    /// Gaspari–Cohn half-width localization radius `c` in grid cells (support = `2*c`).
    #[serde(default = "default_loc_radius")]
    pub loc_radius_cells: f64,
    /// Multiplicative covariance inflation factor `rho >= 1.0` (e.g., `1.04`).
    #[serde(default = "default_inflation")]
    pub inflation: f64,
    /// Systematic initial bias amplitude applied to Free Run & Ensemble mean [m].
    #[serde(default = "default_bias")]
    pub initial_bias_eta: f64,
    /// Random ensemble initial perturbation amplitude [m].
    #[serde(default = "default_spread")]
    pub initial_spread_eta: f64,
    /// Spatial shift `(dx_cells, dy_cells)` of the initial bump in Free Run & Ensemble vs Truth.
    #[serde(default)]
    pub initial_shift_x_cells: isize,
    #[serde(default)]
    pub initial_shift_y_cells: isize,
    /// Enable sweeping diagonal satellite altimetry ground-track observations.
    #[serde(default)]
    pub satellite_swath: bool,
    /// Deterministic PRNG seed.
    #[serde(default = "default_seed")]
    pub seed: u64,
}

fn default_m() -> usize {
    12
}
fn default_sigma_obs() -> f64 {
    0.025
}
fn default_loc_radius() -> f64 {
    10.0
}
fn default_inflation() -> f64 {
    1.04
}
fn default_bias() -> f64 {
    -0.12
}
fn default_spread() -> f64 {
    0.15
}
fn default_seed() -> u64 {
    2026_0501
}

impl Default for EnkfConfig {
    fn default() -> Self {
        Self {
            ensemble_size: default_m(),
            obs_sigma: default_sigma_obs(),
            loc_radius_cells: default_loc_radius(),
            inflation: default_inflation(),
            initial_bias_eta: default_bias(),
            initial_spread_eta: default_spread(),
            initial_shift_x_cells: 4,
            initial_shift_y_cells: -3,
            satellite_swath: false,
            seed: default_seed(),
        }
    }
}

/// Live EnKF diagnostic metrics serialized to JSON for UI charts.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct EnkfTelemetry {
    pub step: u64,
    pub time: f64,
    pub ensemble_size: usize,
    pub assimilation_count: u64,
    pub obs_count: usize,
    pub rmse_free_eta: f64,
    pub rmse_enkf_eta: f64,
    pub spread_enkf_eta: f64,
    pub rmse_free_u: f64,
    pub rmse_enkf_u: f64,
    pub error_reduction_pct: f64,
    pub innovation_rms: f64,
    pub satellite_track_col: usize,
}

/// Gaspari & Cohn (1999) 5th-order piecewise-rational compact-support localization function.
/// Returns `1.0` at `dist = 0`, decays smoothly to `0.0` at `dist >= 2 * c`.
#[inline]
pub fn gaspari_cohn(dist: f64, c: f64) -> f64 {
    if c <= 0.0 {
        return 1.0;
    }
    let z = dist.abs() / c;
    if z >= 2.0 {
        0.0
    } else if z <= 1.0 {
        let z2 = z * z;
        let z3 = z2 * z;
        let z4 = z2 * z2;
        let z5 = z4 * z;
        (-0.25 * z5 + 0.5 * z4 + 0.625 * z3 - (5.0 / 3.0) * z2 + 1.0).max(0.0)
    } else {
        let z2 = z * z;
        let z3 = z2 * z;
        let z4 = z2 * z2;
        let z5 = z4 * z;
        ((1.0 / 12.0) * z5 - 0.5 * z4 + 0.625 * z3 + (5.0 / 3.0) * z2 - 5.0 * z + 4.0
            - (2.0 / 3.0) / z)
            .max(0.0)
    }
}

/// Fast deterministic SplitMix64 + Box–Muller Gaussian PRNG (reproducible across native & WASM).
#[derive(Debug, Clone)]
struct Rng64 {
    state: u64,
}

impl Rng64 {
    fn new(seed: u64) -> Self {
        Self {
            state: seed.wrapping_add(0x9E37_79B9_7F4A_7C15),
        }
    }

    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    #[inline]
    fn next_uniform(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64 + 0.5) * (1.0 / ((1u64 << 53) as f64))
    }

    #[inline]
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_uniform().max(1e-15);
        let u2 = self.next_uniform();
        (-2.0 * u1.ln()).sqrt() * (std::f64::consts::TAU * u2).cos()
    }
}

/// Complete EnKF OSSE Lab state.
pub struct EnkfSystem {
    pub cfg: EnkfConfig,
    pub nx: usize,
    pub ny: usize,
    pub truth: ShelEngine,
    pub free_run: ShelEngine,
    pub ensemble: Vec<ShelEngine>,
    pub obs_sites: Vec<ObsSite>,
    pub assimilation_count: u64,
    pub last_innovation_rms: f64,
    pub sat_track_col: usize,
    rng: Rng64,
    // Precomputed ensemble mean & spread buffers (`len = nx * ny`)
    pub mean_eta: Vec<f64>,
    pub spread_eta: Vec<f64>,
    pub mean_u: Vec<f64>,
    pub mean_v: Vec<f64>,
    pub mean_tracer: Vec<f64>,
}

impl EnkfSystem {
    pub fn new(base_scenario: &ScenarioConfig, enkf_cfg: EnkfConfig) -> Self {
        let m = enkf_cfg.ensemble_size.clamp(4, 32);
        let mut cfg_clean = base_scenario.clone();
        // Ensure standard 2D SWE mode for fast ensemble execution
        cfg_clean.stage2 = None;
        cfg_clean.planetary = None;
        cfg_clean.two_layer = None;

        let truth = ShelEngine::from_config(cfg_clean.clone());
        let nx = truth.nx();
        let ny = truth.ny();
        let nt = nx * ny;
        let nu = truth.u_slice().len();
        let nv = truth.v_slice().len();
        let mut rng = Rng64::new(enkf_cfg.seed);

        // Build shifted + biased initial state for the Free Run (representing an imperfect forecast model IC)
        let (biased_eta, biased_u, biased_v) = build_shifted_biased_ic(
            &truth,
            enkf_cfg.initial_shift_x_cells,
            enkf_cfg.initial_shift_y_cells,
            enkf_cfg.initial_bias_eta,
        );
        let mut free_run = ShelEngine::from_config(cfg_clean.clone());
        free_run.set_initial_fields(&biased_eta, &biased_u, &biased_v, Some(truth.tracer_slice()));

        // Build M ensemble members with smooth random multi-scale Gaussian perturbations around the biased IC
        let mut ensemble = Vec::with_capacity(m);
        for _ in 0..m {
            let mut mem = ShelEngine::from_config(cfg_clean.clone());
            let mut m_eta = biased_eta.clone();
            let mut m_u = biased_u.clone();
            let mut m_v = biased_v.clone();

            // Add 3 smooth random Gaussian lobes per member (flow-balanced, zero grid-scale shock)
            let amp = enkf_cfg.initial_spread_eta;
            if amp > 0.0 {
                let sigma_cells = (nx.min(ny) as f64 * 0.14).max(3.0);
                let inv_2s2 = 1.0 / (2.0 * sigma_cells * sigma_cells);
                for _lobe in 0..4 {
                    let cx = rng.next_uniform() * (nx as f64);
                    let cy = rng.next_uniform() * (ny as f64);
                    let a = amp * 0.55 * rng.next_normal();
                    for j in 0..ny {
                        let dy = j as f64 - cy;
                        for i in 0..nx {
                            let idx = j * nx + i;
                            if truth.mask_t_slice()[idx] == 0 {
                                continue;
                            }
                            let dx = i as f64 - cx;
                            m_eta[idx] += a * (-(dx * dx + dy * dy) * inv_2s2).exp();
                        }
                    }
                }
                // Wave-consistent velocity perturbation scaled by `sqrt(g / H)` (no artificial geostrophic blow-up)
                let h0 = cfg_clean.bathymetry.params.get("depth0").copied().unwrap_or(100.0).max(1.0);
                let wave_scale = 0.25 * (cfg_clean.physics.gravity / h0).sqrt();
                for j in 1..(ny - 1) {
                    for i in 1..(nx - 1) {
                        let idx_u = j * (nx + 1) + i;
                        let idx_v = j * nx + i;
                        if idx_u < nu {
                            let deta_x = (m_eta[j * nx + i] - biased_eta[j * nx + i])
                                - (m_eta[j * nx + i - 1] - biased_eta[j * nx + i - 1]);
                            m_u[idx_u] -= wave_scale * deta_x;
                        }
                        if idx_v < nv {
                            let deta_y = (m_eta[j * nx + i] - biased_eta[j * nx + i])
                                - (m_eta[(j - 1) * nx + i] - biased_eta[(j - 1) * nx + i]);
                            m_v[idx_v] -= wave_scale * deta_y;
                        }
                    }
                }
            }
            mem.set_initial_fields(&m_eta, &m_u, &m_v, Some(truth.tracer_slice()));
            ensemble.push(mem);
        }

        // Default 5 well-spaced virtual mooring buoys across the basin
        let obs_sites = vec![
            ObsSite { ix: nx / 4, iy: ny / 4, var: ObsVariable::Eta },
            ObsSite { ix: (3 * nx) / 4, iy: ny / 4, var: ObsVariable::Eta },
            ObsSite { ix: nx / 2, iy: ny / 2, var: ObsVariable::Eta },
            ObsSite { ix: nx / 4, iy: (3 * ny) / 4, var: ObsVariable::Eta },
            ObsSite { ix: (3 * nx) / 4, iy: (3 * ny) / 4, var: ObsVariable::Eta },
        ];

        let mut sys = Self {
            cfg: enkf_cfg,
            nx,
            ny,
            truth,
            free_run,
            ensemble,
            obs_sites,
            assimilation_count: 0,
            last_innovation_rms: 0.0,
            sat_track_col: nx / 6,
            rng,
            mean_eta: vec![0.0; nt],
            spread_eta: vec![0.0; nt],
            mean_u: vec![0.0; nu],
            mean_v: vec![0.0; nv],
            mean_tracer: vec![0.0; nt],
        };
        sys.recompute_ensemble_stats();
        sys
    }

    /// Advance Truth, Free Run, and all `M` ensemble members by `n_steps`.
    pub fn step_n(&mut self, n_steps: u32) -> bool {
        let mut ok = self.truth.step_n(n_steps);
        ok &= self.free_run.step_n(n_steps);
        for mem in &mut self.ensemble {
            ok &= mem.step_n(n_steps);
        }
        self.truth.compute_diagnostics();
        self.free_run.compute_diagnostics();
        for mem in &mut self.ensemble {
            mem.compute_diagnostics();
        }
        self.recompute_ensemble_stats();
        ok
    }

    /// Perform one complete Serial Stochastic EnKF assimilation cycle using all active mooring
    /// sites (plus the sweeping satellite altimetry swath when enabled).
    pub fn assimilate_now(&mut self) {
        let m = self.ensemble.len();
        if m < 2 {
            return;
        }
        let nx = self.nx;
        let ny = self.ny;
        let nt = nx * ny;
        let nu = self.mean_u.len();
        let nv = self.mean_v.len();

        // Collect all active observation sites for this cycle
        let mut active_obs = self.obs_sites.clone();
        if self.cfg.satellite_swath {
            // Sweeping diagonal altimetry ground-track (8 evenly spaced samples along the swath)
            let col0 = self.sat_track_col;
            for k in 0..8 {
                let iy = ((k * ny) / 8 + ny / 16).min(ny - 1);
                let ix = (col0 + k * 2) % nx;
                if self.truth.mask_t_slice()[iy * nx + ix] != 0 {
                    active_obs.push(ObsSite {
                        ix,
                        iy,
                        var: ObsVariable::Eta,
                    });
                }
            }
            self.sat_track_col = (self.sat_track_col + 5) % nx;
        }
        if active_obs.is_empty() {
            return;
        }

        // 1. Multiplicative prior covariance inflation around ensemble mean
        let rho = self.cfg.inflation.clamp(1.0, 1.35);
        if rho > 1.0001 {
            self.recompute_ensemble_stats();
            for mem in &mut self.ensemble {
                let mut e = mem.eta_slice().to_vec();
                let mut u = mem.u_slice().to_vec();
                let mut v = mem.v_slice().to_vec();
                let mut tr = mem.tracer_slice().to_vec();
                for k in 0..nt {
                    e[k] = self.mean_eta[k] + rho * (e[k] - self.mean_eta[k]);
                    tr[k] = self.mean_tracer[k] + rho * (tr[k] - self.mean_tracer[k]);
                }
                for k in 0..nu {
                    u[k] = self.mean_u[k] + rho * (u[k] - self.mean_u[k]);
                }
                for k in 0..nv {
                    v[k] = self.mean_v[k] + rho * (v[k] - self.mean_v[k]);
                }
                mem.apply_assimilation_state(&e, &u, &v, &tr);
            }
        }

        // 2. Serial observation-by-observation Stochastic EnKF update with Gaspari–Cohn localization
        let r_obs = (self.cfg.obs_sigma.max(1e-5)).powi(2);
        let sigma_obs = self.cfg.obs_sigma.max(1e-5);
        let loc_c = self.cfg.loc_radius_cells.max(2.0);
        let inv_m = 1.0 / (m as f64);
        let inv_m1 = 1.0 / ((m - 1) as f64);

        let mut innov_sq_sum = 0.0;
        let mut innov_cnt = 0usize;

        // Extract working copies of all member states for fast inner-loop updates
        let mut ens_eta: Vec<Vec<f64>> = self.ensemble.iter().map(|e| e.eta_slice().to_vec()).collect();
        let mut ens_u: Vec<Vec<f64>> = self.ensemble.iter().map(|e| e.u_slice().to_vec()).collect();
        let mut ens_v: Vec<Vec<f64>> = self.ensemble.iter().map(|e| e.v_slice().to_vec()).collect();
        let mut ens_tr: Vec<Vec<f64>> = self.ensemble.iter().map(|e| e.tracer_slice().to_vec()).collect();
        let mask_t = self.truth.mask_t_slice().to_vec();

        let mut h_ens = vec![0.0; m];
        let mut y_pert = vec![0.0; m];

        for site in &active_obs {
            let ox = site.ix.min(nx - 1);
            let oy = site.iy.min(ny - 1);
            let oidx = oy * nx + ox;
            if mask_t[oidx] == 0 {
                continue;
            }

            // Sample noisy observation y_obs = H(x_truth) + N(0, sigma_obs)
            let y_true = match site.var {
                ObsVariable::Eta => self.truth.eta_slice()[oidx],
                ObsVariable::Tracer => self.truth.tracer_slice()[oidx],
            };
            let y_obs = y_true + sigma_obs * self.rng.next_normal();

            // Ensemble observation predictions H(x_i)
            let mut h_mean = 0.0;
            for i in 0..m {
                let hi = match site.var {
                    ObsVariable::Eta => ens_eta[i][oidx],
                    ObsVariable::Tracer => ens_tr[i][oidx],
                };
                h_ens[i] = hi;
                h_mean += hi;
            }
            h_mean *= inv_m;

            // Innovation variance H P^f H^T + R
            let mut hpht = 0.0;
            for i in 0..m {
                let dh = h_ens[i] - h_mean;
                hpht += dh * dh;
            }
            hpht *= inv_m1;
            let s_innov = hpht + r_obs;
            if s_innov < 1e-24 {
                continue;
            }
            let inv_s = 1.0 / s_innov;

            let d_mean = y_obs - h_mean;
            innov_sq_sum += d_mean * d_mean;
            innov_cnt += 1;

            // Perturbed observations (Burgers et al. 1998) centered to zero mean
            let mut eps_mean = 0.0;
            for i in 0..m {
                let e = sigma_obs * self.rng.next_normal();
                y_pert[i] = e;
                eps_mean += e;
            }
            eps_mean *= inv_m;
            for i in 0..m {
                y_pert[i] = y_obs + (y_pert[i] - eps_mean) - h_ens[i];
            }

            // Bounding box within Gaspari–Cohn compact support `2 * loc_c`
            let r_sup = (2.0 * loc_c).ceil() as isize;
            let j_min = (oy as isize - r_sup).max(0) as usize;
            let j_max = (oy as isize + r_sup).min((ny - 1) as isize) as usize;
            let i_min = (ox as isize - r_sup).max(0) as usize;
            let i_max = (ox as isize + r_sup).min((nx - 1) as isize) as usize;

            // Update T-grid fields (`eta` & `tracer`)
            for j in j_min..=j_max {
                let dy = (j as f64) - (oy as f64);
                for i in i_min..=i_max {
                    let idx = j * nx + i;
                    if mask_t[idx] == 0 {
                        continue;
                    }
                    let dx = (i as f64) - (ox as f64);
                    let loc = gaspari_cohn((dx * dx + dy * dy).sqrt(), loc_c);
                    if loc <= 0.0 {
                        continue;
                    }
                    let mut mean_e = 0.0;
                    let mut mean_t = 0.0;
                    for k in 0..m {
                        mean_e += ens_eta[k][idx];
                        mean_t += ens_tr[k][idx];
                    }
                    mean_e *= inv_m;
                    mean_t *= inv_m;

                    let mut cov_e = 0.0;
                    let mut cov_t = 0.0;
                    for k in 0..m {
                        let dh = h_ens[k] - h_mean;
                        cov_e += (ens_eta[k][idx] - mean_e) * dh;
                        cov_t += (ens_tr[k][idx] - mean_t) * dh;
                    }
                    let kg_e = loc * (cov_e * inv_m1) * inv_s;
                    let kg_t = loc * (cov_t * inv_m1) * inv_s;
                    for k in 0..m {
                        ens_eta[k][idx] += kg_e * y_pert[k];
                        ens_tr[k][idx] += kg_t * y_pert[k];
                    }
                }
            }

            // Cross-variate update of unobserved C-grid velocities `(u, v)`!
            let nx_u = nx + 1;
            for j in j_min..=j_max {
                let dy = (j as f64) - (oy as f64);
                for i in i_min..=(i_max + 1).min(nx) {
                    let uidx = j * nx_u + i;
                    if uidx >= nu {
                        continue;
                    }
                    let dx = (i as f64 - 0.5) - (ox as f64);
                    let loc = gaspari_cohn((dx * dx + dy * dy).sqrt(), loc_c);
                    if loc <= 0.0 {
                        continue;
                    }
                    let mut mu = 0.0;
                    for k in 0..m {
                        mu += ens_u[k][uidx];
                    }
                    mu *= inv_m;
                    let mut cov_u = 0.0;
                    for k in 0..m {
                        cov_u += (ens_u[k][uidx] - mu) * (h_ens[k] - h_mean);
                    }
                    let kg_u = loc * (cov_u * inv_m1) * inv_s;
                    for k in 0..m {
                        ens_u[k][uidx] += kg_u * y_pert[k];
                    }
                }
            }

            for j in j_min..=(j_max + 1).min(ny) {
                let dy = (j as f64 - 0.5) - (oy as f64);
                for i in i_min..=i_max {
                    let vidx = j * nx + i;
                    if vidx >= nv {
                        continue;
                    }
                    let dx = (i as f64) - (ox as f64);
                    let loc = gaspari_cohn((dx * dx + dy * dy).sqrt(), loc_c);
                    if loc <= 0.0 {
                        continue;
                    }
                    let mut mv = 0.0;
                    for k in 0..m {
                        mv += ens_v[k][vidx];
                    }
                    mv *= inv_m;
                    let mut cov_v = 0.0;
                    for k in 0..m {
                        cov_v += (ens_v[k][vidx] - mv) * (h_ens[k] - h_mean);
                    }
                    let kg_v = loc * (cov_v * inv_m1) * inv_s;
                    for k in 0..m {
                        ens_v[k][vidx] += kg_v * y_pert[k];
                    }
                }
            }
        }

        // Write updated posterior states back into every ShelEngine member & refresh leapfrog history
        for k in 0..m {
            self.ensemble[k].apply_assimilation_state(
                &ens_eta[k],
                &ens_u[k],
                &ens_v[k],
                &ens_tr[k],
            );
            self.ensemble[k].compute_diagnostics();
        }

        self.assimilation_count += 1;
        self.last_innovation_rms = if innov_cnt > 0 {
            (innov_sq_sum / (innov_cnt as f64)).sqrt()
        } else {
            0.0
        };
        self.recompute_ensemble_stats();
    }

    pub fn recompute_ensemble_stats(&mut self) {
        let m = self.ensemble.len();
        if m == 0 {
            return;
        }
        let inv_m = 1.0 / (m as f64);
        let inv_m1 = if m > 1 { 1.0 / ((m - 1) as f64) } else { 1.0 };
        let nt = self.mean_eta.len();
        let nu = self.mean_u.len();
        let nv = self.mean_v.len();

        self.mean_eta.fill(0.0);
        self.mean_tracer.fill(0.0);
        self.mean_u.fill(0.0);
        self.mean_v.fill(0.0);

        for mem in &self.ensemble {
            let e = mem.eta_slice();
            let tr = mem.tracer_slice();
            let u = mem.u_slice();
            let v = mem.v_slice();
            for k in 0..nt {
                self.mean_eta[k] += e[k] * inv_m;
                self.mean_tracer[k] += tr[k] * inv_m;
            }
            for k in 0..nu {
                self.mean_u[k] += u[k] * inv_m;
            }
            for k in 0..nv {
                self.mean_v[k] += v[k] * inv_m;
            }
        }

        self.spread_eta.fill(0.0);
        for mem in &self.ensemble {
            let e = mem.eta_slice();
            for k in 0..nt {
                let d = e[k] - self.mean_eta[k];
                self.spread_eta[k] += d * d * inv_m1;
            }
        }
        for s in &mut self.spread_eta {
            *s = s.sqrt();
        }
    }

    pub fn telemetry(&self) -> EnkfTelemetry {
        let mask = self.truth.mask_t_slice();
        let t_eta = self.truth.eta_slice();
        let f_eta = self.free_run.eta_slice();
        let t_u = self.truth.u_slice();
        let f_u = self.free_run.u_slice();

        let mut se_free = 0.0;
        let mut se_enkf = 0.0;
        let mut var_spread = 0.0;
        let mut n_wet = 0usize;
        for k in 0..t_eta.len() {
            if mask[k] == 0 {
                continue;
            }
            n_wet += 1;
            let df = f_eta[k] - t_eta[k];
            let de = self.mean_eta[k] - t_eta[k];
            se_free += df * df;
            se_enkf += de * de;
            var_spread += self.spread_eta[k] * self.spread_eta[k];
        }
        let inv_n = 1.0 / (n_wet.max(1) as f64);
        let rmse_free_eta = (se_free * inv_n).sqrt();
        let rmse_enkf_eta = (se_enkf * inv_n).sqrt();
        let spread_enkf_eta = (var_spread * inv_n).sqrt();

        let mut su_free = 0.0;
        let mut su_enkf = 0.0;
        for k in 0..t_u.len() {
            let df = f_u[k] - t_u[k];
            let de = self.mean_u[k] - t_u[k];
            su_free += df * df;
            su_enkf += de * de;
        }
        let inv_nu = 1.0 / (t_u.len().max(1) as f64);
        let rmse_free_u = (su_free * inv_nu).sqrt();
        let rmse_enkf_u = (su_enkf * inv_nu).sqrt();

        let error_reduction_pct = if rmse_free_eta > 1e-12 {
            ((rmse_free_eta - rmse_enkf_eta) / rmse_free_eta) * 100.0
        } else {
            0.0
        };

        EnkfTelemetry {
            step: self.truth.step_count(),
            time: self.truth.sim_time(),
            ensemble_size: self.ensemble.len(),
            assimilation_count: self.assimilation_count,
            obs_count: self.obs_sites.len() + if self.cfg.satellite_swath { 8 } else { 0 },
            rmse_free_eta,
            rmse_enkf_eta,
            spread_enkf_eta,
            rmse_free_u,
            rmse_enkf_u,
            error_reduction_pct,
            innovation_rms: self.last_innovation_rms,
            satellite_track_col: self.sat_track_col,
        }
    }
}

/// Shift the initial elevation/velocity by `(sx, sy)` cells and add a bias to create an imperfect forecast IC.
fn build_shifted_biased_ic(
    truth: &ShelEngine,
    sx: isize,
    sy: isize,
    bias_eta: f64,
) -> (Vec<f64>, Vec<f64>, Vec<f64>) {
    let nx = truth.nx();
    let ny = truth.ny();
    let mask = truth.mask_t_slice();
    let te = truth.eta_slice();
    let tu = truth.u_slice();
    let tv = truth.v_slice();

    let mut e = vec![0.0; nx * ny];
    for j in 0..ny {
        for i in 0..nx {
            let idx = j * nx + i;
            if mask[idx] == 0 {
                continue;
            }
            let si = (i as isize - sx).clamp(0, (nx - 1) as isize) as usize;
            let sj = (j as isize - sy).clamp(0, (ny - 1) as isize) as usize;
            e[idx] = te[sj * nx + si] + bias_eta;
        }
    }
    let mut u = vec![0.0; tu.len()];
    let nx_u = nx + 1;
    for j in 0..ny {
        for i in 0..nx_u {
            let si = (i as isize - sx).clamp(0, (nx_u - 1) as isize) as usize;
            let sj = (j as isize - sy).clamp(0, (ny - 1) as isize) as usize;
            u[j * nx_u + i] = tu[sj * nx_u + si];
        }
    }
    let mut v = vec![0.0; tv.len()];
    for j in 0..=ny {
        for i in 0..nx {
            let si = (i as isize - sx).clamp(0, (nx - 1) as isize) as usize;
            let sj = (j as isize - sy).clamp(0, ny as isize) as usize;
            v[j * nx + i] = tv[sj * nx + si];
        }
    }
    (e, u, v)
}
