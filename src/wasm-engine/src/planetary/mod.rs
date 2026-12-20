//! SHEL v5.0 — Planetary Spherical GFD Engine (`Equiangular Gnomonic Cubed-Sphere`).
//!
//! Opt-in `Option<PlanetaryState>` attached to `ShelEngine` (zero allocation when disabled).
//! Provides:
//! - Exact 6-panel Equiangular Gnomonic Cubed-Sphere geometry (`grid.rs`)
//! - Vector-invariant covariant spherical SWE solver with SSP-RK3 & exact 12-edge mass conservation (`solver.rs`)
//! - Embedded Earth continents & ocean bathymetry (`earth.rs`)
//! - 7 literature-verified flagship planetary benchmarks (`presets.rs`)
//! - Global conservation telemetry (Mass, Energy, Enstrophy, Axial Angular Momentum Lz, W2 L2 error)
//!   and 36-bin meridional zonal-mean profiles (`latDeg`, `zonalMeanU`, `zonalMeanH`, `zonalMeanVort`).

pub mod baroclinic3d;
pub mod earth;
pub mod grid;
pub mod presets;
pub mod solver;

#[cfg(test)]
mod tests;

use std::f64::consts::{FRAC_PI_2, FRAC_PI_4, PI};

use serde::{Deserialize, Serialize};

use crate::config::{PlanetaryConfig, ScalarTelemetry};
use crate::planetary::grid::{xyz_to_panel_xi_eta, CubedSphereGrid, NUM_PANELS};
use crate::planetary::presets::init_planetary_preset;
use crate::planetary::solver::{evaluate_rhs, step_ssprk3, PlanetaryForcing, PlanetaryWorkspace};

/// Aggregate planetary telemetry serialized via `ShelEngine::planetary_telemetry_json()`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PlanetaryTelemetry {
    pub time: f64,
    pub step: u64,
    pub nc: usize,
    pub preset: String,
    pub radius_m: f64,
    pub omega_rad_s: f64,
    pub gravity_ms2: f64,
    pub mean_depth_m: f64,
    pub total_mass: f64,
    pub rel_mass_drift: f64,
    pub kinetic_energy: f64,
    pub potential_energy: f64,
    pub total_energy: f64,
    pub rel_energy_drift: f64,
    pub enstrophy: f64,
    pub axial_angular_momentum: f64,
    pub max_speed: f64,
    pub min_h: f64,
    pub max_h: f64,
    pub min_eta: f64,
    pub max_eta: f64,
    pub cfl: f64,
    pub ocean_fraction: f64,
    /// Williamson #2 exact relative L2 height error (`None` for non-W2 presets).
    #[serde(skip_serializing_if = "Option::is_none")]
    pub w2_l2_error: Option<f64>,
    /// 36 latitude bins (`-87.5° .. +87.5°`) for live zonal-mean meridional charts.
    pub lat_deg: Vec<f64>,
    pub zonal_mean_u: Vec<f64>,
    pub zonal_mean_h: Vec<f64>,
    pub zonal_mean_vort: Vec<f64>,
    pub heap_bytes: usize,
}

/// Complete planetary cubed-sphere solver state.
#[derive(Debug, Clone)]
pub struct PlanetaryState {
    pub cfg: PlanetaryConfig,
    pub grid: CubedSphereGrid,
    pub forcing: PlanetaryForcing,
    pub mask: Vec<u8>,
    pub hs: Vec<f64>,
    pub h_eq: Vec<f64>,
    pub h: Vec<f64>,
    pub u1: Vec<f64>,
    pub u2: Vec<f64>,
    pub q: Vec<f64>,
    pub w2_exact_h: Option<Vec<f64>>,
    pub ws: PlanetaryWorkspace,
    pub step_count: u64,
    pub sim_time: f64,
    pub initial_mass: f64,
    pub initial_energy: f64,
    pub ref_surface_h: f64,
    pub telemetry: PlanetaryTelemetry,
}

impl PlanetaryState {
    pub fn new(cfg: &PlanetaryConfig, dt: f64) -> Option<Self> {
        if !cfg.enabled || cfg.nz >= 2 {
            return None;
        }
        let nc = cfg.nc.clamp(8, 96);
        let radius = if cfg.radius_m > 0.0 {
            cfg.radius_m
        } else {
            6.371_22e6
        };
        let omega = cfg.omega_rad_s;
        let gravity = if cfg.gravity_ms2 > 0.0 {
            cfg.gravity_ms2
        } else {
            9.806_16
        };
        let mut grid = CubedSphereGrid::new(nc, radius, omega);
        let init = init_planetary_preset(cfg, &mut grid);
        let ws = PlanetaryWorkspace::new(&grid);

        let forcing = PlanetaryForcing {
            gravity,
            mean_depth_m: cfg.mean_depth_m.max(10.0),
            rayleigh_drag_s1: cfg.rayleigh_drag_s1.max(0.0),
            quadratic_drag_cd: cfg.quadratic_drag_cd.max(0.0),
            hyperdiff_coeff: cfg.hyperdiff_coeff.clamp(0.0, 0.25),
            rad_relax_tau_s: cfg.rad_relax_tau_s.max(0.0),
            enable_m2_tides: cfg.enable_m2_tides
                || cfg.preset.eq_ignore_ascii_case("earth_m2_tides"),
            tidal_ramp_s: 43_200.0, // 12-hour smooth ramp for M2 tidal potential
        };

        let mut state = Self {
            cfg: cfg.clone(),
            grid,
            forcing,
            mask: init.mask,
            hs: init.hs,
            h_eq: init.h_eq,
            h: init.h,
            u1: init.u1,
            u2: init.u2,
            q: init.q,
            w2_exact_h: init.w2_exact_h,
            ws,
            step_count: 0,
            sim_time: 0.0,
            initial_mass: 0.0,
            initial_energy: 0.0,
            ref_surface_h: 0.0,
            telemetry: PlanetaryTelemetry {
                time: 0.0,
                step: 0,
                nc,
                preset: cfg.preset.clone(),
                radius_m: radius,
                omega_rad_s: omega,
                gravity_ms2: gravity,
                mean_depth_m: cfg.mean_depth_m,
                total_mass: 0.0,
                rel_mass_drift: 0.0,
                kinetic_energy: 0.0,
                potential_energy: 0.0,
                total_energy: 0.0,
                rel_energy_drift: 0.0,
                enstrophy: 0.0,
                axial_angular_momentum: 0.0,
                max_speed: 0.0,
                min_h: 0.0,
                max_h: 0.0,
                min_eta: 0.0,
                max_eta: 0.0,
                cfl: 0.0,
                ocean_fraction: 1.0,
                w2_l2_error: None,
                lat_deg: Vec::new(),
                zonal_mean_u: Vec::new(),
                zonal_mean_h: Vec::new(),
                zonal_mean_vort: Vec::new(),
                heap_bytes: 0,
            },
        };

        // Evaluate initial vorticity & contravariant velocities once for initial diagnostics
        evaluate_rhs(
            &state.grid,
            &state.forcing,
            &state.mask,
            &state.hs,
            &state.h_eq,
            &mut state.h,
            &mut state.u1,
            &mut state.u2,
            &mut state.q,
            0.0,
            &mut state.ws,
        );

        // Compute initial area-weighted mean free-surface elevation H_ref = mean(h + hs)
        let (mass0, ref_h, e0) = state.compute_initial_invariants();
        state.initial_mass = mass0;
        state.ref_surface_h = ref_h;
        state.initial_energy = e0;
        state.recompute_telemetry(dt);
        Some(state)
    }

    fn compute_initial_invariants(&self) -> (f64, f64, f64) {
        let nc = self.grid.nc;
        let g = self.forcing.gravity;
        let mut mass = 0.0;
        let mut area_oc = 0.0;
        let mut sum_hh = 0.0;
        let mut ke = 0.0;
        let mut pe = 0.0;
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let area = self.grid.cell_area[idx];
                    let hi = self.h[idx];
                    let hh = hi + self.hs[idx];
                    mass += hi * area;
                    area_oc += area;
                    sum_hh += hh * area;
                    let (uc1, uc2) = self.grid.cov_to_con(idx, self.u1[idx], self.u2[idx]);
                    let v2 = (self.u1[idx] * uc1 + self.u2[idx] * uc2).max(0.0);
                    ke += 0.5 * hi * v2 * area;
                    pe += 0.5 * g * (hh * hh - self.hs[idx] * self.hs[idx]) * area;
                }
            }
        }
        let ref_h = if area_oc > 0.0 {
            sum_hh / area_oc
        } else {
            self.cfg.mean_depth_m
        };
        (mass, ref_h, ke + pe)
    }

    /// Advance planetary state by `n_steps` of size `dt` [s].
    pub fn step_n(&mut self, n_steps: usize, dt: f64) {
        for _ in 0..n_steps {
            step_ssprk3(
                &self.grid,
                &self.forcing,
                &self.mask,
                &self.hs,
                &self.h_eq,
                &mut self.h,
                &mut self.u1,
                &mut self.u2,
                &mut self.q,
                self.sim_time,
                dt,
                &mut self.ws,
            );
            self.step_count += 1;
            self.sim_time = (self.step_count as f64) * dt;
        }
        // Refresh halo & diagnostic vorticity after final step
        evaluate_rhs(
            &self.grid,
            &self.forcing,
            &self.mask,
            &self.hs,
            &self.h_eq,
            &mut self.h,
            &mut self.u1,
            &mut self.u2,
            &mut self.q,
            self.sim_time,
            &mut self.ws,
        );
        self.recompute_telemetry(dt);
    }

    pub fn recompute_telemetry(&mut self, dt: f64) {
        const N_BINS: usize = 36;
        let nc = self.grid.nc;
        let g = self.forcing.gravity;
        let r = self.grid.radius;
        let omega = self.grid.omega;

        let mut mass = 0.0;
        let mut area_oc = 0.0;
        let mut ke = 0.0;
        let mut pe = 0.0;
        let mut enstrophy = 0.0;
        let mut lz = 0.0;
        let mut max_speed = 0.0_f64;
        let mut min_h = f64::INFINITY;
        let mut max_h = f64::NEG_INFINITY;
        let mut min_eta = f64::INFINITY;
        let mut max_eta = f64::NEG_INFINITY;
        let mut max_cfl = 0.0_f64;

        let mut w2_num = 0.0;
        let mut w2_den = 0.0;

        let mut bin_area = [0.0_f64; N_BINS];
        let mut bin_u = [0.0_f64; N_BINS];
        let mut bin_h = [0.0_f64; N_BINS];
        let mut bin_vort = [0.0_f64; N_BINS];

        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let area = self.grid.cell_area[idx];
                    let hi = self.h[idx];
                    let hh = hi + self.hs[idx];
                    let eta = hh - self.ref_surface_h;
                    let (uc1, uc2) = self.grid.cov_to_con(idx, self.u1[idx], self.u2[idx]);
                    let v2 = (self.u1[idx] * uc1 + self.u2[idx] * uc2).max(0.0);
                    let spd = v2.sqrt();
                    let (ue, _vn) = self.grid.cov_to_geo(idx, self.u1[idx], self.u2[idx]);
                    let zeta = self.ws.vort[idx];
                    let pv = (self.grid.coriolis[idx] + zeta) / hi.max(1.0);
                    let clat = self.grid.lat[idx].cos().max(0.0);

                    mass += hi * area;
                    area_oc += area;
                    ke += 0.5 * hi * v2 * area;
                    pe += 0.5 * g * (hh * hh - self.hs[idx] * self.hs[idx]) * area;
                    enstrophy += 0.5 * hi * pv * pv * area;
                    // Axial angular momentum L_z = integral h * R * cos(lat) * (u_east + Omega * R * cos(lat)) dA
                    lz += hi * r * clat * (ue + omega * r * clat) * area;

                    if spd > max_speed {
                        max_speed = spd;
                    }
                    if hi < min_h {
                        min_h = hi;
                    }
                    if hi > max_h {
                        max_h = hi;
                    }
                    if eta < min_eta {
                        min_eta = eta;
                    }
                    if eta > max_eta {
                        max_eta = eta;
                    }

                    let c_grav = (g * hi.max(1.0)).sqrt();
                    let dx_loc = (1.0 / self.grid.g_inv11[idx].sqrt()) * self.grid.dxi;
                    let cfl_loc = (spd + c_grav) * dt / dx_loc;
                    if cfl_loc > max_cfl {
                        max_cfl = cfl_loc;
                    }

                    if let Some(ref exact) = self.w2_exact_h {
                        let diff = hi - exact[idx];
                        w2_num += diff * diff * area;
                        w2_den += exact[idx] * exact[idx] * area;
                    }

                    let lat_deg = self.grid.lat[idx].to_degrees();
                    let b = (((lat_deg + 90.0) / 180.0) * (N_BINS as f64))
                        .floor()
                        .clamp(0.0, (N_BINS - 1) as f64) as usize;
                    bin_area[b] += area;
                    bin_u[b] += ue * area;
                    bin_h[b] += eta * area;
                    bin_vort[b] += zeta * area;
                }
            }
        }

        let te = ke + pe;
        let rel_mass_drift = if self.initial_mass > 0.0 {
            (mass - self.initial_mass).abs() / self.initial_mass
        } else {
            0.0
        };
        let rel_energy_drift = if self.initial_energy.abs() > 0.0 {
            (te - self.initial_energy).abs() / self.initial_energy.abs()
        } else {
            0.0
        };
        let w2_l2_error = if w2_den > 0.0 {
            Some((w2_num / w2_den).sqrt())
        } else {
            None
        };

        let mut lat_deg = Vec::with_capacity(N_BINS);
        let mut zonal_mean_u = Vec::with_capacity(N_BINS);
        let mut zonal_mean_h = Vec::with_capacity(N_BINS);
        let mut zonal_mean_vort = Vec::with_capacity(N_BINS);
        let dlat = 180.0 / (N_BINS as f64);
        for b in 0..N_BINS {
            lat_deg.push(-90.0 + (b as f64 + 0.5) * dlat);
            if bin_area[b] > 0.0 {
                zonal_mean_u.push(bin_u[b] / bin_area[b]);
                zonal_mean_h.push(bin_h[b] / bin_area[b]);
                zonal_mean_vort.push(bin_vort[b] / bin_area[b]);
            } else {
                zonal_mean_u.push(0.0);
                zonal_mean_h.push(0.0);
                zonal_mean_vort.push(0.0);
            }
        }

        self.telemetry = PlanetaryTelemetry {
            time: self.sim_time,
            step: self.step_count,
            nc,
            preset: self.cfg.preset.clone(),
            radius_m: r,
            omega_rad_s: omega,
            gravity_ms2: g,
            mean_depth_m: self.cfg.mean_depth_m,
            total_mass: mass,
            rel_mass_drift,
            kinetic_energy: ke,
            potential_energy: pe,
            total_energy: te,
            rel_energy_drift,
            enstrophy,
            axial_angular_momentum: lz,
            max_speed,
            min_h: if min_h.is_finite() { min_h } else { 0.0 },
            max_h: if max_h.is_finite() { max_h } else { 0.0 },
            min_eta: if min_eta.is_finite() { min_eta } else { 0.0 },
            max_eta: if max_eta.is_finite() { max_eta } else { 0.0 },
            cfl: max_cfl,
            ocean_fraction: area_oc / self.grid.total_sphere_area.max(1.0),
            w2_l2_error,
            lat_deg,
            zonal_mean_u,
            zonal_mean_h,
            zonal_mean_vort,
            heap_bytes: self.heap_bytes(),
        };
    }

    /// Populate SHEL's standard `ScalarTelemetry` so existing TimeSeriesDashboard charts work seamlessly.
    pub fn to_scalar_telemetry(&self) -> ScalarTelemetry {
        let t = &self.telemetry;
        ScalarTelemetry {
            step: t.step,
            time: t.time,
            volume: t.total_mass - self.initial_mass,
            total_volume: t.total_mass,
            kinetic_energy: t.kinetic_energy,
            potential_energy: t.potential_energy,
            total_energy: t.total_energy,
            enstrophy: t.enstrophy,
            sq_strain: 0.0,
            okubo_weiss: 0.0,
            momentum_u: t.axial_angular_momentum,
            momentum_v: t.w2_l2_error.unwrap_or(0.0),
            max_eta: t.max_eta,
            min_eta: t.min_eta,
            max_speed: t.max_speed,
            cfl: t.cfl,
            wet_cell_fraction: t.ocean_fraction,
            tracer_mass: 0.0,
        }
    }

    /// Evaluate scalar value for a planetary field ID at padded cell index `idx`.
    /// Field IDs: `0=h`, `1=eta`, `2=u_east`, `3=v_north`, `4=speed`, `5=vorticity`, `6=pv`, `7=topo`, `8=tracer`, `9=mask`.
    #[inline]
    pub fn sample_cell_field(&self, field_id: u32, idx: usize) -> f64 {
        if field_id == 9 {
            return self.mask[idx] as f64;
        }
        if field_id == 7 {
            return self.hs[idx];
        }
        if self.mask[idx] == 0 {
            return f64::NAN;
        }
        match field_id {
            0 => self.h[idx],
            1 => self.h[idx] + self.hs[idx] - self.ref_surface_h,
            2 => self.grid.cov_to_geo(idx, self.u1[idx], self.u2[idx]).0,
            3 => self.grid.cov_to_geo(idx, self.u1[idx], self.u2[idx]).1,
            4 => {
                let (uc1, uc2) = self.grid.cov_to_con(idx, self.u1[idx], self.u2[idx]);
                (self.u1[idx] * uc1 + self.u2[idx] * uc2).max(0.0).sqrt()
            }
            5 => self.ws.vort[idx],
            6 => (self.grid.coriolis[idx] + self.ws.vort[idx]) / self.h[idx].max(1.0),
            8 => self.q[idx],
            _ => self.h[idx] + self.hs[idx] - self.ref_surface_h,
        }
    }

    /// Pack native cubed-sphere field (`6 * nc * nc` floats, order `(panel, j, i)`) into `out`.
    pub fn pack_cubed_field_f32(&self, field_id: u32, out: &mut Vec<f32>) -> usize {
        let nc = self.grid.nc;
        let len = NUM_PANELS * nc * nc;
        out.resize(len, 0.0);
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    let dst = self.grid.interior_idx(p, i, j);
                    out[dst] = self.sample_cell_field(field_id, idx) as f32;
                }
            }
        }
        len
    }

    /// Project any planetary field onto a 2D equirectangular grid `[ny * nx]` (`lon in [-180°, 180°]`,
    /// `lat in [-90°, 90°]`) so the existing 2D WebGL2 `Map2DViewport` renders global maps live!
    pub fn project_equirectangular_f32(
        &self,
        core_field_id: u32,
        nx: usize,
        ny: usize,
        out: &mut [f32],
    ) {
        let planetary_id = match core_field_id {
            0 => 1,  // eta
            1 => 0,  // H -> h
            2 => 7,  // d -> topo
            3 => 2,  // u_t -> u_east
            4 => 3,  // v_t -> v_north
            5 => 4,  // speed
            6 => 5,  // curl_t -> vorticity
            11 => 6, // pv_t -> pv
            12 => 8, // tracer
            13 => 9, // wet_mask -> ocean mask
            _ => 1,
        };
        let nc = self.grid.nc;
        let dxi = self.grid.dxi;
        for iy in 0..ny {
            let lat = -FRAC_PI_2 + ((iy as f64 + 0.5) / (ny as f64)) * PI;
            let (slat, clat) = lat.sin_cos();
            let row = iy * nx;
            for ix in 0..nx {
                let lon = -PI + ((ix as f64 + 0.5) / (nx as f64)) * (2.0 * PI);
                let (slon, clon) = lon.sin_cos();
                let r = [clat * clon, clat * slon, slat];
                let (p, xi, eta) = xyz_to_panel_xi_eta(r);
                let fx = ((xi + FRAC_PI_4) / dxi - 0.5).clamp(0.0, (nc - 1) as f64);
                let fy = ((eta + FRAC_PI_4) / dxi - 0.5).clamp(0.0, (nc - 1) as f64);

                let i0 = (fx.floor() as usize).min(nc - 1);
                let j0 = (fy.floor() as usize).min(nc - 1);
                if planetary_id == 9 {
                    let idx = self.grid.idx(p, fx.round() as usize, fy.round() as usize);
                    out[row + ix] = self.mask[idx] as f32;
                    continue;
                }
                let i1 = (i0 + 1).min(nc - 1);
                let j1 = (j0 + 1).min(nc - 1);
                let tx = fx - i0 as f64;
                let ty = fy - j0 as f64;

                let idx00 = self.grid.idx(p, i0, j0);
                let idx10 = self.grid.idx(p, i1, j0);
                let idx01 = self.grid.idx(p, i0, j1);
                let idx11 = self.grid.idx(p, i1, j1);

                let v00 = self.sample_cell_field(planetary_id, idx00);
                let v10 = self.sample_cell_field(planetary_id, idx10);
                let v01 = self.sample_cell_field(planetary_id, idx01);
                let v11 = self.sample_cell_field(planetary_id, idx11);

                // Coastline-safe bilinear interpolation (ignore NaN land corners; NaN if nearest is land)
                let near_idx = self.grid.idx(
                    p,
                    fx.round().clamp(0.0, (nc - 1) as f64) as usize,
                    fy.round().clamp(0.0, (nc - 1) as f64) as usize,
                );
                if planetary_id != 7 && self.mask[near_idx] == 0 {
                    out[row + ix] = 0.0;
                    continue;
                }

                let mut sum = 0.0;
                let mut wsum = 0.0;
                for (val, w) in [
                    (v00, (1.0 - tx) * (1.0 - ty)),
                    (v10, tx * (1.0 - ty)),
                    (v01, (1.0 - tx) * ty),
                    (v11, tx * ty),
                ] {
                    if val.is_finite() {
                        sum += val * w;
                        wsum += w;
                    }
                }
                out[row + ix] = if wsum > 0.0 { (sum / wsum) as f32 } else { 0.0 };
            }
        }
    }

    pub fn heap_bytes(&self) -> usize {
        let mut bytes = self.ws.heap_bytes();
        bytes += (self.hs.capacity()
            + self.h_eq.capacity()
            + self.h.capacity()
            + self.u1.capacity()
            + self.u2.capacity()
            + self.q.capacity())
            * std::mem::size_of::<f64>();
        bytes += self.mask.capacity();
        if let Some(ref w2) = self.w2_exact_h {
            bytes += w2.capacity() * std::mem::size_of::<f64>();
        }
        bytes
    }
}
