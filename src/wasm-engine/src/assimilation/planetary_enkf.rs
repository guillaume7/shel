//! SHEL v5.2 — Planetary Globe EnKF with Polar-Orbiting Satellite Altimetry Swath
//! and Exact Great-Circle Geodesic Gaspari–Cohn Localization.
//!
//! Runs a lightweight global spherical Rossby–Haurwitz + zonal-jet wave system on a
//! `36 × 18` (`10°`) spherical grid (`648` cells) with `N` parallel ensemble members,
//! a polar-orbiting SWOT/Jason-style satellite altimeter ground track, and geodesic
//! distance localization `d_geo = acos(r_i · r_j)` so the entire global EnKF runs at
//! 60 FPS purely in CPU/WASM (no GPU required!).

use std::f64::consts::PI;

use serde::Serialize;

use crate::assimilation::enkf::gaspari_cohn;

#[derive(Debug, Clone, Serialize)]
#[serde(rename_all = "camelCase")]
pub struct PlanetaryEnkfTelemetry {
    pub step: u64,
    pub nlon: usize,
    pub nlat: usize,
    pub n_members: usize,
    pub loc_deg: f64,
    pub inflation: f64,
    pub obs_sigma: f64,
    pub sat_lon_deg: f64,
    pub sat_lat_deg: f64,
    pub swath_lons_deg: Vec<f64>,
    pub swath_lats_deg: Vec<f64>,
    pub free_rmse: f64,
    pub enkf_rmse: f64,
    pub spread_rms: f64,
    pub reduction_pct: f64,
    pub assimilation_cycles: u64,
}

struct XorShift64(u64);

impl XorShift64 {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn next_f64(&mut self) -> f64 {
        ((self.next_u64() >> 11) as f64) * (1.0 / ((1u64 << 53) as f64))
    }
    fn next_normal(&mut self) -> f64 {
        let u1 = self.next_f64().max(1e-12);
        let u2 = self.next_f64();
        (-2.0 * u1.ln()).sqrt() * (2.0 * PI * u2).cos()
    }
}

pub struct PlanetaryEnkfSystem {
    pub nlon: usize,
    pub nlat: usize,
    pub n_members: usize,
    pub loc_deg: f64,
    pub inflation: f64,
    pub obs_sigma: f64,
    pub step: u64,
    pub assimilation_cycles: u64,

    /// Precomputed cell coordinates
    lon_rad: Vec<f64>,
    lat_rad: Vec<f64>,
    xyz: Vec<[f64; 3]>,

    /// State vectors (`len = nlon * nlat`): spherical sea-surface height / geopotential anomaly
    pub truth: Vec<f64>,
    pub free_run: Vec<f64>,
    pub ensemble: Vec<Vec<f64>>,
    pub mean: Vec<f64>,
    pub spread: Vec<f64>,

    /// Satellite orbital phase (rad) & active swath cells
    orbit_phase: f64,
    asc_node_lon: f64,
    swath_indices: Vec<usize>,
    rng: XorShift64,
}

impl PlanetaryEnkfSystem {
    pub fn new(n_members: usize, loc_deg: f64, inflation: f64, obs_sigma: f64) -> Self {
        let nlon = 36;
        let nlat = 18;
        let n = nlon * nlat;
        let n_ens = n_members.clamp(8, 32);

        let mut lon_rad = Vec::with_capacity(n);
        let mut lat_rad = Vec::with_capacity(n);
        let mut xyz = Vec::with_capacity(n);
        for j in 0..nlat {
            let lat = -0.5 * PI + ((j as f64) + 0.5) * (PI / (nlat as f64));
            let clat = lat.cos();
            let slat = lat.sin();
            for i in 0..nlon {
                let lon = -PI + ((i as f64) + 0.5) * (2.0 * PI / (nlon as f64));
                lon_rad.push(lon);
                lat_rad.push(lat);
                xyz.push([clat * lon.cos(), clat * lon.sin(), slat]);
            }
        }

        // Initial Truth: Rossby–Haurwitz wavenumber m=4 + mid-latitude baroclinic wave m=2
        let mut truth = vec![0.0; n];
        let mut free_run = vec![0.0; n];
        for k in 0..n {
            let lon = lon_rad[k];
            let lat = lat_rad[k];
            let c2 = lat.cos().powi(2);
            let c4 = c2 * c2;
            let s = lat.sin();
            truth[k] = 0.85 * c4 * s * (4.0 * lon).cos()
                + 0.45 * c2 * (2.0 * lon - 0.6).sin()
                + 0.25 * c2 * s * (3.0 * lon + 1.1).cos();
            // Biased Free Run: phase-shifted by 32° longitude and amplitude-miscalibrated
            let lon_b = lon + 0.56;
            free_run[k] = 0.65 * c4 * s * (4.0 * lon_b).cos()
                + 0.35 * c2 * (2.0 * lon_b - 0.1).sin()
                + 0.15 * c2 * s * (3.0 * lon_b + 0.4).cos();
        }

        let mut rng = XorShift64(0x9e37_79b9_7f4a_7c15);
        let mut ensemble = Vec::with_capacity(n_ens);
        for _ in 0..n_ens {
            // Smooth spherical-harmonic ensemble perturbations around the biased Free Run
            let p4_a = 0.32 * rng.next_normal();
            let p4_b = 0.32 * rng.next_normal();
            let p2_a = 0.26 * rng.next_normal();
            let p2_b = 0.26 * rng.next_normal();
            let p3_a = 0.20 * rng.next_normal();
            let p3_b = 0.20 * rng.next_normal();
            let p1_a = 0.14 * rng.next_normal();
            let mut mem = vec![0.0; n];
            for k in 0..n {
                let lon = lon_rad[k];
                let lat = lat_rad[k];
                let c2 = lat.cos().powi(2);
                let c4 = c2 * c2;
                let s = lat.sin();
                mem[k] = free_run[k]
                    + c4 * s * (p4_a * (4.0 * lon).cos() + p4_b * (4.0 * lon).sin())
                    + c2 * (p2_a * (2.0 * lon).cos() + p2_b * (2.0 * lon).sin())
                    + c2 * s * (p3_a * (3.0 * lon).cos() + p3_b * (3.0 * lon).sin())
                    + c2 * p1_a * lon.cos();
            }
            ensemble.push(mem);
        }

        let mut sys = Self {
            nlon,
            nlat,
            n_members: n_ens,
            loc_deg: loc_deg.clamp(12.0, 90.0),
            inflation: inflation.clamp(1.0, 1.3),
            obs_sigma: obs_sigma.clamp(0.01, 0.25),
            step: 0,
            assimilation_cycles: 0,
            lon_rad,
            lat_rad,
            xyz,
            truth,
            free_run,
            ensemble,
            mean: vec![0.0; n],
            spread: vec![0.0; n],
            orbit_phase: 0.0,
            asc_node_lon: -0.4,
            swath_indices: Vec::new(),
            rng,
        };
        sys.recompute_stats();
        sys
    }

    /// Advance a spherical wave state by one planetary step: differential zonal advection
    /// (mid-latitude jets eastward, tropical trade winds westward) + gentle spherical diffusion.
    fn advance_field(field: &mut [f64], nlon: usize, nlat: usize, lat_rad: &[f64]) {
        let mut next = field.to_vec();
        let dlon = 2.0 * PI / (nlon as f64);
        let dt_ang = 0.045; // angular advection scale per step
        for j in 0..nlat {
            let lat = lat_rad[j * nlon];
            let s = lat.sin();
            let c = lat.cos().max(0.18);
            // Mid-latitude westerlies + equatorial easterlies (barotropic jet profile)
            let omega_zonal = 1.15 * (2.0 * s * s - 0.35) / c.sqrt();
            let cfl = (omega_zonal * dt_ang / dlon).clamp(-0.45, 0.45);
            let jm = j.saturating_sub(1);
            let jp = (j + 1).min(nlat - 1);
            for i in 0..nlon {
                let im = (i + nlon - 1) % nlon;
                let ip = (i + 1) % nlon;
                let idx = j * nlon + i;
                let cur = field[idx];
                let adv = if cfl >= 0.0 {
                    -cfl * (cur - field[j * nlon + im])
                } else {
                    -cfl * (field[j * nlon + ip] - cur)
                };
                let diff = 0.015
                    * (field[j * nlon + im] + field[j * nlon + ip] + field[jm * nlon + i]
                        + field[jp * nlon + i]
                        - 4.0 * cur);
                next[idx] = cur + adv + diff;
            }
        }
        field.copy_from_slice(&next);
    }

    /// Step the global planetary OSSE and assimilate polar-orbiting satellite swath observations.
    pub fn step_n(&mut self, n_steps: usize) -> PlanetaryEnkfTelemetry {
        let nlon = self.nlon;
        let nlat = self.nlat;
        let incl = 82.0_f64.to_radians();

        for _ in 0..n_steps {
            Self::advance_field(&mut self.truth, nlon, nlat, &self.lat_rad);
            Self::advance_field(&mut self.free_run, nlon, nlat, &self.lat_rad);
            for mem in &mut self.ensemble {
                Self::advance_field(mem, nlon, nlat, &self.lat_rad);
            }
            self.step += 1;

            // Advance dual-plane polar-orbiting altimeter constellation (SWOT + Sentinel-6)
            self.orbit_phase += 0.42;
            self.asc_node_lon -= 0.14; // Earth rotates eastward -> track precesses westward
            self.swath_indices.clear();
            for plane in 0..2 {
                let node = self.asc_node_lon + (plane as f64) * 0.5 * PI;
                let ph0 = self.orbit_phase + (plane as f64) * 1.1;
                for s in 0..6 {
                    let ph = ph0 - (s as f64) * 0.28;
                    let lat = (incl.sin() * ph.sin()).asin();
                    let lon_raw = node + (incl.cos() * ph.sin()).atan2(ph.cos());
                    let lon = ((lon_raw + PI).rem_euclid(2.0 * PI)) - PI;
                    let ix = (((lon + PI) / (2.0 * PI)) * (nlon as f64))
                        .floor()
                        .clamp(0.0, (nlon - 1) as f64) as usize;
                    let iy = (((lat + 0.5 * PI) / PI) * (nlat as f64))
                        .floor()
                        .clamp(0.0, (nlat - 1) as f64) as usize;
                    let idx = iy * nlon + ix;
                    if !self.swath_indices.contains(&idx) {
                        self.swath_indices.push(idx);
                    }
                }
            }

            self.assimilate_swath();
        }
        self.recompute_stats();
        self.telemetry()
    }

    fn assimilate_swath(&mut self) {
        let n = self.nlon * self.nlat;
        let n_ens = self.ensemble.len();
        if n_ens < 2 || self.swath_indices.is_empty() {
            return;
        }
        let loc_rad = self.loc_deg.to_radians();
        let r_var = self.obs_sigma * self.obs_sigma;

        // 1. Multiplicative inflation around ensemble mean
        self.recompute_stats();
        let infl_fac = self.inflation.sqrt();
        for mem in &mut self.ensemble {
            for k in 0..n {
                mem[k] = self.mean[k] + infl_fac * (mem[k] - self.mean[k]);
            }
        }

        // 2. Serial Stochastic EnKF with exact great-circle geodesic Gaspari–Cohn localization
        let swath = self.swath_indices.clone();
        for oidx in swath {
            let y_obs = self.truth[oidx] + self.obs_sigma * self.rng.next_normal();
            let mut hx_mean = 0.0;
            for mem in &self.ensemble {
                hx_mean += mem[oidx];
            }
            hx_mean /= n_ens as f64;

            let mut hx_anom = vec![0.0; n_ens];
            let mut hph = 0.0;
            for m in 0..n_ens {
                let d = self.ensemble[m][oidx] - hx_mean;
                hx_anom[m] = d;
                hph += d * d;
            }
            hph /= (n_ens - 1) as f64;
            let denom = hph + r_var;
            if denom < 1e-18 {
                continue;
            }

            let mut innov = vec![0.0; n_ens];
            for m in 0..n_ens {
                let y_pert = y_obs + self.obs_sigma * self.rng.next_normal();
                innov[m] = y_pert - self.ensemble[m][oidx];
            }

            let r_obs = self.xyz[oidx];
            for k in 0..n {
                let rk = self.xyz[k];
                let dot = (r_obs[0] * rk[0] + r_obs[1] * rk[1] + r_obs[2] * rk[2]).clamp(-1.0, 1.0);
                let dist_rad = dot.acos();
                if dist_rad >= 2.0 * loc_rad {
                    continue;
                }
                let rho = gaspari_cohn(dist_rad, loc_rad);
                if rho <= 0.0 {
                    continue;
                }
                let mut x_mean = 0.0;
                for m in 0..n_ens {
                    x_mean += self.ensemble[m][k];
                }
                x_mean /= n_ens as f64;
                let mut cov = 0.0;
                for m in 0..n_ens {
                    cov += (self.ensemble[m][k] - x_mean) * hx_anom[m];
                }
                cov /= (n_ens - 1) as f64;
                let gain = (rho * cov) / denom;
                for m in 0..n_ens {
                    self.ensemble[m][k] += gain * innov[m];
                }
            }
        }
        self.assimilation_cycles += 1;
    }

    fn recompute_stats(&mut self) {
        let n = self.nlon * self.nlat;
        let n_ens = self.ensemble.len().max(1);
        for k in 0..n {
            let mut m = 0.0;
            for mem in &self.ensemble {
                m += mem[k];
            }
            m /= n_ens as f64;
            self.mean[k] = m;
            let mut v = 0.0;
            for mem in &self.ensemble {
                let d = mem[k] - m;
                v += d * d;
            }
            self.spread[k] = (v / (n_ens.saturating_sub(1).max(1) as f64)).sqrt();
        }
    }

    pub fn telemetry(&self) -> PlanetaryEnkfTelemetry {
        let n = self.nlon * self.nlat;
        let mut s_free = 0.0;
        let mut s_enkf = 0.0;
        let mut s_spr = 0.0;
        let mut w_sum = 0.0;
        for k in 0..n {
            let w = self.lat_rad[k].cos().max(0.05);
            let df = self.free_run[k] - self.truth[k];
            let de = self.mean[k] - self.truth[k];
            s_free += w * df * df;
            s_enkf += w * de * de;
            s_spr += w * self.spread[k] * self.spread[k];
            w_sum += w;
        }
        let free_rmse = (s_free / w_sum).sqrt();
        let enkf_rmse = (s_enkf / w_sum).sqrt();
        let spread_rms = (s_spr / w_sum).sqrt();
        let reduction_pct = if free_rmse > 1e-12 {
            ((free_rmse - enkf_rmse) / free_rmse) * 100.0
        } else {
            0.0
        };

        let mut swath_lons_deg = Vec::with_capacity(self.swath_indices.len());
        let mut swath_lats_deg = Vec::with_capacity(self.swath_indices.len());
        for &idx in &self.swath_indices {
            swath_lons_deg.push(self.lon_rad[idx].to_degrees());
            swath_lats_deg.push(self.lat_rad[idx].to_degrees());
        }
        let sat_lon_deg = swath_lons_deg.first().copied().unwrap_or(0.0);
        let sat_lat_deg = swath_lats_deg.first().copied().unwrap_or(0.0);

        PlanetaryEnkfTelemetry {
            step: self.step,
            nlon: self.nlon,
            nlat: self.nlat,
            n_members: self.n_members,
            loc_deg: self.loc_deg,
            inflation: self.inflation,
            obs_sigma: self.obs_sigma,
            sat_lon_deg,
            sat_lat_deg,
            swath_lons_deg,
            swath_lats_deg,
            free_rmse,
            enkf_rmse,
            spread_rms,
            reduction_pct,
            assimilation_cycles: self.assimilation_cycles,
        }
    }
}
