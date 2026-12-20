//! Literature-verified initial conditions and forcings for all 7 Phase-1 Planetary Benchmarks:
//! 1. `williamson_2`   — Williamson et al. (1992) Test Case 2: Tilted Steady Nonlinear Geostrophic Flow
//! 2. `williamson_5`   — Williamson et al. (1992) Test Case 5: Zonal Flow over Isolated Mountain
//! 3. `williamson_6`   — Williamson et al. (1992) Test Case 6: Rossby–Haurwitz Wave (m = 4)
//! 4. `galewsky_jet`   — Galewsky, Scott & Polvani (2004): Barotropically Unstable Mid-Latitude Jet
//! 5. `earth_m2_tides` — Earth Global M2 Lunar Tides with Continents & Amphidromic Points
//! 6. `jupiter_jets`   — Jupiter Fast-Rotating Rhines-Scale Banded Zonal Jets
//! 7. `tidally_locked` — Tidally Locked Exoplanet (Showman & Polvani 2011 1-Layer Superrotation)

use std::f64::consts::{FRAC_PI_2, PI};

use crate::config::PlanetaryConfig;
use crate::planetary::earth::earth_ocean_depth_m;
use crate::planetary::grid::{CubedSphereGrid, NUM_PANELS};

/// Initialized planetary fields ready for time-stepping.
pub struct InitialPlanetaryFields {
    pub mask: Vec<u8>,
    pub hs: Vec<f64>,
    pub h_eq: Vec<f64>,
    pub h: Vec<f64>,
    pub u1: Vec<f64>,
    pub u2: Vec<f64>,
    pub q: Vec<f64>,
    /// Optional exact analytical reference `h` for Williamson #2 error tracking.
    pub w2_exact_h: Option<Vec<f64>>,
}

/// Wrap angle difference into `[-pi, pi]`.
#[inline]
fn wrap_pi(mut d: f64) -> f64 {
    while d > PI {
        d -= 2.0 * PI;
    }
    while d < -PI {
        d += 2.0 * PI;
    }
    d
}

/// Evaluate Williamson #2 exact geostrophic height & geographic velocity at `(lon, lat)`.
pub fn williamson2_exact(
    lon: f64,
    lat: f64,
    radius: f64,
    omega: f64,
    gravity: f64,
    alpha_rad: f64,
) -> (f64, f64, f64) {
    let u0 = 2.0 * PI * radius / (12.0 * 86400.0);
    let gh0 = 2.94e4; // Williamson et al. (1992) Eq. (95)
    let (sa, ca) = alpha_rad.sin_cos();
    let (slon, clon) = lon.sin_cos();
    let (slat, clat) = lat.sin_cos();

    let u_east = u0 * (clat * ca + clon * slat * sa);
    let v_north = -u0 * slon * sa;
    let s = -clon * clat * sa + slat * ca;
    let h = (gh0 - (radius * omega * u0 + 0.5 * u0 * u0) * s * s) / gravity;
    (h, u_east, v_north)
}

/// Build Galewsky et al. (2004) balanced zonal profile `h(lat)` via 2000-point trapezoidal quadrature.
fn build_galewsky_profile(
    radius: f64,
    omega: f64,
    gravity: f64,
    h0_target: f64,
) -> (Vec<f64>, Vec<f64>) {
    const N_LAT: usize = 2001;
    let phi0 = PI / 7.0;
    let phi1 = FRAC_PI_2 - phi0;
    let u_max = 80.0;
    let en = (-4.0 / ((phi1 - phi0) * (phi1 - phi0))).exp();

    let u_jet = |phi: f64| -> f64 {
        if phi > phi0 + 1e-12 && phi < phi1 - 1e-12 {
            (u_max / en) * (1.0 / ((phi - phi0) * (phi - phi1))).exp()
        } else {
            0.0
        }
    };

    let mut lats = Vec::with_capacity(N_LAT);
    let mut h_prof = vec![0.0; N_LAT];
    let dphi = PI / ((N_LAT - 1) as f64);
    for k in 0..N_LAT {
        lats.push(-FRAC_PI_2 + (k as f64) * dphi);
    }

    let integrand = |phi: f64| -> f64 {
        let u = u_jet(phi);
        if u == 0.0 {
            0.0
        } else {
            let f = 2.0 * omega * phi.sin();
            -(radius * u / gravity) * (f + (phi.tan() / radius) * u)
        }
    };

    let mut acc = 0.0;
    let mut prev = integrand(lats[0]);
    for k in 1..N_LAT {
        let cur = integrand(lats[k]);
        acc += 0.5 * (prev + cur) * dphi;
        h_prof[k] = acc;
        prev = cur;
    }

    // Shift so area-weighted global mean depth equals `h0_target` (10,000 m)
    let mut num = 0.0;
    let mut den = 0.0;
    for k in 0..N_LAT {
        let w = lats[k].cos().max(0.0);
        num += w * h_prof[k];
        den += w;
    }
    let shift = h0_target - num / den;
    for v in &mut h_prof {
        *v += shift;
    }
    (lats, h_prof)
}

fn sample_galewsky_h(lat: f64, lats: &[f64], h_prof: &[f64]) -> f64 {
    let n = lats.len();
    let t = ((lat + FRAC_PI_2) / PI * ((n - 1) as f64)).clamp(0.0, (n - 1) as f64);
    let k0 = (t.floor() as usize).min(n - 2);
    let frac = t - (k0 as f64);
    h_prof[k0] * (1.0 - frac) + h_prof[k0 + 1] * frac
}

fn galewsky_u(lat: f64) -> f64 {
    let phi0 = PI / 7.0;
    let phi1 = FRAC_PI_2 - phi0;
    let u_max = 80.0;
    let en = (-4.0 / ((phi1 - phi0) * (phi1 - phi0))).exp();
    if lat > phi0 + 1e-12 && lat < phi1 - 1e-12 {
        (u_max / en) * (1.0 / ((lat - phi0) * (lat - phi1))).exp()
    } else {
        0.0
    }
}

/// Build all initial fields for the selected planetary preset.
/// May adjust `grid.coriolis` for rotated-axis Williamson #2 (`alpha != 0`).
pub fn init_planetary_preset(
    cfg: &PlanetaryConfig,
    grid: &mut CubedSphereGrid,
) -> InitialPlanetaryFields {
    let n = grid.total_padded;
    let nc = grid.nc;
    let ns = grid.ns;
    let r = grid.radius;
    let omega = grid.omega;
    let g = cfg.gravity_ms2;

    let mut mask = vec![1u8; n];
    let mut hs = vec![0.0; n];
    let mut h_eq = vec![cfg.mean_depth_m; n];
    let mut h = vec![cfg.mean_depth_m; n];
    let mut u1 = vec![0.0; n];
    let mut u2 = vec![0.0; n];
    let mut q = vec![0.0; n];
    let mut w2_exact_h: Option<Vec<f64>> = None;

    let preset = cfg.preset.to_ascii_lowercase();

    match preset.as_str() {
        "williamson_2" => {
            let alpha = cfg.tilt_alpha_deg.to_radians();
            let (sa, ca) = alpha.sin_cos();
            // Rotate planetary rotation axis by alpha per Williamson et al. (1992) Eq. (94)
            for idx in 0..n {
                let (_slon, clon) = grid.lon[idx].sin_cos();
                let (slat, clat) = grid.lat[idx].sin_cos();
                let sin_lat_rot = -clon * clat * sa + slat * ca;
                grid.coriolis[idx] = 2.0 * omega * sin_lat_rot;
            }
            let mut exact_h = vec![0.0; n];
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let (hi, ue, vn) =
                            williamson2_exact(grid.lon[idx], grid.lat[idx], r, omega, g, alpha);
                        h[idx] = hi;
                        exact_h[idx] = hi;
                        let (c1, c2) = grid.geo_to_cov(idx, ue, vn);
                        u1[idx] = c1;
                        u2[idx] = c2;
                        // Passive tracer: zonal bands aligned with rotated axis
                        let (_slon, clon) = grid.lon[idx].sin_cos();
                        let (slat, clat) = grid.lat[idx].sin_cos();
                        let sin_rot = -clon * clat * sa + slat * ca;
                        q[idx] = 0.5 + 0.5 * (4.0 * sin_rot.asin()).sin();
                    }
                }
            }
            w2_exact_h = Some(exact_h);
        }

        "williamson_5" => {
            let u0 = 20.0;
            let h0 = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                5960.0
            };
            let lon_c = -FRAC_PI_2; // 90°W (or 270°E)
            let lat_c = PI / 6.0; // 30°N
            let r_m = PI / 9.0; // 20°
            let hs0 = 2000.0;

            for idx in 0..n {
                let dlon = wrap_pi(grid.lon[idx] - lon_c);
                let dlat = grid.lat[idx] - lat_c;
                let dist = (dlon * dlon + dlat * dlat).sqrt().min(r_m);
                hs[idx] = hs0 * (1.0 - dist / r_m);
            }
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let slat = grid.lat[idx].sin();
                        let clat = grid.lat[idx].cos();
                        let h_tot = h0 - (r * omega * u0 + 0.5 * u0 * u0) * slat * slat / g;
                        h[idx] = (h_tot - hs[idx]).max(100.0);
                        let (c1, c2) = grid.geo_to_cov(idx, u0 * clat, 0.0);
                        u1[idx] = c1;
                        u2[idx] = c2;
                        q[idx] = grid.lat[idx].sin();
                    }
                }
            }
        }

        "williamson_6" => {
            // Classic Rossby–Haurwitz wavenumber-4 wave (Williamson et al. 1992, Eqs. 143–149)
            let h0 = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                8000.0
            };
            let w = 7.848e-6;
            let k_rh = 7.848e-6;
            let m = 4.0_f64;

            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let lon = grid.lon[idx];
                        let lat = grid.lat[idx];
                        let (slat, clat) = lat.sin_cos();
                        let c2 = clat * clat;
                        let cm = clat.powf(m);
                        let cm_m1 = clat.powf(m - 1.0);
                        let c2m = cm * cm;

                        let ue = r * w * clat
                            + r * k_rh * cm_m1 * (m * slat * slat - c2) * (m * lon).cos();
                        let vn = -r * k_rh * m * cm_m1 * slat * (m * lon).sin();

                        let a_phi = 0.5 * w * (2.0 * omega + w) * c2
                            + 0.25 * k_rh * k_rh * c2m * ((m + 1.0) * c2 + (2.0 * m * m - m - 2.0)
                                - 2.0 * m * m / c2.max(1e-12));
                        let b_phi = (2.0 * (omega + w) * k_rh / ((m + 1.0) * (m + 2.0)))
                            * cm
                            * ((m * m + 2.0 * m + 2.0) - (m + 1.0) * (m + 1.0) * c2);
                        let c_phi = 0.25 * k_rh * k_rh * c2m * ((m + 1.0) * c2 - (m + 2.0));

                        // Guard polar limit c2 -> 0 where cm * (1/c2) -> 0 cleanly for m=4
                        let a_phi_safe = if clat < 1e-8 { 0.0 } else { a_phi };

                        h[idx] = h0
                            + (r * r / g)
                                * (a_phi_safe
                                    + b_phi * (m * lon).cos()
                                    + c_phi * (2.0 * m * lon).cos());
                        let (c1, c2_cov) = grid.geo_to_cov(idx, ue, vn);
                        u1[idx] = c1;
                        u2[idx] = c2_cov;
                        q[idx] = 0.5 + 0.5 * (m * lon).cos() * c2;
                    }
                }
            }
        }

        "galewsky_jet" => {
            let h0 = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                10_000.0
            };
            let (lats, h_prof) = build_galewsky_profile(r, omega, g, h0);
            let h_hat = 120.0;
            let alpha_g = 1.0 / 3.0;
            let beta_g = 1.0 / 15.0;
            let phi2 = PI / 4.0;

            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let lon = grid.lon[idx];
                        let lat = grid.lat[idx];
                        let h_base = sample_galewsky_h(lat, &lats, &h_prof);
                        let dlon = wrap_pi(lon);
                        let h_pert = h_hat
                            * lat.cos()
                            * (-(dlon / alpha_g).powi(2)).exp()
                            * (-((phi2 - lat) / beta_g).powi(2)).exp();
                        h[idx] = h_base + h_pert;
                        let ue = galewsky_u(lat);
                        let (c1, c2_cov) = grid.geo_to_cov(idx, ue, 0.0);
                        u1[idx] = c1;
                        u2[idx] = c2_cov;
                        // Tracer highlights the mid-latitude jet core
                        q[idx] = ((lat - phi2) / 0.25).tanh();
                    }
                }
            }
        }

        "earth_m2_tides" => {
            let base_d = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                4000.0
            };
            for idx in 0..n {
                let d_oc = earth_ocean_depth_m(grid.lon[idx], grid.lat[idx], base_d);
                if d_oc <= 0.0 {
                    mask[idx] = 0;
                    hs[idx] = 0.0;
                    h[idx] = base_d;
                } else {
                    mask[idx] = 1;
                    // Topography hs = base_d - D_ocean so undisturbed free surface H = h + hs = base_d
                    hs[idx] = base_d - d_oc;
                    h[idx] = d_oc;
                    q[idx] = grid.lat[idx].sin();
                }
            }
            // Ensure ghost masks match owning interior panels identically
            grid.exchange_mask_halo(&mut mask);
        }

        "jupiter_jets" => {
            // Fast-rotating giant planet (Jupiter): multi-band geostrophic zonal jets + eddies
            // seeded near the Rhines scale so alternating bands & Great Red Spot-like vortices evolve!
            let h0 = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                8000.0
            };
            // Deterministic multi-mode eddy perturbation + equatorial superrotation seed
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let lon = grid.lon[idx];
                        let lat = grid.lat[idx];
                        let clat = lat.cos();
                        // Zonal banded jet profile (alternating belts/zones, ~6 bands/hemisphere)
                        let u_bands = 55.0 * (10.0 * lat).cos() * clat * clat
                            + 45.0 * (-((lat / 0.18).powi(2))).exp();
                        // Geostrophic height perturbation roughly balancing zonal bands + eddy modes
                        let mut dh_eddy = 0.0;
                        for (m, n_lat, amp, ph) in [
                            (5.0, 6.0, 90.0, 0.3),
                            (7.0, 8.0, 70.0, 1.7),
                            (9.0, 10.0, 55.0, 2.9),
                            (11.0, 12.0, 40.0, 4.1),
                        ] {
                            dh_eddy +=
                                amp * (m * lon + ph).cos() * (n_lat * lat).sin() * clat * clat;
                        }
                        // Anticyclonic Great Red Spot-like oval at 22°S, 30°W
                        let dlon_grs = wrap_pi(lon + 0.52);
                        let dlat_grs = lat + 0.384;
                        let r2_grs = (dlon_grs / 0.22).powi(2) + (dlat_grs / 0.11).powi(2);
                        let dh_grs = 320.0 * (-r2_grs).exp();

                        // Approximate geostrophic height balance for banded jets
                        let dh_bands = -(2.0 * omega * r / g)
                            * 55.0
                            * (lat.sin() * (10.0 * lat).sin() / 10.0)
                            * clat;
                        h[idx] = (h0 + dh_bands + dh_eddy + dh_grs).max(500.0);

                        // Geostrophic swirl around GRS oval
                        let f_loc = (2.0 * omega * lat.sin()).abs().max(2e-5) * lat.sin().signum();
                        let u_grs = if lat.abs() > 0.08 {
                            (g / (f_loc * r)) * dh_grs * (2.0 * dlat_grs / (0.11 * 0.11))
                        } else {
                            0.0
                        };
                        let v_grs = if lat.abs() > 0.08 {
                            -(g / (f_loc * r * clat.max(0.1)))
                                * dh_grs
                                * (2.0 * dlon_grs / (0.22 * 0.22))
                        } else {
                            0.0
                        };

                        let (c1, c2_cov) =
                            grid.geo_to_cov(idx, u_bands + u_grs, v_grs);
                        u1[idx] = c1;
                        u2[idx] = c2_cov;
                        q[idx] = (6.0 * lat).sin();
                    }
                }
            }
        }

        "tidally_locked" => {
            // Showman & Polvani (2011) 1-layer shallow-water tidally locked exoplanet:
            // Permanent substellar heating at (lon=0, lat=0), nightside cooling.
            let h0 = if cfg.mean_depth_m > 0.0 {
                cfg.mean_depth_m
            } else {
                4000.0
            };
            let delta_h = if cfg.day_night_delta_h_m > 0.0 {
                cfg.day_night_delta_h_m
            } else {
                1200.0
            };
            for idx in 0..n {
                let mu = grid.lon[idx].cos() * grid.lat[idx].cos(); // cos(zenith angle), +1 at substellar (0,0)
                // Smooth day-side radiative equilibrium height (mean zero over sphere)
                h_eq[idx] = h0 + 0.5 * delta_h * mu;
                h[idx] = h0 + 0.15 * delta_h * mu; // gentle initial warm start
                q[idx] = mu;
            }
        }

        _ => {
            // Fallback: gentle solid-body geostrophic flow
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = grid.idx(p, i, j);
                        let (hi, ue, vn) =
                            williamson2_exact(grid.lon[idx], grid.lat[idx], r, omega, g, 0.0);
                        h[idx] = hi;
                        let (c1, c2) = grid.geo_to_cov(idx, ue, vn);
                        u1[idx] = c1;
                        u2[idx] = c2;
                        q[idx] = grid.lat[idx].sin();
                    }
                }
            }
        }
    }

    // Populate ghost halos immediately so initial diagnostics & packed fields are valid
    grid.exchange_scalar_halo(&mut hs);
    grid.exchange_scalar_halo(&mut h_eq);
    grid.exchange_scalar_halo(&mut h);
    grid.exchange_scalar_halo(&mut q);

    // Ensure padded land indices have zero velocity
    for idx in 0..n {
        if mask[idx] == 0 {
            u1[idx] = 0.0;
            u2[idx] = 0.0;
        }
    }

    // Zero-init scratch to exchange initial vector halos cleanly
    let mut vx = vec![0.0; n];
    let mut vy = vec![0.0; n];
    let mut vz = vec![0.0; n];
    grid.exchange_vector_halo(&mut u1, &mut u2, &mut vx, &mut vy, &mut vz);
    for idx in 0..n {
        if mask[idx] == 0 {
            u1[idx] = 0.0;
            u2[idx] = 0.0;
        }
    }

    let _ = ns; // silence unused warning if needed
    InitialPlanetaryFields {
        mask,
        hs,
        h_eq,
        h,
        u1,
        u2,
        q,
        w2_exact_h,
    }
}
