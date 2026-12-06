//! Wave 4 Stream B3: Live mid-run perturbations (eta pulse, dye plumes/emitters, moving Holland cyclone).
//!
//! All functions operate in SI units on the Arakawa C-grid (`Grid`) and support
//! mid-simulation injection without resetting or inducing Leapfrog odd-even splitting.

use serde::Deserialize;

use crate::config::DyeEmitterConfig;
use crate::grid::Grid;

/// Inject a Gaussian sea-surface elevation pulse directly into BOTH `eta` and `eta_old`
/// on active wet cells, and immediately refresh `h = eta + d` and `h_old = eta_old + d`.
///
/// Updating both time levels identically preserves the existing time derivative and
/// guarantees zero Leapfrog odd-even computational-mode split on the following step.
#[allow(clippy::too_many_arguments)]
pub fn inject_eta_pulse(
    eta: &mut [f64],
    eta_old: &mut [f64],
    h: &mut [f64],
    h_old: &mut [f64],
    d: &[f64],
    wet_t: &[u8],
    grid: &Grid,
    x0_m: f64,
    y0_m: f64,
    amplitude_m: f64,
    sigma_m: f64,
) {
    let nt = grid.nt();
    if nt == 0
        || !x0_m.is_finite()
        || !y0_m.is_finite()
        || !amplitude_m.is_finite()
        || !sigma_m.is_finite()
        || sigma_m <= 0.0
        || amplitude_m == 0.0
    {
        return;
    }
    debug_assert_eq!(eta.len(), nt);
    debug_assert_eq!(eta_old.len(), nt);
    debug_assert_eq!(h.len(), nt);
    debug_assert_eq!(h_old.len(), nt);
    debug_assert_eq!(d.len(), nt);

    let inv_2sig2 = 1.0 / (2.0 * sigma_m * sigma_m);
    let has_wet_t = wet_t.len() == nt;

    for k in 0..nt {
        if grid.mask_t[k] == 0 || (has_wet_t && wet_t[k] == 0) {
            continue;
        }
        let dx = grid.x_t[k] - x0_m;
        let dy = grid.y_t[k] - y0_m;
        let r2 = dx * dx + dy * dy;
        let delta = amplitude_m * (-r2 * inv_2sig2).exp();
        eta[k] += delta;
        eta_old[k] += delta;
        h[k] = eta[k] + d[k];
        h_old[k] = eta_old[k] + d[k];
    }
}

/// Inject a one-shot Gaussian passive-tracer dye plume on active wet cells,
/// clamping resulting concentrations to `[0.0, 10.0]`.
pub fn inject_tracer_plume(
    tracer: &mut [f64],
    wet_t: &[u8],
    grid: &Grid,
    x0_m: f64,
    y0_m: f64,
    concentration: f64,
    sigma_m: f64,
) {
    let nt = grid.nt();
    if nt == 0
        || !x0_m.is_finite()
        || !y0_m.is_finite()
        || !concentration.is_finite()
        || !sigma_m.is_finite()
        || sigma_m <= 0.0
    {
        return;
    }
    debug_assert_eq!(tracer.len(), nt);

    let inv_2sig2 = 1.0 / (2.0 * sigma_m * sigma_m);
    let has_wet_t = wet_t.len() == nt;

    for k in 0..nt {
        if grid.mask_t[k] == 0 || (has_wet_t && wet_t[k] == 0) {
            continue;
        }
        let dx = grid.x_t[k] - x0_m;
        let dy = grid.y_t[k] - y0_m;
        let r2 = dx * dx + dy * dy;
        let delta = concentration * (-r2 * inv_2sig2).exp();
        tracer[k] = (tracer[k] + delta).clamp(0.0, 10.0);
    }
}

/// Replenish passive tracer from continuous `"point"` or `"vertical_line"` dye emitters.
///
/// Uses `tracer[k] = tracer[k].max(concentration * falloff)` clamped to `[0.0, 10.0]`
/// so upstream emitters continuously feed crisp streaklines (e.g., into von Kármán wakes)
/// without unbounded accumulation.
pub fn apply_dye_emitters(
    tracer: &mut [f64],
    wet_t: &[u8],
    grid: &Grid,
    emitters: &[DyeEmitterConfig],
) {
    let nt = grid.nt();
    if nt == 0 || emitters.is_empty() {
        return;
    }
    debug_assert_eq!(tracer.len(), nt);
    let has_wet_t = wet_t.len() == nt;

    for emitter in emitters {
        if !emitter.enabled
            || !emitter.x_meters.is_finite()
            || !emitter.y_meters.is_finite()
            || !emitter.concentration.is_finite()
        {
            continue;
        }
        let conc = emitter.concentration.clamp(0.0, 10.0);
        if conc <= 0.0 {
            continue;
        }
        let sigma = if emitter.radius_m.is_finite() && emitter.radius_m > 0.0 {
            emitter.radius_m
        } else {
            grid.dx.max(grid.dy).max(1.0)
        };
        let inv_2sig2 = 1.0 / (2.0 * sigma * sigma);
        let cutoff_r2 = 36.0 * sigma * sigma; // exp(-18) ~ 1.5e-8
        let is_vline = emitter.kind.eq_ignore_ascii_case("vertical_line");
        let half_len = emitter
            .half_length_m
            .filter(|v| v.is_finite() && *v > 0.0)
            .unwrap_or(0.0);
        let y_lo = emitter.y_meters - half_len;
        let y_hi = emitter.y_meters + half_len;

        for k in 0..nt {
            if grid.mask_t[k] == 0 || (has_wet_t && wet_t[k] == 0) {
                continue;
            }
            let dx = grid.x_t[k] - emitter.x_meters;
            let dy = if is_vline {
                let y = grid.y_t[k];
                y - y.clamp(y_lo, y_hi)
            } else {
                grid.y_t[k] - emitter.y_meters
            };
            let r2 = dx * dx + dy * dy;
            if r2 > cutoff_r2 {
                continue;
            }
            let target = (conc * (-r2 * inv_2sig2).exp()).clamp(0.0, 10.0);
            if target > tracer[k] {
                tracer[k] = target;
            }
        }
    }
}

/// Interactive moving tropical cyclone using the Holland (1980) radial wind & pressure profile.
///
/// - Tangential wind speed: $V(r) = V_{\max} \sqrt{(R_{\text{mw}}/r)^B \exp(1 - (R_{\text{mw}}/r)^B)}$,
///   vanishing smoothly at the eye ($r = 0$) and peaking at $V_{\max}$ at $r = R_{\text{mw}}$.
/// - Spin sign follows `coriolis_sign` (`+1.0` counterclockwise in NH / equator, `-1.0` clockwise in SH).
/// - Atmospheric pressure: $p_a(r) = p_{\text{env}} - \Delta P (1 - \exp(-(R_{\text{mw}}/r)^B))$,
///   producing inward inverted-barometer forcing $-\frac{1}{\rho_0}\nabla p_a$.
#[derive(Debug, Clone)]
pub struct MovingCyclone {
    pub active: bool,
    pub x_m: f64,
    pub y_m: f64,
    pub vx_ms: f64,
    pub vy_ms: f64,
    pub max_wind_ms: f64,
    pub rmw_m: f64,
    pub pressure_drop_hpa: f64,
    pub holland_b: f64,
    pub coriolis_sign: f64,
}

impl Default for MovingCyclone {
    fn default() -> Self {
        Self {
            active: false,
            x_m: 0.0,
            y_m: 0.0,
            vx_ms: 0.0,
            vy_ms: 0.0,
            max_wind_ms: 0.0,
            rmw_m: 25_000.0,
            pressure_drop_hpa: 0.0,
            holland_b: 1.5,
            coriolis_sign: 1.0,
        }
    }
}

impl MovingCyclone {
    /// Launch a new active moving cyclone with default Holland shape parameter `B = 1.5`.
    #[allow(clippy::too_many_arguments)]
    pub fn launch(
        x_m: f64,
        y_m: f64,
        vx_ms: f64,
        vy_ms: f64,
        max_wind_ms: f64,
        rmw_m: f64,
        pressure_drop_hpa: f64,
        coriolis_sign: f64,
    ) -> Self {
        Self {
            active: true,
            x_m: if x_m.is_finite() { x_m } else { 0.0 },
            y_m: if y_m.is_finite() { y_m } else { 0.0 },
            vx_ms: if vx_ms.is_finite() { vx_ms } else { 0.0 },
            vy_ms: if vy_ms.is_finite() { vy_ms } else { 0.0 },
            max_wind_ms: if max_wind_ms.is_finite() {
                max_wind_ms.max(0.0)
            } else {
                0.0
            },
            rmw_m: if rmw_m.is_finite() && rmw_m > 1.0 {
                rmw_m
            } else {
                1.0
            },
            pressure_drop_hpa: if pressure_drop_hpa.is_finite() {
                pressure_drop_hpa.max(0.0)
            } else {
                0.0
            },
            holland_b: 1.5,
            coriolis_sign: if coriolis_sign < 0.0 { -1.0 } else { 1.0 },
        }
    }

    /// Deactivate the cyclone cleanly.
    pub fn clear(&mut self) {
        self.active = false;
    }

    /// Translate the cyclone center by `(vx_ms * dt, vy_ms * dt)` and deactivate
    /// automatically once far outside the grid domain.
    pub fn advance(&mut self, dt: f64, grid: &Grid) {
        if !self.active || !dt.is_finite() {
            return;
        }
        self.x_m += self.vx_ms * dt;
        self.y_m += self.vy_ms * dt;

        if !self.x_m.is_finite() || !self.y_m.is_finite() {
            self.active = false;
            return;
        }

        let x_min = grid.x_origin;
        let x_max = grid.x_origin + (grid.nx as f64) * grid.dx;
        let y_min = grid.y_origin;
        let y_max = grid.y_origin + (grid.ny as f64) * grid.dy;
        let margin = 5.0 * self.rmw_m.max(grid.dx.max(grid.dy));

        if self.x_m < x_min - margin
            || self.x_m > x_max + margin
            || self.y_m < y_min - margin
            || self.y_m > y_max + margin
        {
            self.active = false;
        }
    }

    /// Evaluate the 10 m Holland cyclonic wind velocity `(u10, v10)` [m/s] at `(x_m, y_m)`.
    ///
    /// Returns `(0.0, 0.0)` when inactive or at the eye (`r = 0`), peaking at
    /// `max_wind_ms` at `r = rmw_m`.
    pub fn wind_uv_at(&self, x_m: f64, y_m: f64) -> (f64, f64) {
        if !self.active || self.max_wind_ms <= 0.0 || self.rmw_m <= 0.0 {
            return (0.0, 0.0);
        }
        let dx = x_m - self.x_m;
        let dy = y_m - self.y_m;
        let r = (dx * dx + dy * dy).sqrt();
        if !r.is_finite() || r <= 1.0e-6 * self.rmw_m {
            return (0.0, 0.0);
        }

        let b = self.holland_b.clamp(0.5, 3.5);
        let ratio = self.rmw_m / r;
        let u_pow = ratio.powf(b);
        if !u_pow.is_finite() || u_pow > 500.0 {
            return (0.0, 0.0);
        }

        let shape_sq = u_pow * (1.0 - u_pow).exp();
        if !shape_sq.is_finite() || shape_sq <= 0.0 {
            return (0.0, 0.0);
        }

        let speed = self.max_wind_ms * shape_sq.sqrt();
        let spin = if self.coriolis_sign < 0.0 { -1.0 } else { 1.0 };
        let inv_r = 1.0 / r;
        // Counterclockwise tangent: (-dy/r, +dx/r); clockwise when spin < 0
        let uw = spin * speed * (-dy * inv_r);
        let vw = spin * speed * (dx * inv_r);
        (uw, vw)
    }

    /// Evaluate surface wind stress `(tau_x, tau_y)` [N/m² = Pa] at `(x_m, y_m)`.
    ///
    /// Uses SHEL's piecewise drag law capped at `Cd_max = 2.8e-3` for extreme hurricane winds.
    /// Divide by water density `rho0` when adding to conservative momentum RHS.
    pub fn wind_stress_uv_at(&self, x_m: f64, y_m: f64, rho_air: f64) -> (f64, f64) {
        if !self.active || !rho_air.is_finite() || rho_air <= 0.0 {
            return (0.0, 0.0);
        }
        let (uw, vw) = self.wind_uv_at(x_m, y_m);
        let vmod = (uw * uw + vw * vw).sqrt();
        if vmod <= 0.0 || !vmod.is_finite() {
            return (0.0, 0.0);
        }
        let raw_cd = if vmod < 6.0 {
            -0.26097 * vmod + 2.4316
        } else {
            0.064986 * vmod + 0.44053
        };
        let cd = (1.0e-3 * raw_cd).clamp(1.0e-4, 2.8e-3);
        let factor = rho_air * cd * vmod;
        (factor * uw, factor * vw)
    }

    /// Internal radial pressure-gradient acceleration factor:
    /// returns `-(1 / (rho0 * r)) * (dp_a / dr)` so multiplying by `(dx, dy)` gives `-(1/rho0) * grad(p_a)`.
    #[inline]
    fn pressure_grad_radial_factor(&self, r: f64, rho0: f64) -> f64 {
        if !self.active
            || self.pressure_drop_hpa <= 0.0
            || self.rmw_m <= 0.0
            || !rho0.is_finite()
            || rho0 <= 0.0
            || !r.is_finite()
            || r <= 1.0e-6 * self.rmw_m
        {
            return 0.0;
        }
        let b = self.holland_b.clamp(0.5, 3.5);
        let u_pow = (self.rmw_m / r).powf(b);
        if !u_pow.is_finite() || u_pow > 500.0 {
            return 0.0;
        }
        let delta_p_pa = self.pressure_drop_hpa * 100.0;
        let dp_dr = (b * delta_p_pa / r) * u_pow * (-u_pow).exp();
        if !dp_dr.is_finite() {
            return 0.0;
        }
        -(dp_dr / (rho0 * r))
    }

    /// Evaluate the x-component of inverted-barometer forcing $-\frac{1}{\rho_0}\frac{\partial p_a}{\partial x}$ [m/s²].
    ///
    /// Points inward toward the low-pressure eye (`< 0` for `x > x_m`, `> 0` for `x < x_m`).
    pub fn pressure_grad_x_at(&self, x_m: f64, y_m: f64, rho0: f64) -> f64 {
        let dx = x_m - self.x_m;
        let dy = y_m - self.y_m;
        let r = (dx * dx + dy * dy).sqrt();
        self.pressure_grad_radial_factor(r, rho0) * dx
    }

    /// Evaluate the y-component of inverted-barometer forcing $-\frac{1}{\rho_0}\frac{\partial p_a}{\partial y}$ [m/s²].
    ///
    /// Points inward toward the low-pressure eye (`< 0` for `y > y_m`, `> 0` for `y < y_m`).
    pub fn pressure_grad_y_at(&self, x_m: f64, y_m: f64, rho0: f64) -> f64 {
        let dx = x_m - self.x_m;
        let dy = y_m - self.y_m;
        let r = (dx * dx + dy * dy).sqrt();
        self.pressure_grad_radial_factor(r, rho0) * dy
    }
}

fn default_true_cmd() -> bool {
    true
}

fn default_holland_b() -> f64 {
    1.5
}

/// Wire-compatible JSON command enum matching `LivePerturbation` in `src/web-lab/src/contracts/worker.ts`.
///
/// Accepts both camelCase fields from TypeScript (`xMeters`, `radiusMaxWindM`, `kind: "moving_cyclone"`)
/// and snake_case aliases (`x_meters`, `rmw_m`, `kind: "cyclone"`, `kind: "clear_cyclone"`).
#[derive(Debug, Clone, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum LivePerturbationCmd {
    #[serde(rename_all = "camelCase")]
    EtaPulse {
        #[serde(alias = "x_meters", alias = "x_m")]
        x_meters: f64,
        #[serde(alias = "y_meters", alias = "y_m")]
        y_meters: f64,
        #[serde(alias = "amplitude_m")]
        amplitude_m: f64,
        #[serde(alias = "sigma_m")]
        sigma_m: f64,
    },
    #[serde(rename_all = "camelCase")]
    TracerPlume {
        #[serde(alias = "x_meters", alias = "x_m")]
        x_meters: f64,
        #[serde(alias = "y_meters", alias = "y_m")]
        y_meters: f64,
        concentration: f64,
        #[serde(alias = "sigma_m")]
        sigma_m: f64,
    },
    #[serde(alias = "moving_cyclone", rename_all = "camelCase")]
    Cyclone {
        #[serde(default = "default_true_cmd")]
        active: bool,
        #[serde(default, alias = "x_meters", alias = "x_m")]
        x_meters: f64,
        #[serde(default, alias = "y_meters", alias = "y_m")]
        y_meters: f64,
        #[serde(default, alias = "vx_ms")]
        vx_ms: f64,
        #[serde(default, alias = "vy_ms")]
        vy_ms: f64,
        #[serde(default, alias = "max_wind_ms")]
        max_wind_ms: f64,
        #[serde(default, alias = "rmw_m", alias = "radius_max_wind_m", alias = "rmwM")]
        radius_max_wind_m: f64,
        #[serde(default, alias = "pressure_drop_hpa")]
        pressure_drop_hpa: f64,
        #[serde(default = "default_holland_b", alias = "holland_b")]
        holland_b: f64,
    },
    ClearCyclone,
}
