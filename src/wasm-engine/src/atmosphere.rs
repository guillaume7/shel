//! Wave 5B (Epic E5.1): Time-Varying Atmospheric Wind & Barometric Pressure Forcing.
//!
//! Mirrors MOHID `ModuleAtmosphere` + `IMPOSE_INVERTED_BAROMETER`:
//! - Clamped piecewise-linear sampling of `(u_wind(t), v_wind(t))` and `p_atm(t)`.
//! - Hydrostatic inverted barometer sea-level offset:
//!     Delta eta_IB(t) = -(p_atm(t) - p_ref) / (rho0 * g).

use crate::config::{AtmosphereSeriesConfig, ScenarioConfig};
use crate::momentum::compute_wind_stress;
use crate::tidal_forcing::interp_piecewise_linear;

/// Return `true` when `atm` supplies a valid non-empty wind time series.
#[inline]
pub fn has_wind_series(atm: &AtmosphereSeriesConfig) -> bool {
    !atm.times_sec.is_empty() && !atm.u_wind_ms.is_empty() && !atm.v_wind_ms.is_empty()
}

/// Interpolate `(u_wind, v_wind)` [m/s] from `atm` at time `t` [s].
#[inline]
pub fn sample_wind_ms(atm: &AtmosphereSeriesConfig, t: f64) -> (f64, f64) {
    (
        interp_piecewise_linear(&atm.times_sec, &atm.u_wind_ms, t),
        interp_piecewise_linear(&atm.times_sec, &atm.v_wind_ms, t),
    )
}

/// Interpolate surface atmospheric pressure `p_atm(t)` [Pa] if present.
#[inline]
pub fn sample_pressure_pa(atm: &AtmosphereSeriesConfig, t: f64) -> Option<f64> {
    if atm.times_sec.is_empty() {
        return None;
    }
    let p = atm.pressure_pa.as_ref()?;
    if p.is_empty() {
        return None;
    }
    Some(interp_piecewise_linear(&atm.times_sec, p, t))
}

/// Hydrostatic inverted-barometer sea-level adjustment `-(p_atm - p_ref) / (rho0 * g)` [m].
#[inline]
pub fn inverted_barometer_eta(pressure_pa: f64, ref_pressure_pa: f64, rho0: f64, g: f64) -> f64 {
    -(pressure_pa - ref_pressure_pa) / (rho0.max(1.0) * g.max(1.0e-6))
}

/// Evaluate active inverted-barometer elevation offset [m] if enabled on `cfg.atmosphere_series`.
#[inline]
pub fn eval_inverted_barometer_offset(cfg: &ScenarioConfig, t: f64) -> Option<f64> {
    let atm = cfg.atmosphere_series.as_ref()?;
    if !atm.inverted_barometer {
        return None;
    }
    let p_atm = sample_pressure_pa(atm, t)?;
    Some(inverted_barometer_eta(
        p_atm,
        atm.ref_pressure_pa,
        cfg.physics.rho0,
        cfg.physics.gravity,
    ))
}

/// Evaluate time-varying kinematic wind stress `(tau_x / rho0, tau_y / rho0)` [m^2/s^2] at `t`.
#[inline]
pub fn compute_series_wind_stress(cfg: &ScenarioConfig, t: f64) -> Option<(f64, f64)> {
    let atm = cfg.atmosphere_series.as_ref()?;
    if !has_wind_series(atm) {
        return None;
    }
    let (uw, vw) = sample_wind_ms(atm, t);
    Some(compute_wind_stress(
        uw,
        vw,
        cfg.physics.rho0,
        cfg.physics.wind.rho_air,
        &cfg.physics.wind.scheme,
    ))
}
