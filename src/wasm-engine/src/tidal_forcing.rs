//! Wave 5B (Epic E5.1): Stage 1 MOHID-compatible Open-Boundary Tidal Forcing.
//!
//! Supports both multi-constituent harmonic synthesis
//!   eta(t) = ref_level_m + sum_k A_k * cos(omega_k * t - g_k)
//! and clamped piecewise-linear water-level time series, plus uniform
//! atmospheric inverted-barometer offset when configured.
//!
//! Preserves 100% bit-exact legacy `ExternalEtaConfig` behavior when v3 tidal
//! forcing and inverted barometer are inactive.

use std::f64::consts::PI;

use crate::config::{ExternalEtaConfig, ScenarioConfig, TidalBoundaryForcingConfig};

/// Canonical Doodson/Schureman angular speeds [rad/s] for standard tidal constituents.
pub fn standard_constituent_omega_rad_s(name: &str) -> Option<f64> {
    match name.trim().to_ascii_uppercase().as_str() {
        "M2" => Some(1.405_189_025e-4),
        "S2" => Some(1.454_441_043e-4),
        "N2" => Some(1.378_796_995e-4),
        "K2" => Some(1.458_423_172e-4),
        "K1" => Some(7.292_115_836e-5),
        "O1" => Some(6.759_774_415e-5),
        "P1" => Some(7.252_294_598e-5),
        "Q1" => Some(6.495_854_113e-5),
        "M4" => Some(2.810_378_050e-4),
        "MS4" => Some(2.859_630_068e-4),
        _ => None,
    }
}

/// Clamped O(log N) piecewise-linear time-series interpolation.
pub fn interp_piecewise_linear(times: &[f64], values: &[f64], t: f64) -> f64 {
    let n = times.len().min(values.len());
    if n == 0 {
        return 0.0;
    }
    if n == 1 || t <= times[0] {
        return values[0];
    }
    if t >= times[n - 1] {
        return values[n - 1];
    }
    let idx = times[..n].partition_point(|&ti| ti <= t);
    if idx == 0 {
        return values[0];
    }
    if idx >= n {
        return values[n - 1];
    }
    let t0 = times[idx - 1];
    let t1 = times[idx];
    let span = t1 - t0;
    if span <= 0.0 {
        return values[idx];
    }
    let alpha = ((t - t0) / span).clamp(0.0, 1.0);
    values[idx - 1] + alpha * (values[idx] - values[idx - 1])
}

/// Evaluate configured `TidalBoundaryForcingConfig` at model time `t` [s].
pub fn eval_tidal_boundary_eta(tf: &TidalBoundaryForcingConfig, t: f64) -> f64 {
    if tf.mode.eq_ignore_ascii_case("timeseries") {
        return tf.ref_level_m + interp_piecewise_linear(&tf.series_times_sec, &tf.series_eta_m, t);
    }
    let mut sum = tf.ref_level_m;
    for c in &tf.constituents {
        let omega = if c.omega_rad_s > 0.0 {
            c.omega_rad_s
        } else {
            standard_constituent_omega_rad_s(&c.name).unwrap_or(0.0)
        };
        if omega != 0.0 && c.amplitude_m != 0.0 {
            let phase_rad = c.phase_deg.to_radians();
            sum += c.amplitude_m * (omega * t - phase_rad).cos();
        }
    }
    sum
}

/// Return `Some(eta)` if `cfg.tidal_forcing` applies to `side_name`, else `None`.
pub fn eval_tidal_forcing_for_side(cfg: &ScenarioConfig, side_name: &str, t: f64) -> Option<f64> {
    let tf = cfg.tidal_forcing.as_ref()?;
    if tf
        .edges
        .iter()
        .any(|edge| edge.eq_ignore_ascii_case(side_name))
    {
        Some(eval_tidal_boundary_eta(tf, t))
    } else {
        None
    }
}

/// Exact legacy v1/v2 sinusoidal external elevation formula.
#[inline]
pub fn eval_legacy_external_eta(ext: &ExternalEtaConfig, t: f64) -> f64 {
    if !ext.enabled || ext.period_sec <= 0.0 {
        return 0.0;
    }
    ext.amplitude * (2.0 * PI * t / ext.period_sec + ext.phase_rad).sin()
}

/// Unified single-source-of-truth resolver for open-boundary external elevation `(active, eta_ext)`.
///
/// Fast-path guarantees zero extra operations and bit-exact v1/v2 parity when
/// neither `tidal_forcing` nor `inverted_barometer` is active.
#[inline]
pub fn resolve_side_external_eta(cfg: &ScenarioConfig, side_name: &str, t: f64) -> (bool, f64) {
    let scfg = cfg.boundary_conditions.side(side_name);
    let v3_tide = eval_tidal_forcing_for_side(cfg, side_name, t);
    let ib_eta = crate::atmosphere::eval_inverted_barometer_offset(cfg, t);

    if v3_tide.is_none() && ib_eta.is_none() {
        return (
            scfg.external_eta.enabled,
            eval_legacy_external_eta(&scfg.external_eta, t),
        );
    }

    let eta_base = match v3_tide {
        Some(e) => e,
        None => eval_legacy_external_eta(&scfg.external_eta, t),
    };
    let eta_ext = match ib_eta {
        Some(ib) => eta_base + ib,
        None => eta_base,
    };
    (true, eta_ext)
}
