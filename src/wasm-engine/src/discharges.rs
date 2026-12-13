//! Wave 5B (Epic E5.1): Point River Discharges & Conservative Tracer Mixing.
//!
//! Mirrors MOHID `ModuleDischarges` (`FLOW_COLUMN`, `SLOW_START`, `IS_OUTFLOW`, tracer property):
//! - Piecewise-linear flow hydrograph `Q(t)` [m^3/s] with linear `slow_start_sec` ramp.
//! - Continuity volume source `d(eta)/dt += Q(t) / (dx * dy)` in both explicit and ADI steppers.
//! - Conservative freshwater/pollutant concentration mixing when `tracer_conc` is supplied.

use crate::config::RiverDischargeConfig;
use crate::grid::Grid;
use crate::tidal_forcing::interp_piecewise_linear;

/// Evaluate instantaneous signed discharge `Q(t)` [m^3/s] (positive = inflow into water body).
#[inline]
pub fn eval_discharge_flow_m3s(d: &RiverDischargeConfig, t: f64) -> f64 {
    let mut q = interp_piecewise_linear(&d.times_sec, &d.flow_m3_s, t);
    if d.slow_start_sec > 0.0 {
        let ramp = (t / d.slow_start_sec).clamp(0.0, 1.0);
        q *= ramp;
    }
    if d.is_outflow {
        q = -q;
    }
    q
}

/// Evaluate discharge tracer concentration `C_river(t)` if supplied.
#[inline]
pub fn eval_discharge_tracer_conc(d: &RiverDischargeConfig, t: f64) -> Option<f64> {
    if d.times_sec.is_empty() {
        return None;
    }
    let conc = d.tracer_conc.as_ref()?;
    if conc.is_empty() {
        return None;
    }
    Some(interp_piecewise_linear(&d.times_sec, conc, t))
}

/// Add river continuity source terms `Q(t) / (dx * dy)` [m/s] to `rhs_eta`.
pub fn add_discharge_continuity_rhs(
    rhs_eta: &mut [f64],
    grid: &Grid,
    discharges: &[RiverDischargeConfig],
    t: f64,
) {
    if discharges.is_empty() {
        return;
    }
    let inv_area = 1.0 / (grid.dx * grid.dy);
    for d in discharges {
        if d.ix < grid.nx && d.iy < grid.ny {
            let idx = grid.idx_t(d.iy, d.ix);
            if grid.mask_t[idx] != 0 {
                rhs_eta[idx] += eval_discharge_flow_m3s(d, t) * inv_area;
            }
        }
    }
}

/// Sum water-level increment `dt_sub * Q(t) / (dx * dy)` [m] for ADI RHS cell `(iy, ix)`.
#[inline]
pub fn discharge_eta_increment_at(
    grid: &Grid,
    discharges: &[RiverDischargeConfig],
    iy: usize,
    ix: usize,
    t: f64,
    dt_sub: f64,
) -> f64 {
    if discharges.is_empty() {
        return 0.0;
    }
    let idx = grid.idx_t(iy, ix);
    if grid.mask_t[idx] == 0 {
        return 0.0;
    }
    let inv_area = dt_sub / (grid.dx * grid.dy);
    let mut sum = 0.0;
    for d in discharges {
        if d.iy == iy && d.ix == ix {
            sum += eval_discharge_flow_m3s(d, t) * inv_area;
        }
    }
    sum
}

/// Apply conservative tracer dilution/injection from active positive river inflows over `dt`.
///
/// Conservation check after hydrodynamic step updated `h` to `H_new = H_old + dh_in`:
///   H_new * C_new = H_old * C_old + dh_in * C_riv
///                 = (H_new - dh_in) * C_old + dh_in * C_riv
/// => C_new = C_old + (dh_in / H_new) * (C_riv - C_old).
pub fn apply_discharge_tracer_mixing(
    tracer: &mut [f64],
    h: &[f64],
    grid: &Grid,
    discharges: &[RiverDischargeConfig],
    t_mid: f64,
    dt: f64,
) {
    if discharges.is_empty() || dt <= 0.0 {
        return;
    }
    let inv_area = 1.0 / (grid.dx * grid.dy);
    for d in discharges {
        if d.ix >= grid.nx || d.iy >= grid.ny {
            continue;
        }
        let idx = grid.idx_t(d.iy, d.ix);
        if grid.mask_t[idx] == 0 {
            continue;
        }
        let q = eval_discharge_flow_m3s(d, t_mid);
        if q <= 0.0 {
            continue;
        }
        if let Some(c_riv) = eval_discharge_tracer_conc(d, t_mid) {
            let dh_in = q * dt * inv_area;
            let h_cell = h[idx].max(1.0e-12);
            let alpha = (dh_in / h_cell).clamp(0.0, 1.0);
            tracer[idx] += alpha * (c_riv - tracer[idx]);
        }
    }
}
