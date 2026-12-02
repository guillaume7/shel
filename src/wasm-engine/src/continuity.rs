//! Conservative flux-form continuity RHS (`ComputeContinuity` / `continuity.py`).
//!
//! Zero heap allocations: writes directly into caller-owned `rhs_eta` slice.

use crate::config::BoundaryConditionsConfig;
use crate::grid::Grid;

/// Compute `-div(H * U, H * V)` at T-points into `rhs_eta` (len `ny * nx`).
///
/// Exact parity with `src/python/shel/model/solvers/waterlevel/continuity.py`:
/// - When all 4 sides are open in `matlab` mode: computes strictly interior
///   `(1..ny-1, 1..nx-1)` with neighbor `mask_t` factors and leaves the outer
///   T-ring strictly `0.0` so ring-1 velocities see pre-OB `H_new == H_old`.
/// - When a subset of sides is open (or closed walls exist): computes full flux
///   divergence masked by `mask_t`, then zeroes only open boundary T-strips in
///   `matlab` mode so closed/freeslip walls conserve volume exactly.
pub fn compute_continuity_rhs(
    rhs_eta: &mut [f64],
    h: &[f64],
    u: &[f64],
    v: &[f64],
    grid: &Grid,
    bc: &BoundaryConditionsConfig,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let dx = grid.dx;
    let dy = grid.dy;
    let mt = &grid.mask_t;

    let matlab_mode = bc.is_matlab_mode();
    let open_w = matlab_mode && bc.sides.west.is_open();
    let open_e = matlab_mode && bc.sides.east.is_open();
    let open_s = matlab_mode && bc.sides.south.is_open();
    let open_n = matlab_mode && bc.sides.north.is_open();

    if open_w && open_e && open_s && open_n {
        // Exact MATLAB ComputeContinuity.m / continuity.py:48-89 path
        rhs_eta.fill(0.0);
        if ny > 2 && nx > 2 {
            let inv_dx = 1.0 / dx;
            let inv_dy = 1.0 / dy;
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let idx_c = grid.idx_t(j, i);
                    let mt_c = mt[idx_c] as f64;
                    if mt_c == 0.0 {
                        continue;
                    }
                    let h_c = h[idx_c];

                    let idx_e = grid.idx_t(j, i + 1);
                    let idx_w = grid.idx_t(j, i - 1);
                    let flux_e = (mt[idx_e] as f64)
                        * 0.5
                        * (h[idx_e] + h_c)
                        * u[grid.idx_u(j, i + 1)];
                    let flux_w = (mt[idx_w] as f64)
                        * 0.5
                        * (h_c + h[idx_w])
                        * u[grid.idx_u(j, i)];
                    let div_x = (flux_e - flux_w) * inv_dx;

                    let idx_n = grid.idx_t(j + 1, i);
                    let idx_s = grid.idx_t(j - 1, i);
                    let flux_n = (mt[idx_n] as f64)
                        * 0.5
                        * (h[idx_n] + h_c)
                        * v[grid.idx_v(j + 1, i)];
                    let flux_s = (mt[idx_s] as f64)
                        * 0.5
                        * (h_c + h[idx_s])
                        * v[grid.idx_v(j, i)];
                    let div_y = (flux_n - flux_s) * inv_dy;

                    rhs_eta[idx_c] = -mt_c * (div_x + div_y);
                }
            }
        }
        return;
    }

    // General path (closed/mixed/legacy): full C-grid flux divergence with mask_t
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;
    for j in 0..ny {
        for i in 0..nx {
            let idx_c = grid.idx_t(j, i);
            let mt_c = mt[idx_c] as f64;
            if mt_c == 0.0 {
                rhs_eta[idx_c] = 0.0;
                continue;
            }
            let h_c = h[idx_c];

            // West face i
            let h_uw = if i == 0 {
                h_c
            } else {
                0.5 * (h_c + h[grid.idx_t(j, i - 1)])
            };
            // East face i + 1
            let h_ue = if i + 1 == nx {
                h_c
            } else {
                0.5 * (h[grid.idx_t(j, i + 1)] + h_c)
            };
            let hu_w = h_uw * u[grid.idx_u(j, i)];
            let hu_e = h_ue * u[grid.idx_u(j, i + 1)];

            // South face j
            let h_vs = if j == 0 {
                h_c
            } else {
                0.5 * (h_c + h[grid.idx_t(j - 1, i)])
            };
            // North face j + 1
            let h_vn = if j + 1 == ny {
                h_c
            } else {
                0.5 * (h[grid.idx_t(j + 1, i)] + h_c)
            };
            let hv_s = h_vs * v[grid.idx_v(j, i)];
            let hv_n = h_vn * v[grid.idx_v(j + 1, i)];

            rhs_eta[idx_c] = -mt_c * ((hu_e - hu_w) * inv_dx + (hv_n - hv_s) * inv_dy);
        }
    }

    // Zero open boundary T-strips in MATLAB mode
    if open_w && nx > 0 {
        for j in 0..ny {
            rhs_eta[grid.idx_t(j, 0)] = 0.0;
        }
    }
    if open_e && nx > 0 {
        for j in 0..ny {
            rhs_eta[grid.idx_t(j, nx - 1)] = 0.0;
        }
    }
    if open_s && ny > 0 {
        for i in 0..nx {
            rhs_eta[grid.idx_t(0, i)] = 0.0;
        }
    }
    if open_n && ny > 0 {
        for i in 0..nx {
            rhs_eta[grid.idx_t(ny - 1, i)] = 0.0;
        }
    }
}
