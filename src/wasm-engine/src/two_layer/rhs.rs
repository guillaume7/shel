//! Two-layer baroclinic momentum and thickness-continuity RHS evaluation.

use crate::config::ScenarioConfig;
use crate::grid::Grid;
use super::advection::{
    beckers_u5_advect_u, beckers_u5_advect_v, compute_layer_continuity_rhs,
    interp_u_to_v_cor4, interp_v_to_u_cor4,
};
use super::obc::{compute_wind_stress_pa, eval_wind_stress_at_y, loglaw_drag_accel};

#[inline]
pub(super) fn compute_c1(g_prime: f64, h1: f64, h2: f64) -> f64 {
    let denom = h1 + h2;
    if g_prime <= 0.0 || h1 <= 0.0 || h2 <= 0.0 || denom <= 0.0 {
        0.0
    } else {
        (g_prime * (h1 * h2) / denom).sqrt()
    }
}

/// Evaluate coupled continuity and momentum RHS for both layers into caller-owned scratch slices.
#[allow(clippy::too_many_arguments)]
pub(super) fn compute_two_layer_rhs(
    dh1: &mut [f64],
    du1: &mut [f64],
    dv1: &mut [f64],
    dh2: &mut [f64],
    du2: &mut [f64],
    dv2: &mut [f64],
    eta1: &mut [f64],
    eta2: &mut [f64],
    h1: &[f64],
    u1: &[f64],
    v1: &[f64],
    h2: &[f64],
    u2: &[f64],
    v2: &[f64],
    h2_0: &[f64],
    d: &[f64],
    grid: &Grid,
    cfg: &ScenarioConfig,
    rho1: f64,
    rho2: f64,
    g_prime: f64,
    r_interfacial: f64,
    h_min: f64,
) {
    let ny = grid.ny;
    let nx = grid.nx;
    let nt = grid.nt();
    let dx = grid.dx;
    let dy = grid.dy;
    let inv_dx = 1.0 / dx;
    let inv_dy = 1.0 / dy;

    let bc = &cfg.boundary_conditions;
    let physics = &cfg.physics;
    let g = physics.gravity;

    // 1. Compute instantaneous free-surface & pycnocline displacements
    for k in 0..nt {
        if grid.mask_t[k] != 0 {
            eta1[k] = (h1[k] + h2[k]) - d[k];
            eta2[k] = h2[k] - h2_0[k];
        } else {
            eta1[k] = 0.0;
            eta2[k] = 0.0;
        }
    }

    let adv_on = physics.advection.enabled;
    let beckers_u5 = physics.advection.scheme.eq_ignore_ascii_case("beckers_u5")
        || physics.advection.scheme.eq_ignore_ascii_case("u5_mp5");

    // 2. Exact flux-conservative continuity for both layers
    compute_layer_continuity_rhs(dh1, h1, u1, v1, grid, bc, beckers_u5);
    compute_layer_continuity_rhs(dh2, h2, u2, v2, grid, bc, beckers_u5);

    // 3. Coupled momentum tendencies
    du1.fill(0.0);
    dv1.fill(0.0);
    du2.fill(0.0);
    dv2.fill(0.0);

    let coriolis_on = physics.coriolis.enabled;
    let upwind = physics.advection.scheme.eq_ignore_ascii_case("upwind_first");
    let visc_on = physics.viscosity.enabled && physics.viscosity.nu > 0.0;
    let nu_visc = physics.viscosity.nu;
    let inv_dx2 = inv_dx * inv_dx;
    let inv_dy2 = inv_dy * inv_dy;

    let noslip_south = !bc.sides.south.is_open() && !bc.sides.south.is_freeslip() && bc.noslip_walls;
    let noslip_north = !bc.sides.north.is_open() && !bc.sides.north.is_freeslip() && bc.noslip_walls;
    let noslip_west = !bc.sides.west.is_open() && !bc.sides.west.is_freeslip() && bc.noslip_walls;
    let noslip_east = !bc.sides.east.is_open() && !bc.sides.east.is_freeslip() && bc.noslip_walls;

    let wind_on = physics.wind.enabled;
    let (tau_w_x_uniform, tau_w_y_uniform) = if wind_on {
        compute_wind_stress_pa(physics)
    } else {
        (0.0, 0.0)
    };
    let fric_scheme = physics.bottom_friction.scheme.to_ascii_lowercase();
    let linear_fric = fric_scheme == "linear" && physics.bottom_friction.linear_drag_r != 0.0;
    let loglaw_fric = fric_scheme == "loglaw_matlab" || fric_scheme == "loglaw";
    let r_bot = physics.bottom_friction.linear_drag_r;
    let lb = physics.bottom_friction.roughness_lb.max(1.0e-9);
    let karman = physics.bottom_friction.karman;
    let ly = (ny as f64) * dy;

    // ---- U-faces: j in 0..ny, i in 1..nx ----
    for j in 0..ny {
        let y_row = grid.y_origin + ((j as f64) + 0.5) * dy;
        let (tau_w_x, _) = if wind_on {
            eval_wind_stress_at_y(cfg, tau_w_x_uniform, tau_w_y_uniform, y_row, grid.y_origin, ly)
        } else {
            (0.0, 0.0)
        };

        for i in 1..nx {
            let iu = grid.idx_u(j, i);
            if grid.mask_u_flux[iu] == 0 {
                continue;
            }
            let it_r = grid.idx_t(j, i);
            let it_l = grid.idx_t(j, i - 1);

            // Pressure gradient
            let d_eta1_dx = (eta1[it_r] - eta1[it_l]) * inv_dx;
            let d_eta2_dx = (eta2[it_r] - eta2[it_l]) * inv_dx;
            let mut acc1 = -g * d_eta1_dx;
            let mut acc2 = -g * d_eta1_dx - g_prime * d_eta2_dx;

            let u1_c = u1[iu];
            let u2_c = u2[iu];
            let v1_u = 0.25
                * (v1[grid.idx_v(j, i - 1)]
                    + v1[grid.idx_v(j + 1, i - 1)]
                    + v1[grid.idx_v(j, i)]
                    + v1[grid.idx_v(j + 1, i)]);
            let v2_u = 0.25
                * (v2[grid.idx_v(j, i - 1)]
                    + v2[grid.idx_v(j + 1, i - 1)]
                    + v2[grid.idx_v(j, i)]
                    + v2[grid.idx_v(j + 1, i)]);

            // Coriolis (+f * v): 4th-order skew-symmetric Kronecker I_x^(4) (x) I_y^(4) in Beckers U5 mode
            if coriolis_on {
                let f_u = grid.f_u[iu];
                if beckers_u5 {
                    let v1_cor = interp_v_to_u_cor4(v1, grid, j, i, v1_u);
                    let v2_cor = interp_v_to_u_cor4(v2, grid, j, i, v2_u);
                    acc1 += f_u * v1_cor;
                    acc2 += f_u * v2_cor;
                } else {
                    acc1 += f_u * v1_u;
                    acc2 += f_u * v2_u;
                }
            }

            // Neighbor velocities for advection & viscosity
            if adv_on || visc_on {
                let u1_w = u1[grid.idx_u(j, i - 1)];
                let u1_e = u1[grid.idx_u(j, i + 1)];
                let u1_s = if j == 0 {
                    if noslip_south { -u1_c } else { u1_c }
                } else {
                    let iu_s = grid.idx_u(j - 1, i);
                    if grid.mask_u_flux[iu_s] != 0 {
                        u1[iu_s]
                    } else if bc.noslip_walls {
                        -u1_c
                    } else {
                        u1_c
                    }
                };
                let u1_n = if j + 1 == ny {
                    if noslip_north { -u1_c } else { u1_c }
                } else {
                    let iu_n = grid.idx_u(j + 1, i);
                    if grid.mask_u_flux[iu_n] != 0 {
                        u1[iu_n]
                    } else if bc.noslip_walls {
                        -u1_c
                    } else {
                        u1_c
                    }
                };

                let u2_w = u2[grid.idx_u(j, i - 1)];
                let u2_e = u2[grid.idx_u(j, i + 1)];
                let u2_s = if j == 0 {
                    if noslip_south { -u2_c } else { u2_c }
                } else {
                    let iu_s = grid.idx_u(j - 1, i);
                    if grid.mask_u_flux[iu_s] != 0 {
                        u2[iu_s]
                    } else if bc.noslip_walls {
                        -u2_c
                    } else {
                        u2_c
                    }
                };
                let u2_n = if j + 1 == ny {
                    if noslip_north { -u2_c } else { u2_c }
                } else {
                    let iu_n = grid.idx_u(j + 1, i);
                    if grid.mask_u_flux[iu_n] != 0 {
                        u2[iu_n]
                    } else if bc.noslip_walls {
                        -u2_c
                    } else {
                        u2_c
                    }
                };

                if adv_on {
                    if beckers_u5 {
                        acc1 -= beckers_u5_advect_u(
                            u1,
                            v1,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_south,
                            noslip_north,
                            inv_dx,
                            inv_dy,
                        );
                        acc2 -= beckers_u5_advect_u(
                            u2,
                            v2,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_south,
                            noslip_north,
                            inv_dx,
                            inv_dy,
                        );
                    } else if upwind {
                        let du1_dx = if u1_c >= 0.0 {
                            (u1_c - u1_w) * inv_dx
                        } else {
                            (u1_e - u1_c) * inv_dx
                        };
                        let du1_dy = if v1_u >= 0.0 {
                            (u1_c - u1_s) * inv_dy
                        } else {
                            (u1_n - u1_c) * inv_dy
                        };
                        acc1 -= u1_c * du1_dx + v1_u * du1_dy;

                        let du2_dx = if u2_c >= 0.0 {
                            (u2_c - u2_w) * inv_dx
                        } else {
                            (u2_e - u2_c) * inv_dx
                        };
                        let du2_dy = if v2_u >= 0.0 {
                            (u2_c - u2_s) * inv_dy
                        } else {
                            (u2_n - u2_c) * inv_dy
                        };
                        acc2 -= u2_c * du2_dx + v2_u * du2_dy;
                    } else {
                        acc1 -= u1_c * 0.5 * (u1_e - u1_w) * inv_dx
                            + v1_u * 0.5 * (u1_n - u1_s) * inv_dy;
                        acc2 -= u2_c * 0.5 * (u2_e - u2_w) * inv_dx
                            + v2_u * 0.5 * (u2_n - u2_s) * inv_dy;
                    }
                }

                if visc_on {
                    acc1 += nu_visc
                        * ((u1_e - 2.0 * u1_c + u1_w) * inv_dx2
                            + (u1_n - 2.0 * u1_c + u1_s) * inv_dy2);
                    acc2 += nu_visc
                        * ((u2_e - 2.0 * u2_c + u2_w) * inv_dx2
                            + (u2_n - 2.0 * u2_c + u2_s) * inv_dy2);
                }
            }

            // Interfacial drag ± r_i (u1 - u2)
            if r_interfacial > 0.0 {
                let drag = r_interfacial * (u1_c - u2_c);
                acc1 -= drag;
                acc2 += drag;
            }

            // Surface wind stress on layer 1
            if wind_on && tau_w_x != 0.0 {
                let h1_u = (0.5 * (h1[it_r] + h1[it_l])).max(h_min);
                acc1 += tau_w_x / (rho1 * h1_u);
            }

            // Bottom friction on layer 2
            if linear_fric {
                let h2_u = (0.5 * (h2[it_r] + h2[it_l])).max(h_min);
                acc2 -= (r_bot * u2_c) / h2_u;
            } else if loglaw_fric {
                let h2_u = (0.5 * (h2[it_r] + h2[it_l])).max(h_min);
                acc2 -= loglaw_drag_accel(u2_c, v2_u, h2_u, lb, karman);
            }

            du1[iu] = acc1;
            du2[iu] = acc2;
        }
    }

    // ---- V-faces: j in 1..ny, i in 0..nx ----
    for j in 1..ny {
        let y_face = grid.y_origin + (j as f64) * dy;
        let (_, tau_w_y) = if wind_on {
            eval_wind_stress_at_y(cfg, tau_w_x_uniform, tau_w_y_uniform, y_face, grid.y_origin, ly)
        } else {
            (0.0, 0.0)
        };

        for i in 0..nx {
            let iv = grid.idx_v(j, i);
            if grid.mask_v_flux[iv] == 0 {
                continue;
            }
            let it_n = grid.idx_t(j, i);
            let it_s = grid.idx_t(j - 1, i);

            // Pressure gradient
            let d_eta1_dy = (eta1[it_n] - eta1[it_s]) * inv_dy;
            let d_eta2_dy = (eta2[it_n] - eta2[it_s]) * inv_dy;
            let mut acc1 = -g * d_eta1_dy;
            let mut acc2 = -g * d_eta1_dy - g_prime * d_eta2_dy;

            let v1_c = v1[iv];
            let v2_c = v2[iv];
            let u1_v = 0.25
                * (u1[grid.idx_u(j - 1, i)]
                    + u1[grid.idx_u(j - 1, i + 1)]
                    + u1[grid.idx_u(j, i)]
                    + u1[grid.idx_u(j, i + 1)]);
            let u2_v = 0.25
                * (u2[grid.idx_u(j - 1, i)]
                    + u2[grid.idx_u(j - 1, i + 1)]
                    + u2[grid.idx_u(j, i)]
                    + u2[grid.idx_u(j, i + 1)]);

            // Coriolis (-f * u): 4th-order skew-symmetric Kronecker I_x^(4) (x) I_y^(4) in Beckers U5 mode
            if coriolis_on {
                let f_v = grid.f_v[iv];
                if beckers_u5 {
                    let u1_cor = interp_u_to_v_cor4(u1, grid, j, i, u1_v);
                    let u2_cor = interp_u_to_v_cor4(u2, grid, j, i, u2_v);
                    acc1 -= f_v * u1_cor;
                    acc2 -= f_v * u2_cor;
                } else {
                    acc1 -= f_v * u1_v;
                    acc2 -= f_v * u2_v;
                }
            }

            // Neighbor velocities for advection & viscosity
            if adv_on || visc_on {
                let v1_s = v1[grid.idx_v(j - 1, i)];
                let v1_n = v1[grid.idx_v(j + 1, i)];
                let v1_w = if i == 0 {
                    if noslip_west { -v1_c } else { v1_c }
                } else {
                    let iv_w = grid.idx_v(j, i - 1);
                    if grid.mask_v_flux[iv_w] != 0 {
                        v1[iv_w]
                    } else if bc.noslip_walls {
                        -v1_c
                    } else {
                        v1_c
                    }
                };
                let v1_e = if i + 1 == nx {
                    if noslip_east { -v1_c } else { v1_c }
                } else {
                    let iv_e = grid.idx_v(j, i + 1);
                    if grid.mask_v_flux[iv_e] != 0 {
                        v1[iv_e]
                    } else if bc.noslip_walls {
                        -v1_c
                    } else {
                        v1_c
                    }
                };

                let v2_s = v2[grid.idx_v(j - 1, i)];
                let v2_n = v2[grid.idx_v(j + 1, i)];
                let v2_w = if i == 0 {
                    if noslip_west { -v2_c } else { v2_c }
                } else {
                    let iv_w = grid.idx_v(j, i - 1);
                    if grid.mask_v_flux[iv_w] != 0 {
                        v2[iv_w]
                    } else if bc.noslip_walls {
                        -v2_c
                    } else {
                        v2_c
                    }
                };
                let v2_e = if i + 1 == nx {
                    if noslip_east { -v2_c } else { v2_c }
                } else {
                    let iv_e = grid.idx_v(j, i + 1);
                    if grid.mask_v_flux[iv_e] != 0 {
                        v2[iv_e]
                    } else if bc.noslip_walls {
                        -v2_c
                    } else {
                        v2_c
                    }
                };

                if adv_on {
                    if beckers_u5 {
                        acc1 -= beckers_u5_advect_v(
                            u1,
                            v1,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_west,
                            noslip_east,
                            inv_dx,
                            inv_dy,
                        );
                        acc2 -= beckers_u5_advect_v(
                            u2,
                            v2,
                            grid,
                            j,
                            i,
                            bc.noslip_walls,
                            noslip_west,
                            noslip_east,
                            inv_dx,
                            inv_dy,
                        );
                    } else if upwind {
                        let dv1_dx = if u1_v >= 0.0 {
                            (v1_c - v1_w) * inv_dx
                        } else {
                            (v1_e - v1_c) * inv_dx
                        };
                        let dv1_dy = if v1_c >= 0.0 {
                            (v1_c - v1_s) * inv_dy
                        } else {
                            (v1_n - v1_c) * inv_dy
                        };
                        acc1 -= u1_v * dv1_dx + v1_c * dv1_dy;

                        let dv2_dx = if u2_v >= 0.0 {
                            (v2_c - v2_w) * inv_dx
                        } else {
                            (v2_e - v2_c) * inv_dx
                        };
                        let dv2_dy = if v2_c >= 0.0 {
                            (v2_c - v2_s) * inv_dy
                        } else {
                            (v2_n - v2_c) * inv_dy
                        };
                        acc2 -= u2_v * dv2_dx + v2_c * dv2_dy;
                    } else {
                        acc1 -= u1_v * 0.5 * (v1_e - v1_w) * inv_dx
                            + v1_c * 0.5 * (v1_n - v1_s) * inv_dy;
                        acc2 -= u2_v * 0.5 * (v2_e - v2_w) * inv_dx
                            + v2_c * 0.5 * (v2_n - v2_s) * inv_dy;
                    }
                }

                if visc_on {
                    acc1 += nu_visc
                        * ((v1_e - 2.0 * v1_c + v1_w) * inv_dx2
                            + (v1_n - 2.0 * v1_c + v1_s) * inv_dy2);
                    acc2 += nu_visc
                        * ((v2_e - 2.0 * v2_c + v2_w) * inv_dx2
                            + (v2_n - 2.0 * v2_c + v2_s) * inv_dy2);
                }
            }

            // Interfacial drag ± r_i (v1 - v2)
            if r_interfacial > 0.0 {
                let drag = r_interfacial * (v1_c - v2_c);
                acc1 -= drag;
                acc2 += drag;
            }

            // Surface wind stress on layer 1
            if wind_on && tau_w_y != 0.0 {
                let h1_v = (0.5 * (h1[it_n] + h1[it_s])).max(h_min);
                acc1 += tau_w_y / (rho1 * h1_v);
            }

            // Bottom friction on layer 2
            if linear_fric {
                let h2_v = (0.5 * (h2[it_n] + h2[it_s])).max(h_min);
                acc2 -= (r_bot * v2_c) / h2_v;
            } else if loglaw_fric {
                let h2_v = (0.5 * (h2[it_n] + h2[it_s])).max(h_min);
                acc2 -= loglaw_drag_accel(v2_c, u2_v, h2_v, lb, karman);
            }

            dv1[iv] = acc1;
            dv2[iv] = acc2;
        }
    }
    let _ = rho2; // bottom friction kinematic form matches SHEL single-layer convention
}

