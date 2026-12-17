//! Initial condition builders for bathymetry, elevation, velocity, and tracers.
//!
//! Matches calibrated Python/MATLAB SHEL presets while supporting rich coastal
//! and wetting-and-drying scenarios for the Web Laboratory.

use std::collections::HashMap;
use std::f64::consts::PI;

use crate::config::ScenarioConfig;
use crate::grid::Grid;

fn param(map: &HashMap<String, f64>, keys: &[&str], default: f64) -> f64 {
    for &k in keys {
        if let Some(&v) = map.get(k) {
            if v.is_finite() {
                return v;
            }
        }
    }
    default
}

fn param_opt(map: &HashMap<String, f64>, keys: &[&str]) -> Option<f64> {
    for &k in keys {
        if let Some(&v) = map.get(k) {
            if v.is_finite() {
                return Some(v);
            }
        }
    }
    None
}

/// Build bathymetry `d` on T-grid `(ny, nx)`.
/// Positive `d` is underwater depth; negative `d` is land/emerged terrain.
pub fn build_bathymetry(cfg: &ScenarioConfig, grid: &Grid) -> Vec<f64> {
    let nt = grid.nt();
    let p = &cfg.bathymetry.params;
    let preset = cfg.bathymetry.preset.to_ascii_lowercase();
    let lx = (grid.nx as f64) * grid.dx;
    let ly = (grid.ny as f64) * grid.dy;
    let xc_def = grid.x_origin + 0.5 * lx;
    let yc_def = grid.y_origin + 0.5 * ly;
    let wd = cfg.wetting_drying.enabled;

    if preset == "custom" {
        if let Some(ref custom) = cfg.bathymetry.custom_depth {
            if custom.len() == nt {
                return custom.clone();
            }
        }
    }

    let mut d = vec![0.0; nt];

    match preset.as_str() {
        "flat" => {
            let depth0 = param(p, &["depth0", "depth"], 100.0);
            d.fill(depth0);
        }
        "bump" | "gaussian_bump" => {
            let depth0 = param(p, &["depth0", "depth"], 1000.0);
            let amp = param(p, &["amp", "amplitude"], 200.0);
            let xc = param(p, &["x0", "x_center", "xCenter"], xc_def);
            let yc = param(p, &["y0", "y_center", "yCenter"], yc_def);
            let x_span = ((grid.nx.saturating_sub(1)) as f64 * grid.dx).max(grid.dx);
            let y_span = ((grid.ny.saturating_sub(1)) as f64 * grid.dy).max(grid.dy);
            if let Some(sigma) = param_opt(p, &["sigma"]) {
                let s = sigma.max(1e-6);
                for idx in 0..nt {
                    let dx_c = grid.x_t[idx] - xc;
                    let dy_c = grid.y_t[idx] - yc;
                    let val = depth0 - amp * (-(dx_c * dx_c + dy_c * dy_c) / (2.0 * s * s)).exp();
                    d[idx] = if wd { val } else { val.max(1.0) };
                }
            } else {
                let sx = param(p, &["sx"], 0.2) * x_span;
                let sy = param(p, &["sy"], 0.2) * y_span;
                for idx in 0..nt {
                    let rx = (grid.x_t[idx] - xc) / sx.max(1e-6);
                    let ry = (grid.y_t[idx] - yc) / sy.max(1e-6);
                    d[idx] = depth0 - amp * (-(rx * rx + ry * ry)).exp();
                }
            }
        }
        "seamount" => {
            let depth0 = param(p, &["depth0", "depth"], 120.0);
            let amp = param(p, &["amp", "amplitude"], 60.0);
            let sigma = param(p, &["sigma"], 0.15 * lx.min(ly)).max(1e-6);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            for idx in 0..nt {
                let dx_c = grid.x_t[idx] - xc;
                let dy_c = grid.y_t[idx] - yc;
                let val = depth0 - amp * (-(dx_c * dx_c + dy_c * dy_c) / (2.0 * sigma * sigma)).exp();
                d[idx] = if wd { val } else { val.max(1.0) };
            }
        }
        "step" => {
            // MATLAB makestep slanted shelf (step.py parity)
            let depth_shallow = param(p, &["depth_shallow", "depthShallow", "shallow"], 100.0);
            let depth_deep = param(p, &["depth_deep", "depthDeep", "deep", "depth0"], 1000.0);
            let vertical = param(p, &["vertical"], 0.0) > 0.5;
            if vertical {
                let x_frac = param(p, &["x_frac", "xFrac"], 0.3);
                let cutoff = (x_frac * (grid.nx as f64)) as usize;
                for j in 0..grid.ny {
                    for i in 0..grid.nx {
                        d[grid.idx_t(j, i)] = if i < cutoff { depth_shallow } else { depth_deep };
                    }
                }
            } else {
                let j0 = (grid.ny as f64) / 5.0;
                for j in 0..grid.ny {
                    let y1 = (j + 1) as f64;
                    for i in 0..grid.nx {
                        let x1 = (i + 1) as f64;
                        d[grid.idx_t(j, i)] = if y1 < 0.9 * x1 + j0 {
                            depth_shallow
                        } else {
                            depth_deep
                        };
                    }
                }
            }
        }
        "island" => {
            let depth0 = param(p, &["depth0", "depth"], 100.0);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            let radius = param_opt(p, &["radius"]).unwrap_or_else(|| {
                let r_frac = param(p, &["radius_frac", "radiusFrac"], 0.14);
                r_frac * lx.min(ly)
            });
            if wd {
                // Continuous emerged island terrain for wetting & drying
                let peak = param(p, &["peak_height", "peakHeight", "amp"], depth0 + 2.5);
                let r_scale = radius.max(grid.dx);
                for idx in 0..nt {
                    let dx_c = grid.x_t[idx] - xc;
                    let dy_c = grid.y_t[idx] - yc;
                    let r2 = dx_c * dx_c + dy_c * dy_c;
                    d[idx] = depth0 - peak * (-r2 / (2.0 * r_scale * r_scale)).exp();
                }
            } else {
                // Static land sentinel (-99)
                let land_val = param(p, &["land_value", "landValue"], -99.0);
                for idx in 0..nt {
                    let dx_c = grid.x_t[idx] - xc;
                    let dy_c = grid.y_t[idx] - yc;
                    let r = (dx_c * dx_c + dy_c * dy_c).sqrt();
                    d[idx] = if r <= radius { land_val } else { depth0 };
                }
            }
        }
        "sloping_beach" | "sloping" => {
            let depth_deep = param(p, &["depth_deep", "depthDeep", "depthMax", "depth0"], 10.0);
            let default_shallow = if wd { -2.0 } else { 1.0 };
            let depth_shallow =
                param(p, &["depth_shallow", "depthShallow", "depthMin"], default_shallow);
            let along_y = param(p, &["along_y", "alongY", "direction"], 0.0) > 0.5;
            for j in 0..grid.ny {
                for i in 0..grid.nx {
                    let idx = grid.idx_t(j, i);
                    let frac = if along_y {
                        (grid.y_t[idx] - grid.y_origin) / ly.max(1e-12)
                    } else {
                        (grid.x_t[idx] - grid.x_origin) / lx.max(1e-12)
                    };
                    d[idx] = depth_deep + (depth_shallow - depth_deep) * frac;
                }
            }
        }
        "shelf_slope" => {
            // Flat abyssal ocean on west (x <= x_toe) smoothly shoaling up a continental slope
            // onto a shallow eastern shelf (ideal for 2DV internal solitary wave fission & shoaling bolus).
            let depth_deep = param(p, &["depth_deep", "depthDeep", "depth0"], 80.0);
            let depth_shallow = param(p, &["depth_shallow", "depthShallow"], 24.0);
            let x_toe_frac = param(p, &["x_toe_frac", "xToeFrac"], 0.62).clamp(0.05, 0.90);
            let x_shelf_frac = param(p, &["x_shelf_frac", "xShelfFrac"], 0.92).clamp(x_toe_frac + 0.02, 1.0);
            for j in 0..grid.ny {
                for i in 0..grid.nx {
                    let idx = grid.idx_t(j, i);
                    let xf = (grid.x_t[idx] - grid.x_origin) / lx.max(1e-12);
                    let s = if xf <= x_toe_frac {
                        0.0
                    } else if xf >= x_shelf_frac {
                        1.0
                    } else {
                        let t = (xf - x_toe_frac) / (x_shelf_frac - x_toe_frac);
                        0.5 * (1.0 - (PI * t).cos())
                    };
                    d[idx] = (depth_deep + (depth_shallow - depth_deep) * s).max(1.0);
                }
            }
        }
        "canyon" => {
            let depth_shelf = param(p, &["depth_shelf", "depthShelf", "depth0"], 50.0);
            let depth_deep = param(p, &["depth_deep", "depthDeep"], 400.0);
            let canyon_depth = param(p, &["canyon_depth", "canyonDepth", "amp"], 200.0);
            let canyon_width =
                param(p, &["canyon_width", "canyonWidth", "sigma"], 0.12 * ly).max(1e-6);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            for j in 0..grid.ny {
                for i in 0..grid.nx {
                    let idx = grid.idx_t(j, i);
                    let x_frac = (grid.x_t[idx] - grid.x_origin) / lx.max(1e-12);
                    // Continental slope transitioning smoothly from shelf (west) to deep (east)
                    let slope = 0.5 * (1.0 + ((x_frac - 0.45) * 10.0).tanh());
                    let base = depth_shelf + (depth_deep - depth_shelf) * slope;
                    let dy_c = grid.y_t[idx] - yc;
                    let canyon_axis = (-(dy_c * dy_c) / (2.0 * canyon_width * canyon_width)).exp();
                    let canyon_reach = 0.5 * (1.0 + ((x_frac - 0.15) * 12.0).tanh());
                    d[idx] = base + canyon_depth * canyon_axis * canyon_reach;
                }
            }
        }
        _ => {
            let depth0 = param(p, &["depth0", "depth"], 100.0);
            d.fill(depth0);
        }
    }

    d
}

/// Build initial free-surface elevation `eta` (before optional `geostrophic_from_u`).
pub fn build_elevation(cfg: &ScenarioConfig, grid: &Grid) -> Vec<f64> {
    let nt = grid.nt();
    let p = &cfg.initial_elevation.params;
    let preset = cfg.initial_elevation.preset.to_ascii_lowercase();
    let lx = (grid.nx as f64) * grid.dx;
    let ly = (grid.ny as f64) * grid.dy;
    let xc_def = grid.x_origin + 0.5 * lx;
    let yc_def = grid.y_origin + 0.5 * ly;

    if preset == "custom" {
        if let Some(ref custom) = cfg.initial_elevation.custom_eta {
            if custom.len() == nt {
                return custom.clone();
            }
        }
    }

    let mut eta = vec![0.0; nt];

    match preset.as_str() {
        "flat" | "geostrophic_from_u" => {
            let eta0 = param(p, &["eta0", "initial_elevation", "value"], 0.0);
            eta.fill(eta0);
        }
        "gaussian" | "gaussian_bump" | "gaussian_depression" => {
            let sign = if preset == "gaussian_depression" { -1.0 } else { 1.0 };
            let amp = sign * param(p, &["amp", "amplitude"], 0.5);
            let sigma = param(p, &["sigma"], 0.15 * lx.min(ly)).max(1e-12);
            let sx = param(p, &["sigma_x", "sigmaX"], sigma).max(1e-12);
            let sy = param(p, &["sigma_y", "sigmaY"], sigma).max(1e-12);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            // Exact MATLAB bumpmap.m / waterlevel.py parity: exp(-((x-xc)^2/sx^2 + (y-yc)^2/sy^2))
            for idx in 0..nt {
                let dx_c = grid.x_t[idx] - xc;
                let dy_c = grid.y_t[idx] - yc;
                let exponent = (dx_c * dx_c) / (sx * sx) + (dy_c * dy_c) / (sy * sy);
                eta[idx] = amp * (-exponent).exp();
            }
        }
        "dipole" => {
            let amp = param(p, &["amp", "amplitude"], 0.5);
            let sigma = param(p, &["sigma"], 0.12 * lx.min(ly)).max(1e-12);
            let sep = param(p, &["separation", "sep"], 0.25 * lx);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            let s2 = sigma * sigma;
            for idx in 0..nt {
                let dy_c = grid.y_t[idx] - yc;
                let dx1 = grid.x_t[idx] - (xc - 0.5 * sep);
                let dx2 = grid.x_t[idx] - (xc + 0.5 * sep);
                eta[idx] = amp * (-(dx1 * dx1 + dy_c * dy_c) / s2).exp()
                    - amp * (-(dx2 * dx2 + dy_c * dy_c) / s2).exp();
            }
        }
        "turbulent_eddies" => {
            // Deterministic band-limited doubly-periodic random-phase Fourier streamfunction
            // for 2D decaying turbulence, inverse energy cascade & Rhines beta-plane zonal jets.
            let amp = param(p, &["amp", "amplitude"], 0.35);
            let k_min = param(p, &["k_min", "kMin"], 4.0).max(1.0) as i32;
            let k_max = param(p, &["k_max", "kMax"], 9.0).max(k_min as f64) as i32;
            let seed = param(p, &["seed"], 42.0) as u64;
            let lx_safe = lx.max(1e-6);
            let ly_safe = ly.max(1e-6);
            // Effective interior periodic span matches 1-cell periodic halo (`nx-2` x `ny-2`)
            let lx_per = if grid.nx >= 4 {
                ((grid.nx - 2) as f64) * grid.dx
            } else {
                lx_safe
            };
            let ly_per = if grid.ny >= 4 {
                ((grid.ny - 2) as f64) * grid.dy
            } else {
                ly_safe
            };

            let mut state = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).wrapping_add(0xBF58_476D_1CE4_E5B9);
            let mut next_unit = || -> f64 {
                state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
                let mut z = state;
                z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
                z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
                z ^= z >> 31;
                (z >> 11) as f64 / ((1u64 << 53) as f64)
            };

            let mut modes: Vec<(f64, f64, f64, f64)> = Vec::new();
            for mx in -k_max..=k_max {
                for ny_m in 0..=k_max {
                    if ny_m == 0 && mx <= 0 {
                        continue;
                    }
                    let k2 = mx * mx + ny_m * ny_m;
                    if k2 < k_min * k_min || k2 > k_max * k_max {
                        continue;
                    }
                    let kmag = (k2 as f64).sqrt();
                    let w = 1.0 / kmag;
                    let phase = 2.0 * PI * next_unit();
                    modes.push((
                        2.0 * PI * (mx as f64) / lx_per,
                        2.0 * PI * (ny_m as f64) / ly_per,
                        w,
                        phase,
                    ));
                }
            }
            let mut max_abs = 0.0_f64;
            for idx in 0..nt {
                let x = grid.x_t[idx] - grid.x_origin;
                let y = grid.y_t[idx] - grid.y_origin;
                let mut acc = 0.0_f64;
                for &(kx, ky, w, ph) in &modes {
                    acc += w * (kx * x + ky * y + ph).cos();
                }
                eta[idx] = acc;
                max_abs = max_abs.max(acc.abs());
            }
            if max_abs > 1.0e-12 {
                let scale = amp / max_abs;
                for val in &mut eta {
                    *val *= scale;
                }
            }
        }
        "vortex_merger" => {
            // Two like-signed (co-rotating) Gaussian elevation anomalies separated by `sep`
            // for 2D geostrophic Fujiwhara vortex merger & inverse energy cascade.
            let amp = param(p, &["amp", "amplitude"], 0.35);
            let sigma = param(p, &["sigma"], 0.08 * lx.min(ly)).max(1e-12);
            let sep = param(p, &["separation", "sep"], 2.4 * sigma);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            let s2 = sigma * sigma;
            for idx in 0..nt {
                let dy_c = grid.y_t[idx] - yc;
                let dx1 = grid.x_t[idx] - (xc - 0.5 * sep);
                let dx2 = grid.x_t[idx] - (xc + 0.5 * sep);
                eta[idx] = amp * (-(dx1 * dx1 + dy_c * dy_c) / s2).exp()
                    + amp * (-(dx2 * dx2 + dy_c * dy_c) / s2).exp();
            }
        }
        "solitary_wave" => {
            // Exact Peregrine / KdV solitary wave: eta(x) = A * sech^2(kappa * (x - x0)),
            // with kappa = sqrt(3*A / (4*H0^3)).
            let amp = param(p, &["amp", "amplitude"], 0.25).max(1e-6);
            let h0 = param(
                &cfg.bathymetry.params,
                &["depth0", "depth"],
                param(p, &["depth0", "h0"], 1.0),
            )
            .max(1e-4);
            let xc = param(p, &["x_center", "xCenter", "x0"], grid.x_origin + 0.22 * lx);
            let kappa = (3.0 * amp / (4.0 * h0 * h0 * h0)).sqrt();
            for idx in 0..nt {
                let arg = kappa * (grid.x_t[idx] - xc);
                let sech = 1.0 / arg.cosh();
                eta[idx] = amp * sech * sech;
            }
        }
        "dam_break" => {
            let amp = param(p, &["amp", "amplitude", "height"], 0.5);
            let split_x = param(
                p,
                &["x_split", "xSplit", "x_center", "xCenter"],
                grid.x_origin + 0.35 * lx,
            );
            let smooth = param(p, &["width", "smooth"], 0.0);
            for idx in 0..nt {
                let x = grid.x_t[idx];
                if smooth > 0.0 {
                    eta[idx] = 0.5 * amp * (1.0 - ((x - split_x) / smooth).tanh());
                } else {
                    eta[idx] = if x < split_x { amp } else { 0.0 };
                }
            }
        }
        "plane_wave" | "sinusoidal" => {
            let amp = param(p, &["amp", "amplitude"], 0.4);
            let wavelength = param(p, &["wavelength", "wavelength_x", "wavelengthX"], 0.5 * lx).max(1e-6);
            let angle_rad = param(p, &["angle_deg", "angleDeg"], 0.0) * PI / 180.0;
            let phase = param(p, &["phase", "phaseRad"], 0.0);
            let k = 2.0 * PI / wavelength;
            let ca = angle_rad.cos();
            let sa = angle_rad.sin();
            if let Some(sigma) = param_opt(p, &["packet_sigma", "packetSigma", "sigma"]) {
                // Localized solitary / Gaussian plane-wave pulse (great for beach run-up)
                let xc = param(p, &["x_center", "xCenter", "x0"], grid.x_origin + 0.25 * lx);
                let s2 = sigma.max(1e-6).powi(2);
                for idx in 0..nt {
                    let s = (grid.x_t[idx] - xc) * ca + (grid.y_t[idx] - yc_def) * sa;
                    eta[idx] = amp * (-(s * s) / s2).exp();
                }
            } else {
                for idx in 0..nt {
                    let proj = (grid.x_t[idx] - grid.x_origin) * ca
                        + (grid.y_t[idx] - grid.y_origin) * sa;
                    eta[idx] = amp * (k * proj + phase).sin();
                }
            }
        }
        _ => {}
    }

    eta
}

/// Build initial staggered velocities `(u, v)`.
pub fn build_velocities(
    cfg: &ScenarioConfig,
    grid: &Grid,
    eta: &[f64],
) -> (Vec<f64>, Vec<f64>) {
    let ny = grid.ny;
    let nx = grid.nx;
    let mut u = vec![0.0; grid.nu()];
    let mut v = vec![0.0; grid.nv()];
    let p = &cfg.initial_velocity.params;
    let preset = cfg.initial_velocity.preset.to_ascii_lowercase();
    let lx = (nx as f64) * grid.dx;
    let ly = (ny as f64) * grid.dy;
    let xc_def = grid.x_origin + 0.5 * lx;
    let yc_def = grid.y_origin + 0.5 * ly;

    match preset.as_str() {
        "zero" => {}
        "uniform_jet" | "uniform" => {
            let u0 = param(p, &["u0", "u", "u_jet", "uJet"], 0.0);
            let v0 = param(p, &["v0", "v"], 0.0);
            let jet_width = param(p, &["jet_width", "jetWidth", "width"], 0.0);
            if jet_width > 0.0 {
                let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
                for j in 0..ny {
                    let y = grid.y_origin + (j as f64 + 0.5) * grid.dy;
                    let prof = (-((y - yc) / jet_width).powi(2)).exp();
                    for i in 0..=nx {
                        u[grid.idx_u(j, i)] = u0 * prof;
                    }
                }
                v.fill(v0);
            } else {
                u.fill(u0);
                v.fill(v0);
            }
        }
        "geostrophic_gyre" | "geostrophic" => {
            // If analytical Gaussian parameters are available and elevation is gaussian,
            // match `geostrophic.py` exact parametric ugeo/vgeo; otherwise use C-grid FD balance.
            let g = cfg.physics.gravity;
            let elev_preset = cfg.initial_elevation.preset.to_ascii_lowercase();
            if elev_preset == "gaussian" || elev_preset == "gaussian_bump" {
                let ep = &cfg.initial_elevation.params;
                let sigma_def = param(ep, &["sigma"], 0.15 * lx.min(ly)).max(1e-12);
                let sx = param(p, &["sigma_x", "sigmaX"], param(ep, &["sigma_x", "sigmaX"], sigma_def)).max(1e-12);
                let sy = param(p, &["sigma_y", "sigmaY"], param(ep, &["sigma_y", "sigmaY"], sigma_def)).max(1e-12);
                let xc = param(ep, &["x_center", "xCenter", "x0"], xc_def);
                let yc = param(ep, &["y_center", "yCenter", "y0"], yc_def);
                let mut ug = vec![0.0; grid.nt()];
                let mut vg = vec![0.0; grid.nt()];
                for idx in 0..grid.nt() {
                    let f = grid.f_t[idx];
                    let f_safe = if f.abs() < 1e-12 { 1e-12 } else { f };
                    let dx_c = grid.x_t[idx] - xc;
                    let dy_c = grid.y_t[idx] - yc;
                    ug[idx] = (g / f_safe) * (2.0 * dy_c / (sy * sy)) * eta[idx];
                    vg[idx] = -(g / f_safe) * (2.0 * dx_c / (sx * sx)) * eta[idx];
                }
                for j in 0..ny {
                    for i in 1..nx {
                        u[grid.idx_u(j, i)] = 0.5 * (ug[grid.idx_t(j, i - 1)] + ug[grid.idx_t(j, i)]);
                    }
                }
                for j in 1..ny {
                    for i in 0..nx {
                        v[grid.idx_v(j, i)] = 0.5 * (vg[grid.idx_t(j - 1, i)] + vg[grid.idx_t(j, i)]);
                    }
                }
            } else {
                // Centered FD geostrophic balance: u = -(g/f) deta/dy, v = (g/f) deta/dx
                for j in 1..(ny.saturating_sub(1)) {
                    for i in 1..nx {
                        let f = grid.f_u[grid.idx_u(j, i)];
                        let f_safe = if f.abs() < 1e-12 { 1e-12 } else { f };
                        let eta_n = 0.5 * (eta[grid.idx_t(j + 1, i - 1)] + eta[grid.idx_t(j + 1, i)]);
                        let eta_s = 0.5 * (eta[grid.idx_t(j - 1, i - 1)] + eta[grid.idx_t(j - 1, i)]);
                        u[grid.idx_u(j, i)] = -(g / f_safe) * (eta_n - eta_s) / (2.0 * grid.dy);
                    }
                }
                for j in 1..ny {
                    for i in 1..(nx.saturating_sub(1)) {
                        let f = grid.f_v[grid.idx_v(j, i)];
                        let f_safe = if f.abs() < 1e-12 { 1e-12 } else { f };
                        let eta_e = 0.5 * (eta[grid.idx_t(j - 1, i + 1)] + eta[grid.idx_t(j, i + 1)]);
                        let eta_w = 0.5 * (eta[grid.idx_t(j - 1, i - 1)] + eta[grid.idx_t(j, i - 1)]);
                        v[grid.idx_v(j, i)] = (g / f_safe) * (eta_e - eta_w) / (2.0 * grid.dx);
                    }
                }
                if crate::forcing_presets::is_periodic_ew(cfg) {
                    crate::forcing_presets::apply_periodic_ew_uv(&mut u, &mut v, grid);
                }
                if crate::forcing_presets::is_periodic_ns(cfg) {
                    crate::forcing_presets::apply_periodic_ns_uv(&mut u, &mut v, grid);
                }
            }
        }
        "solid_body" => {
            let omega = param(p, &["omega"], 1.0e-5);
            let xc = param(p, &["x_center", "xCenter", "x0"], xc_def);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            for j in 0..ny {
                let y = grid.y_origin + (j as f64 + 0.5) * grid.dy;
                for i in 0..=nx {
                    u[grid.idx_u(j, i)] = -omega * (y - yc);
                }
            }
            for j in 0..=ny {
                for i in 0..nx {
                    let x = grid.x_origin + (i as f64 + 0.5) * grid.dx;
                    v[grid.idx_v(j, i)] = omega * (x - xc);
                }
            }
        }
        "bickley_jet" => {
            // Classic barotropic Bickley jet u(y) = U0 * sech^2((y - yc) / L) with a small
            // sinusoidal cross-jet seed v(x,y) to trigger Rayleigh-Kuo Kelvin-Helmholtz roll-up.
            let u0 = param(p, &["u0", "u_jet", "uJet"], 1.0);
            let jet_width = param(p, &["jet_width", "jetWidth", "width"], 0.1 * ly).max(grid.dy);
            let yc = param(p, &["y_center", "yCenter", "y0"], yc_def);
            let pert_amp = param(p, &["pert_amp", "pertAmp"], 0.04) * u0.abs();
            let pert_mode = param(p, &["pert_mode", "pertMode"], 3.0);
            let kx = 2.0 * PI * pert_mode / lx.max(1e-6);
            for j in 0..ny {
                let y = grid.y_origin + (j as f64 + 0.5) * grid.dy;
                let sech = 1.0 / ((y - yc) / jet_width).cosh();
                let prof = sech * sech;
                for i in 0..=nx {
                    u[grid.idx_u(j, i)] = u0 * prof;
                }
            }
            for j in 0..=ny {
                let y = grid.y_origin + (j as f64) * grid.dy;
                let sech = 1.0 / ((y - yc) / jet_width).cosh();
                let prof = sech * sech;
                for i in 0..nx {
                    let x = grid.x_origin + (i as f64 + 0.5) * grid.dx;
                    v[grid.idx_v(j, i)] = pert_amp * (kx * x).sin() * prof;
                }
            }
        }
        "solitary_wave" => {
            // Rightward-propagating KdV solitary wave velocity u = c * eta / (H0 + eta),
            // c = sqrt(g * (H0 + A)).
            let g = cfg.physics.gravity.max(1e-6);
            let ep = &cfg.initial_elevation.params;
            let amp = param(ep, &["amp", "amplitude"], 0.25).max(1e-6);
            let h0 = param(
                &cfg.bathymetry.params,
                &["depth0", "depth"],
                param(ep, &["depth0", "h0"], 1.0),
            )
            .max(1e-4);
            let c_sol = (g * (h0 + amp)).sqrt();
            for j in 0..ny {
                for i in 1..nx {
                    let eta_u = 0.5 * (eta[grid.idx_t(j, i - 1)] + eta[grid.idx_t(j, i)]);
                    u[grid.idx_u(j, i)] = c_sol * eta_u / (h0 + eta_u).max(1e-6);
                }
            }
        }
        _ => {}
    }

    (u, v)
}

/// MATLAB `makeGeostLevelFromU` reconstruction (exact match to `factory.py:44-90`).
pub fn make_geostrophic_level_from_u(
    eta: &[f64],
    u: &[f64],
    grid: &Grid,
    gravity: f64,
) -> Vec<f64> {
    let mut eta_new = eta.to_vec();
    let ny = grid.ny;
    let nx = grid.nx;
    if ny == 0 || nx == 0 {
        return eta_new;
    }
    let safe_g = if gravity.abs() > 1e-14 { gravity } else { 9.81 };

    for j in 1..ny {
        for i in 0..nx {
            let m0 = grid.mask_u[grid.idx_u(j, i)] as f64;
            let m1 = grid.mask_u[grid.idx_u(j, i + 1)] as f64;
            let m2 = grid.mask_u[grid.idx_u(j - 1, i)] as f64;
            let m3 = grid.mask_u[grid.idx_u(j - 1, i + 1)] as f64;
            let denom = m0 + m1 + m2 + m3;
            if denom <= 0.0 {
                eta_new[grid.idx_t(j, i)] = 0.0;
                continue;
            }
            let u_avg = (m0 * u[grid.idx_u(j, i)]
                + m1 * u[grid.idx_u(j, i + 1)]
                + m2 * u[grid.idx_u(j - 1, i)]
                + m3 * u[grid.idx_u(j - 1, i + 1)])
                / denom;
            let val = eta_new[grid.idx_t(j - 1, i)] * (grid.mask_t[grid.idx_t(j - 1, i)] as f64)
                - grid.dy * grid.f_t[grid.idx_t(j, i)] / safe_g * u_avg;
            eta_new[grid.idx_t(j, i)] = val * (grid.mask_t[grid.idx_t(j, i)] as f64);
        }
    }

    eta_new
}

/// Build initial passive tracer field on T-grid `(ny, nx)`.
pub fn build_tracer(cfg: &ScenarioConfig, grid: &Grid) -> Vec<f64> {
    let nt = grid.nt();
    let p = &cfg.tracer.params;
    let preset = cfg.tracer.init_preset.to_ascii_lowercase();
    let lx = (grid.nx as f64) * grid.dx;
    let ly = (grid.ny as f64) * grid.dy;

    if preset == "custom" {
        if let Some(ref custom) = cfg.tracer.custom_tracer {
            if custom.len() == nt {
                return custom.clone();
            }
        }
    }

    let mut tr = vec![0.0; nt];
    if !cfg.tracer.enabled {
        return tr;
    }

    let c0 = param(p, &["c0", "amp", "amplitude", "value"], 1.0);
    let x_offset = param(p, &["x_offset", "xOffset"], 0.0);
    let y_offset = param(p, &["y_offset", "yOffset"], 0.0);
    let xc = param(
        p,
        &["x_center", "xCenter", "x0"],
        grid.x_origin + 0.5 * lx - x_offset,
    );
    let yc = param(
        p,
        &["y_center", "yCenter", "y0"],
        grid.y_origin + 0.5 * ly - y_offset,
    );

    match preset.as_str() {
        "cylinder" => {
            // Exact match to `cylinder.py` / MATLAB `cylindermap.m`
            let radius = param(p, &["radius"], 0.15 * lx.min(ly)).max(1e-12);
            let rx = param(p, &["rx"], radius).max(1e-12);
            let ry = param(p, &["ry"], radius).max(1e-12);
            for idx in 0..nt {
                let dx_c = grid.x_t[idx] - xc;
                let dy_c = grid.y_t[idx] - yc;
                if (dx_c * dx_c) / (rx * rx) + (dy_c * dy_c) / (ry * ry) < 1.0 {
                    tr[idx] = c0;
                }
            }
        }
        "gaussian" => {
            let sigma = param(p, &["sigma", "radius"], 0.12 * lx.min(ly)).max(1e-12);
            let s2 = sigma * sigma;
            for idx in 0..nt {
                let dx_c = grid.x_t[idx] - xc;
                let dy_c = grid.y_t[idx] - yc;
                tr[idx] = c0 * (-(dx_c * dx_c + dy_c * dy_c) / s2).exp();
            }
        }
        "stripe" => {
            let width = param(p, &["width", "radius"], 0.2 * lx);
            let horizontal = param(p, &["horizontal"], 0.0) > 0.5;
            for idx in 0..nt {
                let dist = if horizontal {
                    (grid.y_t[idx] - yc).abs()
                } else {
                    (grid.x_t[idx] - xc).abs()
                };
                if dist <= 0.5 * width {
                    tr[idx] = c0;
                }
            }
        }
        _ => {}
    }

    tr
}
