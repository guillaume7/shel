//! Core3D initialization: CSR allocation, 3D/2DV/1DV preset initial conditions & initial RPE/APE baselines.

use crate::config::{ScenarioConfig, Stage2Config};
use crate::csr3d::{BulkFloat, CsrGrid3D, VerticalBgProfile};
use crate::grid::Grid;
use crate::rpe_ape::{analytical_cylinder_adjustment_with_profile, compute_3d_pe_rpe_ape_with_bg};
use super::{ColumnScratch, Core3D, NhCellStencil};
use super::numerics::eos_density_anomaly_kg_m3;

impl<B: BulkFloat> Core3D<B> {
    /// Allocate and initialize `Core3D<B>` on the CSR active-water grid.
    pub fn new(s2: &Stage2Config, cfg: &ScenarioConfig, grid: &Grid, d: &[f64], eta: &[f64], u2d: &[f64], v2d: &[f64]) -> Self {
        let csr = CsrGrid3D::build(&s2.vertical_grid, s2.csr_active_water_packing, grid, d);
        let bc_cfg = s2.baroclinic_3d.as_ref().filter(|b| b.enabled);
        let baroclinic_enabled = bc_cfg.is_some();
        let scheme_lc = s2.vertical_mixing.scheme.to_ascii_lowercase();
        let two_eq_turb_enabled = matches!(scheme_lc.as_str(), "gotm_keps" | "gotm_my25");

        let mut u = vec![B::ZERO; csr.total_u_cells];
        let mut v = vec![B::ZERO; csr.total_v_cells];
        let w = vec![B::ZERO; csr.total_t_cells];
        let nu_init = B::from_f64(s2.vertical_mixing.nu_v0.max(1.0e-7));
        let nu_v = vec![nu_init; csr.total_t_cells];

        // Initialize 3D velocities uniformly from 2D initial velocity
        for iu in 0..grid.nu() {
            let off = csr.u_col_offset[iu] as usize;
            let nz = csr.u_col_nz[iu] as usize;
            let val = B::from_f64(u2d[iu]);
            for k in 0..nz {
                u[off + k] = val;
            }
        }
        for iv in 0..grid.nv() {
            let off = csr.v_col_offset[iv] as usize;
            let nz = csr.v_col_nz[iv] as usize;
            let val = B::from_f64(v2d[iv]);
            for k in 0..nz {
                v[off + k] = val;
            }
        }

        let mut scratch = ColumnScratch::new(csr.nz_max);

        // Initialize optional baroclinic T', S', rho' anomalies & k_v
        let cure_lc = s2.precision_cure_mode.to_ascii_lowercase();
        let use_bg_split = cure_lc == "bg_split" || cure_lc == "bg_split_sr";
        let sr_enabled = cure_lc == "sr_only" || cure_lc == "bg_split_sr";
        let temp_ref = bc_cfg.map(|b| b.initial_temp_c).unwrap_or(15.0);
        let salt_ref = bc_cfg.map(|b| b.initial_salt_psu).unwrap_or(35.0);
        let rho_ref = if let Some(bc) = bc_cfg {
            eos_density_anomaly_kg_m3(temp_ref, salt_ref, 0.0, &bc.eos)
        } else {
            cfg.physics.rho0.max(1.0)
        };
        let mut bg_profile = VerticalBgProfile::constant(temp_ref, salt_ref);
        let (temp, salt, rho_prime, k_v) = if let Some(bc) = bc_cfg {
            let mut temp = vec![B::ZERO; csr.total_t_cells];
            let mut salt = vec![B::ZERO; csr.total_t_cells];
            let mut rho_prime = vec![B::ZERO; csr.total_t_cells];
            let kv_init = B::from_f64(s2.vertical_mixing.kv_bg.max(1.0e-8));
            let k_v = vec![kv_init; csr.total_t_cells];
            let mut bg_samples: Vec<(f64, f64, f64, f64)> = if use_bg_split {
                Vec::with_capacity(csr.total_t_cells)
            } else {
                Vec::new()
            };
            let mut init_tsr_f64: Vec<(usize, f64, f64, f64, f64)> = if use_bg_split {
                Vec::with_capacity(csr.total_t_cells)
            } else {
                Vec::new()
            };
            let mut h_max_bg = 1.0_f64;

            let x_mid = grid.x_origin + 0.5 * (grid.nx as f64) * grid.dx;
            let y_mid = grid.y_origin + 0.5 * (grid.ny as f64) * grid.dy;
            let rho0 = cfg.physics.rho0.max(1.0);
            let g = cfg.physics.gravity.max(1.0);
            let f0_abs = cfg.physics.coriolis.f0.abs().max(1.0e-5);
            let f0_sign = if cfg.physics.coriolis.f0 < 0.0 { -1.0 } else { 1.0 };
            let preset_lc = bc.initial_3d_preset.to_ascii_lowercase();

            // Thermal expansion sensitivity drho/dT [kg/(m^3 * C)] at reference state (negative)
            let drho_dt_ref = (eos_density_anomaly_kg_m3(
                bc.initial_temp_c + 0.05,
                bc.initial_salt_psu,
                rho0,
                &bc.eos,
            ) - eos_density_anomaly_kg_m3(
                bc.initial_temp_c - 0.05,
                bc.initial_salt_psu,
                rho0,
                &bc.eos,
            )) / 0.10;
            let safe_drho_dt = if drho_dt_ref.abs() > 1.0e-5 {
                drho_dt_ref
            } else {
                -0.20
            };

            // Mahdinia (2017) 3D Gaussian vortex amplitude p0 from peak azimuthal velocity V_max:
            // v_theta = -(2*r/(rho0*f0*L^2)) * p0 * exp(-r^2/L^2 - (z-zc)^2/Hv^2)
            // |v_theta|_max at r = L/sqrt(2), z = zc => p0 = rho0 * |f0| * L * sqrt(e/2) * V_max
            let l_vort = bc.vortex_radius_m.max(grid.dx);
            let hv_vort = (0.5 * bc.vortex_thickness_m).max(1.0);
            let p0_mahdinia =
                rho0 * f0_abs * l_vort * (std::f64::consts::E * 0.5).sqrt() * bc.vortex_peak_speed_ms;
            let pert_m = bc.perturb_mode as f64;
            let pert_eps = bc.perturb_amp;
            // Tartinville et al. (1998) Sec. 3: patch centered exactly on a scalar T-cell (half-grid shift)
            let it_center = grid.idx_t(grid.ny / 2, grid.nx / 2);
            let x_t_center = grid.x_t[it_center];
            let y_t_center = grid.y_t[it_center];
            let tartinville_ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                bc.salt_strat_delta_psu.abs()
            } else {
                1.1
            };

            for j in 0..grid.ny {
                for i in 0..grid.nx {
                    let it = grid.idx_t(j, i);
                    let nz = csr.col_nz[it] as usize;
                    if nz == 0 {
                        continue;
                    }
                    let off = csr.col_offset[it] as usize;
                    let k_bot = csr.col_k_bot[it] as usize;
                    let hk = (d[it] + eta[it]).max(1.0e-4);
                    csr.column_dz_and_z(hk, eta[it], nz, k_bot, &mut scratch.dz, &mut scratch.z_mid);
                    let dx_c = grid.x_t[it] - x_mid;
                    let dy_c = grid.y_t[it] - y_mid;
                    let r = (dx_c * dx_c + dy_c * dy_c).sqrt();
                    let theta = dy_c.atan2(dx_c);
                    let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                        bc.vortex_z_center_m
                    } else {
                        -0.5 * hk
                    };

                    for k in 0..nz {
                        let zk = scratch.z_mid[k]; // <= eta, negative below MSL
                        let depth_below_surf = (eta[it] - zk).max(0.0);
                        let s_rel = ((zk - (eta[it] - hk)) / hk) - 0.5;

                        let (tk, sk) = match preset_lc.as_str() {
                            "ows_papa" => {
                                // OWS Papa (50N, 145W): surface mixed layer + tanh seasonal pycnocline
                                let z_p = bc.pycnocline_depth_m.max(1.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                // frac = 1 near surface (depth << z_p), 0 in deep ocean (depth >> z_p)
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "verzicco_cylinder" => {
                                // Verzicco, Lalli & Campana (1997) / Griffiths & Linden (1981):
                                // Buoyant warm cylindrical lens of radius R0, thickness h0 in top layer
                                let r_mod = if bc.perturb_mode > 0 && pert_eps.abs() > 0.0 {
                                    l_vort * (1.0 + pert_eps * (pert_m * theta).cos())
                                } else {
                                    l_vort
                                };
                                let rim_r = (0.15 * l_vort).max(1.2 * grid.dx);
                                let rim_z = (0.15 * bc.vortex_thickness_m).max(hk / (nz as f64));
                                let f_rad = 0.5 * (1.0 - ((r - r_mod) / rim_r).tanh());
                                let f_vert = 0.5
                                    * (1.0 - ((depth_below_surf - bc.vortex_thickness_m) / rim_z).tanh());
                                let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * s_rel;
                                let s_bg = (bc.initial_salt_psu + bc.salt_strat_delta_psu * s_rel).max(0.0);
                                (t_bg + bc.vortex_delta_t_c * f_rad * f_vert, s_bg)
                            }
                            "tartinville_cylinder" => {
                                // Tartinville, Deleersnijder, Lazure, Proctor, Ruddick & Uittenbogaard (1998)
                                // Appl. Math. Modelling 22(3), 165-182, Eq. (1):
                                // Upper 10 m freshwater cylinder (R0 = 3 km) centered on a scalar T-cell:
                                //   S(r) = 1.1 * (r / R0)^8 + 33.75   for r <= R0, depth <= H0
                                //   S    = 34.85                      outside
                                let r_t = (grid.x_t[it] - x_t_center).hypot(grid.y_t[it] - y_t_center);
                                let s_amb = bc.initial_salt_psu;
                                let s_core = (s_amb - tartinville_ds).max(0.0);
                                let sk = if depth_below_surf <= bc.vortex_thickness_m && r_t <= l_vort {
                                    let ratio = (r_t / l_vort).clamp(0.0, 1.0);
                                    s_core + tartinville_ds * ratio.powi(8)
                                } else {
                                    s_amb
                                };
                                (bc.initial_temp_c, sk)
                            }
                            "mahdinia_gaussian" => {
                                // Mahdinia, Hassanzadeh, Marcus & Jiang (2017):
                                // 3D Gaussian pressure anomaly in continuously stratified background N0
                                let t_bg = bc.initial_temp_c + bc.temp_strat_delta_c * s_rel;
                                let s_bg = (bc.initial_salt_psu + bc.salt_strat_delta_psu * s_rel).max(0.0);
                                let arg = -(r * r) / (l_vort * l_vort)
                                    - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                                let mod_fac = if bc.perturb_mode > 0 && pert_eps.abs() > 0.0 {
                                    1.0 + pert_eps * ((r / l_vort).powi(2).min(2.0)) * (pert_m * theta).cos()
                                } else {
                                    1.0
                                };
                                let p_anom = p0_mahdinia * arg.exp() * mod_fac;
                                // Exact hydrostatic rho'_vortex = -(1/g) dp'/dz = (2*(z - z_c)/(g*Hv^2)) * p'
                                let rho_vort = (2.0 * (zk - z_c) / (g * hv_vort * hv_vort)) * p_anom;
                                let dt_vort = rho_vort / safe_drho_dt;
                                (t_bg + dt_vort, s_bg)
                            }
                            "coastal_upwelling" | "ekman_pumping" => {
                                // Stratified shelf/basin with tanh seasonal pycnocline for coastal wind-driven
                                // upwelling filaments or 3D wind-curl Ekman pumping & thermocline doming.
                                let z_p = bc.pycnocline_depth_m.max(1.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "lock_exchange" => {
                                // Ilicak et al. (2012) / Hartel et al. (2000) / Fringer et al. (2006)
                                // canonical 3D & 2DV lock-exchange gravity current benchmark:
                                // dense (salty/cold) water on west half (x < x_mid), buoyant (fresh/warm) on east half.
                                let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                                    bc.salt_strat_delta_psu.abs()
                                } else if bc.temp_strat_delta_c.abs() > 1.0e-6 {
                                    0.0
                                } else {
                                    5.0
                                };
                                let dt_c = bc.temp_strat_delta_c.abs();
                                let w_lock = (0.5 * grid.dx).max(0.05);
                                let f_dense = 0.5 * (1.0 - (dx_c / w_lock).tanh());
                                let sk = (bc.initial_salt_psu + ds * f_dense).max(0.0);
                                let tk = bc.initial_temp_c - dt_c * f_dense;
                                (tk, sk)
                            }
                            "gibraltar_exchange" => {
                                // Strait of Gibraltar Atlantic-Mediterranean two-layer exchange across Camarinal Sill:
                                // West (Atlantic): warmer/fresher Atlantic Water (S ~ 36.2 psu) over ENACW pycnocline.
                                // East (Alboran/Mediterranean): dense, salty Mediterranean Outflow Water (S ~ 38.4 psu, T ~ 13.5 C)
                                // below the interface depth (~120 m), driving westward deep overflow & eastward Atlantic jet.
                                let z_p = bc.pycnocline_depth_m.max(20.0);
                                let w_p = bc.pycnocline_width_m.max(10.0);
                                let w_sill = (3.5 * grid.dx).max(1.0);
                                // f_med = 0 in West (Atlantic), 1 in East (Mediterranean)
                                let f_med = 0.5 * (1.0 + (dx_c / w_sill).tanh());
                                // f_surf = 1 near surface, 0 at depth below pycnocline
                                let f_surf = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let ds_med = bc.salt_strat_delta_psu.abs().max(0.5);
                                let dt_med = bc.temp_strat_delta_c.abs().max(0.5);
                                // Surface Atlantic water penetrates partly eastward; dense MOW fills eastern deep basin
                                let mow_weight = f_med * (0.25 + 0.75 * (1.0 - f_surf));
                                let sk = (bc.initial_salt_psu + ds_med * mow_weight).max(0.0);
                                let t_atl = bc.initial_temp_c - 0.65 * dt_med * (1.0 - f_surf);
                                let t_med = bc.initial_temp_c - dt_med * (1.0 - 0.35 * f_surf);
                                let tk = t_atl * (1.0 - f_med) + t_med * f_med;
                                (tk, sk)
                            }
                            "dome_overflow" => {
                                // Legg et al. (2006) DOME dense-water cascading overflow over a continental slope:
                                // dense cold/salty pool on the shallow northern shelf (y > y_origin + 0.70*Ly).
                                let ly_tot = (grid.ny as f64) * grid.dy;
                                let y_rel = (grid.y_t[it] - grid.y_origin) / ly_tot.max(1.0);
                                let f_shelf = 0.5 * (1.0 + ((y_rel - 0.72) / 0.05).tanh());
                                let f_x = if bc.vortex_radius_m > 0.0 {
                                    0.5 * (1.0 - ((dx_c.abs() - bc.vortex_radius_m) / (1.5 * grid.dx)).tanh())
                                } else {
                                    1.0
                                };
                                let ds = bc.salt_strat_delta_psu.abs().max(0.0);
                                let dt_c = bc.vortex_delta_t_c;
                                let tk = bc.initial_temp_c + dt_c * f_shelf * f_x;
                                let sk = (bc.initial_salt_psu + ds * f_shelf * f_x).max(0.0);
                                (tk, sk)
                            }
                            "river_plume" => {
                                // Yankovsky & Chapman (1997) coastal buoyant river plume:
                                // ambient salty shelf with a subtle initial freshwater embryo at river mouth.
                                let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                                    bc.salt_strat_delta_psu.abs()
                                } else {
                                    12.0
                                };
                                let (rx, ry) = if let Some(riv) = cfg.river_discharges.first() {
                                    let it_r = grid.idx_t(
                                        riv.iy.min(grid.ny.saturating_sub(1)),
                                        riv.ix.min(grid.nx.saturating_sub(1)),
                                    );
                                    (grid.x_t[it_r], grid.y_t[it_r])
                                } else {
                                    (grid.x_origin + 2.0 * grid.dx, y_mid)
                                };
                                let r_mouth = (grid.x_t[it] - rx).hypot(grid.y_t[it] - ry);
                                let r0 = bc.vortex_radius_m.max(2.0 * grid.dx);
                                let h0 = bc.vortex_thickness_m.max(2.0);
                                let f_r = (-0.5 * (r_mouth / r0).powi(2)).exp();
                                let f_z = 0.5 * (1.0 - ((depth_below_surf - h0) / (0.4 * h0)).tanh());
                                let sk = (bc.initial_salt_psu - ds * f_r * f_z).max(0.0);
                                (bc.initial_temp_c, sk)
                            }
                            "salt_wedge" => {
                                // Estuarine gravitational circulation & tidal straining (SIPS):
                                // longitudinal salinity transition from fresh river head (west) to ocean (east).
                                let lx_tot = (grid.nx as f64) * grid.dx;
                                let x_rel = ((grid.x_t[it] - grid.x_origin) / lx_tot.max(1.0)).clamp(0.0, 1.0);
                                let s_ocean = bc.initial_salt_psu.max(1.0);
                                let ds_long = bc.salt_strat_delta_psu.abs().min(s_ocean).max(15.0);
                                let s_river = (s_ocean - ds_long).max(0.0);
                                // Slanted estuarine salt-wedge isohalines (saltier near bed & ocean mouth)
                                let z_frac = (depth_below_surf / hk.max(1.0)).clamp(0.0, 1.0);
                                let front = 0.5 * (1.0 + ((x_rel - (0.55 - 0.20 * z_frac)) / 0.14).tanh());
                                let sk = (s_river + (s_ocean - s_river) * front).max(0.0);
                                (bc.initial_temp_c, sk)
                            }
                            "internal_tide_ridge" | "lee_waves_sill" | "taylor_column" => {
                                // Continuously stratified ocean (constant N^2) over submarine topography:
                                // linear temperature stratification as a function of absolute depth z_mid.
                                let h_ref = s2.vertical_grid.domain_depth_m.max(hk).max(1.0);
                                let z_norm = (zk / h_ref).clamp(-1.0, 0.0); // 0 at surface, -1 at abyssal floor
                                let tk = bc.initial_temp_c + bc.temp_strat_delta_c * (z_norm + 0.5);
                                let sk = (bc.initial_salt_psu - bc.salt_strat_delta_psu * (z_norm + 0.5)).max(0.0);
                                (tk, sk)
                            }
                            "deep_convection" => {
                                // Marshall & Schott (1999) open-ocean deep convection chimney:
                                // weakly stratified column + tiny multi-mode thermal seed in upper 20%
                                // inside the central cooling patch so sinking plumes break symmetry cleanly.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let h_ref = s2.vertical_grid.domain_depth_m.max(hk).max(1.0);
                                let z_norm = (zk / h_ref).clamp(-1.0, 0.0);
                                let seed_z = (-depth_below_surf / (0.12 * h_ref)).exp();
                                let seed_x = (-(dx_c / (0.28 * lx_tot)).powi(2)).exp();
                                let noise = 0.025
                                    * ((14.0 * std::f64::consts::PI * x_rel).sin()
                                        + 0.7 * (22.0 * std::f64::consts::PI * x_rel + 1.1).cos()
                                        + 0.5 * (34.0 * std::f64::consts::PI * x_rel + 2.3).sin());
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * (z_norm + 0.5)
                                    + noise * seed_z * seed_x;
                                let sk = bc.initial_salt_psu.max(0.0);
                                (tk, sk)
                            }
                            "internal_soliton" => {
                                // Helfrich & Melville (2006) Mode-1 internal solitary wave fission & shoaling bolus:
                                // sharp two-layer tanh pycnocline depressed downward on western release zone.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let z_p0 = bc.pycnocline_depth_m.max(2.0);
                                let w_p = bc.pycnocline_width_m.max(1.0);
                                let dep_amp = if bc.vortex_thickness_m > 0.5 {
                                    bc.vortex_thickness_m
                                } else {
                                    24.0
                                };
                                // Smooth depressed pycnocline step on west quarter (x_rel < 0.24)
                                let f_dep = 0.5 * (1.0 - ((x_rel - 0.22) / 0.035).tanh());
                                let z_p = z_p0 + dep_amp * f_dep;
                                let frac = 0.5 * (1.0 - ((depth_below_surf - z_p) / w_p).tanh());
                                let t_deep = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_deep = bc.initial_salt_psu - bc.salt_strat_delta_psu;
                                (
                                    t_deep + bc.temp_strat_delta_c * frac,
                                    (s_deep + bc.salt_strat_delta_psu * frac).max(0.0),
                                )
                            }
                            "holmboe_shear" => {
                                // Smyth & Winters (2003) Holmboe shear instability:
                                // razor-sharp density interface (delta_rho << delta_u) at mid-depth zc = -H/2,
                                // seeded with subtle multi-mode interfacial wave perturbation so upper & lower
                                // counter-propagating cusped Holmboe wave trains grow cleanly.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let z_mid_tank = -0.5 * hk;
                                let w_rho = bc.pycnocline_width_m.max(0.15);
                                let eta_seed = 0.08 * w_rho
                                    * ((8.0 * std::f64::consts::PI * x_rel).sin()
                                        + 0.7 * (12.0 * std::f64::consts::PI * x_rel + 0.9).cos()
                                        + 0.5 * (16.0 * std::f64::consts::PI * x_rel + 1.7).sin());
                                let f_upper = 0.5 * (1.0 + ((zk - (z_mid_tank + eta_seed)) / w_rho).tanh());
                                let t_bot = bc.initial_temp_c - bc.temp_strat_delta_c;
                                let s_bot = bc.initial_salt_psu + bc.salt_strat_delta_psu.abs();
                                (
                                    t_bot + bc.temp_strat_delta_c * f_upper,
                                    (s_bot - bc.salt_strat_delta_psu.abs() * f_upper).max(0.0),
                                )
                            }
                            "symmetric_instability" => {
                                // Hoskins (1974) / Taylor & Ferrari (2009) / Thomas et al. (2013):
                                // Periodic cross-front warm-core buoyancy filament with Ri = N^2 f^2 / M^4 < 1
                                // (negative Ertel PV fq < 0 on both flanks) -> slantwise convective rolls!
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let theta_x = 2.0 * std::f64::consts::PI * x_rel;
                                let dt_x = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                                    bc.vortex_delta_t_c
                                } else {
                                    1.2
                                };
                                // Weak vertical stratification + strong horizontal buoyancy front + tiny slantwise seed
                                let seed = 0.015
                                    * ((18.0 * theta_x + 2.0 * std::f64::consts::PI * s_rel).sin()
                                        + 0.6 * (26.0 * theta_x - 3.0 * std::f64::consts::PI * s_rel).cos());
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    + 0.5 * dt_x * theta_x.cos()
                                    + seed;
                                (tk, bc.initial_salt_psu.max(0.0))
                            }
                            "eady_channel" => {
                                // Eady (1949) / Boccaletti et al. (2007) 3D baroclinic instability channel:
                                // meridional buoyancy front (warm south, cold north) + stable vertical stratification
                                // + wavenumber-m sinusoidal frontal meander perturbation.
                                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                                let ly_tot = ((grid.ny as f64) * grid.dy).max(1.0);
                                let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                                let l_front = bc.vortex_radius_m.max(0.12 * ly_tot);
                                let m_mode = if bc.perturb_mode > 0 { bc.perturb_mode as f64 } else { 3.0 };
                                let y_meander = pert_eps * l_front * (2.0 * std::f64::consts::PI * m_mode * x_rel).sin();
                                let dy_f = (grid.y_t[it] - (y_mid + y_meander)) / l_front;
                                let dt_y = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                                    bc.vortex_delta_t_c.abs()
                                } else {
                                    4.0
                                };
                                // Warm south (dy_f < 0), cold north (dy_f > 0)
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    - 0.5 * dt_y * dy_f.tanh();
                                (tk, bc.initial_salt_psu.max(0.0))
                            }
                            _ => {
                                // Default "stratified_linear"
                                let tk = bc.initial_temp_c
                                    + bc.temp_strat_delta_c * s_rel
                                    + bc.temp_x_grad_c_per_m * dx_c;
                                let sk = (bc.initial_salt_psu
                                    + bc.salt_strat_delta_psu * s_rel
                                    + bc.salt_x_grad_psu_per_m * dx_c)
                                    .max(0.0);
                                (tk, sk)
                            }
                        };

                        let rp = eos_density_anomaly_kg_m3(tk, sk, rho_ref, &bc.eos);
                        if use_bg_split {
                            let zk_val = scratch.z_mid[k];
                            h_max_bg = h_max_bg.max(-zk_val).max(d[it].max(1.0));
                            bg_samples.push((zk_val, tk, sk, rp));
                            init_tsr_f64.push((off + k, zk_val, tk, sk, rp));
                        } else {
                            temp[off + k] = B::from_f64(tk - temp_ref);
                            salt[off + k] = B::from_f64(sk - salt_ref);
                            rho_prime[off + k] = B::from_f64(rp);
                        }
                    }
                }
            }

            if use_bg_split && !bg_samples.is_empty() {
                bg_profile = VerticalBgProfile::from_samples(&bg_samples, h_max_bg, temp_ref, salt_ref);
                for &(idx_m, zk_val, tk, sk, rp) in &init_tsr_f64 {
                    temp[idx_m] = B::from_f64(tk - bg_profile.eval_t(zk_val));
                    salt[idx_m] = B::from_f64(sk - bg_profile.eval_s(zk_val));
                    rho_prime[idx_m] = B::from_f64(rp - bg_profile.eval_rho(zk_val));
                }
            }

            // Initialize exact 3D geostrophic/thermal-wind velocity for Mahdinia (2017) Gaussian vortex
            if preset_lc == "mahdinia_gaussian" {
                let f_eff = f0_sign * f0_abs;
                for j in 0..grid.ny {
                    let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let dy_c = y_u - y_mid;
                    for i in 1..grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i - 1);
                        let it_r = grid.idx_t(j, i);
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(2.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        let x_u = grid.x_origin + (i as f64) * grid.dx;
                        let dx_c = x_u - x_mid;
                        let r2 = dx_c * dx_c + dy_c * dy_c;
                        let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                            bc.vortex_z_center_m
                        } else {
                            -0.5 * h_u
                        };
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            let arg = -r2 / (l_vort * l_vort)
                                - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                            let p_anom = p0_mahdinia * arg.exp();
                            // u_geo = -(1/(rho0*f)) * dp'/dy = +(2*dy/(rho0*f*L^2)) * p'
                            let u_geo = (2.0 * dy_c / (rho0 * f_eff * l_vort * l_vort)) * p_anom;
                            u[off_u + k] = B::from_f64(u_geo);
                        }
                    }
                }
                for j in 1..grid.ny {
                    let y_v = grid.y_origin + (j as f64) * grid.dy;
                    let dy_c = y_v - y_mid;
                    for i in 0..grid.nx {
                        let iv = grid.idx_v(j, i);
                        let nz = csr.v_col_nz[iv] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_v = csr.v_col_offset[iv] as usize;
                        let kb_v = csr.v_col_k_bot[iv] as usize;
                        let it_s = grid.idx_t(j - 1, i);
                        let it_n = grid.idx_t(j, i);
                        let h_v = 0.5 * ((d[it_s] + eta[it_s]) + (d[it_n] + eta[it_n])).max(2.0e-4);
                        let eta_v = 0.5 * (eta[it_s] + eta[it_n]);
                        csr.column_dz_and_z(h_v, eta_v, nz, kb_v, &mut scratch.dz, &mut scratch.z_mid);
                        let x_v = grid.x_origin + ((i as f64) + 0.5) * grid.dx;
                        let dx_c = x_v - x_mid;
                        let r2 = dx_c * dx_c + dy_c * dy_c;
                        let z_c = if bc.vortex_z_center_m < -1.0e-3 {
                            bc.vortex_z_center_m
                        } else {
                            -0.5 * h_v
                        };
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            let arg = -r2 / (l_vort * l_vort)
                                - ((zk - z_c) * (zk - z_c)) / (hv_vort * hv_vort);
                            let p_anom = p0_mahdinia * arg.exp();
                            // v_geo = +(1/(rho0*f)) * dp'/dx = -(2*dx/(rho0*f*L^2)) * p'
                            let v_geo = -(2.0 * dx_c / (rho0 * f_eff * l_vort * l_vort)) * p_anom;
                            v[off_v + k] = B::from_f64(v_geo);
                        }
                    }
                }
            } else if preset_lc == "lee_waves_sill" {
                // Exact divergence-free 2DV stratified inflow over submarine sill: u(x,z) = U0 * H0 / h_u(x)
                let u0 = if bc.vortex_peak_speed_ms.abs() > 1.0e-5 {
                    bc.vortex_peak_speed_ms
                } else {
                    0.42
                };
                let h_ref = s2.vertical_grid.domain_depth_m.max(1.0);
                for j in 0..grid.ny {
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0);
                        let u_loc = u0 * h_ref / h_u;
                        for k in 0..nz {
                            u[off_u + k] = B::from_f64(u_loc);
                        }
                    }
                }
            } else if preset_lc == "holmboe_shear" {
                // Thick parallel shear layer u(z) = dU * tanh((z + H/2) / delta_u)
                let du_shear = if bc.vortex_peak_speed_ms.abs() > 1.0e-5 {
                    bc.vortex_peak_speed_ms
                } else {
                    0.48
                };
                let delta_u = if bc.vortex_thickness_m > 0.1 {
                    0.5 * bc.vortex_thickness_m
                } else {
                    1.4
                };
                for j in 0..grid.ny {
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        let z_mid_tank = -0.5 * h_u;
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            u[off_u + k] = B::from_f64(du_shear * ((zk - z_mid_tank) / delta_u).tanh());
                        }
                    }
                }
            } else if preset_lc == "symmetric_instability" {
                // Exact thermal-wind out-of-plane jet v(x,z) balancing periodic cross-front buoyancy filament:
                // f * dv/dz = -(g/rho0) * drho/dx  =>  v(x,z) = -(g/(rho0*f)) * drho/dx * (z + H/2)
                let f_eff = f0_sign * f0_abs;
                let lx_tot = ((grid.nx as f64) * grid.dx).max(1.0);
                let dt_x = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                    bc.vortex_delta_t_c
                } else {
                    1.2
                };
                let kx = 2.0 * std::f64::consts::PI / lx_tot;
                for j in 0..=grid.ny {
                    let jt = j.min(grid.ny - 1);
                    for i in 0..grid.nx {
                        let iv = grid.idx_v(j, i);
                        let nz = csr.v_col_nz[iv] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_v = csr.v_col_offset[iv] as usize;
                        let kb_v = csr.v_col_k_bot[iv] as usize;
                        let it = grid.idx_t(jt, i);
                        let hk = (d[it] + eta[it]).max(1.0e-4);
                        csr.column_dz_and_z(hk, eta[it], nz, kb_v, &mut scratch.dz, &mut scratch.z_mid);
                        let x_rel = (grid.x_t[it] - grid.x_origin) / lx_tot;
                        // dT/dx = -0.5 * dt_x * kx * sin(2*pi*x/Lx)
                        let dtdx = -0.5 * dt_x * kx * (2.0 * std::f64::consts::PI * x_rel).sin();
                        let drho_dx = safe_drho_dt * dtdx;
                        let dv_dz = -(g / (rho0 * f_eff)) * drho_dx;
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            v[off_v + k] = B::from_f64(dv_dz * (zk + 0.5 * hk));
                        }
                    }
                }
            } else if preset_lc == "eady_channel" {
                // Exact Eady thermal-wind zonal jet u(y,z) balancing meridional front (warm south, cold north):
                // f * du/dz = +(g/rho0) * drho/dy  =>  u(y,z) = +(g/(rho0*f)) * drho/dy * (z + H/2)
                let f_eff = f0_sign * f0_abs;
                let ly_tot = ((grid.ny as f64) * grid.dy).max(1.0);
                let l_front = bc.vortex_radius_m.max(0.12 * ly_tot);
                let dt_y = if bc.vortex_delta_t_c.abs() > 1.0e-4 {
                    bc.vortex_delta_t_c.abs()
                } else {
                    4.0
                };
                for j in 0..grid.ny {
                    let y_u = grid.y_origin + ((j as f64) + 0.5) * grid.dy;
                    let dy_f = (y_u - y_mid) / l_front;
                    let sech = 1.0 / dy_f.cosh();
                    // dT/dy = -0.5 * (dt_y / l_front) * sech^2(dy_f) < 0  =>  drho/dy > 0  =>  du/dz > 0
                    let dtdy = -0.5 * (dt_y / l_front) * sech * sech;
                    let drho_dy = safe_drho_dt * dtdy;
                    let du_dz = (g / (rho0 * f_eff)) * drho_dy;
                    for i in 0..=grid.nx {
                        let iu = grid.idx_u(j, i);
                        let nz = csr.u_col_nz[iu] as usize;
                        if nz == 0 {
                            continue;
                        }
                        let off_u = csr.u_col_offset[iu] as usize;
                        let kb_u = csr.u_col_k_bot[iu] as usize;
                        let it_l = grid.idx_t(j, i.saturating_sub(1));
                        let it_r = grid.idx_t(j, i.min(grid.nx - 1));
                        let h_u = 0.5 * ((d[it_l] + eta[it_l]) + (d[it_r] + eta[it_r])).max(1.0e-4);
                        let eta_u = 0.5 * (eta[it_l] + eta[it_r]);
                        csr.column_dz_and_z(h_u, eta_u, nz, kb_u, &mut scratch.dz, &mut scratch.z_mid);
                        for k in 0..nz {
                            let zk = scratch.z_mid[k];
                            u[off_u + k] = B::from_f64(du_dz * (zk + 0.5 * h_u));
                        }
                    }
                }
            } else if preset_lc == "taylor_column" {
                // Uniform rotating barotropic+stratified inflow u = U0 over isolated Gaussian seamount
                let u0 = cfg
                    .background_inflow
                    .as_ref()
                    .filter(|bg| bg.enabled && bg.u0.abs() > 1.0e-6)
                    .map(|bg| bg.u0)
                    .unwrap_or_else(|| {
                        if bc.vortex_peak_speed_ms.abs() > 1.0e-6 {
                            bc.vortex_peak_speed_ms
                        } else {
                            0.08
                        }
                    });
                for val in &mut u {
                    *val = B::from_f64(u0);
                }
            }

            (temp, salt, rho_prime, k_v)
        } else {
            (Vec::new(), Vec::new(), Vec::new(), Vec::new())
        };

        let (tke, eps) = if two_eq_turb_enabled {
            (
                vec![B::from_f64(1.0e-6); csr.total_t_cells],
                vec![B::from_f64(1.0e-9); csr.total_t_cells],
            )
        } else {
            (Vec::new(), Vec::new())
        };

        let need_3d_scratch = s2.horizontal_viscosity_nu > 0.0
            || s2.momentum_advection_3d
            || bc_cfg
                .map(|b| b.advection_enabled || b.horizontal_diffusivity_k > 0.0)
                .unwrap_or(false);
        let max_csr = csr.total_t_cells.max(csr.total_u_cells).max(csr.total_v_cells);
        let scratch_3d = if need_3d_scratch {
            vec![B::ZERO; max_csr]
        } else {
            Vec::new()
        };

        // Record initial discrete 3D RPE_0 / APE_0 and optional analytical cylinder adjustment estimates
        let (rpe_0_anom_j, ape_0_j, analytical_cylinder) = if let Some(bc) = bc_cfg {
            let mut h_init = vec![0.0_f64; grid.nt()];
            let mut mean_h = 0.0_f64;
            let mut n_wet = 0usize;
            for k in 0..grid.nt() {
                h_init[k] = (d[k] + eta[k]).max(0.0);
                if csr.col_nz[k] > 0 {
                    mean_h += h_init[k];
                    n_wet += 1;
                }
            }
            let rpe0 = compute_3d_pe_rpe_ape_with_bg(
                &csr,
                &rho_prime,
                rho_ref,
                Some(&bg_profile),
                eta,
                &h_init,
                grid,
                cfg.physics.gravity,
            );
            let ana = if (bc.initial_3d_preset.eq_ignore_ascii_case("verzicco_cylinder")
                || bc.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder"))
                && n_wet > 0
            {
                let basin_area = (n_wet as f64) * grid.dx * grid.dy;
                let basin_depth = mean_h / (n_wet as f64);
                let is_tartinville = bc.initial_3d_preset.eq_ignore_ascii_case("tartinville_cylinder");
                let rho_amb = eos_density_anomaly_kg_m3(bc.initial_temp_c, bc.initial_salt_psu, 0.0, &bc.eos);
                let rho_cyl = if is_tartinville {
                    let ds = if bc.salt_strat_delta_psu.abs() > 1.0e-6 {
                        bc.salt_strat_delta_psu.abs()
                    } else {
                        1.1
                    };
                    eos_density_anomaly_kg_m3(bc.initial_temp_c, (bc.initial_salt_psu - ds).max(0.0), 0.0, &bc.eos)
                } else {
                    eos_density_anomaly_kg_m3(
                        bc.initial_temp_c + bc.vortex_delta_t_c,
                        bc.initial_salt_psu,
                        0.0,
                        &bc.eos,
                    )
                };
                let drho = (rho_amb - rho_cyl).abs();
                // Exact radial buoyancy integral factor: (1/(pi R0^2)) int_0^{R0} (1 - (r/R0)^8) 2*pi*r dr = 4/5 = 0.80
                let profile_factor = if is_tartinville { 0.80 } else { 1.0 };
                Some(analytical_cylinder_adjustment_with_profile(
                    bc.vortex_radius_m,
                    bc.vortex_thickness_m,
                    basin_area,
                    basin_depth,
                    rho_amb,
                    drho,
                    cfg.physics.gravity,
                    cfg.physics.coriolis.f0,
                    profile_factor,
                ))
            } else {
                None
            };
            (rpe0.rpe_anom_j, rpe0.ape_j, ana)
        } else {
            (0.0, 0.0, None)
        };

        let nh_enabled = s2.non_hydrostatic;
        let nh_len = if nh_enabled { csr.total_t_cells } else { 0 };

        Self {
            csr,
            baroclinic_enabled,
            two_eq_turb_enabled,
            temp_ref,
            salt_ref,
            rho_ref,
            bg_profile,
            sr_enabled,
            sr_step_counter: 0,
            rpe_0_anom_j,
            ape_0_j,
            analytical_cylinder,
            u,
            v,
            w,
            nu_v,
            temp,
            salt,
            rho_prime,
            k_v,
            tke,
            eps,
            scratch_3d,
            nh_enabled,
            nh_q: vec![0.0; nh_len],
            nh_rhs: vec![0.0; nh_len],
            nh_r: vec![0.0; nh_len],
            nh_z: vec![0.0; nh_len],
            nh_p: vec![0.0; nh_len],
            nh_ap: vec![0.0; nh_len],
            nh_dz: vec![0.0; nh_len],
            nh_w1: vec![0.0; nh_len],
            nh_w2: vec![0.0; nh_len],
            nh_stencil: vec![NhCellStencil::default(); nh_len],
            nh_last_iters: 0,
            nh_last_div_linf: 0.0,
            scratch,
        }
    }

    /// Exact heap bytes allocated by this `Core3D<B>` instance (for `memory_bytes_estimate()`).
    pub fn heap_bytes(&self) -> usize {
        let bulk_cap = self.u.capacity()
            + self.v.capacity()
            + self.w.capacity()
            + self.nu_v.capacity()
            + self.temp.capacity()
            + self.salt.capacity()
            + self.rho_prime.capacity()
            + self.k_v.capacity()
            + self.tke.capacity()
            + self.eps.capacity()
            + self.scratch_3d.capacity();
        let nh_cap = self.nh_q.capacity()
            + self.nh_rhs.capacity()
            + self.nh_r.capacity()
            + self.nh_z.capacity()
            + self.nh_p.capacity()
            + self.nh_ap.capacity()
            + self.nh_dz.capacity()
            + self.nh_w1.capacity()
            + self.nh_w2.capacity();
        bulk_cap * B::BYTES
            + nh_cap * std::mem::size_of::<f64>()
            + self.nh_stencil.capacity() * std::mem::size_of::<NhCellStencil>()
            + self.csr.heap_bytes()
            + self.scratch.heap_bytes()
    }
}
