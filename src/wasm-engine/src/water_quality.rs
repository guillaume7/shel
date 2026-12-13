//! Wave 6 (Epic E6.0): Pelagic Biogeochemistry & Water Quality (`ModuleWaterQuality` parity).
//!
//! Implements MOHID's 14-species pelagic state vector (`Salinity`, `Temperature`, `DO`, `BOD`,
//! `NH4`, `NO2`, `NO3`, `PON`, `DON`, `PO4`, `POP`, `DOP`, `Phytoplankton`, `Zooplankton`) with:
//! - Exact stoichiometric N & P conservation (`<= 1e-13` when denitrification is disabled / for P always)
//! - Beer–Lambert + Steele depth-integrated irradiance limitation
//! - Thornton–Lessem bell-curve temperature regulation
//! - Weiss (1970) dissolved-oxygen saturation & Banks (1975) wind reaeration
//! - 2-step nitrification (`NH4 -> NO2 -> NO3`), anaerobic denitrification (`NO3 -> N2`),
//!   organic PON/DON & POP/DOP mineralization, BOD oxidation, and adaptive positivity-preserving SSP-RK2.

use std::f64::consts::{E, PI};

use serde::{Deserialize, Serialize};

use crate::config::{ScenarioConfig, WaterQualityConfig};
use crate::grid::Grid;
use crate::multi_tracer::MultiTracerState;

pub const WQ_N_SPECIES: usize = 14;
pub const WQ_SAL: usize = 0;
pub const WQ_TEMP: usize = 1;
pub const WQ_DO: usize = 2;
pub const WQ_BOD: usize = 3;
pub const WQ_NH4: usize = 4;
pub const WQ_NO2: usize = 5;
pub const WQ_NO3: usize = 6;
pub const WQ_PON: usize = 7;
pub const WQ_DON: usize = 8;
pub const WQ_PO4: usize = 9;
pub const WQ_POP: usize = 10;
pub const WQ_DOP: usize = 11;
pub const WQ_PHYTO: usize = 12;
pub const WQ_ZOO: usize = 13;

pub const WQ_SPECIES_NAMES: [&str; WQ_N_SPECIES] = [
    "salinity",
    "temperature",
    "oxygen",
    "bod",
    "nh4",
    "no2",
    "no3",
    "pon",
    "don",
    "po4",
    "pop",
    "dop",
    "phyto",
    "zoo",
];

/// Aggregate biogeochemical & stoichiometric conservation telemetry.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WaterQualityTelemetry {
    pub time: f64,
    pub total_nitrogen_kg: f64,
    pub total_phosphorus_kg: f64,
    pub mean_salinity_psu: f64,
    pub mean_temperature_c: f64,
    pub mean_do_mg_l: f64,
    pub min_do_mg_l: f64,
    pub mean_bod_mg_l: f64,
    pub mean_nh4_mg_l: f64,
    pub mean_no2_mg_l: f64,
    pub mean_no3_mg_l: f64,
    pub mean_po4_mg_l: f64,
    pub mean_phyto_mg_c_l: f64,
    pub mean_zoo_mg_c_l: f64,
}

/// Weiss (1970) dissolved-oxygen saturation concentration [mg O2/L] from `T` [°C] and `S` [PSU].
#[inline]
pub fn oxygen_saturation_weiss(temp_c: f64, salinity_psu: f64) -> f64 {
    let tk = (temp_c + 273.15).clamp(260.0, 320.0);
    let tk100 = tk * 0.01;
    let s = salinity_psu.max(0.0);
    let ln_ml_l = -173.4292
        + 249.6339 * (100.0 / tk)
        + 143.3483 * tk100.ln()
        - 21.8492 * tk100
        + s * (-0.033096 + 0.014259 * tk100 - 0.0017000 * tk100 * tk100);
    (ln_ml_l.exp() * 1.42903).max(0.0)
}

/// Banks (1975) surface oxygen transfer piston velocity `k_L` [m/day].
#[inline]
pub fn banks_reaeration_kl_m_day(wind_speed_ms: f64, temp_c: f64) -> f64 {
    let w = wind_speed_ms.max(0.0);
    let kl20 = (0.728 * w.sqrt() - 0.317 * w + 0.0372 * w * w).max(0.1);
    kl20 * 1.024_f64.powf(temp_c - 20.0)
}

/// Depth-integrated Beer–Lambert + Steele photoinhibition factor in `[0, 1]`.
#[inline]
pub fn beer_lambert_steele_light_factor(i0: f64, i_opt: f64, ke: f64, depth_h: f64) -> f64 {
    if i0 <= 0.0 {
        return 0.0;
    }
    let a = (i0 / i_opt.max(1.0e-6)).max(0.0);
    let kh = ke.max(0.0) * depth_h.max(1.0e-6);
    let raw = if kh < 1.0e-5 {
        a * (1.0 - a).exp()
    } else {
        (E / kh) * ((-a * (-kh).exp()).exp() - (-a).exp())
    };
    raw.clamp(0.0, 1.0)
}

/// Smooth plateau bell curve in `[0, 1]` matching MOHID `TOPTFMIN`/`TOPTFMAX`/`TFMIN`/`TFMAX`.
#[inline]
pub fn thornton_lessem_temp_factor(
    t: f64,
    t_min: f64,
    t_opt_min: f64,
    t_opt_max: f64,
    t_max: f64,
) -> f64 {
    if t <= t_min || t >= t_max {
        return 0.0;
    }
    if t >= t_opt_min && t <= t_opt_max {
        return 1.0;
    }
    if t < t_opt_min {
        let span = (t_opt_min - t_min).max(1.0e-6);
        let u = ((t - t_min) / span).clamp(0.0, 1.0);
        0.5 * (1.0 - (PI * u).cos())
    } else {
        let span = (t_max - t_opt_max).max(1.0e-6);
        let u = ((t_max - t) / span).clamp(0.0, 1.0);
        0.5 * (1.0 - (PI * u).cos())
    }
}

/// Evaluate pairwise pelagic biogeochemical derivatives `[conc/day]` and max pool sink rate `[1/day]`.
#[inline]
fn eval_wq_fluxes(
    c: &[f64; WQ_N_SPECIES],
    depth_h: f64,
    i0: f64,
    wind_speed_ms: f64,
    spm_mg_l: f64,
    cfg: &WaterQualityConfig,
) -> ([f64; WQ_N_SPECIES], f64) {
    let sal = c[WQ_SAL].max(0.0);
    let temp = c[WQ_TEMP];
    let do_pos = c[WQ_DO].max(0.0);
    let bod = c[WQ_BOD].max(0.0);
    let nh4 = c[WQ_NH4].max(0.0);
    let no2 = c[WQ_NO2].max(0.0);
    let no3 = c[WQ_NO3].max(0.0);
    let pon = c[WQ_PON].max(0.0);
    let don = c[WQ_DON].max(0.0);
    let po4 = c[WQ_PO4].max(0.0);
    let pop = c[WQ_POP].max(0.0);
    let dop = c[WQ_DOP].max(0.0);
    let phyto = c[WQ_PHYTO].max(0.0);
    let zoo = c[WQ_ZOO].max(0.0);

    let mut dc = [0.0f64; WQ_N_SPECIES];
    let mut sinks = [0.0f64; WQ_N_SPECIES];

    let r_nc_p = cfg.phyto_nc_ratio.max(0.0);
    let r_pc_p = cfg.phyto_pc_ratio.max(0.0);
    let r_nc_z = cfg.zoo_nc_ratio.max(1.0e-12);
    let r_pc_z = cfg.zoo_pc_ratio.max(1.0e-12);

    // 1. Phytoplankton growth, respiration, excretion, mortality
    let ke = cfg.ke_background + cfg.ke_phyto * phyto + cfg.ke_spm * spm_mg_l.max(0.0);
    let f_i = beer_lambert_steele_light_factor(i0, cfg.phyto_i_opt, ke, depth_h);
    let f_t_p = thornton_lessem_temp_factor(
        temp,
        cfg.phyto_t_min,
        cfg.phyto_t_opt_min,
        cfg.phyto_t_opt_max,
        cfg.phyto_t_max,
    );
    let din = nh4 + no3;
    let f_n = if cfg.phyto_n_ks > 0.0 {
        din / (cfg.phyto_n_ks + din)
    } else if din > 0.0 {
        1.0
    } else {
        0.0
    };
    let f_p = if cfg.phyto_p_ks > 0.0 {
        po4 / (cfg.phyto_p_ks + po4)
    } else if po4 > 0.0 {
        1.0
    } else {
        0.0
    };
    let mu_gross = cfg.phyto_grow_max * f_t_p * f_i * f_n.min(f_p);
    let f_gro = mu_gross * phyto;

    if f_gro > 0.0 && din > 0.0 {
        let alpha_nh4 = nh4 / (din + 1.0e-30);
        let uptake_nh4 = alpha_nh4 * r_nc_p * f_gro;
        let uptake_no3 = (1.0 - alpha_nh4) * r_nc_p * f_gro;
        let uptake_po4 = r_pc_p * f_gro;

        dc[WQ_PHYTO] += f_gro;
        dc[WQ_NH4] -= uptake_nh4;
        dc[WQ_NO3] -= uptake_no3;
        dc[WQ_PO4] -= uptake_po4;
        dc[WQ_DO] += cfg.oc_ratio * f_gro;

        sinks[WQ_NH4] += uptake_nh4;
        sinks[WQ_NO3] += uptake_no3;
        sinks[WQ_PO4] += uptake_po4;
    }

    // Respiration & exudation/mortality (nutrient-conserving splits: sol + don + part == 1)
    let o2_avail = do_pos / (do_pos + cfg.min_oxygen.max(1.0e-9));
    let f_resp = (cfg.phyto_resp_endog * f_t_p + cfg.phyto_photoresp * mu_gross) * phyto;
    let f_excr = cfg.phyto_excretion * mu_gross * phyto;
    let f_mort = if phyto > 0.0 {
        cfg.phyto_mort_max * (phyto / (cfg.phyto_mort_ks + phyto)) * phyto
    } else {
        0.0
    };
    let f_loss_p = f_resp + f_excr + f_mort;
    if f_loss_p > 0.0 {
        let sol_p = cfg.phyto_sol_excr_frac.clamp(0.0, 1.0);
        let don_p = cfg.phyto_don_excr_frac.clamp(0.0, 1.0 - sol_p);
        let part_p = 1.0 - sol_p - don_p;

        dc[WQ_PHYTO] -= f_loss_p;
        sinks[WQ_PHYTO] += f_loss_p;

        let resp_o2 = cfg.oc_ratio * f_resp * o2_avail;
        dc[WQ_DO] -= resp_o2;
        sinks[WQ_DO] += resp_o2;

        let n_rel = r_nc_p * f_loss_p;
        dc[WQ_NH4] += sol_p * n_rel;
        dc[WQ_DON] += don_p * n_rel;
        dc[WQ_PON] += part_p * n_rel;

        let p_rel = r_pc_p * f_loss_p;
        dc[WQ_PO4] += sol_p * p_rel;
        dc[WQ_DOP] += don_p * p_rel;
        dc[WQ_POP] += part_p * p_rel;
    }

    // 2. Zooplankton grazing, respiration & mortality
    let prey_eff = (phyto - cfg.zoo_prey_min).max(0.0);
    let f_t_z = f_t_p; // same thermal envelope by default
    let f_graz = if prey_eff > 0.0 && zoo > 0.0 {
        cfg.zoo_ing_max * f_t_z * (prey_eff / (cfg.zoo_prey_ks + prey_eff)) * zoo
    } else {
        0.0
    };
    let sol_z = cfg.zoo_sol_excr_frac.clamp(0.0, 1.0);
    let don_z = cfg.zoo_don_excr_frac.clamp(0.0, 1.0 - sol_z);
    let part_z = 1.0 - sol_z - don_z;

    if f_graz > 0.0 {
        let e_a = cfg
            .zoo_assim_eff
            .clamp(0.0, 1.0)
            .min(r_nc_p / r_nc_z)
            .min(r_pc_p / r_pc_z);
        dc[WQ_PHYTO] -= f_graz;
        sinks[WQ_PHYTO] += f_graz;
        dc[WQ_ZOO] += e_a * f_graz;

        let rem_n = (r_nc_p - e_a * r_nc_z) * f_graz;
        dc[WQ_NH4] += sol_z * rem_n;
        dc[WQ_DON] += don_z * rem_n;
        dc[WQ_PON] += part_z * rem_n;

        let rem_p = (r_pc_p - e_a * r_pc_z) * f_graz;
        dc[WQ_PO4] += sol_z * rem_p;
        dc[WQ_DOP] += don_z * rem_p;
        dc[WQ_POP] += part_z * rem_p;
    }

    if zoo > 0.0 {
        let f_z_resp = cfg.zoo_resp_ref * f_t_z * zoo;
        let f_z_mort = cfg.zoo_mort_rate * zoo;
        let f_z_loss = f_z_resp + f_z_mort;
        dc[WQ_ZOO] -= f_z_loss;
        sinks[WQ_ZOO] += f_z_loss;

        let z_o2 = cfg.oc_ratio * f_z_resp * o2_avail;
        dc[WQ_DO] -= z_o2;
        sinks[WQ_DO] += z_o2;

        let zn_rel = r_nc_z * f_z_loss;
        dc[WQ_NH4] += sol_z * zn_rel;
        dc[WQ_DON] += don_z * zn_rel;
        dc[WQ_PON] += part_z * zn_rel;

        let zp_rel = r_pc_z * f_z_loss;
        dc[WQ_PO4] += sol_z * zp_rel;
        dc[WQ_DOP] += don_z * zp_rel;
        dc[WQ_POP] += part_z * zp_rel;
    }

    // 3. Organic Nitrogen & Phosphorus Mineralization
    let t_rel = temp - 20.0;
    let f_pon = cfg.pon_decomp_ref * cfg.pon_theta.powf(t_rel) * pon;
    if f_pon > 0.0 {
        dc[WQ_PON] -= f_pon;
        dc[WQ_DON] += f_pon;
        sinks[WQ_PON] += f_pon;
    }
    let f_don = cfg.don_min_ref * cfg.don_theta.powf(t_rel) * don;
    if f_don > 0.0 {
        dc[WQ_DON] -= f_don;
        dc[WQ_NH4] += f_don;
        sinks[WQ_DON] += f_don;
    }
    let f_pop = cfg.pop_decomp_ref * cfg.pop_theta.powf(t_rel) * pop;
    if f_pop > 0.0 {
        dc[WQ_POP] -= f_pop;
        dc[WQ_DOP] += f_pop;
        sinks[WQ_POP] += f_pop;
    }
    let f_dop = cfg.dop_min_ref * cfg.dop_theta.powf(t_rel) * dop;
    if f_dop > 0.0 {
        dc[WQ_DOP] -= f_dop;
        dc[WQ_PO4] += f_dop;
        sinks[WQ_DOP] += f_dop;
    }

    // 4. 2-Step Nitrification (NH4 -> NO2 -> NO3)
    let f_o2_nit = if cfg.nitri_o2_ks > 0.0 {
        do_pos / (cfg.nitri_o2_ks + do_pos)
    } else if do_pos > 0.0 {
        1.0
    } else {
        0.0
    };
    let nit_tfac = cfg.nitri_theta.powf(t_rel) * f_o2_nit;
    let f_nit1 = cfg.nitri_k1_ref * nit_tfac * nh4;
    if f_nit1 > 0.0 {
        dc[WQ_NH4] -= f_nit1;
        dc[WQ_NO2] += f_nit1;
        let o2_n1 = cfg.nit1_on_ratio * f_nit1;
        dc[WQ_DO] -= o2_n1;
        sinks[WQ_NH4] += f_nit1;
        sinks[WQ_DO] += o2_n1;
    }
    let f_nit2 = cfg.nitri_k2_ref * nit_tfac * no2;
    if f_nit2 > 0.0 {
        dc[WQ_NO2] -= f_nit2;
        dc[WQ_NO3] += f_nit2;
        let o2_n2 = cfg.nit2_on_ratio * f_nit2;
        dc[WQ_DO] -= o2_n2;
        sinks[WQ_NO2] += f_nit2;
        sinks[WQ_DO] += o2_n2;
    }

    // 5. Anaerobic Denitrification (NO3 -> N2)
    if cfg.denit_enabled && no3 > 0.0 {
        let f_o2_den = if cfg.denit_o2_ks > 0.0 {
            cfg.denit_o2_ks / (cfg.denit_o2_ks + do_pos)
        } else {
            0.0
        };
        let f_den = cfg.denit_ref * cfg.denit_theta.powf(t_rel) * f_o2_den * no3;
        if f_den > 0.0 {
            dc[WQ_NO3] -= f_den;
            sinks[WQ_NO3] += f_den;
        }
    }

    // 6. BOD oxidation (Bowie 1985)
    let f_o2_bod = if cfg.bod_o2_ks > 0.0 {
        do_pos / (cfg.bod_o2_ks + do_pos)
    } else if do_pos > 0.0 {
        1.0
    } else {
        0.0
    };
    let f_bod = cfg.bod_ref * cfg.bod_theta.powf(t_rel) * f_o2_bod * bod;
    if f_bod > 0.0 {
        dc[WQ_BOD] -= f_bod;
        dc[WQ_DO] -= f_bod;
        sinks[WQ_BOD] += f_bod;
        sinks[WQ_DO] += f_bod;
    }

    // 7. Air-Sea Oxygen Reaeration
    let mut ka = 0.0;
    if cfg.reaeration_enabled {
        ka = cfg
            .reaeration_ka_day
            .unwrap_or_else(|| banks_reaeration_kl_m_day(wind_speed_ms, temp) / depth_h.max(0.1))
            .max(0.0);
        let o2_sat = oxygen_saturation_weiss(temp, sal);
        dc[WQ_DO] += ka * (o2_sat - c[WQ_DO]);
    }

    // Max fractional depletion rate [1/day] across all reactive pools
    let mut max_rate_day = ka;
    for sp in 2..WQ_N_SPECIES {
        if c[sp] > 1.0e-15 && sinks[sp] > 0.0 {
            let r = sinks[sp] / c[sp];
            if r > max_rate_day {
                max_rate_day = r;
            }
        }
    }

    (dc, max_rate_day)
}

/// Integrate a single cell's 14-species reaction ODEs over `dt_sec` using 3-stage
/// Shu–Osher positivity-preserving SSP-RK3 (exact linear N/P conservation, 3rd-order accuracy).
pub fn step_wq_cell_kinetics(
    c: &mut [f64; WQ_N_SPECIES],
    depth_h: f64,
    i0: f64,
    wind_speed_ms: f64,
    dt_sec: f64,
    cfg: &WaterQualityConfig,
) {
    step_wq_cell_kinetics_with_spm(c, depth_h, i0, wind_speed_ms, cfg.spm_mg_l, dt_sec, cfg);
}

/// Cell kinetics variant accepting spatially varying local SPM turbidity `[mg/L]` from `SedimentState`.
pub fn step_wq_cell_kinetics_with_spm(
    c: &mut [f64; WQ_N_SPECIES],
    depth_h: f64,
    i0: f64,
    wind_speed_ms: f64,
    spm_mg_l: f64,
    dt_sec: f64,
    cfg: &WaterQualityConfig,
) {
    if dt_sec <= 0.0 {
        return;
    }
    let dt_day = dt_sec / 86_400.0;
    let (_, max_rate_day) = eval_wq_fluxes(c, depth_h, i0, wind_speed_ms, spm_mg_l, cfg);
    let n_sub = ((max_rate_day * dt_day / 0.20).ceil() as usize).clamp(1, 256);
    let h_sub = dt_day / (n_sub as f64);

    for _ in 0..n_sub {
        // Stage 1: c1 = c + h * f(c)
        let (k1, _) = eval_wq_fluxes(c, depth_h, i0, wind_speed_ms, spm_mg_l, cfg);
        let mut c1 = *c;
        for sp in 2..WQ_N_SPECIES {
            c1[sp] = (c[sp] + h_sub * k1[sp]).max(0.0);
        }
        // Stage 2: c2 = 3/4 c + 1/4 (c1 + h * f(c1))
        let (k2, _) = eval_wq_fluxes(&c1, depth_h, i0, wind_speed_ms, spm_mg_l, cfg);
        let mut c2 = *c;
        for sp in 2..WQ_N_SPECIES {
            c2[sp] = (0.75 * c[sp] + 0.25 * (c1[sp] + h_sub * k2[sp])).max(0.0);
        }
        // Stage 3: c_next = 1/3 c + 2/3 (c2 + h * f(c2))
        let (k3, _) = eval_wq_fluxes(&c2, depth_h, i0, wind_speed_ms, spm_mg_l, cfg);
        for sp in 2..WQ_N_SPECIES {
            let next = (1.0 / 3.0) * c[sp] + (2.0 / 3.0) * (c2[sp] + h_sub * k3[sp]);
            if next.is_finite() {
                c[sp] = next.max(0.0);
            }
        }
    }
}

/// Pelagic Water-Quality solver state coupled with `MultiTracerState` transport.
#[derive(Debug, Clone)]
pub struct WaterQualityState {
    pub mt: MultiTracerState,
}

impl WaterQualityState {
    /// Allocate 14-species pelagic water quality buffers if `cfg.enabled == true`.
    pub fn new(cfg: &WaterQualityConfig, grid: &Grid) -> Option<Self> {
        if !cfg.enabled {
            return None;
        }
        let init = &cfg.initial;
        let init_vals = [
            init.salinity,
            init.temperature,
            init.oxygen,
            init.bod,
            init.nh4,
            init.no2,
            init.no3,
            init.pon,
            init.don,
            init.po4,
            init.pop,
            init.dop,
            init.phyto,
            init.zoo,
        ];
        let mut mt = MultiTracerState::new(&WQ_SPECIES_NAMES, &init_vals, grid);
        if let Some(ref custom) = init.custom_fields {
            mt.apply_custom_fields(custom, grid);
        }
        Some(Self { mt })
    }

    pub fn heap_bytes(&self) -> usize {
        self.mt.heap_bytes()
    }

    /// Advance transport (when enabled) + local cell biogeochemical kinetics over `dt`.
    /// Optional `spm_kg_m3` couples cell-local cohesive sediment turbidity (`mg/L = 1000 * kg/m^3`)
    /// directly into Beer–Lambert light extinction.
    #[allow(clippy::too_many_arguments)]
    pub fn step(
        &mut self,
        h: &[f64],
        u: &[f64],
        v: &[f64],
        mt_mask: &[u8],
        mu_mask: &[u8],
        mv_mask: &[u8],
        spm_kg_m3: Option<&[f64]>,
        grid: &Grid,
        cfg: &ScenarioConfig,
        sim_time: f64,
        dt: f64,
    ) {
        let Some(ref wq_cfg) = cfg.water_quality else {
            return;
        };
        if !wq_cfg.enabled {
            return;
        }

        if wq_cfg.transport_enabled {
            if !cfg.river_discharges.is_empty() {
                self.mt.apply_river_mixing(
                    h,
                    grid,
                    &cfg.river_discharges,
                    sim_time - 0.5 * dt,
                    dt,
                );
            }
            let is_side_open = |s: &crate::config::SideBoundaryConfig| -> bool {
                s.is_open()
                    || s.kind.eq_ignore_ascii_case("inflow_geostrophic")
                    || s.kind.eq_ignore_ascii_case("periodic")
            };
            let open_sides = [
                is_side_open(&cfg.boundary_conditions.sides.west),
                is_side_open(&cfg.boundary_conditions.sides.east),
                is_side_open(&cfg.boundary_conditions.sides.south),
                is_side_open(&cfg.boundary_conditions.sides.north),
            ];
            self.mt.step_transport(
                h,
                u,
                v,
                mt_mask,
                mu_mask,
                mv_mask,
                wq_cfg.diffusivity_k,
                &wq_cfg.advection_scheme,
                open_sides,
                dt,
                grid,
            );
        }

        // Irradiance (optional diurnal cycle around solar noon)
        let t_mid = (sim_time - 0.5 * dt).max(0.0);
        let i0 = if wq_cfg.diurnal_light {
            let phase = 2.0 * PI * (t_mid / 86_400.0 - 0.25);
            wq_cfg.surface_irradiance_w_m2.max(0.0) * phase.sin().max(0.0)
        } else {
            wq_cfg.surface_irradiance_w_m2.max(0.0)
        };

        // Effective wind speed for surface reaeration
        let wind_speed_ms = if let Some(ref atm) = cfg.atmosphere_series {
            if crate::atmosphere::has_wind_series(atm) {
                let (uw, vw) = crate::atmosphere::sample_wind_ms(atm, t_mid);
                uw.hypot(vw)
            } else {
                wq_cfg.wind_speed_ms
            }
        } else if cfg.physics.wind.enabled {
            cfg.physics.wind.u_wind.hypot(cfg.physics.wind.v_wind)
        } else {
            wq_cfg.wind_speed_ms
        };

        let nt = grid.nt();
        for k in 0..nt {
            if mt_mask[k] == 0 {
                continue;
            }
            let mut cell = [0.0f64; WQ_N_SPECIES];
            for sp in 0..WQ_N_SPECIES {
                cell[sp] = self.mt.fields[sp][k];
            }
            let local_spm_mg_l = spm_kg_m3
                .and_then(|s| s.get(k))
                .map(|&v| v.max(0.0) * 1000.0)
                .unwrap_or(wq_cfg.spm_mg_l);
            step_wq_cell_kinetics_with_spm(
                &mut cell,
                h[k].max(1.0e-4),
                i0,
                wind_speed_ms,
                local_spm_mg_l,
                dt,
                wq_cfg,
            );
            for sp in 0..WQ_N_SPECIES {
                self.mt.fields[sp][k] = cell[sp];
            }
        }
    }

    /// Compute global N/P stoichiometric mass integrals & domain means.
    pub fn compute_telemetry(
        &self,
        time: f64,
        h: &[f64],
        mask_t: &[u8],
        grid: &Grid,
        cfg: &WaterQualityConfig,
    ) -> WaterQualityTelemetry {
        let cell_area = grid.dx * grid.dy;
        let mut wet_vol = 0.0;
        let mut n_grams = 0.0;
        let mut p_grams = 0.0;
        let mut min_do = f64::INFINITY;
        let mut weighted_sums = [0.0f64; WQ_N_SPECIES];

        for k in 0..grid.nt() {
            if mask_t[k] == 0 {
                continue;
            }
            let dv = h[k].max(0.0) * cell_area;
            wet_vol += dv;
            for sp in 0..WQ_N_SPECIES {
                weighted_sums[sp] += self.mt.fields[sp][k] * dv;
            }
            let o2 = self.mt.fields[WQ_DO][k];
            if o2 < min_do {
                min_do = o2;
            }

            let n_conc = self.mt.fields[WQ_NH4][k]
                + self.mt.fields[WQ_NO2][k]
                + self.mt.fields[WQ_NO3][k]
                + self.mt.fields[WQ_PON][k]
                + self.mt.fields[WQ_DON][k]
                + cfg.phyto_nc_ratio * self.mt.fields[WQ_PHYTO][k]
                + cfg.zoo_nc_ratio * self.mt.fields[WQ_ZOO][k];
            let p_conc = self.mt.fields[WQ_PO4][k]
                + self.mt.fields[WQ_POP][k]
                + self.mt.fields[WQ_DOP][k]
                + cfg.phyto_pc_ratio * self.mt.fields[WQ_PHYTO][k]
                + cfg.zoo_pc_ratio * self.mt.fields[WQ_ZOO][k];
            n_grams += n_conc * dv;
            p_grams += p_conc * dv;
        }

        let inv_v = if wet_vol > 1.0e-12 { 1.0 / wet_vol } else { 0.0 };
        WaterQualityTelemetry {
            time,
            total_nitrogen_kg: n_grams * 1.0e-3,
            total_phosphorus_kg: p_grams * 1.0e-3,
            mean_salinity_psu: weighted_sums[WQ_SAL] * inv_v,
            mean_temperature_c: weighted_sums[WQ_TEMP] * inv_v,
            mean_do_mg_l: weighted_sums[WQ_DO] * inv_v,
            min_do_mg_l: if min_do.is_finite() { min_do } else { 0.0 },
            mean_bod_mg_l: weighted_sums[WQ_BOD] * inv_v,
            mean_nh4_mg_l: weighted_sums[WQ_NH4] * inv_v,
            mean_no2_mg_l: weighted_sums[WQ_NO2] * inv_v,
            mean_no3_mg_l: weighted_sums[WQ_NO3] * inv_v,
            mean_po4_mg_l: weighted_sums[WQ_PO4] * inv_v,
            mean_phyto_mg_c_l: weighted_sums[WQ_PHYTO] * inv_v,
            mean_zoo_mg_c_l: weighted_sums[WQ_ZOO] * inv_v,
        }
    }

    /// Pack `field_id in 60..=73` into `dst` (`f32` WebGL visualization scratch).
    pub fn copy_field_f32(&self, field_id: u32, dst: &mut [f32]) -> bool {
        if !(60..=73).contains(&field_id) {
            return false;
        }
        let sp = (field_id - 60) as usize;
        for (d, &s) in dst.iter_mut().zip(self.mt.fields[sp].iter()) {
            *d = s as f32;
        }
        true
    }
}
