//! SHEL v5.1 (Phase 2) — 3D Baroclinic Planetary Primitive Equations Engine (`6 × nc × nc × nz`).
//!
//! Reuses `CubedSphereGrid` (`grid.rs`) and `earth.rs` to run two full 3D global regimes
//! purely in Rust/WASM (`f64`):
//!
//! 1. **3D Atmospheric Hydrostatic $\sigma$-Coordinate GCM (`atmosphere_sigma`)**:
//!    - **Held & Suarez (1994)** benchmark: Newtonian radiative relaxation toward $T_{\text{eq}}(\phi, \sigma)$
//!      + Rayleigh boundary-layer drag ($\sigma > 0.7$) + dry convective adjustment → spontaneous
//!      Hadley/Ferrel cells, subtropical jets, and baroclinic mid-latitude storm tracks.
//!    - **Showman & Polvani (2011) 3D Tidally Locked Exoplanet GCM**: permanent substellar heating /
//!      nightside cooling → 3D equatorial superrotating jet & eastward hot-spot shift.
//!
//! 2. **3D Global Baroclinic Ocean OGCM (`ocean_boussinesq`)**:
//!    - Real Earth continents (`earth.rs`) with exact coastline impermeability, free-surface elevation $\eta$,
//!      Boussinesq hydrostatic baroclinic pressure from $T$, global zonal wind stress (Trades + Westerlies +
//!      Roaring 50s ACC through Drake Passage), surface Haney restoring $T^*(\phi)$, vertical mixing, and
//!      convective adjustment → Subtropical gyres, Antarctic Circumpolar Current, and Meridional Overturning.

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::config::{PlanetaryConfig, ScalarTelemetry};
use crate::hydro3d::eos_density_anomaly_kg_m3;
use crate::planetary::earth::{earth_ocean_depth_m, earth_relief_m, is_earth_land};
use crate::planetary::grid::{xyz_to_panel_xi_eta, CubedSphereGrid, NG, NUM_PANELS};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Baroclinic3DMode {
    AtmosphereSigma,
    OceanBoussinesq,
}

/// Aggregate telemetry + 2D latitude-height meridional cross-sections (`nz × 36`).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Planetary3DTelemetry {
    pub time: f64,
    pub step: u64,
    pub nc: usize,
    pub nz: usize,
    pub mode: String, // "atmosphere_sigma" | "ocean_boussinesq"
    pub preset: String,
    pub radius_m: f64,
    pub omega_rad_s: f64,
    pub gravity_ms2: f64,
    pub total_mass: f64,
    pub rel_mass_drift: f64,
    pub kinetic_energy: f64,
    pub eddy_ke: f64,
    pub max_speed: f64,
    pub min_temp: f64,
    pub max_temp: f64,
    pub min_surface: f64,
    pub max_surface: f64,
    pub cfl: f64,
    pub ocean_fraction: f64,
    pub max_overturning_psi: f64,
    // Phase 3 (v5.2) Climate Feedback telemetry
    pub enable_moisture: bool,
    pub enable_sea_ice: bool,
    pub solar_multiplier: f64,
    pub global_mean_temp_k: f64,
    pub mean_precip_mm_day: f64,
    pub max_precip_mm_day: f64,
    pub global_ice_fraction: f64,
    /// Vertical level labels (e.g. "83 hPa" .. "917 hPa" or "75 m" .. "3400 m").
    pub level_labels: Vec<String>,
    /// Normalized vertical level coordinates (`sigma` in `(0,1)` for atm, `depth_m` for ocean).
    pub level_coords: Vec<f64>,
    /// 36 latitude bin centers (`-87.5° .. +87.5°`).
    pub lat_deg: Vec<f64>,
    /// 2D zonal-mean eastward velocity `[nz * 36]` [m/s] (k=0 top .. nz-1 bottom).
    pub zonal_mean_u_2d: Vec<f64>,
    /// 2D zonal-mean temperature `[nz * 36]` [K for atm, °C for ocean].
    pub zonal_mean_t_2d: Vec<f64>,
    /// 2D meridional overturning streamfunction `[nz * 36]` [10^9 kg/s for atm, Sv for ocean].
    pub zonal_mean_psi_2d: Vec<f64>,
    /// 36-bin zonal-mean precipitation [mm/day] (ITCZ peak when `enable_moisture`).
    pub zonal_mean_precip: Vec<f64>,
    /// 36-bin zonal-mean sea-ice fraction `0..1` (when `enable_sea_ice`).
    pub zonal_mean_ice: Vec<f64>,
    pub heap_bytes: usize,
}

/// Reusable scratch buffers for zero-allocation 3D SSP-RK3 stepping.
#[derive(Debug, Clone)]
struct Workspace3D {
    ps0: Vec<f64>,
    u1_0: Vec<f64>,
    u2_0: Vec<f64>,
    th0: Vec<f64>,
    sal0: Vec<f64>,

    dps: Vec<f64>,
    du1: Vec<f64>,
    du2: Vec<f64>,
    dth: Vec<f64>,
    dsal: Vec<f64>,

    u_con1: Vec<f64>,
    u_con2: Vec<f64>,
    phi: Vec<f64>,
    temp: Vec<f64>,
    bernoulli: Vec<f64>,
    vort: Vec<f64>,
    div_mass: Vec<f64>,
    /// Vertical interface velocity `[ (nz+1) * total_padded ]`: `sigma_dot` [1/s] or `w` [m/s].
    w_int: Vec<f64>,
    ln_ps: Vec<f64>,

    vx: Vec<f64>,
    vy: Vec<f64>,
    vz: Vec<f64>,

    fx_m: Vec<f64>,
    fy_m: Vec<f64>,
    fx_t: Vec<f64>,
    fy_t: Vec<f64>,
    fx_s: Vec<f64>,
    fy_s: Vec<f64>,
}

impl Workspace3D {
    fn new(grid: &CubedSphereGrid, nz: usize) -> Self {
        let n2 = grid.total_padded;
        let n3 = nz * n2;
        let nx = NUM_PANELS * (grid.nc + 1) * grid.nc;
        let ny = NUM_PANELS * grid.nc * (grid.nc + 1);
        Self {
            ps0: vec![0.0; n2],
            u1_0: vec![0.0; n3],
            u2_0: vec![0.0; n3],
            th0: vec![0.0; n3],
            sal0: vec![0.0; n3],
            dps: vec![0.0; n2],
            du1: vec![0.0; n3],
            du2: vec![0.0; n3],
            dth: vec![0.0; n3],
            dsal: vec![0.0; n3],
            u_con1: vec![0.0; n3],
            u_con2: vec![0.0; n3],
            phi: vec![0.0; n3],
            temp: vec![0.0; n3],
            bernoulli: vec![0.0; n3],
            vort: vec![0.0; n3],
            div_mass: vec![0.0; n3],
            w_int: vec![0.0; (nz + 1) * n2],
            ln_ps: vec![0.0; n2],
            vx: vec![0.0; n2],
            vy: vec![0.0; n2],
            vz: vec![0.0; n2],
            fx_m: vec![0.0; nx],
            fy_m: vec![0.0; ny],
            fx_t: vec![0.0; nx],
            fy_t: vec![0.0; ny],
            fx_s: vec![0.0; nx],
            fy_s: vec![0.0; ny],
        }
    }

    fn heap_bytes(&self) -> usize {
        let caps = self.ps0.capacity()
            + self.u1_0.capacity()
            + self.u2_0.capacity()
            + self.th0.capacity()
            + self.dps.capacity()
            + self.du1.capacity()
            + self.du2.capacity()
            + self.dth.capacity()
            + self.u_con1.capacity()
            + self.u_con2.capacity()
            + self.phi.capacity()
            + self.temp.capacity()
            + self.bernoulli.capacity()
            + self.vort.capacity()
            + self.div_mass.capacity()
            + self.w_int.capacity()
            + self.ln_ps.capacity()
            + self.vx.capacity()
            + self.vy.capacity()
            + self.vz.capacity()
            + self.fx_m.capacity()
            + self.fy_m.capacity()
            + self.fx_t.capacity()
            + self.fy_t.capacity();
        caps * std::mem::size_of::<f64>()
    }
}

/// Complete 3D Baroclinic Planetary GCM state (`6 × nc × nc × nz`).
#[derive(Debug, Clone)]
pub struct Planetary3DState {
    pub cfg: PlanetaryConfig,
    pub mode: Baroclinic3DMode,
    pub grid: CubedSphereGrid,
    pub nz: usize,
    /// Vertical layer thicknesses: `dsigma[k]` (sum=1) for atmosphere, `dz[k]` [m] for ocean.
    pub d_lev: Vec<f64>,
    /// Layer mid-level coordinates: `sigma_mid[k]` in `(0,1)` for atm, `z_mid[k]` [m] for ocean.
    pub lev_mid: Vec<f64>,
    /// Interface coordinates (`len = nz + 1`): `sigma_int` in `[0,1]` or `z_int` [m].
    pub lev_int: Vec<f64>,
    pub level_labels: Vec<String>,
    /// Total depth `H_tot` [m] (for ocean) or reference surface pressure `p0` [Pa] (for atmosphere).
    pub ref_scale: f64,
    /// Maximum ocean depth [m] (used for external barotropic wave speed `c_ext`).
    pub max_depth_m: f64,
    /// Real Earth bathymetry column depth `H(lon, lat)` [m] (`> 0` ocean, `0` land) for `OceanBoussinesq`.
    pub depth_m: Vec<f64>,
    /// Full signed NOAA ETOPO1 relief [m] (`< 0` ocean floor, `>= 0` continental topography) for visualization.
    pub topo_m: Vec<f64>,
    pub mask: Vec<u8>,
    /// 2D surface variable: `p_s` [Pa] for atmosphere, free-surface elevation `eta` [m] for ocean.
    pub ps: Vec<f64>,
    /// 3D covariant velocity `[nz * total_padded]` (`k=0` top .. `nz-1` bottom).
    pub u1: Vec<f64>,
    pub u2: Vec<f64>,
    /// 3D thermodynamic scalar `[nz * total_padded]`: potential temp `theta` [K] (atm) or `theta` [°C] (ocean).
    pub theta: Vec<f64>,
    /// 3D prognostic salinity `S` [psu] (`len = nz * total_padded` for `OceanBoussinesq`, else empty).
    pub salinity: Vec<f64>,
    /// 3D UNESCO-1983 potential density anomaly `sigma_theta = rho(theta, S) - 1025` [kg/m³] (ocean).
    pub rho_anom: Vec<f64>,
    /// 3D Brunt-Väisälä buoyancy frequency squared `N² = -(g/rho0) d(sigma_theta)/dz` [s⁻²] (ocean).
    pub n2_bv: Vec<f64>,
    // ---- Phase 3 (v5.2): Prognostic Moisture & Sea Ice ----
    pub enable_moisture: bool,
    pub enable_sea_ice: bool,
    pub solar_multiplier: f64,
    /// 3D specific humidity `q` [kg/kg] (`len = nz * total_padded` when `enable_moisture`, else empty).
    pub q_hum: Vec<f64>,
    /// 2D instantaneous precipitation rate [mm/day] (`len = total_padded`).
    pub precip_mm_day: Vec<f64>,
    /// 2D sea-ice thickness [m] (`len = total_padded`).
    pub ice_thick: Vec<f64>,
    /// 2D sea-ice fractional cover `0..1` (`len = total_padded`).
    pub ice_frac: Vec<f64>,
    ws: Workspace3D,
    pub step_count: u64,
    pub sim_time: f64,
    pub initial_mass: f64,
    pub telemetry: Planetary3DTelemetry,
}

impl Planetary3DState {
    pub fn new(cfg: &PlanetaryConfig, dt: f64) -> Option<Self> {
        if !cfg.enabled || cfg.nz < 2 {
            return None;
        }
        let nc = cfg.nc.clamp(8, 48);
        let nz = cfg.nz.clamp(3, 12);
        let mode = if cfg.baroclinic_mode.eq_ignore_ascii_case("ocean_boussinesq")
            || cfg.preset.eq_ignore_ascii_case("earth_3d_ocean")
        {
            Baroclinic3DMode::OceanBoussinesq
        } else {
            Baroclinic3DMode::AtmosphereSigma
        };

        let radius = if cfg.radius_m > 0.0 {
            cfg.radius_m
        } else {
            6.371_22e6
        };
        let omega = cfg.omega_rad_s;
        let grid = CubedSphereGrid::new(nc, radius, omega);
        let n2 = grid.total_padded;
        let n3 = nz * n2;

        // Vertical grid setup
        let (d_lev, lev_mid, lev_int, level_labels, ref_scale) = match mode {
            Baroclinic3DMode::AtmosphereSigma => {
                let ds = 1.0 / (nz as f64);
                let mut dl = vec![ds; nz];
                let mut lm = Vec::with_capacity(nz);
                let mut li = Vec::with_capacity(nz + 1);
                let mut labels = Vec::with_capacity(nz);
                li.push(0.0);
                let p0_hpa = (if cfg.ref_pressure_pa > 0.0 {
                    cfg.ref_pressure_pa
                } else {
                    1.0e5
                }) / 100.0;
                for k in 0..nz {
                    let s_mid = (k as f64 + 0.5) * ds;
                    lm.push(s_mid);
                    li.push((k as f64 + 1.0) * ds);
                    labels.push(format!("{:.0} hPa", s_mid * p0_hpa));
                }
                dl[0] = ds;
                let p0 = if cfg.ref_pressure_pa > 0.0 {
                    cfg.ref_pressure_pa
                } else {
                    1.0e5
                };
                (dl, lm, li, labels, p0)
            }
            Baroclinic3DMode::OceanBoussinesq => {
                let h_tot = if cfg.mean_depth_m > 0.0 {
                    cfg.mean_depth_m
                } else {
                    4000.0
                };
                // Smoothly stretched vertical ocean levels (finer near surface, deeper in abyss)
                let mut raw_w = Vec::with_capacity(nz);
                let mut w_sum = 0.0;
                for k in 0..nz {
                    let w = 1.0 + 2.2 * (k as f64) / ((nz - 1).max(1) as f64);
                    raw_w.push(w);
                    w_sum += w;
                }
                let mut dl = Vec::with_capacity(nz);
                let mut lm = Vec::with_capacity(nz);
                let mut li = Vec::with_capacity(nz + 1);
                let mut labels = Vec::with_capacity(nz);
                let mut z_acc = 0.0;
                li.push(0.0);
                for k in 0..nz {
                    let dz = h_tot * raw_w[k] / w_sum;
                    let z_mid = z_acc + 0.5 * dz;
                    z_acc += dz;
                    dl.push(dz);
                    lm.push(z_mid);
                    li.push(z_acc);
                    labels.push(format!("{:.0} m", z_mid));
                }
                (dl, lm, li, labels, h_tot)
            }
        };

        let mut mask = vec![1u8; n2];
        let mut depth_m = vec![ref_scale; n2];
        let mut topo_m = vec![0.0; n2];
        let mut max_depth_m = ref_scale;
        if mode == Baroclinic3DMode::OceanBoussinesq || cfg.use_earth_continents {
            for idx in 0..n2 {
                let lon = grid.lon[idx];
                let lat = grid.lat[idx];
                topo_m[idx] = earth_relief_m(lon, lat);
                if is_earth_land(lon, lat) {
                    mask[idx] = 0;
                    depth_m[idx] = 0.0;
                } else {
                    depth_m[idx] = earth_ocean_depth_m(lon, lat, ref_scale).clamp(400.0, 6000.0);
                }
            }
            grid.exchange_mask_halo(&mut mask);
            grid.exchange_scalar_halo(&mut topo_m);
            grid.exchange_scalar_halo(&mut depth_m);

            // Two ocean-interior Laplacian passes on `depth_m` (with 800 m shelf floor for coarse
            // ~300-500 km planetary cells) so isolated 1-cell seamounts (e.g. Hawaii) do not excite
            // 2*dx collocated checkerboard modes while preserving all basins, ridges & trenches.
            let ns = grid.ns;
            for _pass in 0..2 {
                let mut sm = depth_m.clone();
                for p in 0..NUM_PANELS {
                    let base = p * ns * ns;
                    for j in 0..nc {
                        let row = base + (j + NG) * ns;
                        for i in 0..nc {
                            let idx = row + i + NG;
                            if mask[idx] == 0 {
                                continue;
                            }
                            let mut sum = 4.0 * depth_m[idx];
                            let mut w = 4.0;
                            for nb in [idx - 1, idx + 1, idx - ns, idx + ns] {
                                if mask[nb] != 0 {
                                    sum += depth_m[nb];
                                    w += 1.0;
                                }
                            }
                            sm[idx] = (sum / w).clamp(800.0, 6000.0);
                        }
                    }
                }
                depth_m = sm;
                grid.exchange_scalar_halo(&mut depth_m);
            }
            max_depth_m = depth_m.iter().copied().fold(ref_scale, f64::max);
        }

        let mut ps = vec![0.0; n2];
        let u1 = vec![0.0; n3];
        let u2 = vec![0.0; n3];
        let mut theta = vec![0.0; n3];
        let mut salinity = if mode == Baroclinic3DMode::OceanBoussinesq {
            vec![34.7; n3]
        } else {
            Vec::new()
        };
        let rho_anom = if mode == Baroclinic3DMode::OceanBoussinesq {
            vec![0.0; n3]
        } else {
            Vec::new()
        };
        let n2_bv = if mode == Baroclinic3DMode::OceanBoussinesq {
            vec![0.0; n3]
        } else {
            Vec::new()
        };

        // Initialize 3D temperature / potential temperature & surface pressure / elevation
        let rd = if cfg.gas_constant_rd > 0.0 {
            cfg.gas_constant_rd
        } else {
            287.05
        };
        let cp = if cfg.specific_heat_cp > 0.0 {
            cfg.specific_heat_cp
        } else {
            1004.5
        };
        let kappa = rd / cp;

        match mode {
            Baroclinic3DMode::AtmosphereSigma => {
                let p0 = ref_scale;
                for idx in 0..n2 {
                    ps[idx] = p0;
                }
                let is_exo = cfg.preset.eq_ignore_ascii_case("tidally_locked_3d");
                let dty = if cfg.delta_temp_y_k > 0.0 {
                    cfg.delta_temp_y_k
                } else {
                    60.0
                };
                let dtz = if cfg.delta_theta_z_k > 0.0 {
                    cfg.delta_theta_z_k
                } else {
                    10.0
                };
                for k in 0..nz {
                    let sig = lev_mid[k];
                    let exner = sig.powf(kappa);
                    for p in 0..NUM_PANELS {
                        for j in 0..nc {
                            for i in 0..nc {
                                let idx = grid.idx(p, i, j);
                                let lon = grid.lon[idx];
                                let lat = grid.lat[idx];
                                let (slat, clat) = lat.sin_cos();
                                let t_eq = if is_exo {
                                    exoplanet_teq(lon, lat, sig, dty, exner)
                                } else {
                                    held_suarez_teq(slat, clat, sig, dty, dtz, exner)
                                };
                                // Small deterministic baroclinic wave seed (m = 4, 5) to trigger storm tracks
                                let seed = if is_exo {
                                    0.0
                                } else {
                                    1.2 * (4.0 * lon).cos() * (2.0 * lat).sin().powi(2)
                                        + 0.8 * (5.0 * lon + 1.1).sin() * clat * clat
                                };
                                theta[k * n2 + idx] = (t_eq + seed) / exner;
                            }
                        }
                    }
                }
            }
            Baroclinic3DMode::OceanBoussinesq => {
                let dty = if cfg.delta_temp_y_k > 0.0 {
                    cfg.delta_temp_y_k
                } else {
                    28.0
                };
                for k in 0..nz {
                    let z_frac = lev_mid[k] / ref_scale;
                    // Exponential thermocline & halocline stratification
                    let vert_decay = (-z_frac / 0.25).exp();
                    for idx in 0..n2 {
                        let lat = grid.lat[idx];
                        let lon = grid.lon[idx];
                        let clat = lat.cos();
                        let t_surf = -1.0 + dty * clat * clat;
                        let s_surf = global_ocean_surface_salinity_clim(lon, lat);
                        // Initialize even land cells with the smooth background climatology so
                        // cubed-sphere panel-edge ghost interpolation near coastlines never
                        // introduces artificial 0 psu freshwater spikes into adjacent wet halos.
                        theta[k * n2 + idx] = 2.0 + (t_surf - 2.0) * vert_decay;
                        salinity[k * n2 + idx] = 34.7 + (s_surf - 34.7) * vert_decay;
                    }
                }
            }
        }

        let enable_moisture = cfg.enable_moisture && mode == Baroclinic3DMode::AtmosphereSigma;
        let enable_sea_ice = cfg.enable_sea_ice && mode == Baroclinic3DMode::AtmosphereSigma;
        let solar_multiplier = if cfg.solar_multiplier > 0.0 {
            cfg.solar_multiplier
        } else {
            1.0
        };
        let mut q_hum = if enable_moisture {
            vec![0.0; n3]
        } else {
            Vec::new()
        };
        let precip_mm_day = vec![0.0; n2];
        let mut ice_thick = vec![0.0; n2];
        let mut ice_frac = vec![0.0; n2];

        if enable_moisture {
            for k in 0..nz {
                let sig = lev_mid[k];
                let exner = sig.powf(kappa);
                for idx in 0..n2 {
                    let t_k = theta[k * n2 + idx] * exner;
                    let p_k = sig * ref_scale;
                    // Start at 75% relative humidity in lower troposphere, drier aloft
                    let rh0 = 0.35 + 0.45 * sig;
                    q_hum[k * n2 + idx] = rh0 * saturation_specific_humidity(t_k, p_k);
                }
            }
        }
        if enable_sea_ice {
            for idx in 0..n2 {
                let abs_lat = grid.lat[idx].abs().to_degrees();
                if abs_lat > 62.0 {
                    let h_i = ((abs_lat - 62.0) / 28.0).clamp(0.0, 1.0) * 1.6;
                    ice_thick[idx] = h_i;
                    ice_frac[idx] = (h_i / 0.4).clamp(0.0, 1.0);
                }
            }
        }

        let ws = Workspace3D::new(&grid, nz);
        let mut state = Self {
            cfg: cfg.clone(),
            mode,
            grid,
            nz,
            d_lev,
            lev_mid,
            lev_int,
            level_labels: level_labels.clone(),
            ref_scale,
            max_depth_m,
            depth_m,
            topo_m,
            mask,
            ps,
            u1,
            u2,
            theta,
            salinity,
            rho_anom,
            n2_bv,
            enable_moisture,
            enable_sea_ice,
            solar_multiplier,
            q_hum,
            precip_mm_day,
            ice_thick,
            ice_frac,
            ws,
            step_count: 0,
            sim_time: 0.0,
            initial_mass: 0.0,
            telemetry: Planetary3DTelemetry {
                time: 0.0,
                step: 0,
                nc,
                nz,
                mode: match mode {
                    Baroclinic3DMode::AtmosphereSigma => "atmosphere_sigma".to_string(),
                    Baroclinic3DMode::OceanBoussinesq => "ocean_boussinesq".to_string(),
                },
                preset: cfg.preset.clone(),
                radius_m: radius,
                omega_rad_s: omega,
                gravity_ms2: cfg.gravity_ms2,
                total_mass: 0.0,
                rel_mass_drift: 0.0,
                kinetic_energy: 0.0,
                eddy_ke: 0.0,
                max_speed: 0.0,
                min_temp: 0.0,
                max_temp: 0.0,
                min_surface: 0.0,
                max_surface: 0.0,
                cfl: 0.0,
                ocean_fraction: 1.0,
                max_overturning_psi: 0.0,
                enable_moisture,
                enable_sea_ice,
                solar_multiplier,
                global_mean_temp_k: 0.0,
                mean_precip_mm_day: 0.0,
                max_precip_mm_day: 0.0,
                global_ice_fraction: 0.0,
                level_labels,
                level_coords: Vec::new(),
                lat_deg: Vec::new(),
                zonal_mean_u_2d: Vec::new(),
                zonal_mean_t_2d: Vec::new(),
                zonal_mean_psi_2d: Vec::new(),
                zonal_mean_precip: Vec::new(),
                zonal_mean_ice: Vec::new(),
                heap_bytes: 0,
            },
        };

        state.exchange_all_halos();
        state.evaluate_rhs();
        state.initial_mass = state.compute_total_mass();
        state.recompute_telemetry(dt);
        Some(state)
    }

    fn compute_total_mass(&self) -> f64 {
        let nc = self.grid.nc;
        let g = self.cfg.gravity_ms2.max(0.1);
        let mut mass = 0.0;
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let area = self.grid.cell_area[idx];
                    match self.mode {
                        Baroclinic3DMode::AtmosphereSigma => {
                            mass += (self.ps[idx] / g) * area;
                        }
                        Baroclinic3DMode::OceanBoussinesq => {
                            mass += (self.depth_m[idx] + self.ps[idx]) * area;
                        }
                    }
                }
            }
        }
        mass
    }

    fn exchange_all_halos(&mut self) {
        let n2 = self.grid.total_padded;
        self.grid.exchange_scalar_halo(&mut self.ps);
        for k in 0..self.nz {
            let off = k * n2;
            self.grid
                .exchange_scalar_halo(&mut self.theta[off..off + n2]);
            if !self.salinity.is_empty() {
                self.grid
                    .exchange_scalar_halo(&mut self.salinity[off..off + n2]);
            }
            self.grid.exchange_vector_halo(
                &mut self.u1[off..off + n2],
                &mut self.u2[off..off + n2],
                &mut self.ws.vx,
                &mut self.ws.vy,
                &mut self.ws.vz,
            );
            for idx in 0..n2 {
                if self.mask[idx] == 0 {
                    self.u1[off + idx] = 0.0;
                    self.u2[off + idx] = 0.0;
                }
            }
        }
    }

    /// Evaluate 3D baroclinic RHS into `self.ws.{dps, du1, du2, dth}`.
    fn evaluate_rhs(&mut self) {
        self.evaluate_rhs_opts(1.0, true, 0.0);
    }

    /// Evaluate 3D baroclinic RHS with explicit barotropic PG weight `bt_pg_weight`,
    /// optional explicit Coriolis (`false` when semi-implicit step applies exact analytical rotation),
    /// and optional timestep `dt_cap` to keep explicit hyperdiffusion/coastal drag strictly bounded.
    fn evaluate_rhs_opts(&mut self, bt_pg_weight: f64, include_coriolis: bool, dt_cap: f64) {
        self.exchange_all_halos();

        let nc = self.grid.nc;
        let ns = self.grid.ns;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let inv_dxi = 1.0 / self.grid.dxi;
        let inv_2dxi = 0.5 / self.grid.dxi;
        let inv_12dxi = 1.0 / (12.0 * self.grid.dxi);
        let g = self.cfg.gravity_ms2.max(0.1);
        let rd = if self.cfg.gas_constant_rd > 0.0 {
            self.cfg.gas_constant_rd
        } else {
            287.05
        };
        let cp = if self.cfg.specific_heat_cp > 0.0 {
            self.cfg.specific_heat_cp
        } else {
            1004.5
        };
        let kappa = rd / cp;
        let p0 = self.ref_scale;

        // 1. Precompute contravariant velocities, temperature T_k, hydrostatic geopotential/pressure, and Bernoulli head
        match self.mode {
            Baroclinic3DMode::AtmosphereSigma => {
                for idx in 0..n2 {
                    self.ws.ln_ps[idx] = self.ps[idx].max(1e3).ln();
                }
                for k in 0..nz {
                    let off = k * n2;
                    let sig = self.lev_mid[k];
                    for idx in 0..n2 {
                        let c1 = self.u1[off + idx];
                        let c2 = self.u2[off + idx];
                        let (uc1, uc2) = self.grid.cov_to_con(idx, c1, c2);
                        self.ws.u_con1[off + idx] = uc1;
                        self.ws.u_con2[off + idx] = uc2;
                        let exner = ((sig * self.ps[idx]).max(100.0) / p0).powf(kappa);
                        self.ws.temp[off + idx] = self.theta[off + idx] * exner;
                    }
                }
                // Hydrostatic geopotential integrated bottom-to-top (k = nz-1 .. 0)
                for idx in 0..n2 {
                    let k_bot = nz - 1;
                    let off_b = k_bot * n2;
                    let t_bot = self.ws.temp[off_b + idx];
                    let mut phi_k = rd * t_bot * (1.0 / self.lev_mid[k_bot]).ln();
                    self.ws.phi[off_b + idx] = phi_k;
                    let ke_b = 0.5
                        * (self.u1[off_b + idx] * self.ws.u_con1[off_b + idx]
                            + self.u2[off_b + idx] * self.ws.u_con2[off_b + idx]);
                    self.ws.bernoulli[off_b + idx] = phi_k + ke_b;

                    for k in (0..k_bot).rev() {
                        let off = k * n2;
                        let off_below = (k + 1) * n2;
                        let t_avg = 0.5 * (self.ws.temp[off + idx] + self.ws.temp[off_below + idx]);
                        phi_k += rd * t_avg * (self.lev_mid[k + 1] / self.lev_mid[k]).ln();
                        self.ws.phi[off + idx] = phi_k;
                        let ke = 0.5
                            * (self.u1[off + idx] * self.ws.u_con1[off + idx]
                                + self.u2[off + idx] * self.ws.u_con2[off + idx]);
                        self.ws.bernoulli[off + idx] = phi_k + ke;
                    }
                }
            }
            Baroclinic3DMode::OceanBoussinesq => {
                const RHO0: f64 = 1025.0;
                let has_sal = !self.salinity.is_empty();
                for k in 0..nz {
                    let off = k * n2;
                    for idx in 0..n2 {
                        let c1 = self.u1[off + idx];
                        let c2 = self.u2[off + idx];
                        let (uc1, uc2) = self.grid.cov_to_con(idx, c1, c2);
                        self.ws.u_con1[off + idx] = uc1;
                        self.ws.u_con2[off + idx] = uc2;
                        self.ws.temp[off + idx] = self.theta[off + idx];
                    }
                }
                // Full nonlinear UNESCO-1983 (Millero & Poisson 1981) EOS rho'(theta, S) strictly in f64
                // + downward hydrostatic baroclinic pressure integral + Brunt-Väisälä frequency N²
                for idx in 0..n2 {
                    if self.mask[idx] == 0 {
                        for k in 0..nz {
                            self.ws.phi[k * n2 + idx] = 0.0;
                            self.ws.bernoulli[k * n2 + idx] = 0.0;
                            if has_sal {
                                self.rho_anom[k * n2 + idx] = 0.0;
                                self.n2_bv[k * n2 + idx] = 0.0;
                            }
                        }
                        continue;
                    }
                    let mut p_bc = bt_pg_weight * g * self.ps[idx]; // explicit fraction of barotropic g * eta
                    for k in 0..nz {
                        let off = k * n2;
                        let sal_k = if has_sal { self.salinity[off + idx] } else { 34.7 };
                        let rho_p = eos_density_anomaly_kg_m3(
                            self.theta[off + idx],
                            sal_k,
                            RHO0,
                            "unesco_1983",
                        );
                        if has_sal {
                            self.rho_anom[off + idx] = rho_p;
                        }
                        let rho_rel = rho_p / RHO0;
                        let p_mid = p_bc + 0.5 * g * rho_rel * self.d_lev[k];
                        p_bc += g * rho_rel * self.d_lev[k];
                        self.ws.phi[off + idx] = p_mid;
                        let ke = 0.5
                            * (self.u1[off + idx] * self.ws.u_con1[off + idx]
                                + self.u2[off + idx] * self.ws.u_con2[off + idx]);
                        self.ws.bernoulli[off + idx] = p_mid + ke;
                    }
                    // Brunt-Väisälä buoyancy frequency squared N² = (g / rho0) * d(sigma_theta)/dz_down [s⁻²]
                    if has_sal {
                        for k in 0..nz {
                            let k_up = k.saturating_sub(1);
                            let k_dn = (k + 1).min(nz - 1);
                            let dz_span = (self.lev_mid[k_dn] - self.lev_mid[k_up]).max(1.0);
                            let drho = self.rho_anom[k_dn * n2 + idx] - self.rho_anom[k_up * n2 + idx];
                            self.n2_bv[k * n2 + idx] = (g / RHO0) * drho / dz_span;
                        }
                    }
                }
            }
        }

        // 2. Per-layer horizontal mass, temperature & salinity fluxes + exact 12-edge matching
        self.ws.dps.fill(0.0);
        self.ws.dth.fill(0.0);
        self.ws.dsal.fill(0.0);
        let has_sal = self.mode == Baroclinic3DMode::OceanBoussinesq && !self.salinity.is_empty();

        let c_ext = match self.mode {
            Baroclinic3DMode::AtmosphereSigma => 310.0,
            Baroclinic3DMode::OceanBoussinesq => (g * self.max_depth_m).sqrt(),
        };
        let diss_scale = match self.mode {
            Baroclinic3DMode::AtmosphereSigma => 1.0,
            Baroclinic3DMode::OceanBoussinesq => 1.0 / self.ref_scale.max(1.0),
        };
        let inv_ref_scale = 1.0 / self.ref_scale.max(1.0);

        for k in 0..nz {
            let off = k * n2;
            let weight_k = self.d_lev[k];

            for p in 0..NUM_PANELS {
                let base = p * ns * ns;
                // xi-faces
                for j in 0..nc {
                    let row = base + (j + NG) * ns;
                    for i_face in 0..=nc {
                        let ii = i_face + NG;
                        let idx_r = row + ii;
                        let idx_l = idx_r - 1;
                        let fidx = self.grid.xface_idx(p, i_face, j);
                        if self.mask[idx_l] == 0 || self.mask[idx_r] == 0 {
                            self.ws.fx_m[fidx] = 0.0;
                            self.ws.fx_t[fidx] = 0.0;
                            if has_sal {
                                self.ws.fx_s[fidx] = 0.0;
                            }
                            continue;
                        }
                        let m_l = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => self.ps[idx_l],
                            Baroclinic3DMode::OceanBoussinesq => self.depth_m[idx_l] * inv_ref_scale,
                        };
                        let m_r = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => self.ps[idx_r],
                            Baroclinic3DMode::OceanBoussinesq => self.depth_m[idx_r] * inv_ref_scale,
                        };
                        let fl = self.grid.sqrt_g[idx_l] * m_l * self.ws.u_con1[off + idx_l];
                        let fr = self.grid.sqrt_g[idx_r] * m_r * self.ws.u_con1[off + idx_r];

                        let lam = 0.5
                            * (self.ws.u_con1[off + idx_l].abs()
                                + self.ws.u_con1[off + idx_r].abs())
                            + c_ext * self.grid.g_inv11_xface[fidx].sqrt();
                        let sg_f = self.grid.sqrt_g_xface[fidx];

                        let idx_ll = idx_l - 1;
                        let idx_rr = idx_r + 1;
                        let f_mass = if self.mask[idx_ll] != 0 && self.mask[idx_rr] != 0 {
                            let d3_ps = self.ps[idx_rr] - 3.0 * self.ps[idx_r]
                                + 3.0 * self.ps[idx_l]
                                - self.ps[idx_ll];
                            0.5 * (fl + fr) + (0.08 / 12.0) * lam * sg_f * diss_scale * d3_ps
                        } else {
                            let d1_ps = self.ps[idx_r] - self.ps[idx_l];
                            0.5 * (fl + fr) - 0.15 * lam * sg_f * diss_scale * d1_ps
                        };

                        self.ws.fx_m[fidx] = f_mass;
                        let th_up = if f_mass >= 0.0 {
                            self.theta[off + idx_l]
                        } else {
                            self.theta[off + idx_r]
                        };
                        self.ws.fx_t[fidx] = f_mass * th_up;
                        if has_sal {
                            let s_up = if f_mass >= 0.0 {
                                self.salinity[off + idx_l]
                            } else {
                                self.salinity[off + idx_r]
                            };
                            self.ws.fx_s[fidx] = f_mass * s_up;
                        }
                    }
                }

                // eta-faces
                for j_face in 0..=nc {
                    let jj = j_face + NG;
                    let row_n = base + jj * ns;
                    let row_s = base + (jj - 1) * ns;
                    let row_ss = base + (jj - 2) * ns;
                    let row_nn = base + (jj + 1) * ns;
                    for i in 0..nc {
                        let ii = i + NG;
                        let idx_s = row_s + ii;
                        let idx_n = row_n + ii;
                        let fidx = self.grid.yface_idx(p, i, j_face);
                        if self.mask[idx_s] == 0 || self.mask[idx_n] == 0 {
                            self.ws.fy_m[fidx] = 0.0;
                            self.ws.fy_t[fidx] = 0.0;
                            if has_sal {
                                self.ws.fy_s[fidx] = 0.0;
                            }
                            continue;
                        }
                        let m_s = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => self.ps[idx_s],
                            Baroclinic3DMode::OceanBoussinesq => self.depth_m[idx_s] * inv_ref_scale,
                        };
                        let m_n = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => self.ps[idx_n],
                            Baroclinic3DMode::OceanBoussinesq => self.depth_m[idx_n] * inv_ref_scale,
                        };
                        let fs = self.grid.sqrt_g[idx_s] * m_s * self.ws.u_con2[off + idx_s];
                        let fn_ = self.grid.sqrt_g[idx_n] * m_n * self.ws.u_con2[off + idx_n];

                        let lam = 0.5
                            * (self.ws.u_con2[off + idx_s].abs()
                                + self.ws.u_con2[off + idx_n].abs())
                            + c_ext * self.grid.g_inv22_yface[fidx].sqrt();
                        let sg_f = self.grid.sqrt_g_yface[fidx];

                        let idx_ss = row_ss + ii;
                        let idx_nn = row_nn + ii;
                        let f_mass = if self.mask[idx_ss] != 0 && self.mask[idx_nn] != 0 {
                            let d3_ps = self.ps[idx_nn] - 3.0 * self.ps[idx_n]
                                + 3.0 * self.ps[idx_s]
                                - self.ps[idx_ss];
                            0.5 * (fs + fn_) + (0.08 / 12.0) * lam * sg_f * diss_scale * d3_ps
                        } else {
                            let d1_ps = self.ps[idx_n] - self.ps[idx_s];
                            0.5 * (fs + fn_) - 0.15 * lam * sg_f * diss_scale * d1_ps
                        };

                        self.ws.fy_m[fidx] = f_mass;
                        let th_up = if f_mass >= 0.0 {
                            self.theta[off + idx_s]
                        } else {
                            self.theta[off + idx_n]
                        };
                        self.ws.fy_t[fidx] = f_mass * th_up;
                        if has_sal {
                            let s_up = if f_mass >= 0.0 {
                                self.salinity[off + idx_s]
                            } else {
                                self.salinity[off + idx_n]
                            };
                            self.ws.fy_s[fidx] = f_mass * s_up;
                        }
                    }
                }
            }

            // Exact 12-edge pairwise flux matching for machine-precision global mass conservation
            for pair in &self.grid.edge_pairs {
                let fa = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a);
                let fb = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b);
                let avg_a = 0.5 * (fa + pair.sign_b_to_a * fb);
                set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a, avg_a);
                set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b, pair.sign_b_to_a * avg_a);

                let ta = get_ef(&self.grid, &self.ws.fx_t, &self.ws.fy_t, pair.panel_a, pair.edge_a, pair.idx_a);
                let tb = get_ef(&self.grid, &self.ws.fx_t, &self.ws.fy_t, pair.panel_b, pair.edge_b, pair.idx_b);
                let tavg_a = 0.5 * (ta + pair.sign_b_to_a * tb);
                set_ef(&self.grid, &mut self.ws.fx_t, &mut self.ws.fy_t, pair.panel_a, pair.edge_a, pair.idx_a, tavg_a);
                set_ef(&self.grid, &mut self.ws.fx_t, &mut self.ws.fy_t, pair.panel_b, pair.edge_b, pair.idx_b, pair.sign_b_to_a * tavg_a);

                if has_sal {
                    let sa = get_ef(&self.grid, &self.ws.fx_s, &self.ws.fy_s, pair.panel_a, pair.edge_a, pair.idx_a);
                    let sb = get_ef(&self.grid, &self.ws.fx_s, &self.ws.fy_s, pair.panel_b, pair.edge_b, pair.idx_b);
                    let savg_a = 0.5 * (sa + pair.sign_b_to_a * sb);
                    set_ef(&self.grid, &mut self.ws.fx_s, &mut self.ws.fy_s, pair.panel_a, pair.edge_a, pair.idx_a, savg_a);
                    set_ef(&self.grid, &mut self.ws.fx_s, &mut self.ws.fy_s, pair.panel_b, pair.edge_b, pair.idx_b, pair.sign_b_to_a * savg_a);
                }
            }

            // Accumulate horizontal mass divergence per layer and vertically integrated dps/dt
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            self.ws.div_mass[off + idx] = 0.0;
                            continue;
                        }
                        let fx_w = self.ws.fx_m[self.grid.xface_idx(p, i, j)];
                        let fx_e = self.ws.fx_m[self.grid.xface_idx(p, i + 1, j)];
                        let fy_s = self.ws.fy_m[self.grid.yface_idx(p, i, j)];
                        let fy_n = self.ws.fy_m[self.grid.yface_idx(p, i, j + 1)];
                        let div_m = ((fx_e - fx_w) + (fy_n - fy_s)) * inv_dxi * self.grid.inv_sqrt_g[idx];
                        self.ws.div_mass[off + idx] = div_m;
                        self.ws.dps[idx] -= weight_k * div_m;

                        // Horizontal flux-form temperature advection
                        let tx_w = self.ws.fx_t[self.grid.xface_idx(p, i, j)];
                        let tx_e = self.ws.fx_t[self.grid.xface_idx(p, i + 1, j)];
                        let ty_s = self.ws.fy_t[self.grid.yface_idx(p, i, j)];
                        let ty_n = self.ws.fy_t[self.grid.yface_idx(p, i, j + 1)];
                        let div_t = ((tx_e - tx_w) + (ty_n - ty_s)) * inv_dxi * self.grid.inv_sqrt_g[idx];
                        let denom = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => self.ps[idx].max(1e3),
                            Baroclinic3DMode::OceanBoussinesq => (self.depth_m[idx] * inv_ref_scale).max(0.05),
                        };
                        self.ws.dth[off + idx] = (-div_t + self.theta[off + idx] * div_m) / denom;
                        if has_sal {
                            let sx_w = self.ws.fx_s[self.grid.xface_idx(p, i, j)];
                            let sx_e = self.ws.fx_s[self.grid.xface_idx(p, i + 1, j)];
                            let sy_s = self.ws.fy_s[self.grid.yface_idx(p, i, j)];
                            let sy_n = self.ws.fy_s[self.grid.yface_idx(p, i, j + 1)];
                            let div_s = ((sx_e - sx_w) + (sy_n - sy_s)) * inv_dxi * self.grid.inv_sqrt_g[idx];
                            self.ws.dsal[off + idx] = (-div_s + self.salinity[off + idx] * div_m) / denom;
                        }
                    }
                }
            }
        }

        // 3. Diagnose vertical interface velocity `w_int` (`sigma_dot` for atm, `w` for ocean)
        for idx in 0..n2 {
            self.ws.w_int[idx] = 0.0;
            self.ws.w_int[nz * n2 + idx] = 0.0;
        }
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    match self.mode {
                        Baroclinic3DMode::AtmosphereSigma => {
                            let inv_ps = 1.0 / self.ps[idx].max(1e3);
                            let mut sum_div = 0.0;
                            for k in 0..(nz - 1) {
                                sum_div += self.d_lev[k] * self.ws.div_mass[k * n2 + idx];
                                // sigma_dot_{k+1/2} = -(sigma_{k+1/2} * dps/dt + sum_{m<=k} dsig_m * div_m) / ps
                                self.ws.w_int[(k + 1) * n2 + idx] =
                                    -(self.lev_int[k + 1] * self.ws.dps[idx] + sum_div) * inv_ps;
                            }
                        }
                        Baroclinic3DMode::OceanBoussinesq => {
                            // Integrate bottom-to-top from w_bed = 0 (`k = nz` down to `1`),
                            // normalized by local depth ratio `H(lon,lat) / H_0`
                            let inv_m = 1.0 / (self.depth_m[idx] * inv_ref_scale).max(0.05);
                            let mut w_up = 0.0;
                            for k in (1..nz).rev() {
                                w_up -= self.d_lev[k] * self.ws.div_mass[k * n2 + idx] * inv_m;
                                self.ws.w_int[k * n2 + idx] = w_up;
                            }
                        }
                    }
                }
            }
        }

        // 4. Horizontal momentum RHS, vertical advection, forcing & hyperdiffusion per layer
        let dx_ref = self.grid.radius * self.grid.dxi;
        let c_diss = if dt_cap > 0.0 {
            c_ext.min(0.35 * dx_ref / dt_cap)
        } else {
            c_ext
        };
        let hd_rate = self.cfg.hyperdiff_coeff.clamp(0.0, 0.25)
            * (c_diss / dx_ref)
            / 16.0;
        let coast_visc = 0.08 * (c_diss / dx_ref);
        let is_exo = self.cfg.preset.eq_ignore_ascii_case("tidally_locked_3d");
        let dty = if self.cfg.delta_temp_y_k > 0.0 {
            self.cfg.delta_temp_y_k
        } else if self.mode == Baroclinic3DMode::OceanBoussinesq {
            28.0
        } else {
            60.0
        };
        let dtz = if self.cfg.delta_theta_z_k > 0.0 {
            self.cfg.delta_theta_z_k
        } else {
            10.0
        };
        let tau_wind_amp = if self.cfg.wind_stress_pa > 0.0 {
            self.cfg.wind_stress_pa
        } else {
            0.12
        };

        for k in 0..nz {
            let off = k * n2;
            let sig_k = self.lev_mid[k];
            let dlev_k = self.d_lev[k];

            // Held-Suarez Rayleigh boundary-layer drag k_v(sigma)
            let kv_atm = if self.mode == Baroclinic3DMode::AtmosphereSigma {
                let sb = 0.7;
                let kf = 1.0 / 86_400.0;
                kf * ((sig_k - sb) / (1.0 - sb)).max(0.0)
            } else {
                0.0
            };

            for p in 0..NUM_PANELS {
                let base = p * ns * ns;
                for j in 0..nc {
                    let jj = j + NG;
                    let row = base + jj * ns;
                    let row_m1 = base + (jj - 1) * ns;
                    let row_m2 = base + (jj - 2) * ns;
                    let row_p1 = base + (jj + 1) * ns;
                    let row_p2 = base + (jj + 2) * ns;
                    for i in 0..nc {
                        let ii = i + NG;
                        let idx = row + ii;
                        if self.mask[idx] == 0 {
                            self.ws.du1[off + idx] = 0.0;
                            self.ws.du2[off + idx] = 0.0;
                            self.ws.vort[off + idx] = 0.0;
                            continue;
                        }

                        let iw1 = idx - 1;
                        let iw2 = idx - 2;
                        let ie1 = idx + 1;
                        let ie2 = idx + 2;
                        let is1 = row_m1 + ii;
                        let is2 = row_m2 + ii;
                        let in1 = row_p1 + ii;
                        let in2 = row_p2 + ii;

                        let mw1 = self.mask[iw1] != 0;
                        let mw2 = self.mask[iw2] != 0;
                        let me1 = self.mask[ie1] != 0;
                        let me2 = self.mask[ie2] != 0;
                        let ms1 = self.mask[is1] != 0;
                        let ms2 = self.mask[is2] != 0;
                        let mn1 = self.mask[in1] != 0;
                        let mn2 = self.mask[in2] != 0;

                        let u1_s = &self.u1[off..off + n2];
                        let u2_s = &self.u2[off..off + n2];
                        let bern_s = &self.ws.bernoulli[off..off + n2];

                        let du2_dxi = mderiv(u2_s, idx, iw2, iw1, ie1, ie2, mw2, mw1, me1, me2, inv_12dxi, inv_2dxi, inv_dxi);
                        let du1_deta = mderiv(u1_s, idx, is2, is1, in1, in2, ms2, ms1, mn1, mn2, inv_12dxi, inv_2dxi, inv_dxi);
                        let zeta = (du2_dxi - du1_deta) * self.grid.inv_sqrt_g[idx];
                        self.ws.vort[off + idx] = zeta;

                        let de_dxi = mderiv(bern_s, idx, iw2, iw1, ie1, ie2, mw2, mw1, me1, me2, inv_12dxi, inv_2dxi, inv_dxi);
                        let de_deta = mderiv(bern_s, idx, is2, is1, in1, in2, ms2, ms1, mn1, mn2, inv_12dxi, inv_2dxi, inv_dxi);

                        // Extra sigma-coordinate pressure gradient term `-R_d T d(ln ps)/dxi` for atmosphere
                        let (pg_ps1, pg_ps2) = if self.mode == Baroclinic3DMode::AtmosphereSigma {
                            let dln_xi = mderiv(&self.ws.ln_ps, idx, iw2, iw1, ie1, ie2, mw2, mw1, me1, me2, inv_12dxi, inv_2dxi, inv_dxi);
                            let dln_eta = mderiv(&self.ws.ln_ps, idx, is2, is1, in1, in2, ms2, ms1, mn1, mn2, inv_12dxi, inv_2dxi, inv_dxi);
                            let rdt = rd * self.ws.temp[off + idx];
                            (-rdt * dln_xi, -rdt * dln_eta)
                        } else {
                            (0.0, 0.0)
                        };

                        // Vertical upwind advection (`-sigma_dot * d/dsigma` for atm, `-w * d/dz` for ocean)
                        let w_top = self.ws.w_int[k * n2 + idx];
                        let w_bot = self.ws.w_int[(k + 1) * n2 + idx];
                        let w_mid = 0.5 * (w_top + w_bot);
                        let (vadv_u1, vadv_u2, vadv_th) = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => {
                                // sigma increases downward (k -> k+1)
                                if w_mid > 0.0 && k > 0 {
                                    let inv_ds = 1.0 / (self.lev_mid[k] - self.lev_mid[k - 1]);
                                    (
                                        -w_mid * (self.u1[off + idx] - self.u1[(k - 1) * n2 + idx]) * inv_ds,
                                        -w_mid * (self.u2[off + idx] - self.u2[(k - 1) * n2 + idx]) * inv_ds,
                                        -w_mid * (self.theta[off + idx] - self.theta[(k - 1) * n2 + idx]) * inv_ds,
                                    )
                                } else if w_mid < 0.0 && k + 1 < nz {
                                    let inv_ds = 1.0 / (self.lev_mid[k + 1] - self.lev_mid[k]);
                                    (
                                        -w_mid * (self.u1[(k + 1) * n2 + idx] - self.u1[off + idx]) * inv_ds,
                                        -w_mid * (self.u2[(k + 1) * n2 + idx] - self.u2[off + idx]) * inv_ds,
                                        -w_mid * (self.theta[(k + 1) * n2 + idx] - self.theta[off + idx]) * inv_ds,
                                    )
                                } else {
                                    (0.0, 0.0, 0.0)
                                }
                            }
                            Baroclinic3DMode::OceanBoussinesq => {
                                // w > 0 is upward (from k+1 toward k)
                                if w_mid > 0.0 && k + 1 < nz {
                                    let inv_dz = 1.0 / (self.lev_mid[k + 1] - self.lev_mid[k]);
                                    (
                                        w_mid * (self.u1[(k + 1) * n2 + idx] - self.u1[off + idx]) * inv_dz,
                                        w_mid * (self.u2[(k + 1) * n2 + idx] - self.u2[off + idx]) * inv_dz,
                                        w_mid * (self.theta[(k + 1) * n2 + idx] - self.theta[off + idx]) * inv_dz,
                                    )
                                } else if w_mid < 0.0 && k > 0 {
                                    let inv_dz = 1.0 / (self.lev_mid[k] - self.lev_mid[k - 1]);
                                    (
                                        w_mid * (self.u1[off + idx] - self.u1[(k - 1) * n2 + idx]) * inv_dz,
                                        w_mid * (self.u2[off + idx] - self.u2[(k - 1) * n2 + idx]) * inv_dz,
                                        w_mid * (self.theta[off + idx] - self.theta[(k - 1) * n2 + idx]) * inv_dz,
                                    )
                                } else {
                                    (0.0, 0.0, 0.0)
                                }
                            }
                        };

                        // 4th-order hyperdiffusion on (u1, u2, theta)
                        let hd_u1 = if hd_rate > 0.0 {
                            -hd_rate * biharm4(u1_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2)
                        } else {
                            0.0
                        };
                        let hd_u2 = if hd_rate > 0.0 {
                            -hd_rate * biharm4(u2_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2)
                        } else {
                            0.0
                        };
                        let th_s = &self.theta[off..off + n2];
                        let hd_th = if hd_rate > 0.0 {
                            -0.5 * hd_rate * biharm4(th_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2)
                        } else {
                            0.0
                        };

                        // Physical forcings: radiative relaxation / wind stress / drag / solar SW / E-P / vertical diffusion
                        let mut drag = kv_atm + self.cfg.rayleigh_drag_s1;
                        let mut f_ext1 = 0.0;
                        let mut f_ext2 = 0.0;
                        let mut q_diab = 0.0;
                        let mut s_diab = 0.0;

                        match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => {
                                let lon = self.grid.lon[idx];
                                let lat = self.grid.lat[idx];
                                let (slat, clat) = lat.sin_cos();
                                let exner = ((sig_k * self.ps[idx]).max(100.0) / p0).powf(kappa);
                                if is_exo {
                                    let t_eq = exoplanet_teq(lon, lat, sig_k, dty, exner);
                                    let tau_rad = if self.cfg.rad_relax_tau_s > 0.0 {
                                        self.cfg.rad_relax_tau_s * (0.4 + 1.6 * sig_k)
                                    } else {
                                        86_400.0 * (0.4 + 1.6 * sig_k)
                                    };
                                    q_diab = -(self.theta[off + idx] - t_eq / exner) / tau_rad;
                                } else if self.enable_sea_ice {
                                    // Budyko-Sellers ice-albedo radiative equilibrium coupled to 3D sigma-GCM
                                    let ka = 1.0 / (25.0 * 86_400.0);
                                    let ks = 1.0 / (2.5 * 86_400.0);
                                    let sb = 0.65;
                                    let kt = ka
                                        + (ks - ka) * ((sig_k - sb) / (1.0 - sb)).max(0.0);
                                    let a_ice = self.ice_frac[idx];
                                    let albedo = 0.28 * (1.0 - a_ice) + 0.64 * a_ice;
                                    let s_in = 341.3
                                        * self.solar_multiplier
                                        * (1.241 - 0.723 * slat * slat);
                                    let q_abs = (1.0 - albedo) * s_in;
                                    let t_surf_eq =
                                        (273.15 + (q_abs - 203.3) / 2.09).clamp(195.0, 330.0);
                                    let t_eq = ((t_surf_eq - dtz * sig_k.ln() * clat * clat) * exner)
                                        .max(190.0);
                                    q_diab = -kt * (self.theta[off + idx] - t_eq / exner);
                                } else {
                                    // Exact Held & Suarez (1994) Eq. (4) thermal relaxation
                                    let ka = 1.0 / (40.0 * 86_400.0);
                                    let ks = 1.0 / (4.0 * 86_400.0);
                                    let sb = 0.7;
                                    let kt = ka
                                        + (ks - ka)
                                            * ((sig_k - sb) / (1.0 - sb)).max(0.0)
                                            * clat.powi(4);
                                    let t_eq = held_suarez_teq(slat, clat, sig_k, dty, dtz, exner);
                                    q_diab = -kt * (self.theta[off + idx] - t_eq / exner);
                                }
                            }
                            Baroclinic3DMode::OceanBoussinesq => {
                                let lat = self.grid.lat[idx];
                                let lon = self.grid.lon[idx];
                                let (slat, clat) = lat.sin_cos();
                                const RHO0_CP: f64 = 1025.0 * 3990.0;
                                // Shortwave solar insolation Q_sw(lat) [W/m²] with Jerlov optical penetration (k=0, 1)
                                let q_sw_tot = 235.0 * self.solar_multiplier * (1.241 - 0.723 * slat * slat);
                                // Surface wind stress + air-sea heat & (E - P) freshwater/salt exchange on top layer k = 0
                                if k == 0 {
                                    let tau_x = global_ocean_wind_stress(lat, tau_wind_amp);
                                    let acc_e = tau_x / (1025.0 * dlev_k);
                                    let (fc1, fc2) = self.grid.geo_to_cov(idx, acc_e, 0.0);
                                    f_ext1 = fc1;
                                    f_ext2 = fc2;

                                    // Air-sea interface heat exchange: 85% solar SW absorption + Haney/COARE LW+SH+LH bulk damping
                                    let q_sw_0 = 0.85 * q_sw_tot / (RHO0_CP * dlev_k);
                                    let t_star = -1.0 + dty * clat * clat;
                                    let q_lw_turb = -(self.theta[off + idx] - t_star) / (15.0 * 86_400.0);
                                    // Subtract climatological mean SW so equilibrium SST stays aligned with t_star while responding to solar_multiplier!
                                    let q_sw_eq = 0.85 * 235.0 * (1.241 - 0.723 * slat * slat) / (RHO0_CP * dlev_k);
                                    q_diab = (q_sw_0 - q_sw_eq) + q_lw_turb;

                                    // Air-sea freshwater exchange: (E - P) virtual salt flux + gentle 45-day SSS restoring
                                    if has_sal {
                                        let ep_m_s = global_ocean_ep_m_s(lat);
                                        let s_clim = global_ocean_surface_salinity_clim(lon, lat);
                                        s_diab = (34.7 * ep_m_s / dlev_k)
                                            - (self.salinity[off + idx] - s_clim) / (45.0 * 86_400.0);
                                    }
                                } else if k == 1 {
                                    // 15% Jerlov Type I penetrating shortwave solar radiation into subsurface layer k = 1
                                    let q_sw_1 = 0.15 * (q_sw_tot - 235.0 * (1.241 - 0.723 * slat * slat)) / (RHO0_CP * dlev_k);
                                    q_diab += q_sw_1;
                                }
                                // Bottom drag on abyssal layer k = nz - 1 (stronger over shallow shelves) + interior Rayleigh friction
                                if k == nz - 1 {
                                    let depth_fac = (self.ref_scale / self.depth_m[idx].max(400.0)).clamp(0.6, 4.0);
                                    drag += depth_fac / (8.0 * 86_400.0);
                                } else {
                                    drag += 1.0 / (40.0 * 86_400.0);
                                }
                                // Vertical mixing & upwind vertical advection of (u, v, theta, salinity)
                                let nu_v = 2.0e-3;
                                let kv_t = 5.0e-4;
                                if k > 0 {
                                    let dz_up = self.lev_mid[k] - self.lev_mid[k - 1];
                                    let fac_u = nu_v / (dlev_k * dz_up);
                                    let fac_t = kv_t / (dlev_k * dz_up);
                                    f_ext1 += fac_u * (self.u1[(k - 1) * n2 + idx] - self.u1[off + idx]);
                                    f_ext2 += fac_u * (self.u2[(k - 1) * n2 + idx] - self.u2[off + idx]);
                                    q_diab += fac_t * (self.theta[(k - 1) * n2 + idx] - self.theta[off + idx]);
                                    if has_sal {
                                        s_diab += fac_t * (self.salinity[(k - 1) * n2 + idx] - self.salinity[off + idx]);
                                    }
                                }
                                if k + 1 < nz {
                                    let dz_dn = self.lev_mid[k + 1] - self.lev_mid[k];
                                    let fac_u = nu_v / (dlev_k * dz_dn);
                                    let fac_t = kv_t / (dlev_k * dz_dn);
                                    f_ext1 += fac_u * (self.u1[(k + 1) * n2 + idx] - self.u1[off + idx]);
                                    f_ext2 += fac_u * (self.u2[(k + 1) * n2 + idx] - self.u2[off + idx]);
                                    q_diab += fac_t * (self.theta[(k + 1) * n2 + idx] - self.theta[off + idx]);
                                    if has_sal {
                                        s_diab += fac_t * (self.salinity[(k + 1) * n2 + idx] - self.salinity[off + idx]);
                                    }
                                }
                                if has_sal {
                                    // Vertical upwind advection of salinity (-w * dS/dz) + 4th-order hyperdiffusion
                                    let vadv_s = if w_mid > 0.0 && k + 1 < nz {
                                        w_mid * (self.salinity[(k + 1) * n2 + idx] - self.salinity[off + idx])
                                            / (self.lev_mid[k + 1] - self.lev_mid[k])
                                    } else if w_mid < 0.0 && k > 0 {
                                        w_mid * (self.salinity[off + idx] - self.salinity[(k - 1) * n2 + idx])
                                            / (self.lev_mid[k] - self.lev_mid[k - 1])
                                    } else {
                                        0.0
                                    };
                                    let sal_s = &self.salinity[off..off + n2];
                                    let hd_s = if hd_rate > 0.0 {
                                        -0.5 * hd_rate * biharm4(sal_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2)
                                    } else {
                                        0.0
                                    };
                                    s_diab += vadv_s + hd_s;
                                }
                            }
                        }

                        let coastal_damp = if !(mw1 && me1 && ms1 && mn1) {
                            coast_visc
                        } else {
                            0.0
                        };

                        let abs_vort = if include_coriolis {
                            self.grid.coriolis[idx] + zeta
                        } else {
                            zeta
                        };
                        let sg = self.grid.sqrt_g[idx];
                        self.ws.du1[off + idx] = -de_dxi
                            + pg_ps1
                            + sg * self.ws.u_con2[off + idx] * abs_vort
                            + vadv_u1
                            - (drag + coastal_damp) * self.u1[off + idx]
                            + f_ext1
                            + hd_u1;
                        self.ws.du2[off + idx] = -de_deta
                            + pg_ps2
                            - sg * self.ws.u_con1[off + idx] * abs_vort
                            + vadv_u2
                            - (drag + coastal_damp) * self.u2[off + idx]
                            + f_ext2
                            + hd_u2;
                        self.ws.dth[off + idx] += vadv_th + q_diab + hd_th;
                        if has_sal {
                            self.ws.dsal[off + idx] += s_diab;
                        }
                    }
                }
            }
        }
    }

    /// Conservative convective adjustment:
    /// - `AtmosphereSigma`: eliminates superadiabatic inversions (`theta[k] < theta[k+1]`).
    /// - `OceanBoussinesq`: eliminates potential-density inversions (`sigma_theta[k] > sigma_theta[k+1]`
    ///   from UNESCO-1983 EOS), conservatively mixing BOTH potential temperature `theta` and `salinity`!
    fn apply_convective_adjustment(&mut self) {
        let nc = self.grid.nc;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let has_sal = self.mode == Baroclinic3DMode::OceanBoussinesq && !self.salinity.is_empty();
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    for _pass in 0..2 {
                        for k in 0..(nz - 1) {
                            let o_top = k * n2 + idx;
                            let o_bot = (k + 1) * n2 + idx;
                            let th_top = self.theta[o_top];
                            let th_bot = self.theta[o_bot];
                            let unstable = if has_sal {
                                let r_top = eos_density_anomaly_kg_m3(th_top, self.salinity[o_top], 1025.0, "unesco_1983");
                                let r_bot = eos_density_anomaly_kg_m3(th_bot, self.salinity[o_bot], 1025.0, "unesco_1983");
                                r_top > r_bot
                            } else {
                                th_top < th_bot
                            };
                            if unstable {
                                let w_top = self.d_lev[k];
                                let w_bot = self.d_lev[k + 1];
                                let inv_w = 1.0 / (w_top + w_bot);
                                let th_mix = (w_top * th_top + w_bot * th_bot) * inv_w;
                                self.theta[o_top] = th_mix;
                                self.theta[o_bot] = th_mix;
                                if has_sal {
                                    let s_mix = (w_top * self.salinity[o_top] + w_bot * self.salinity[o_bot]) * inv_w;
                                    self.salinity[o_top] = s_mix;
                                    self.salinity[o_bot] = s_mix;
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    /// Compute exact finite-volume depth-integrated transport divergence `div(U)` on the cubed-sphere
    /// with 12-edge pairwise flux matching and optional Rhie-Chow 4th-order free-surface stabilization
    /// to eliminate collocated A-grid 2*dx checkerboard modes over steep ETOPO1 bathymetry.
    fn compute_barotropic_div(&mut self, rhie_chow_c: f64, out_div: &mut [f64]) {
        let nc = self.grid.nc;
        let ns = self.grid.ns;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let inv_dxi = 1.0 / self.grid.dxi;
        let inv_ref = 1.0 / self.ref_scale.max(1.0);

        out_div.fill(0.0);
        for k in 0..nz {
            let off = k * n2;
            let weight_k = self.d_lev[k];
            for idx in 0..n2 {
                if self.mask[idx] == 0 {
                    self.ws.u_con1[off + idx] = 0.0;
                    self.ws.u_con2[off + idx] = 0.0;
                    continue;
                }
                let (uc1, uc2) = self.grid.cov_to_con(idx, self.u1[off + idx], self.u2[off + idx]);
                self.ws.u_con1[off + idx] = uc1;
                self.ws.u_con2[off + idx] = uc2;
            }
            for p in 0..NUM_PANELS {
                let base = p * ns * ns;
                for j in 0..nc {
                    let row = base + (j + NG) * ns;
                    for i_face in 0..=nc {
                        let ii = i_face + NG;
                        let idx_r = row + ii;
                        let idx_l = idx_r - 1;
                        let fidx = self.grid.xface_idx(p, i_face, j);
                        if self.mask[idx_l] == 0 || self.mask[idx_r] == 0 {
                            self.ws.fx_m[fidx] = 0.0;
                            continue;
                        }
                        let fl = self.grid.sqrt_g[idx_l] * (self.depth_m[idx_l] * inv_ref) * self.ws.u_con1[off + idx_l];
                        let fr = self.grid.sqrt_g[idx_r] * (self.depth_m[idx_r] * inv_ref) * self.ws.u_con1[off + idx_r];
                        let mut f_mass = 0.5 * (fl + fr);
                        if rhie_chow_c > 0.0 {
                            let sg_f = self.grid.sqrt_g_xface[fidx];
                            let lam = rhie_chow_c * self.grid.g_inv11_xface[fidx].sqrt();
                            let idx_ll = idx_l - 1;
                            let idx_rr = idx_r + 1;
                            if self.mask[idx_ll] != 0 && self.mask[idx_rr] != 0 {
                                let d3 = self.ps[idx_rr] - 3.0 * self.ps[idx_r] + 3.0 * self.ps[idx_l] - self.ps[idx_ll];
                                f_mass += (0.12 / 12.0) * lam * sg_f * inv_ref * d3;
                            } else {
                                let d1 = self.ps[idx_r] - self.ps[idx_l];
                                f_mass -= 0.15 * lam * sg_f * inv_ref * d1;
                            }
                        }
                        self.ws.fx_m[fidx] = f_mass;
                    }
                }
                for j_face in 0..=nc {
                    let jj = j_face + NG;
                    let row_n = base + jj * ns;
                    let row_s = base + (jj - 1) * ns;
                    let row_ss = base + (jj - 2) * ns;
                    let row_nn = base + (jj + 1) * ns;
                    for i in 0..nc {
                        let ii = i + NG;
                        let idx_s = row_s + ii;
                        let idx_n = row_n + ii;
                        let fidx = self.grid.yface_idx(p, i, j_face);
                        if self.mask[idx_s] == 0 || self.mask[idx_n] == 0 {
                            self.ws.fy_m[fidx] = 0.0;
                            continue;
                        }
                        let fs = self.grid.sqrt_g[idx_s] * (self.depth_m[idx_s] * inv_ref) * self.ws.u_con2[off + idx_s];
                        let fn_ = self.grid.sqrt_g[idx_n] * (self.depth_m[idx_n] * inv_ref) * self.ws.u_con2[off + idx_n];
                        let mut f_mass = 0.5 * (fs + fn_);
                        if rhie_chow_c > 0.0 {
                            let sg_f = self.grid.sqrt_g_yface[fidx];
                            let lam = rhie_chow_c * self.grid.g_inv22_yface[fidx].sqrt();
                            let idx_ss = row_ss + ii;
                            let idx_nn = row_nn + ii;
                            if self.mask[idx_ss] != 0 && self.mask[idx_nn] != 0 {
                                let d3 = self.ps[idx_nn] - 3.0 * self.ps[idx_n] + 3.0 * self.ps[idx_s] - self.ps[idx_ss];
                                f_mass += (0.12 / 12.0) * lam * sg_f * inv_ref * d3;
                            } else {
                                let d1 = self.ps[idx_n] - self.ps[idx_s];
                                f_mass -= 0.15 * lam * sg_f * inv_ref * d1;
                            }
                        }
                        self.ws.fy_m[fidx] = f_mass;
                    }
                }
            }
            for pair in &self.grid.edge_pairs {
                let fa = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a);
                let fb = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b);
                let avg_a = 0.5 * (fa + pair.sign_b_to_a * fb);
                set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a, avg_a);
                set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b, pair.sign_b_to_a * avg_a);
            }
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            continue;
                        }
                        let fx_w = self.ws.fx_m[self.grid.xface_idx(p, i, j)];
                        let fx_e = self.ws.fx_m[self.grid.xface_idx(p, i + 1, j)];
                        let fy_s = self.ws.fy_m[self.grid.yface_idx(p, i, j)];
                        let fy_n = self.ws.fy_m[self.grid.yface_idx(p, i, j + 1)];
                        let div_k = ((fx_e - fx_w) + (fy_n - fy_s)) * inv_dxi * self.grid.inv_sqrt_g[idx];
                        out_div[idx] += weight_k * div_k;
                    }
                }
            }
        }
    }

    /// Apply the SPD finite-volume cubed-sphere Helmholtz operator:
    /// `out = x - alpha * div(H * grad(x))` with exact 12-edge pairwise flux matching.
    fn apply_barotropic_helmholtz(&mut self, x: &mut [f64], alpha: f64, out: &mut [f64]) {
        self.grid.exchange_scalar_halo(x);
        let nc = self.grid.nc;
        let ns = self.grid.ns;
        let inv_dxi = 1.0 / self.grid.dxi;

        for p in 0..NUM_PANELS {
            let base = p * ns * ns;
            for j in 0..nc {
                let row = base + (j + NG) * ns;
                for i_face in 0..=nc {
                    let ii = i_face + NG;
                    let idx_r = row + ii;
                    let idx_l = idx_r - 1;
                    let fidx = self.grid.xface_idx(p, i_face, j);
                    if self.mask[idx_l] == 0 || self.mask[idx_r] == 0 {
                        self.ws.fx_m[fidx] = 0.0;
                        continue;
                    }
                    let h_f = 0.5 * (self.depth_m[idx_l] + self.depth_m[idx_r]);
                    let sg_f = self.grid.sqrt_g_xface[fidx];
                    let g11_f = self.grid.g_inv11_xface[fidx];
                    self.ws.fx_m[fidx] = h_f * sg_f * g11_f * (x[idx_r] - x[idx_l]) * inv_dxi;
                }
            }
            for j_face in 0..=nc {
                let jj = j_face + NG;
                let row_n = base + jj * ns;
                let row_s = base + (jj - 1) * ns;
                for i in 0..nc {
                    let ii = i + NG;
                    let idx_s = row_s + ii;
                    let idx_n = row_n + ii;
                    let fidx = self.grid.yface_idx(p, i, j_face);
                    if self.mask[idx_s] == 0 || self.mask[idx_n] == 0 {
                        self.ws.fy_m[fidx] = 0.0;
                        continue;
                    }
                    let h_f = 0.5 * (self.depth_m[idx_s] + self.depth_m[idx_n]);
                    let sg_f = self.grid.sqrt_g_yface[fidx];
                    let g22_f = self.grid.g_inv22_yface[fidx];
                    self.ws.fy_m[fidx] = h_f * sg_f * g22_f * (x[idx_n] - x[idx_s]) * inv_dxi;
                }
            }
        }
        for pair in &self.grid.edge_pairs {
            let fa = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a);
            let fb = get_ef(&self.grid, &self.ws.fx_m, &self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b);
            let avg_a = 0.5 * (fa + pair.sign_b_to_a * fb);
            set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_a, pair.edge_a, pair.idx_a, avg_a);
            set_ef(&self.grid, &mut self.ws.fx_m, &mut self.ws.fy_m, pair.panel_b, pair.edge_b, pair.idx_b, pair.sign_b_to_a * avg_a);
        }

        out.fill(0.0);
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let fx_w = self.ws.fx_m[self.grid.xface_idx(p, i, j)];
                    let fx_e = self.ws.fx_m[self.grid.xface_idx(p, i + 1, j)];
                    let fy_s = self.ws.fy_m[self.grid.yface_idx(p, i, j)];
                    let fy_n = self.ws.fy_m[self.grid.yface_idx(p, i, j + 1)];
                    let lap = ((fx_e - fx_w) + (fy_n - fy_s)) * inv_dxi * self.grid.inv_sqrt_g[idx];
                    out[idx] = x[idx] - alpha * lap;
                }
            }
        }
    }

    /// Semi-Implicit Free-Surface Helmholtz Step for 3D Ocean Boussinesq OGCM
    /// (MITgcm / Marshall et al. 1997 off-centered Crank-Nicolson `theta = 0.6`).
    ///
    /// Unconditionally stable for external barotropic gravity waves (`c_ext = sqrt(g H_max)`),
    /// enabling 4x-8x larger timesteps while conserving global ocean volume to machine precision.
    fn step_ocean_semi_implicit(&mut self, dt: f64) {
        const THETA: f64 = 0.60;
        let nc = self.grid.nc;
        let ns = self.grid.ns;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let g = self.cfg.gravity_ms2.max(0.1);
        let alpha = THETA * THETA * dt * dt * g;
        let inv_dxi = 1.0 / self.grid.dxi;
        let inv_2dxi = 0.5 / self.grid.dxi;
        let inv_12dxi = 1.0 / (12.0 * self.grid.dxi);

        // 1. Evaluate explicit slow + (1 - theta) barotropic PG tendencies at t^n
        //    (Coriolis is applied via exact analytical 2x2 rotation below so |G| == 1 for any f*dt!)
        self.evaluate_rhs_opts(1.0 - THETA, false, dt);

        // Save eta^n and compute div(U^n) with Rhie-Chow checkerboard stabilization
        let dx_ref = self.grid.radius * self.grid.dxi;
        let rc_c = (g * self.max_depth_m).sqrt().min(0.4 * dx_ref / dt);
        let eta_n = self.ps.clone();
        let mut div_n = vec![0.0; n2];
        self.compute_barotropic_div(rc_c, &mut div_n);

        // 2. Provisional velocity u* with exact energy-conserving rotational Coriolis + explicit slow RHS
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let f_dt = self.grid.coriolis[idx] * dt;
                    let (sin_f, cos_f) = f_dt.sin_cos();
                    for k in 0..nz {
                        let o = k * n2 + idx;
                        let u1_pre = self.u1[o] + dt * self.ws.du1[o];
                        let u2_pre = self.u2[o] + dt * self.ws.du2[o];
                        let (ue, vn) = self.grid.cov_to_geo(idx, u1_pre, u2_pre);
                        let ue_rot = cos_f * ue + sin_f * vn;
                        let vn_rot = -sin_f * ue + cos_f * vn;
                        let (c1, c2) = self.grid.geo_to_cov(idx, ue_rot, vn_rot);
                        self.u1[o] = c1;
                        self.u2[o] = c2;
                        self.theta[o] += dt * self.ws.dth[o];
                        if !self.salinity.is_empty() {
                            self.salinity[o] = (self.salinity[o] + dt * self.ws.dsal[o]).clamp(28.0, 42.0);
                        }
                    }
                }
            }
        }
        self.exchange_all_halos();

        // Compute div(U*) with Rhie-Chow stabilization
        let mut div_star = vec![0.0; n2];
        self.compute_barotropic_div(rc_c, &mut div_star);

        // Build Helmholtz RHS: rhs = eta^n - dt * ((1 - theta)*div(U^n) + theta*div(U*))
        let mut rhs = vec![0.0; n2];
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    rhs[idx] = eta_n[idx] - dt * ((1.0 - THETA) * div_n[idx] + THETA * div_star[idx]);
                }
            }
        }

        // 3. Solve [I - alpha * div(H grad)] eta^{n+1} = rhs via area-weighted Jacobi-PCG
        let mut diag_inv = vec![1.0; n2];
        let inv_dxi2 = inv_dxi * inv_dxi;
        for p in 0..NUM_PANELS {
            let base = p * ns * ns;
            for j in 0..nc {
                let row = base + (j + NG) * ns;
                for i in 0..nc {
                    let ii = i + NG;
                    let idx = row + ii;
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let mut sum_c = 0.0;
                    if self.mask[idx - 1] != 0 {
                        let f = self.grid.xface_idx(p, i, j);
                        sum_c += 0.5 * (self.depth_m[idx] + self.depth_m[idx - 1])
                            * self.grid.sqrt_g_xface[f]
                            * self.grid.g_inv11_xface[f];
                    }
                    if self.mask[idx + 1] != 0 {
                        let f = self.grid.xface_idx(p, i + 1, j);
                        sum_c += 0.5 * (self.depth_m[idx] + self.depth_m[idx + 1])
                            * self.grid.sqrt_g_xface[f]
                            * self.grid.g_inv11_xface[f];
                    }
                    if self.mask[idx - ns] != 0 {
                        let f = self.grid.yface_idx(p, i, j);
                        sum_c += 0.5 * (self.depth_m[idx] + self.depth_m[idx - ns])
                            * self.grid.sqrt_g_yface[f]
                            * self.grid.g_inv22_yface[f];
                    }
                    if self.mask[idx + ns] != 0 {
                        let f = self.grid.yface_idx(p, i, j + 1);
                        sum_c += 0.5 * (self.depth_m[idx] + self.depth_m[idx + ns])
                            * self.grid.sqrt_g_yface[f]
                            * self.grid.g_inv22_yface[f];
                    }
                    let d_ii = 1.0 + alpha * sum_c * inv_dxi2 * self.grid.inv_sqrt_g[idx];
                    diag_inv[idx] = 1.0 / d_ii.max(1.0);
                }
            }
        }

        let mut x = eta_n;
        let mut ax = vec![0.0; n2];
        self.apply_barotropic_helmholtz(&mut x, alpha, &mut ax);

        let mut r = vec![0.0; n2];
        let mut z = vec![0.0; n2];
        let mut p_dir = vec![0.0; n2];
        let mut ap = vec![0.0; n2];

        let mut rz = 0.0;
        let mut b_norm2 = 0.0;
        let mut r_norm2 = 0.0;
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let w = self.grid.cell_area[idx];
                    let ri = rhs[idx] - ax[idx];
                    r[idx] = ri;
                    z[idx] = diag_inv[idx] * ri;
                    p_dir[idx] = z[idx];
                    rz += w * ri * z[idx];
                    r_norm2 += w * ri * ri;
                    b_norm2 += w * rhs[idx] * rhs[idx];
                }
            }
        }

        let tol2 = (1e-10_f64).powi(2) * b_norm2.max(1e-24);
        if r_norm2 > tol2 {
            for _iter in 0..80 {
                self.apply_barotropic_helmholtz(&mut p_dir, alpha, &mut ap);
                let mut pap = 0.0;
                for p in 0..NUM_PANELS {
                    for j in 0..nc {
                        for i in 0..nc {
                            let idx = self.grid.idx(p, i, j);
                            if self.mask[idx] == 0 {
                                continue;
                            }
                            pap += self.grid.cell_area[idx] * p_dir[idx] * ap[idx];
                        }
                    }
                }
                if pap <= 1e-30 {
                    break;
                }
                let step_a = rz / pap;
                let mut rz_new = 0.0;
                r_norm2 = 0.0;
                for p in 0..NUM_PANELS {
                    for j in 0..nc {
                        for i in 0..nc {
                            let idx = self.grid.idx(p, i, j);
                            if self.mask[idx] == 0 {
                                continue;
                            }
                            x[idx] += step_a * p_dir[idx];
                            let ri = r[idx] - step_a * ap[idx];
                            r[idx] = ri;
                            let zi = diag_inv[idx] * ri;
                            z[idx] = zi;
                            let w = self.grid.cell_area[idx];
                            rz_new += w * ri * zi;
                            r_norm2 += w * ri * ri;
                        }
                    }
                }
                if r_norm2 <= tol2 {
                    break;
                }
                let beta = rz_new / rz.max(1e-30);
                for p in 0..NUM_PANELS {
                    for j in 0..nc {
                        for i in 0..nc {
                            let idx = self.grid.idx(p, i, j);
                            if self.mask[idx] == 0 {
                                continue;
                            }
                            p_dir[idx] = z[idx] + beta * p_dir[idx];
                        }
                    }
                }
                rz = rz_new;
            }
        }

        // 4. Commit eta^{n+1} and apply implicit barotropic pressure-gradient correction to every layer
        self.ps.copy_from_slice(&x);
        self.grid.exchange_scalar_halo(&mut self.ps);
        let coeff = THETA * dt * g;
        for p in 0..NUM_PANELS {
            let base = p * ns * ns;
            for j in 0..nc {
                let jj = j + NG;
                let row = base + jj * ns;
                let row_m1 = base + (jj - 1) * ns;
                let row_m2 = base + (jj - 2) * ns;
                let row_p1 = base + (jj + 1) * ns;
                let row_p2 = base + (jj + 2) * ns;
                for i in 0..nc {
                    let ii = i + NG;
                    let idx = row + ii;
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let iw1 = idx - 1;
                    let iw2 = idx - 2;
                    let ie1 = idx + 1;
                    let ie2 = idx + 2;
                    let is1 = row_m1 + ii;
                    let is2 = row_m2 + ii;
                    let in1 = row_p1 + ii;
                    let in2 = row_p2 + ii;
                    let mw1 = self.mask[iw1] != 0;
                    let mw2 = self.mask[iw2] != 0;
                    let me1 = self.mask[ie1] != 0;
                    let me2 = self.mask[ie2] != 0;
                    let ms1 = self.mask[is1] != 0;
                    let ms2 = self.mask[is2] != 0;
                    let mn1 = self.mask[in1] != 0;
                    let mn2 = self.mask[in2] != 0;

                    let deta_dxi = mderiv(&self.ps, idx, iw2, iw1, ie1, ie2, mw2, mw1, me1, me2, inv_12dxi, inv_2dxi, inv_dxi);
                    let deta_deta = mderiv(&self.ps, idx, is2, is1, in1, in2, ms2, ms1, mn1, mn2, inv_12dxi, inv_2dxi, inv_dxi);
                    for k in 0..nz {
                        let o = k * n2 + idx;
                        self.u1[o] -= coeff * deta_dxi;
                        self.u2[o] -= coeff * deta_deta;
                    }
                }
            }
        }

        // 5. Mild post-projection 4th-order Shapiro/biharmonic filter on (u1, u2) to suppress
        //    any collocated 2*dx checkerboard mode excited by steep ETOPO1 slopes over long runs.
        self.exchange_all_halos();
        let filt = 0.025;
        let u1_tmp = self.u1.clone();
        let u2_tmp = self.u2.clone();
        for k in 0..nz {
            let off = k * n2;
            let u1_s = &u1_tmp[off..off + n2];
            let u2_s = &u2_tmp[off..off + n2];
            for p in 0..NUM_PANELS {
                let base = p * ns * ns;
                for j in 0..nc {
                    let jj = j + NG;
                    let row = base + jj * ns;
                    let row_m1 = base + (jj - 1) * ns;
                    let row_m2 = base + (jj - 2) * ns;
                    let row_p1 = base + (jj + 1) * ns;
                    let row_p2 = base + (jj + 2) * ns;
                    for i in 0..nc {
                        let ii = i + NG;
                        let idx = row + ii;
                        if self.mask[idx] == 0 {
                            continue;
                        }
                        let iw1 = idx - 1;
                        let iw2 = idx - 2;
                        let ie1 = idx + 1;
                        let ie2 = idx + 2;
                        let is1 = row_m1 + ii;
                        let is2 = row_m2 + ii;
                        let in1 = row_p1 + ii;
                        let in2 = row_p2 + ii;
                        let mw1 = self.mask[iw1] != 0;
                        let mw2 = self.mask[iw2] != 0;
                        let me1 = self.mask[ie1] != 0;
                        let me2 = self.mask[ie2] != 0;
                        let ms1 = self.mask[is1] != 0;
                        let ms2 = self.mask[is2] != 0;
                        let mn1 = self.mask[in1] != 0;
                        let mn2 = self.mask[in2] != 0;
                        let b1 = biharm4(u1_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2);
                        let b2 = biharm4(u2_s, idx, iw2, iw1, ie1, ie2, is2, is1, in1, in2, mw2, mw1, me1, me2, ms2, ms1, mn1, mn2);
                        self.u1[off + idx] = u1_s[idx] - (filt / 16.0) * b1;
                        self.u2[off + idx] = u2_s[idx] - (filt / 16.0) * b2;
                    }
                }
            }
        }
    }

    /// Advance 3D baroclinic GCM by `n_steps` of size `dt` [s] using 3-stage SSP-RK3
    /// (or Semi-Implicit Free-Surface Helmholtz for `OceanBoussinesq` when `semi_implicit_barotropic` is enabled).
    pub fn step_n(&mut self, n_steps: usize, dt: f64) {
        let nc = self.grid.nc;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let use_si_bt =
            self.mode == Baroclinic3DMode::OceanBoussinesq && self.cfg.semi_implicit_barotropic;

        for _ in 0..n_steps {
            if use_si_bt {
                self.step_ocean_semi_implicit(dt);
                self.apply_convective_adjustment();
                self.step_moisture_and_sea_ice(dt);
                self.step_count += 1;
                self.sim_time = (self.step_count as f64) * dt;
                continue;
            }
            self.ws.ps0.copy_from_slice(&self.ps);
            self.ws.u1_0.copy_from_slice(&self.u1);
            self.ws.u2_0.copy_from_slice(&self.u2);
            self.ws.th0.copy_from_slice(&self.theta);
            let step_sal =
                self.mode == Baroclinic3DMode::OceanBoussinesq && !self.salinity.is_empty();
            if step_sal {
                self.ws.sal0.copy_from_slice(&self.salinity);
            }

            // Stage 1
            self.evaluate_rhs();
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            continue;
                        }
                        self.ps[idx] = self.ws.ps0[idx] + dt * self.ws.dps[idx];
                        if self.mode == Baroclinic3DMode::AtmosphereSigma {
                            self.ps[idx] = self.ps[idx].max(2.0e4);
                        }
                        for k in 0..nz {
                            let o = k * n2 + idx;
                            self.u1[o] = self.ws.u1_0[o] + dt * self.ws.du1[o];
                            self.u2[o] = self.ws.u2_0[o] + dt * self.ws.du2[o];
                            self.theta[o] = self.ws.th0[o] + dt * self.ws.dth[o];
                            if step_sal {
                                self.salinity[o] =
                                    (self.ws.sal0[o] + dt * self.ws.dsal[o]).clamp(28.0, 42.0);
                            }
                        }
                    }
                }
            }

            // Stage 2
            self.evaluate_rhs();
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            continue;
                        }
                        self.ps[idx] = 0.75 * self.ws.ps0[idx] + 0.25 * (self.ps[idx] + dt * self.ws.dps[idx]);
                        if self.mode == Baroclinic3DMode::AtmosphereSigma {
                            self.ps[idx] = self.ps[idx].max(2.0e4);
                        }
                        for k in 0..nz {
                            let o = k * n2 + idx;
                            self.u1[o] = 0.75 * self.ws.u1_0[o] + 0.25 * (self.u1[o] + dt * self.ws.du1[o]);
                            self.u2[o] = 0.75 * self.ws.u2_0[o] + 0.25 * (self.u2[o] + dt * self.ws.du2[o]);
                            self.theta[o] = 0.75 * self.ws.th0[o] + 0.25 * (self.theta[o] + dt * self.ws.dth[o]);
                            if step_sal {
                                self.salinity[o] = (0.75 * self.ws.sal0[o]
                                    + 0.25 * (self.salinity[o] + dt * self.ws.dsal[o]))
                                    .clamp(28.0, 42.0);
                            }
                        }
                    }
                }
            }

            // Stage 3
            self.evaluate_rhs();
            let c0 = 1.0 / 3.0;
            let c1 = 2.0 / 3.0;
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            continue;
                        }
                        self.ps[idx] = c0 * self.ws.ps0[idx] + c1 * (self.ps[idx] + dt * self.ws.dps[idx]);
                        if self.mode == Baroclinic3DMode::AtmosphereSigma {
                            self.ps[idx] = self.ps[idx].max(2.0e4);
                        }
                        for k in 0..nz {
                            let o = k * n2 + idx;
                            self.u1[o] = c0 * self.ws.u1_0[o] + c1 * (self.u1[o] + dt * self.ws.du1[o]);
                            self.u2[o] = c0 * self.ws.u2_0[o] + c1 * (self.u2[o] + dt * self.ws.du2[o]);
                            self.theta[o] = c0 * self.ws.th0[o] + c1 * (self.theta[o] + dt * self.ws.dth[o]);
                            if step_sal {
                                self.salinity[o] = (c0 * self.ws.sal0[o]
                                    + c1 * (self.salinity[o] + dt * self.ws.dsal[o]))
                                    .clamp(28.0, 42.0);
                            }
                        }
                    }
                }
            }

            self.apply_convective_adjustment();
            self.step_moisture_and_sea_ice(dt);
            self.step_count += 1;
            self.sim_time = (self.step_count as f64) * dt;
        }

        // Refresh halos & diagnostic vorticity/temperature
        self.evaluate_rhs();
        self.recompute_telemetry(dt);
    }

    /// Update live solar constant multiplier `S / S_earth` (for interactive Snowball Earth hysteresis).
    pub fn set_solar_multiplier(&mut self, s: f64) {
        self.solar_multiplier = s.clamp(0.5, 1.6);
        self.telemetry.solar_multiplier = self.solar_multiplier;
    }

    /// Phase 3 (v5.2): Advance 3D specific humidity (Clausius-Clapeyron condensation + latent heating +
    /// surface evaporation) and dynamic-thermodynamic sea ice (`ice_thick`, `ice_frac`).
    fn step_moisture_and_sea_ice(&mut self, dt: f64) {
        if !self.enable_moisture && !self.enable_sea_ice {
            return;
        }
        let nc = self.grid.nc;
        let ns = self.grid.ns;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let g = self.cfg.gravity_ms2.max(0.1);
        let rd = if self.cfg.gas_constant_rd > 0.0 {
            self.cfg.gas_constant_rd
        } else {
            287.05
        };
        let cp = if self.cfg.specific_heat_cp > 0.0 {
            self.cfg.specific_heat_cp
        } else {
            1004.5
        };
        let kappa = rd / cp;
        let p0 = self.ref_scale;

        if self.enable_moisture {
            const LV: f64 = 2.5e6; // Latent heat of vaporization [J/kg]
            const RV: f64 = 461.5; // Water vapor gas constant [J/(kg·K)]
            let inv_dxi = 1.0 / self.grid.dxi;

            // Exchange humidity halos per layer and advect horizontally + vertically (upwind)
            for k in 0..nz {
                let off = k * n2;
                self.grid
                    .exchange_scalar_halo(&mut self.q_hum[off..off + n2]);
            }
            for k in 0..nz {
                let off = k * n2;
                for p in 0..NUM_PANELS {
                    let base = p * ns * ns;
                    for j in 0..nc {
                        let jj = j + NG;
                        let row = base + jj * ns;
                        let row_m1 = base + (jj - 1) * ns;
                        let row_p1 = base + (jj + 1) * ns;
                        for i in 0..nc {
                            let ii = i + NG;
                            let idx = row + ii;
                            if self.mask[idx] == 0 {
                                continue;
                            }
                            let uc1 = self.ws.u_con1[off + idx];
                            let uc2 = self.ws.u_con2[off + idx];
                            let q_c = self.q_hum[off + idx];
                            let dq_dx = if uc1 >= 0.0 {
                                (q_c - self.q_hum[off + idx - 1]) * inv_dxi
                            } else {
                                (self.q_hum[off + idx + 1] - q_c) * inv_dxi
                            };
                            let dq_dy = if uc2 >= 0.0 {
                                (q_c - self.q_hum[off + row_m1 + ii]) * inv_dxi
                            } else {
                                (self.q_hum[off + row_p1 + ii] - q_c) * inv_dxi
                            };
                            let w_mid =
                                0.5 * (self.ws.w_int[k * n2 + idx] + self.ws.w_int[(k + 1) * n2 + idx]);
                            let vadv_q = if w_mid > 0.0 && k > 0 {
                                -w_mid * (q_c - self.q_hum[(k - 1) * n2 + idx])
                                    / (self.lev_mid[k] - self.lev_mid[k - 1])
                            } else if w_mid < 0.0 && k + 1 < nz {
                                -w_mid * (self.q_hum[(k + 1) * n2 + idx] - q_c)
                                    / (self.lev_mid[k + 1] - self.lev_mid[k])
                            } else {
                                0.0
                            };
                            self.ws.dth[off + idx] = (-uc1 * dq_dx - uc2 * dq_dy + vadv_q) * dt;
                        }
                    }
                }
            }
            for k in 0..nz {
                let off = k * n2;
                for p in 0..NUM_PANELS {
                    for j in 0..nc {
                        for i in 0..nc {
                            let idx = self.grid.idx(p, i, j);
                            if self.mask[idx] != 0 {
                                self.q_hum[off + idx] =
                                    (self.q_hum[off + idx] + self.ws.dth[off + idx]).clamp(0.0, 0.06);
                            }
                        }
                    }
                }
            }

            // Surface evaporation on bottom layer (k = nz - 1) + column Clausius-Clapeyron condensation
            let k_bot = nz - 1;
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        if self.mask[idx] == 0 {
                            self.precip_mm_day[idx] = 0.0;
                            continue;
                        }
                        let ps_i = self.ps[idx].max(2.0e4);
                        // Bulk aerodynamic evaporation into lowest layer (damped over sea ice)
                        let o_bot = k_bot * n2 + idx;
                        let exner_b = ((self.lev_mid[k_bot] * ps_i) / p0).powf(kappa);
                        let t_bot = self.theta[o_bot] * exner_b;
                        let qs_surf = saturation_specific_humidity(t_bot + 2.0, ps_i);
                        let (ue, vn) = self.grid.cov_to_geo(idx, self.u1[o_bot], self.u2[o_bot]);
                        let spd = (ue * ue + vn * vn).sqrt();
                        let ice_damp = if self.enable_sea_ice {
                            1.0 - 0.85 * self.ice_frac[idx]
                        } else {
                            1.0
                        };
                        let evap_rate = 1.6e-6 * (spd + 4.0) * ice_damp; // [1/s] bulk exchange
                        let dq_evap = (qs_surf - self.q_hum[o_bot]).max(0.0)
                            * (1.0 - (-evap_rate * dt).exp());
                        self.q_hum[o_bot] = (self.q_hum[o_bot] + dq_evap).min(0.05);

                        // Column condensation & latent heating
                        let mut precip_kg_m2 = 0.0;
                        for k in 0..nz {
                            let o = k * n2 + idx;
                            let p_k = self.lev_mid[k] * ps_i;
                            let exner = (p_k / p0).powf(kappa);
                            let t_k = self.theta[o] * exner;
                            let qs = saturation_specific_humidity(t_k, p_k);
                            if self.q_hum[o] > qs {
                                let denom = 1.0 + (LV * LV * qs) / (cp * RV * t_k * t_k);
                                let dq_cond = (self.q_hum[o] - qs) / denom;
                                self.q_hum[o] -= dq_cond;
                                // Latent heat release warms potential temperature (capped for stability)
                                let dtheta_lh = ((LV / (cp * exner)) * dq_cond).min(8.0);
                                self.theta[o] += dtheta_lh;
                                precip_kg_m2 += dq_cond * (ps_i / g) * self.d_lev[k];
                            }
                        }
                        // Convert kg/m^2 per dt -> mm/day (1 kg/m^2 == 1 mm liquid water)
                        let p_inst = precip_kg_m2 * (86_400.0 / dt.max(1.0));
                        // Smooth exponentially over ~6 h for crisp visual ITCZ & storm bands
                        let alpha_p = (dt / 21_600.0).clamp(0.01, 1.0);
                        self.precip_mm_day[idx] =
                            (1.0 - alpha_p) * self.precip_mm_day[idx] + alpha_p * p_inst;
                    }
                }
            }
        }

        if self.enable_sea_ice {
            const T_FREEZE: f64 = 271.2; // Sea water freezing point [K]
            let k_bot = nz - 1;
            // Accelerated thermodynamic slab-ice timescale so Snowball bifurcation unfolds smoothly live
            let grow_scale = dt / (12.0 * 2.0 * 86_400.0); // ~1 m ice in 2 days at -12 K below freezing
            for p in 0..NUM_PANELS {
                for j in 0..nc {
                    for i in 0..nc {
                        let idx = self.grid.idx(p, i, j);
                        let ps_i = self.ps[idx].max(2.0e4);
                        let exner_b = ((self.lev_mid[k_bot] * ps_i) / p0).powf(kappa);
                        let t_surf = self.theta[k_bot * n2 + idx] * exner_b;
                        let dh = (T_FREEZE - t_surf) * grow_scale;
                        self.ice_thick[idx] = (self.ice_thick[idx] + dh).clamp(0.0, 3.0);
                        self.ice_frac[idx] = (self.ice_thick[idx] / 0.4).clamp(0.0, 1.0);
                    }
                }
            }
        }
    }

    pub fn recompute_telemetry(&mut self, dt: f64) {
        const N_BINS: usize = 36;
        let nc = self.grid.nc;
        let n2 = self.grid.total_padded;
        let nz = self.nz;
        let g = self.cfg.gravity_ms2.max(0.1);
        let r = self.grid.radius;

        let mut mass = 0.0;
        let mut area_oc = 0.0;
        let mut ke = 0.0;
        let mut max_speed = 0.0_f64;
        let mut min_t = f64::INFINITY;
        let mut max_t = f64::NEG_INFINITY;
        let mut min_s = f64::INFINITY;
        let mut max_s = f64::NEG_INFINITY;
        let mut max_cfl = 0.0_f64;

        let mut bin_area = vec![0.0_f64; nz * N_BINS];
        let mut bin_u = vec![0.0_f64; nz * N_BINS];
        let mut bin_v = vec![0.0_f64; nz * N_BINS];
        let mut bin_t = vec![0.0_f64; nz * N_BINS];
        let mut bin_u2 = vec![0.0_f64; nz * N_BINS];

        let c_ext = match self.mode {
            Baroclinic3DMode::AtmosphereSigma => 310.0,
            Baroclinic3DMode::OceanBoussinesq => (g * self.max_depth_m).sqrt(),
        };

        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let area = self.grid.cell_area[idx];
                    area_oc += area;
                    let s_val = self.ps[idx];
                    if s_val < min_s {
                        min_s = s_val;
                    }
                    if s_val > max_s {
                        max_s = s_val;
                    }
                    match self.mode {
                        Baroclinic3DMode::AtmosphereSigma => mass += (s_val / g) * area,
                        Baroclinic3DMode::OceanBoussinesq => mass += (self.depth_m[idx] + s_val) * area,
                    }

                    let lat_deg = self.grid.lat[idx].to_degrees();
                    let b = (((lat_deg + 90.0) / 180.0) * (N_BINS as f64))
                        .floor()
                        .clamp(0.0, (N_BINS - 1) as f64) as usize;
                    let dx_loc = (1.0 / self.grid.g_inv11[idx].sqrt()) * self.grid.dxi;

                    for k in 0..nz {
                        let o = k * n2 + idx;
                        let (ue, vn) = self.grid.cov_to_geo(idx, self.u1[o], self.u2[o]);
                        let v2 = ue * ue + vn * vn;
                        let spd = v2.sqrt();
                        if spd > max_speed {
                            max_speed = spd;
                        }
                        let cfl_loc = (spd + c_ext) * dt / dx_loc;
                        if cfl_loc > max_cfl {
                            max_cfl = cfl_loc;
                        }
                        let t_val = self.ws.temp[o];
                        if t_val < min_t {
                            min_t = t_val;
                        }
                        if t_val > max_t {
                            max_t = t_val;
                        }

                        let layer_mass = match self.mode {
                            Baroclinic3DMode::AtmosphereSigma => (s_val / g) * self.d_lev[k] * area,
                            Baroclinic3DMode::OceanBoussinesq => 1025.0 * self.d_lev[k] * area,
                        };
                        ke += 0.5 * layer_mass * v2;

                        let kb = k * N_BINS + b;
                        bin_area[kb] += area;
                        bin_u[kb] += ue * area;
                        bin_v[kb] += vn * area;
                        bin_t[kb] += t_val * area;
                        bin_u2[kb] += v2 * area;
                    }
                }
            }
        }

        let mut lat_deg = Vec::with_capacity(N_BINS);
        let dlat = 180.0 / (N_BINS as f64);
        for b in 0..N_BINS {
            lat_deg.push(-90.0 + (b as f64 + 0.5) * dlat);
        }

        let mut zonal_u = vec![0.0; nz * N_BINS];
        let mut zonal_t = vec![0.0; nz * N_BINS];
        let mut zonal_psi = vec![0.0; nz * N_BINS];
        let mut eddy_ke = 0.0;
        let mut max_psi = 0.0_f64;

        for b in 0..N_BINS {
            let clat = lat_deg[b].to_radians().cos().max(0.0);
            let mut psi_acc = 0.0;
            for k in 0..nz {
                let kb = k * N_BINS + b;
                let a = bin_area[kb];
                if a > 0.0 {
                    let u_bar = bin_u[kb] / a;
                    let v_bar = bin_v[kb] / a;
                    let t_bar = bin_t[kb] / a;
                    zonal_u[kb] = u_bar;
                    zonal_t[kb] = t_bar;
                    let v2_bar = bin_u2[kb] / a;
                    let eke_loc = (v2_bar - (u_bar * u_bar + v_bar * v_bar)).max(0.0);
                    eddy_ke += 0.5 * eke_loc * a * self.d_lev[k];

                    // Meridional overturning streamfunction Psi(lat, k) integrated top-to-bottom:
                    // Atm: (2*pi*R*cos(lat)/g) * p0 * dsigma * v_bar [in 10^9 kg/s]
                    // Ocean: (2*pi*R*cos(lat)) * ocean_frac * dz * v_bar [in Sv = 10^6 m^3/s]
                    let dpsi = match self.mode {
                        Baroclinic3DMode::AtmosphereSigma => {
                            (2.0 * PI * r * clat / g) * self.ref_scale * self.d_lev[k] * v_bar * 1e-9
                        }
                        Baroclinic3DMode::OceanBoussinesq => {
                            (2.0 * PI * r * clat) * 0.7 * self.d_lev[k] * v_bar * 1e-6
                        }
                    };
                    psi_acc += dpsi;
                    zonal_psi[kb] = psi_acc;
                    if psi_acc.abs() > max_psi {
                        max_psi = psi_acc.abs();
                    }
                }
            }
        }

        let rel_mass_drift = if self.initial_mass > 0.0 {
            (mass - self.initial_mass).abs() / self.initial_mass
        } else {
            0.0
        };

        // Phase 3 zonal-mean precipitation, sea-ice fraction & global surface mean temperature
        let mut p_bin_area = [0.0_f64; N_BINS];
        let mut p_bin_sum = [0.0_f64; N_BINS];
        let mut ice_bin_sum = [0.0_f64; N_BINS];
        let mut tot_precip = 0.0;
        let mut max_precip = 0.0_f64;
        let mut tot_ice = 0.0;
        let mut tot_tsurf = 0.0;
        let k_surf = if self.mode == Baroclinic3DMode::AtmosphereSigma {
            nz - 1
        } else {
            0
        };
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    if self.mask[idx] == 0 {
                        continue;
                    }
                    let area = self.grid.cell_area[idx];
                    let pr = self.precip_mm_day[idx];
                    let ic = self.ice_frac[idx];
                    tot_precip += pr * area;
                    if pr > max_precip {
                        max_precip = pr;
                    }
                    tot_ice += ic * area;
                    tot_tsurf += self.ws.temp[k_surf * n2 + idx] * area;
                    let b = (((self.grid.lat[idx].to_degrees() + 90.0) / 180.0) * (N_BINS as f64))
                        .floor()
                        .clamp(0.0, (N_BINS - 1) as f64) as usize;
                    p_bin_area[b] += area;
                    p_bin_sum[b] += pr * area;
                    ice_bin_sum[b] += ic * area;
                }
            }
        }
        let mut zonal_mean_precip = Vec::with_capacity(N_BINS);
        let mut zonal_mean_ice = Vec::with_capacity(N_BINS);
        for b in 0..N_BINS {
            if p_bin_area[b] > 0.0 {
                zonal_mean_precip.push(p_bin_sum[b] / p_bin_area[b]);
                zonal_mean_ice.push(ice_bin_sum[b] / p_bin_area[b]);
            } else {
                zonal_mean_precip.push(0.0);
                zonal_mean_ice.push(0.0);
            }
        }
        let area_denom = area_oc.max(1.0);

        self.telemetry = Planetary3DTelemetry {
            time: self.sim_time,
            step: self.step_count,
            nc,
            nz,
            mode: match self.mode {
                Baroclinic3DMode::AtmosphereSigma => "atmosphere_sigma".to_string(),
                Baroclinic3DMode::OceanBoussinesq => "ocean_boussinesq".to_string(),
            },
            preset: self.cfg.preset.clone(),
            radius_m: r,
            omega_rad_s: self.grid.omega,
            gravity_ms2: g,
            total_mass: mass,
            rel_mass_drift,
            kinetic_energy: ke,
            eddy_ke,
            max_speed,
            min_temp: if min_t.is_finite() { min_t } else { 0.0 },
            max_temp: if max_t.is_finite() { max_t } else { 0.0 },
            min_surface: if min_s.is_finite() { min_s } else { 0.0 },
            max_surface: if max_s.is_finite() { max_s } else { 0.0 },
            cfl: max_cfl,
            ocean_fraction: area_oc / self.grid.total_sphere_area.max(1.0),
            max_overturning_psi: max_psi,
            enable_moisture: self.enable_moisture,
            enable_sea_ice: self.enable_sea_ice,
            solar_multiplier: self.solar_multiplier,
            global_mean_temp_k: tot_tsurf / area_denom,
            mean_precip_mm_day: tot_precip / area_denom,
            max_precip_mm_day: max_precip,
            global_ice_fraction: tot_ice / area_denom,
            level_labels: self.level_labels.clone(),
            level_coords: self.lev_mid.clone(),
            lat_deg,
            zonal_mean_u_2d: zonal_u,
            zonal_mean_t_2d: zonal_t,
            zonal_mean_psi_2d: zonal_psi,
            zonal_mean_precip,
            zonal_mean_ice,
            heap_bytes: self.heap_bytes(),
        };
    }

    pub fn to_scalar_telemetry(&self) -> ScalarTelemetry {
        let t = &self.telemetry;
        ScalarTelemetry {
            step: t.step,
            time: t.time,
            volume: t.total_mass - self.initial_mass,
            total_volume: t.total_mass,
            kinetic_energy: t.kinetic_energy,
            potential_energy: 0.0,
            total_energy: t.kinetic_energy,
            enstrophy: t.eddy_ke,
            sq_strain: 0.0,
            okubo_weiss: 0.0,
            momentum_u: t.max_overturning_psi,
            momentum_v: 0.0,
            max_eta: t.max_surface,
            min_eta: t.min_surface,
            max_speed: t.max_speed,
            cfl: t.cfl,
            wet_cell_fraction: t.ocean_fraction,
            tracer_mass: 0.0,
        }
    }

    /// Returns `true` if cell `(layer_k, idx)` is wet ocean water (not continental land AND,
    /// in 3D `OceanBoussinesq` mode, the real NOAA ETOPO1 seabed lies deeper than `lev_mid[k]`).
    #[inline]
    pub fn is_layer_wet(&self, layer_k: usize, idx: usize) -> bool {
        if self.mask[idx] == 0 {
            return false;
        }
        if self.mode == Baroclinic3DMode::OceanBoussinesq {
            let k = layer_k.min(self.nz - 1);
            // `topo_m` is signed ETOPO1 elevation (< 0 in ocean), so `-topo_m` is actual seafloor depth [m].
            return (-self.topo_m[idx]) >= self.lev_mid[k];
        }
        true
    }

    /// Sample field at layer `k` (`0..nz`) and padded cell `idx`.
    /// Field IDs: `0=h/ps`, `1=eta/ps_anom`, `2=u_east`, `3=v_north`, `4=speed`, `5=vorticity`,
    /// `6=pv/temp_anom`, `7=topo/bathymetry`, `8=temp`, `9=mask`.
    #[inline]
    pub fn sample_layer_field(&self, field_id: u32, layer_k: usize, idx: usize) -> f64 {
        let k = layer_k.min(self.nz - 1);
        let o = k * self.grid.total_padded + idx;
        if field_id == 9 {
            return if self.is_layer_wet(k, idx) { 1.0 } else { 0.0 };
        }
        if field_id == 7 {
            return match self.mode {
                // Depth-positive convention (`d > 0` deep ocean blue, `d <= 0` land green/brown) matching SHEL `TopoBathy`
                Baroclinic3DMode::OceanBoussinesq => -self.topo_m[idx],
                Baroclinic3DMode::AtmosphereSigma => {
                    if self.enable_sea_ice {
                        self.ice_frac[idx]
                    } else if self.enable_moisture {
                        self.precip_mm_day[idx]
                    } else {
                        self.topo_m[idx]
                    }
                }
            };
        }
        // Surface barotropic fields (`0=h/ps`, `1=eta`) use surface coastline mask; 3D interior fields use depth-aware mask!
        let is_barotropic_surface = field_id == 0 || field_id == 1;
        if is_barotropic_surface {
            if self.mask[idx] == 0 {
                return f64::NAN;
            }
        } else if !self.is_layer_wet(k, idx) {
            return f64::NAN;
        }
        match field_id {
            0 => self.ps[idx],
            1 => match self.mode {
                Baroclinic3DMode::AtmosphereSigma => (self.ps[idx] - self.ref_scale) * 0.01, // hPa anomaly
                Baroclinic3DMode::OceanBoussinesq => self.ps[idx], // sea surface height eta [m]
            },
            2 => self.grid.cov_to_geo(idx, self.u1[o], self.u2[o]).0,
            3 => self.grid.cov_to_geo(idx, self.u1[o], self.u2[o]).1,
            4 => {
                let (ue, vn) = self.grid.cov_to_geo(idx, self.u1[o], self.u2[o]);
                (ue * ue + vn * vn).sqrt()
            }
            5 => self.ws.vort[o],
            6 => match self.mode {
                Baroclinic3DMode::OceanBoussinesq if !self.salinity.is_empty() => self.salinity[o],
                _ => self.theta[o],
            },
            8 => self.ws.temp[o],
            10 => match self.mode {
                Baroclinic3DMode::OceanBoussinesq if !self.rho_anom.is_empty() => self.rho_anom[o],
                _ => self.precip_mm_day[idx],
            },
            11 => match self.mode {
                Baroclinic3DMode::OceanBoussinesq if !self.n2_bv.is_empty() => self.n2_bv[o] * 1.0e5,
                _ => self.ice_frac[idx],
            },
            _ => self.ws.temp[o],
        }
    }

    /// Pack native cubed-sphere field (`6 * nc * nc` floats) for vertical level `layer_k`.
    pub fn pack_layer_field_f32(&self, field_id: u32, layer_k: usize, out: &mut Vec<f32>) -> usize {
        let nc = self.grid.nc;
        let len = NUM_PANELS * nc * nc;
        out.resize(len, 0.0);
        for p in 0..NUM_PANELS {
            for j in 0..nc {
                for i in 0..nc {
                    let idx = self.grid.idx(p, i, j);
                    let dst = self.grid.interior_idx(p, i, j);
                    out[dst] = self.sample_layer_field(field_id, layer_k, idx) as f32;
                }
            }
        }
        len
    }

    /// Project a layer field onto the 2D equirectangular map `[ny * nx]` for `Map2DViewport`.
    pub fn project_equirectangular_f32(
        &self,
        core_field_id: u32,
        layer_k: usize,
        nx: usize,
        ny: usize,
        out: &mut [f32],
    ) {
        let p_id = match core_field_id {
            0 => 8,  // default 2D map shows Temperature T (most intuitive for 3D GCM!)
            1 => 1,  // H -> ps anomaly / SSH
            2 => 7,
            3 => 2,  // u_east
            4 => 3,  // v_north
            5 => 4,  // speed
            6 => 5,  // vorticity
            11 => 6, // potential temp theta
            12 => 8, // temperature T
            13 => 9, // mask
            _ => 8,
        };
        let nc = self.grid.nc;
        let dxi = self.grid.dxi;
        for iy in 0..ny {
            let lat = -std::f64::consts::FRAC_PI_2 + ((iy as f64 + 0.5) / (ny as f64)) * PI;
            let (slat, clat) = lat.sin_cos();
            let row = iy * nx;
            for ix in 0..nx {
                let lon = -PI + ((ix as f64 + 0.5) / (nx as f64)) * (2.0 * PI);
                let (slon, clon) = lon.sin_cos();
                let (p, xi, eta) = xyz_to_panel_xi_eta([clat * clon, clat * slon, slat]);
                let fx = ((xi + std::f64::consts::FRAC_PI_4) / dxi - 0.5).clamp(0.0, (nc - 1) as f64);
                let fy = ((eta + std::f64::consts::FRAC_PI_4) / dxi - 0.5).clamp(0.0, (nc - 1) as f64);
                let ni = fx.round().clamp(0.0, (nc - 1) as f64) as usize;
                let nj = fy.round().clamp(0.0, (nc - 1) as f64) as usize;
                let near_idx = self.grid.idx(p, ni, nj);
                if p_id == 9 {
                    out[row + ix] = if self.is_layer_wet(layer_k, near_idx) { 1.0 } else { 0.0 };
                    continue;
                }
                if self.mask[near_idx] == 0 {
                    out[row + ix] = 0.0;
                    continue;
                }
                let val = self.sample_layer_field(p_id, layer_k, near_idx);
                out[row + ix] = if val.is_finite() { val as f32 } else { 0.0 };
            }
        }
    }

    pub fn heap_bytes(&self) -> usize {
        self.ws.heap_bytes()
            + (self.ps.capacity()
                + self.u1.capacity()
                + self.u2.capacity()
                + self.theta.capacity())
                * std::mem::size_of::<f64>()
            + self.mask.capacity()
    }
}

/// Tetens / Clausius-Clapeyron saturation specific humidity `q_s(T, p)` [kg/kg].
#[inline]
fn saturation_specific_humidity(t_k: f64, p_pa: f64) -> f64 {
    let tc = (t_k - 273.15).clamp(-80.0, 60.0);
    let es = 611.2 * ((17.67 * tc) / (tc + 243.5)).exp();
    (0.622 * es / p_pa.max(1000.0)).clamp(1e-7, 0.06)
}

/// Held & Suarez (1994) Eq. (3) equilibrium temperature `T_eq(lat, sigma)` [K].
#[inline]
fn held_suarez_teq(slat: f64, clat: f64, sigma: f64, dty: f64, dtz: f64, exner: f64) -> f64 {
    let base = 315.0 - dty * slat * slat - dtz * sigma.ln() * clat * clat;
    (base * exner).max(200.0)
}

/// Showman & Polvani (2011) 3D tidally locked exoplanet radiative equilibrium `T_eq(lon, lat, sigma)` [K].
#[inline]
fn exoplanet_teq(lon: f64, lat: f64, sigma: f64, delta_t_dn: f64, exner: f64) -> f64 {
    let mu = (lon.cos() * lat.cos()).max(0.0); // illuminated dayside hemisphere
    let t_night = (230.0 + 40.0 * sigma) * exner.powf(0.45);
    // Stronger day-night forcing in upper troposphere, damped toward deep interior
    let vert_amp = 1.0 - 0.55 * sigma;
    (t_night + delta_t_dn * vert_amp * mu).max(160.0)
}

/// Analytic global ocean zonal wind stress `tau_x(lat)` [Pa]:
/// Tropical Easterly Trades (<0), NH Mid-Latitude Westerlies (>0), Roaring 50s Southern Ocean ACC (>0).
#[inline]
fn global_ocean_wind_stress(lat: f64, amp: f64) -> f64 {
    let deg = lat.to_degrees();
    let trades = -0.85 * (-((deg / 22.0).powi(2))).exp();
    let nh_west = 1.05 * (-(((deg - 46.0) / 13.0).powi(2))).exp();
    let sh_acc = 1.45 * (-(((deg + 52.0) / 11.0).powi(2))).exp();
    let polar_east = -0.35 * (-(((deg.abs() - 76.0) / 9.0).powi(2))).exp();
    amp * (trades + nh_west + sh_acc + polar_east)
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn mderiv(
    f: &[f64],
    idx: usize,
    im2: usize,
    im1: usize,
    ip1: usize,
    ip2: usize,
    mm2: bool,
    mm1: bool,
    mp1: bool,
    mp2: bool,
    inv_12dxi: f64,
    inv_2dxi: f64,
    inv_dxi: f64,
) -> f64 {
    if mm2 && mm1 && mp1 && mp2 {
        (-f[ip2] + 8.0 * f[ip1] - 8.0 * f[im1] + f[im2]) * inv_12dxi
    } else if mm1 && mp1 {
        (f[ip1] - f[im1]) * inv_2dxi
    } else if mp1 {
        (f[ip1] - f[idx]) * inv_dxi
    } else if mm1 {
        (f[idx] - f[im1]) * inv_dxi
    } else {
        0.0
    }
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn biharm4(
    f: &[f64],
    idx: usize,
    iw2: usize,
    iw1: usize,
    ie1: usize,
    ie2: usize,
    is2: usize,
    is1: usize,
    in1: usize,
    in2: usize,
    mw2: bool,
    mw1: bool,
    me1: bool,
    me2: bool,
    ms2: bool,
    ms1: bool,
    mn1: bool,
    mn2: bool,
) -> f64 {
    let d4x = if mw2 && mw1 && me1 && me2 {
        f[ie2] - 4.0 * f[ie1] + 6.0 * f[idx] - 4.0 * f[iw1] + f[iw2]
    } else {
        0.0
    };
    let d4y = if ms2 && ms1 && mn1 && mn2 {
        f[in2] - 4.0 * f[in1] + 6.0 * f[idx] - 4.0 * f[is1] + f[is2]
    } else {
        0.0
    };
    d4x + d4y
}

#[inline]
fn get_ef(grid: &CubedSphereGrid, fx: &[f64], fy: &[f64], p: usize, edge: u8, idx: usize) -> f64 {
    match edge {
        0 => fx[grid.xface_idx(p, 0, idx)],
        1 => fx[grid.xface_idx(p, grid.nc, idx)],
        2 => fy[grid.yface_idx(p, idx, 0)],
        3 => fy[grid.yface_idx(p, idx, grid.nc)],
        _ => unreachable!(),
    }
}

/// Realistic global ocean surface salinity climatology `S*(lon, lat)` [psu]:
/// subtropical evaporation maxima (~36.5 psu, saltier in Atlantic), fresher ITCZ & subpolar/polar seas.
#[inline]
fn global_ocean_surface_salinity_clim(lon_rad: f64, lat_rad: f64) -> f64 {
    let lat_deg = lat_rad.to_degrees();
    let lon_deg = lon_rad.to_degrees();
    let abs_lat = lat_deg.abs();
    // Subtropical evaporation maxima around ±26°
    let subtrop = 1.6 * (-((abs_lat - 26.0) / 14.0).powi(2)).exp();
    // Equatorial ITCZ rain freshening
    let itcz = -0.55 * (-(lat_deg / 7.5).powi(2)).exp();
    // High-latitude subpolar/polar freshening
    let polar = -1.75 * ((abs_lat - 50.0) / 35.0).clamp(0.0, 1.0).powi(2);
    // Atlantic basin salinity excess (+0.55 psu, key driver of NADW / AMOC)
    let atlantic = if (-70.0..=20.0).contains(&lon_deg) && (-40.0..=65.0).contains(&lat_deg) {
        0.55
    } else {
        0.0
    };
    (34.7 + subtrop + itcz + polar + atlantic).clamp(31.5, 37.5)
}

/// Idealized global air-sea Evaporation minus Precipitation `(E - P)(lat)` [m/s]:
/// positive (evaporative) in the subtropics (±25°), negative (freshening) in the ITCZ & subpolar belts.
#[inline]
fn global_ocean_ep_m_s(lat_rad: f64) -> f64 {
    let abs_lat = lat_rad.to_degrees().abs();
    let subtrop_evap = 1.15 * (-((abs_lat - 26.0) / 13.0).powi(2)).exp();
    let itcz_rain = -0.95 * (-(abs_lat / 8.0).powi(2)).exp();
    let subpolar_rain = -0.85 * (-((abs_lat - 60.0) / 16.0).powi(2)).exp();
    let m_per_yr = subtrop_evap + itcz_rain + subpolar_rain;
    m_per_yr / (365.25 * 86_400.0)
}

#[inline]
fn set_ef(
    grid: &CubedSphereGrid,
    fx: &mut [f64],
    fy: &mut [f64],
    p: usize,
    edge: u8,
    idx: usize,
    val: f64,
) {
    match edge {
        0 => fx[grid.xface_idx(p, 0, idx)] = val,
        1 => fx[grid.xface_idx(p, grid.nc, idx)] = val,
        2 => fy[grid.yface_idx(p, idx, 0)] = val,
        3 => fy[grid.yface_idx(p, idx, grid.nc)] = val,
        _ => unreachable!(),
    }
}
