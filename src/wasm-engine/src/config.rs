//! Frozen ScenarioConfig v1 & ScalarTelemetry serde contracts for `shel-wasm-engine`.
//! Must remain wire-compatible with `src/web-lab/src/contracts/scenario.ts` and `worker.ts`.

use serde::{Deserialize, Serialize};
use std::collections::HashMap;

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ScenarioConfig {
    pub schema_version: String,
    pub id: String,
    pub name: String,
    #[serde(default)]
    pub description: String,
    pub grid: GridConfig,
    pub time: TimeConfig,
    pub physics: PhysicsConfig,
    pub boundary_conditions: BoundaryConditionsConfig,
    pub wetting_drying: WettingDryingConfig,
    pub bathymetry: BathymetryConfig,
    pub initial_elevation: InitialElevationConfig,
    pub initial_velocity: InitialVelocityConfig,
    pub tracer: TracerConfig,
    // ---- Additive CONTRACTS_V2 optional sections (100% backwards-compatible with v1) ----
    #[serde(default)]
    pub finite_volume: Option<FiniteVolumeConfig>,
    #[serde(default)]
    pub rhs_diagnostics: Option<RhsDiagnosticsConfig>,
    #[serde(default)]
    pub wind_pattern: Option<WindPatternConfig>,
    #[serde(default)]
    pub background_inflow: Option<BackgroundInflowConfig>,
    #[serde(default)]
    pub bathymetry_meta: Option<ImportedBathymetryMeta>,
    #[serde(default)]
    pub drifters: Option<DriftersConfig>,
    #[serde(default)]
    pub dye_emitters: Vec<DyeEmitterConfig>,
    #[serde(default)]
    pub two_layer: Option<TwoLayerConfig>,
    // ---- Additive CONTRACTS_V3 optional sections (Wave 5B, 100% backwards-compatible) ----
    #[serde(default)]
    pub epoch_start_iso: Option<String>,
    #[serde(default)]
    pub tidal_forcing: Option<TidalBoundaryForcingConfig>,
    #[serde(default)]
    pub atmosphere_series: Option<AtmosphereSeriesConfig>,
    #[serde(default)]
    pub river_discharges: Vec<RiverDischargeConfig>,
    #[serde(default)]
    pub flux_boxes: Vec<FluxBoxPolygonConfig>,
    #[serde(default)]
    pub mooring_probes: Vec<MooringProbeConfig>,
    // ---- Additive CONTRACTS_V3 optional sections (Wave 6, 100% backwards-compatible) ----
    #[serde(default)]
    pub water_quality: Option<WaterQualityConfig>,
    // ---- Additive CONTRACTS_V3 optional sections (Wave 7, 100% backwards-compatible) ----
    #[serde(default)]
    pub sediments: Option<SedimentConfig>,
    #[serde(default)]
    pub lagrangian: Option<LagrangianConfig>,
    // ---- Additive CONTRACTS_V3 optional section (Wave 8 — Stage 2 Full 3D Hydrostatic) ----
    #[serde(default)]
    pub stage2: Option<Stage2Config>,
    // ---- Additive CONTRACTS_V4 optional section (v5.0 — Planetary Cubed-Sphere GFD) ----
    #[serde(default)]
    pub planetary: Option<PlanetaryConfig>,
}

/// Wave 5B: Individual tidal harmonic constituent (amplitude [m], phase lag [deg], omega [rad/s]).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TidalConstituentConfig {
    pub name: String,
    #[serde(default)]
    pub amplitude_m: f64,
    #[serde(default)]
    pub phase_deg: f64,
    #[serde(default)]
    pub omega_rad_s: f64,
}

/// Wave 5B: Open-boundary tidal elevation forcing (multi-harmonic or piecewise-linear time series).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TidalBoundaryForcingConfig {
    #[serde(default = "default_tidal_mode")]
    pub mode: String, // "harmonics" | "timeseries"
    #[serde(default)]
    pub ref_level_m: f64,
    #[serde(default)]
    pub constituents: Vec<TidalConstituentConfig>,
    #[serde(default)]
    pub series_times_sec: Vec<f64>,
    #[serde(default)]
    pub series_eta_m: Vec<f64>,
    #[serde(default)]
    pub edges: Vec<String>, // "north" | "south" | "east" | "west"
}

fn default_tidal_mode() -> String {
    "harmonics".to_string()
}

/// Wave 5B: Point river inflow or intake discharge with optional slow-start ramp and tracer concentration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RiverDischargeConfig {
    #[serde(default)]
    pub id: String,
    #[serde(default)]
    pub name: String,
    pub ix: usize,
    pub iy: usize,
    #[serde(default)]
    pub slow_start_sec: f64,
    #[serde(default)]
    pub is_outflow: bool,
    #[serde(default)]
    pub times_sec: Vec<f64>,
    #[serde(default, rename = "flowM3S")]
    pub flow_m3_s: Vec<f64>,
    #[serde(default)]
    pub tracer_conc: Option<Vec<f64>>,
    #[serde(default)]
    pub wq_loads: Option<HashMap<String, f64>>,
}

/// Wave 5B: Time-varying atmospheric wind and barometric pressure forcing with optional inverted barometer.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AtmosphereSeriesConfig {
    #[serde(default)]
    pub times_sec: Vec<f64>,
    #[serde(default)]
    pub u_wind_ms: Vec<f64>,
    #[serde(default)]
    pub v_wind_ms: Vec<f64>,
    #[serde(default)]
    pub pressure_pa: Option<Vec<f64>>,
    #[serde(default)]
    pub inverted_barometer: bool,
    #[serde(default = "default_ref_pressure_pa")]
    pub ref_pressure_pa: f64,
}

fn default_ref_pressure_pa() -> f64 {
    101325.0
}

/// Wave 5B: Closed-polygon flux box for online C-grid inter-box volume and tracer transports.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FluxBoxPolygonConfig {
    pub id: u32,
    #[serde(default)]
    pub name: String,
    #[serde(default, rename = "verticesXY")]
    pub vertices_xy: Vec<[f64; 2]>,
}

/// Wave 5B: Fixed T-cell mooring probe for batch time-series sampling.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct MooringProbeConfig {
    #[serde(default)]
    pub name: String,
    pub ix: usize,
    pub iy: usize,
}

/// Wave 6: Initial concentrations for 14 pelagic water-quality species (coastal defaults).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[serde(default)]
pub struct WaterQualityInitialConfig {
    pub salinity: f64,
    pub temperature: f64,
    pub oxygen: f64,
    pub bod: f64,
    pub nh4: f64,
    pub no2: f64,
    pub no3: f64,
    pub pon: f64,
    pub don: f64,
    pub po4: f64,
    pub pop: f64,
    pub dop: f64,
    pub phyto: f64,
    pub zoo: f64,
    pub custom_fields: Option<HashMap<String, Vec<f64>>>,
}

impl Default for WaterQualityInitialConfig {
    fn default() -> Self {
        Self {
            salinity: 35.0,
            temperature: 18.0,
            oxygen: 8.0,
            bod: 1.5,
            nh4: 0.05,
            no2: 0.01,
            no3: 0.20,
            pon: 0.05,
            don: 0.10,
            po4: 0.03,
            pop: 0.01,
            dop: 0.01,
            phyto: 0.15,
            zoo: 0.03,
            custom_fields: None,
        }
    }
}

/// Wave 6 (`ModuleWaterQuality`): 14-species coupled pelagic biogeochemistry + Beer–Lambert light + Weiss/Banks O2.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
#[serde(default)]
pub struct WaterQualityConfig {
    pub enabled: bool,
    pub diffusivity_k: f64,
    pub advection_scheme: String,
    pub transport_enabled: bool,
    // Light & air-sea forcing
    pub surface_irradiance_w_m2: f64,
    pub diurnal_light: bool,
    pub ke_background: f64,
    pub ke_phyto: f64,
    pub ke_spm: f64,
    pub spm_mg_l: f64,
    pub reaeration_enabled: bool,
    pub reaeration_ka_day: Option<f64>,
    pub wind_speed_ms: f64,
    // Phytoplankton (MOHID WaterQuality_1.dat defaults)
    pub phyto_grow_max: f64,
    pub phyto_resp_endog: f64,
    pub phyto_photoresp: f64,
    pub phyto_excretion: f64,
    pub phyto_mort_max: f64,
    pub phyto_mort_ks: f64,
    pub phyto_n_ks: f64,
    pub phyto_p_ks: f64,
    pub phyto_i_opt: f64,
    pub phyto_t_opt_min: f64,
    pub phyto_t_opt_max: f64,
    pub phyto_t_min: f64,
    pub phyto_t_max: f64,
    pub phyto_nc_ratio: f64,
    pub phyto_pc_ratio: f64,
    pub phyto_sol_excr_frac: f64,
    pub phyto_don_excr_frac: f64,
    // Zooplankton
    pub zoo_grow_max: f64,
    pub zoo_ing_max: f64,
    pub zoo_assim_eff: f64,
    pub zoo_prey_ks: f64,
    pub zoo_prey_min: f64,
    pub zoo_resp_ref: f64,
    pub zoo_mort_rate: f64,
    pub zoo_nc_ratio: f64,
    pub zoo_pc_ratio: f64,
    pub zoo_sol_excr_frac: f64,
    pub zoo_don_excr_frac: f64,
    // Nitrogen, Phosphorus, BOD & Oxygen
    pub nitri_k1_ref: f64,
    pub nitri_k2_ref: f64,
    pub nitri_theta: f64,
    pub nitri_o2_ks: f64,
    pub denit_ref: f64,
    pub denit_theta: f64,
    pub denit_o2_ks: f64,
    pub denit_enabled: bool,
    pub pon_decomp_ref: f64,
    pub pon_theta: f64,
    pub don_min_ref: f64,
    pub don_theta: f64,
    pub pop_decomp_ref: f64,
    pub pop_theta: f64,
    pub dop_min_ref: f64,
    pub dop_theta: f64,
    pub bod_ref: f64,
    pub bod_theta: f64,
    pub bod_o2_ks: f64,
    pub oc_ratio: f64,
    pub nit1_on_ratio: f64,
    pub nit2_on_ratio: f64,
    pub min_oxygen: f64,
    pub initial: WaterQualityInitialConfig,
}

impl Default for WaterQualityConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            diffusivity_k: 10.0,
            advection_scheme: "tvd_mc".to_string(),
            transport_enabled: true,
            surface_irradiance_w_m2: 250.0,
            diurnal_light: false,
            ke_background: 0.2,
            ke_phyto: 0.04,
            ke_spm: 0.0,
            spm_mg_l: 0.0,
            reaeration_enabled: true,
            reaeration_ka_day: None,
            wind_speed_ms: 3.0,
            phyto_grow_max: 2.0,
            phyto_resp_endog: 0.0175,
            phyto_photoresp: 0.125,
            phyto_excretion: 0.07,
            phyto_mort_max: 0.02,
            phyto_mort_ks: 0.3,
            phyto_n_ks: 0.014,
            phyto_p_ks: 0.001,
            phyto_i_opt: 121.0,
            phyto_t_opt_min: 10.0,
            phyto_t_opt_max: 25.0,
            phyto_t_min: 5.0,
            phyto_t_max: 35.0,
            phyto_nc_ratio: 0.18,
            phyto_pc_ratio: 0.024,
            phyto_sol_excr_frac: 0.4,
            phyto_don_excr_frac: 0.5,
            zoo_grow_max: 0.3,
            zoo_ing_max: 0.5,
            zoo_assim_eff: 0.6,
            zoo_prey_ks: 0.3,
            zoo_prey_min: 0.0045,
            zoo_resp_ref: 0.02,
            zoo_mort_rate: 0.0077,
            zoo_nc_ratio: 0.15,
            zoo_pc_ratio: 0.024,
            zoo_sol_excr_frac: 0.4,
            zoo_don_excr_frac: 0.5,
            nitri_k1_ref: 0.06,
            nitri_k2_ref: 0.12,
            nitri_theta: 1.08,
            nitri_o2_ks: 2.0,
            denit_ref: 0.125,
            denit_theta: 1.046,
            denit_o2_ks: 0.1,
            denit_enabled: true,
            pon_decomp_ref: 0.1,
            pon_theta: 1.02,
            don_min_ref: 0.05,
            don_theta: 1.02,
            pop_decomp_ref: 0.2,
            pop_theta: 1.08,
            dop_min_ref: 0.05,
            dop_theta: 1.064,
            bod_ref: 0.18,
            bod_theta: 1.047,
            bod_o2_ks: 0.5,
            oc_ratio: 2.67,
            nit1_on_ratio: 3.43,
            nit2_on_ratio: 1.14,
            min_oxygen: 1.0e-5,
            initial: WaterQualityInitialConfig::default(),
        }
    }
}

/// A3: Finite-volume Godunov reconstruction & well-balancing configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct FiniteVolumeConfig {
    #[serde(default = "default_fv_reconstruction")]
    pub reconstruction: String, // "piecewise_constant" | "muscl_minmod"
    #[serde(default = "default_true")]
    pub well_balanced: bool,
    #[serde(default = "default_fv_dry_tol")]
    pub dry_tolerance: f64,
}

impl Default for FiniteVolumeConfig {
    fn default() -> Self {
        Self {
            reconstruction: default_fv_reconstruction(),
            well_balanced: true,
            dry_tolerance: default_fv_dry_tol(),
        }
    }
}

fn default_fv_reconstruction() -> String {
    "muscl_minmod".to_string()
}

fn default_fv_dry_tol() -> f64 {
    1.0e-4
}

/// A4: Interior wake-box bounds for excluding boundary sponge corners from stats.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RhsWakeBox {
    pub ix_min: usize,
    pub ix_max: usize,
    pub iy_min: usize,
    pub iy_max: usize,
}

/// A4: Live RHS momentum force-balance & wake/channel validation diagnostics config.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct RhsDiagnosticsConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default)]
    pub wake_box: Option<RhsWakeBox>,
    #[serde(default)]
    pub section_flux_indices: Vec<usize>,
}

/// B1: Spatially varying wind forcing pattern.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WindPatternConfig {
    #[serde(default = "default_wind_pattern_kind")]
    pub kind: String, // "uniform" | "double_gyre_sinusoidal" | "single_gyre_cosine" | "zonal_channel_jet"
    #[serde(default)]
    pub tau0: f64,
    #[serde(default)]
    pub gyre_lobes: Option<u32>,
}

fn default_wind_pattern_kind() -> String {
    "uniform".to_string()
}

/// B1: Steady background channel inflow (U0, V0, optional geostrophic eta_geo(y)).
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BackgroundInflowConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default)]
    pub u0: f64,
    #[serde(default)]
    pub v0: Option<f64>,
    #[serde(default)]
    pub geostrophic_eta: bool,
}

/// B2: Imported real-world bathymetry metadata.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ImportedBathymetryMeta {
    #[serde(default)]
    pub source_name: String,
    #[serde(default)]
    pub format: String,
    #[serde(default)]
    pub lon_min_deg: Option<f64>,
    #[serde(default)]
    pub lon_max_deg: Option<f64>,
    #[serde(default)]
    pub lat_min_deg: Option<f64>,
    #[serde(default)]
    pub lat_max_deg: Option<f64>,
    #[serde(default)]
    pub vertical_offset_m: f64,
    #[serde(default)]
    pub land_threshold_m: f64,
}

/// B3: Initial Lagrangian drifter deployment.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DriftersConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_drifter_max")]
    pub max_count: usize,
    #[serde(default = "default_drifter_trail")]
    pub trail_length: usize,
    #[serde(default = "default_drifter_pattern")]
    pub init_pattern: String,
}

fn default_drifter_max() -> usize {
    256
}
fn default_drifter_trail() -> usize {
    40
}
fn default_drifter_pattern() -> String {
    "none".to_string()
}

/// B3: Continuous passive tracer dye emitter.
#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct DyeEmitterConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_emitter_kind")]
    pub kind: String, // "point" | "vertical_line"
    #[serde(default)]
    pub x_meters: f64,
    #[serde(default)]
    pub y_meters: f64,
    #[serde(default)]
    pub half_length_m: Option<f64>,
    #[serde(default)]
    pub radius_m: f64,
    #[serde(default = "default_emitter_conc")]
    pub concentration: f64,
}

fn default_emitter_kind() -> String {
    "point".to_string()
}
fn default_emitter_conc() -> f64 {
    1.0
}

/// B4: Opt-in 2-layer reduced-gravity baroclinic solver configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TwoLayerConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_rho1")]
    pub rho1: f64,
    #[serde(default = "default_rho2")]
    pub rho2: f64,
    #[serde(default = "default_upper_rest_depth")]
    pub upper_layer_rest_depth: f64,
    #[serde(default)]
    pub interfacial_drag: f64,
    #[serde(default = "default_interface_preset")]
    pub initial_interface_preset: String,
    #[serde(default)]
    pub interface_amp: f64,
    #[serde(default)]
    pub interface_sigma: f64,
}

fn default_rho1() -> f64 {
    1025.0
}
fn default_rho2() -> f64 {
    1028.0
}
fn default_upper_rest_depth() -> f64 {
    40.0
}
fn default_interface_preset() -> String {
    "flat".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct GridConfig {
    pub nx: usize,
    pub ny: usize,
    pub dx: f64,
    pub dy: f64,
    #[serde(default)]
    pub x_origin: f64,
    #[serde(default)]
    pub y_origin: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TimeConfig {
    pub dt: f64,
    pub num_steps: u64,
    #[serde(default = "default_asselin")]
    pub asselin_nu: f64,
    #[serde(default = "default_integrator")]
    pub integrator: String,
}

impl TimeConfig {
    /// Time span and Robert–Asselin coefficient for the current leapfrog update.
    pub(crate) fn leapfrog_parameters(&self, first_step: bool) -> (f64, f64) {
        if first_step && self.integrator != "leapfrog_asselin_matlab_start" {
            // A single initial state supports one Euler step and no history filter.
            (self.dt, 0.0)
        } else {
            (2.0 * self.dt, self.asselin_nu)
        }
    }
}

fn default_asselin() -> f64 {
    0.1
}
fn default_integrator() -> String {
    "leapfrog_asselin".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PhysicsConfig {
    #[serde(default = "default_gravity")]
    pub gravity: f64,
    #[serde(default = "default_rho0")]
    pub rho0: f64,
    pub coriolis: CoriolisConfig,
    pub viscosity: ViscosityConfig,
    pub advection: AdvectionConfig,
    pub bottom_friction: BottomFrictionConfig,
    pub wind: WindConfig,
    /// Opt-in Peregrine (1967) weakly non-hydrostatic Boussinesq dispersive momentum operator
    /// `(1 - (H^2 / 3) d^2/dx^2) RHS_u* = RHS_u` for KdV solitary waves and undular bores.
    #[serde(default)]
    pub boussinesq_dispersion: bool,
}

fn default_gravity() -> f64 {
    9.81
}
fn default_rho0() -> f64 {
    1033.0
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct CoriolisConfig {
    pub enabled: bool,
    pub mode: String, // "f_plane" | "beta_plane"
    pub f0: f64,
    #[serde(default)]
    pub beta: f64,
    #[serde(default)]
    pub latitude_deg: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ViscosityConfig {
    pub enabled: bool,
    pub nu: f64,
    #[serde(default = "default_visc_scheme")]
    pub scheme: String, // "laplacian_matlab" | "biharmonic"
    /// When `true`, enforce physical no-slip tangential wall shear stress (`u_wall = 0`)
    /// across masked solid walls instead of MATLAB's zero-stress `mu[nb]` masking.
    /// Defaults to `false` when omitted so legacy Octave golden fixtures stay bit-exact.
    #[serde(default)]
    pub noslip_wall_stress: bool,
}

fn default_visc_scheme() -> String {
    "laplacian_matlab".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct AdvectionConfig {
    pub enabled: bool,
    #[serde(default = "default_adv_scheme")]
    pub scheme: String, // "centered_flux_matlab" | "upwind_first"
}

fn default_adv_scheme() -> String {
    "centered_flux_matlab".to_string()
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BottomFrictionConfig {
    pub scheme: String, // "none" | "linear" | "loglaw_matlab"
    #[serde(default)]
    pub linear_drag_r: f64,
    #[serde(default = "default_lb")]
    pub roughness_lb: f64,
    #[serde(default = "default_karman")]
    pub karman: f64,
}

fn default_lb() -> f64 {
    0.01
}
fn default_karman() -> f64 {
    0.4
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WindConfig {
    pub enabled: bool,
    #[serde(default = "default_wind_scheme")]
    pub scheme: String, // "matlab_piecewise" | "constant_cd"
    #[serde(default)]
    pub u_wind: f64,
    #[serde(default)]
    pub v_wind: f64,
    #[serde(default = "default_rho_air")]
    pub rho_air: f64,
}

fn default_wind_scheme() -> String {
    "matlab_piecewise".to_string()
}
fn default_rho_air() -> f64 {
    1.225
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BoundaryConditionsConfig {
    #[serde(default = "default_ob_numerics")]
    pub open_boundary_numerics: String, // "matlab" | "legacy"
    #[serde(default = "default_true")]
    pub noslip_walls: bool,
    pub sides: BoundarySidesConfig,
}

fn default_ob_numerics() -> String {
    "matlab".to_string()
}
fn default_true() -> bool {
    true
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BoundarySidesConfig {
    pub north: SideBoundaryConfig,
    pub south: SideBoundaryConfig,
    pub east: SideBoundaryConfig,
    pub west: SideBoundaryConfig,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SideBoundaryConfig {
    pub kind: String, // "closed_noslip" | "closed_freeslip" | "radiative" | "flather" | "neumann"
    #[serde(default)]
    pub tangential_radiation: bool,
    #[serde(default)]
    pub sponge: SpongeConfig,
    #[serde(default)]
    pub external_eta: ExternalEtaConfig,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SpongeConfig {
    pub enabled: bool,
    #[serde(default = "default_sponge_width")]
    pub width_cells: usize,
    #[serde(default = "default_sponge_gamma")]
    pub gamma: f64,
}

fn default_sponge_width() -> usize {
    4
}
fn default_sponge_gamma() -> f64 {
    0.05
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ExternalEtaConfig {
    pub enabled: bool,
    #[serde(default)]
    pub amplitude: f64,
    #[serde(default = "default_period")]
    pub period_sec: f64,
    #[serde(default)]
    pub phase_rad: f64,
}

fn default_period() -> f64 {
    44714.0 // M2 tide ~12.42h
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct WettingDryingConfig {
    pub enabled: bool,
    #[serde(default = "default_h_dry")]
    pub h_dry: f64,
    #[serde(default = "default_h_min")]
    pub h_min: f64,
    #[serde(default = "default_drag_ramp")]
    pub drag_ramp_depth: f64,
}

fn default_h_dry() -> f64 {
    0.05
}
fn default_h_min() -> f64 {
    1.0e-4
}
fn default_drag_ramp() -> f64 {
    0.25
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct BathymetryConfig {
    pub preset: String,
    #[serde(default)]
    pub params: HashMap<String, f64>,
    #[serde(default)]
    pub custom_depth: Option<Vec<f64>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct InitialElevationConfig {
    pub preset: String,
    #[serde(default)]
    pub params: HashMap<String, f64>,
    #[serde(default)]
    pub custom_eta: Option<Vec<f64>>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct InitialVelocityConfig {
    pub preset: String,
    #[serde(default)]
    pub params: HashMap<String, f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct TracerConfig {
    pub enabled: bool,
    #[serde(default)]
    pub diffusivity_k: f64,
    #[serde(default = "default_tracer_preset")]
    pub init_preset: String,
    #[serde(default)]
    pub params: HashMap<String, f64>,
    #[serde(default)]
    pub custom_tracer: Option<Vec<f64>>,
    /// When `true`, uses legacy MATLAB adaptive `dttr` (1..=1000 * dt) + cumulative `(u_avg, v_avg)`
    /// for bit-exact `T-FT` Octave parity. Defaults to `false` (smooth conservative per-`dt` stepping
    /// with instantaneous velocities) so live interactive runs continuously transport and mix dye.
    #[serde(default)]
    pub adaptive_dttr: bool,
    /// Interactive per-`dt` tracer advection scheme: `"tvd_mc"` (2nd-order MUSCL-TVD with
    /// Monotonized Central limiter + SSP-RK2, default) or `"upwind_first"` (legacy 1st-order upwind).
    #[serde(default = "default_tracer_adv_scheme")]
    pub advection_scheme: String,
}

fn default_tracer_preset() -> String {
    "cylinder".to_string()
}

fn default_tracer_adv_scheme() -> String {
    "tvd_mc".to_string()
}

/// Wave 7 (Epic E7.0): Cohesive sediment transport (Krone deposition + Partheniades erosion)
/// and benthic–pelagic coupling (`ModuleInterfaceSedimentWater` / `ModuleSedimentQuality` parity).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct SedimentConfig {
    #[serde(default)]
    pub enabled: bool,
    #[serde(default = "default_true_flag")]
    pub transport_enabled: bool,
    #[serde(default = "default_sed_diff")]
    pub diffusivity_k: f64,
    #[serde(default = "default_tracer_adv_scheme")]
    pub advection_scheme: String,
    /// Base settling velocity `w_s0` [m/s] (positive downward; default 0.0005 m/s = 0.5 mm/s).
    #[serde(default = "default_ws0")]
    pub settling_velocity_ms: f64,
    /// Optional flocculation factor `k_f` [m^3/kg] (0 disables flocculation).
    #[serde(default)]
    pub flocculation_kf: f64,
    /// Optional hindered-settling factor `k_h` [(m^3/kg)^2] (0 disables hindered settling).
    #[serde(default)]
    pub hindered_kh: f64,
    /// Krone critical shear stress for deposition `tau_cd` [Pa] (default 0.10 Pa).
    #[serde(default = "default_tau_cd")]
    pub critical_deposition_pa: f64,
    /// Partheniades critical shear stress for erosion `tau_ce` [Pa] (default 0.25 Pa).
    #[serde(default = "default_tau_ce")]
    pub critical_erosion_pa: f64,
    /// Partheniades erosion rate constant `M_e` [kg/(m^2*s)] (default 1.0e-4).
    #[serde(default = "default_erosion_rate")]
    pub erosion_rate_kg_m2_s: f64,
    /// Optional constant bottom drag coefficient `C_d` override for `tau_b = rho0 * Cd * |u|^2`.
    /// When `None`, uses SHEL log-law roughness `roughness_lb` / `karman`.
    #[serde(default)]
    pub drag_cd_override: Option<f64>,
    /// Initial uniform suspended cohesive sediment concentration [kg/m^3] (= g/L).
    #[serde(default = "default_init_spm")]
    pub initial_spm_kg_m3: f64,
    /// Initial uniform erodible bed sediment mass [kg/m^2].
    #[serde(default = "default_init_bed_mass")]
    pub initial_bed_mass_kg_m2: f64,
    #[serde(default)]
    pub custom_spm: Option<Vec<f64>>,
    #[serde(default)]
    pub custom_bed_mass: Option<Vec<f64>>,
    /// Couple local SPM turbidity + benthic SOD / NH4 / PO4 fluxes into `WaterQualityState`.
    #[serde(default = "default_true_flag")]
    pub benthic_coupling: bool,
    /// Reference benthic sediment oxygen demand at 20°C [g O2/(m^2*day)].
    #[serde(default = "default_sod20")]
    pub benthic_sod_20_g_m2_day: f64,
    #[serde(default = "default_sod_theta")]
    pub benthic_sod_theta: f64,
    #[serde(default = "default_sod_o2_ks")]
    pub benthic_sod_o2_ks: f64,
    /// Benthic NH4 regeneration flux at 20°C [g N/(m^2*day)].
    #[serde(default = "default_benthic_nh4")]
    pub benthic_nh4_flux_g_m2_day: f64,
    /// Benthic PO4 regeneration flux at 20°C (oxic) [g P/(m^2*day)].
    #[serde(default = "default_benthic_po4")]
    pub benthic_po4_flux_g_m2_day: f64,
    /// Multiplier for anaerobic benthic PO4 release under hypoxia (`DO < Ks`).
    #[serde(default = "default_anoxic_po4_mult")]
    pub benthic_anoxic_po4_mult: f64,
}

impl Default for SedimentConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            transport_enabled: true,
            diffusivity_k: default_sed_diff(),
            advection_scheme: default_tracer_adv_scheme(),
            settling_velocity_ms: default_ws0(),
            flocculation_kf: 0.0,
            hindered_kh: 0.0,
            critical_deposition_pa: default_tau_cd(),
            critical_erosion_pa: default_tau_ce(),
            erosion_rate_kg_m2_s: default_erosion_rate(),
            drag_cd_override: None,
            initial_spm_kg_m3: default_init_spm(),
            initial_bed_mass_kg_m2: default_init_bed_mass(),
            custom_spm: None,
            custom_bed_mass: None,
            benthic_coupling: true,
            benthic_sod_20_g_m2_day: default_sod20(),
            benthic_sod_theta: default_sod_theta(),
            benthic_sod_o2_ks: default_sod_o2_ks(),
            benthic_nh4_flux_g_m2_day: default_benthic_nh4(),
            benthic_po4_flux_g_m2_day: default_benthic_po4(),
            benthic_anoxic_po4_mult: default_anoxic_po4_mult(),
        }
    }
}

fn default_true_flag() -> bool {
    true
}
fn default_sed_diff() -> f64 {
    5.0
}
fn default_ws0() -> f64 {
    5.0e-4
}
fn default_tau_cd() -> f64 {
    0.10
}
fn default_tau_ce() -> f64 {
    0.25
}
fn default_erosion_rate() -> f64 {
    1.0e-4
}
fn default_init_spm() -> f64 {
    0.02
}
fn default_init_bed_mass() -> f64 {
    5.0
}
fn default_sod20() -> f64 {
    1.2
}
fn default_sod_theta() -> f64 {
    1.065
}
fn default_sod_o2_ks() -> f64 {
    1.0
}
fn default_benthic_nh4() -> f64 {
    0.05
}
fn default_benthic_po4() -> f64 {
    0.006
}
fn default_anoxic_po4_mult() -> f64 {
    4.0
}

/// Wave 7 (Epic E7.0): MOHID `ModuleOil_0D` weathering parameters (evaporation, Mackay emulsification, dispersion).
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct OilWeatheringConfig {
    #[serde(default)]
    pub enabled: bool,
    /// Maximum evaporable volatile fraction `F_max` in `[0, 1]` (e.g., 0.35 for medium crude).
    #[serde(default = "default_oil_fmax")]
    pub evap_max_frac: f64,
    /// Base evaporation rate constant `k_evap` [1/day] at 20°C and 5 m/s wind.
    #[serde(default = "default_oil_kevap")]
    pub evap_rate_day: f64,
    /// Reference water temperature [°C] for oil weathering (overridden by WQ temperature if active).
    #[serde(default = "default_oil_temp")]
    pub temperature_c: f64,
    /// Enable Mackay (1980) water-in-oil emulsification (`Y_w -> Y_max`).
    #[serde(default = "default_true_flag")]
    pub emulsification_enabled: bool,
    /// Maximum mousse water content `Y_max` in `[0, 0.9]` (default 0.75).
    #[serde(default = "default_oil_ymax")]
    pub max_water_content: f64,
    /// Mackay emulsification rate constant `K_em` [s^-1 * (m/s)^-2] (default 2.0e-6).
    #[serde(default = "default_oil_kem")]
    pub emulsification_k: f64,
    /// Natural wind-wave entrainment dispersion rate at reference wind `W_ref = 10 m/s` [1/day].
    #[serde(default = "default_oil_disp")]
    pub dispersion_rate_day: f64,
}

impl Default for OilWeatheringConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            evap_max_frac: default_oil_fmax(),
            evap_rate_day: default_oil_kevap(),
            temperature_c: default_oil_temp(),
            emulsification_enabled: true,
            max_water_content: default_oil_ymax(),
            emulsification_k: default_oil_kem(),
            dispersion_rate_day: default_oil_disp(),
        }
    }
}

fn default_oil_fmax() -> f64 {
    0.35
}
fn default_oil_kevap() -> f64 {
    1.2
}
fn default_oil_temp() -> f64 {
    18.0
}
fn default_oil_ymax() -> f64 {
    0.75
}
fn default_oil_kem() -> f64 {
    2.0e-6
}
fn default_oil_disp() -> f64 {
    0.15
}

/// Wave 7 (Epic E7.0): `MOHID-Lagrangian` extensions on top of `DrifterEnsemble`.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct LagrangianConfig {
    #[serde(default)]
    pub enabled: bool,
    /// Horizontal turbulent diffusivity `K_h` [m^2/s] for Gaussian random walk (`<dx^2> = 2 Kh t`).
    #[serde(default)]
    pub kh_m2_s: f64,
    /// Vertical turbulent diffusivity `K_v` [m^2/s] for 3D column random walk (`z in [-H, 0]`).
    #[serde(default)]
    pub kv_m2_s: f64,
    /// Particle vertical buoyancy/settling velocity `w_b` [m/s] (positive upward toward surface, negative sinking).
    #[serde(default)]
    pub buoyancy_ws_ms: f64,
    /// Surface windage / leeway coefficient `alpha_w` (e.g., 0.03 = 3% of 10m wind).
    #[serde(default)]
    pub windage: f64,
    /// Fallback wind `(u, v)` [m/s] if no atmosphere series or global wind forcing is enabled.
    #[serde(default)]
    pub wind_u_ms: f64,
    #[serde(default)]
    pub wind_v_ms: f64,
    /// Enable coastal stranding (beaching) when a particle collides with land/dry cells.
    #[serde(default)]
    pub beaching_enabled: bool,
    /// Probability `[0, 1]` of beaching upon shoreline contact (default 1.0).
    #[serde(default = "default_beach_prob")]
    pub beaching_prob: f64,
    /// Probability `[0, 1]` per step of resuspending when shoreline cell re-inundates or wave agitation occurs.
    #[serde(default)]
    pub resuspension_prob: f64,
    /// First-order mass/concentration decay rate `k_decay` [1/day] (`ln(10) / T90_days`).
    #[serde(default)]
    pub decay_rate_day: f64,
    /// Initial mass per particle [kg] (default 1.0).
    #[serde(default = "default_particle_mass")]
    pub initial_mass_kg: f64,
    /// Initial depth below free surface `z0 <= 0` [m] (default 0.0 = surface).
    #[serde(default)]
    pub initial_z_m: f64,
    /// Deterministic PRNG seed for reproducible random-walk ensembles.
    #[serde(default = "default_rng_seed")]
    pub random_seed: u64,
    /// Optional MOHID `ModuleOil_0D` oil weathering sub-model.
    #[serde(default)]
    pub oil: Option<OilWeatheringConfig>,
}

impl Default for LagrangianConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            kh_m2_s: 0.0,
            kv_m2_s: 0.0,
            buoyancy_ws_ms: 0.0,
            windage: 0.0,
            wind_u_ms: 0.0,
            wind_v_ms: 0.0,
            beaching_enabled: false,
            beaching_prob: default_beach_prob(),
            resuspension_prob: 0.0,
            decay_rate_day: 0.0,
            initial_mass_kg: default_particle_mass(),
            initial_z_m: 0.0,
            random_seed: default_rng_seed(),
            oil: None,
        }
    }
}

fn default_beach_prob() -> f64 {
    1.0
}
fn default_particle_mass() -> f64 {
    1.0
}
fn default_rng_seed() -> u64 {
    0x5EED_CAFE_2026_0007
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ScalarTelemetry {
    pub step: u64,
    pub time: f64,
    pub volume: f64,
    pub total_volume: f64,
    pub kinetic_energy: f64,
    pub potential_energy: f64,
    pub total_energy: f64,
    pub enstrophy: f64,
    pub sq_strain: f64,
    pub okubo_weiss: f64,
    pub momentum_u: f64,
    pub momentum_v: f64,
    pub max_eta: f64,
    pub min_eta: f64,
    pub max_speed: f64,
    pub cfl: f64,
    pub wet_cell_fraction: f64,
    pub tracer_mass: f64,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct ProbeSample {
    pub time: f64,
    pub eta: f64,
    pub h: f64,
    pub u: f64,
    pub v: f64,
    pub speed: f64,
    pub pv: f64,
    pub tracer: f64,
    pub wet: bool,
}

/// Wave 8 (Epic E8.0 — Stage 2): 3D Vertical Coordinate Grid configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct VerticalGridConfig {
    /// `"sigma"` (terrain-following, default), `"cartesian"` (Z-level), or `"sigma_top"` (hybrid).
    #[serde(default = "default_vgrid_kind")]
    pub kind: String,
    /// Reference domain depth [m] used for Cartesian layer thickness scaling.
    #[serde(default = "default_vgrid_depth")]
    pub domain_depth_m: f64,
    /// Explicit layer thicknesses [m] (cartesian) or fractions (sigma), bottom-to-top.
    /// If empty, generates `nz` uniform layers.
    #[serde(default)]
    pub layers: Vec<f64>,
    /// Fallback uniform layer count when `layers` is empty (default 10).
    #[serde(default = "default_vgrid_nz")]
    pub nz: usize,
    /// Skip below-seabed rock layers in CSR active-water packing (default true).
    #[serde(default = "default_true_flag")]
    pub remove_land_bottom_layers: bool,
}

impl Default for VerticalGridConfig {
    fn default() -> Self {
        Self {
            kind: default_vgrid_kind(),
            domain_depth_m: default_vgrid_depth(),
            layers: Vec::new(),
            nz: default_vgrid_nz(),
            remove_land_bottom_layers: true,
        }
    }
}

fn default_vgrid_kind() -> String {
    "sigma".to_string()
}
fn default_vgrid_depth() -> f64 {
    100.0
}
fn default_vgrid_nz() -> usize {
    10
}

/// Wave 8 (Epic E8.0 — Stage 2): 3D Vertical Turbulence & Mixing Closure configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct VerticalMixingConfig {
    /// `"constant"`, `"pacanowski_philander"`, `"gotm_keps"`, or `"gotm_my25"`.
    #[serde(default = "default_vmix_scheme")]
    pub scheme: String,
    /// Background vertical eddy viscosity `nu_v0` [m^2/s] (default 1e-4).
    #[serde(default = "default_nu_v0")]
    pub nu_v0: f64,
    /// Maximum vertical eddy viscosity `nu_v_max` [m^2/s] (default 5e-2).
    #[serde(default = "default_nu_v_max")]
    pub nu_v_max: f64,
    /// Background vertical scalar diffusivity `kv_bg` [m^2/s] (default 1e-5).
    #[serde(default = "default_kv_bg")]
    pub kv_bg: f64,
    /// Use unconditional 1D `f64` Thomas implicit vertical diffusion (default true).
    #[serde(default = "default_true_flag")]
    pub implicit_thomas_vertical: bool,
}

impl Default for VerticalMixingConfig {
    fn default() -> Self {
        Self {
            scheme: default_vmix_scheme(),
            nu_v0: default_nu_v0(),
            nu_v_max: default_nu_v_max(),
            kv_bg: default_kv_bg(),
            implicit_thomas_vertical: true,
        }
    }
}

fn default_vmix_scheme() -> String {
    "pacanowski_philander".to_string()
}
fn default_nu_v0() -> f64 {
    1.0e-4
}
fn default_nu_v_max() -> f64 {
    5.0e-2
}
fn default_kv_bg() -> f64 {
    1.0e-5
}

/// Wave 8 (Epic E8.0 — Stage 2): 3D Baroclinic Temperature/Salinity & EOS configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Baroclinic3DConfig {
    #[serde(default)]
    pub enabled: bool,
    /// Equation of state: `"unesco_1983"` (default) or `"teos10"`.
    #[serde(default = "default_eos_kind")]
    pub eos: String,
    /// 3D initial condition preset: `"stratified_linear"` (default), `"ows_papa"`,
    /// `"verzicco_cylinder"` (Verzicco/Lalli/Campana 1997), or `"mahdinia_gaussian"` (Mahdinia et al. 2017).
    #[serde(default = "default_init_3d_preset")]
    pub initial_3d_preset: String,
    /// Optional bulk COARE surface heat flux exchange (default false).
    #[serde(default)]
    pub coare_heat_flux: bool,
    /// Net non-solar surface heat flux `Q_net` [W/m^2] (positive warms surface, negative cools/convects).
    #[serde(default)]
    pub surface_heat_flux_w_m2: f64,
    /// Penetrating solar shortwave irradiance `I_0` [W/m^2] (Jerlov Type I exponential absorption).
    #[serde(default)]
    pub solar_irradiance_w_m2: f64,
    /// Reference/initial mean temperature [°C] (default 15.0).
    #[serde(default = "default_init_temp_3d")]
    pub initial_temp_c: f64,
    /// Reference/initial mean salinity [psu] (default 35.0).
    #[serde(default = "default_init_salt_3d")]
    pub initial_salt_psu: f64,
    /// Surface-minus-bottom vertical stratification ΔT [°C] (positive = stable warm surface).
    #[serde(default)]
    pub temp_strat_delta_c: f64,
    /// Surface-minus-bottom vertical stratification ΔS [psu] (negative = stable fresh surface).
    #[serde(default)]
    pub salt_strat_delta_psu: f64,
    /// Optional horizontal x-gradient dT/dx [°C/m] for baroclinic front/lock-exchange initialization.
    #[serde(default)]
    pub temp_x_grad_c_per_m: f64,
    /// Optional horizontal x-gradient dS/dx [psu/m].
    #[serde(default)]
    pub salt_x_grad_psu_per_m: f64,
    /// Optional horizontal 3D scalar eddy diffusivity [m^2/s].
    #[serde(default)]
    pub horizontal_diffusivity_k: f64,
    /// Enable 3D horizontal+vertical advection of T and S (default true).
    #[serde(default = "default_true_flag")]
    pub advection_enabled: bool,
    /// OWS Papa pycnocline center depth below surface [m] (default 35 m).
    #[serde(default = "default_pycno_depth")]
    pub pycnocline_depth_m: f64,
    /// OWS Papa pycnocline transition width [m] (default 15 m).
    #[serde(default = "default_pycno_width")]
    pub pycnocline_width_m: f64,
    /// 3D vortex horizontal radius `R0` / `L` [m] (Verzicco 1997 / Mahdinia 2017).
    #[serde(default = "default_vortex_radius")]
    pub vortex_radius_m: f64,
    /// 3D vortex thickness `h0` (Verzicco cylinder) or full vertical scale `2*Hv` (Mahdinia Gaussian) [m].
    #[serde(default = "default_vortex_thickness")]
    pub vortex_thickness_m: f64,
    /// Vertical center depth `z_c` (< 0, or 0 for auto mid-depth `-0.5*H`) for Mahdinia 3D Gaussian vortex [m].
    #[serde(default)]
    pub vortex_z_center_m: f64,
    /// Buoyant temperature anomaly ΔT [°C] for Verzicco (1997) cylinder release (default +3.0 °C).
    #[serde(default = "default_vortex_dt")]
    pub vortex_delta_t_c: f64,
    /// Peak azimuthal swirl speed `V_max` [m/s] for Mahdinia (2017) balanced 3D Gaussian vortex (default 0.25 m/s).
    #[serde(default = "default_vortex_vmax")]
    pub vortex_peak_speed_ms: f64,
    /// Optional azimuthal perturbation wavenumber `m` (e.g. `2` or `3`) for baroclinic vortex instability.
    #[serde(default)]
    pub perturb_mode: u32,
    /// Optional dimensionless azimuthal perturbation amplitude `epsilon` (e.g. `0.05`).
    #[serde(default)]
    pub perturb_amp: f64,
}

impl Default for Baroclinic3DConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            eos: default_eos_kind(),
            initial_3d_preset: default_init_3d_preset(),
            coare_heat_flux: false,
            surface_heat_flux_w_m2: 0.0,
            solar_irradiance_w_m2: 0.0,
            initial_temp_c: default_init_temp_3d(),
            initial_salt_psu: default_init_salt_3d(),
            temp_strat_delta_c: 0.0,
            salt_strat_delta_psu: 0.0,
            temp_x_grad_c_per_m: 0.0,
            salt_x_grad_psu_per_m: 0.0,
            horizontal_diffusivity_k: 0.0,
            advection_enabled: true,
            pycnocline_depth_m: default_pycno_depth(),
            pycnocline_width_m: default_pycno_width(),
            vortex_radius_m: default_vortex_radius(),
            vortex_thickness_m: default_vortex_thickness(),
            vortex_z_center_m: 0.0,
            vortex_delta_t_c: default_vortex_dt(),
            vortex_peak_speed_ms: default_vortex_vmax(),
            perturb_mode: 0,
            perturb_amp: 0.0,
        }
    }
}

fn default_eos_kind() -> String {
    "unesco_1983".to_string()
}
fn default_init_3d_preset() -> String {
    "stratified_linear".to_string()
}
fn default_init_temp_3d() -> f64 {
    15.0
}
fn default_init_salt_3d() -> f64 {
    35.0
}
fn default_pycno_depth() -> f64 {
    35.0
}
fn default_pycno_width() -> f64 {
    15.0
}
fn default_vortex_radius() -> f64 {
    8000.0
}
fn default_vortex_thickness() -> f64 {
    40.0
}
fn default_vortex_dt() -> f64 {
    3.0
}
fn default_vortex_vmax() -> f64 {
    0.25
}

/// Wave 8 (Epic E8.0 — Stage 2): Full 3D Hydrostatic, CSR Active-Water Packing & Mixed-Precision Engine.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct Stage2Config {
    #[serde(default)]
    pub enabled: bool,
    /// `"mixed_f64_f32"` (default: 2x less 3D RAM, exact f64 conservation/Thomas) or `"strict_f64"`.
    #[serde(default = "default_stage2_precision")]
    pub precision_mode: String,
    /// Track 3 precision-cure ablation mode for `mixed_f64_f32`:
    /// `"none"` (M0: v5.4 baseline), `"sr_only"` (unbiased PCG32 stochastic rounding),
    /// `"bg_split"` (M1: 1D vertical background-profile splitting T_0(z), S_0(z), rho_0(z)),
    /// or `"bg_split_sr"` (M2/M3: vertical splitting + stochastic rounding).
    #[serde(default = "default_precision_cure_mode")]
    pub precision_cure_mode: String,
    /// Pack active water columns in CSR column-first order skipping land/rock (default true).
    #[serde(default = "default_true_flag")]
    pub csr_active_water_packing: bool,
    #[serde(default)]
    pub vertical_grid: VerticalGridConfig,
    #[serde(default)]
    pub vertical_mixing: VerticalMixingConfig,
    #[serde(default, rename = "baroclinic3D", alias = "baroclinic3d")]
    pub baroclinic_3d: Option<Baroclinic3DConfig>,
    /// Couple depth-averaged 3D velocity to 2D barotropic mode via exact transport projection (default true).
    /// Set false for pure 1D water-column benchmarks (e.g. open-ocean Ekman spiral).
    #[serde(default = "default_true_flag")]
    pub barotropic_coupling: bool,
    /// Optional horizontal 3D momentum viscosity [m^2/s] (default 0.0).
    #[serde(default)]
    pub horizontal_viscosity_nu: f64,
    /// Enable 3D horizontal momentum advection (default false for clean linear Ekman/diffusion parity).
    #[serde(default)]
    pub momentum_advection_3d: bool,
    /// Beckers Vandermonde 3D advection spatial order (`1` = Upwind, `2` = MUSCL-TVD MC,
    /// `3` = Unlimited U3 momentum + Koren/DST3FL tracer [default], `5` = Unlimited U5 momentum + MP5 tracer),
    /// integrated via unsplit 3D Shu-Osher SSP-RK3.
    #[serde(default = "default_advection_order_3d")]
    pub advection_order_3d: u8,
    /// C-grid 3D Coriolis horizontal interpolation order (`2` = bilinear skew-symmetric [default],
    /// `4` = 4th-order Kronecker skew-symmetric `[-1/16, 9/16, 9/16, -1/16]` in interior).
    #[serde(default = "default_coriolis_order_3d")]
    pub coriolis_order_3d: u8,
    /// Opt-in Full 3D/2DV Non-Hydrostatic Fractional-Step Solver (Marshall et al. 1997 pressure split:
    /// prognostic vertical momentum `w*` + Line-PCG 3D Poisson pressure projection `q` enforcing exact
    /// 3D incompressibility `div_3d(u) = 0`). Zero overhead when `false` (default).
    #[serde(default)]
    pub non_hydrostatic: bool,
    /// Shchepetkin & McWilliams (2003) 4th-order monotone harmonic-mean Hermite cubic-spline
    /// Density-Jacobian baroclinic pressure gradient (`true` by default; eliminates quadratic/cubic
    /// Haney sigma-slope hydrostatic consistency errors).
    #[serde(default = "default_true_flag")]
    pub cubic_spline_pg: bool,
}

impl Default for Stage2Config {
    fn default() -> Self {
        Self {
            enabled: false,
            precision_mode: default_stage2_precision(),
            precision_cure_mode: default_precision_cure_mode(),
            csr_active_water_packing: true,
            vertical_grid: VerticalGridConfig::default(),
            vertical_mixing: VerticalMixingConfig::default(),
            baroclinic_3d: None,
            barotropic_coupling: true,
            horizontal_viscosity_nu: 0.0,
            momentum_advection_3d: false,
            advection_order_3d: default_advection_order_3d(),
            coriolis_order_3d: default_coriolis_order_3d(),
            non_hydrostatic: false,
            cubic_spline_pg: true,
        }
    }
}

fn default_stage2_precision() -> String {
    "mixed_f64_f32".to_string()
}

fn default_precision_cure_mode() -> String {
    "none".to_string()
}

fn default_advection_order_3d() -> u8 {
    3
}

fn default_coriolis_order_3d() -> u8 {
    2
}

/// v5.0 (CONTRACTS_V4): Planetary Spherical Cubed-Sphere GFD configuration.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(rename_all = "camelCase")]
pub struct PlanetaryConfig {
    #[serde(default)]
    pub enabled: bool,
    /// Cells per cubed-sphere face edge (`total_cells = 6 * nc * nc`). Default: 24.
    #[serde(default = "default_planetary_nc")]
    pub nc: usize,
    /// Preset kind: `"williamson_2" | "williamson_5" | "williamson_6" | "galewsky_jet" | "earth_m2_tides" | "jupiter_jets" | "tidally_locked"`.
    #[serde(default = "default_planetary_preset")]
    pub preset: String,
    /// Planetary radius `R` [m] (Earth = 6.37122e6).
    #[serde(default = "default_planetary_radius")]
    pub radius_m: f64,
    /// Planetary angular rotation rate `Omega` [rad/s] (Earth = 7.29212e-5).
    #[serde(default = "default_planetary_omega")]
    pub omega_rad_s: f64,
    /// Gravitational acceleration `g` [m/s^2] (Earth = 9.80616).
    #[serde(default = "default_planetary_gravity")]
    pub gravity_ms2: f64,
    /// Mean reference fluid depth `H0` [m].
    #[serde(default = "default_planetary_depth")]
    pub mean_depth_m: f64,
    /// Rotation-axis tilt angle `alpha` [deg] for Williamson #2 (default: 45 deg across cube corners).
    #[serde(default = "default_planetary_tilt")]
    pub tilt_alpha_deg: f64,
    /// Linear Rayleigh drag rate [1/s] (0 = inviscid).
    #[serde(default)]
    pub rayleigh_drag_s1: f64,
    /// Quadratic bottom drag coefficient `Cd` (used for global ocean tides).
    #[serde(default)]
    pub quadratic_drag_cd: f64,
    /// Dimensionless 4th-order hyperdiffusion coefficient (typically 0.01..0.06).
    #[serde(default = "default_planetary_hyperdiff")]
    pub hyperdiff_coeff: f64,
    /// Newtonian radiative relaxation timescale `tau_rad` [s] (`0` = disabled).
    #[serde(default)]
    pub rad_relax_tau_s: f64,
    /// Day-night equilibrium height contrast [m] for tidally locked exoplanet.
    #[serde(default)]
    pub day_night_delta_h_m: f64,
    /// Enable embedded Earth continental mask & global ocean bathymetry.
    #[serde(default)]
    pub use_earth_continents: bool,
    /// Enable astronomical M2 lunar equilibrium tidal potential.
    #[serde(default)]
    pub enable_m2_tides: bool,
    // ---- Phase 2 (v5.1): 3D Baroclinic Planetary Primitive Equations (`6 x nc x nc x nz`) ----
    /// Number of vertical levels (`0` or `1` = Phase 1 2D spherical SWE; `>= 2` = Phase 2 3D Baroclinic GCM).
    #[serde(default)]
    pub nz: usize,
    /// 3D baroclinic fluid regime: `"atmosphere_sigma"` (Held-Suarez / Exoplanet GCM) or `"ocean_boussinesq"` (Global OGCM).
    #[serde(default)]
    pub baroclinic_mode: String,
    /// Surface reference pressure `p0` [Pa] for atmospheric sigma-coordinate GCM (default 1e5 Pa).
    #[serde(default = "default_planetary_p0")]
    pub ref_pressure_pa: f64,
    /// Gas constant `R_d` [J/(kg·K)] (Earth dry air = 287.05).
    #[serde(default = "default_planetary_rd")]
    pub gas_constant_rd: f64,
    /// Specific heat `c_p` [J/(kg·K)] (Earth dry air = 1004.5).
    #[serde(default = "default_planetary_cp")]
    pub specific_heat_cp: f64,
    /// Equator-to-pole equilibrium temperature contrast `Delta T_y` [K] (Held-Suarez = 60 K, Ocean = 28 K).
    #[serde(default = "default_planetary_dty")]
    pub delta_temp_y_k: f64,
    /// Vertical static stability `Delta theta_z` [K] (Held-Suarez = 10 K).
    #[serde(default = "default_planetary_dtz")]
    pub delta_theta_z_k: f64,
    /// Peak zonal wind stress amplitude [Pa] for Global Ocean OGCM (default 0.12 Pa).
    #[serde(default = "default_planetary_tau_wind")]
    pub wind_stress_pa: f64,
    // ---- Phase 3 (v5.2): Planetary Climate Feedbacks (Moisture + Sea Ice / Snowball Earth) ----
    /// Enable prognostic 3D specific humidity `q`, Clausius-Clapeyron condensation & latent heating.
    #[serde(default)]
    pub enable_moisture: bool,
    /// Enable dynamic-thermodynamic sea ice & Budyko-Sellers ice-albedo radiative feedback.
    #[serde(default)]
    pub enable_sea_ice: bool,
    /// Relative solar constant multiplier `S / S_earth` (default `1.0`; `< 0.90` triggers Snowball Earth).
    #[serde(default = "default_solar_multiplier")]
    pub solar_multiplier: f64,
    /// Semi-implicit free-surface barotropic Helmholtz solver for 3D Ocean Boussinesq OGCM
    /// (MITgcm / Marshall et al. 1997 off-centered Crank-Nicolson `theta = 0.6` solved via
    /// cubed-sphere PCG). Unconditionally stable for external gravity waves, enabling 4x-8x
    /// larger timesteps (`true` by default for `ocean_boussinesq`).
    #[serde(default = "default_true_flag")]
    pub semi_implicit_barotropic: bool,
}

impl Default for PlanetaryConfig {
    fn default() -> Self {
        Self {
            enabled: false,
            nc: default_planetary_nc(),
            preset: default_planetary_preset(),
            radius_m: default_planetary_radius(),
            omega_rad_s: default_planetary_omega(),
            gravity_ms2: default_planetary_gravity(),
            mean_depth_m: default_planetary_depth(),
            tilt_alpha_deg: default_planetary_tilt(),
            rayleigh_drag_s1: 0.0,
            quadratic_drag_cd: 0.0,
            hyperdiff_coeff: default_planetary_hyperdiff(),
            rad_relax_tau_s: 0.0,
            day_night_delta_h_m: 0.0,
            use_earth_continents: false,
            enable_m2_tides: false,
            nz: 0,
            baroclinic_mode: String::new(),
            ref_pressure_pa: default_planetary_p0(),
            gas_constant_rd: default_planetary_rd(),
            specific_heat_cp: default_planetary_cp(),
            delta_temp_y_k: default_planetary_dty(),
            delta_theta_z_k: default_planetary_dtz(),
            wind_stress_pa: default_planetary_tau_wind(),
            enable_moisture: false,
            enable_sea_ice: false,
            solar_multiplier: default_solar_multiplier(),
            semi_implicit_barotropic: true,
        }
    }
}

fn default_solar_multiplier() -> f64 {
    1.0
}

fn default_planetary_p0() -> f64 {
    1.0e5
}
fn default_planetary_rd() -> f64 {
    287.05
}
fn default_planetary_cp() -> f64 {
    1004.5
}
fn default_planetary_dty() -> f64 {
    60.0
}
fn default_planetary_dtz() -> f64 {
    10.0
}
fn default_planetary_tau_wind() -> f64 {
    0.12
}

fn default_planetary_nc() -> usize {
    24
}
fn default_planetary_preset() -> String {
    "williamson_2".to_string()
}
fn default_planetary_radius() -> f64 {
    6.371_22e6
}
fn default_planetary_omega() -> f64 {
    7.292_12e-5
}
fn default_planetary_gravity() -> f64 {
    9.806_16
}
fn default_planetary_depth() -> f64 {
    2998.1
}
fn default_planetary_tilt() -> f64 {
    45.0
}
fn default_planetary_hyperdiff() -> f64 {
    0.02
}

impl SideBoundaryConfig {
    /// Returns true if this side is an open boundary (radiative, flather, or neumann).
    pub fn is_open(&self) -> bool {
        matches!(
            self.kind.to_ascii_lowercase().as_str(),
            "radiative"
                | "radiation"
                | "flather"
                | "gwe_flather"
                | "radiative_flather"
                | "neumann"
                | "gwe_neumann"
                | "radiative_neumann"
        )
    }

    pub fn is_freeslip(&self) -> bool {
        matches!(
            self.kind.to_ascii_lowercase().as_str(),
            "closed_freeslip" | "freeslip"
        )
    }
}

impl BoundaryConditionsConfig {
    pub fn side(&self, side: &str) -> &SideBoundaryConfig {
        match side {
            "north" => &self.sides.north,
            "south" => &self.sides.south,
            "east" => &self.sides.east,
            _ => &self.sides.west,
        }
    }

    pub fn any_open(&self) -> bool {
        self.sides.north.is_open()
            || self.sides.south.is_open()
            || self.sides.east.is_open()
            || self.sides.west.is_open()
    }

    pub fn all_open(&self) -> bool {
        self.sides.north.is_open()
            && self.sides.south.is_open()
            && self.sides.east.is_open()
            && self.sides.west.is_open()
    }

    pub fn is_matlab_mode(&self) -> bool {
        self.open_boundary_numerics.eq_ignore_ascii_case("matlab")
    }
}
