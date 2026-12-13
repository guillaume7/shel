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
