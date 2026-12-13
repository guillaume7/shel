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
    /// When `true`, solid coastal/island faces (`mask == 0`) apply physical Dirichlet `u_wall = 0`
    /// tangential wall shear stress using the local wet depth `H_wet > 0` instead of zeroing wall
    /// stress. Defaults to `false` for 100% backwards-compatible 2010 MATLAB parity.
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
    /// Passive tracer advection scheme: `"tvd_mc"` (2nd-order MUSCL-TVD with Monotonized Central
    /// limiter + SSP-RK2, default) or `"upwind_first"` (legacy 1st-order upwind).
    #[serde(default = "default_tracer_advection_scheme")]
    pub advection_scheme: String,
}

fn default_tracer_advection_scheme() -> String {
    "tvd_mc".to_string()
}

fn default_tracer_preset() -> String {
    "cylinder".to_string()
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
