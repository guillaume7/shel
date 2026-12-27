/**
 * Model-Agnostic Experiment Setup Contract v1 (`shel-experiment-contract/v1`).
 *
 * Univocally specifies any SHEL numerical experiment across its six canonical modes:
 *   - `1d_column`      : 1D vertical water-column mixing & stratification
 *   - `2d_barotropic`  : 2D depth-integrated shallow-water / barotropic dynamics
 *   - `2.5d_isopycnal` : 2.5D multi-isopycnal layered reduced-gravity / baroclinic dynamics
 *   - `3d_baroclinic`  : 3D hydrostatic or non-hydrostatic Boussinesq baroclinic dynamics
 *   - `2d_planetary`   : 2D spherical cubed-sphere planetary shallow-water dynamics
 *   - `3d_planetary`   : 3D spherical cubed-sphere baroclinic GCM / OGCM dynamics
 *
 * Designed for cross-model reproducibility (ROMS, MOHID, NEMO, MITgcm, MOM6, GOTM) and
 * publication-ready export as Markdown, HTML, LaTeX (`booktabs`), and PDF setup sheets
 * suitable for Zenodo DOI artefacts.
 */

export const EXPERIMENT_CONTRACT_SCHEMA = 'shel-experiment-contract/v1' as const;

export type ExperimentMode =
  | '1d_column'
  | '2d_barotropic'
  | '2.5d_isopycnal'
  | '3d_baroclinic'
  | '2d_planetary'
  | '3d_planetary';

export const ALL_EXPERIMENT_MODES: readonly ExperimentMode[] = [
  '1d_column',
  '2d_barotropic',
  '2.5d_isopycnal',
  '3d_baroclinic',
  '2d_planetary',
  '3d_planetary',
] as const;

export type ExperimentSectionId =
  | 'domain'
  | 'time_numerics'
  | 'physics'
  | 'boundaries_forcing'
  | 'initial_conditions'
  | 'coupled_diagnostics';

export const EXPERIMENT_SECTION_ORDER: readonly ExperimentSectionId[] = [
  'domain',
  'time_numerics',
  'physics',
  'boundaries_forcing',
  'initial_conditions',
  'coupled_diagnostics',
] as const;

export const EXPERIMENT_SECTION_LABELS: Record<ExperimentSectionId, string> = {
  domain: 'Domain & Discretization',
  time_numerics: 'Time Integration & Numerics',
  physics: 'Physical Constants & Dynamics',
  boundaries_forcing: 'Boundary Conditions & Forcing',
  initial_conditions: 'Initial Conditions & Bathymetry',
  coupled_diagnostics: 'Coupled Modules & Diagnostics',
};

export interface ExperimentModeMetadata {
  id: ExperimentMode;
  label: string;
  shortLabel: string;
  dimensionTag: string;
  governingEquations: string;
  governingEquationsLatex: string;
  coordinateSystem: string;
  referenceModels: readonly string[];
}

export const EXPERIMENT_MODE_META: Record<ExperimentMode, ExperimentModeMetadata> = {
  '1d_column': {
    id: '1d_column',
    label: '1D Water Column',
    shortLabel: '1D Column',
    dimensionTag: '1D',
    governingEquations: '1D Vertical Hydrostatic Boussinesq Column (u, v, T, S, k–ε / MY2.5)',
    governingEquationsLatex:
      '\\text{1D Vertical Boussinesq Column } (u, v, T, S, k\\text{--}\\varepsilon)',
    coordinateSystem: 'Vertical σ / z column with Coriolis f-plane',
    referenceModels: ['GOTM', 'ROMS (1D)', 'MOHID (1D)', 'NEMO (C1D)'],
  },
  '2d_barotropic': {
    id: '2d_barotropic',
    label: '2D Barotropic Shallow Water',
    shortLabel: '2D Barotropic',
    dimensionTag: '2D',
    governingEquations: '2D Depth-Integrated Nonlinear Shallow Water Equations (η, u, v, C)',
    governingEquationsLatex:
      '\\text{2D Depth-Integrated Shallow Water Equations } (\\eta, \\mathbf{u}, C)',
    coordinateSystem: 'Cartesian Arakawa C-grid (x, y) on f-plane or β-plane',
    referenceModels: ['ROMS (2D)', 'MOHID (2D)', 'NEMO (2D)', 'TELEMAC-2D'],
  },
  '2.5d_isopycnal': {
    id: '2.5d_isopycnal',
    label: '2.5D Multi-Isopycnal Layers',
    shortLabel: '2.5D Isopycnal',
    dimensionTag: '2.5D',
    governingEquations:
      'Multi-Layer Isopycnal Shallow Water / Reduced-Gravity Equations (h_k, u_k, v_k, ρ_k)',
    governingEquationsLatex:
      '\\text{Multi-Layer Isopycnal SWE } (h_k, \\mathbf{u}_k, \\rho_k),\\; k=1\\ldots N_L',
    coordinateSystem: 'Cartesian Arakawa C-grid (x, y) with N_L stacked isopycnal layers',
    referenceModels: ['MOM6 (isopycnal)', 'MICOM / HYCOM', 'ROMS', 'MOHID'],
  },
  '3d_baroclinic': {
    id: '3d_baroclinic',
    label: '3D Baroclinic Ocean',
    shortLabel: '3D Baroclinic',
    dimensionTag: '3D',
    governingEquations:
      '3D Boussinesq Primitive Equations (Hydrostatic or Non-Hydrostatic) with T, S & EOS',
    governingEquationsLatex:
      '\\text{3D Boussinesq Primitive Equations } (\\mathbf{u}, w, \\eta, T, S, \\rho)',
    coordinateSystem: 'Cartesian Arakawa C-grid (x, y) with σ, z, or hybrid vertical levels',
    referenceModels: ['ROMS', 'MOHID', 'NEMO', 'MITgcm'],
  },
  '2d_planetary': {
    id: '2d_planetary',
    label: '2D Planetary Shallow Water',
    shortLabel: '2D Planetary',
    dimensionTag: '2D-Globe',
    governingEquations: 'Spherical 2D Shallow Water Equations on Gnomonic Cubed-Sphere (h, u, v)',
    governingEquationsLatex:
      '\\text{Spherical 2D Shallow Water Equations on } S^2 \\text{ (Cubed-Sphere)}',
    coordinateSystem: 'Equiangular Gnomonic Cubed-Sphere (6 × N_c × N_c)',
    referenceModels: ['FV3', 'MITgcm (CS)', 'NEMO (ORCA)', 'MPAS'],
  },
  '3d_planetary': {
    id: '3d_planetary',
    label: '3D Planetary Baroclinic GCM / OGCM',
    shortLabel: '3D Planetary',
    dimensionTag: '3D-Globe',
    governingEquations:
      '3D Spherical Hydrostatic Primitive Equations (σ-Atmosphere GCM or Boussinesq Ocean OGCM)',
    governingEquationsLatex:
      '\\text{3D Spherical Primitive Equations } (6 \\times N_c \\times N_c \\times N_z)',
    coordinateSystem: 'Equiangular Gnomonic Cubed-Sphere (6 × N_c × N_c) × N_z vertical levels',
    referenceModels: ['FV3 / GFDL-AM', 'MITgcm (CS-3D)', 'NEMO (Global)', 'CESM / CAM'],
  },
};

export type ExperimentParamValue = string | number | boolean;

export interface ExperimentParameterRow {
  /** Canonical model-agnostic dot-path key (e.g., `physics.coriolis.f0`). */
  key: string;
  /** Logical section for grouped presentation. */
  section: ExperimentSectionId;
  /** Human-readable model-agnostic parameter label. */
  label: string;
  /** Plain/Unicode mathematical symbol (e.g. `f₀`, `Δt`). */
  symbol?: string;
  /** LaTeX math symbol without surrounding `$` (e.g. `f_0`, `\\Delta t`). */
  symbolLatex?: string;
  /** SI units or `'—'` for dimensionless/categorical parameters. */
  units: string;
  /** Canonical typed value for this experiment. */
  value: ExperimentParamValue;
  /** Mode baseline default value. */
  defaultValue: ExperimentParamValue;
  /** Clean display string for value. */
  formattedValue: string;
  /** Clean display string for mode baseline default. */
  formattedDefault: string;
  /** True when `value` matches `defaultValue` within numeric tolerance. */
  isDefault: boolean;
  /** Optional physical/reproducibility note. */
  note?: string;
}

export interface DerivedScaleRow {
  key: string;
  label: string;
  symbol?: string;
  symbolLatex?: string;
  units: string;
  value: string;
}

export interface ModelCrosswalkRow {
  concept: string;
  shel: string;
  roms: string;
  mohid: string;
  nemo: string;
}

export interface ExperimentSetupContract {
  schemaVersion: typeof EXPERIMENT_CONTRACT_SCHEMA;
  /** Deterministic canonical fingerprint over mode + all parameter key/values. */
  fingerprint: string;
  mode: ExperimentMode;
  modeMeta: ExperimentModeMetadata;
  experimentId: string;
  title: string;
  description: string;
  teaches?: string;
  /** True when this contract represents the pure canonical baseline for its mode. */
  isModeBaseline: boolean;
  totalParameters: number;
  modifiedParameters: number;
  parameters: ExperimentParameterRow[];
  derivedScales: DerivedScaleRow[];
  modelCrosswalk: ModelCrosswalkRow[];
  generatedAtIso: string;
}

export type SheetVariant = 'baseline' | 'simplified';
export type SheetFormat = 'markdown' | 'html' | 'latex';

export interface SheetRenderOptions {
  /**
   * `'baseline'` renders the full univocal parameter specification (all parameters + default status).
   * `'simplified'` renders only the non-default parameters relative to the mode baseline.
   */
  variant: SheetVariant;
  /** Include the Derived Physical Scales & Nondimensional Numbers table (default: true). */
  includeDerivedScales?: boolean;
  /** Include the Cross-Model Equivalence table (ROMS / MOHID / NEMO) (default: true for baseline, false for simplified). */
  includeModelCrosswalk?: boolean;
  /** For LaTeX output: wrap in a standalone compilable `\\documentclass{article}` document (default: false). */
  standaloneLatex?: boolean;
  /** Optional title override for paper tables. */
  titleOverride?: string;
}
