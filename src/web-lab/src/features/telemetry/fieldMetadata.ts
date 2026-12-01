import type { FieldKey } from '../../contracts';
import type { ColormapName } from './colormaps';

export interface FieldDescriptor {
  key: FieldKey;
  label: string;
  shortLabel: string;
  symbol: string;
  units: string;
  defaultColormap: ColormapName;
  diverging: boolean;
  lexiconId: string;
  description: string;
}

export const FIELD_DESCRIPTORS: Record<FieldKey, FieldDescriptor> = {
  eta: {
    key: 'eta',
    label: 'Free Surface Elevation (η)',
    shortLabel: 'η',
    symbol: 'η',
    units: 'm',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'var-eta',
    description: 'Sea surface height perturbation above mean reference level.',
  },
  H: {
    key: 'H',
    label: 'Total Water Depth (H)',
    shortLabel: 'H',
    symbol: 'H = d + η',
    units: 'm',
    defaultColormap: 'Viridis',
    diverging: false,
    lexiconId: 'var-H',
    description: 'Total fluid column thickness from seabed to free surface.',
  },
  d: {
    key: 'd',
    label: 'Bathymetry Depth (d)',
    shortLabel: 'd',
    symbol: 'd',
    units: 'm',
    defaultColormap: 'TopoBathy',
    diverging: false,
    lexiconId: 'var-d',
    description: 'Resting bathymetric depth (d > 0 underwater, d < 0 land elevation).',
  },
  speed: {
    key: 'speed',
    label: 'Current Speed (|u|)',
    shortLabel: '|u|',
    symbol: '|u|',
    units: 'm/s',
    defaultColormap: 'Turbo',
    diverging: false,
    lexiconId: 'var-u',
    description: 'Horizontal barotropic velocity magnitude centered on T-cells.',
  },
  u_t: {
    key: 'u_t',
    label: 'Zonal Velocity (u)',
    shortLabel: 'u',
    symbol: 'u',
    units: 'm/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'var-u',
    description: 'Eastward velocity component interpolated to T-cell centers.',
  },
  v_t: {
    key: 'v_t',
    label: 'Meridional Velocity (v)',
    shortLabel: 'v',
    symbol: 'v',
    units: 'm/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'var-v',
    description: 'Northward velocity component interpolated to T-cell centers.',
  },
  curl_t: {
    key: 'curl_t',
    label: 'Relative Vorticity (ζ)',
    shortLabel: 'ζ',
    symbol: 'ζ = ∂v/∂x − ∂u/∂y',
    units: '1/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-curl',
    description: 'Vertical component of relative vorticity centered on T-cells.',
  },
  divergence_t: {
    key: 'divergence_t',
    label: 'Horizontal Divergence (∇·u)',
    shortLabel: '∇·u',
    symbol: '∇·u',
    units: '1/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-divergence',
    description: 'Horizontal velocity divergence ∂u/∂x + ∂v/∂y.',
  },
  strechrate_t: {
    key: 'strechrate_t',
    label: 'Stretching Deformation (sₙ)',
    shortLabel: 'sₙ',
    symbol: '∂u/∂x − ∂v/∂y',
    units: '1/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-strechrate',
    description: 'Normal strain rate tensor component.',
  },
  shearrate_t: {
    key: 'shearrate_t',
    label: 'Shearing Deformation (sₛ)',
    shortLabel: 'sₛ',
    symbol: '∂v/∂x + ∂u/∂y',
    units: '1/s',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-shearrate',
    description: 'Shear strain rate tensor component.',
  },
  okubo_weiss: {
    key: 'okubo_weiss',
    label: 'Okubo–Weiss Parameter (W)',
    shortLabel: 'W',
    symbol: 'sₙ² + sₛ² − ζ²',
    units: '1/s²',
    defaultColormap: 'OkuboWeiss',
    diverging: true,
    lexiconId: 'diag-okubo-weiss',
    description: 'Negative values indicate rotation-dominated eddy cores; positive values indicate strain-dominated filaments.',
  },
  pv_t: {
    key: 'pv_t',
    label: 'Potential Vorticity (q)',
    shortLabel: 'q',
    symbol: '(ζ + f) / H',
    units: '1/(m·s)',
    defaultColormap: 'RdBu',
    diverging: true,
    lexiconId: 'diag-pv',
    description: 'Shallow-water Ertel potential vorticity conserved along inviscid barotropic streamlines.',
  },
  tracer: {
    key: 'tracer',
    label: 'Passive Tracer (C)',
    shortLabel: 'C',
    symbol: 'C',
    units: 'conc',
    defaultColormap: 'Thermal',
    diverging: false,
    lexiconId: 'var-tracer',
    description: 'Advected and diffused passive scalar concentration.',
  },
  wet_mask: {
    key: 'wet_mask',
    label: 'Wet/Dry Cell Mask',
    shortLabel: 'Wet',
    symbol: 'M_wet',
    units: '0/1',
    defaultColormap: 'Viridis',
    diverging: false,
    lexiconId: 'algo-wetting-drying',
    description: 'Dynamic wetting-and-drying mask (1 = wet water cell, 0 = dry bed or land).',
  },
};

export const ALL_FIELD_KEYS: FieldKey[] = [
  'eta',
  'speed',
  'H',
  'd',
  'u_t',
  'v_t',
  'curl_t',
  'divergence_t',
  'strechrate_t',
  'shearrate_t',
  'okubo_weiss',
  'pv_t',
  'tracer',
  'wet_mask',
];

export const SURFACE_3D_FIELD_KEYS: FieldKey[] = [
  'eta',
  'speed',
  'curl_t',
  'pv_t',
  'tracer',
  'okubo_weiss',
  'H',
];

export function formatScientific(value: number, digits = 3): string {
  if (!Number.isFinite(value)) return 'NaN';
  const abs = Math.abs(value);
  if (abs === 0) return '0';
  if (abs >= 1e4 || abs < 1e-2) {
    return value.toExponential(Math.max(1, digits - 1));
  }
  return value.toFixed(Math.max(0, digits - 1));
}

export function formatSimTime(seconds: number): string {
  if (!Number.isFinite(seconds)) return '0 s';
  const abs = Math.abs(seconds);
  if (abs < 120) return `${seconds.toFixed(0)} s`;
  if (abs < 7200) return `${(seconds / 60).toFixed(1)} min`;
  if (abs < 172800) return `${(seconds / 3600).toFixed(2)} hr`;
  return `${(seconds / 86400).toFixed(2)} d`;
}
