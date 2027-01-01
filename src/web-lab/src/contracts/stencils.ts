/**
 * Frozen StencilSpec v1 contract for the 2D Arakawa C-Grid Numerical Method Builder & Stencil Lab.
 */

import type { AdvectionScheme } from './scenario';

export type StencilProperty =
  | 'waterlevel_continuity'
  | 'momentum_u'
  | 'momentum_v'
  | 'tracer';

export type StencilSubTerm =
  | 'full'
  | 'pressure_gradient'
  | 'advection'
  | 'viscosity'
  | 'coriolis'
  | 'forcings'
  | 'upwind_advection'
  | 'diffusion'
  | 'adaptive_dt';

export type TopologyClass = 'inner' | 'closed' | 'open' | 'dry_wet';

export type WallSlipMode = 'noslip' | 'freeslip';
export type OpenBcScheme = 'radiative' | 'flather' | 'neumann' | 'radiatetan' | 'sponge';

/** Bitmask constants for N/E/S/W boundary combinations (0..15). */
export const BOUNDARY_BIT = {
  NONE: 0,
  NORTH: 1,
  EAST: 2,
  SOUTH: 4,
  WEST: 8,
} as const;

export type StaggerGridKind = 'T' | 'U' | 'V' | 'W';
export type TimeLevelTag = 'n-1' | 'n' | 'n+1' | 'avg';

export interface StencilQuery {
  property: StencilProperty;
  subTerm: StencilSubTerm;
  topology: TopologyClass;
  /** Bitmask 0..15 (N=1, E=2, S=4, W=8). Forced to 0 when topology === 'inner'. */
  boundaryMask: number;
  wallSlip: WallSlipMode;
  openBcScheme: OpenBcScheme;
  /** Optional advection scheme for adaptive high-order 1D/2D stencil rendering (defaults to centered_flux_matlab). */
  advectionScheme?: AdvectionScheme;
  /** Optional Coriolis Kronecker order (2 = 2×2 4-pt, 4 = 4×4 16-pt, 6 = 6×6 36-pt). */
  coriolisOrder?: 2 | 4 | 6;
}

export interface StencilNodeRef {
  id: string;
  grid: StaggerGridKind;
  /** Offset in cell units relative to center cell (0,0); half-integers for faces/corners. */
  dx: number;
  dy: number;
  symbol: string;
  indexLabel: string;
  timeLevel: TimeLevelTag;
}

export interface StencilContributor extends StencilNodeRef {
  role: string;
  sign: -1 | 0 | 1;
  weightFormula: string;
  active: boolean;
  maskFactor?: string;
  explanation: string;
}

export interface StencilArrow {
  id: string;
  fromDx: number;
  fromDy: number;
  toDx: number;
  toDy: number;
  label: string;
  active: boolean;
  kind: 'flux' | 'gradient' | 'radiation' | 'coriolis' | 'diffusion';
}

export interface BoundarySegment {
  edge: 'north' | 'east' | 'south' | 'west';
  kind: 'closed_noslip' | 'closed_freeslip' | 'open' | 'dry';
  label: string;
}

export interface EvaluatedStencil {
  query: StencilQuery;
  title: string;
  topologySummary: string;
  targetNode: StencilNodeRef;
  contributors: StencilContributor[];
  arrows: StencilArrow[];
  boundarySegments: BoundarySegment[];
  latexFormula: string;
  pseudocode: string;
  secretRecipeNote?: string;
  lexiconIds: string[];
}
