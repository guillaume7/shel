/**
 * Conditioning, resampling, georeferencing, and scenario application pipeline
 * for real-world bathymetry imports.
 *
 * Output grids follow SHEL's canonical row-major `(ny, nx)` layout with
 * `j = 0` South -> `j = ny - 1` North, positive `d > 0` for water depth, and
 * `d <= 0` for dry land / upland terrain.
 */

import type { ImportedBathymetryMeta, IntegratorKind, ScenarioConfig } from '../../contracts';
import type { ParsedBathymetryGrid } from './parsers/types';

export const METERS_PER_DEGREE_LAT = 111320;

export interface ConditioningOptions {
  targetNx: number;
  targetNy: number;
  /**
   * Multiply raw parsed values by -1.
   * When omitted, automatically defaults to `grid.detectedConvention === 'elevation_positive_up'`.
   */
  invertSign?: boolean;
  /** Sea-level / datum shift Δz (m). Positive values raise sea level (deepen water). */
  verticalOffsetM: number;
  /** Cells with `d <= landThresholdM` are treated as dry land. */
  landThresholdM: number;
  /** Separable 3x3 Gaussian smoothing passes (`0..=3`). */
  smoothingPasses: number;
  /** When true, preserves negative dry terrain `-z_b`; when false, clamps land to `0`. */
  wettingDryingMode: boolean;
  /** Gravitational acceleration g (m/s^2), default 9.81. */
  gravity?: number;
  /** Active solver integrator for safe CFL dt calculation. */
  integrator?: IntegratorKind;
  /** Fallback dx (m) when source has no spatial spacing or autoComputeGridSpacing is false. */
  fallbackDx?: number;
  /** Fallback dy (m) when source has no spatial spacing or autoComputeGridSpacing is false. */
  fallbackDy?: number;
  /** Whether to derive dx/dy from source georeference/cellsize (default true). */
  autoComputeGridSpacing?: boolean;
}

export interface GeographicBoundsDeg {
  lonMinDeg: number;
  lonMaxDeg: number;
  latMinDeg: number;
  latMaxDeg: number;
}

export interface BathymetryStats {
  minDepthM: number;
  maxDepthM: number;
  minWetDepthM: number;
  wetCount: number;
  dryCount: number;
  wetFraction: number;
  cMaxMs: number;
  suggestedSafeDt: number;
  computedDx: number;
  computedDy: number;
  boundsDeg?: GeographicBoundsDeg;
}

export interface ConditionedBathymetry {
  nx: number;
  ny: number;
  depth: Float64Array;
  stats: BathymetryStats;
  meta: ImportedBathymetryMeta;
  appliedInvertSign: boolean;
}

export interface ApplyBathymetryOptions {
  /** Apply auto-computed physical dx/dy onto `scenario.grid` (default true). */
  applyGridSpacing?: boolean;
  /** Apply CFL-suggested safe timestep onto `scenario.time.dt` (default false). */
  applySafeDt?: boolean;
}

export function shouldInvertByDefault(grid: ParsedBathymetryGrid): boolean {
  return grid.detectedConvention === 'elevation_positive_up';
}

function roundSafeDt(rawDt: number): number {
  if (!Number.isFinite(rawDt) || rawDt <= 0) return 0.1;
  if (rawDt >= 100) return Math.max(1, Math.floor(rawDt / 5) * 5);
  if (rawDt >= 10) return Math.max(1, Math.floor(rawDt));
  if (rawDt >= 1) return Math.max(0.1, Math.floor(rawDt * 10) / 10);
  return Math.max(0.01, Math.floor(rawDt * 100) / 100);
}

function roundGridSpacing(meters: number): number {
  if (!Number.isFinite(meters) || meters <= 0) return 100;
  if (meters < 10) return Math.max(0.5, Math.round(meters * 10) / 10);
  if (meters < 100) return Math.round(meters * 2) / 2;
  return Math.round(meters);
}

/**
 * Corner-preserving bilinear resampler from `(srcW, srcH)` to `(dstW, dstH)`.
 * Safely handles `NaN` / NODATA cells without leaking `NaN` across wet interiors.
 */
export function resampleBilinear(
  src: Float64Array,
  srcW: number,
  srcH: number,
  dstW: number,
  dstH: number
): Float64Array {
  if (srcW < 1 || srcH < 1 || dstW < 1 || dstH < 1) {
    throw new Error('Resample dimensions must all be >= 1.');
  }

  const dst = new Float64Array(dstW * dstH);

  for (let j = 0; j < dstH; j++) {
    const v = dstH === 1 ? (srcH - 1) * 0.5 : (j / (dstH - 1)) * (srcH - 1);
    const j0 = Math.floor(v);
    const j1 = Math.min(srcH - 1, j0 + 1);
    const ty = v - j0;

    for (let i = 0; i < dstW; i++) {
      const u = dstW === 1 ? (srcW - 1) * 0.5 : (i / (dstW - 1)) * (srcW - 1);
      const i0 = Math.floor(u);
      const i1 = Math.min(srcW - 1, i0 + 1);
      const tx = u - i0;

      const w00 = (1 - tx) * (1 - ty);
      const w10 = tx * (1 - ty);
      const w01 = (1 - tx) * ty;
      const w11 = tx * ty;

      const v00 = src[j0 * srcW + i0];
      const v10 = src[j0 * srcW + i1];
      const v01 = src[j1 * srcW + i0];
      const v11 = src[j1 * srcW + i1];

      if (
        Number.isFinite(v00) &&
        Number.isFinite(v10) &&
        Number.isFinite(v01) &&
        Number.isFinite(v11)
      ) {
        dst[j * dstW + i] = w00 * v00 + w10 * v10 + w01 * v01 + w11 * v11;
        continue;
      }

      // Partial NODATA neighborhood: renormalize over finite corners if dominant weight is finite
      let weightedSum = 0;
      let validWeight = 0;
      if (Number.isFinite(v00) && w00 > 0) {
        weightedSum += w00 * v00;
        validWeight += w00;
      }
      if (Number.isFinite(v10) && w10 > 0) {
        weightedSum += w10 * v10;
        validWeight += w10;
      }
      if (Number.isFinite(v01) && w01 > 0) {
        weightedSum += w01 * v01;
        validWeight += w01;
      }
      if (Number.isFinite(v11) && w11 > 0) {
        weightedSum += w11 * v11;
        validWeight += w11;
      }

      dst[j * dstW + i] = validWeight >= 0.5 ? weightedSum / validWeight : Number.NaN;
    }
  }

  return dst;
}

/**
 * Separable 3x3 Gaussian smoothing (`[1, 2, 1] / 4` horizontally then vertically)
 * applied `0..=3` passes. Leaves `NaN` cells as `NaN` and preserves constant fields exactly.
 */
export function applyGaussianSmoothing(
  input: Float64Array,
  nx: number,
  ny: number,
  passes: number
): Float64Array {
  const clampedPasses = Math.max(0, Math.min(3, Math.round(passes)));
  let current = new Float64Array(input);
  if (clampedPasses === 0 || nx < 2 || ny < 2) {
    return current;
  }

  let temp = new Float64Array(nx * ny);

  for (let p = 0; p < clampedPasses; p++) {
    // Horizontal pass [1, 2, 1] / 4
    for (let j = 0; j < ny; j++) {
      const rowOff = j * nx;
      for (let i = 0; i < nx; i++) {
        const center = current[rowOff + i];
        if (!Number.isFinite(center)) {
          temp[rowOff + i] = Number.NaN;
          continue;
        }
        let acc = 2 * center;
        let w = 2;
        if (i > 0 && Number.isFinite(current[rowOff + i - 1])) {
          acc += current[rowOff + i - 1];
          w += 1;
        }
        if (i + 1 < nx && Number.isFinite(current[rowOff + i + 1])) {
          acc += current[rowOff + i + 1];
          w += 1;
        }
        temp[rowOff + i] = acc / w;
      }
    }

    // Vertical pass [1, 2, 1] / 4
    const next = new Float64Array(nx * ny);
    for (let j = 0; j < ny; j++) {
      const rowOff = j * nx;
      for (let i = 0; i < nx; i++) {
        const center = temp[rowOff + i];
        if (!Number.isFinite(center)) {
          next[rowOff + i] = Number.NaN;
          continue;
        }
        let acc = 2 * center;
        let w = 2;
        if (j > 0 && Number.isFinite(temp[(j - 1) * nx + i])) {
          acc += temp[(j - 1) * nx + i];
          w += 1;
        }
        if (j + 1 < ny && Number.isFinite(temp[(j + 1) * nx + i])) {
          acc += temp[(j + 1) * nx + i];
          w += 1;
        }
        next[rowOff + i] = acc / w;
      }
    }

    current = next;
  }

  return current;
}

/**
 * Derive physical cell spacing `(dx, dy)` in meters and optional geographic bounds
 * for a parsed grid resampled onto `(targetNx, targetNy)`.
 */
export function computeGridSpacing(
  grid: ParsedBathymetryGrid,
  targetNx: number,
  targetNy: number,
  fallbackDx = 1000,
  fallbackDy = 1000
): { dx: number; dy: number; boundsDeg?: GeographicBoundsDeg } {
  if (
    grid.isGeographicDegrees &&
    grid.xllcorner !== null &&
    grid.yllcorner !== null &&
    grid.cellsizeX !== null &&
    grid.cellsizeY !== null
  ) {
    const lonMinDeg = grid.xllcorner;
    const lonMaxDeg = grid.xllcorner + grid.ncols * grid.cellsizeX;
    const latMinDeg = grid.yllcorner;
    const latMaxDeg = grid.yllcorner + grid.nrows * grid.cellsizeY;
    const meanLatRad = (((latMinDeg + latMaxDeg) * 0.5) * Math.PI) / 180;
    const cosLat = Math.max(0.05, Math.cos(meanLatRad));
    const totalLx = (lonMaxDeg - lonMinDeg) * METERS_PER_DEGREE_LAT * cosLat;
    const totalLy = (latMaxDeg - latMinDeg) * METERS_PER_DEGREE_LAT;

    return {
      dx: roundGridSpacing(totalLx / Math.max(1, targetNx)),
      dy: roundGridSpacing(totalLy / Math.max(1, targetNy)),
      boundsDeg: { lonMinDeg, lonMaxDeg, latMinDeg, latMaxDeg },
    };
  }

  if (
    !grid.isGeographicDegrees &&
    grid.cellsizeX !== null &&
    grid.cellsizeY !== null &&
    grid.cellsizeX > 0 &&
    grid.cellsizeY > 0
  ) {
    const totalLx = grid.ncols * grid.cellsizeX;
    const totalLy = grid.nrows * grid.cellsizeY;
    return {
      dx: roundGridSpacing(totalLx / Math.max(1, targetNx)),
      dy: roundGridSpacing(totalLy / Math.max(1, targetNy)),
    };
  }

  return {
    dx: Math.max(1, fallbackDx),
    dy: Math.max(1, fallbackDy),
  };
}

/**
 * Full conditioning pipeline:
 * 1. Sign conversion (depth positive down vs elevation positive up)
 * 2. Bilinear resampling onto SHEL `(targetNx, targetNy)`
 * 3. Optional separable 3x3 Gaussian smoothing (`0..=3` passes)
 * 4. Sea-level / datum shift (`verticalOffsetM`) + land mask threshold (`landThresholdM`)
 *    respecting `wettingDryingMode`
 * 5. Physical spacing, summary stats, and CFL-safe `suggestedSafeDt`
 */
export function conditionBathymetry(
  grid: ParsedBathymetryGrid,
  options: ConditioningOptions
): ConditionedBathymetry {
  const targetNx = Math.max(2, Math.round(options.targetNx));
  const targetNy = Math.max(2, Math.round(options.targetNy));
  const applyInvert =
    options.invertSign !== undefined ? options.invertSign : shouldInvertByDefault(grid);
  const sign = applyInvert ? -1 : 1;

  const signedSrc = new Float64Array(grid.values.length);
  for (let k = 0; k < grid.values.length; k++) {
    const v = grid.values[k];
    signedSrc[k] = Number.isFinite(v) ? v * sign : Number.NaN;
  }

  const resampled = resampleBilinear(signedSrc, grid.ncols, grid.nrows, targetNx, targetNy);
  const smoothed = applyGaussianSmoothing(resampled, targetNx, targetNy, options.smoothingPasses);

  const depth = new Float64Array(targetNx * targetNy);
  const offset = Number.isFinite(options.verticalOffsetM) ? options.verticalOffsetM : 0;
  const landThreshold = Number.isFinite(options.landThresholdM) ? options.landThresholdM : 0;
  const defaultNodataLand = options.wettingDryingMode ? -5 : 0;

  let minDepthM = Infinity;
  let maxDepthM = 0;
  let minWetDepthM = Infinity;
  let wetCount = 0;
  let dryCount = 0;

  for (let k = 0; k < smoothed.length; k++) {
    const raw = smoothed[k];
    let d: number;

    if (!Number.isFinite(raw)) {
      d = defaultNodataLand;
    } else {
      const shifted = raw + offset;
      if (shifted <= landThreshold) {
        if (options.wettingDryingMode) {
          // Preserve dry emergent upland elevation (-z_b <= 0)
          d = shifted <= 0 ? shifted : shifted - landThreshold;
          if (d > 0) d = 0;
        } else {
          d = 0;
        }
      } else {
        d = shifted;
      }
    }

    // Normalize -0 to 0 for clean serialization
    if (Object.is(d, -0)) d = 0;
    depth[k] = d;

    if (d < minDepthM) minDepthM = d;
    if (d > 0) {
      wetCount++;
      if (d > maxDepthM) maxDepthM = d;
      if (d < minWetDepthM) minWetDepthM = d;
    } else {
      dryCount++;
    }
  }

  if (!Number.isFinite(minDepthM)) minDepthM = 0;
  if (!Number.isFinite(minWetDepthM)) minWetDepthM = 0;

  const spacing =
    options.autoComputeGridSpacing !== false
      ? computeGridSpacing(
          grid,
          targetNx,
          targetNy,
          options.fallbackDx ?? 1000,
          options.fallbackDy ?? 1000
        )
      : {
          dx: Math.max(1, options.fallbackDx ?? 1000),
          dy: Math.max(1, options.fallbackDy ?? 1000),
          boundsDeg: computeGridSpacing(
            grid,
            targetNx,
            targetNy,
            options.fallbackDx ?? 1000,
            options.fallbackDy ?? 1000
          ).boundsDeg,
        };

  const gravity = options.gravity ?? 9.81;
  const cMaxMs = Math.sqrt(Math.max(0, gravity * maxDepthM));
  const minGrid = Math.max(1e-6, Math.min(spacing.dx, spacing.dy));
  const targetCfl1D = options.integrator === 'rk2_heun' ? 0.5 : 0.4;
  const suggestedSafeDt = roundSafeDt(cMaxMs > 0 ? (targetCfl1D * minGrid) / cMaxMs : 1);

  const meta: ImportedBathymetryMeta = {
    sourceName: grid.sourceName,
    format: grid.sourceFormat,
    lonMinDeg: spacing.boundsDeg?.lonMinDeg,
    lonMaxDeg: spacing.boundsDeg?.lonMaxDeg,
    latMinDeg: spacing.boundsDeg?.latMinDeg,
    latMaxDeg: spacing.boundsDeg?.latMaxDeg,
    verticalOffsetM: offset,
    landThresholdM: landThreshold,
  };

  return {
    nx: targetNx,
    ny: targetNy,
    depth,
    stats: {
      minDepthM,
      maxDepthM,
      minWetDepthM,
      wetCount,
      dryCount,
      wetFraction: depth.length > 0 ? wetCount / depth.length : 0,
      cMaxMs,
      suggestedSafeDt,
      computedDx: spacing.dx,
      computedDy: spacing.dy,
      boundsDeg: spacing.boundsDeg,
    },
    meta,
    appliedInvertSign: applyInvert,
  };
}

/**
 * Produce a new `ScenarioConfig` with `bathymetry.preset = 'custom'`,
 * `customDepth`, `bathymetryMeta`, and optionally updated `dx`/`dy`/`dt`.
 */
export function applyBathymetryToScenario(
  scenario: ScenarioConfig,
  conditioned: ConditionedBathymetry,
  options: ApplyBathymetryOptions = {}
): ScenarioConfig {
  const applyGridSpacing = options.applyGridSpacing ?? true;
  const applySafeDt = options.applySafeDt ?? false;

  const customDepth = new Array<number>(conditioned.depth.length);
  for (let k = 0; k < conditioned.depth.length; k++) {
    customDepth[k] = Number(conditioned.depth[k].toFixed(3));
  }

  return {
    ...scenario,
    grid: {
      ...scenario.grid,
      nx: conditioned.nx,
      ny: conditioned.ny,
      dx: applyGridSpacing ? conditioned.stats.computedDx : scenario.grid.dx,
      dy: applyGridSpacing ? conditioned.stats.computedDy : scenario.grid.dy,
    },
    time: {
      ...scenario.time,
      dt: applySafeDt ? conditioned.stats.suggestedSafeDt : scenario.time.dt,
    },
    bathymetry: {
      ...scenario.bathymetry,
      preset: 'custom',
      customDepth,
    },
    bathymetryMeta: { ...conditioned.meta },
  };
}
