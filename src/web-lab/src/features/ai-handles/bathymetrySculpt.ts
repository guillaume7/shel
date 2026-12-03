/**
 * Programmatic Bathymetry Sculptor for SHEL AI Handles (`scenario.sculptBathymetry`).
 *
 * Applies ordered geometric & oceanographic operations directly to a row-major `(ny, nx)`
 * seabed depth array (`d > 0` underwater depth in meters, `d <= 0` dry land / emergent terrain).
 */

import type { ScenarioConfig } from '../../contracts';
import {
  computeDryWetStats,
  evaluateBathymetry,
  evaluateInitialElevation,
  type DryWetStats,
} from '../builder/fieldSynthesis';

export interface FlattenBathymetryOp {
  op: 'flatten';
  /** Uniform seabed depth in meters (> 0 underwater, <= 0 land). */
  depth: number;
}

export interface SeamountBathymetryOp {
  op: 'seamount';
  /** Normalized x center in [0, 1] (default 0.5). */
  xFrac?: number;
  /** Normalized y center in [0, 1] (default 0.5). */
  yFrac?: number;
  /** Explicit x center in meters (overrides xFrac). */
  xM?: number;
  /** Explicit y center in meters (overrides yFrac). */
  yM?: number;
  /** Positive elevation height of seamount peak above surrounding seabed (m). */
  amplitude: number;
  /** Gaussian width sigma in meters. */
  sigmaM?: number;
  /** Gaussian width sigma in grid cells (used if sigmaM omitted). */
  sigmaCells?: number;
  /** Allow the seamount summit to pierce sea level when wetting-drying is disabled. */
  allowEmergent?: boolean;
}

export interface TrenchBathymetryOp {
  op: 'trench';
  xFrac?: number;
  yFrac?: number;
  xM?: number;
  yM?: number;
  /** Positive depth increase in meters. */
  depthDelta?: number;
  /** Alias for depthDelta. */
  amplitude?: number;
  sigmaM?: number;
  sigmaCells?: number;
  /** Optional trench length in meters for elongated submarine canyons/trenches. */
  lengthM?: number;
  /** Orientation angle in degrees counter-clockwise from East (0° = zonal). */
  orientationDeg?: number;
}

export interface SlopingBeachBathymetryOp {
  op: 'sloping_beach';
  /** Depth (m) at the deep end of the slope. */
  deepDepth: number;
  /** Depth (m) at the shallow/upland end (negative values represent dry upland beach). */
  shallowDepth: number;
  direction?: 'west_to_east' | 'east_to_west' | 'south_to_north' | 'north_to_south';
}

export interface IslandCircleBathymetryOp {
  op: 'island_circle';
  xFrac?: number;
  yFrac?: number;
  xM?: number;
  yM?: number;
  radiusM?: number;
  radiusCells?: number;
  /** Elevation above sea level (m, positive number; stored as -landElevationM when wetting-drying is on). */
  landElevationM?: number;
  /** When true, creates a smooth Gaussian emergent island cone rather than a sharp disk. */
  smooth?: boolean;
}

export interface LandRectBathymetryOp {
  op: 'land_rect';
  xMinFrac?: number;
  xMaxFrac?: number;
  yMinFrac?: number;
  yMaxFrac?: number;
  iMin?: number;
  iMax?: number;
  jMin?: number;
  jMax?: number;
  landElevationM?: number;
}

export interface ChannelStraitBathymetryOp {
  op: 'channel_strait';
  /** Channel axis: 'zonal' (West-East) or 'meridional' (South-North). Default 'zonal'. */
  orientation?: 'zonal' | 'meridional';
  /** Normalized center coordinate across the transverse axis in [0, 1]. Default 0.5. */
  centerFrac?: number;
  /** Normalized channel width across the transverse axis in (0, 1]. Default 0.3. */
  widthFrac?: number;
  /** Explicit channel width in meters (overrides widthFrac). */
  widthM?: number;
  /** Water depth inside the carved channel/strait (m, > 0). */
  channelDepth: number;
  /** When true (or when wallElevationM is set), sets cells outside the channel to dry land. */
  buildWalls?: boolean;
  /** Optional wall elevation above sea level (m). */
  wallElevationM?: number;
}

export type BathymetrySculptOp =
  | FlattenBathymetryOp
  | SeamountBathymetryOp
  | TrenchBathymetryOp
  | SlopingBeachBathymetryOp
  | IslandCircleBathymetryOp
  | LandRectBathymetryOp
  | ChannelStraitBathymetryOp;

export interface BathymetrySculptResult {
  scenario: ScenarioConfig;
  depth: number[];
  stats: DryWetStats;
  opsApplied: number;
}

export const BATHYMETRY_SCULPT_OP_NAMES = [
  'flatten',
  'seamount',
  'trench',
  'sloping_beach',
  'island_circle',
  'land_rect',
  'channel_strait',
] as const;

function resolveCenter(
  op: { xFrac?: number; yFrac?: number; xM?: number; yM?: number },
  xOrigin: number,
  yOrigin: number,
  lx: number,
  ly: number,
): { xc: number; yc: number } {
  const xc = op.xM !== undefined ? op.xM : xOrigin + (op.xFrac ?? 0.5) * lx;
  const yc = op.yM !== undefined ? op.yM : yOrigin + (op.yFrac ?? 0.5) * ly;
  return { xc, yc };
}

function resolveLandValue(wettingDryingEnabled: boolean, landElevationM?: number): number {
  if (wettingDryingEnabled) {
    return -Math.max(0.5, Math.abs(landElevationM ?? 3.5));
  }
  return -99;
}

function distanceToSegment(
  px: number,
  py: number,
  ax: number,
  ay: number,
  bx: number,
  by: number,
): number {
  const vx = bx - ax;
  const vy = by - ay;
  const lenSq = vx * vx + vy * vy;
  if (lenSq <= 1e-12) return Math.hypot(px - ax, py - ay);
  const t = Math.max(0, Math.min(1, ((px - ax) * vx + (py - ay) * vy) / lenSq));
  const projX = ax + t * vx;
  const projY = ay + t * vy;
  return Math.hypot(px - projX, py - projY);
}

/**
 * Apply an ordered list of programmatic bathymetry sculpting operations to a ScenarioConfig,
 * writing the resulting `(ny x nx)` depth grid into `scenario.bathymetry.customDepth` with
 * `scenario.bathymetry.preset = 'custom'`.
 */
export function sculptBathymetryOps(
  scenario: ScenarioConfig,
  ops: ReadonlyArray<BathymetrySculptOp>,
): BathymetrySculptResult {
  const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
  const nt = nx * ny;
  const lx = nx * dx;
  const ly = ny * dy;
  const minGrid = Math.min(dx, dy);
  const minDomain = Math.min(lx, ly);
  const wdEnabled = scenario.wettingDrying.enabled;

  // Start from current evaluated bathymetry (honors existing customDepth when preset === 'custom')
  const baseField = evaluateBathymetry(scenario);
  const depth = new Array<number>(nt);
  for (let k = 0; k < nt; k++) {
    depth[k] = Number.isFinite(baseField[k]) ? baseField[k] : 50;
  }

  for (const op of ops) {
    switch (op.op) {
      case 'flatten': {
        const target = Number.isFinite(op.depth) ? op.depth : 50;
        for (let k = 0; k < nt; k++) {
          depth[k] = target;
        }
        break;
      }

      case 'seamount': {
        const { xc, yc } = resolveCenter(op, xOrigin, yOrigin, lx, ly);
        const amp = Math.abs(op.amplitude);
        const sigma = Math.max(
          minGrid * 0.5,
          op.sigmaM ?? (op.sigmaCells !== undefined ? op.sigmaCells * minGrid : minDomain * 0.14),
        );
        const denom = 2 * sigma * sigma;

        for (let j = 0; j < ny; j++) {
          const y = yOrigin + (j + 0.5) * dy;
          for (let i = 0; i < nx; i++) {
            const x = xOrigin + (i + 0.5) * dx;
            const idx = j * nx + i;
            if (!wdEnabled && depth[idx] <= -90) continue;
            const rx = x - xc;
            const ry = y - yc;
            const delta = amp * Math.exp(-(rx * rx + ry * ry) / denom);
            let next = depth[idx] - delta;
            if (!wdEnabled && !op.allowEmergent && next <= 0) {
              next = 0.5;
            }
            depth[idx] = next;
          }
        }
        break;
      }

      case 'trench': {
        const { xc, yc } = resolveCenter(op, xOrigin, yOrigin, lx, ly);
        const deltaAmp = Math.abs(op.depthDelta ?? op.amplitude ?? 25);
        const sigma = Math.max(
          minGrid * 0.5,
          op.sigmaM ?? (op.sigmaCells !== undefined ? op.sigmaCells * minGrid : minDomain * 0.12),
        );
        const denom = 2 * sigma * sigma;
        const hasLength = typeof op.lengthM === 'number' && op.lengthM > 0;
        const rad = ((op.orientationDeg ?? 0) * Math.PI) / 180;
        const halfLen = hasLength ? op.lengthM! * 0.5 : 0;
        const ax = xc - halfLen * Math.cos(rad);
        const ay = yc - halfLen * Math.sin(rad);
        const bx = xc + halfLen * Math.cos(rad);
        const by = yc + halfLen * Math.sin(rad);

        for (let j = 0; j < ny; j++) {
          const y = yOrigin + (j + 0.5) * dy;
          for (let i = 0; i < nx; i++) {
            const x = xOrigin + (i + 0.5) * dx;
            const idx = j * nx + i;
            if (!wdEnabled && depth[idx] <= -90) continue;
            const dist = hasLength ? distanceToSegment(x, y, ax, ay, bx, by) : Math.hypot(x - xc, y - yc);
            depth[idx] = Math.min(11000, depth[idx] + deltaAmp * Math.exp(-(dist * dist) / denom));
          }
        }
        break;
      }

      case 'sloping_beach': {
        const dir = op.direction ?? 'west_to_east';
        const deep = op.deepDepth;
        const shallow = op.shallowDepth;
        const denomX = Math.max(1, nx - 1);
        const denomY = Math.max(1, ny - 1);

        for (let j = 0; j < ny; j++) {
          for (let i = 0; i < nx; i++) {
            let t = 0;
            if (dir === 'west_to_east') t = i / denomX;
            else if (dir === 'east_to_west') t = 1 - i / denomX;
            else if (dir === 'south_to_north') t = j / denomY;
            else t = 1 - j / denomY;
            depth[j * nx + i] = deep + (shallow - deep) * t;
          }
        }
        break;
      }

      case 'island_circle': {
        const { xc, yc } = resolveCenter(op, xOrigin, yOrigin, lx, ly);
        const radius = Math.max(
          minGrid * 0.5,
          op.radiusM ?? (op.radiusCells !== undefined ? op.radiusCells * minGrid : minDomain * 0.12),
        );
        const landVal = resolveLandValue(wdEnabled, op.landElevationM);

        for (let j = 0; j < ny; j++) {
          const y = yOrigin + (j + 0.5) * dy;
          for (let i = 0; i < nx; i++) {
            const x = xOrigin + (i + 0.5) * dx;
            const idx = j * nx + i;
            const r = Math.hypot(x - xc, y - yc);
            if (op.smooth) {
              const base = depth[idx] <= -90 ? 0 : depth[idx];
              const peakElev = Math.max(1.0, Math.abs(op.landElevationM ?? 4.0));
              const raise = (Math.max(0, base) + peakElev) * Math.exp(-(r * r) / (2 * radius * radius));
              const updated = base - raise;
              depth[idx] = !wdEnabled && updated <= 0 ? -99 : updated;
            } else if (r <= radius) {
              depth[idx] = landVal;
            }
          }
        }
        break;
      }

      case 'land_rect': {
        const iMin =
          op.iMin !== undefined
            ? Math.max(0, Math.floor(op.iMin))
            : Math.max(0, Math.floor((op.xMinFrac ?? 0) * nx));
        const iMax =
          op.iMax !== undefined
            ? Math.min(nx - 1, Math.floor(op.iMax))
            : Math.min(nx - 1, Math.ceil((op.xMaxFrac ?? 0.25) * nx) - 1);
        const jMin =
          op.jMin !== undefined
            ? Math.max(0, Math.floor(op.jMin))
            : Math.max(0, Math.floor((op.yMinFrac ?? 0) * ny));
        const jMax =
          op.jMax !== undefined
            ? Math.min(ny - 1, Math.floor(op.jMax))
            : Math.min(ny - 1, Math.ceil((op.yMaxFrac ?? 0.25) * ny) - 1);
        const landVal = resolveLandValue(wdEnabled, op.landElevationM);

        for (let j = jMin; j <= jMax; j++) {
          for (let i = iMin; i <= iMax; i++) {
            depth[j * nx + i] = landVal;
          }
        }
        break;
      }

      case 'channel_strait': {
        const orientation = op.orientation ?? 'zonal';
        const centerFrac = op.centerFrac ?? 0.5;
        const axisLen = orientation === 'zonal' ? ly : lx;
        const axisOrigin = orientation === 'zonal' ? yOrigin : xOrigin;
        const centerCoord = axisOrigin + centerFrac * axisLen;
        const width = Math.max(
          minGrid,
          op.widthM ?? (op.widthFrac ?? 0.3) * axisLen,
        );
        const halfWidth = width * 0.5;
        const channelDepth = Math.max(0.5, op.channelDepth);
        const buildWalls = op.buildWalls === true || op.wallElevationM !== undefined;
        const wallVal = resolveLandValue(wdEnabled, op.wallElevationM);

        for (let j = 0; j < ny; j++) {
          const y = yOrigin + (j + 0.5) * dy;
          for (let i = 0; i < nx; i++) {
            const x = xOrigin + (i + 0.5) * dx;
            const idx = j * nx + i;
            const transverse = orientation === 'zonal' ? y : x;
            if (Math.abs(transverse - centerCoord) <= halfWidth) {
              depth[idx] = channelDepth;
            } else if (buildWalls) {
              depth[idx] = wallVal;
            }
          }
        }
        break;
      }
    }
  }

  const nextScenario: ScenarioConfig = {
    ...scenario,
    bathymetry: {
      ...scenario.bathymetry,
      preset: 'custom',
      customDepth: depth,
    },
  };

  const eta = evaluateInitialElevation(nextScenario, Float32Array.from(depth));
  const stats = computeDryWetStats(nextScenario, depth, eta);

  return {
    scenario: nextScenario,
    depth,
    stats,
    opsApplied: ops.length,
  };
}
