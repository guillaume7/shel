/**
 * Types, defaults, and pure payload builders for Wave 4 Stream B3:
 * Interactive Live Perturbations & Lagrangian RK4 Drifters.
 */

import type { LivePerturbation } from '../../contracts/worker';

export type InteractiveToolMode =
  | 'inspect'
  | 'drop_wave'
  | 'drop_dye'
  | 'launch_cyclone'
  | 'release_drifters';

export type DrifterReleaseMode = 'single' | 'grid_5x5' | 'cross_transect' | 'eddy_ring';

export interface GridGeometry {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  xOrigin?: number;
  yOrigin?: number;
}

export interface PerturbToolSettings {
  waveAmplitudeM: number;
  waveSigmaM: number;
  dyeConcentration: number;
  dyeSigmaM: number;
  cycloneMaxWindMs: number;
  cycloneRmwM: number;
  cyclonePressureDropHpa: number;
  drifterReleaseMode: DrifterReleaseMode;
  trailLength: number;
  showDrifters: boolean;
}

export interface ActiveCycloneVisual {
  active: boolean;
  xMeters: number;
  yMeters: number;
  vxMs: number;
  vyMs: number;
  maxWindMs: number;
  radiusMaxWindM: number;
  pressureDropHpa: number;
}

export interface DrifterTrailPoint {
  x: number;
  y: number;
  ow: number;
}

export type DrifterTrailHistory = Map<number, DrifterTrailPoint[]>;

export interface DispersionStats {
  totalCount: number;
  aliveCount: number;
  meanPairSeparationM: number;
  rmsPairSeparationM: number;
  trappedCount: number;
  trappedFraction: number;
  hyperbolicFraction: number;
}

export function createDefaultPerturbToolSettings(grid?: GridGeometry): PerturbToolSettings {
  const lx = grid ? grid.nx * grid.dx : 128_000;
  const ly = grid ? grid.ny * grid.dy : 128_000;
  const minSpan = Math.max(100, Math.min(lx, ly));
  return {
    waveAmplitudeM: 0.4,
    waveSigmaM: Math.round(minSpan * 0.09),
    dyeConcentration: 1.0,
    dyeSigmaM: Math.round(minSpan * 0.08),
    cycloneMaxWindMs: 42,
    cycloneRmwM: Math.round(minSpan * 0.16),
    cyclonePressureDropHpa: 45,
    drifterReleaseMode: 'single',
    trailLength: 40,
    showDrifters: true,
  };
}

export function buildEtaPulsePerturbation(
  xMeters: number,
  yMeters: number,
  settings: Pick<PerturbToolSettings, 'waveAmplitudeM' | 'waveSigmaM'>,
): Extract<LivePerturbation, { kind: 'eta_pulse' }> {
  return {
    kind: 'eta_pulse',
    xMeters,
    yMeters,
    amplitudeM: settings.waveAmplitudeM,
    sigmaM: Math.max(1, settings.waveSigmaM),
  };
}

export function buildTracerPlumePerturbation(
  xMeters: number,
  yMeters: number,
  settings: Pick<PerturbToolSettings, 'dyeConcentration' | 'dyeSigmaM'>,
): Extract<LivePerturbation, { kind: 'tracer_plume' }> {
  return {
    kind: 'tracer_plume',
    xMeters,
    yMeters,
    concentration: Math.max(0.05, Math.min(10, settings.dyeConcentration)),
    sigmaM: Math.max(1, settings.dyeSigmaM),
  };
}

export function buildMovingCyclonePerturbation(
  xMeters: number,
  yMeters: number,
  vxMs: number,
  vyMs: number,
  settings: Pick<
    PerturbToolSettings,
    'cycloneMaxWindMs' | 'cycloneRmwM' | 'cyclonePressureDropHpa'
  >,
): Extract<LivePerturbation, { kind: 'moving_cyclone' }> {
  return {
    kind: 'moving_cyclone',
    active: true,
    xMeters,
    yMeters,
    vxMs,
    vyMs,
    maxWindMs: Math.max(1, settings.cycloneMaxWindMs),
    radiusMaxWindM: Math.max(1, settings.cycloneRmwM),
    pressureDropHpa: Math.max(0, settings.cyclonePressureDropHpa),
  };
}

export function buildClearCyclonePerturbation(): Extract<
  LivePerturbation,
  { kind: 'moving_cyclone' }
> {
  return {
    kind: 'moving_cyclone',
    active: false,
    xMeters: 0,
    yMeters: 0,
    vxMs: 0,
    vyMs: 0,
    maxWindMs: 0,
    radiusMaxWindM: 1,
    pressureDropHpa: 0,
  };
}

/**
 * Generate drifter spawn positions in SI meters for a release pattern or local click cluster.
 */
export function buildDrifterPatternPoints(
  pattern: DrifterReleaseMode,
  grid: GridGeometry,
  clickCenter?: { x: number; y: number },
): Array<{ x: number; y: number }> {
  const x0 = grid.xOrigin ?? 0;
  const y0 = grid.yOrigin ?? 0;
  const lx = grid.nx * grid.dx;
  const ly = grid.ny * grid.dy;
  if (lx <= 0 || ly <= 0) return [];

  const clampX = (x: number) => Math.max(x0 + 0.5 * grid.dx, Math.min(x0 + lx - 0.5 * grid.dx, x));
  const clampY = (y: number) => Math.max(y0 + 0.5 * grid.dy, Math.min(y0 + ly - 0.5 * grid.dy, y));

  if (pattern === 'single') {
    const cx = clickCenter ? clampX(clickCenter.x) : x0 + 0.5 * lx;
    const cy = clickCenter ? clampY(clickCenter.y) : y0 + 0.5 * ly;
    return [{ x: cx, y: cy }];
  }

  if (pattern === 'grid_5x5') {
    const pts: Array<{ x: number; y: number }> = [];
    if (clickCenter) {
      // Local 5x5 patch centered at click (~16% of domain span)
      const halfW = 0.08 * lx;
      const halfH = 0.08 * ly;
      for (let iy = 0; iy < 5; iy++) {
        const fy = -1 + (2 * iy) / 4;
        for (let ix = 0; ix < 5; ix++) {
          const fx = -1 + (2 * ix) / 4;
          pts.push({
            x: clampX(clickCenter.x + fx * halfW),
            y: clampY(clickCenter.y + fy * halfH),
          });
        }
      }
      return pts;
    }
    for (let iy = 0; iy < 5; iy++) {
      const fy = 0.2 + (0.6 * iy) / 4;
      for (let ix = 0; ix < 5; ix++) {
        const fx = 0.2 + (0.6 * ix) / 4;
        pts.push({ x: x0 + fx * lx, y: y0 + fy * ly });
      }
    }
    return pts;
  }

  if (pattern === 'cross_transect') {
    const pts: Array<{ x: number; y: number }> = [];
    const nArm = 13;
    const cx = clickCenter ? clampX(clickCenter.x) : x0 + 0.5 * lx;
    const cy = clickCenter ? clampY(clickCenter.y) : y0 + 0.5 * ly;
    for (let k = 0; k < nArm; k++) {
      const f = 0.15 + (0.7 * k) / (nArm - 1);
      pts.push({ x: x0 + f * lx, y: cy });
    }
    for (let k = 0; k < nArm; k++) {
      if (k === Math.floor(nArm / 2)) continue;
      const f = 0.15 + (0.7 * k) / (nArm - 1);
      pts.push({ x: cx, y: y0 + f * ly });
    }
    return pts;
  }

  // 'eddy_ring'
  const cx = clickCenter ? clampX(clickCenter.x) : x0 + 0.5 * lx;
  const cy = clickCenter ? clampY(clickCenter.y) : y0 + 0.5 * ly;
  const radius = (clickCenter ? 0.12 : 0.22) * Math.min(lx, ly);
  const nRing = 24;
  const pts: Array<{ x: number; y: number }> = [];
  for (let k = 0; k < nRing; k++) {
    const theta = (2 * Math.PI * k) / nRing;
    pts.push({
      x: clampX(cx + radius * Math.cos(theta)),
      y: clampY(cy + radius * Math.sin(theta)),
    });
  }
  return pts;
}
