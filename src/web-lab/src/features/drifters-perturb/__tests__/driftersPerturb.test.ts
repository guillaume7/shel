import { describe, expect, it } from 'vitest';
import type { DrifterSnapshot } from '../../../contracts/worker';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import {
  buildClearCyclonePerturbation,
  buildDrifterPatternPoints,
  buildEtaPulsePerturbation,
  buildMovingCyclonePerturbation,
  buildTracerPlumePerturbation,
  computeDispersionStats,
  computeDragLaunchVelocity,
  createDefaultPerturbToolSettings,
  formatDistanceM,
  registerDriftersPerturb,
  updateTrailRingBuffers,
  type DrifterTrailHistory,
} from '../index';

function makeSnapshot(
  pts: Array<{ x: number; y: number; ow: number; alive: boolean }>,
): DrifterSnapshot {
  const positions = new Float32Array(pts.length * 2);
  const okuboWeiss = new Float32Array(pts.length);
  const alive = new Uint8Array(pts.length);
  pts.forEach((p, idx) => {
    positions[2 * idx] = p.x;
    positions[2 * idx + 1] = p.y;
    okuboWeiss[idx] = p.ow;
    alive[idx] = p.alive ? 1 : 0;
  });
  return { positions, okuboWeiss, alive, count: pts.length };
}

describe('drifters-perturb: trail ring buffer', () => {
  it('appends positions, caps length at maxTrailLength, deduplicates stagnant frames, and clears on empty snapshot', () => {
    let trails: DrifterTrailHistory = new Map();

    // Feed 6 moving frames with cap = 4
    for (let step = 0; step < 6; step++) {
      const snap = makeSnapshot([
        { x: step * 100, y: step * 50, ow: -1e-9 * (step + 1), alive: true },
        { x: 1000, y: 2000 + step * 10, ow: 2e-9, alive: true },
      ]);
      trails = updateTrailRingBuffers(trails, snap, 4);
    }

    const t0 = trails.get(0);
    expect(t0).toBeDefined();
    expect(t0).toHaveLength(4);
    expect(t0![0].x).toBe(200);
    expect(t0![3].x).toBe(500);

    // Feeding the exact same positions again (paused sim) should NOT push duplicates
    const sameSnap = makeSnapshot([
      { x: 500, y: 250, ow: -9e-9, alive: true },
      { x: 1000, y: 2050, ow: 3e-9, alive: true },
    ]);
    trails = updateTrailRingBuffers(trails, sameSnap, 4);
    expect(trails.get(0)).toHaveLength(4);
    expect(trails.get(0)![3].ow).toBeCloseTo(-9e-9);

    // Clearing snapshot empties the trail map
    trails = updateTrailRingBuffers(trails, makeSnapshot([]), 4);
    expect(trails.size).toBe(0);
  });
});

describe('drifters-perturb: dispersion statistics & Okubo-Weiss trapping', () => {
  it('computes exact mean/RMS pair separation and Okubo-Weiss trapped fraction on alive drifters only', () => {
    // 3-4-5 right triangle of alive drifters + 1 dead outlier far away
    const snap = makeSnapshot([
      { x: 0, y: 0, ow: -5e-9, alive: true }, // trapped (Q < 0)
      { x: 3000, y: 0, ow: -1e-9, alive: true }, // trapped (Q < 0)
      { x: 0, y: 4000, ow: 4e-9, alive: true }, // hyperbolic (Q > 0)
      { x: 999_999, y: 999_999, ow: -1e-8, alive: false }, // dead -> excluded
    ]);

    const stats = computeDispersionStats(snap);
    expect(stats.totalCount).toBe(4);
    expect(stats.aliveCount).toBe(3);
    // Pairwise distances among the 3 alive drifters: 3000, 4000, 5000 -> mean = 4000
    expect(stats.meanPairSeparationM).toBeCloseTo(4000, 6);
    // RMS = sqrt((9e6 + 16e6 + 25e6) / 3) = sqrt(50e6 / 3)
    expect(stats.rmsPairSeparationM).toBeCloseTo(Math.sqrt(50e6 / 3), 4);
    // 2 of 3 alive drifters have Q < 0
    expect(stats.trappedCount).toBe(2);
    expect(stats.trappedFraction).toBeCloseTo(2 / 3, 6);
    expect(stats.hyperbolicFraction).toBeCloseTo(1 / 3, 6);
  });

  it('handles empty and single-drifter snapshots gracefully', () => {
    const empty = computeDispersionStats(null);
    expect(empty.aliveCount).toBe(0);
    expect(empty.meanPairSeparationM).toBe(0);
    expect(empty.trappedFraction).toBe(0);

    const single = computeDispersionStats(
      makeSnapshot([{ x: 5000, y: 5000, ow: -2e-9, alive: true }]),
    );
    expect(single.aliveCount).toBe(1);
    expect(single.meanPairSeparationM).toBe(0);
    expect(single.trappedFraction).toBe(1);
  });
});

describe('drifters-perturb: perturbation payload builders & drag launch math', () => {
  const grid = { nx: 64, ny: 64, dx: 2000, dy: 2000, xOrigin: 1000, yOrigin: -500 };

  it('builds contract-compliant LivePerturbation payloads', () => {
    const settings = createDefaultPerturbToolSettings(grid);
    const wave = buildEtaPulsePerturbation(50_000, 60_000, settings);
    expect(wave).toEqual({
      kind: 'eta_pulse',
      xMeters: 50_000,
      yMeters: 60_000,
      amplitudeM: settings.waveAmplitudeM,
      sigmaM: settings.waveSigmaM,
    });

    const dye = buildTracerPlumePerturbation(20_000, 30_000, {
      dyeConcentration: 25, // clamps to 10
      dyeSigmaM: 4000,
    });
    expect(dye.kind).toBe('tracer_plume');
    expect(dye.concentration).toBe(10);
    expect(dye.sigmaM).toBe(4000);

    const cyc = buildMovingCyclonePerturbation(40_000, 50_000, 8.5, -2.5, settings);
    expect(cyc).toEqual({
      kind: 'moving_cyclone',
      active: true,
      xMeters: 40_000,
      yMeters: 50_000,
      vxMs: 8.5,
      vyMs: -2.5,
      maxWindMs: settings.cycloneMaxWindMs,
      radiusMaxWindM: settings.cycloneRmwM,
      pressureDropHpa: settings.cyclonePressureDropHpa,
    });

    const clear = buildClearCyclonePerturbation();
    expect(clear.kind).toBe('moving_cyclone');
    expect(clear.active).toBe(false);
  });

  it('computes drag-to-launch velocity direction, speed cap, and click fallback', () => {
    // Tiny click falls back to 5 m/s eastbound
    const clickVel = computeDragLaunchVelocity(50_000, 50_000, 50_100, 50_050, 128_000);
    expect(clickVel.vxMs).toBe(5);
    expect(clickVel.vyMs).toBe(0);

    // 25% of domain drag eastward -> 10 m/s
    const midDrag = computeDragLaunchVelocity(20_000, 40_000, 52_000, 40_000, 128_000);
    expect(midDrag.vxMs).toBeCloseTo(10, 6);
    expect(midDrag.vyMs).toBeCloseTo(0, 6);

    // Huge diagonal drag caps at 20 m/s preserving angle
    const bigDrag = computeDragLaunchVelocity(0, 0, 120_000, 160_000, 128_000, 20);
    expect(bigDrag.speedMs).toBeCloseTo(20, 6);
    expect(bigDrag.vxMs).toBeCloseTo(12, 6);
    expect(bigDrag.vyMs).toBeCloseTo(16, 6);
  });

  it('generates in-bounds drifter patterns respecting xOrigin/yOrigin', () => {
    const xMin = grid.xOrigin;
    const xMax = grid.xOrigin + grid.nx * grid.dx;
    const yMin = grid.yOrigin;
    const yMax = grid.yOrigin + grid.ny * grid.dy;

    const g5 = buildDrifterPatternPoints('grid_5x5', grid);
    expect(g5).toHaveLength(25);
    const ring = buildDrifterPatternPoints('eddy_ring', grid);
    expect(ring).toHaveLength(24);
    const cross = buildDrifterPatternPoints('cross_transect', grid);
    expect(cross).toHaveLength(25);
    const single = buildDrifterPatternPoints('single', grid, { x: 42_000, y: 31_000 });
    expect(single).toEqual([{ x: 42_000, y: 31_000 }]);

    for (const pt of [...g5, ...ring, ...cross, ...single]) {
      expect(pt.x).toBeGreaterThanOrEqual(xMin);
      expect(pt.x).toBeLessThanOrEqual(xMax);
      expect(pt.y).toBeGreaterThanOrEqual(yMin);
      expect(pt.y).toBeLessThanOrEqual(yMax);
    }
  });

  it('formats distances cleanly and registers extension in labExtensionRegistry', () => {
    expect(formatDistanceM(450)).toBe('450 m');
    expect(formatDistanceM(3250)).toBe('3.25 km');

    const reg = createLabExtensionRegistry();
    const dispose = registerDriftersPerturb(reg);
    expect(reg.listLiveLabDrawers().some((d) => d.id === 'drifters-perturb')).toBe(true);
    dispose();
    expect(reg.listLiveLabDrawers().some((d) => d.id === 'drifters-perturb')).toBe(false);
  });
});
