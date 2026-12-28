import { describe, expect, it } from 'vitest';
import {
  computeMixedLayerDepth,
  extractCenterColumnProfile,
} from '../VerticalHovmollerPanel';
import type { Hydro3DVolumeSnapshot } from '../../../contracts';

describe('VerticalHovmollerPanel helpers', () => {
  it('computes mixed-layer depth via ΔT = 0.2 °C criterion', () => {
    // 5 layers bottom (k=0, -200m) to surface (k=4, -20m)
    const zMid = [-180, -140, -100, -60, -20];
    const temp = [4.0, 5.0, 8.0, 11.9, 12.0];
    const mld = computeMixedLayerDepth(temp, zMid, 0.2);
    // Between -60m (ΔT=0.1) and -100m (ΔT=4.0): 60 + (0.1/3.9)*40 ≈ 61.03 m
    expect(mld).toBeGreaterThan(60.0);
    expect(mld).toBeLessThan(63.0);
  });

  it('extracts center-column profile and MLD from a 3D volume snapshot', () => {
    const nx = 3;
    const ny = 3;
    const nz = 4;
    const total = nx * ny * nz;
    const temp = new Float32Array(total);
    for (let k = 0; k < nz; k++) {
      for (let i = 0; i < nx * ny; i++) {
        temp[k * nx * ny + i] = 5.0 + k * 2.5;
      }
    }
    const vol = {
      nz,
      u: new Float32Array(total),
      v: new Float32Array(total),
      w: new Float32Array(total),
      scalars: {
        temp,
        salt: new Float32Array(total).fill(33.0),
        rho_prime: new Float32Array(total),
      },
    } as unknown as Hydro3DVolumeSnapshot;

    const sample = extractCenterColumnProfile(vol, 'temp', nx, ny, 200, 86400);
    expect(sample).not.toBeNull();
    expect(sample!.timeSec).toBe(86400);
    expect(sample!.values.length).toBe(4);
    expect(sample!.values[0]).toBeCloseTo(5.0, 5);
    expect(sample!.values[3]).toBeCloseTo(12.5, 5);
    expect(Number.isFinite(sample!.mldMeters)).toBe(true);
  });
});
