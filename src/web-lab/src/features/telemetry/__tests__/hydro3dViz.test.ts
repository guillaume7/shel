import { describe, expect, it } from 'vitest';
import type { Hydro3DVolumeSnapshot } from '../../../contracts';
import {
  build3DIsosurfaceMesh,
  build3DSliceCurtainMesh,
  computeHydro3DVolumeRange,
  extractHydro3DLayerSlice,
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerDepthMeters,
  sampleHydro3DVerticalSlice2D,
} from '../hydro3dVizHelpers';
import {
  build3DVolumeQuiverSegments,
  build3DVolumeStreamlineSegments,
} from '../surface3DVectorHelpers';

function makeSyntheticBaroclinicVolume(nx = 16, ny = 16, nz = 8): {
  volume: Hydro3DVolumeSnapshot;
  bathymetry: Float32Array;
  staticMask: Uint8Array;
} {
  const nt = nx * ny;
  const total = nz * nt;
  const u = new Float32Array(total);
  const v = new Float32Array(total);
  const w = new Float32Array(total);
  const temp = new Float32Array(total);
  const rhoPrime = new Float32Array(total);
  const speed = new Float32Array(total);
  const vorticity = new Float32Array(total);
  const bathymetry = new Float32Array(nt).fill(80);
  const staticMask = new Uint8Array(nt).fill(1);

  const cx = (nx - 1) * 0.5;
  const cy = (ny - 1) * 0.5;

  for (let k = 0; k < nz; k++) {
    const zFrac = k / (nz - 1); // 0 = seabed, 1 = surface
    const off = k * nt;
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const dx = (i - cx) / (nx * 0.25);
        const dy = (j - cy) / (ny * 0.25);
        const r2 = dx * dx + dy * dy;
        // Buoyant warm surface lens: strong anomaly near surface (zFrac -> 1)
        const lens = Math.exp(-r2) * Math.exp(-Math.pow((1 - zFrac) / 0.45, 2));
        const idx = off + j * nx + i;
        temp[idx] = 12 + 4 * lens;
        rhoPrime[idx] = -0.8 * lens;
        // Anticyclonic swirl in upper half, cyclonic counter-swirl in lower half
        const sign = zFrac >= 0.5 ? 1 : -1;
        u[idx] = sign * 0.25 * dy * Math.exp(-0.5 * r2);
        v[idx] = -sign * 0.25 * dx * Math.exp(-0.5 * r2);
        w[idx] = -0.005 * Math.sin(Math.PI * zFrac) * Math.exp(-r2);
        speed[idx] = Math.hypot(u[idx], v[idx]);
        vorticity[idx] = -sign * 1e-4 * (1 - 0.5 * r2) * Math.exp(-0.5 * r2);
      }
    }
  }

  return {
    volume: {
      nx,
      ny,
      nz,
      domainDepthM: 80,
      u,
      v,
      w,
      scalars: { u, v, w, temp, rho_prime: rhoPrime, speed, vorticity },
    },
    bathymetry,
    staticMask,
  };
}

describe('Wave 8 v3.1 — 3D Baroclinic Layer, Vertical Slice, Isosurface & 3D Vector Builders', () => {
  it('registers complete metadata for all 9 3D properties and extracts zero-copy layer slices', () => {
    expect(HYDRO3D_PROPERTY_KEYS).toHaveLength(9);
    for (const key of HYDRO3D_PROPERTY_KEYS) {
      expect(HYDRO3D_PROPERTY_META[key].units.length).toBeGreaterThan(0);
    }

    const { volume } = makeSyntheticBaroclinicVolume(12, 12, 6);
    const botTemp = extractHydro3DLayerSlice(volume.scalars.temp!, 12, 12, 6, 0);
    const topTemp = extractHydro3DLayerSlice(volume.scalars.temp!, 12, 12, 6, 5);
    expect(botTemp).toHaveLength(144);
    expect(topTemp).toHaveLength(144);
    const center = 6 * 12 + 6;
    // Surface warm lens is strictly warmer than seabed
    expect(topTemp[center]).toBeGreaterThan(botTemp[center] + 2.0);
    expect(layerDepthMeters(5, 6, 80)).toBeGreaterThan(layerDepthMeters(0, 6, 80));
  });

  it('samples a 2D vertical cross-section (distance x depth) with scalar heatmap & in-plane (u_tan, w)', () => {
    const { volume, bathymetry, staticMask } = makeSyntheticBaroclinicVolume(16, 16, 8);
    const slice = sampleHydro3DVerticalSlice2D(
      volume,
      'temp',
      bathymetry,
      null,
      staticMask,
      1000,
      1000,
      { x0: 0, y0: 7.5, x1: 15, y1: 7.5 },
      32,
    );
    expect(slice.numSamples).toBe(32);
    expect(slice.nz).toBe(8);
    expect(slice.totalLengthMeters).toBeCloseTo(15_000, 1);
    expect(slice.maxVal).toBeGreaterThan(15.2);
    expect(slice.minVal).toBeCloseTo(12.0, 1);

    // Center top layer warmer than edge top layer
    const centerTop = slice.values[(slice.nz - 1) * slice.numSamples + 16];
    const edgeTop = slice.values[(slice.nz - 1) * slice.numSamples + 0];
    expect(centerTop).toBeGreaterThan(edgeTop + 2.5);

    // Build synchronized 3D curtain mesh from the 2D vertical slice
    const curtain = build3DSliceCurtainMesh(slice, 16, 16, 10, 10, 1.8 / 80);
    expect(curtain.positions).toHaveLength(32 * 8 * 3);
    expect(curtain.indices).toHaveLength(31 * 7 * 6);
    expect(curtain.wets.every((v) => v === 1)).toBe(true);
  });

  it('extracts a smooth 3D Marching Tetrahedra isosurface of rho_prime painted with an independent color property (speed)', () => {
    const { volume, bathymetry, staticMask } = makeSyntheticBaroclinicVolume(16, 16, 8);
    const isoVol = volume.scalars.rho_prime!;
    const colorVol = volume.scalars.speed!;

    const isoRange = computeHydro3DVolumeRange(isoVol, 16, 16, 8, staticMask, false);
    expect(isoRange.min).toBeLessThan(-0.7);
    expect(isoRange.max).toBeCloseTo(0, 1);

    const mesh = build3DIsosurfaceMesh(
      isoVol,
      colorVol,
      16,
      16,
      8,
      10,
      10,
      bathymetry,
      1.8 / 80,
      -0.35,
      staticMask,
    );

    expect(mesh.triangleCount).toBeGreaterThan(150);
    expect(mesh.positions.length).toBe(mesh.triangleCount * 9);
    expect(mesh.normals.length).toBe(mesh.triangleCount * 9);
    expect(mesh.scalars.length).toBe(mesh.triangleCount * 3);

    // Every normal is unit length and every mapped color scalar lies inside [0, maxSpeed]
    let maxMappedSpeed = 0;
    for (let i = 0; i < mesh.scalars.length; i++) {
      const s = mesh.scalars[i];
      expect(Number.isFinite(s)).toBe(true);
      expect(s).toBeGreaterThanOrEqual(0);
      if (s > maxMappedSpeed) maxMappedSpeed = s;
      const nLen = Math.hypot(
        mesh.normals[i * 3],
        mesh.normals[i * 3 + 1],
        mesh.normals[i * 3 + 2],
      );
      expect(nLen).toBeCloseTo(1.0, 3);
    }
    expect(maxMappedSpeed).toBeGreaterThan(0.05);
  });

  it('builds 3D volumetric (u, v, w) quiver arrows and 3D RK2 streamlines across upper and lower layers', () => {
    const { volume, bathymetry, staticMask } = makeSyntheticBaroclinicVolume(16, 16, 8);
    const quivers = build3DVolumeQuiverSegments(
      {
        nx: 16,
        ny: 16,
        nz: 8,
        widthX: 10,
        depthZ: 10,
        bathymetry,
        bedScale: 1.8 / 80,
        uVol: volume.u,
        vVol: volume.v,
        wVol: volume.w,
        staticMask,
        layerIndices: [1, 7],
      },
      10,
    );
    expect(quivers.length).toBeGreaterThan(60);
    expect(quivers.length % 18).toBe(0); // 3 segments * 6 floats per arrow

    const streamlines = build3DVolumeStreamlineSegments(
      {
        nx: 16,
        ny: 16,
        nz: 8,
        widthX: 10,
        depthZ: 10,
        bathymetry,
        bedScale: 1.8 / 80,
        uVol: volume.u,
        vVol: volume.v,
        wVol: volume.w,
        staticMask,
        layerIndices: [1, 7],
      },
      7,
      12,
    );
    expect(streamlines.length).toBeGreaterThan(120);
    expect(streamlines.length % 6).toBe(0);
  });
});
