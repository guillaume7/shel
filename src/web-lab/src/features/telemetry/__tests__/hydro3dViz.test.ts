import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { describe, expect, it, vi } from 'vitest';
import type { FrameEvent, Hydro3DVolumeSnapshot } from '../../../contracts';
import { TelemetryHistoryBuffer } from '../telemetryStore';

vi.hoisted(() => {
  if (typeof globalThis.matchMedia !== 'function') {
    Object.defineProperty(globalThis, 'matchMedia', {
      writable: true,
      value: () => ({
        matches: false,
        media: '',
        addEventListener: () => {},
        removeEventListener: () => {},
        addListener: () => {},
        removeListener: () => {},
      }),
    });
  }
});

import { TimeSeriesDashboard } from '../TimeSeriesDashboard';
import {
  build3DIsosurfaceMesh,
  build3DSliceCurtainMesh,
  computeHydro3DVolumeRange,
  extractHydro3DLayerSlice,
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerDepthMeters,
  layerZBoundsMeters,
  layerZMidMeters,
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

  it('records 3D APE, RPE, ΔRPE, M_num, KE & Bessel targets in TelemetryHistoryBuffer and renders 3D Energy Dashboard', () => {
    const history = new TelemetryHistoryBuffer(32);
    const makeFrame = (step: number, time: number, apeJ: number, deltaRpeJ: number, keBc: number): FrameEvent => ({
      type: 'FRAME',
      step,
      time,
      cfl: 0.25,
      unstable: false,
      stepMs: 3.2,
      fields: {},
      probeSamples: {},
      telemetry: {
        step,
        time,
        volume: 0,
        totalVolume: 2.88e10,
        kineticEnergy: 0,
        potentialEnergy: 0,
        totalEnergy: 0,
        enstrophy: 0,
        sqStrain: 0,
        okuboWeiss: 0,
        momentumU: 0,
        momentumV: 0,
        maxEta: 0,
        minEta: 0,
        maxSpeed: 0.2,
        cfl: 0.25,
        wetCellFraction: 1,
        tracerMass: 0,
      },
      hydro3dTelemetry: {
        time,
        nzMax: 20,
        baroclinicEnabled: true,
        barotropicKeJ: 1.5e7,
        baroclinicKeJ: keBc,
        peAnomJ: -9.0e10 + apeJ,
        rpeAnomJ: -9.0e10 + deltaRpeJ,
        apeJ,
        peAbsJ: 5.0e15,
        rpeAbsJ: 5.0e15 - apeJ,
        rpe0AnomJ: -9.0e10,
        ape0J: 9.0e9,
        deltaRpeJ,
        rpeMixingRateW: time > 0 ? deltaRpeJ / time : 0,
        mixedLayerDepthM: 10,
        surfaceVorticityCenterS1: -4e-5,
        bottomVorticityCenterS1: 3e-5,
        analyticalCylinder: {
          r0M: 3000,
          h0M: 10,
          deltaRhoKgM3: 0.858,
          gPrimeMs2: 0.008205,
          rdM: 2491,
          burgerNumber: 0.689,
          ape0ExactJ: 1.15e10,
          ape0WideJ: 1.19e10,
          rfM: 5100,
          rfOverR0: 1.7,
          hCenterM: 6.1,
          apeInfJ: 5.2e9,
          keInfJ: 1.5e9,
          waveLossJ: 5.2e9,
          apeRetentionFrac: 0.44,
          keConversionFrac: 0.13,
          waveLossFrac: 0.43,
        },
      },
    });

    const f0 = makeFrame(0, 0, 9.0e9, 0, 0);
    const f1 = makeFrame(60, 3600, 6.4e9, 4.5e8, 1.8e9);
    history.push(f0);
    history.push(f1);

    expect(history.ape3d).toEqual([9.0e9, 6.4e9]);
    expect(history.deltaRpe3d).toEqual([0, 4.5e8]);
    expect(history.ke3dTotal[1]).toBeCloseTo(1.815e9, -5);
    expect(history.apeInfTarget3d[1]).toBeCloseTo(5.2e9, -5);

    const html = renderToStaticMarkup(
      createElement(TimeSeriesDashboard, {
        history,
        historyVersion: 2,
        latestFrame: f1,
        probes: [],
        onAddDefaultProbe: () => {},
        onRemoveProbe: () => {},
        onOpenLexicon: () => {},
      }),
    );
    expect(html).toContain('3D APE');
    expect(html).toContain('3D RPE Mixing');
    expect(html).toContain('Θ = KE/APE');
    expect(html).toContain('3D Baroclinic Energetics: APE(t), KE(t), ΔRPE(t)');
    expect(html).toContain('Reference Potential Energy RPE(t)');
  });

  it('maps Cartesian z-level slices flush to bathymetry without sigma compression over shallow shelves', () => {
    // 80 m abyssal domain shoaling to a 24 m shelf across 80 uniform layers (1 m per layer):
    // Surface layer k=79 sits in [-1, 0], bottom active shelf layer k=56 sits in [-24, -23],
    // and bedrock layers k < 56 clip flush at zBed = -24 m (zero floating black gap).
    const [zLoTop, zHiTop] = layerZBoundsMeters(79, 80, -24, 'cartesian', 80);
    expect(zLoTop).toBeCloseTo(-1, 6);
    expect(zHiTop).toBeCloseTo(0, 6);

    const [zLoShelfBot, zHiShelfBot] = layerZBoundsMeters(56, 80, -24, 'cartesian', 80);
    expect(zLoShelfBot).toBeCloseTo(-24, 6);
    expect(zHiShelfBot).toBeCloseTo(-23, 6);

    const [zLoRock, zHiRock] = layerZBoundsMeters(40, 80, -24, 'cartesian', 80);
    expect(zHiRock - zLoRock).toBeCloseTo(0, 6);

    // Sigma grid still stretches k=0..79 linearly across [-24, 0]
    expect(layerZMidMeters(0, 80, -24, 'sigma', 80)).toBeCloseTo(-23.85, 6);
    expect(layerZMidMeters(79, 80, -24, 'sigma', 80)).toBeCloseTo(-0.15, 6);
  });
});
