import { describe, expect, it, vi } from 'vitest';
import { createDefaultScenario, type FrameEvent, type WorkerEvent } from '../../../contracts';
import { MockSimWorkerClient } from '../../../worker/mockWorkerClient';
import {
  COLORMAP_NAMES,
  DEFAULT_DRY_COLOR,
  DEFAULT_LAND_COLOR,
  DEFAULT_NAN_COLOR,
  computeFieldRange,
  getColormapLUT,
  sampleColormap,
} from '../colormaps';
import { extractBathymetryContours } from '../contours';
import {
  FrameReplayBuffer,
  TelemetryHistoryBuffer,
  bilinearSample,
  computeRequiredActiveFields,
  createNextProbe,
  sampleTransect1D,
} from '../telemetryStore';
import { createMap2DRenderer, packStaticMaskForR8 } from '../webgl2MapRenderer';

function makeSyntheticFrame(
  step: number,
  time: number,
  overrides: Partial<FrameEvent['telemetry']> = {},
  probeSamples: FrameEvent['probeSamples'] = {},
): FrameEvent {
  return {
    type: 'FRAME',
    step,
    time,
    cfl: 0.25,
    unstable: false,
    stepMs: 0.7,
    fields: {},
    probeSamples,
    telemetry: {
      step,
      time,
      volume: 1000 + step,
      totalVolume: 1e8,
      kineticEnergy: 400 + step * 2,
      potentialEnergy: 600 - step,
      totalEnergy: 1000 + step,
      enstrophy: 1e-4,
      sqStrain: 3e-5,
      okuboWeiss: -7e-5,
      momentumU: 0,
      momentumV: 0,
      maxEta: 0.5,
      minEta: -0.3,
      maxSpeed: 0.8,
      cfl: 0.25,
      wetCellFraction: 0.92,
      tracerMass: 5000,
      ...overrides,
    },
  };
}

describe('Stream 3 — Colormaps & Field Range', () => {
  it('generates valid 256-entry RGBA LUTs and CSS gradients for every scientific colormap', () => {
    for (const name of COLORMAP_NAMES) {
      const lut = getColormapLUT(name);
      expect(lut.rgba8.length).toBe(256 * 4);
      expect(lut.rgbaF32.length).toBe(256 * 4);
      expect(lut.cssGradient).toContain('linear-gradient(90deg');

      // Alpha channel must be opaque across the entire LUT
      for (let i = 0; i < 256; i++) {
        expect(lut.rgba8[i * 4 + 3]).toBe(255);
        expect(lut.rgbaF32[i * 4 + 3]).toBeCloseTo(1, 6);
        // Float LUT must match 8-bit LUT / 255
        expect(lut.rgbaF32[i * 4]).toBeCloseTo(lut.rgba8[i * 4] / 255, 5);
      }
    }
  });

  it('maps values accurately and masks NaN, Inf, dry cells, and static land distinctly', () => {
    // RdBu diverging: negative -> deep blue, zero -> light neutral, positive -> deep red
    const neg = sampleColormap('RdBu', -1, -1, 1);
    const mid = sampleColormap('RdBu', 0, -1, 1);
    const pos = sampleColormap('RdBu', 1, -1, 1);
    expect(neg[2]).toBeGreaterThan(neg[0]); // blue > red
    expect(pos[0]).toBeGreaterThan(pos[2]); // red > blue
    expect(mid[0]).toBeGreaterThan(220);
    expect(mid[1]).toBeGreaterThan(220);
    expect(mid[2]).toBeGreaterThan(220);

    // TopoBathy: d < 0 land (green/brown) vs d > 0 deep ocean (navy blue)
    const landRgb = sampleColormap('TopoBathy', -5, -10, 100);
    const deepOceanRgb = sampleColormap('TopoBathy', 90, -10, 100);
    expect(deepOceanRgb[2]).toBeGreaterThan(deepOceanRgb[0]); // blue ocean
    expect(landRgb[1]).toBeGreaterThan(landRgb[2]); // green/earth land > blue

    // NaN / Inf / dry / land masking
    expect(sampleColormap('Viridis', Number.NaN, 0, 1)).toEqual(DEFAULT_NAN_COLOR);
    expect(sampleColormap('Viridis', Number.POSITIVE_INFINITY, 0, 1)).toEqual(DEFAULT_NAN_COLOR);
    expect(sampleColormap('Viridis', 0.5, 0, 1, { isDry: true })).toEqual(DEFAULT_DRY_COLOR);
    expect(sampleColormap('Viridis', 0.5, 0, 1, { isLand: true })).toEqual(DEFAULT_LAND_COLOR);
    // Static land takes precedence over dynamic dry
    expect(sampleColormap('Viridis', 0.5, 0, 1, { isLand: true, isDry: true })).toEqual(
      DEFAULT_LAND_COLOR,
    );
  });

  it('computes auto and symmetric ranges while ignoring dry cells and NaNs', () => {
    const data = new Float32Array([Number.NaN, -0.2, 0.8, 999, -500]);
    const wetMask = new Float32Array([1, 1, 1, 0, 1]);
    const staticMask = new Uint8Array([1, 1, 1, 1, 0]);

    const autoRange = computeFieldRange(data, { wetMask, staticMask, ignoreDry: true });
    expect(autoRange.validCount).toBe(2);
    expect(autoRange.min).toBeCloseTo(-0.2, 5);
    expect(autoRange.max).toBeCloseTo(0.8, 5);

    const symRange = computeFieldRange(data, {
      wetMask,
      staticMask,
      ignoreDry: true,
      symmetric: true,
    });
    expect(symRange.min).toBeCloseTo(-0.8, 5);
    expect(symRange.max).toBeCloseTo(0.8, 5);
  });
});

describe('Stream 3 — 1D Cross-Section Transect Sampling', () => {
  it('bilinearly interpolates bathymetry, free surface eta, physical length, and dry cells accurately', () => {
    const nx = 11;
    const ny = 11;
    const dx = 1000;
    const dy = 1000;
    const bathy = new Float32Array(nx * ny);
    const eta = new Float32Array(nx * ny);
    const wetMask = new Float32Array(nx * ny);

    // Linear sloping beach: d(x, y) = 20 - 3*x (becomes land d < 0 for x >= 7)
    // Linear free surface: eta(x, y) = 0.1 * x + 0.2 * y
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        const d = 20 - 3 * i;
        bathy[idx] = d;
        const isWet = d > 0;
        wetMask[idx] = isWet ? 1 : 0;
        eta[idx] = isWet ? 0.1 * i + 0.2 * j : 0;
      }
    }

    // Verify bilinearSample at fractional midpoint (2.5, 4.5)
    expect(bilinearSample(bathy, nx, ny, 2.5, 4.5)).toBeCloseTo(20 - 3 * 2.5, 5);
    expect(bilinearSample(eta, nx, ny, 2.5, 4.5)).toBeCloseTo(0.1 * 2.5 + 0.2 * 4.5, 5);

    // Sample diagonal transect from (0, 0) to (10, 0) along bottom row (length = 10 km)
    const res = sampleTransect1D({
      nx,
      ny,
      dx,
      dy,
      bathymetry: bathy,
      eta,
      wetMask,
      endpoints: { x0: 0, y0: 0, x1: 10, y1: 0 },
      numSamples: 21,
    });

    expect(res.totalLengthMeters).toBeCloseTo(10000, 3);
    expect(res.points.length).toBe(21);

    // Start (i=0): d=20, zBed=-20, eta=0, wet=true
    expect(res.points[0].s).toBeCloseTo(0, 5);
    expect(res.points[0].d).toBeCloseTo(20, 5);
    expect(res.points[0].zBed).toBeCloseTo(-20, 5);
    expect(res.points[0].eta).toBeCloseTo(0, 5);
    expect(res.points[0].wet).toBe(true);

    // Mid-wet point (k=6 -> ix=3.0): d=11, zBed=-11, eta=0.3, H=11.3
    expect(res.points[6].ix).toBeCloseTo(3.0, 5);
    expect(res.points[6].d).toBeCloseTo(11, 5);
    expect(res.points[6].zBed).toBeCloseTo(-11, 5);
    expect(res.points[6].eta).toBeCloseTo(0.3, 5);
    expect(res.points[6].H).toBeCloseTo(11.3, 5);
    expect(res.points[6].wet).toBe(true);

    // End (i=10): d=-10 (dry beach above sea level), zBed=+10, wet=false, H=0
    const last = res.points[20];
    expect(last.s).toBeCloseTo(10000, 3);
    expect(last.d).toBeCloseTo(-10, 5);
    expect(last.zBed).toBeCloseTo(10, 5);
    expect(last.wet).toBe(false);
    expect(last.H).toBe(0);
  });

  it('extracts bathymetry contours including the d=0 shoreline on a sloping beach', () => {
    const nx = 16;
    const ny = 12;
    const bathy = new Float32Array(nx * ny);
    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        bathy[j * nx + i] = 30 - 3 * i; // crosses 0 at i = 10
      }
    }
    const levels = extractBathymetryContours(bathy, nx, ny, 5);
    expect(levels.length).toBeGreaterThanOrEqual(5);
    const shoreline = levels.find((lv) => lv.isShoreline);
    expect(shoreline).toBeDefined();
    expect(shoreline!.segments.length).toBe(ny - 1);
    for (const seg of shoreline!.segments) {
      expect(seg.x0).toBeCloseTo(10, 5);
      expect(seg.x1).toBeCloseTo(10, 5);
    }
  });
});

describe('Stream 3 — Ring-Buffer Telemetry History, Probes & Replay Buffer', () => {
  it('enforces maxPoints windowing, computes relative energy drift, and pads mid-run probes', () => {
    const history = new TelemetryHistoryBuffer(10);

    // Push 15 frames; probe p1 appears at frame 5, probe p2 becomes dry at frame 12
    for (let k = 0; k < 15; k++) {
      const samples: FrameEvent['probeSamples'] = {};
      if (k >= 5) {
        samples.p1 = {
          time: k * 25,
          eta: 0.05 * k,
          h: 100 + 0.05 * k,
          u: 0.2,
          v: -0.1,
          speed: Math.hypot(0.2, -0.1),
          pv: 1e-6,
          tracer: 0.5,
          wet: k !== 12,
        };
      }
      history.push(makeSyntheticFrame(k, k * 25, {}, samples));
    }

    // Ring window capped at 10 points (steps 5..14)
    expect(history.length).toBe(10);
    expect(history.step[0]).toBe(5);
    expect(history.step[9]).toBe(14);

    // Relative energy drift against E0 = 1000: at step 14, totalEnergy = 1014 -> +1.4%
    expect(history.relativeEnergyDrift[9]).toBeCloseTo(1.4, 5);

    // Probe p1 aligned with all 10 retained timestamps; dry frame (step 12 -> idx 7) has null eta
    expect(history.probes.p1.eta.length).toBe(10);
    expect(history.probes.p1.eta[0]).toBeCloseTo(0.25, 5);
    expect(history.probes.p1.eta[7]).toBeNull();
    expect(history.probes.p1.speed[7]).toBe(0);
    expect(history.probes.p1.eta[9]).toBeCloseTo(0.7, 5);

    // Adding a brand-new probe mid-run pads past entries with null
    const nextProbe = createNextProbe(
      [{ id: 'p1', label: 'P1', ix: 4, iy: 4, color: '#22d3ee' }],
      8,
      8,
    );
    expect(nextProbe.label).toBe('P2');
    const p2Series = history.ensureProbeSeries(nextProbe.id);
    expect(p2Series.eta.length).toBe(10);
    expect(p2Series.eta.every((v) => v === null)).toBe(true);
  });

  it('maintains bounded FrameReplayBuffer for scrubbing and avoids duplicate consecutive frames', () => {
    const replay = new FrameReplayBuffer(5);
    for (let s = 0; s < 8; s++) {
      replay.push(makeSyntheticFrame(s, s * 10));
    }
    // Re-emitting step 7 overwrites rather than duplicating
    replay.push(makeSyntheticFrame(7, 70, { maxEta: 0.99 }));

    expect(replay.length).toBe(5);
    expect(replay.get(0)?.step).toBe(3);
    expect(replay.latest()?.step).toBe(7);
    expect(replay.latest()?.telemetry.maxEta).toBeCloseTo(0.99, 5);
    expect(replay.get(-1)).toBeNull();
    expect(replay.get(99)).toBeNull();
  });

  it('streams live frames from MockSimWorkerClient into history, replay, and probe buffers', () => {
    const client = new MockSimWorkerClient();
    const scenario = createDefaultScenario();
    const history = new TelemetryHistoryBuffer(100);
    const replay = new FrameReplayBuffer(50);

    const events: WorkerEvent[] = [];
    client.subscribe((ev) => {
      events.push(ev);
      if (ev.type === 'FRAME') {
        history.push(ev);
        replay.push(ev);
      }
    });

    const probe = createNextProbe([], 20, 24);
    client.setProbes([probe]);
    client.init(scenario);
    const reqFields = computeRequiredActiveFields('curl_t', 'pv_t', true, true);
    client.step(3, reqFields);
    client.step(5, reqFields);
    client.dispose();

    expect(history.length).toBe(3); // init step 0 + step 3 + step 8
    expect(history.step).toEqual([0, 3, 8]);
    expect(history.probes[probe.id].eta.length).toBe(3);
    expect(replay.latest()?.fields.curl_t?.length).toBe(scenario.grid.nx * scenario.grid.ny);
    expect(replay.latest()?.fields.pv_t?.length).toBe(scenario.grid.nx * scenario.grid.ny);
  });
});

describe('Stream 3 — Graceful WebGL2 Fallback Behavior', () => {
  it('falls back to Canvas2D cleanly when WebGL2 context is unavailable and renders without throwing', () => {
    const canvas = document.createElement('canvas');
    canvas.width = 64;
    canvas.height = 64;

    // Simulate headless / non-GPU environment where getContext('webgl2') returns null
    const getCtxSpy = vi.spyOn(canvas, 'getContext').mockImplementation((contextId: string) => {
      if (contextId === 'webgl2') return null;
      return null;
    });

    const backend = createMap2DRenderer(canvas, true);
    expect(backend.mode).toBe('canvas2d');

    const nx = 8;
    const ny = 8;
    const field = new Float32Array(nx * ny).map((_, i) => Math.sin(i * 0.2));
    const wetMask = new Float32Array(nx * ny).fill(1);
    const staticMask = new Uint8Array(nx * ny).fill(1);
    wetMask[0] = 0;
    staticMask[1] = 0;

    expect(() =>
      backend.render({
        nx,
        ny,
        field,
        wetMask,
        staticMask,
        colormap: 'RdBu',
        min: -1,
        max: 1,
        showDryLandHatch: true,
        maskDryCells: true,
      }),
    ).not.toThrow();

    expect(() => backend.dispose()).not.toThrow();
    getCtxSpy.mockRestore();
  });

  it('writes Y-flipped RGBA pixels with dry/land colors in Canvas2D fallback when 2D context is present', () => {
    const nx = 4;
    const ny = 2;
    let capturedImageData: { data: Uint8ClampedArray; width: number; height: number } | null = null;
    const drawImage = vi.fn();
    const putImageData = vi.fn((img: { data: Uint8ClampedArray; width: number; height: number }) => {
      capturedImageData = img;
    });
    const fake2DCtx = {
      fillStyle: '',
      imageSmoothingEnabled: true,
      fillRect: vi.fn(),
      drawImage,
      putImageData,
      createImageData: (w: number, h: number) => ({
        width: w,
        height: h,
        data: new Uint8ClampedArray(w * h * 4),
      }),
    };

    const origCreateElement = document.createElement.bind(document);
    const createSpy = vi.spyOn(document, 'createElement').mockImplementation(((tagName: string) => {
      const el = origCreateElement(tagName);
      if (tagName.toLowerCase() === 'canvas') {
        vi.spyOn(el as HTMLCanvasElement, 'getContext').mockImplementation((id: string) =>
          id === '2d' ? (fake2DCtx as unknown as CanvasRenderingContext2D) : null,
        );
      }
      return el;
    }) as typeof document.createElement);

    const canvas = document.createElement('canvas');
    canvas.width = 40;
    canvas.height = 20;

    const backend = createMap2DRenderer(canvas, true);
    expect(backend.mode).toBe('canvas2d');

    // j=0 (South -> bottom image row 1): cell (0,0) = dry, cell (1,0) = land, cells (2..3,0) = +1
    // j=1 (North -> top image row 0): all -1
    const field = new Float32Array([0, 0, 1, 1, -1, -1, -1, -1]);
    const wetMask = new Float32Array([0, 1, 1, 1, 1, 1, 1, 1]);
    const staticMask = new Uint8Array([1, 0, 1, 1, 1, 1, 1, 1]);

    backend.render({
      nx,
      ny,
      field,
      wetMask,
      staticMask,
      colormap: 'RdBu',
      min: -1,
      max: 1,
      showDryLandHatch: false,
      maskDryCells: true,
    });

    expect(putImageData).toHaveBeenCalledTimes(1);
    expect(drawImage).toHaveBeenCalledTimes(1);
    expect(capturedImageData).not.toBeNull();
    const px = capturedImageData!.data;

    // Top row (imgRow=0 -> j=1 North -> value -1 -> cool blue in RdBu): pixel (0,0)
    expect(px[2]).toBeGreaterThan(px[0]);
    // Bottom row (imgRow=1 -> j=0 South): pixel (0,1) is dry, pixel (1,1) is land, pixel (2,1) is +1 (red)
    const dryOff = (1 * nx + 0) * 4;
    const landOff = (1 * nx + 1) * 4;
    const redOff = (1 * nx + 2) * 4;
    expect([px[dryOff], px[dryOff + 1], px[dryOff + 2], px[dryOff + 3]]).toEqual(DEFAULT_DRY_COLOR);
    expect([px[landOff], px[landOff + 1], px[landOff + 2], px[landOff + 3]]).toEqual(DEFAULT_LAND_COLOR);
    expect(px[redOff]).toBeGreaterThan(px[redOff + 2]);

    backend.dispose();
    createSpy.mockRestore();
  });

  it('scales binary 0/1 staticMask to 0/255 for WebGL2 gl.R8 normalized sampling', () => {
    const raw = new Uint8Array([0, 1, 1, 0, 1]);
    const packed = packStaticMaskForR8(raw);
    expect(Array.from(packed)).toEqual([0, 255, 255, 0, 255]);
    // Reuses scratch buffer in place when length matches
    const reused = packStaticMaskForR8(new Uint8Array([1, 0, 0, 1, 0]), packed);
    expect(reused).toBe(packed);
    expect(Array.from(reused)).toEqual([255, 0, 0, 255, 0]);
  });

  it('preserves vivid colormap scaling for ultra-small Okubo-Weiss values (~1e-12 to 1e-18 s^-2)', () => {
    const owField = new Float32Array([-2.8e-10, -1.5e-11, 0, 3.2e-11, 1.4e-10]);
    const range = computeFieldRange(owField, { symmetric: true });
    expect(range.min).toBeCloseTo(-2.8e-10, 15);
    expect(range.max).toBeCloseTo(2.8e-10, 15);

    const negColor = sampleColormap('OkuboWeiss', -2.8e-10, range.min, range.max);
    const zeroColor = sampleColormap('OkuboWeiss', 0, range.min, range.max);
    const posColor = sampleColormap('OkuboWeiss', 2.8e-10, range.min, range.max);

    // Negative W (vorticity eddy core) -> blue/cyan; Positive W (strain) -> red/amber; distinct from neutral slate!
    expect(negColor[2]).toBeGreaterThan(negColor[0]);
    expect(posColor[0]).toBeGreaterThan(posColor[2]);
    expect(negColor).not.toEqual(zeroColor);
    expect(posColor).not.toEqual(zeroColor);
  });
});
