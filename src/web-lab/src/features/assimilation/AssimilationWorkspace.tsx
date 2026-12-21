import { useCallback, useEffect, useRef, useState } from 'react';
import {
  Activity,
  Crosshair,
  Globe2,
  Layers,
  Pause,
  Play,
  Radar,
  RefreshCw,
  Satellite,
  Sparkles,
  StepForward,
  Target,
} from 'lucide-react';
import initWasm, { DataAssimilationLab, type InitOutput } from '../../wasm-pkg/shel_wasm_engine.js';
import { createDefaultScenario } from '../../contracts';
import { getColormapLUT, type ColormapName } from '../telemetry/colormaps';
import { reportMissionAchievement } from '../missions';

interface EnkfTelemetry {
  step: number;
  time: number;
  ensembleSize: number;
  assimilationCount: number;
  obsCount: number;
  rmseFreeEta: number;
  rmseEnkfEta: number;
  spreadEnkfEta: number;
  rmseFreeU: number;
  rmseEnkfU: number;
  errorReductionPct: number;
  innovationRms: number;
  satelliteTrackCol: number;
}

interface ObsSite {
  ix: number;
  iy: number;
  var: 'eta' | 'tracer';
}

interface AdjointSummary {
  mode: 'surge_sensitivity' | 'source_inversion';
  nSteps: number;
  targetIx: number;
  targetIy: number;
  peakIx: number;
  peakIy: number;
  peakSensitivity: number;
  totalTimeS: number;
  dotProductRelErr: number;
}

interface HistoryPoint {
  step: number;
  rmseFree: number;
  rmseEnkf: number;
  spread: number;
}

interface FourDVarSummary {
  iteration: number;
  costJ: number;
  initialCostJ: number;
  costReductionPct: number;
  gradNorm: number;
  rmseInit: number;
  rmseInitInitial: number;
  initReductionPct: number;
  nObsSites: number;
  windowSteps: number;
  costHistory: number[];
}

interface PlanetaryEnkfTelemetry {
  step: number;
  nlon: number;
  nlat: number;
  nMembers: number;
  locDeg: number;
  inflation: number;
  obsSigma: number;
  satLonDeg: number;
  satLatDeg: number;
  swathLonsDeg: number[];
  swathLatsDeg: number[];
  freeRmse: number;
  enkfRmse: number;
  spreadRms: number;
  reductionPct: number;
  assimilationCycles: number;
}

type StudioSubMode = 'enkf' | 'adjoint' | 'fourdvar' | 'planetary_enkf';
type AdjointMode = 'surge_sensitivity' | 'source_inversion';

/** Render a global (nlon x nlat) field onto a 100% CPU-friendly 3D Orthographic Canvas2D Globe. */
function drawPlanetaryOrthoGlobe(
  canvas: HTMLCanvasElement | null,
  data: Float32Array | null,
  nlon: number,
  nlat: number,
  cmapName: ColormapName,
  symmetric: boolean,
  lon0: number,
  lat0: number,
  swath?: { lonsDeg: number[]; latsDeg: number[] },
) {
  if (!canvas || !data || data.length !== nlon * nlat) return;
  const w = 240;
  const h = 240;
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const ctx = canvas.getContext('2d');
  if (!ctx) return;

  let minV = Infinity;
  let maxV = -Infinity;
  for (let k = 0; k < data.length; k += 1) {
    const v = data[k];
    if (Number.isFinite(v)) {
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
  }
  if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
    minV = -1;
    maxV = 1;
  }
  if (symmetric) {
    const m = Math.max(Math.abs(minV), Math.abs(maxV), 0.15);
    minV = -m;
    maxV = m;
  } else if (Math.abs(maxV - minV) < 1e-6) {
    maxV = minV + 1;
  }
  const span = maxV - minV;
  const lut = getColormapLUT(cmapName).rgba8;

  const img = ctx.createImageData(w, h);
  const out = img.data;
  const cx = w * 0.5;
  const cy = h * 0.5;
  const rad = Math.min(w, h) * 0.44;
  const invRad = 1 / rad;
  const clon0 = Math.cos(lon0);
  const slon0 = Math.sin(lon0);
  const clat0 = Math.cos(lat0);
  const slat0 = Math.sin(lat0);
  const fx = clat0 * clon0;
  const fy = clat0 * slon0;
  const fz = slat0;
  const rx = -slon0;
  const ry = clon0;
  const ux = -slat0 * clon0;
  const uy = -slat0 * slon0;
  const uz = clat0;

  for (let py = 0; py < h; py += 1) {
    const ny = (cy - py) * invRad;
    for (let px = 0; px < w; px += 1) {
      const nx = (px - cx) * invRad;
      const r2 = nx * nx + ny * ny;
      const o = (py * w + px) * 4;
      if (r2 > 1) {
        const glow = r2 < 1.18 ? Math.exp(-(r2 - 1) * 18) * 0.35 : 0;
        out[o] = Math.round(2 + glow * 56);
        out[o + 1] = Math.round(6 + glow * 160);
        out[o + 2] = Math.round(23 + glow * 230);
        out[o + 3] = 255;
        continue;
      }
      const nz = Math.sqrt(1 - r2);
      const gx = nx * rx + ny * ux + nz * fx;
      const gy = nx * ry + ny * uy + nz * fy;
      const gz = ny * uz + nz * fz;
      const lon = Math.atan2(gy, gx);
      const lat = Math.asin(Math.max(-1, Math.min(1, gz)));
      const fi = ((lon + Math.PI) / (2 * Math.PI)) * nlon - 0.5;
      const fj = ((lat + 0.5 * Math.PI) / Math.PI) * nlat - 0.5;
      const i0 = ((Math.floor(fi) % nlon) + nlon) % nlon;
      const i1 = (i0 + 1) % nlon;
      const j0 = Math.max(0, Math.min(nlat - 1, Math.floor(fj)));
      const j1 = Math.max(0, Math.min(nlat - 1, j0 + 1));
      const tx = fi - Math.floor(fi);
      const ty = Math.max(0, Math.min(1, fj - j0));
      const v00 = data[j0 * nlon + i0];
      const v10 = data[j0 * nlon + i1];
      const v01 = data[j1 * nlon + i0];
      const v11 = data[j1 * nlon + i1];
      const v = (1 - tx) * (1 - ty) * v00 + tx * (1 - ty) * v10 + (1 - tx) * ty * v01 + tx * ty * v11;
      const t = Math.max(0, Math.min(1, (v - minV) / span));
      const li = Math.min(255, Math.floor(t * 255)) * 4;
      const shade = 0.52 + 0.52 * Math.max(0, 0.3 * nx + 0.35 * ny + 0.88 * nz);
      const rim = Math.pow(1 - nz, 3) * 0.38;
      out[o] = Math.min(255, Math.round(lut[li] * shade + rim * 85));
      out[o + 1] = Math.min(255, Math.round(lut[li + 1] * shade + rim * 195));
      out[o + 2] = Math.min(255, Math.round(lut[li + 2] * shade + rim * 245));
      out[o + 3] = 255;
    }
  }
  ctx.putImageData(img, 0, 0);

  // Equator graticule
  ctx.strokeStyle = 'rgba(56, 189, 248, 0.35)';
  ctx.lineWidth = 1;
  ctx.beginPath();
  let started = false;
  for (let k = 0; k <= 90; k += 1) {
    const lon = (k / 90) * Math.PI * 2;
    const gx = Math.cos(lon);
    const gy = Math.sin(lon);
    if (gx * fx + gy * fy > 0) {
      const sx = cx + (gx * rx + gy * ry) * rad;
      const sy = cy - (gx * ux + gy * uy) * rad;
      if (!started) {
        ctx.moveTo(sx, sy);
        started = true;
      } else {
        ctx.lineTo(sx, sy);
      }
    } else {
      started = false;
    }
  }
  ctx.stroke();

  // Polar-orbiting satellite swath overlay
  if (swath && swath.lonsDeg.length > 0) {
    for (let k = 0; k < swath.lonsDeg.length; k += 1) {
      const lon = (swath.lonsDeg[k] * Math.PI) / 180;
      const lat = (swath.latsDeg[k] * Math.PI) / 180;
      const gx = Math.cos(lat) * Math.cos(lon);
      const gy = Math.cos(lat) * Math.sin(lon);
      const gz = Math.sin(lat);
      if (gx * fx + gy * fy + gz * fz > 0.02) {
        const sx = cx + (gx * rx + gy * ry) * rad;
        const sy = cy - (gx * ux + gy * uy + gz * uz) * rad;
        ctx.beginPath();
        ctx.arc(sx, sy, k === 0 ? 5 : 3.2, 0, Math.PI * 2);
        ctx.fillStyle = k === 0 ? '#fde047' : 'rgba(250, 204, 21, 0.85)';
        ctx.fill();
        ctx.strokeStyle = '#0f172a';
        ctx.lineWidth = 1.2;
        ctx.stroke();
      }
    }
  }
}

function makeDefaultOsseScenario() {
  const base = createDefaultScenario();
  return {
    ...base,
    id: 'da-osse-geostrophic',
    name: 'OSSE Geostrophic Adjustment',
    grid: { nx: 40, ny: 40, dx: 2000, dy: 2000, xOrigin: 0, yOrigin: 0 },
    time: { dt: 4.0, numSteps: 600, asselinNu: 0.0, integrator: 'rk2_heun' as const },
    physics: {
      ...base.physics,
      coriolis: { enabled: true, mode: 'f_plane' as const, f0: 1.0e-4, beta: 0, latitudeDeg: 43.3 },
      viscosity: { enabled: true, nu: 35.0, scheme: 'laplacian_matlab' as const },
    },
    boundaryConditions: {
      ...base.boundaryConditions,
      sides: {
        north: { ...base.boundaryConditions.sides.north, kind: 'closed_freeslip' as const },
        south: { ...base.boundaryConditions.sides.south, kind: 'closed_freeslip' as const },
        east: { ...base.boundaryConditions.sides.east, kind: 'closed_freeslip' as const },
        west: { ...base.boundaryConditions.sides.west, kind: 'closed_freeslip' as const },
      },
    },
    bathymetry: { preset: 'flat' as const, params: { depth0: 100 } },
    initialElevation: { preset: 'gaussian' as const, params: { amp: 0.55, sigma: 11000 } },
    initialVelocity: { preset: 'zero' as const, params: {} },
  };
}

function drawScalarField(
  canvas: HTMLCanvasElement | null,
  data: Float32Array | null,
  nx: number,
  ny: number,
  cmapName: ColormapName,
  symmetric: boolean,
  overlay?: {
    buoys?: ObsSite[];
    satCol?: number | null;
    target?: { ix: number; iy: number; color: string; label: string };
    peak?: { ix: number; iy: number; color: string; label: string };
    leak?: { ix: number; iy: number; color: string; label: string };
  },
) {
  if (!canvas || !data || data.length !== nx * ny) return;
  const w = 240;
  const h = 240;
  if (canvas.width !== w || canvas.height !== h) {
    canvas.width = w;
    canvas.height = h;
  }
  const ctx = canvas.getContext('2d');
  if (!ctx) return;

  let minV = Infinity;
  let maxV = -Infinity;
  for (let k = 0; k < data.length; k += 1) {
    const v = data[k];
    if (Number.isFinite(v)) {
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
  }
  if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
    minV = -1;
    maxV = 1;
  }
  if (symmetric) {
    const m = Math.max(Math.abs(minV), Math.abs(maxV), 1e-6);
    minV = -m;
    maxV = m;
  } else if (Math.abs(maxV - minV) < 1e-9) {
    maxV = minV + 1;
  }
  const span = maxV - minV;
  const lut = getColormapLUT(cmapName).rgba8;

  const off = ctx.createImageData(nx, ny);
  for (let j = 0; j < ny; j += 1) {
    const srcRow = (ny - 1 - j) * nx; // North up
    const dstRow = j * nx;
    for (let i = 0; i < nx; i += 1) {
      const v = data[srcRow + i];
      const t = Math.max(0, Math.min(1, (v - minV) / span));
      const li = Math.min(255, Math.floor(t * 255)) * 4;
      const o = (dstRow + i) * 4;
      off.data[o] = lut[li];
      off.data[o + 1] = lut[li + 1];
      off.data[o + 2] = lut[li + 2];
      off.data[o + 3] = 255;
    }
  }
  const tmp = document.createElement('canvas');
  tmp.width = nx;
  tmp.height = ny;
  tmp.getContext('2d')?.putImageData(off, 0, 0);
  ctx.imageSmoothingEnabled = true;
  ctx.drawImage(tmp, 0, 0, w, h);

  const sx = (ix: number) => ((ix + 0.5) / nx) * w;
  const sy = (iy: number) => ((ny - 1 - iy + 0.5) / ny) * h;

  if (overlay?.satCol !== null && overlay?.satCol !== undefined) {
    ctx.strokeStyle = 'rgba(250, 204, 21, 0.85)';
    ctx.lineWidth = 1.8;
    ctx.setLineDash([4, 3]);
    ctx.beginPath();
    for (let k = 0; k < 8; k += 1) {
      const iy = Math.min(ny - 1, Math.floor((k * ny) / 8 + ny / 16));
      const ix = (overlay.satCol + k * 2) % nx;
      if (k === 0) ctx.moveTo(sx(ix), sy(iy));
      else ctx.lineTo(sx(ix), sy(iy));
    }
    ctx.stroke();
    ctx.setLineDash([]);
  }

  if (overlay?.buoys) {
    for (const b of overlay.buoys) {
      const x = sx(b.ix);
      const y = sy(b.iy);
      ctx.beginPath();
      ctx.arc(x, y, 4.5, 0, Math.PI * 2);
      ctx.fillStyle = '#fde047';
      ctx.fill();
      ctx.strokeStyle = '#0f172a';
      ctx.lineWidth = 1.5;
      ctx.stroke();
    }
  }

  const drawMarker = (m?: { ix: number; iy: number; color: string; label: string }) => {
    if (!m) return;
    const x = sx(m.ix);
    const y = sy(m.iy);
    ctx.beginPath();
    ctx.arc(x, y, 6, 0, Math.PI * 2);
    ctx.strokeStyle = m.color;
    ctx.lineWidth = 2.2;
    ctx.stroke();
    ctx.fillStyle = m.color;
    ctx.font = 'bold 10px monospace';
    ctx.fillText(m.label, Math.min(w - 42, x + 8), Math.max(12, y - 4));
  };
  drawMarker(overlay?.leak);
  drawMarker(overlay?.target);
  drawMarker(overlay?.peak);
}

export function AssimilationWorkspace() {
  const [subMode, setSubMode] = useState<StudioSubMode>(() => {
    if (typeof window !== 'undefined') {
      const requested = window.sessionStorage.getItem('shel-da-initial-submode') as StudioSubMode | null;
      if (requested && ['enkf', 'adjoint', 'fourdvar', 'planetary_enkf'].includes(requested)) {
        window.sessionStorage.removeItem('shel-da-initial-submode');
        return requested;
      }
    }
    return 'enkf';
  });
  const [wasmReady, setWasmReady] = useState(false);
  const [running, setRunning] = useState(false);
  const [autoAssimilate, setAutoAssimilate] = useState(true);
  const [ensembleSize, setEnsembleSize] = useState(12);
  const [locRadius, setLocRadius] = useState(9);
  const [inflation, setInflation] = useState(1.05);
  const [obsSigma, setObsSigma] = useState(0.02);
  const [satSwath, setSatSwath] = useState(true);

  const [telemetry, setTelemetry] = useState<EnkfTelemetry | null>(null);
  const [obsSites, setObsSites] = useState<ObsSite[]>([]);
  const [history, setHistory] = useState<HistoryPoint[]>([]);

  // Adjoint Lab state
  const [adjointMode, setAdjointMode] = useState<AdjointMode>('source_inversion');
  const [adjSteps, setAdjSteps] = useState(32);
  const [targetPt, setTargetPt] = useState<{ ix: number; iy: number }>({ ix: 28, iy: 20 });
  const [leakPt, setLeakPt] = useState<{ ix: number; iy: number }>({ ix: 14, iy: 20 });
  const [adjSummary, setAdjSummary] = useState<AdjointSummary | null>(null);

  // 4D-Var Variational Inversion state
  const [fdvSummary, setFdvSummary] = useState<FourDVarSummary | null>(null);
  const fdvTrueCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const fdvGuessCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const fdvErrCanvasRef = useRef<HTMLCanvasElement | null>(null);

  // Planetary Globe EnKF state
  const [pRunning, setPRunning] = useState(false);
  const [pLocDeg, setPLocDeg] = useState(35);
  const [pInflation, setPInflation] = useState(1.05);
  const [pObsSigma, setPObsSigma] = useState(0.04);
  const [pTelemetry, setPTelemetry] = useState<PlanetaryEnkfTelemetry | null>(null);
  const [pHistory, setPHistory] = useState<HistoryPoint[]>([]);
  const [pAngles, setPAngles] = useState<{ lon0: number; lat0: number }>({ lon0: -0.4, lat0: 0.25 });
  const pDragRef = useRef<{ x: number; y: number; lon0: number; lat0: number } | null>(null);
  const pTruthCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const pFreeCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const pEnkfCanvasRef = useRef<HTMLCanvasElement | null>(null);

  const wasmRef = useRef<InitOutput | null>(null);
  const labRef = useRef<DataAssimilationLab | null>(null);
  const truthCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const freeCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const enkfCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const spreadCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const plumeCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const adjCanvasRef = useRef<HTMLCanvasElement | null>(null);

  const extractField = useCallback((kind: number): Float32Array | null => {
    const lab = labRef.current;
    const wasm = wasmRef.current;
    if (!lab || !wasm) return null;
    const ptr = lab.pack_field_f32(kind);
    const len = lab.field_f32_len();
    const out = new Float32Array(len);
    out.set(new Float32Array(wasm.memory.buffer, ptr, len));
    return out;
  }, []);

  const renderEnkfCanvases = useCallback(
    (sites: ObsSite[], tel: EnkfTelemetry) => {
      const lab = labRef.current;
      if (!lab) return;
      const nx = lab.nx();
      const ny = lab.ny();
      drawScalarField(truthCanvasRef.current, extractField(0), nx, ny, 'RdBu', true);
      drawScalarField(freeCanvasRef.current, extractField(1), nx, ny, 'RdBu', true);
      drawScalarField(enkfCanvasRef.current, extractField(2), nx, ny, 'RdBu', true, {
        buoys: sites,
        satCol: satSwath ? tel.satelliteTrackCol : null,
      });
      drawScalarField(spreadCanvasRef.current, extractField(3), nx, ny, 'Thermal', false);
    },
    [extractField, satSwath],
  );

  const runAdjointNow = useCallback(
    (mode: AdjointMode, tgt: { ix: number; iy: number }, leak: { ix: number; iy: number }, steps: number) => {
      const lab = labRef.current;
      if (!lab) return;
      const raw =
        mode === 'surge_sensitivity'
          ? lab.run_surge_adjoint_json(tgt.ix, tgt.iy, steps)
          : lab.run_source_inversion_json(leak.ix, leak.iy, tgt.ix, tgt.iy, steps);
      const summary = JSON.parse(raw) as AdjointSummary;
      setAdjSummary(summary);
      const nx = lab.nx();
      const ny = lab.ny();
      if (mode === 'source_inversion') {
        drawScalarField(plumeCanvasRef.current, extractField(6), nx, ny, 'Thermal', false, {
          leak: { ix: leak.ix, iy: leak.iy, color: '#ef4444', label: 'LEAK' },
          target: { ix: tgt.ix, iy: tgt.iy, color: '#38bdf8', label: 'SENSOR' },
        });
        drawScalarField(adjCanvasRef.current, extractField(5), nx, ny, 'Viridis', false, {
          leak: { ix: leak.ix, iy: leak.iy, color: '#ef4444', label: 'TRUE' },
          peak: { ix: summary.peakIx, iy: summary.peakIy, color: '#4ade80', label: 'FOUND' },
          target: { ix: tgt.ix, iy: tgt.iy, color: '#38bdf8', label: 'SENSOR' },
        });
        if (summary.dotProductRelErr < 1e-12) {
          reportMissionAchievement(
            'mission-adjoint-leak',
            `Dot-product err ${summary.dotProductRelErr.toExponential(2)}, peak (${summary.peakIx}, ${summary.peakIy})`,
          );
        }
      } else {
        drawScalarField(plumeCanvasRef.current, extractField(0), nx, ny, 'RdBu', true, {
          target: { ix: tgt.ix, iy: tgt.iy, color: '#fde047', label: 'HARBOR' },
        });
        drawScalarField(adjCanvasRef.current, extractField(5), nx, ny, 'RdBu', true, {
          target: { ix: tgt.ix, iy: tgt.iy, color: '#fde047', label: 'HARBOR' },
          peak: { ix: summary.peakIx, iy: summary.peakIy, color: '#4ade80', label: 'MAX ∂J' },
        });
      }
    },
    [extractField],
  );

  const initLab = useCallback(
    (mSize = ensembleSize) => {
      if (!wasmRef.current) return;
      labRef.current?.free();
      const sc = makeDefaultOsseScenario();
      const lab = new DataAssimilationLab(
        JSON.stringify(sc),
        JSON.stringify({
          ensembleSize: mSize,
          obsSigma,
          locRadiusCells: locRadius,
          inflation,
          initialBiasEta: -0.09,
          initialSpreadEta: 0.14,
          initialShiftXCells: 5,
          initialShiftYCells: -4,
          satelliteSwath: satSwath,
          seed: 20260501,
        }),
      );
      labRef.current = lab;
      const sites = JSON.parse(lab.obs_sites_json()) as ObsSite[];
      const tel = JSON.parse(lab.telemetry_json()) as EnkfTelemetry;
      setObsSites(sites);
      setTelemetry(tel);
      setHistory([{ step: tel.step, rmseFree: tel.rmseFreeEta, rmseEnkf: tel.rmseEnkfEta, spread: tel.spreadEnkfEta }]);
      renderEnkfCanvases(sites, tel);
      runAdjointNow(adjointMode, targetPt, leakPt, adjSteps);
    },
    [ensembleSize, obsSigma, locRadius, inflation, satSwath, renderEnkfCanvases, runAdjointNow, adjointMode, targetPt, leakPt, adjSteps],
  );

  useEffect(() => {
    let mounted = true;
    const wasmUrl = new URL('../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    initWasm({ module_or_path: wasmUrl }).then((exports) => {
      if (!mounted) return;
      wasmRef.current = exports;
      setWasmReady(true);
    });
    return () => {
      mounted = false;
      labRef.current?.free();
      labRef.current = null;
    };
  }, []);

  useEffect(() => {
    if (wasmReady) {
      initLab(ensembleSize);
    }
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [wasmReady]);

  useEffect(() => {
    labRef.current?.update_enkf_params(obsSigma, locRadius, inflation, satSwath);
  }, [obsSigma, locRadius, inflation, satSwath]);

  const stepAndMaybeAssimilate = useCallback(
    (steps: number, forceAssimilate = false) => {
      const lab = labRef.current;
      if (!lab) return;
      if (steps > 0) lab.step_n(steps);
      if (forceAssimilate || autoAssimilate) {
        lab.assimilate_now();
      }
      const tel = JSON.parse(lab.telemetry_json()) as EnkfTelemetry;
      setTelemetry(tel);
      setHistory((prev) => [
        ...prev.slice(-80),
        { step: tel.step, rmseFree: tel.rmseFreeEta, rmseEnkf: tel.rmseEnkfEta, spread: tel.spreadEnkfEta },
      ]);
      renderEnkfCanvases(obsSites, tel);
      if (tel.assimilationCount >= 3 && tel.errorReductionPct >= 60) {
        reportMissionAchievement(
          'mission-enkf-osse',
          `EnKF RMSE ${tel.errorReductionPct.toFixed(1)}%↓ (u RMSE ${tel.rmseFreeU.toFixed(3)}→${tel.rmseEnkfU.toFixed(3)} m/s)`,
        );
      }
    },
    [autoAssimilate, obsSites, renderEnkfCanvases],
  );

  // 4D-Var callbacks
  const renderFourDVarCanvases = useCallback(() => {
    const lab = labRef.current;
    if (!lab) return;
    const nx = lab.nx();
    const ny = lab.ny();
    drawScalarField(fdvTrueCanvasRef.current, extractField(8), nx, ny, 'RdBu', true);
    drawScalarField(fdvGuessCanvasRef.current, extractField(9), nx, ny, 'RdBu', true);
    drawScalarField(fdvErrCanvasRef.current, extractField(10), nx, ny, 'RdBu', true);
  }, [extractField]);

  const resetFourDVar = useCallback(() => {
    const lab = labRef.current;
    if (!lab) return;
    const sum = JSON.parse(lab.reset_fourdvar_json()) as FourDVarSummary;
    setFdvSummary(sum);
    renderFourDVarCanvases();
  }, [renderFourDVarCanvases]);

  const stepFourDVar = useCallback(
    (iters: number) => {
      const lab = labRef.current;
      if (!lab) return;
      const sum = JSON.parse(lab.step_fourdvar_json(iters)) as FourDVarSummary;
      setFdvSummary(sum);
      renderFourDVarCanvases();
      if (sum.costReductionPct >= 90 && sum.initReductionPct >= 45) {
        reportMissionAchievement(
          'mission-4dvar-reconstruct',
          `Cost J ${sum.costReductionPct.toFixed(1)}%↓, Init RMSE ${sum.initReductionPct.toFixed(1)}%↓ in ${sum.iteration} CG iters`,
        );
      }
    },
    [renderFourDVarCanvases],
  );

  // Planetary Globe EnKF callbacks
  const renderPlanetaryGlobes = useCallback(
    (tel: PlanetaryEnkfTelemetry, angles = pAngles) => {
      const swath = { lonsDeg: tel.swathLonsDeg, latsDeg: tel.swathLatsDeg };
      drawPlanetaryOrthoGlobe(
        pTruthCanvasRef.current,
        extractField(11),
        tel.nlon,
        tel.nlat,
        'RdBu',
        true,
        angles.lon0,
        angles.lat0,
      );
      drawPlanetaryOrthoGlobe(
        pFreeCanvasRef.current,
        extractField(12),
        tel.nlon,
        tel.nlat,
        'RdBu',
        true,
        angles.lon0,
        angles.lat0,
      );
      drawPlanetaryOrthoGlobe(
        pEnkfCanvasRef.current,
        extractField(13),
        tel.nlon,
        tel.nlat,
        'RdBu',
        true,
        angles.lon0,
        angles.lat0,
        swath,
      );
    },
    [extractField, pAngles],
  );

  const resetPlanetaryEnkf = useCallback(() => {
    const lab = labRef.current;
    if (!lab) return;
    const tel = JSON.parse(lab.init_planetary_enkf_json(18, pLocDeg, pInflation, pObsSigma)) as PlanetaryEnkfTelemetry;
    setPTelemetry(tel);
    setPHistory([{ step: tel.step, rmseFree: tel.freeRmse, rmseEnkf: tel.enkfRmse, spread: tel.spreadRms }]);
    renderPlanetaryGlobes(tel);
  }, [pLocDeg, pInflation, pObsSigma, renderPlanetaryGlobes]);

  const stepPlanetaryEnkf = useCallback(
    (nSteps = 2) => {
      const lab = labRef.current;
      if (!lab) return;
      const tel = JSON.parse(lab.step_planetary_enkf_json(nSteps)) as PlanetaryEnkfTelemetry;
      setPTelemetry(tel);
      setPHistory((prev) => [
        ...prev.slice(-80),
        { step: tel.step, rmseFree: tel.freeRmse, rmseEnkf: tel.enkfRmse, spread: tel.spreadRms },
      ]);
      renderPlanetaryGlobes(tel);
      if (tel.reductionPct >= 50) {
        reportMissionAchievement(
          'mission-planetary-enkf',
          `Global RMSE ${tel.reductionPct.toFixed(1)}%↓ after ${tel.assimilationCycles} orbital cycles`,
        );
      }
    },
    [renderPlanetaryGlobes],
  );

  useEffect(() => {
    if (subMode === 'fourdvar' && labRef.current) {
      if (!fdvSummary) resetFourDVar();
      else renderFourDVarCanvases();
    }
  }, [subMode, fdvSummary, resetFourDVar, renderFourDVarCanvases]);

  useEffect(() => {
    if (subMode === 'planetary_enkf' && labRef.current) {
      if (!pTelemetry) resetPlanetaryEnkf();
      else renderPlanetaryGlobes(pTelemetry, pAngles);
    }
  }, [subMode, pTelemetry, pAngles, resetPlanetaryEnkf, renderPlanetaryGlobes]);

  useEffect(() => {
    labRef.current?.update_planetary_enkf_params(pLocDeg, pInflation, pObsSigma);
  }, [pLocDeg, pInflation, pObsSigma]);

  useEffect(() => {
    if (!pRunning || subMode !== 'planetary_enkf') return;
    const id = window.setInterval(() => {
      stepPlanetaryEnkf(2);
    }, 180);
    return () => window.clearInterval(id);
  }, [pRunning, subMode, stepPlanetaryEnkf]);

  useEffect(() => {
    if (!running || subMode !== 'enkf') return;
    const id = window.setInterval(() => {
      stepAndMaybeAssimilate(6, false);
    }, 180);
    return () => window.clearInterval(id);
  }, [running, subMode, stepAndMaybeAssimilate]);

  useEffect(() => {
    if (subMode === 'adjoint' && labRef.current) {
      runAdjointNow(adjointMode, targetPt, leakPt, adjSteps);
    }
  }, [subMode, adjointMode, targetPt, leakPt, adjSteps, runAdjointNow]);

  const handleEnkfCanvasClick = (e: React.MouseEvent<HTMLCanvasElement>) => {
    const lab = labRef.current;
    if (!lab) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const nx = lab.nx();
    const ny = lab.ny();
    const ix = Math.max(1, Math.min(nx - 2, Math.floor(((e.clientX - rect.left) / rect.width) * nx)));
    const iy = Math.max(1, Math.min(ny - 2, ny - 1 - Math.floor(((e.clientY - rect.top) / rect.height) * ny)));

    // Remove nearby buoy if clicked close, else deploy new virtual mooring
    const existingIdx = obsSites.findIndex((s) => Math.hypot(s.ix - ix, s.iy - iy) < 2.5);
    const next =
      existingIdx >= 0
        ? obsSites.filter((_, idx) => idx !== existingIdx)
        : [...obsSites, { ix, iy, var: 'eta' as const }];
    lab.set_obs_sites_json(JSON.stringify(next));
    setObsSites(next);
    if (telemetry) renderEnkfCanvases(next, telemetry);
  };

  const handleAdjointCanvasClick = (
    e: React.MouseEvent<HTMLCanvasElement>,
    which: 'target' | 'leak' = 'target',
  ) => {
    const lab = labRef.current;
    if (!lab) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const nx = lab.nx();
    const ny = lab.ny();
    const ix = Math.max(2, Math.min(nx - 3, Math.floor(((e.clientX - rect.left) / rect.width) * nx)));
    const iy = Math.max(2, Math.min(ny - 3, ny - 1 - Math.floor(((e.clientY - rect.top) / rect.height) * ny)));
    if (which === 'leak' && adjointMode === 'source_inversion' && e.shiftKey) {
      setLeakPt({ ix, iy });
    } else {
      setTargetPt({ ix, iy });
    }
  };

  // Build RMSE SVG lines
  const maxRmse = Math.max(
    0.05,
    ...history.map((p) => Math.max(p.rmseFree, p.rmseEnkf, p.spread)),
  );
  const toPath = (pick: (p: HistoryPoint) => number) =>
    history
      .map((p, idx) => {
        const x = 10 + (idx / Math.max(1, history.length - 1)) * 460;
        const y = 86 - (pick(p) / (maxRmse * 1.1)) * 74;
        return `${x.toFixed(1)},${y.toFixed(1)}`;
      })
      .join(' ');

  return (
    <div className="flex h-full flex-col gap-3 overflow-y-auto bg-slate-950 p-4 text-xs text-slate-200">
      {/* Header + Sub-Mode Switcher */}
      <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/90 px-4 py-2.5">
        <div className="flex items-center gap-3">
          <span className="inline-flex items-center gap-1.5 text-sm font-bold text-cyan-300">
            <Radar className="h-4 w-4" />
            Inverse GFD &amp; Data Assimilation Studio
          </span>
          <div className="flex rounded-lg border border-slate-700 bg-slate-950 p-0.5 text-[11px]">
            <button
              type="button"
              onClick={() => setSubMode('enkf')}
              className={`rounded-md px-2.5 py-1 font-medium ${
                subMode === 'enkf' ? 'bg-cyan-500/25 text-cyan-200' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              1. EnKF Buoy &amp; Satellite OSSE
            </button>
            <button
              type="button"
              onClick={() => {
                setRunning(false);
                setPRunning(false);
                setSubMode('adjoint');
              }}
              className={`rounded-md px-2.5 py-1 font-medium ${
                subMode === 'adjoint' ? 'bg-amber-500/25 text-amber-200' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              2. Exact Adjoint &amp; Leak
            </button>
            <button
              type="button"
              onClick={() => {
                setRunning(false);
                setPRunning(false);
                setSubMode('fourdvar');
              }}
              className={`inline-flex items-center gap-1 rounded-md px-2.5 py-1 font-medium ${
                subMode === 'fourdvar' ? 'bg-violet-500/25 text-violet-200' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              <Layers className="h-3 w-3" /> 3. 4D-Var Inversion
            </button>
            <button
              type="button"
              onClick={() => {
                setRunning(false);
                setSubMode('planetary_enkf');
              }}
              className={`inline-flex items-center gap-1 rounded-md px-2.5 py-1 font-medium ${
                subMode === 'planetary_enkf' ? 'bg-emerald-500/25 text-emerald-200' : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              <Globe2 className="h-3 w-3" /> 4. Planetary Globe EnKF
            </button>
          </div>
        </div>

        {subMode === 'enkf' && (
          <div className="flex flex-wrap items-center gap-2">
            <button
              type="button"
              onClick={() => setRunning((v) => !v)}
              className={`inline-flex items-center gap-1 rounded-lg px-3 py-1.5 font-semibold ${
                running ? 'bg-amber-500 text-slate-950' : 'bg-cyan-500 text-slate-950'
              }`}
            >
              {running ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
              {running ? 'Pause' : 'Run EnKF'}
            </button>
            <button
              type="button"
              onClick={() => stepAndMaybeAssimilate(8, true)}
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-200 hover:bg-slate-700"
            >
              <StepForward className="h-3.5 w-3.5" /> Cycle +8
            </button>
            <button
              type="button"
              onClick={() => stepAndMaybeAssimilate(0, true)}
              className="inline-flex items-center gap-1 rounded-lg border border-emerald-500/50 bg-emerald-500/15 px-2.5 py-1.5 text-emerald-200 hover:bg-emerald-500/25"
            >
              <Sparkles className="h-3.5 w-3.5" /> Assimilate Now
            </button>
            <button
              type="button"
              onClick={() => {
                setRunning(false);
                initLab(ensembleSize);
              }}
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-300 hover:bg-slate-700"
            >
              <RefreshCw className="h-3.5 w-3.5" /> Reset
            </button>
          </div>
        )}
      </div>

      {subMode === 'enkf' ? (
        <>
          {/* Filter Controls + Telemetry Badges */}
          <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/60 px-4 py-2">
            <div className="flex flex-wrap items-center gap-4 text-[11px]">
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">M={ensembleSize}</span>
                <input
                  type="range"
                  min={6}
                  max={24}
                  step={2}
                  value={ensembleSize}
                  onChange={(e) => {
                    const m = Number(e.target.value);
                    setEnsembleSize(m);
                    initLab(m);
                  }}
                  className="w-20 accent-cyan-400"
                />
              </label>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">L_loc={locRadius}c</span>
                <input
                  type="range"
                  min={3}
                  max={20}
                  step={1}
                  value={locRadius}
                  onChange={(e) => setLocRadius(Number(e.target.value))}
                  className="w-20 accent-cyan-400"
                />
              </label>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">ρ={inflation.toFixed(2)}</span>
                <input
                  type="range"
                  min={1.0}
                  max={1.15}
                  step={0.01}
                  value={inflation}
                  onChange={(e) => setInflation(Number(e.target.value))}
                  className="w-20 accent-cyan-400"
                />
              </label>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">σ_obs={obsSigma.toFixed(3)}m</span>
                <input
                  type="range"
                  min={0.005}
                  max={0.08}
                  step={0.005}
                  value={obsSigma}
                  onChange={(e) => setObsSigma(Number(e.target.value))}
                  className="w-20 accent-cyan-400"
                />
              </label>
              <button
                type="button"
                onClick={() => setSatSwath((v) => !v)}
                className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 ${
                  satSwath
                    ? 'border-amber-400/60 bg-amber-500/20 text-amber-200'
                    : 'border-slate-700 bg-slate-900 text-slate-400'
                }`}
              >
                <Satellite className="h-3 w-3" /> Altimetry Swath
              </button>
              <label className="inline-flex items-center gap-1 text-slate-300">
                <input
                  type="checkbox"
                  checked={autoAssimilate}
                  onChange={(e) => setAutoAssimilate(e.target.checked)}
                />
                Auto-DA
              </label>
            </div>

            {telemetry && (
              <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
                <span className="rounded border border-rose-500/40 bg-rose-500/10 px-2 py-0.5 text-rose-300">
                  Free RMSE: {telemetry.rmseFreeEta.toFixed(4)} m
                </span>
                <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 font-semibold text-emerald-300">
                  EnKF RMSE: {telemetry.rmseEnkfEta.toFixed(4)} m ({telemetry.errorReductionPct.toFixed(1)}%↓)
                </span>
                <span className="rounded border border-sky-500/40 bg-sky-500/10 px-2 py-0.5 text-sky-200">
                  Unobs u RMSE: {telemetry.rmseFreeU.toFixed(3)} → {telemetry.rmseEnkfU.toFixed(3)} m/s
                </span>
                <span className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-slate-300">
                  Cycles: {telemetry.assimilationCount} · Obs: {telemetry.obsCount}
                </span>
              </div>
            )}
          </div>

          {/* 4-Panel Synchronized OSSE Canvas Grid */}
          <div className="grid grid-cols-2 gap-3 xl:grid-cols-4">
            {[
              { title: '1. Hidden Nature Run (Truth η)', ref: truthCanvasRef, hint: 'True ocean state sampled with noise' },
              { title: '2. Biased Free Run (No DA)', ref: freeCanvasRef, hint: 'Shifted & biased forecast without observations' },
              {
                title: '3. EnKF Analysis Mean (Click to drop buoys)',
                ref: enkfCanvasRef,
                hint: 'Click map to deploy/remove yellow moorings',
                clickable: true,
              },
              { title: '4. Ensemble Spread σ(η)', ref: spreadCanvasRef, hint: 'Posterior uncertainty collapses near buoys' },
            ].map((p) => (
              <div key={p.title} className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-900/70 p-2.5">
                <div className="text-[11px] font-semibold text-slate-200">{p.title}</div>
                <canvas
                  ref={p.ref}
                  onClick={p.clickable ? handleEnkfCanvasClick : undefined}
                  className={`aspect-square w-full rounded-lg border border-slate-800 bg-slate-950 ${
                    p.clickable ? 'cursor-crosshair ring-1 ring-cyan-500/40' : ''
                  }`}
                />
                <div className="text-[10px] text-slate-400">{p.hint}</div>
              </div>
            ))}
          </div>

          {/* Live RMSE & Spread Time-Series Chart */}
          <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
            <div className="mb-1.5 flex items-center justify-between text-[11px]">
              <span className="inline-flex items-center gap-1.5 font-semibold text-slate-200">
                <Activity className="h-3.5 w-3.5 text-cyan-400" />
                Live Filter Convergence: Free-Run RMSE (red) vs. EnKF Analysis RMSE (green) &amp; Spread (amber)
              </span>
              <span className="font-mono text-[10px] text-slate-400">
                Step {telemetry?.step ?? 0} · Gaspari–Cohn Localization
              </span>
            </div>
            <svg viewBox="0 0 480 96" className="h-24 w-full rounded bg-slate-950/90">
              <polyline fill="none" stroke="#fb7185" strokeWidth="2" points={toPath((p) => p.rmseFree)} />
              <polyline fill="none" stroke="#34d399" strokeWidth="2.4" points={toPath((p) => p.rmseEnkf)} />
              <polyline
                fill="none"
                stroke="#fbbf24"
                strokeWidth="1.5"
                strokeDasharray="4 3"
                points={toPath((p) => p.spread)}
              />
            </svg>
          </div>
        </>
      ) : subMode === 'adjoint' ? (
        /* Sub-Mode 2: Exact Discrete Adjoint & Backward Pollutant Source Inversion */
        <div className="flex flex-col gap-3">
          <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/70 px-4 py-2.5">
            <div className="flex flex-wrap items-center gap-2">
              <button
                type="button"
                onClick={() => setAdjointMode('source_inversion')}
                className={`inline-flex items-center gap-1 rounded-lg border px-2.5 py-1 text-[11px] font-semibold ${
                  adjointMode === 'source_inversion'
                    ? 'border-emerald-400/60 bg-emerald-500/20 text-emerald-200'
                    : 'border-slate-700 bg-slate-950 text-slate-400'
                }`}
              >
                <Crosshair className="h-3.5 w-3.5" /> Pollutant Source Inversion
              </button>
              <button
                type="button"
                onClick={() => setAdjointMode('surge_sensitivity')}
                className={`inline-flex items-center gap-1 rounded-lg border px-2.5 py-1 text-[11px] font-semibold ${
                  adjointMode === 'surge_sensitivity'
                    ? 'border-amber-400/60 bg-amber-500/20 text-amber-200'
                    : 'border-slate-700 bg-slate-950 text-slate-400'
                }`}
              >
                <Target className="h-3.5 w-3.5" /> Coastal Surge Sensitivity ∂η(T)/∂η₀
              </button>
              <label className="ml-2 flex items-center gap-1.5 text-[11px]">
                <span className="text-slate-400">Backward Steps N={adjSteps}</span>
                <input
                  type="range"
                  min={8}
                  max={90}
                  step={2}
                  value={adjSteps}
                  onChange={(e) => setAdjSteps(Number(e.target.value))}
                  className="w-28 accent-amber-400"
                />
              </label>
            </div>

            {adjSummary && (
              <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
                <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 text-emerald-300">
                  ⟨Mδx,y⟩ = ⟨δx,Mᵀy⟩ err: {adjSummary.dotProductRelErr.toExponential(2)}
                </span>
                <span className="rounded border border-sky-500/40 bg-sky-500/15 px-2 py-0.5 text-sky-200">
                  Target: ({adjSummary.targetIx}, {adjSummary.targetIy}) → Peak Source: ({adjSummary.peakIx}, {adjSummary.peakIy})
                </span>
              </div>
            )}
          </div>

          <div className="grid grid-cols-1 gap-4 md:grid-cols-2">
            <div className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-900/70 p-3">
              <div className="text-xs font-semibold text-slate-200">
                {adjointMode === 'source_inversion'
                  ? 'Forward Pollutant Plume at t = T (Click to move Sensor)'
                  : 'Ocean Basin Elevation State (Click to place Target Harbor)'}
              </div>
              <canvas
                ref={plumeCanvasRef}
                onClick={(e) => handleAdjointCanvasClick(e, 'leak')}
                className="aspect-square w-full max-w-[420px] cursor-crosshair self-center rounded-lg border border-slate-800 bg-slate-950 ring-1 ring-amber-500/30"
              />
            </div>

            <div className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-900/70 p-3">
              <div className="text-xs font-semibold text-emerald-300">
                {adjointMode === 'source_inversion'
                  ? 'Exact Backward Adjoint Source Origin Map ∂C(sensor,T)/∂C₀'
                  : 'Exact Backward Adjoint Wave-Cone Sensitivity ∂η(harbor,T)/∂η₀'}
              </div>
              <canvas
                ref={adjCanvasRef}
                onClick={handleAdjointCanvasClick}
                className="aspect-square w-full max-w-[420px] cursor-crosshair self-center rounded-lg border border-slate-800 bg-slate-950 ring-1 ring-emerald-500/40"
              />
            </div>
          </div>
        </div>
      ) : subMode === 'fourdvar' ? (
        /* Sub-Mode 3: Real-Time 4D-Var Variational Inversion (B-Preconditioned CG + Exact SWE Adjoint) */
        <div className="flex flex-col gap-3">
          <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/70 px-4 py-2.5">
            <div className="flex flex-wrap items-center gap-2">
              <button
                type="button"
                onClick={() => stepFourDVar(1)}
                className="inline-flex items-center gap-1 rounded-lg border border-violet-500/50 bg-violet-500/20 px-2.5 py-1.5 font-semibold text-violet-200 hover:bg-violet-500/30"
              >
                <StepForward className="h-3.5 w-3.5" /> +1 CG Iter
              </button>
              <button
                type="button"
                onClick={() => stepFourDVar(10)}
                className="inline-flex items-center gap-1 rounded-lg bg-violet-500 px-3 py-1.5 font-semibold text-slate-950 hover:bg-violet-400"
              >
                <Play className="h-3.5 w-3.5" /> Run +10 CG Iters
              </button>
              <button
                type="button"
                onClick={resetFourDVar}
                className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-300 hover:bg-slate-700"
              >
                <RefreshCw className="h-3.5 w-3.5" /> Reset
              </button>
            </div>

            {fdvSummary && (
              <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
                <span className="rounded border border-violet-500/40 bg-violet-500/15 px-2 py-0.5 text-violet-200">
                  Iter: {fdvSummary.iteration} · Buoys: {fdvSummary.nObsSites}
                </span>
                <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 font-semibold text-emerald-300">
                  Cost J: {fdvSummary.costJ.toExponential(2)} ({fdvSummary.costReductionPct.toFixed(1)}%↓)
                </span>
                <span className="rounded border border-sky-500/40 bg-sky-500/15 px-2 py-0.5 text-sky-200">
                  Init η₀ RMSE: {fdvSummary.rmseInit.toFixed(4)} m ({fdvSummary.initReductionPct.toFixed(1)}%↓)
                </span>
              </div>
            )}
          </div>

          <div className="grid grid-cols-1 gap-3 md:grid-cols-3">
            {[
              { title: '1. Hidden True Initial State η₀ (Target)', ref: fdvTrueCanvasRef, hint: 'Unknown coastal dipole source at t = 0' },
              { title: '2. 4D-Var Reconstructed η₀ = B¹ᐟ²v', ref: fdvGuessCanvasRef, hint: 'Recovered purely from 16 sparse buoys over 24 steps' },
              { title: '3. Initial-State Residual (η₀ − η₀ᵀʳᵘᵉ)', ref: fdvErrCanvasRef, hint: 'Shrinks smoothly with every exact adjoint CG sweep' },
            ].map((p) => (
              <div key={p.title} className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-900/70 p-2.5">
                <div className="text-[11px] font-semibold text-slate-200">{p.title}</div>
                <canvas ref={p.ref} className="aspect-square w-full rounded-lg border border-slate-800 bg-slate-950" />
                <div className="text-[10px] text-slate-400">{p.hint}</div>
              </div>
            ))}
          </div>

          {fdvSummary && fdvSummary.costHistory.length > 0 && (
            <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
              <div className="mb-1.5 flex items-center justify-between text-[11px]">
                <span className="font-semibold text-violet-200">
                  4D-Var Cost Function J(η₀) Convergence (B-Preconditioned Conjugate Gradient)
                </span>
                <span className="font-mono text-[10px] text-slate-400">
                  Window: {fdvSummary.windowSteps} steps · ‖∇J‖ = {fdvSummary.gradNorm.toExponential(2)}
                </span>
              </div>
              <svg viewBox="0 0 480 96" className="h-24 w-full rounded bg-slate-950/90">
                <polyline
                  fill="none"
                  stroke="#a78bfa"
                  strokeWidth="2.4"
                  points={fdvSummary.costHistory
                    .map((jVal, idx) => {
                      const x = 10 + (idx / Math.max(1, fdvSummary.costHistory.length - 1)) * 460;
                      const norm = jVal / Math.max(1e-12, fdvSummary.initialCostJ);
                      const y = 86 - Math.min(1, norm) * 74;
                      return `${x.toFixed(1)},${y.toFixed(1)}`;
                    })
                    .join(' ')}
                />
              </svg>
            </div>
          )}
        </div>
      ) : (
        /* Sub-Mode 4: Planetary Globe EnKF (Dual-Plane Polar Satellite Altimetry + Geodesic Gaspari–Cohn) */
        <div className="flex flex-col gap-3">
          <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/70 px-4 py-2.5">
            <div className="flex flex-wrap items-center gap-3 text-[11px]">
              <button
                type="button"
                onClick={() => setPRunning((v) => !v)}
                className={`inline-flex items-center gap-1 rounded-lg px-3 py-1.5 font-semibold ${
                  pRunning ? 'bg-amber-500 text-slate-950' : 'bg-emerald-500 text-slate-950'
                }`}
              >
                {pRunning ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
                {pRunning ? 'Pause' : 'Run Global EnKF'}
              </button>
              <button
                type="button"
                onClick={() => stepPlanetaryEnkf(4)}
                className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-200 hover:bg-slate-700"
              >
                <StepForward className="h-3.5 w-3.5" /> Orbit +4
              </button>
              <button
                type="button"
                onClick={() => {
                  setPRunning(false);
                  resetPlanetaryEnkf();
                }}
                className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-slate-300 hover:bg-slate-700"
              >
                <RefreshCw className="h-3.5 w-3.5" /> Reset
              </button>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">Geodesic L_loc={pLocDeg}°</span>
                <input
                  type="range"
                  min={15}
                  max={75}
                  step={5}
                  value={pLocDeg}
                  onChange={(e) => setPLocDeg(Number(e.target.value))}
                  className="w-20 accent-emerald-400"
                />
              </label>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">ρ={pInflation.toFixed(2)}</span>
                <input
                  type="range"
                  min={1.0}
                  max={1.15}
                  step={0.01}
                  value={pInflation}
                  onChange={(e) => setPInflation(Number(e.target.value))}
                  className="w-16 accent-emerald-400"
                />
              </label>
              <label className="flex items-center gap-1.5">
                <span className="text-slate-400">σ={pObsSigma.toFixed(2)}</span>
                <input
                  type="range"
                  min={0.01}
                  max={0.12}
                  step={0.01}
                  value={pObsSigma}
                  onChange={(e) => setPObsSigma(Number(e.target.value))}
                  className="w-16 accent-emerald-400"
                />
              </label>
            </div>

            {pTelemetry && (
              <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
                <span className="rounded border border-rose-500/40 bg-rose-500/10 px-2 py-0.5 text-rose-300">
                  Free RMSE: {pTelemetry.freeRmse.toFixed(3)}
                </span>
                <span className="rounded border border-emerald-500/40 bg-emerald-500/15 px-2 py-0.5 font-semibold text-emerald-300">
                  Global EnKF: {pTelemetry.enkfRmse.toFixed(3)} ({pTelemetry.reductionPct.toFixed(1)}%↓)
                </span>
                <span className="rounded border border-amber-500/40 bg-amber-500/10 px-2 py-0.5 text-amber-200">
                  Cycles: {pTelemetry.assimilationCycles}
                </span>
              </div>
            )}
          </div>

          <div className="grid grid-cols-1 gap-3 md:grid-cols-3">
            {[
              { title: '1. True Planetary Wave Field (Drag to rotate)', ref: pTruthCanvasRef, hint: 'Rossby–Haurwitz m=4 + mid-latitude wave truth' },
              { title: '2. Biased Global Free Run (No DA)', ref: pFreeCanvasRef, hint: 'Phase-shifted 32° forecast without satellite data' },
              { title: '3. Global EnKF Analysis + SWOT/Sentinel-6 Swath', ref: pEnkfCanvasRef, hint: 'Yellow dots = live polar altimetry swath (great-circle GC)' },
            ].map((p) => (
              <div key={p.title} className="flex flex-col gap-1.5 rounded-xl border border-slate-800 bg-slate-900/70 p-2.5">
                <div className="text-[11px] font-semibold text-slate-200">{p.title}</div>
                <canvas
                  ref={p.ref}
                  onPointerDown={(e) => {
                    pDragRef.current = { x: e.clientX, y: e.clientY, lon0: pAngles.lon0, lat0: pAngles.lat0 };
                  }}
                  onPointerMove={(e) => {
                    const d = pDragRef.current;
                    if (!d) return;
                    setPAngles({
                      lon0: d.lon0 - (e.clientX - d.x) * 0.01,
                      lat0: Math.max(-1.3, Math.min(1.3, d.lat0 + (e.clientY - d.y) * 0.01)),
                    });
                  }}
                  onPointerUp={() => {
                    pDragRef.current = null;
                  }}
                  onPointerLeave={() => {
                    pDragRef.current = null;
                  }}
                  className="aspect-square w-full cursor-grab rounded-lg border border-slate-800 bg-slate-950 active:cursor-grabbing"
                />
                <div className="text-[10px] text-slate-400">{p.hint}</div>
              </div>
            ))}
          </div>

          {pHistory.length > 1 && (
            <div className="rounded-xl border border-slate-800 bg-slate-900/70 p-3">
              <div className="mb-1.5 flex items-center justify-between text-[11px]">
                <span className="font-semibold text-emerald-300">
                  Global Cosine-Weighted RMSE: Free Run (red) vs. Planetary EnKF (green)
                </span>
                <span className="font-mono text-[10px] text-slate-400">
                  Great-Circle Geodesic Gaspari–Cohn · CPU Orthographic 3D
                </span>
              </div>
              <svg viewBox="0 0 480 96" className="h-24 w-full rounded bg-slate-950/90">
                {(() => {
                  const mx = Math.max(0.05, ...pHistory.map((h) => Math.max(h.rmseFree, h.rmseEnkf)));
                  const mk = (fn: (h: HistoryPoint) => number) =>
                    pHistory
                      .map((pt, idx) => {
                        const x = 10 + (idx / Math.max(1, pHistory.length - 1)) * 460;
                        const y = 86 - (fn(pt) / (mx * 1.1)) * 74;
                        return `${x.toFixed(1)},${y.toFixed(1)}`;
                      })
                      .join(' ');
                  return (
                    <>
                      <polyline fill="none" stroke="#fb7185" strokeWidth="2" points={mk((h) => h.rmseFree)} />
                      <polyline fill="none" stroke="#34d399" strokeWidth="2.4" points={mk((h) => h.rmseEnkf)} />
                    </>
                  );
                })()}
              </svg>
            </div>
          )}
        </div>
      )}
    </div>
  );
}
