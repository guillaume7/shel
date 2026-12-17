import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  Compass,
  Droplets,
  Eraser,
  Eye,
  Grid as GridIcon,
  Layers,
  Mountain,
  RotateCcw,
  Sparkles,
  TrendingDown,
  TrendingUp,
  Undo2,
  Waves,
  Wind,
} from 'lucide-react';
import type { BoundaryKind, ScenarioConfig } from '../../contracts';
import {
  computeNiceScaleBar,
  drawCanvasScaleBar,
  drawCanvasWindCompass,
  resolveActiveWindForcing,
} from '../telemetry/mapScaleWindHelpers';
import {
  applyBathymetryBrush,
  applyElevationBrush,
  type BathymetryBrushTool,
  type ElevationBrushTool,
} from './fieldSynthesis';
import { VerticalGridPreview } from './VerticalGridPreview';

export type PreviewLayer = 'bathymetry' | 'elevation' | 'depth_total' | 'tracer' | 'wetdry';
export type SculptTool = 'inspect' | BathymetryBrushTool | ElevationBrushTool;

export interface InteractiveCanvasSculptorProps {
  scenario: ScenarioConfig;
  depthField: Float32Array;
  etaField: Float32Array;
  velocityField: { u: Float32Array; v: Float32Array };
  tracerField: Float32Array;
  activeLayer: PreviewLayer;
  onChangeLayer: (layer: PreviewLayer) => void;
  activeTool: SculptTool;
  onChangeTool: (tool: SculptTool) => void;
  onChangeScenario: (next: ScenarioConfig) => void;
  onResetSculpt: (kind: 'bathymetry' | 'elevation') => void;
}

interface CursorProbe {
  i: number;
  j: number;
  x: number;
  y: number;
  d: number;
  eta: number;
  h: number;
  tracer: number;
  stateLabel: 'WET' | 'DRY' | 'LAND';
}

function clamp(v: number, lo: number, hi: number): number {
  return Math.max(lo, Math.min(hi, v));
}

function lerp(a: number, b: number, t: number): number {
  return a + (b - a) * t;
}

function lerpRgb(c1: [number, number, number], c2: [number, number, number], t: number): [number, number, number] {
  const s = clamp(t, 0, 1);
  return [Math.round(lerp(c1[0], c2[0], s)), Math.round(lerp(c1[1], c2[1], s)), Math.round(lerp(c1[2], c2[2], s))];
}

/** Topo-bathy colormap: deep navy -> teal -> shallow aqua -> sand -> upland green/terracotta */
function sampleTopoBathy(d: number, maxDepth: number, minLand: number): [number, number, number] {
  if (d <= -90) return [51, 65, 85]; // static land slate
  if (d <= 0) {
    const t = clamp(-d / Math.max(1, Math.abs(minLand)), 0, 1);
    if (t < 0.35) return lerpRgb([214, 189, 141], [134, 158, 92], t / 0.35);
    return lerpRgb([134, 158, 92], [122, 91, 68], (t - 0.35) / 0.65);
  }
  const t = clamp(d / Math.max(1, maxDepth), 0, 1);
  if (t < 0.2) return lerpRgb([125, 211, 252], [34, 166, 179], t / 0.2);
  if (t < 0.55) return lerpRgb([34, 166, 179], [14, 116, 144], (t - 0.2) / 0.35);
  return lerpRgb([14, 116, 144], [12, 31, 68], (t - 0.55) / 0.45);
}

/** Diverging RdBu colormap for elevation η0 */
function sampleRdBu(v: number, absMax: number): [number, number, number] {
  const s = clamp(v / Math.max(1e-6, absMax), -1, 1);
  if (s >= 0) {
    if (s < 0.5) return lerpRgb([226, 232, 240], [251, 146, 60], s * 2);
    return lerpRgb([251, 146, 60], [185, 28, 28], (s - 0.5) * 2);
  }
  const n = -s;
  if (n < 0.5) return lerpRgb([226, 232, 240], [56, 189, 248], n * 2);
  return lerpRgb([56, 189, 248], [29, 78, 216], (n - 0.5) * 2);
}

/** Thermal-Viridis colormap for H or Tracer */
function sampleThermal(t: number): [number, number, number] {
  const s = clamp(t, 0, 1);
  if (s < 0.33) return lerpRgb([15, 23, 42], [109, 40, 217], s / 0.33);
  if (s < 0.66) return lerpRgb([109, 40, 217], [236, 72, 153], (s - 0.33) / 0.33);
  return lerpRgb([236, 72, 153], [253, 224, 71], (s - 0.66) / 0.34);
}

function boundaryStyle(kind: BoundaryKind): { color: string; short: string; dashed: boolean; open: boolean } {
  switch (kind) {
    case 'closed_noslip':
      return { color: '#f59e0b', short: 'NO-SLIP', dashed: false, open: false };
    case 'closed_freeslip':
      return { color: '#38bdf8', short: 'FREE-SLIP', dashed: true, open: false };
    case 'radiative':
      return { color: '#10b981', short: 'RADIATIVE', dashed: false, open: true };
    case 'flather':
      return { color: '#22d3ee', short: 'FLATHER', dashed: false, open: true };
    case 'neumann':
      return { color: '#a78bfa', short: 'NEUMANN', dashed: true, open: true };
    case 'periodic':
      return { color: '#f472b6', short: 'PERIODIC', dashed: true, open: true };
    case 'inflow_geostrophic':
      return { color: '#34d399', short: 'INFLOW', dashed: false, open: true };
  }
}

export function InteractiveCanvasSculptor({
  scenario,
  depthField,
  etaField,
  velocityField,
  tracerField,
  activeLayer,
  onChangeLayer,
  activeTool,
  onChangeTool,
  onChangeScenario,
  onResetSculpt,
}: InteractiveCanvasSculptorProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [showGrid, setShowGrid] = useState(true);
  const [showVerticalGrid, setShowVerticalGrid] = useState(true);
  const [showContours, setShowContours] = useState(true);
  const [showVectors, setShowVectors] = useState(true);
  const [showObcOverlay, setShowObcOverlay] = useState(true);
  const [brushRadius, setBrushRadius] = useState(4);
  const [brushStrength, setBrushStrength] = useState(8);
  const [etaBrushStrength, setEtaBrushStrength] = useState(0.25);
  const [probe, setProbe] = useState<CursorProbe | null>(null);
  const [isPainting, setIsPainting] = useState(false);
  const [undoDepth, setUndoDepth] = useState<number[] | null>(null);
  const [undoEta, setUndoEta] = useState<number[] | null>(null);

  const isBathyBrush =
    activeTool === 'raise' || activeTool === 'lower' || activeTool === 'land' || activeTool === 'smooth';
  const isEtaBrush =
    activeTool === 'water_bump' || activeTool === 'water_trough' || activeTool === 'water_flatten';

  const fieldStats = useMemo(() => {
    let maxD = 1;
    let minD = 0;
    let maxAbsEta = 0.05;
    let maxH = 1;
    let maxTr = 1;
    for (let k = 0; k < depthField.length; k++) {
      const d = depthField[k];
      if (d > maxD) maxD = d;
      if (d > -90 && d < minD) minD = d;
      const e = etaField[k] ?? 0;
      if (Math.abs(e) > maxAbsEta) maxAbsEta = Math.abs(e);
      const h = d + e;
      if (h > maxH) maxH = h;
      const tr = tracerField[k] ?? 0;
      if (tr > maxTr) maxTr = tr;
    }
    return { maxD, minD, maxAbsEta, maxH, maxTr };
  }, [depthField, etaField, tracerField]);

  // Canvas layout padding (leaves crisp border space for OBC compass labels)
  const pad = 34;

  const getCellFromPointer = useCallback(
    (clientX: number, clientY: number): { i: number; j: number } | null => {
      const canvas = canvasRef.current;
      if (!canvas) return null;
      const rect = canvas.getBoundingClientRect();
      const px = clientX - rect.left;
      const py = clientY - rect.top;
      const plotW = Math.max(1, rect.width - pad * 2);
      const plotH = Math.max(1, rect.height - pad * 2);
      const uNorm = (px - pad) / plotW;
      const vNorm = 1 - (py - pad) / plotH; // j=0 is South (bottom)
      if (uNorm < 0 || uNorm > 1 || vNorm < 0 || vNorm > 1) return null;
      const i = clamp(Math.floor(uNorm * scenario.grid.nx), 0, scenario.grid.nx - 1);
      const j = clamp(Math.floor(vNorm * scenario.grid.ny), 0, scenario.grid.ny - 1);
      return { i, j };
    },
    [scenario.grid.nx, scenario.grid.ny]
  );

  const applyStrokeAt = useCallback(
    (cell: { i: number; j: number }) => {
      const { nx, ny } = scenario.grid;
      if (isBathyBrush) {
        const nextDepth = applyBathymetryBrush(depthField, nx, ny, cell.i, cell.j, {
          tool: activeTool as BathymetryBrushTool,
          radiusCells: brushRadius,
          strength: brushStrength,
          wettingDryingEnabled: scenario.wettingDrying.enabled,
        });
        onChangeScenario({
          ...scenario,
          bathymetry: {
            ...scenario.bathymetry,
            preset: 'custom',
            customDepth: nextDepth,
          },
        });
      } else if (isEtaBrush) {
        const nextEta = applyElevationBrush(etaField, nx, ny, cell.i, cell.j, {
          tool: activeTool as ElevationBrushTool,
          radiusCells: brushRadius,
          strength: etaBrushStrength,
        });
        onChangeScenario({
          ...scenario,
          initialElevation: {
            ...scenario.initialElevation,
            preset: 'custom',
            customEta: nextEta,
          },
        });
      }
    },
    [
      activeTool,
      brushRadius,
      brushStrength,
      depthField,
      etaBrushStrength,
      etaField,
      isBathyBrush,
      isEtaBrush,
      onChangeScenario,
      scenario,
    ]
  );

  const updateProbe = useCallback(
    (cell: { i: number; j: number } | null) => {
      if (!cell) {
        setProbe(null);
        return;
      }
      const { nx, dx, dy, xOrigin, yOrigin } = scenario.grid;
      const idx = cell.j * nx + cell.i;
      const d = depthField[idx] ?? 0;
      const eta = etaField[idx] ?? 0;
      const h = d + eta;
      const tr = tracerField[idx] ?? 0;
      const hDry = scenario.wettingDrying.enabled ? scenario.wettingDrying.hDry : 0;
      let stateLabel: 'WET' | 'DRY' | 'LAND' = 'WET';
      if (d <= -90 || (!scenario.wettingDrying.enabled && d <= 0)) {
        stateLabel = 'LAND';
      } else if (scenario.wettingDrying.enabled && h <= hDry) {
        stateLabel = 'DRY';
      }
      setProbe({
        i: cell.i,
        j: cell.j,
        x: xOrigin + (cell.i + 0.5) * dx,
        y: yOrigin + (cell.j + 0.5) * dy,
        d,
        eta,
        h,
        tracer: tr,
        stateLabel,
      });
    },
    [depthField, etaField, scenario.grid, scenario.wettingDrying, tracerField]
  );

  const handlePointerDown = (e: React.PointerEvent<HTMLCanvasElement>) => {
    const cell = getCellFromPointer(e.clientX, e.clientY);
    updateProbe(cell);
    if (!cell || activeTool === 'inspect') return;
    e.currentTarget.setPointerCapture(e.pointerId);
    if (isBathyBrush) setUndoDepth(Array.from(depthField));
    if (isEtaBrush) setUndoEta(Array.from(etaField));
    setIsPainting(true);
    applyStrokeAt(cell);
  };

  const handlePointerMove = (e: React.PointerEvent<HTMLCanvasElement>) => {
    const cell = getCellFromPointer(e.clientX, e.clientY);
    updateProbe(cell);
    if (isPainting && cell) {
      applyStrokeAt(cell);
    }
  };

  const handlePointerUp = () => {
    setIsPainting(false);
  };

  // Render canvas whenever scenario, fields, layer, overlays, or probe change
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const dpr = Math.min(2, window.devicePixelRatio || 1);
    const width = canvas.clientWidth || 560;
    const height = canvas.clientHeight || 420;
    if (canvas.width !== Math.round(width * dpr) || canvas.height !== Math.round(height * dpr)) {
      canvas.width = Math.round(width * dpr);
      canvas.height = Math.round(height * dpr);
    }

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = '#020617';
    ctx.fillRect(0, 0, width, height);

    const { nx, ny } = scenario.grid;
    const plotW = Math.max(20, width - pad * 2);
    const plotH = Math.max(20, height - pad * 2);

    // 1. Render field raster onto an offscreen (nx x ny) ImageData for fast crisp blitting
    const off = document.createElement('canvas');
    off.width = nx;
    off.height = ny;
    const offCtx = off.getContext('2d');
    if (offCtx) {
      const img = offCtx.createImageData(nx, ny);
      const data = img.data;
      const hDry = scenario.wettingDrying.enabled ? scenario.wettingDrying.hDry : 0;

      for (let j = 0; j < ny; j++) {
        // Flip Y so j=ny-1 is top row (North) and j=0 is bottom row (South)
        const py = ny - 1 - j;
        for (let i = 0; i < nx; i++) {
          const idx = j * nx + i;
          const pOff = (py * nx + i) * 4;
          const d = depthField[idx];
          const eta = etaField[idx];
          const h = d + eta;
          const tr = tracerField[idx];
          const isStaticLand = d <= -90 || (!scenario.wettingDrying.enabled && d <= 0);
          const isDry = scenario.wettingDrying.enabled && !isStaticLand && h <= hDry;

          let rgb: [number, number, number] = [15, 23, 42];

          if (activeLayer === 'bathymetry') {
            rgb = sampleTopoBathy(d, fieldStats.maxD, fieldStats.minD);
          } else if (activeLayer === 'elevation') {
            if (isStaticLand) rgb = [51, 65, 85];
            else if (isDry) rgb = [168, 134, 88];
            else rgb = sampleRdBu(eta, fieldStats.maxAbsEta);
          } else if (activeLayer === 'depth_total') {
            if (isStaticLand) rgb = [51, 65, 85];
            else if (isDry) rgb = [180, 130, 70];
            else rgb = sampleTopoBathy(h, fieldStats.maxH, -1);
          } else if (activeLayer === 'tracer') {
            if (isStaticLand) rgb = [51, 65, 85];
            else if (isDry) rgb = [120, 96, 68];
            else {
              const base = sampleTopoBathy(d, fieldStats.maxD, fieldStats.minD);
              const tVal = clamp(tr / Math.max(1e-6, fieldStats.maxTr), 0, 1);
              if (tVal > 0.02) {
                const trRgb = sampleThermal(tVal);
                rgb = lerpRgb(base, trRgb, Math.min(0.92, 0.25 + tVal * 0.75));
              } else {
                rgb = [Math.round(base[0] * 0.55), Math.round(base[1] * 0.55), Math.round(base[2] * 0.65)];
              }
            }
          } else if (activeLayer === 'wetdry') {
            if (isStaticLand) rgb = [51, 65, 85];
            else if (isDry) rgb = [217, 119, 6]; // amber dry intertidal
            else rgb = [8, 145, 178]; // cyan wet
          }

          // Subtle hatching on static land cells
          if (isStaticLand && (i + j) % 2 === 0) {
            rgb = [rgb[0] + 14, rgb[1] + 16, rgb[2] + 20];
          }

          data[pOff] = rgb[0];
          data[pOff + 1] = rgb[1];
          data[pOff + 2] = rgb[2];
          data[pOff + 3] = 255;
        }
      }
      offCtx.putImageData(img, 0, 0);
      ctx.imageSmoothingEnabled = false;
      ctx.drawImage(off, pad, pad, plotW, plotH);
    }

    // 2. Horizontal Arakawa C-Grid Mesh Overlay & Framing
    if (showGrid) {
      const strideX = Math.max(1, Math.ceil(nx / 48));
      const strideY = Math.max(1, Math.ceil(ny / 40));
      const cellW = plotW / nx;
      const cellH = plotH / ny;
      ctx.save();
      ctx.strokeStyle = 'rgba(148, 163, 184, 0.22)';
      ctx.lineWidth = 0.7;
      ctx.beginPath();
      for (let i = strideX; i < nx; i += strideX) {
        const gx = pad + i * cellW;
        ctx.moveTo(gx, pad);
        ctx.lineTo(gx, pad + plotH);
      }
      for (let j = strideY; j < ny; j += strideY) {
        const gy = pad + j * cellH;
        ctx.moveTo(pad, gy);
        ctx.lineTo(pad + plotW, gy);
      }
      ctx.stroke();
      ctx.restore();
    }
    ctx.strokeStyle = 'rgba(148, 163, 184, 0.32)';
    ctx.lineWidth = 1;
    ctx.strokeRect(pad, pad, plotW, plotH);

    // 3. Optional bathymetry / elevation contour lines (fast cell-edge crossing)
    if (showContours) {
      const field = activeLayer === 'elevation' ? etaField : depthField;
      const levels =
        activeLayer === 'elevation'
          ? [-0.6, -0.3, 0, 0.3, 0.6].map((f) => f * fieldStats.maxAbsEta)
          : [0, 0.2, 0.4, 0.6, 0.8].map((f) => f * fieldStats.maxD);
      const cellW = plotW / nx;
      const cellH = plotH / ny;

      for (const lvl of levels) {
        const isZeroShoreline = Math.abs(lvl) < 1e-6;
        ctx.strokeStyle = isZeroShoreline ? 'rgba(253, 224, 71, 0.85)' : 'rgba(248, 250, 252, 0.26)';
        ctx.lineWidth = isZeroShoreline ? 1.6 : 0.8;
        ctx.beginPath();
        for (let j = 0; j < ny - 1; j++) {
          for (let i = 0; i < nx - 1; i++) {
            const v00 = field[j * nx + i];
            const v10 = field[j * nx + i + 1];
            const v01 = field[(j + 1) * nx + i];
            if (v00 <= -90 || v10 <= -90 || v01 <= -90) continue;
            const xMid = pad + (i + 0.5) * cellW;
            const yMid = pad + (ny - 1 - j + 0.5) * cellH;
            if ((v00 < lvl && v10 >= lvl) || (v00 >= lvl && v10 < lvl)) {
              ctx.moveTo(xMid + cellW * 0.5, yMid - cellH * 0.5);
              ctx.lineTo(xMid + cellW * 0.5, yMid + cellH * 0.5);
            }
            if ((v00 < lvl && v01 >= lvl) || (v00 >= lvl && v01 < lvl)) {
              ctx.moveTo(xMid - cellW * 0.5, yMid - cellH * 0.5);
              ctx.lineTo(xMid + cellW * 0.5, yMid - cellH * 0.5);
            }
          }
        }
        ctx.stroke();
      }
    }

    // 4. Optional initial velocity vectors (quiver arrows)
    if (showVectors && scenario.initialVelocity.preset !== 'zero') {
      let maxSpd = 0;
      for (let k = 0; k < velocityField.u.length; k++) {
        const s = Math.hypot(velocityField.u[k], velocityField.v[k]);
        if (s > maxSpd) maxSpd = s;
      }
      if (maxSpd > 1e-6) {
        const strideX = Math.max(2, Math.floor(nx / 14));
        const strideY = Math.max(2, Math.floor(ny / 12));
        const cellW = plotW / nx;
        const cellH = plotH / ny;
        const maxArrowLen = Math.min(cellW * strideX, cellH * strideY) * 0.72;

        ctx.strokeStyle = 'rgba(241, 245, 249, 0.8)';
        ctx.fillStyle = 'rgba(241, 245, 249, 0.85)';
        ctx.lineWidth = 1.2;

        for (let j = Math.floor(strideY / 2); j < ny; j += strideY) {
          for (let i = Math.floor(strideX / 2); i < nx; i += strideX) {
            const idx = j * nx + i;
            if (depthField[idx] <= 0) continue;
            const ux = velocityField.u[idx];
            const vy = velocityField.v[idx];
            const spd = Math.hypot(ux, vy);
            if (spd < maxSpd * 0.05) continue;
            const len = (spd / maxSpd) * maxArrowLen;
            const cx = pad + (i + 0.5) * cellW;
            const cy = pad + (ny - 1 - j + 0.5) * cellH;
            const dxPx = (ux / spd) * len;
            const dyPx = -(vy / spd) * len; // Canvas Y down, physics Y up

            ctx.beginPath();
            ctx.moveTo(cx - dxPx * 0.4, cy - dyPx * 0.4);
            ctx.lineTo(cx + dxPx * 0.6, cy + dyPx * 0.6);
            ctx.stroke();

            const ang = Math.atan2(dyPx, dxPx);
            const head = 4;
            ctx.beginPath();
            ctx.moveTo(cx + dxPx * 0.6, cy + dyPx * 0.6);
            ctx.lineTo(
              cx + dxPx * 0.6 - head * Math.cos(ang - 0.5),
              cy + dyPx * 0.6 - head * Math.sin(ang - 0.5)
            );
            ctx.lineTo(
              cx + dxPx * 0.6 - head * Math.cos(ang + 0.5),
              cy + dyPx * 0.6 - head * Math.sin(ang + 0.5)
            );
            ctx.closePath();
            ctx.fill();
          }
        }
      }
    }

    // 5. Optional 4-Side OBC Compass Overlay & Sponge Zones
    if (showObcOverlay) {
      const { sides } = scenario.boundaryConditions;
      const cellW = plotW / nx;
      const cellH = plotH / ny;

      // Sponge shading bands inside domain
      ctx.fillStyle = 'rgba(168, 85, 247, 0.22)';
      if (sides.north.sponge.enabled) {
        ctx.fillRect(pad, pad, plotW, Math.min(plotH * 0.3, sides.north.sponge.widthCells * cellH));
      }
      if (sides.south.sponge.enabled) {
        const hS = Math.min(plotH * 0.3, sides.south.sponge.widthCells * cellH);
        ctx.fillRect(pad, pad + plotH - hS, plotW, hS);
      }
      if (sides.west.sponge.enabled) {
        ctx.fillRect(pad, pad, Math.min(plotW * 0.3, sides.west.sponge.widthCells * cellW), plotH);
      }
      if (sides.east.sponge.enabled) {
        const wE = Math.min(plotW * 0.3, sides.east.sponge.widthCells * cellW);
        ctx.fillRect(pad + plotW - wE, pad, wE, plotH);
      }

      const drawSideEdge = (
        sideKey: 'north' | 'south' | 'east' | 'west',
        x1: number,
        y1: number,
        x2: number,
        y2: number,
        labelX: number,
        labelY: number,
        rotateRad = 0
      ) => {
        const cfg = sides[sideKey];
        const st = boundaryStyle(cfg.kind);
        ctx.save();
        ctx.strokeStyle = st.color;
        ctx.lineWidth = st.open ? 3 : 4;
        ctx.setLineDash(st.dashed ? [6, 4] : []);
        ctx.beginPath();
        ctx.moveTo(x1, y1);
        ctx.lineTo(x2, y2);
        ctx.stroke();
        ctx.setLineDash([]);

        ctx.translate(labelX, labelY);
        ctx.rotate(rotateRad);
        ctx.font = '600 10px ui-monospace, SFMono-Regular, Menlo, monospace';
        ctx.textAlign = 'center';
        ctx.textBaseline = 'middle';
        const extras: string[] = [];
        if (cfg.sponge.enabled) extras.push('SPG');
        if (cfg.externalEta.enabled) extras.push(`TIDE ${cfg.externalEta.amplitude.toFixed(1)}m`);
        const text = `${sideKey[0].toUpperCase()} · ${st.short}${extras.length ? ` · ${extras.join('+')}` : ''}`;
        ctx.fillStyle = st.color;
        ctx.fillText(text, 0, 0);
        ctx.restore();
      };

      drawSideEdge('north', pad, pad, pad + plotW, pad, pad + plotW / 2, pad - 15);
      drawSideEdge('south', pad, pad + plotH, pad + plotW, pad + plotH, pad + plotW / 2, pad + plotH + 16);
      drawSideEdge('west', pad, pad, pad, pad + plotH, pad - 16, pad + plotH / 2, -Math.PI / 2);
      drawSideEdge('east', pad + plotW, pad, pad + plotW, pad + plotH, pad + plotW + 16, pad + plotH / 2, Math.PI / 2);
    }

    // 6. Live brush preview ring at hovered cell
    if (probe && activeTool !== 'inspect') {
      const cellW = plotW / nx;
      const cellH = plotH / ny;
      const cx = pad + (probe.i + 0.5) * cellW;
      const cy = pad + (ny - 1 - probe.j + 0.5) * cellH;
      ctx.save();
      ctx.strokeStyle = isEtaBrush ? 'rgba(56, 189, 248, 0.95)' : 'rgba(250, 204, 21, 0.95)';
      ctx.fillStyle = isEtaBrush ? 'rgba(56, 189, 248, 0.14)' : 'rgba(250, 204, 21, 0.14)';
      ctx.lineWidth = 1.5;
      ctx.beginPath();
      ctx.ellipse(cx, cy, brushRadius * cellW, brushRadius * cellH, 0, 0, Math.PI * 2);
      ctx.fill();
      ctx.stroke();
      ctx.restore();
    }

    // 7. Spatial scale bar (bottom-right) & Active Wind Forcing compass (top-right)
    const domainWidthM = Math.max(1e-3, nx * scenario.grid.dx);
    const scaleBar = computeNiceScaleBar(domainWidthM, plotW, 110);
    if (scaleBar) {
      drawCanvasScaleBar(ctx, pad + plotW - 10, pad + plotH - 10, scaleBar);
    }
    const activeWind = resolveActiveWindForcing(scenario);
    if (activeWind) {
      drawCanvasWindCompass(ctx, pad + plotW - 10, pad + 10, activeWind);
    }

    ctx.restore();
  }, [
    activeLayer,
    activeTool,
    brushRadius,
    depthField,
    etaField,
    fieldStats,
    isEtaBrush,
    probe,
    scenario,
    showContours,
    showGrid,
    showObcOverlay,
    showVectors,
    tracerField,
    velocityField,
  ]);

  const layerOptions: Array<{ id: PreviewLayer; label: string }> = [
    { id: 'bathymetry', label: 'Bathymetry d' },
    { id: 'elevation', label: 'Surface η₀' },
    { id: 'depth_total', label: 'Total H₀' },
    { id: 'tracer', label: 'Tracer C₀' },
    { id: 'wetdry', label: 'Wet / Dry' },
  ];

  const toolOptions: Array<{ id: SculptTool; label: string; icon: React.ReactNode; group: 'nav' | 'bathy' | 'eta' }> = [
    { id: 'inspect', label: 'Inspect', icon: <Eye className="h-3.5 w-3.5" />, group: 'nav' },
    { id: 'raise', label: 'Raise Bed', icon: <TrendingUp className="h-3.5 w-3.5" />, group: 'bathy' },
    { id: 'lower', label: 'Dig Trench', icon: <TrendingDown className="h-3.5 w-3.5" />, group: 'bathy' },
    { id: 'land', label: 'Paint Land', icon: <Mountain className="h-3.5 w-3.5" />, group: 'bathy' },
    { id: 'smooth', label: 'Smooth', icon: <Sparkles className="h-3.5 w-3.5" />, group: 'bathy' },
    { id: 'water_bump', label: 'Drop Wave +η₀', icon: <Waves className="h-3.5 w-3.5" />, group: 'eta' },
    { id: 'water_trough', label: 'Trough -η₀', icon: <Droplets className="h-3.5 w-3.5" />, group: 'eta' },
    { id: 'water_flatten', label: 'Flatten η₀', icon: <Eraser className="h-3.5 w-3.5" />, group: 'eta' },
  ];

  const handleUndo = () => {
    if (isEtaBrush && undoEta) {
      onChangeScenario({
        ...scenario,
        initialElevation: { ...scenario.initialElevation, preset: 'custom', customEta: undoEta },
      });
      setUndoEta(null);
    } else if (undoDepth) {
      onChangeScenario({
        ...scenario,
        bathymetry: { ...scenario.bathymetry, preset: 'custom', customDepth: undoDepth },
      });
      setUndoDepth(null);
    }
  };

  return (
    <div className="flex h-full flex-col rounded-xl border border-slate-800 bg-slate-900/70">
      {/* Top Layer & Overlay Controls */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-3 py-2">
        <div className="flex flex-wrap items-center gap-1">
          <Layers className="mr-1 h-3.5 w-3.5 text-cyan-400" />
          {layerOptions.map((opt) => (
            <button
              key={opt.id}
              type="button"
              onClick={() => onChangeLayer(opt.id)}
              className={`rounded px-2 py-1 text-[11px] font-medium transition ${
                activeLayer === opt.id
                  ? 'bg-cyan-600 text-white shadow-sm'
                  : 'bg-slate-800/80 text-slate-300 hover:bg-slate-700 hover:text-white'
              }`}
            >
              {opt.label}
            </button>
          ))}
        </div>

        <div className="flex flex-wrap items-center gap-1.5 text-[11px]">
          <button
            type="button"
            data-testid="builder-toggle-hgrid-btn"
            onClick={() => setShowGrid((v) => !v)}
            title="Toggle horizontal Arakawa C-grid mesh overlay (Δx × Δy)"
            className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 transition ${
              showGrid
                ? 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-700 bg-slate-800/60 text-slate-400'
            }`}
          >
            <GridIcon className="h-3 w-3" />
            H-Grid
          </button>
          <button
            type="button"
            data-testid="builder-toggle-vgrid-btn"
            onClick={() => setShowVerticalGrid((v) => !v)}
            title="Toggle vertical grid cross-section visualizer (Cartesian z-levels / Sigma / 2-Layer)"
            className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 transition ${
              showVerticalGrid
                ? 'border-emerald-500/50 bg-emerald-500/15 text-emerald-200'
                : 'border-slate-700 bg-slate-800/60 text-slate-400'
            }`}
          >
            <Layers className="h-3 w-3" />
            V-Grid
          </button>
          <button
            type="button"
            onClick={() => setShowContours((v) => !v)}
            className={`rounded border px-2 py-0.5 transition ${
              showContours
                ? 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-700 bg-slate-800/60 text-slate-400'
            }`}
          >
            Contours
          </button>
          <button
            type="button"
            onClick={() => setShowVectors((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 transition ${
              showVectors
                ? 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-700 bg-slate-800/60 text-slate-400'
            }`}
          >
            <Wind className="h-3 w-3" />
            u₀
          </button>
          <button
            type="button"
            onClick={() => setShowObcOverlay((v) => !v)}
            className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 transition ${
              showObcOverlay
                ? 'border-cyan-500/50 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-700 bg-slate-800/60 text-slate-400'
            }`}
          >
            <Compass className="h-3 w-3" />
            OBC
          </button>
        </div>
      </div>

      {/* Interactive Brush Sculptor Toolbar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800/80 bg-slate-950/50 px-3 py-1.5">
        <div className="flex flex-wrap items-center gap-1">
          {toolOptions.map((tool) => (
            <button
              key={tool.id}
              type="button"
              onClick={() => {
                onChangeTool(tool.id);
                if (tool.group === 'bathy' && activeLayer !== 'bathymetry' && activeLayer !== 'wetdry') {
                  onChangeLayer('bathymetry');
                } else if (tool.group === 'eta' && activeLayer !== 'elevation') {
                  onChangeLayer('elevation');
                }
              }}
              className={`inline-flex items-center gap-1 rounded px-2 py-1 text-[11px] font-medium transition ${
                activeTool === tool.id
                  ? tool.group === 'eta'
                    ? 'bg-sky-600 text-white'
                    : tool.group === 'bathy'
                      ? 'bg-amber-600 text-white'
                      : 'bg-slate-700 text-white'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              {tool.icon}
              <span>{tool.label}</span>
            </button>
          ))}
        </div>

        <div className="flex items-center gap-2 text-[11px] text-slate-300">
          {activeTool !== 'inspect' && (
            <>
              <label className="flex items-center gap-1">
                <span className="text-slate-400">R</span>
                <input
                  type="range"
                  min={1}
                  max={14}
                  step={1}
                  value={brushRadius}
                  onChange={(e) => setBrushRadius(Number(e.target.value))}
                  className="w-16 accent-amber-400"
                />
                <span className="w-5 font-mono text-[10px]">{brushRadius}</span>
              </label>

              {isBathyBrush && activeTool !== 'smooth' && (
                <label className="flex items-center gap-1">
                  <span className="text-slate-400">Δd</span>
                  <input
                    type="range"
                    min={1}
                    max={40}
                    step={1}
                    value={brushStrength}
                    onChange={(e) => setBrushStrength(Number(e.target.value))}
                    className="w-16 accent-amber-400"
                  />
                  <span className="w-8 font-mono text-[10px]">{brushStrength}m</span>
                </label>
              )}

              {isEtaBrush && activeTool !== 'water_flatten' && (
                <label className="flex items-center gap-1">
                  <span className="text-slate-400">Δη</span>
                  <input
                    type="range"
                    min={0.05}
                    max={2.0}
                    step={0.05}
                    value={etaBrushStrength}
                    onChange={(e) => setEtaBrushStrength(Number(e.target.value))}
                    className="w-16 accent-sky-400"
                  />
                  <span className="w-9 font-mono text-[10px]">{etaBrushStrength.toFixed(2)}m</span>
                </label>
              )}
            </>
          )}

          {(undoDepth || undoEta) && (
            <button
              type="button"
              onClick={handleUndo}
              className="inline-flex items-center gap-1 rounded bg-slate-800 px-2 py-0.5 text-slate-200 hover:bg-slate-700"
              title="Undo last brush stroke"
            >
              <Undo2 className="h-3 w-3" />
              Undo
            </button>
          )}

          {(scenario.bathymetry.preset === 'custom' || scenario.initialElevation.preset === 'custom') && (
            <button
              type="button"
              onClick={() => onResetSculpt(isEtaBrush ? 'elevation' : 'bathymetry')}
              className="inline-flex items-center gap-1 rounded bg-slate-800 px-2 py-0.5 text-slate-300 hover:bg-rose-900/60 hover:text-rose-200"
              title="Reset sculpted field back to analytic preset"
            >
              <RotateCcw className="h-3 w-3" />
              Reset
            </button>
          )}
        </div>
      </div>

      {/* Interactive 2D Canvas */}
      <div className="relative min-h-[340px] flex-1 p-2">
        <canvas
          ref={canvasRef}
          onPointerDown={handlePointerDown}
          onPointerMove={handlePointerMove}
          onPointerUp={handlePointerUp}
          onPointerLeave={() => {
            setIsPainting(false);
            setProbe(null);
          }}
          className={`h-full w-full rounded-lg border border-slate-800 bg-slate-950 ${
            activeTool === 'inspect' ? 'cursor-crosshair' : 'cursor-cell'
          }`}
          data-testid="builder-preview-canvas"
        />
      </div>

      {/* Vertical Grid Cross-Section Visualizer */}
      {showVerticalGrid && (
        <VerticalGridPreview
          scenario={scenario}
          depthField={depthField}
          etaField={etaField}
        />
      )}

      {/* Bottom Live Cursor Telemetry & Colorbar Strip */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-t border-slate-800 bg-slate-950/70 px-3 py-2 font-mono text-[11px] text-slate-300">
        {probe ? (
          <div className="flex flex-wrap items-center gap-x-3 gap-y-1">
            <span>
              <span className="text-slate-500">cell</span> ({probe.i}, {probe.j})
            </span>
            <span>
              <span className="text-slate-500">xy</span> ({(probe.x / 1000).toFixed(2)},{' '}
              {(probe.y / 1000).toFixed(2)}) km
            </span>
            <span>
              <span className="text-slate-500">d</span>{' '}
              <strong className="text-cyan-300">{probe.d.toFixed(2)}</strong> m
            </span>
            <span>
              <span className="text-slate-500">η₀</span>{' '}
              <strong className="text-sky-300">{probe.eta.toFixed(3)}</strong> m
            </span>
            <span>
              <span className="text-slate-500">H₀</span>{' '}
              <strong className="text-emerald-300">{Math.max(0, probe.h).toFixed(2)}</strong> m
            </span>
            {scenario.tracer.enabled && (
              <span>
                <span className="text-slate-500">C₀</span>{' '}
                <strong className="text-fuchsia-300">{probe.tracer.toFixed(2)}</strong>
              </span>
            )}
            <span
              className={`rounded px-1.5 py-0.5 text-[10px] font-bold ${
                probe.stateLabel === 'WET'
                  ? 'bg-cyan-500/20 text-cyan-300'
                  : probe.stateLabel === 'DRY'
                    ? 'bg-amber-500/20 text-amber-300'
                    : 'bg-slate-700 text-slate-300'
              }`}
            >
              {probe.stateLabel}
            </span>
          </div>
        ) : (
          <div className="text-slate-400">
            Hover canvas to inspect <span className="text-slate-200">(x, y, d, η₀, H₀)</span> — or choose a brush tool
            to sculpt live.
          </div>
        )}

        <div className="flex items-center gap-2 text-[10px] text-slate-400">
          <span>
            Grid {scenario.grid.nx}×{scenario.grid.ny} ({((scenario.grid.nx * scenario.grid.dx) / 1000).toFixed(1)}×
            {((scenario.grid.ny * scenario.grid.dy) / 1000).toFixed(1)} km)
          </span>
          <span className="text-slate-600">|</span>
          <span>
            {activeLayer === 'elevation'
              ? `±${fieldStats.maxAbsEta.toFixed(3)} m`
              : activeLayer === 'tracer'
                ? `0 → ${fieldStats.maxTr.toFixed(2)}`
                : `${fieldStats.minD.toFixed(1)} → ${fieldStats.maxD.toFixed(1)} m`}
          </span>
        </div>
      </div>
    </div>
  );
}
