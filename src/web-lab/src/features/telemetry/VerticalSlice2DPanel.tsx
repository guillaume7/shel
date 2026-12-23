import { useEffect, useMemo, useRef, useState } from 'react';
import { Maximize2, Minimize2, Sparkles, Wind, X } from 'lucide-react';
import { getColormapLUT, sampleColormap, type ColormapName } from './colormaps';
import { formatScientific } from './fieldMetadata';
import {
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerZBoundsMeters,
  layerZMidMeters,
  type VerticalSlice2DResult,
} from './hydro3dVizHelpers';
import {
  computeNiceScaleBar,
  drawCanvasScaleBar,
  drawCanvasWindCompass,
  type ActiveWindSummary,
} from './mapScaleWindHelpers';
import type { Hydro3DPropertyKey } from '../../contracts';

export interface VerticalSlice2DPanelProps {
  slice: VerticalSlice2DResult;
  propKey: Hydro3DPropertyKey;
  colormap: ColormapName;
  rangeMin: number;
  rangeMax: number;
  activeLayerK: number;
  expanded?: boolean;
  onToggleExpanded?: () => void;
  nonHydrostaticBadge?: string;
  windForcing?: ActiveWindSummary | null;
  showStreamlines?: boolean;
  onToggleStreamlines?: () => void;
  onSelectLayerK?: (k: number) => void;
  onPresetAxis?: (axis: 'xz' | 'yz') => void;
  /** Optional decoupled scalar selector for the 2D vertical transect ('sync' follows the top 2D Map). */
  slicePropMode?: Hydro3DPropertyKey | 'sync';
  onChangeSlicePropMode?: (next: Hydro3DPropertyKey | 'sync') => void;
  /** True when the vertical transect is rendering an independent scalar/colorbar from the top 2D Map. */
  decoupledColorbar?: boolean;
  onClose: () => void;
}

interface SliceStreamParticle {
  /** Horizontal physical coordinate along transect [0, totalLengthMeters]. */
  x: number;
  /** Physical depth coordinate [zMin, 0] (z <= 0). */
  z: number;
  age: number;
  maxAge: number;
  trail: Array<[number, number]>;
}

const SLICE_PARTICLE_COUNT_HERO = 460;
const SLICE_PARTICLE_COUNT_COMPACT = 210;
const SLICE_TRAIL_LENGTH = 14;

function formatSliceLength(meters: number): string {
  if (meters < 1000) return `${meters.toFixed(meters < 20 ? 1 : 0)} m`;
  return `${(meters / 1000).toFixed(2)} km`;
}

/**
 * Interactive 2D Vertical Cross-Section (`distance s × depth z`) heatmap canvas
 * with seabed silhouette, marching-squares isopycnal/isoline contours, active
 * horizontal layer indicator line (clickable to jump layers), toggleable in-plane
 * `(u_tan, w)` velocity quivers, and full-height 2DV Hero mode.
 */
export function VerticalSlice2DPanel({
  slice,
  propKey,
  colormap,
  rangeMin,
  rangeMax,
  activeLayerK,
  expanded = false,
  onToggleExpanded,
  nonHydrostaticBadge,
  windForcing = null,
  showStreamlines: externalShowStreamlines,
  onToggleStreamlines,
  onSelectLayerK,
  onPresetAxis,
  slicePropMode = 'sync',
  onChangeSlicePropMode,
  decoupledColorbar = false,
  onClose,
}: VerticalSlice2DPanelProps) {
  const lutCss = useMemo(() => getColormapLUT(colormap).cssGradient, [colormap]);
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const overlayCanvasRef = useRef<HTMLCanvasElement | null>(null);
  const particlesRef = useRef<SliceStreamParticle[]>([]);
  const latestSliceRef = useRef<VerticalSlice2DResult>(slice);
  latestSliceRef.current = slice;
  const [showInPlaneQuivers, setShowInPlaneQuivers] = useState(true);
  const [showContours, setShowContours] = useState(true);
  const [localShowStreamlines, setLocalShowStreamlines] = useState(false);
  const showStreamlines = externalShowStreamlines ?? localShowStreamlines;
  const handleToggleStreamlines = () => {
    if (onToggleStreamlines) {
      onToggleStreamlines();
    } else {
      setLocalShowStreamlines((prev) => !prev);
    }
  };
  const meta = HYDRO3D_PROPERTY_META[propKey];

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = expanded ? 1152 : 540;
    const H = expanded ? 396 : 114;
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = '#020617';
    ctx.fillRect(0, 0, W, H);

    const padL = expanded ? 50 : 44;
    const padR = expanded ? 18 : 14;
    const padT = expanded ? 14 : 12;
    const padB = expanded ? 24 : 20;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;

    const {
      numSamples: ns,
      nz,
      zBed,
      wetCol,
      values,
      uTan,
      wVert,
      minZBed,
      verticalGridKind,
      domainDepthM,
      verticalLayers,
    } = slice;
    const isCartesian = verticalGridKind === 'cartesian' || verticalGridKind === 'sigma_top';
    const zMin = isCartesian ? -Math.max(Math.abs(minZBed), domainDepthM, 1) : Math.min(minZBed, -1);
    const zMax = 0;
    const zSpan = Math.max(1e-3, zMax - zMin);

    const sx = (s: number) => padL + (ns > 1 ? (s / (ns - 1)) * plotW : 0);
    const sy = (z: number) => padT + ((zMax - z) / zSpan) * plotH;

    // 1. Render 2D vertical heatmap cells (distance s × depth layer k)
    // Honors exact Cartesian z-levels (clipped flush at zBed) as well as sigma-stretched grids.
    const colW = plotW / Math.max(1, ns - 1);
    for (let s = 0; s < ns; s++) {
      if (wetCol[s] === 0) continue;
      const zb = zBed[s];
      const xLeft = s === 0 ? padL : sx(s) - 0.5 * colW;
      const wPx = s === 0 || s === ns - 1 ? 0.5 * colW + 1 : colW + 1;

      for (let k = 0; k < nz; k++) {
        const val = values[k * ns + s];
        if (!Number.isFinite(val)) continue;
        const [zLo, zHi] = layerZBoundsMeters(k, nz, zb, verticalGridKind, domainDepthM, verticalLayers);
        if (zHi <= zb + 1e-6) continue;
        const yTop = sy(zHi);
        const yBot = sy(zLo);
        const [r, g, b] = sampleColormap(colormap, val, rangeMin, rangeMax);
        ctx.fillStyle = `rgb(${r},${g},${b})`;
        ctx.fillRect(xLeft, yTop, wPx, Math.max(1.2, yBot - yTop + 0.7));
      }
    }

    // 2. Crisp marching-squares isoline / isopycnal contours (reveals curling K-H billows!)
    if (showContours && ns >= 3 && nz >= 3 && Number.isFinite(rangeMin) && Number.isFinite(rangeMax)) {
      const span = rangeMax - rangeMin;
      if (span > 1e-12) {
        const nLevels = expanded ? 9 : 5;
        ctx.save();
        ctx.strokeStyle = expanded ? 'rgba(248, 250, 252, 0.34)' : 'rgba(248, 250, 252, 0.25)';
        ctx.lineWidth = expanded ? 0.95 : 0.75;
        for (let lv = 1; lv < nLevels; lv++) {
          const thr = rangeMin + (lv / nLevels) * span;
          ctx.beginPath();
          for (let k = 0; k < nz - 1; k++) {
            for (let s = 0; s < ns - 1; s++) {
              if (wetCol[s] === 0 || wetCol[s + 1] === 0) continue;
              const v00 = values[k * ns + s];
              const v10 = values[k * ns + (s + 1)];
              const v11 = values[(k + 1) * ns + (s + 1)];
              const v01 = values[(k + 1) * ns + s];
              if (!Number.isFinite(v00 + v10 + v11 + v01)) continue;

              const b0 = v00 >= thr ? 1 : 0;
              const b1 = v10 >= thr ? 2 : 0;
              const b2 = v11 >= thr ? 4 : 0;
              const b3 = v01 >= thr ? 8 : 0;
              const code = b0 | b1 | b2 | b3;
              if (code === 0 || code === 15) continue;

              const x0 = sx(s);
              const x1 = sx(s + 1);
              const y00 = sy(layerZMidMeters(k, nz, zBed[s], verticalGridKind, domainDepthM, verticalLayers));
              const y10 = sy(layerZMidMeters(k, nz, zBed[s + 1], verticalGridKind, domainDepthM, verticalLayers));
              const y11 = sy(layerZMidMeters(k + 1, nz, zBed[s + 1], verticalGridKind, domainDepthM, verticalLayers));
              const y01 = sy(layerZMidMeters(k + 1, nz, zBed[s], verticalGridKind, domainDepthM, verticalLayers));

              const pts: Array<[number, number]> = [];
              const interp = (va: number, vb: number) => {
                const d = vb - va;
                return Math.abs(d) > 1e-12 ? Math.max(0, Math.min(1, (thr - va) / d)) : 0.5;
              };
              if ((b0 > 0) !== (b1 > 0)) {
                const t = interp(v00, v10);
                pts.push([x0 + t * (x1 - x0), y00 + t * (y10 - y00)]);
              }
              if ((b1 > 0) !== (b2 > 0)) {
                const t = interp(v10, v11);
                pts.push([x1, y10 + t * (y11 - y10)]);
              }
              if ((b2 > 0) !== (b3 > 0)) {
                const t = interp(v01, v11);
                pts.push([x0 + t * (x1 - x0), y01 + t * (y11 - y01)]);
              }
              if ((b3 > 0) !== (b0 > 0)) {
                const t = interp(v00, v01);
                pts.push([x0, y00 + t * (y01 - y00)]);
              }
              if (pts.length >= 2) {
                ctx.moveTo(pts[0][0], pts[0][1]);
                ctx.lineTo(pts[1][0], pts[1][1]);
                if (pts.length === 4) {
                  ctx.moveTo(pts[2][0], pts[2][1]);
                  ctx.lineTo(pts[3][0], pts[3][1]);
                }
              }
            }
          }
          ctx.stroke();
        }
        ctx.restore();
      }
    }

    // 3. Shade seabed silhouette
    ctx.beginPath();
    ctx.moveTo(padL, padT + plotH);
    for (let s = 0; s < ns; s++) {
      ctx.lineTo(sx(s), sy(zBed[s]));
    }
    ctx.lineTo(padL + plotW, padT + plotH);
    ctx.closePath();
    ctx.fillStyle = '#473c2e';
    ctx.fill();
    ctx.strokeStyle = '#a88f70';
    ctx.lineWidth = 1.2;
    ctx.stroke();

    // 4. Optional 2D in-plane velocity quivers (u_tan along A->B, w vertical)
    if (showInPlaneQuivers) {
      let maxU = 0;
      let maxW = 0;
      for (let idx = 0; idx < uTan.length; idx++) {
        if (!Number.isFinite(values[idx])) continue;
        const au = Math.abs(uTan[idx]);
        const aw = Math.abs(wVert[idx]);
        if (au > maxU) maxU = au;
        if (aw > maxW) maxW = aw;
      }
      if (maxU > 1e-8 || maxW > 1e-8) {
        const targetCols = expanded ? 22 : 16;
        const targetRows = expanded ? 10 : 6;
        const strideS = Math.max(2, Math.round(ns / targetCols));
        const strideK = Math.max(1, Math.round(nz / targetRows));
        const maxLen = Math.min((plotW / ns) * strideS, (plotH / nz) * strideK) * 0.85;
        ctx.strokeStyle = 'rgba(248, 250, 252, 0.88)';
        ctx.fillStyle = 'rgba(248, 250, 252, 0.88)';
        ctx.lineWidth = expanded ? 1.2 : 1.05;

        for (let k = Math.floor(strideK / 2); k < nz; k += strideK) {
          for (let s = Math.floor(strideS / 2); s < ns; s += strideS) {
            if (wetCol[s] === 0) continue;
            const idx = k * ns + s;
            if (!Number.isFinite(values[idx])) continue;
            const ut = uTan[idx];
            const wv = wVert[idx];
            const nxComp = maxU > 1e-10 ? ut / maxU : 0;
            const nyComp = maxW > 1e-10 ? wv / maxW : 0;
            const mag = Math.hypot(nxComp, nyComp);
            if (mag < 0.08) continue;

            const zb = zBed[s];
            const zMid = layerZMidMeters(k, nz, zb, verticalGridKind, domainDepthM, verticalLayers);
            if (zMid <= zb + 1e-4) continue;
            const px = sx(s);
            const py = sy(zMid);
            const len = maxLen * Math.min(1, mag);
            const vx = (nxComp / mag) * len;
            const vy = -(nyComp / mag) * len * (expanded ? 0.85 : 0.7);

            ctx.beginPath();
            ctx.moveTo(px, py);
            ctx.lineTo(px + vx, py + vy);
            ctx.stroke();

            const ang = Math.atan2(vy, vx);
            const hl = Math.max(3.2, len * 0.34);
            ctx.beginPath();
            ctx.moveTo(px + vx, py + vy);
            ctx.lineTo(px + vx - hl * Math.cos(ang - 0.5), py + vy - hl * Math.sin(ang - 0.5));
            ctx.lineTo(px + vx - hl * Math.cos(ang + 0.5), py + vy - hl * Math.sin(ang + 0.5));
            ctx.closePath();
            ctx.fill();
          }
        }
      }
    }

    // 5. Horizontal dashed indicator showing active 2D Map layer k (subtle in Hero mode)
    if (!expanded) {
      const kClamped = Math.max(0, Math.min(nz - 1, activeLayerK));
      const zLayer = layerZMidMeters(kClamped, nz, zMin, verticalGridKind, domainDepthM, verticalLayers);
      const yLayer = sy(zLayer);
      ctx.save();
      ctx.strokeStyle = 'rgba(34, 211, 238, 0.9)';
      ctx.setLineDash([5, 4]);
      ctx.lineWidth = 1.2;
      ctx.beginPath();
      ctx.moveTo(padL, yLayer);
      ctx.lineTo(padL + plotW, yLayer);
      ctx.stroke();
      ctx.restore();
    }

    // 6. Plot frame & axes
    ctx.strokeStyle = '#334155';
    ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, plotW, plotH);

    ctx.fillStyle = '#94a3b8';
    ctx.font = `${expanded ? 11 : 9.5}px ui-monospace, SFMono-Regular, monospace`;
    ctx.textAlign = 'right';
    ctx.fillText('0m', padL - 6, padT + 9);
    ctx.fillText(`${(zMin * 0.5).toFixed(zMin > -15 ? 1 : 0)}m`, padL - 6, padT + plotH * 0.5 + 3);
    ctx.fillText(`${zMin.toFixed(zMin > -15 ? 1 : 0)}m`, padL - 6, padT + plotH);

    ctx.textAlign = 'left';
    ctx.fillStyle = '#fbbf24';
    ctx.fillText(slice.totalLengthMeters < 1000 ? 'A (0 m)' : 'A (0 km)', padL, H - 6);
    const dxSlice = slice.endpoints.x1 - slice.endpoints.x0;
    const dySlice = slice.endpoints.y1 - slice.endpoints.y0;
    const axisLabel =
      Math.abs(dySlice) > Math.abs(dxSlice) * 1.5
        ? 'Y–Z Vertical Section'
        : Math.abs(dxSlice) > Math.abs(dySlice) * 1.5
          ? 'X–Z Vertical Section'
          : 'A→B Vertical Section';
    ctx.textAlign = 'center';
    ctx.fillStyle = '#38bdf8';
    ctx.fillText(
      expanded
        ? `${axisLabel} · ${ns} × ${nz}L · click to jump horizontal layer`
        : `Layer ${activeLayerK + 1}/${nz} (click slice to jump layer)`,
      padL + plotW * 0.5,
      H - 6,
    );
    ctx.textAlign = 'right';
    ctx.fillStyle = '#fbbf24';
    ctx.fillText(`B (${formatSliceLength(slice.totalLengthMeters)})`, padL + plotW, H - 6);

    // 7. Spatial Scale Bar & Active Wind Forcing Indicator (when expanded or sufficiently wide)
    const sliceScale = computeNiceScaleBar(slice.totalLengthMeters, plotW, expanded ? 128 : 78);
    if (sliceScale && plotH >= 64) {
      drawCanvasScaleBar(ctx, padL + plotW - 6, padT + plotH - 6, sliceScale);
    }
    if (windForcing && expanded && plotW >= 320 && plotH >= 120) {
      const dxE = slice.endpoints.x1 - slice.endpoints.x0;
      const dyE = slice.endpoints.y1 - slice.endpoints.y0;
      const eLen = Math.max(1e-6, Math.hypot(dxE, dyE));
      drawCanvasWindCompass(ctx, padL + plotW - 6, padT + 6, windForcing, [dxE / eLen, dyE / eLen]);
    }

    ctx.restore();
  }, [activeLayerK, colormap, expanded, rangeMax, rangeMin, showContours, showInPlaneQuivers, slice, windForcing]);

  // 60 FPS Animated Advected Streamline Particles in physical (x, z) space —
  // matches the organic comet-tail particle rendering of Map2DViewport's X–Y Plan!
  useEffect(() => {
    const overlay = overlayCanvasRef.current;
    if (!overlay) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = expanded ? 1152 : 540;
    const H = expanded ? 396 : 114;
    if (overlay.width !== Math.round(W * dpr) || overlay.height !== Math.round(H * dpr)) {
      overlay.width = Math.round(W * dpr);
      overlay.height = Math.round(H * dpr);
    }
    const ctx = overlay.getContext('2d');
    if (!ctx) return;

    if (!showStreamlines) {
      ctx.clearRect(0, 0, overlay.width, overlay.height);
      return;
    }

    const padL = expanded ? 50 : 44;
    const padR = expanded ? 18 : 14;
    const padT = expanded ? 14 : 12;
    const padB = expanded ? 24 : 20;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;
    const targetCount = expanded ? SLICE_PARTICLE_COUNT_HERO : SLICE_PARTICLE_COUNT_COMPACT;

    const getSliceGeometry = (sl: VerticalSlice2DResult) => {
      const isCart = sl.verticalGridKind === 'cartesian' || sl.verticalGridKind === 'sigma_top';
      const zMin = isCart ? -Math.max(Math.abs(sl.minZBed), sl.domainDepthM, 1) : Math.min(sl.minZBed, -1);
      const zSpan = Math.max(1e-3, -zMin);
      const lenPhys = Math.max(1e-3, sl.totalLengthMeters);
      return { isCart, zMin, zSpan, lenPhys };
    };

    const sampleVelPhys = (
      sl: VerticalSlice2DResult,
      xPhys: number,
      zM: number,
      isCart: boolean,
      zMin: number,
      lenPhys: number,
    ): [number, number] | null => {
      const { numSamples: ns, nz, zBed, wetCol, values, uTan, wVert, domainDepthM } = sl;
      if (ns < 2 || nz < 2 || xPhys < 0 || xPhys > lenPhys || zM > 0 || zM < zMin) return null;
      const sF = (xPhys / lenPhys) * (ns - 1);
      const s0 = Math.min(ns - 2, Math.max(0, Math.floor(sF)));
      const fs = sF - s0;
      if (wetCol[s0] === 0 && wetCol[s0 + 1] === 0) return null;
      const zbLocal = zBed[s0] * (1 - fs) + zBed[s0 + 1] * fs;
      if (zM <= zbLocal + 1e-4) return null;

      const kF = isCart
        ? ((zM + domainDepthM) / Math.max(1e-3, domainDepthM)) * nz - 0.5
        : ((zM - zbLocal) / Math.max(1e-3, -zbLocal)) * nz - 0.5;
      if (kF < -0.5 || kF > nz - 0.5) return null;
      const kClamped = Math.max(0, Math.min(nz - 1.0001, kF));
      const k0 = Math.min(nz - 2, Math.max(0, Math.floor(kClamped)));
      const fk = kClamped - k0;

      const i00 = k0 * ns + s0;
      const i10 = k0 * ns + s0 + 1;
      const i01 = (k0 + 1) * ns + s0;
      const i11 = (k0 + 1) * ns + s0 + 1;
      if (
        !Number.isFinite(values[i00]) &&
        !Number.isFinite(values[i10]) &&
        !Number.isFinite(values[i01]) &&
        !Number.isFinite(values[i11])
      ) {
        return null;
      }
      const u =
        (uTan[i00] * (1 - fs) + uTan[i10] * fs) * (1 - fk) +
        (uTan[i01] * (1 - fs) + uTan[i11] * fs) * fk;
      const w =
        (wVert[i00] * (1 - fs) + wVert[i10] * fs) * (1 - fk) +
        (wVert[i01] * (1 - fs) + wVert[i11] * fs) * fk;
      if (!Number.isFinite(u) || !Number.isFinite(w)) return null;
      return [u, w];
    };

    const spawnParticle = (sl: VerticalSlice2DResult, randomizeAge: boolean): SliceStreamParticle => {
      const { isCart, zMin, lenPhys } = getSliceGeometry(sl);
      const { numSamples: ns, zBed, wetCol } = sl;
      const maxAge = 38 + Math.floor(Math.random() * 52);
      const age = randomizeAge ? Math.floor(Math.random() * maxAge) : 0;
      for (let attempt = 0; attempt < 30; attempt++) {
        const x = Math.random() * lenPhys;
        const sIdx = Math.min(ns - 1, Math.max(0, Math.round((x / lenPhys) * (ns - 1))));
        if (wetCol[sIdx] === 0) continue;
        const zb = zBed[sIdx];
        if (zb >= -1e-3) continue;
        const z = zb + 0.02 * -zb + Math.random() * (0.96 * -zb);
        if (sampleVelPhys(sl, x, z, isCart, zMin, lenPhys)) {
          return { x, z, age, maxAge, trail: [[x, z]] };
        }
      }
      const fx = Math.random() * lenPhys;
      const fz = zMin * (0.1 + 0.8 * Math.random());
      return { x: fx, z: fz, age, maxAge, trail: [[fx, fz]] };
    };

    // Initialize or resize particle pool cleanly
    const initSlice = latestSliceRef.current;
    if (particlesRef.current.length !== targetCount) {
      const arr: SliceStreamParticle[] = [];
      for (let i = 0; i < targetCount; i++) {
        arr.push(spawnParticle(initSlice, true));
      }
      particlesRef.current = arr;
    }

    let rafId = 0;
    const tick = () => {
      const sl = latestSliceRef.current;
      const { isCart, zMin, zSpan, lenPhys } = getSliceGeometry(sl);
      const pxPerMeterX = plotW / lenPhys;
      const pxPerMeterZ = plotH / zSpan;
      const toPxX = (xPhys: number) => padL + (xPhys / lenPhys) * plotW;
      const toPxY = (zM: number) => padT + ((0 - zM) / zSpan) * plotH;

      // Compute peak visual pixel speed so particles glide at ~2.6 px/frame (identical feel to X-Y top view)
      let maxSpdPx = 0;
      const { uTan, wVert, values } = sl;
      for (let idx = 0; idx < uTan.length; idx++) {
        if (!Number.isFinite(values[idx])) continue;
        const sp = Math.hypot(uTan[idx] * pxPerMeterX, wVert[idx] * pxPerMeterZ);
        if (Number.isFinite(sp) && sp > maxSpdPx) maxSpdPx = sp;
      }

      ctx.save();
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);

      // Clip cleanly to the plot viewport box
      ctx.beginPath();
      ctx.rect(padL, padT, plotW, plotH);
      ctx.clip();

      if (maxSpdPx > 1e-6) {
        const dtVis = (expanded ? 3.4 : 2.2) / maxSpdPx; // physical seconds per animation frame -> exact streamlines dx/u = dz/w!
        const particles = particlesRef.current;
        ctx.lineCap = 'round';
        ctx.lineJoin = 'round';
        const lw = expanded ? 1.3 : 1.05;

        for (let pIdx = 0; pIdx < particles.length; pIdx++) {
          const p = particles[pIdx];
          const v1 = sampleVelPhys(sl, p.x, p.z, isCart, zMin, lenPhys);
          if (!v1) {
            particles[pIdx] = spawnParticle(sl, false);
            continue;
          }
          const spdPx = Math.hypot(v1[0] * pxPerMeterX, v1[1] * pxPerMeterZ);
          p.age++;
          if (p.age > p.maxAge || spdPx < maxSpdPx * 0.008) {
            particles[pIdx] = spawnParticle(sl, false);
            continue;
          }

          // RK2 midpoint advection in exact physical (x, z) coordinates
          const midX = p.x + 0.5 * v1[0] * dtVis;
          const midZ = p.z + 0.5 * v1[1] * dtVis;
          const v2 = sampleVelPhys(sl, midX, midZ, isCart, zMin, lenPhys) ?? v1;
          const nextX = p.x + v2[0] * dtVis;
          const nextZ = p.z + v2[1] * dtVis;

          if (!sampleVelPhys(sl, nextX, nextZ, isCart, zMin, lenPhys)) {
            particles[pIdx] = spawnParticle(sl, false);
            continue;
          }

          p.x = nextX;
          p.z = nextZ;
          p.trail.push([p.x, p.z]);
          if (p.trail.length > SLICE_TRAIL_LENGTH) {
            p.trail.shift();
          }

          if (p.trail.length >= 2) {
            const lifeFade = Math.sin((p.age / Math.max(1, p.maxAge)) * Math.PI);
            for (let t = 1; t < p.trail.length; t++) {
              const alpha = (t / p.trail.length) * 0.78 * Math.max(0.2, lifeFade);
              ctx.strokeStyle = `rgba(224, 242, 254, ${alpha.toFixed(3)})`;
              ctx.lineWidth = lw;
              ctx.beginPath();
              ctx.moveTo(toPxX(p.trail[t - 1][0]), toPxY(p.trail[t - 1][1]));
              ctx.lineTo(toPxX(p.trail[t][0]), toPxY(p.trail[t][1]));
              ctx.stroke();
            }
          }
        }
      }

      ctx.restore();
      rafId = requestAnimationFrame(tick);
    };

    rafId = requestAnimationFrame(tick);
    return () => cancelAnimationFrame(rafId);
  }, [expanded, showStreamlines]);

  const handleClickCanvas = (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (!onSelectLayerK || slice.nz <= 1) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const yRel = (e.clientY - rect.top) / Math.max(1, rect.height);
    const padFracTop = expanded ? 14 / 396 : 12 / 114;
    const plotFrac = expanded ? 358 / 396 : 82 / 114;
    const normTopToBot = Math.max(0, Math.min(1, (yRel - padFracTop) / plotFrac));
    const k = Math.max(0, Math.min(slice.nz - 1, Math.round((1 - normTopToBot) * (slice.nz - 1))));
    onSelectLayerK(k);
  };

  return (
    <div
      data-testid="vertical-slice-2d-panel"
      className={
        expanded
          ? 'flex min-h-[280px] flex-1 flex-col bg-slate-950/95 px-2.5 py-2'
          : 'border-t border-slate-800 bg-slate-950/95 px-2.5 py-2'
      }
    >
      <div className="mb-1.5 flex flex-wrap items-center justify-between gap-2 text-[11px]">
        <div className="flex flex-wrap items-center gap-2">
          <span className="font-semibold text-amber-300">
            {expanded
              ? Math.abs(slice.endpoints.y1 - slice.endpoints.y0) >
                Math.abs(slice.endpoints.x1 - slice.endpoints.x0) * 1.5
                ? '2DV Y–Z Vertical Section'
                : '2DV X–Z Vertical Section'
              : '2D Vertical Slice A→B'}{' '}
            · {meta.shortLabel} (
            {formatSliceLength(slice.totalLengthMeters)} × {slice.nz}L)
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            [{formatScientific(slice.minVal, 2)}, {formatScientific(slice.maxVal, 2)}] {meta.units}
          </span>
          {decoupledColorbar && (
            <span
              className="inline-flex items-center gap-1 font-mono text-[9.5px] text-cyan-300/90"
              title={`Vertical transect color scale (${colormap}: ${formatScientific(rangeMin, 2)} to ${formatScientific(rangeMax, 2)} ${meta.units})`}
            >
              <span>{formatScientific(rangeMin, 2)}</span>
              <span
                className="inline-block h-2 w-14 rounded-sm border border-slate-700"
                style={{ background: lutCss }}
              />
              <span>{formatScientific(rangeMax, 2)}</span>
            </span>
          )}
          {nonHydrostaticBadge && (
            <span
              data-testid="nh-pcg-badge"
              className="rounded border border-amber-500/40 bg-amber-950/50 px-1.5 py-0.5 font-mono text-[9.5px] font-semibold text-amber-200"
            >
              {nonHydrostaticBadge}
            </span>
          )}
        </div>
        <div className="flex flex-wrap items-center gap-1.5">
          {onChangeSlicePropMode && (
            <select
              aria-label="Vertical Transect Scalar Property"
              data-testid="vertical-slice-prop-select"
              value={slicePropMode}
              onChange={(e) => onChangeSlicePropMode(e.target.value as Hydro3DPropertyKey | 'sync')}
              title="Choose an independent 3D scalar for the vertical transect (or Sync with 2D Map)"
              className={`rounded border px-1.5 py-0.5 text-[10px] font-medium outline-none transition ${
                slicePropMode !== 'sync'
                  ? 'border-amber-400/70 bg-amber-950/40 text-amber-200'
                  : 'border-slate-700 bg-slate-900 text-slate-200 hover:border-cyan-500'
              }`}
            >
              <option value="sync">Sync with 2D</option>
              {HYDRO3D_PROPERTY_KEYS.map((key) => (
                <option key={key} value={key}>
                  {HYDRO3D_PROPERTY_META[key].label}
                </option>
              ))}
            </select>
          )}
          {onPresetAxis && (
            <>
              <button
                type="button"
                onClick={() => onPresetAxis('xz')}
                className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-300 hover:border-cyan-500 hover:text-cyan-200"
                title="Center East–West (X–Z) vertical cross-section"
              >
                X–Z Mid
              </button>
              <button
                type="button"
                onClick={() => onPresetAxis('yz')}
                className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-300 hover:border-cyan-500 hover:text-cyan-200"
                title="Center South–North (Y–Z) vertical cross-section"
              >
                Y–Z Mid
              </button>
            </>
          )}
          <button
            type="button"
            onClick={() => setShowContours((prev) => !prev)}
            className={`rounded border px-1.5 py-0.5 text-[10px] transition ${
              showContours
                ? 'border-emerald-500/60 bg-emerald-500/20 text-emerald-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle isopycnal / isoline contour curves on the vertical slice"
          >
            Contours
          </button>
          <button
            type="button"
            data-testid="vertical-slice-streamlines-btn"
            onClick={handleToggleStreamlines}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[10px] transition ${
              showStreamlines
                ? 'border-sky-400/60 bg-sky-500/20 text-sky-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle 2D in-plane (u∥, w) RK2 streamlines on the vertical slice"
          >
            <Sparkles className="h-3 w-3" />
            Streamlines
          </button>
          <button
            type="button"
            onClick={() => setShowInPlaneQuivers((prev) => !prev)}
            className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[10px] transition ${
              showInPlaneQuivers
                ? 'border-cyan-500/60 bg-cyan-500/20 text-cyan-200'
                : 'border-slate-700 bg-slate-900 text-slate-400'
            }`}
            title="Toggle 2D in-plane (u_tan, w) velocity quivers on the vertical slice"
          >
            <Wind className="h-3 w-3" />
            (u∥, w)
          </button>
          {onToggleExpanded && (
            <button
              type="button"
              data-testid="vertical-slice-hero-toggle"
              onClick={onToggleExpanded}
              className={`inline-flex items-center gap-1 rounded border px-1.5 py-0.5 text-[10px] font-medium transition ${
                expanded
                  ? 'border-amber-400/60 bg-amber-500/20 text-amber-200'
                  : 'border-slate-700 bg-slate-900 text-slate-300 hover:border-cyan-500 hover:text-cyan-200'
              }`}
              title={expanded ? 'Switch to split X–Y Plan + X–Z Section view' : 'Expand X–Z Vertical Section to full height'}
            >
              {expanded ? <Minimize2 className="h-3 w-3" /> : <Maximize2 className="h-3 w-3" />}
              {expanded ? 'Show X–Y Plan' : 'Expand X–Z'}
            </button>
          )}
          {!expanded && (
            <button
              type="button"
              onClick={onClose}
              className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-white"
              title="Close 2D Vertical Slice"
            >
              <X className="h-3.5 w-3.5" />
            </button>
          )}
        </div>
      </div>
      <div
        className={
          expanded
            ? 'relative flex min-h-[240px] w-full flex-1 items-center justify-center'
            : 'relative h-[114px] w-full'
        }
      >
        <canvas
          ref={canvasRef}
          onClick={handleClickCanvas}
          className={
            expanded
              ? 'h-full w-full cursor-ns-resize rounded border border-slate-800 object-contain'
              : 'h-[114px] w-full cursor-ns-resize rounded border border-slate-800'
          }
        />
        <canvas
          ref={overlayCanvasRef}
          className={
            expanded
              ? 'pointer-events-none absolute inset-0 h-full w-full rounded object-contain'
              : 'pointer-events-none absolute inset-0 h-[114px] w-full rounded'
          }
        />
      </div>
    </div>
  );
}
