import { useEffect, useRef, useState } from 'react';
import { Maximize2, Minimize2, Sparkles, Wind, X } from 'lucide-react';
import { sampleColormap, type ColormapName } from './colormaps';
import { formatScientific } from './fieldMetadata';
import {
  HYDRO3D_PROPERTY_META,
  layerZBoundsMeters,
  layerZMidMeters,
  type VerticalSlice2DResult,
} from './hydro3dVizHelpers';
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
  showStreamlines?: boolean;
  onToggleStreamlines?: () => void;
  onSelectLayerK?: (k: number) => void;
  onPresetAxis?: (axis: 'xz' | 'yz') => void;
  onClose: () => void;
}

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
  showStreamlines: externalShowStreamlines,
  onToggleStreamlines,
  onSelectLayerK,
  onPresetAxis,
  onClose,
}: VerticalSlice2DPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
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
        const [zLo, zHi] = layerZBoundsMeters(k, nz, zb, verticalGridKind, domainDepthM);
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
              const y00 = sy(layerZMidMeters(k, nz, zBed[s], verticalGridKind, domainDepthM));
              const y10 = sy(layerZMidMeters(k, nz, zBed[s + 1], verticalGridKind, domainDepthM));
              const y11 = sy(layerZMidMeters(k + 1, nz, zBed[s + 1], verticalGridKind, domainDepthM));
              const y01 = sy(layerZMidMeters(k + 1, nz, zBed[s], verticalGridKind, domainDepthM));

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

    // 3b. Optional in-plane (u_tan, w) RK2 Streamlines
    if (showStreamlines && ns >= 3 && nz >= 3) {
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
        const lenPhys = Math.max(1e-3, slice.totalLengthMeters);
        const aspect = zSpan / lenPhys;
        const sampleVelXZ = (sF: number, zM: number): [number, number] | null => {
          if (sF < 0 || sF > ns - 1 || zM > 0 || zM < zMin) return null;
          const s0 = Math.min(ns - 2, Math.max(0, Math.floor(sF)));
          const fs = sF - s0;
          if (wetCol[s0] === 0 && wetCol[s0 + 1] === 0) return null;
          const zbLocal = zBed[s0] * (1 - fs) + zBed[s0 + 1] * fs;
          if (zM < zbLocal) return null;

          // Map physical zM back to continuous layer index kF in [0..nz-1]
          let kF: number;
          if (isCartesian) {
            kF = ((zM - (-domainDepthM)) / Math.max(1e-3, domainDepthM)) * nz - 0.5;
          } else {
            kF = ((zM - zbLocal) / Math.max(1e-3, -zbLocal)) * nz - 0.5;
          }
          if (kF < 0 || kF > nz - 1) return null;
          const k0 = Math.min(nz - 2, Math.max(0, Math.floor(kF)));
          const fk = kF - k0;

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

        const seedCols = expanded ? 18 : 11;
        const seedRows = expanded ? 9 : 5;
        const maxSteps = expanded ? 34 : 20;
        const dsStep = (ns - 1) / (expanded ? 64 : 42);
        const dzPerDs = zSpan / Math.max(1, ns - 1);
        const wVisualScale = Math.max(1, Math.min(8, (maxU > 1e-8 && maxW > 1e-8 ? (maxU / maxW) * aspect : 1)));

        ctx.save();
        ctx.lineCap = 'round';
        ctx.lineJoin = 'round';
        ctx.lineWidth = expanded ? 1.25 : 1.0;

        for (let r = 0; r < seedRows; r++) {
          const zSeed = zMin + ((r + 0.5) / seedRows) * zSpan;
          for (let c = 0; c < seedCols; c++) {
            const sSeed = ((c + 0.5) / seedCols) * (ns - 1);
            const v0 = sampleVelXZ(sSeed, zSeed);
            if (!v0) continue;
            const speed0 = Math.hypot(v0[0], v0[1] * wVisualScale);
            if (speed0 < Math.max(maxU, maxW * wVisualScale) * 0.04) continue;

            const pts: Array<[number, number]> = [[sSeed, zSeed]];
            let cs = sSeed;
            let cz = zSeed;
            for (let step = 0; step < maxSteps; step++) {
              const vel1 = sampleVelXZ(cs, cz);
              if (!vel1) break;
              const mag1 = Math.hypot(vel1[0], vel1[1] * wVisualScale);
              if (mag1 < 1e-10) break;
              const dS1 = (vel1[0] / mag1) * dsStep;
              const dZ1 = ((vel1[1] * wVisualScale) / mag1) * dsStep * dzPerDs;
              const vel2 = sampleVelXZ(cs + 0.5 * dS1, cz + 0.5 * dZ1);
              if (!vel2) break;
              const mag2 = Math.hypot(vel2[0], vel2[1] * wVisualScale);
              if (mag2 < 1e-10) break;
              cs += (vel2[0] / mag2) * dsStep;
              cz += ((vel2[1] * wVisualScale) / mag2) * dsStep * dzPerDs;
              if (!sampleVelXZ(cs, cz)) break;
              pts.push([cs, cz]);
            }

            if (pts.length >= 3) {
              for (let p = 1; p < pts.length; p++) {
                const alpha = 0.22 + 0.62 * (p / pts.length);
                ctx.strokeStyle = `rgba(186, 230, 253, ${alpha.toFixed(3)})`;
                ctx.beginPath();
                ctx.moveTo(sx(pts[p - 1][0]), sy(pts[p - 1][1]));
                ctx.lineTo(sx(pts[p][0]), sy(pts[p][1]));
                ctx.stroke();
              }
            }
          }
        }
        ctx.restore();
      }
    }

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
            const zMid = layerZMidMeters(k, nz, zb, verticalGridKind, domainDepthM);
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
      const zLayer = layerZMidMeters(kClamped, nz, zMin, verticalGridKind, domainDepthM);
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
    ctx.textAlign = 'center';
    ctx.fillStyle = '#38bdf8';
    ctx.fillText(
      expanded
        ? `X–Z Vertical Section · ${ns} × ${nz}L · click to jump horizontal layer`
        : `Layer ${activeLayerK + 1}/${nz} (click slice to jump layer)`,
      padL + plotW * 0.5,
      H - 6,
    );
    ctx.textAlign = 'right';
    ctx.fillStyle = '#fbbf24';
    ctx.fillText(`B (${formatSliceLength(slice.totalLengthMeters)})`, padL + plotW, H - 6);

    ctx.restore();
  }, [activeLayerK, colormap, expanded, rangeMax, rangeMin, showContours, showInPlaneQuivers, showStreamlines, slice]);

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
            {expanded ? '2DV X–Z Vertical Section' : '2D Vertical Slice A→B'} · {meta.shortLabel} (
            {formatSliceLength(slice.totalLengthMeters)} × {slice.nz}L)
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            [{formatScientific(slice.minVal, 2)}, {formatScientific(slice.maxVal, 2)}] {meta.units}
          </span>
          {nonHydrostaticBadge && (
            <span
              data-testid="nh-pcg-badge"
              className="rounded border border-amber-500/40 bg-amber-950/50 px-1.5 py-0.5 font-mono text-[9.5px] font-semibold text-amber-200"
            >
              {nonHydrostaticBadge}
            </span>
          )}
        </div>
        <div className="flex items-center gap-1.5">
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
      <canvas
        ref={canvasRef}
        onClick={handleClickCanvas}
        className={
          expanded
            ? 'min-h-[240px] w-full flex-1 cursor-ns-resize rounded border border-slate-800 object-contain'
            : 'h-[114px] w-full cursor-ns-resize rounded border border-slate-800'
        }
      />
    </div>
  );
}
