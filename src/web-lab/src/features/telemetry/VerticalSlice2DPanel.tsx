import { useEffect, useRef, useState } from 'react';
import { Maximize2, Minimize2, Wind, X } from 'lucide-react';
import { sampleColormap, type ColormapName } from './colormaps';
import { formatScientific } from './fieldMetadata';
import {
  HYDRO3D_PROPERTY_META,
  layerSigmaFraction,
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
  onSelectLayerK,
  onPresetAxis,
  onClose,
}: VerticalSlice2DPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [showInPlaneQuivers, setShowInPlaneQuivers] = useState(true);
  const [showContours, setShowContours] = useState(true);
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

    const { numSamples: ns, nz, zBed, wetCol, values, uTan, wVert, minZBed } = slice;
    const zMin = Math.min(minZBed, -1);
    const zMax = 0;
    const zSpan = Math.max(1e-3, zMax - zMin);

    const sx = (s: number) => padL + (ns > 1 ? (s / (ns - 1)) * plotW : 0);
    const sy = (z: number) => padT + ((zMax - z) / zSpan) * plotH;

    // 1. Render 2D vertical heatmap cells (distance s × depth layer k)
    const colW = plotW / Math.max(1, ns - 1);
    for (let s = 0; s < ns; s++) {
      if (wetCol[s] === 0) continue;
      const zb = zBed[s];
      const depthCol = Math.max(1e-3, -zb);
      const xLeft = s === 0 ? padL : sx(s) - 0.5 * colW;
      const wPx = s === 0 || s === ns - 1 ? 0.5 * colW + 1 : colW + 1;

      for (let k = 0; k < nz; k++) {
        const val = values[k * ns + s];
        if (!Number.isFinite(val)) continue;
        const zLo = zb + (k / nz) * depthCol;
        const zHi = zb + ((k + 1) / nz) * depthCol;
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
            const f0 = layerSigmaFraction(k, nz);
            const f1 = layerSigmaFraction(k + 1, nz);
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
              const y00 = sy(zBed[s] * (1 - f0));
              const y10 = sy(zBed[s + 1] * (1 - f0));
              const y11 = sy(zBed[s + 1] * (1 - f1));
              const y01 = sy(zBed[s] * (1 - f1));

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
            const ut = uTan[idx];
            const wv = wVert[idx];
            const nxComp = maxU > 1e-10 ? ut / maxU : 0;
            const nyComp = maxW > 1e-10 ? wv / maxW : 0;
            const mag = Math.hypot(nxComp, nyComp);
            if (mag < 0.08) continue;

            const zb = zBed[s];
            const zMid = zb + layerSigmaFraction(k, nz) * (0 - zb);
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
      const kFrac = layerSigmaFraction(Math.max(0, Math.min(nz - 1, activeLayerK)), nz);
      const zLayer = zMin + kFrac * zSpan;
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
  }, [activeLayerK, colormap, expanded, rangeMax, rangeMin, showContours, showInPlaneQuivers, slice]);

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
              title={expanded ? 'Return to split X–Y Plan + X–Z Slice view' : 'Expand X–Z Vertical Cross-Section to Hero View'}
            >
              {expanded ? <Minimize2 className="h-3 w-3" /> : <Maximize2 className="h-3 w-3" />}
              {expanded ? 'X–Y Plan' : 'X–Z Hero'}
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
