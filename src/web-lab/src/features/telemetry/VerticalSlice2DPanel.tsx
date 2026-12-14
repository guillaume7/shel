import { useEffect, useRef, useState } from 'react';
import { Wind, X } from 'lucide-react';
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
  onSelectLayerK?: (k: number) => void;
  onPresetAxis?: (axis: 'xz' | 'yz') => void;
  onClose: () => void;
}

/**
 * Interactive 2D Vertical Cross-Section (`distance s x depth z`) heatmap canvas
 * with seabed silhouette, active horizontal layer indicator line (clickable to jump layers),
 * and toggleable in-plane `(u_tan, w)` 2D velocity quivers.
 */
export function VerticalSlice2DPanel({
  slice,
  propKey,
  colormap,
  rangeMin,
  rangeMax,
  activeLayerK,
  onSelectLayerK,
  onPresetAxis,
  onClose,
}: VerticalSlice2DPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [showInPlaneQuivers, setShowInPlaneQuivers] = useState(true);
  const meta = HYDRO3D_PROPERTY_META[propKey];

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = 540;
    const H = 114;
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = '#020617';
    ctx.fillRect(0, 0, W, H);

    const padL = 44;
    const padR = 14;
    const padT = 12;
    const padB = 20;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;

    const { numSamples: ns, nz, zBed, wetCol, values, uTan, wVert, minZBed } = slice;
    const zMin = Math.min(minZBed, -1);
    const zMax = 0;
    const zSpan = Math.max(1e-3, zMax - zMin);

    const sx = (s: number) => padL + (ns > 1 ? (s / (ns - 1)) * plotW : 0);
    const sy = (z: number) => padT + ((zMax - z) / zSpan) * plotH;

    // 1. Render 2D vertical heatmap cells (distance s x depth layer k)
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
        ctx.fillRect(xLeft, yTop, wPx, Math.max(1.2, yBot - yTop + 0.6));
      }
    }

    // 2. Shade seabed silhouette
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

    // 3. Optional 2D in-plane velocity quivers (u_tan along A->B, w vertical)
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
        const strideS = Math.max(2, Math.round(ns / 16));
        const strideK = Math.max(1, Math.round(nz / 6));
        const maxLen = Math.min((plotW / ns) * strideS, (plotH / nz) * strideK) * 0.85;
        ctx.strokeStyle = 'rgba(248, 250, 252, 0.86)';
        ctx.fillStyle = 'rgba(248, 250, 252, 0.86)';
        ctx.lineWidth = 1.05;

        for (let k = Math.floor(strideK / 2); k < nz; k += strideK) {
          for (let s = Math.floor(strideS / 2); s < ns; s += strideS) {
            if (wetCol[s] === 0) continue;
            const idx = k * ns + s;
            const ut = uTan[idx];
            const wv = wVert[idx];
            // Normalize u_tan and w to their own scales so vertical overturning cells are clearly legible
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
            const vy = -(nyComp / mag) * len * 0.7; // +w points upward (-y canvas)

            ctx.beginPath();
            ctx.moveTo(px, py);
            ctx.lineTo(px + vx, py + vy);
            ctx.stroke();

            const ang = Math.atan2(vy, vx);
            const hl = Math.max(3, len * 0.34);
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

    // 4. Horizontal dashed indicator showing active 2D Map layer k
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

    // 5. Plot frame & axes
    ctx.strokeStyle = '#334155';
    ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, plotW, plotH);

    ctx.fillStyle = '#94a3b8';
    ctx.font = '9.5px ui-monospace, SFMono-Regular, monospace';
    ctx.textAlign = 'right';
    ctx.fillText('0m', padL - 5, padT + 8);
    ctx.fillText(`${(zMin * 0.5).toFixed(0)}m`, padL - 5, padT + plotH * 0.5 + 3);
    ctx.fillText(`${zMin.toFixed(0)}m`, padL - 5, padT + plotH);

    ctx.textAlign = 'left';
    ctx.fillStyle = '#fbbf24';
    ctx.fillText('A (0 km)', padL, H - 5);
    ctx.textAlign = 'center';
    ctx.fillStyle = '#38bdf8';
    ctx.fillText(`Layer ${activeLayerK + 1}/${nz} (click slice to jump layer)`, padL + plotW * 0.5, H - 5);
    ctx.textAlign = 'right';
    ctx.fillStyle = '#fbbf24';
    ctx.fillText(`B (${(slice.totalLengthMeters / 1000).toFixed(1)} km)`, padL + plotW, H - 5);

    ctx.restore();
  }, [activeLayerK, colormap, rangeMax, rangeMin, showInPlaneQuivers, slice]);

  const handleClickCanvas = (e: React.MouseEvent<HTMLCanvasElement>) => {
    if (!onSelectLayerK || slice.nz <= 1) return;
    const rect = e.currentTarget.getBoundingClientRect();
    const yRel = (e.clientY - rect.top) / Math.max(1, rect.height);
    // Map plot vertical region (~12/114 to 94/114) to k in [0..nz-1]
    const normTopToBot = Math.max(0, Math.min(1, (yRel - 12 / 114) / (82 / 114)));
    const k = Math.max(0, Math.min(slice.nz - 1, Math.round((1 - normTopToBot) * (slice.nz - 1))));
    onSelectLayerK(k);
  };

  return (
    <div
      data-testid="vertical-slice-2d-panel"
      className="border-t border-slate-800 bg-slate-950/95 px-2.5 py-2"
    >
      <div className="mb-1 flex flex-wrap items-center justify-between gap-2 text-[11px]">
        <div className="flex items-center gap-2">
          <span className="font-semibold text-amber-300">
            2D Vertical Slice A→B · {meta.shortLabel} ({(slice.totalLengthMeters / 1000).toFixed(2)} km × {slice.nz}L)
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            [{formatScientific(slice.minVal, 2)}, {formatScientific(slice.maxVal, 2)}] {meta.units}
          </span>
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
          <button
            type="button"
            onClick={onClose}
            className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-white"
            title="Close 2D Vertical Slice"
          >
            <X className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>
      <canvas
        ref={canvasRef}
        onClick={handleClickCanvas}
        className="h-[114px] w-full cursor-ns-resize rounded border border-slate-800"
      />
    </div>
  );
}
