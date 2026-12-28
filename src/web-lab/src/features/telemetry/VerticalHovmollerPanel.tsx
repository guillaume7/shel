import { useEffect, useMemo, useRef, useState } from 'react';
import { Download, Layers, X } from 'lucide-react';
import { getColormapLUT, sampleColormap, type ColormapName } from './colormaps';
import { formatScientific } from './fieldMetadata';
import {
  getHydro3DVolumeArray,
  HYDRO3D_PROPERTY_KEYS,
  HYDRO3D_PROPERTY_META,
  layerZMidMeters,
} from './hydro3dVizHelpers';
import type { Hydro3DPropertyKey, Hydro3DVolumeSnapshot } from '../../contracts';

export interface HovmollerSample {
  /** Simulation time in seconds. */
  timeSec: number;
  /** Layer-center depths z_mid [m] (negative downward, k = 0 bottom -> nz - 1 surface). */
  zMid: Float32Array;
  /** Column values at each layer k = 0..nz-1. */
  values: Float32Array;
  /** Optional mixed-layer depth [m] (positive depth below surface, NaN if unavailable). */
  mldMeters: number;
}

export interface VerticalHovmollerPanelProps {
  samples: HovmollerSample[];
  propKey: Hydro3DPropertyKey;
  onChangePropKey: (next: Hydro3DPropertyKey) => void;
  depthMeters: number;
  title?: string;
  onClose: () => void;
}

const HOVMOLLER_PROPS: readonly Hydro3DPropertyKey[] = HYDRO3D_PROPERTY_KEYS;

/**
 * Compute mixed-layer depth (positive meters below surface) via the canonical
 * ΔT = 0.2 °C surface-reference criterion from a temperature column profile `temp[0..nz]`.
 */
export function computeMixedLayerDepth(
  temp: ArrayLike<number>,
  zMid: ArrayLike<number>,
  deltaTC = 0.2,
): number {
  const nz = temp.length;
  if (nz < 2) return Number.NaN;
  const tSurf = temp[nz - 1];
  if (!Number.isFinite(tSurf)) return Number.NaN;
  for (let k = nz - 2; k >= 0; k--) {
    const tk = temp[k];
    if (!Number.isFinite(tk)) continue;
    if (Math.abs(tSurf - tk) >= deltaTC) {
      const tAbove = temp[k + 1];
      const zAbove = -zMid[k + 1];
      const zBelow = -zMid[k];
      const dAbove = Math.abs(tSurf - tAbove);
      const dBelow = Math.abs(tSurf - tk);
      const frac = dBelow > dAbove ? (deltaTC - dAbove) / (dBelow - dAbove) : 0;
      return Math.max(0, zAbove + Math.max(0, Math.min(1, frac)) * (zBelow - zAbove));
    }
  }
  return Math.max(0, -zMid[0]);
}

/**
 * Extract the central wet water-column profile from a 3D volume snapshot for
 * z-t Hovmöller accumulation.
 */
export function extractCenterColumnProfile(
  vol: Hydro3DVolumeSnapshot,
  propKey: Hydro3DPropertyKey,
  nx: number,
  ny: number,
  depthMeters: number,
  timeSec: number,
  _verticalLayersCfg?: number[],
): HovmollerSample | null {
  const nz = vol.nz;
  if (nz <= 0 || nx <= 0 || ny <= 0) return null;
  const arr = getHydro3DVolumeArray(vol, propKey);
  if (!arr || arr.length < nz * nx * ny) return null;

  const ic = Math.floor(nx / 2);
  const jc = Math.floor(ny / 2);
  const cellIdx = jc * nx + ic;
  const planeSize = nx * ny;

  const zMid = new Float32Array(nz);
  const values = new Float32Array(nz);
  for (let k = 0; k < nz; k++) {
    zMid[k] = layerZMidMeters(k, nz, depthMeters, 'sigma');
    values[k] = arr[k * planeSize + cellIdx];
  }

  let mldMeters = Number.NaN;
  const tempArr = getHydro3DVolumeArray(vol, 'temp');
  if (tempArr && tempArr.length >= nz * planeSize) {
    const tCol = new Float32Array(nz);
    for (let k = 0; k < nz; k++) {
      tCol[k] = tempArr[k * planeSize + cellIdx];
    }
    mldMeters = computeMixedLayerDepth(tCol, zMid, 0.2);
  }

  return { timeSec, zMid, values, mldMeters };
}

function formatTimeAxisLabel(timeSec: number, spanSec: number): string {
  if (spanSec >= 240 * 86400) {
    const months = ['Jan', 'Feb', 'Mar', 'Apr', 'May', 'Jun', 'Jul', 'Aug', 'Sep', 'Oct', 'Nov', 'Dec'];
    const day = (timeSec / 86400) % 365;
    const mIdx = Math.min(11, Math.max(0, Math.floor((day / 365) * 12)));
    return months[mIdx];
  }
  if (spanSec >= 72 * 3600) {
    return `${(timeSec / 86400).toFixed(spanSec >= 20 * 86400 ? 0 : 1)}d`;
  }
  return `${(timeSec / 3600).toFixed(1)}h`;
}

/**
 * Live Depth–Time (z–t) Hovmöller Heatmap Panel for 1D Water Column & 3D
 * Baroclinic thermocline evolution (GOTM / MOHID OWS Papa benchmark view).
 */
export function VerticalHovmollerPanel({
  samples,
  propKey,
  onChangePropKey,
  depthMeters,
  title = 'Depth–Time (z–t) Hovmöller Diagram',
  onClose,
}: VerticalHovmollerPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);
  const [showMld, setShowMld] = useState(true);
  const meta = HYDRO3D_PROPERTY_META[propKey];
  const colormap: ColormapName = meta.defaultColormap;
  const lutCss = useMemo(() => getColormapLUT(colormap).cssGradient, [colormap]);

  const { rangeMin, rangeMax } = useMemo(() => {
    let lo = Number.POSITIVE_INFINITY;
    let hi = Number.NEGATIVE_INFINITY;
    for (const s of samples) {
      for (let k = 0; k < s.values.length; k++) {
        const v = s.values[k];
        if (Number.isFinite(v)) {
          if (v < lo) lo = v;
          if (v > hi) hi = v;
        }
      }
    }
    if (!Number.isFinite(lo) || !Number.isFinite(hi) || hi - lo < 1e-12) {
      return { rangeMin: 0, rangeMax: 1 };
    }
    return { rangeMin: lo, rangeMax: hi };
  }, [samples]);

  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const dpr = Math.min(window.devicePixelRatio || 1, 2);
    const W = 760;
    const H = 220;
    canvas.width = Math.round(W * dpr);
    canvas.height = Math.round(H * dpr);
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    ctx.save();
    ctx.scale(dpr, dpr);
    ctx.fillStyle = '#020617';
    ctx.fillRect(0, 0, W, H);

    const padL = 52;
    const padR = 16;
    const padT = 14;
    const padB = 30;
    const plotW = W - padL - padR;
    const plotH = H - padT - padB;

    if (samples.length === 0) {
      ctx.fillStyle = '#64748b';
      ctx.font = '11px ui-monospace, SFMono-Regular, monospace';
      ctx.textAlign = 'center';
      ctx.fillText('Run simulation to record z–t vertical evolution…', padL + plotW / 2, padT + plotH / 2);
      ctx.restore();
      return;
    }

    const t0 = samples[0].timeSec;
    const t1 = samples[samples.length - 1].timeSec;
    const spanT = Math.max(t1 - t0, 1);
    const maxDepth = Math.max(depthMeters, 1);

    // Draw vertical profile strips
    const nS = samples.length;
    for (let sIdx = 0; sIdx < nS; sIdx++) {
      const sample = samples[sIdx];
      const x0 =
        nS === 1
          ? padL
          : padL + ((sample.timeSec - t0) / spanT) * plotW;
      const xNext =
        nS === 1
          ? padL + plotW
          : sIdx + 1 < nS
            ? padL + ((samples[sIdx + 1].timeSec - t0) / spanT) * plotW
            : padL + plotW;
      const stripW = Math.max(1.5, xNext - x0 + 0.6);
      const nz = sample.values.length;
      const layerH = plotH / Math.max(nz, 1);

      for (let k = 0; k < nz; k++) {
        const v = sample.values[k];
        if (!Number.isFinite(v)) continue;
        const [r, g, b] = sampleColormap(colormap, v, rangeMin, rangeMax);
        ctx.fillStyle = `rgb(${r},${g},${b})`;
        // k = nz-1 is surface (top), k = 0 is bottom
        const yTop = padT + ((nz - 1 - k) / nz) * plotH;
        ctx.fillRect(x0, yTop, stripW, layerH + 0.6);
      }
    }

    // Optional MLD (ΔT = 0.2 °C) dashed curve
    if (showMld && samples.length >= 2) {
      ctx.save();
      ctx.strokeStyle = 'rgba(248, 250, 252, 0.92)';
      ctx.lineWidth = 1.6;
      ctx.setLineDash([5, 3]);
      ctx.beginPath();
      let started = false;
      for (let sIdx = 0; sIdx < nS; sIdx++) {
        const mld = samples[sIdx].mldMeters;
        if (!Number.isFinite(mld)) continue;
        const x = padL + ((samples[sIdx].timeSec - t0) / spanT) * plotW;
        const y = padT + Math.max(0, Math.min(1, mld / maxDepth)) * plotH;
        if (!started) {
          ctx.moveTo(x, y);
          started = true;
        } else {
          ctx.lineTo(x, y);
        }
      }
      ctx.stroke();
      ctx.restore();
    }

    // Axes & Ticks
    ctx.strokeStyle = '#334155';
    ctx.lineWidth = 1;
    ctx.strokeRect(padL, padT, plotW, plotH);

    ctx.fillStyle = '#94a3b8';
    ctx.font = '10px ui-monospace, SFMono-Regular, monospace';
    ctx.textAlign = 'right';
    const yTicks = 4;
    for (let i = 0; i <= yTicks; i++) {
      const frac = i / yTicks;
      const y = padT + frac * plotH;
      const depthVal = Math.round(frac * maxDepth);
      ctx.fillText(`-${depthVal}m`, padL - 6, y + 3);
      if (i > 0 && i < yTicks) {
        ctx.strokeStyle = 'rgba(148, 163, 184, 0.2)';
        ctx.beginPath();
        ctx.moveTo(padL, y);
        ctx.lineTo(padL + plotW, y);
        ctx.stroke();
      }
    }

    ctx.textAlign = 'center';
    const xTicks = 6;
    for (let i = 0; i <= xTicks; i++) {
      const frac = i / xTicks;
      const x = padL + frac * plotW;
      const tTick = t0 + frac * spanT;
      ctx.fillText(formatTimeAxisLabel(tTick, spanT), x, padT + plotH + 16);
    }

    ctx.restore();
  }, [samples, colormap, rangeMin, rangeMax, depthMeters, showMld]);

  const handleExportPng = () => {
    const canvas = canvasRef.current;
    if (!canvas) return;
    const url = canvas.toDataURL('image/png');
    const a = document.createElement('a');
    a.href = url;
    a.download = `shel-hovmoller-${propKey}.png`;
    a.click();
  };

  return (
    <div className="border-t border-slate-800 bg-slate-950/95 px-2.5 py-2">
      <div className="mb-1.5 flex flex-wrap items-center justify-between gap-2 text-[11px]">
        <div className="flex items-center gap-2">
          <Layers className="h-3.5 w-3.5 text-cyan-400" />
          <span className="font-semibold text-cyan-200">{title}</span>
          <span className="font-mono text-[10px] text-slate-400">
            {samples.length} profiles · {meta.shortLabel} ∈ [{formatScientific(rangeMin, 2)}, {formatScientific(rangeMax, 2)}] {meta.units}
          </span>
        </div>
        <div className="flex items-center gap-2">
          <select
            aria-label="Hovmöller property"
            value={propKey}
            onChange={(e) => onChangePropKey(e.target.value as Hydro3DPropertyKey)}
            className="rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-200"
          >
            {HOVMOLLER_PROPS.map((k) => (
              <option key={k} value={k}>
                {HYDRO3D_PROPERTY_META[k].label}
              </option>
            ))}
          </select>
          <label className="flex cursor-pointer items-center gap-1 text-[10px] text-slate-300">
            <input
              type="checkbox"
              checked={showMld}
              onChange={(e) => setShowMld(e.target.checked)}
              className="accent-cyan-500"
            />
            MLD (ΔT=0.2°C)
          </label>
          <button
            type="button"
            onClick={handleExportPng}
            title="Export z–t Hovmöller PNG"
            className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] text-slate-300 hover:border-cyan-500/60 hover:text-cyan-200"
          >
            <Download className="h-3 w-3" />
            PNG
          </button>
          <button
            type="button"
            onClick={onClose}
            aria-label="Close z-t Hovmöller diagram"
            className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-white"
          >
            <X className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>

      <canvas
        ref={canvasRef}
        className="w-full rounded border border-slate-800/80 bg-slate-950"
        style={{ height: 210 }}
      />

      <div className="mt-1 flex items-center gap-2 text-[10px] text-slate-400">
        <span className="font-mono">{formatScientific(rangeMin, 2)}</span>
        <div
          className="h-2 flex-1 rounded-sm border border-slate-800"
          style={{ background: lutCss }}
        />
        <span className="font-mono">
          {formatScientific(rangeMax, 2)} {meta.units}
        </span>
      </div>
    </div>
  );
}
