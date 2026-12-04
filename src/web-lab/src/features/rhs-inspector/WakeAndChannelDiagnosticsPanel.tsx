/**
 * Compact Wake & Channel Validation Diagnostics Panel (Stream A4).
 *
 * Displays:
 * 1. Boundary-masked interior `wakeBox` stats (enstrophy, elliptic vortex fraction,
 *    cyclone/anticyclone ratio, inertial instability count).
 * 2. Mooring Strouhal FFT / PSD spectrum with dominant shedding frequency f_s and St.
 * 3. Section volume flux balance Q(x, t) and island drag/lift coefficients C_D, C_L.
 * 4. Centerline Hovmöller (x, t) space-time canvas.
 */

import { useEffect, useMemo, useRef } from 'react';
import type {
  HovmollerSnapshot,
  IslandForceCoefficients,
  SectionFluxBalance,
  StrouhalSpectrumResult,
  WakeBoxStats,
} from './wakeDiagnostics';

export interface WakeAndChannelDiagnosticsPanelProps {
  wakeStats: WakeBoxStats | null;
  strouhal: StrouhalSpectrumResult | null;
  fluxBalance: SectionFluxBalance | null;
  islandForces: IslandForceCoefficients | null;
  hovmoller: HovmollerSnapshot | null;
  transectRow?: number;
  onTransectRowChange?: (row: number) => void;
  ny?: number;
}

function fmtSci(val: number): string {
  if (!Number.isFinite(val)) return '—';
  const abs = Math.abs(val);
  if (abs === 0) return '0';
  if (abs >= 0.01 && abs < 1000) return val.toFixed(3);
  return val.toExponential(2);
}

/**
 * Diverging blue-white-red RGB ramp for Hovmöller (x, t) canvas.
 */
function divergingRgb(norm: number): [number, number, number] {
  const clamped = Math.max(-1, Math.min(1, norm));
  if (clamped < 0) {
    const t = 1 + clamped; // 0 -> blue, 1 -> slate-white
    return [Math.round(37 + 204 * t), Math.round(99 + 146 * t), Math.round(235 + 14 * t)];
  }
  const t = clamped; // 0 -> slate-white, 1 -> crimson
  return [Math.round(241 - 16 * t), Math.round(245 - 208 * t), Math.round(249 - 206 * t)];
}

export function WakeAndChannelDiagnosticsPanel({
  wakeStats,
  strouhal,
  fluxBalance,
  islandForces,
  hovmoller,
  transectRow = 0,
  onTransectRowChange,
  ny = 64,
}: WakeAndChannelDiagnosticsPanelProps) {
  const canvasRef = useRef<HTMLCanvasElement | null>(null);

  // Render Hovmöller (x, t) canvas whenever snapshot updates
  useEffect(() => {
    const canvas = canvasRef.current;
    if (!canvas || !hovmoller || hovmoller.rows.length === 0 || hovmoller.nx === 0) return;
    const ctx = canvas.getContext('2d');
    if (!ctx) return;

    const width = hovmoller.nx;
    const height = hovmoller.rows.length;
    canvas.width = width;
    canvas.height = height;

    const img = ctx.createImageData(width, height);
    const maxAbs = Math.max(Math.abs(hovmoller.minVal), Math.abs(hovmoller.maxVal), 1e-12);

    for (let t = 0; t < height; t++) {
      // Latest time at top (row 0) or bottom (row height-1) -> newest at top
      const row = hovmoller.rows[height - 1 - t];
      for (let x = 0; x < width; x++) {
        const norm = (row[x] ?? 0) / maxAbs;
        const [r, g, b] = divergingRgb(norm);
        const p = (t * width + x) * 4;
        img.data[p] = r;
        img.data[p + 1] = g;
        img.data[p + 2] = b;
        img.data[p + 3] = 255;
      }
    }
    ctx.putImageData(img, 0, 0);
  }, [hovmoller]);

  const spectrumPath = useMemo(() => {
    if (!strouhal || strouhal.psd.length < 2) return '';
    const w = 220;
    const h = 54;
    const maxP = Math.max(strouhal.peakPower, 1e-24);
    const n = strouhal.psd.length;
    return strouhal.psd
      .map((p, idx) => {
        const x = (idx / Math.max(1, n - 1)) * w;
        const y = h - Math.min(1, Math.sqrt(Math.max(0, p) / maxP)) * (h - 6) - 3;
        return `${idx === 0 ? 'M' : 'L'}${x.toFixed(1)},${y.toFixed(1)}`;
      })
      .join(' ');
  }, [strouhal]);

  return (
    <div className="space-y-3 text-xs text-slate-200" data-testid="wake-channel-diagnostics-panel">
      {/* 1. Interior Wake-Box Stats */}
      <section className="rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <div className="mb-1.5 flex items-center justify-between">
          <span className="font-semibold tracking-wide text-slate-100">
            Interior Wake-Box Stats
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            {wakeStats ? `${wakeStats.cellCount} wet cells` : 'waiting'}
          </span>
        </div>
        {wakeStats ? (
          <div className="grid grid-cols-2 gap-2 font-mono text-[11px]">
            <div className="rounded bg-slate-950/60 px-2 py-1">
              <div className="text-[10px] text-slate-400">Z_wake (Enstrophy)</div>
              <div className="text-sky-300">{fmtSci(wakeStats.enstrophyWake)}</div>
            </div>
            <div className="rounded bg-slate-950/60 px-2 py-1">
              <div className="text-[10px] text-slate-400">Elliptic Fraction</div>
              <div className="text-emerald-300">
                {(wakeStats.ellipticFraction * 100).toFixed(1)}%
              </div>
            </div>
            <div className="rounded bg-slate-950/60 px-2 py-1">
              <div className="text-[10px] text-slate-400">|ζ⁺| / |ζ⁻| Asymmetry</div>
              <div className="text-amber-300">
                {Number.isFinite(wakeStats.cycloneAnticycloneRatio)
                  ? wakeStats.cycloneAnticycloneRatio.toFixed(2)
                  : '∞'}
              </div>
            </div>
            <div className="rounded bg-slate-950/60 px-2 py-1">
              <div className="text-[10px] text-slate-400">Inertial Instability</div>
              <div
                className={
                  wakeStats.inertialInstabilityCount > 0 ? 'text-rose-400' : 'text-slate-300'
                }
              >
                {wakeStats.inertialInstabilityCount} cells
              </div>
            </div>
          </div>
        ) : (
          <p className="text-[11px] text-slate-400">
            Run simulation with vorticity & Okubo-Weiss active to inspect interior wake metrics.
          </p>
        )}
      </section>

      {/* 2. Mooring Strouhal FFT / PSD */}
      <section className="rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <div className="mb-1.5 flex items-center justify-between">
          <span className="font-semibold tracking-wide text-slate-100">
            Mooring Strouhal FFT / PSD
          </span>
          <span className="font-mono text-[10px] text-slate-400">
            {strouhal ? `N=${strouhal.sampleCount}` : 'no samples'}
          </span>
        </div>
        {strouhal && strouhal.sampleCount >= 4 ? (
          <div className="space-y-1.5">
            <div className="flex flex-wrap gap-3 font-mono text-[11px]">
              <span>
                f_s:{' '}
                <strong className="text-sky-300">{fmtSci(strouhal.dominantFreqHz)} Hz</strong>
              </span>
              <span>
                T_s:{' '}
                <strong className="text-slate-200">
                  {strouhal.dominantPeriodSec > 0
                    ? `${strouhal.dominantPeriodSec.toFixed(0)} s`
                    : '—'}
                </strong>
              </span>
              <span>
                St:{' '}
                <strong className="text-emerald-300">
                  {strouhal.strouhalNumber.toFixed(3)}
                </strong>
              </span>
            </div>
            <svg
              viewBox="0 0 220 54"
              className="h-14 w-full rounded bg-slate-950/70"
              aria-label="Mooring Strouhal PSD spectrum"
            >
              {spectrumPath && (
                <path d={spectrumPath} fill="none" stroke="#38bdf8" strokeWidth="1.5" />
              )}
            </svg>
          </div>
        ) : (
          <p className="text-[11px] text-slate-400">
            Accumulating probe samples for Strouhal shedding spectrum…
          </p>
        )}
      </section>

      {/* 3. Section Volume Flux Q(x,t) & Island C_D / C_L */}
      <section className="rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <div className="mb-1.5 font-semibold tracking-wide text-slate-100">
          Section Flux Q(x,t) &amp; Island Forces
        </div>
        <div className="grid grid-cols-2 gap-2 font-mono text-[11px]">
          <div className="rounded bg-slate-950/60 px-2 py-1">
            <div className="text-[10px] text-slate-400">Section Fluxes (Sv)</div>
            {fluxBalance && fluxBalance.sections.length > 0 ? (
              <div className="space-y-0.5">
                {fluxBalance.sections.map((s) => (
                  <div key={s.ix} className="flex justify-between">
                    <span className="text-slate-400">ix={s.ix}</span>
                    <span className="text-sky-300">{s.fluxSv.toFixed(3)}</span>
                  </div>
                ))}
                <div className="text-[10px] text-slate-400">
                  ΔQ/Q: {(fluxBalance.relativeImbalance * 100).toFixed(2)}%
                </div>
              </div>
            ) : (
              <span className="text-slate-500">—</span>
            )}
          </div>
          <div className="rounded bg-slate-950/60 px-2 py-1">
            <div className="text-[10px] text-slate-400">Island Drag / Lift</div>
            {islandForces && islandForces.islandCellCount > 0 ? (
              <div className="space-y-0.5">
                <div className="flex justify-between">
                  <span className="text-slate-400">C_D</span>
                  <span className="text-amber-300">{islandForces.cd.toFixed(3)}</span>
                </div>
                <div className="flex justify-between">
                  <span className="text-slate-400">C_L</span>
                  <span className="text-emerald-300">{islandForces.cl.toFixed(3)}</span>
                </div>
                <div className="text-[10px] text-slate-400">
                  D≈{(islandForces.estimatedDiameterM / 1000).toFixed(1)} km
                </div>
              </div>
            ) : (
              <span className="text-slate-500">No interior island</span>
            )}
          </div>
        </div>
      </section>

      {/* 4. Centerline Hovmöller (x, t) Diagram */}
      <section className="rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <div className="mb-1.5 flex items-center justify-between gap-2">
          <span className="font-semibold tracking-wide text-slate-100">
            Centerline Hovmöller (x, t)
          </span>
          {onTransectRowChange && (
            <label className="flex items-center gap-1 font-mono text-[10px] text-slate-400">
              iy=
              <input
                type="number"
                min={0}
                max={Math.max(0, ny - 1)}
                value={transectRow}
                onChange={(e) => onTransectRowChange(Number(e.target.value))}
                className="w-12 rounded border border-slate-700 bg-slate-950 px-1 py-0.5 text-slate-200"
              />
            </label>
          )}
        </div>
        <canvas
          ref={canvasRef}
          className="h-20 w-full rounded border border-slate-800 bg-slate-950"
          style={{ imageRendering: 'pixelated' }}
        />
        <div className="mt-1 flex justify-between font-mono text-[10px] text-slate-400">
          <span>West (x=0)</span>
          <span>
            {hovmoller ? `${hovmoller.rows.length} slices` : '0 slices'}
          </span>
          <span>East (x=Lx)</span>
        </div>
      </section>
    </div>
  );
}
