import type { PlanetaryTelemetrySummary } from '../../contracts';

export interface ZonalMeanPanelProps {
  telemetry: PlanetaryTelemetrySummary | null;
}

function fmtSci(v: number): string {
  if (!Number.isFinite(v)) return '—';
  const av = Math.abs(v);
  if (av === 0) return '0';
  if (av < 1e-3 || av >= 1e5) return v.toExponential(2);
  return v.toFixed(2);
}

function buildPolyline(
  lats: number[],
  values: number[],
  w: number,
  h: number,
  padX: number,
  padY: number,
): { points: string; zeroX: number; minV: number; maxV: number } {
  let minV = Infinity;
  let maxV = -Infinity;
  for (const v of values) {
    if (v < minV) minV = v;
    if (v > maxV) maxV = v;
  }
  if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
    minV = -1;
    maxV = 1;
  }
  const absMax = Math.max(Math.abs(minV), Math.abs(maxV), 1e-9);
  const lo = -absMax * 1.1;
  const hi = absMax * 1.1;
  const plotW = w - 2 * padX;
  const plotH = h - 2 * padY;

  const mapX = (v: number) => padX + ((v - lo) / (hi - lo)) * plotW;
  const mapY = (lat: number) => padY + ((90 - lat) / 180) * plotH;

  const pts = lats.map((lat, i) => `${mapX(values[i] ?? 0).toFixed(1)},${mapY(lat).toFixed(1)}`);
  return { points: pts.join(' '), zeroX: mapX(0), minV, maxV };
}

export function ZonalMeanPanel({ telemetry }: ZonalMeanPanelProps) {
  if (!telemetry) {
    return (
      <div className="flex h-full items-center justify-center rounded-xl border border-slate-800 bg-slate-950/90 p-4 text-xs text-slate-400">
        Waiting for cubed-sphere planetary telemetry…
      </div>
    );
  }

  const days = telemetry.time / 86400;
  const uChart = buildPolyline(telemetry.latDeg, telemetry.zonalMeanU, 260, 150, 28, 12);
  const hChart = buildPolyline(telemetry.latDeg, telemetry.zonalMeanH, 260, 150, 28, 12);

  return (
    <div className="flex h-full flex-col gap-2.5 overflow-y-auto rounded-xl border border-slate-800 bg-slate-950/95 p-3 text-xs text-slate-200">
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800/80 pb-2">
        <div className="flex items-center gap-2">
          <span className="rounded bg-indigo-500/20 px-1.5 py-0.5 font-mono text-[10px] font-semibold uppercase tracking-wider text-indigo-300">
            Cubed-Sphere C{telemetry.nc} ({6 * telemetry.nc * telemetry.nc} cells)
          </span>
          <span className="font-mono text-[11px] text-slate-300">
            Day {days.toFixed(2)} · Step {telemetry.step}
          </span>
        </div>
        <div className="flex flex-wrap items-center gap-2 font-mono text-[11px]">
          <span className="rounded border border-emerald-500/30 bg-emerald-500/10 px-2 py-0.5 text-emerald-300">
            ΔM/M₀: {fmtSci(telemetry.relMassDrift)}
          </span>
          <span className="rounded border border-sky-500/30 bg-sky-500/10 px-2 py-0.5 text-sky-300">
            ΔE/E₀: {fmtSci(telemetry.relEnergyDrift)}
          </span>
          {telemetry.w2L2Error !== undefined && (
            <span className="rounded border border-amber-500/40 bg-amber-500/15 px-2 py-0.5 font-semibold text-amber-200">
              W2 L₂(h): {fmtSci(telemetry.w2L2Error)}
            </span>
          )}
          <span className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-slate-300">
            |v|max: {telemetry.maxSpeed.toFixed(1)} m/s
          </span>
          <span className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-slate-300">
            CFL: {telemetry.cfl.toFixed(3)}
          </span>
          <span className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-slate-300">
            Lz: {fmtSci(telemetry.axialAngularMomentum)}
          </span>
        </div>
      </div>

      <div className="grid grid-cols-1 gap-3 md:grid-cols-2">
        {/* Zonal-mean eastward velocity ū(φ) */}
        <div className="rounded-lg border border-slate-800/90 bg-slate-900/60 p-2">
          <div className="mb-1 flex items-center justify-between text-[11px]">
            <span className="font-semibold text-cyan-300">Zonal-Mean Velocity ū(φ) [m/s]</span>
            <span className="font-mono text-[10px] text-slate-400">
              [{uChart.minV.toFixed(1)}, {uChart.maxV.toFixed(1)}]
            </span>
          </div>
          <svg viewBox="0 0 260 150" className="h-36 w-full">
            <line x1="28" y1="75" x2="232" y2="75" stroke="#334155" strokeDasharray="3 3" />
            <line
              x1={uChart.zeroX}
              y1="12"
              x2={uChart.zeroX}
              y2="138"
              stroke="#475569"
              strokeDasharray="2 2"
            />
            <text x="4" y="18" fill="#64748b" fontSize="9">
              90°N
            </text>
            <text x="8" y="78" fill="#94a3b8" fontSize="9">
              EQ
            </text>
            <text x="4" y="140" fill="#64748b" fontSize="9">
              90°S
            </text>
            <polyline
              fill="none"
              stroke="#22d3ee"
              strokeWidth="2"
              strokeLinejoin="round"
              points={uChart.points}
            />
          </svg>
        </div>

        {/* Zonal-mean free-surface anomaly η̄(φ) */}
        <div className="rounded-lg border border-slate-800/90 bg-slate-900/60 p-2">
          <div className="mb-1 flex items-center justify-between text-[11px]">
            <span className="font-semibold text-amber-300">Zonal-Mean Elevation η̄(φ) [m]</span>
            <span className="font-mono text-[10px] text-slate-400">
              [{hChart.minV.toFixed(1)}, {hChart.maxV.toFixed(1)}]
            </span>
          </div>
          <svg viewBox="0 0 260 150" className="h-36 w-full">
            <line x1="28" y1="75" x2="232" y2="75" stroke="#334155" strokeDasharray="3 3" />
            <line
              x1={hChart.zeroX}
              y1="12"
              x2={hChart.zeroX}
              y2="138"
              stroke="#475569"
              strokeDasharray="2 2"
            />
            <text x="4" y="18" fill="#64748b" fontSize="9">
              90°N
            </text>
            <text x="8" y="78" fill="#94a3b8" fontSize="9">
              EQ
            </text>
            <text x="4" y="140" fill="#64748b" fontSize="9">
              90°S
            </text>
            <polyline
              fill="none"
              stroke="#fbbf24"
              strokeWidth="2"
              strokeLinejoin="round"
              points={hChart.points}
            />
          </svg>
        </div>
      </div>
    </div>
  );
}
