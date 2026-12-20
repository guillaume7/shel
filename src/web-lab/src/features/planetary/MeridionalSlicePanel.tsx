import { useState } from 'react';
import type { Planetary3DTelemetrySummary } from '../../contracts';
import { getColormapLUT, type ColormapName } from '../telemetry/colormaps';

export interface MeridionalSlicePanelProps {
  telemetry: Planetary3DTelemetrySummary | null;
  activeLayerK: number;
  onSelectLayerK: (k: number) => void;
  /** Phase 3 (v5.2): Live Solar Constant multiplier slider callback for Snowball Earth hysteresis. */
  solarMultiplier?: number;
  onChangeSolarMultiplier?: (s: number) => void;
}

type SliceMetric = 'u' | 'temp' | 'psi';

function fmtSci(v: number): string {
  if (!Number.isFinite(v)) return '—';
  const av = Math.abs(v);
  if (av === 0) return '0';
  if (av < 1e-3 || av >= 1e5) return v.toExponential(2);
  return v.toFixed(2);
}

function sampleRgb(lut: Uint8Array, t: number): string {
  const idx = Math.max(0, Math.min(255, Math.floor(t * 255))) * 4;
  return `rgb(${lut[idx]},${lut[idx + 1]},${lut[idx + 2]})`;
}

export function MeridionalSlicePanel({
  telemetry,
  activeLayerK,
  onSelectLayerK,
  solarMultiplier,
  onChangeSolarMultiplier,
}: MeridionalSlicePanelProps) {
  const [metric, setMetric] = useState<SliceMetric>('u');

  if (!telemetry) {
    return (
      <div className="flex h-full items-center justify-center rounded-xl border border-slate-800 bg-slate-950/90 p-4 text-xs text-slate-400">
        Waiting for 3D baroclinic planetary GCM telemetry…
      </div>
    );
  }

  const isOcean = telemetry.mode === 'ocean_boussinesq';
  const days = telemetry.time / 86400;
  const nz = telemetry.nz;
  const nLat = telemetry.latDeg.length || 36;

  const data =
    metric === 'u'
      ? telemetry.zonalMeanU2d
      : metric === 'temp'
        ? telemetry.zonalMeanT2d
        : telemetry.zonalMeanPsi2d;

  const cmapName: ColormapName = metric === 'temp' ? 'Thermal' : 'RdBu';
  const lut = getColormapLUT(cmapName);

  let minV = Infinity;
  let maxV = -Infinity;
  for (const v of data) {
    if (Number.isFinite(v)) {
      if (v < minV) minV = v;
      if (v > maxV) maxV = v;
    }
  }
  if (!Number.isFinite(minV) || !Number.isFinite(maxV)) {
    minV = -1;
    maxV = 1;
  }
  if (metric !== 'temp') {
    const m = Math.max(Math.abs(minV), Math.abs(maxV), 1e-6);
    minV = -m;
    maxV = m;
  } else if (Math.abs(maxV - minV) < 1e-6) {
    maxV = minV + 1;
  }

  const span = maxV - minV;
  const metricMeta: Record<SliceMetric, { title: string; unit: string }> = {
    u: { title: 'Zonal-Mean Wind / Current ū(φ, z)', unit: 'm/s' },
    temp: { title: 'Zonal-Mean Temperature T̄(φ, z)', unit: isOcean ? '°C' : 'K' },
    psi: {
      title: isOcean ? 'Global Meridional Overturning Ψ(φ, z)' : 'Hadley / Ferrel Overturning Ψ(φ, σ)',
      unit: isOcean ? 'Sv' : '10⁹ kg/s',
    },
  };

  return (
    <div className="flex h-full flex-col gap-2 overflow-y-auto rounded-xl border border-slate-800 bg-slate-950/95 p-3 text-xs text-slate-200">
      {/* Header Telemetry Bar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800/80 pb-2">
        <div className="flex flex-wrap items-center gap-2">
          <span className="rounded bg-amber-500/20 px-1.5 py-0.5 font-mono text-[10px] font-semibold uppercase tracking-wider text-amber-300">
            3D Baroclinic C{telemetry.nc}×{telemetry.nz} ({(6 * telemetry.nc * telemetry.nc * telemetry.nz).toLocaleString()} cells)
          </span>
          <span className="font-mono text-[11px] text-slate-300">
            Day {days.toFixed(2)} · Step {telemetry.step}
          </span>
          <div className="flex items-center gap-1 rounded border border-slate-800 bg-slate-900 p-0.5 text-[10px]">
            {(
              [
                ['u', 'ū(φ,z)'],
                ['temp', 'T̄(φ,z)'],
                ['psi', 'Overturning Ψ'],
              ] as const
            ).map(([id, label]) => (
              <button
                key={id}
                type="button"
                onClick={() => setMetric(id)}
                className={`rounded px-2 py-0.5 ${
                  metric === id
                    ? 'bg-sky-500/25 font-semibold text-sky-200'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {label}
              </button>
            ))}
          </div>
        </div>

        <div className="flex flex-wrap items-center gap-1.5 font-mono text-[11px]">
          <span className="rounded border border-emerald-500/30 bg-emerald-500/10 px-2 py-0.5 text-emerald-300">
            ΔM/M₀: {fmtSci(telemetry.relMassDrift)}
          </span>
          <span className="rounded border border-cyan-500/30 bg-cyan-500/10 px-2 py-0.5 text-cyan-200">
            |v|max: {telemetry.maxSpeed.toFixed(isOcean ? 2 : 1)} m/s
          </span>
          <span className="rounded border border-orange-500/30 bg-orange-500/10 px-2 py-0.5 text-orange-200">
            T: [{telemetry.minTemp.toFixed(1)}, {telemetry.maxTemp.toFixed(1)}] {isOcean ? '°C' : 'K'}
          </span>
          <span className="rounded border border-violet-500/30 bg-violet-500/10 px-2 py-0.5 text-violet-200">
            |Ψ|max: {telemetry.maxOverturningPsi.toFixed(1)} {isOcean ? 'Sv' : '×10⁹ kg/s'}
          </span>
          {telemetry.enableMoisture && (
            <span className="rounded border border-sky-500/40 bg-sky-500/15 px-2 py-0.5 text-sky-200">
              Rain: {(telemetry.meanPrecipMmDay ?? 0).toFixed(1)} mm/d (max {(telemetry.maxPrecipMmDay ?? 0).toFixed(0)})
            </span>
          )}
          {telemetry.enableSeaIce && (
            <span className="rounded border border-slate-300/40 bg-slate-100/15 px-2 py-0.5 font-semibold text-white">
              Ice: {((telemetry.globalIceFraction ?? 0) * 100).toFixed(1)}% · T̄: {(telemetry.globalMeanTempK ?? 273).toFixed(1)} K
            </span>
          )}
          <span className="rounded border border-slate-700 bg-slate-900 px-2 py-0.5 text-slate-300">
            CFL: {telemetry.cfl.toFixed(3)}
          </span>
        </div>
      </div>

      {/* Phase 3 Interactive Snowball Earth Solar Constant Control */}
      {telemetry.enableSeaIce && onChangeSolarMultiplier && (
        <div className="flex flex-wrap items-center justify-between gap-2 rounded-lg border border-amber-500/30 bg-amber-950/20 px-2.5 py-1.5 text-[11px]">
          <div className="flex items-center gap-2">
            <span className="font-semibold text-amber-300">Solar Constant S/S₀</span>
            <input
              type="range"
              min={0.75}
              max={1.35}
              step={0.01}
              value={solarMultiplier ?? telemetry.solarMultiplier ?? 1.0}
              onChange={(e) => onChangeSolarMultiplier(Number(e.target.value))}
              className="w-36 accent-amber-400"
            />
            <span className="font-mono font-semibold text-amber-200">
              {(solarMultiplier ?? telemetry.solarMultiplier ?? 1.0).toFixed(2)}×
            </span>
          </div>
          <div className="flex items-center gap-1.5 font-mono text-[10px]">
            {[
              [0.8, '0.80× Freeze'],
              [1.0, '1.00× Modern'],
              [1.3, '1.30× Melt'],
            ].map(([val, lbl]) => (
              <button
                key={String(val)}
                type="button"
                onClick={() => onChangeSolarMultiplier(Number(val))}
                className="rounded border border-amber-500/40 bg-slate-900 px-2 py-0.5 text-amber-200 hover:bg-amber-500/20"
              >
                {lbl}
              </button>
            ))}
          </div>
        </div>
      )}

      {/* 2D Latitude-Height / Latitude-Pressure Heatmap Cross-Section (click any row to slice 3D Globe) */}
      <div className="flex flex-1 flex-col gap-1.5">
        <div className="flex items-center justify-between text-[11px]">
          <span className="font-semibold text-sky-300">
            {metricMeta[metric].title} ({metricMeta[metric].unit}) — click any level to slice 3D Globe
          </span>
          <div className="flex items-center gap-2 font-mono text-[10px] text-slate-400">
            <span>{fmtSci(minV)}</span>
            <div className="h-2.5 w-24 rounded-sm border border-slate-700" style={{ background: lut.cssGradient }} />
            <span>{fmtSci(maxV)}</span>
          </div>
        </div>

        <div className="flex flex-1 flex-col justify-center gap-0.5">
          {Array.from({ length: nz }, (_, k) => {
            const isSelected = k === activeLayerK;
            const label = telemetry.levelLabels[k] ?? `L${k}`;
            return (
              <button
                key={k}
                type="button"
                onClick={() => onSelectLayerK(k)}
                className={`group flex items-center gap-2 rounded px-1 py-0.5 text-left transition ${
                  isSelected
                    ? 'bg-sky-500/15 ring-1 ring-sky-400/70'
                    : 'hover:bg-slate-900'
                }`}
              >
                <span
                  className={`w-14 shrink-0 font-mono text-[10px] ${
                    isSelected ? 'font-bold text-sky-300' : 'text-slate-400'
                  }`}
                >
                  {label}
                </span>
                <div className="grid h-5 flex-1 overflow-hidden rounded-sm border border-slate-800/80" style={{ gridTemplateColumns: `repeat(${nLat}, minmax(0, 1fr))` }}>
                  {Array.from({ length: nLat }, (_, b) => {
                    const v = data[k * nLat + b] ?? 0;
                    const t = Math.max(0, Math.min(1, (v - minV) / span));
                    return (
                      <div
                        key={b}
                        style={{ backgroundColor: sampleRgb(lut.rgba8, t) }}
                        title={`${label}, ${telemetry.latDeg[b]?.toFixed(0)}°: ${fmtSci(v)} ${metricMeta[metric].unit}`}
                      />
                    );
                  })}
                </div>
              </button>
            );
          })}
          <div className="ml-16 flex justify-between font-mono text-[9px] text-slate-500">
            <span>90°S</span>
            <span>45°S</span>
            <span className="text-sky-400">EQ (0°)</span>
            <span>45°N</span>
            <span>90°N</span>
          </div>
        </div>
      </div>
    </div>
  );
}
