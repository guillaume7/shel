import { Compass, Waves, Wind } from 'lucide-react';
import { useMemo } from 'react';
import type { ScenarioConfig } from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { computeGfdAnalyticalScales } from './gfdPresets';

export interface GfdTheoryBadgeProps {
  /** Optional explicit scenario; falls back to active `useLabStore().scenario` when omitted. */
  scenario?: ScenarioConfig;
  /** Compact inline layout suitable for toolbar/header badges. */
  compact?: boolean;
}

function formatLength(meters: number | null): string {
  if (meters === null || !Number.isFinite(meters)) return '—';
  if (meters >= 1000) {
    const km = meters / 1000;
    return km >= 100 ? `${km.toFixed(0)} km` : `${km.toFixed(1)} km`;
  }
  return `${meters.toFixed(1)} m`;
}

function formatCells(cells: number | null): string {
  if (cells === null || !Number.isFinite(cells)) return '';
  return `${cells.toFixed(1)} Δx`;
}

function GfdTheoryBadgeView({
  scenario,
  compact = false,
}: {
  scenario: ScenarioConfig;
  compact?: boolean;
}) {
  const scales = useMemo(() => computeGfdAnalyticalScales(scenario), [scenario]);

  if (compact) {
    return (
      <div
        className="inline-flex flex-wrap items-center gap-2 rounded-md border border-slate-800 bg-slate-950/80 px-2.5 py-1 text-[11px] text-slate-200"
        data-testid="gfd-theory-badge"
      >
        <span className="inline-flex items-center gap-1 font-semibold text-cyan-300">
          <Compass className="h-3.5 w-3.5" />
          {scales.dominantRegimeLabel}
        </span>
        <span className="text-slate-400">
          c = <strong className="text-slate-100">{scales.gravityWaveSpeedMs.toFixed(2)} m/s</strong>
        </span>
        {scales.rossbyRadiusM !== null && (
          <span className="text-slate-400">
            R<sub>d</sub> = <strong className="text-emerald-300">{formatLength(scales.rossbyRadiusM)}</strong>
          </span>
        )}
        {scales.equatorialRadiusM !== null && (
          <span className="text-slate-400">
            L<sub>eq</sub> = <strong className="text-sky-300">{formatLength(scales.equatorialRadiusM)}</strong>
          </span>
        )}
        {scales.stommelWidthM !== null && (
          <span className="text-slate-400">
            δ<sub>S</sub> = <strong className="text-amber-300">{formatLength(scales.stommelWidthM)}</strong>
          </span>
        )}
        {scales.munkWidthM !== null && (
          <span className="text-slate-400">
            δ<sub>M</sub> = <strong className="text-violet-300">{formatLength(scales.munkWidthM)}</strong>
          </span>
        )}
      </div>
    );
  }

  return (
    <div
      className="rounded-lg border border-slate-800 bg-slate-950/75 p-3 space-y-3 text-slate-200"
      data-testid="gfd-theory-badge"
    >
      <div className="flex items-center justify-between gap-2">
        <div className="flex items-center gap-1.5">
          <Compass className="h-4 w-4 text-cyan-400" />
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-100">
            GFD Analytical Scales
          </h3>
        </div>
        <span className="rounded border border-cyan-500/40 bg-cyan-500/15 px-2 py-0.5 text-[10px] font-semibold text-cyan-200">
          {scales.dominantRegimeLabel}
        </span>
      </div>

      <div className="grid grid-cols-2 gap-2 text-xs">
        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="flex items-center gap-1 text-[10px] uppercase tracking-wide text-slate-400">
            <Waves className="h-3 w-3 text-sky-400" />
            <span>Wave Speed c = √(gH)</span>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-slate-100">
            {scales.gravityWaveSpeedMs.toFixed(2)} m/s
          </div>
          <div className="text-[10px] text-slate-400">
            H ≈ {scales.depthMeanM.toFixed(1)} m · CFL {scales.cfl1d.toFixed(3)}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            Rossby Radius R<sub>d</sub> = c/|f<sub>0</sub>|
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-emerald-300">
            {formatLength(scales.rossbyRadiusM)}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerRossby !== null ? formatCells(scales.cellsPerRossby) : 'f0 = 0 (equatorial / non-rot.)'}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            Equatorial Radius L<sub>eq</sub> = √(c/β)
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-sky-300">
            {formatLength(scales.equatorialRadiusM)}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerEquatorialRadius !== null
              ? formatCells(scales.cellsPerEquatorialRadius)
              : 'β = 0 (f-plane)'}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="flex items-center gap-1 text-[10px] uppercase tracking-wide text-slate-400">
            <Wind className="h-3 w-3 text-amber-400" />
            <span>Stommel Layer δ<sub>S</sub> = r/(βH)</span>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-amber-300">
            {formatLength(scales.stommelWidthM)}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerStommelWidth !== null
              ? formatCells(scales.cellsPerStommelWidth)
              : 'Requires β > 0 & linear drag'}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            Munk Layer δ<sub>M</sub> = (ν/β)<sup>1/3</sup>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-violet-300">
            {formatLength(scales.munkWidthM)}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerMunkWidth !== null
              ? formatCells(scales.cellsPerMunkWidth)
              : 'Requires β > 0 & viscosity ν'}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            {scales.reynoldsNumber !== null ? 'Wake Reynolds Re' : 'Wind / Inflow Mode'}
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-cyan-200">
            {scales.reynoldsNumber !== null
              ? `Re ≈ ${scales.reynoldsNumber.toFixed(1)}`
              : scenario.windPattern?.kind ?? (scenario.backgroundInflow?.enabled ? 'inflow' : 'free')}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.strouhalPeriodSec !== null
              ? `T_shed ≈ ${scales.strouhalPeriodSec.toFixed(0)} s (St≈0.165)`
              : scenario.backgroundInflow?.enabled
                ? `U0 = ${scenario.backgroundInflow.u0.toFixed(2)} m/s`
                : `Leapfrog 2·CFL₂D = ${scales.leapfrogStabilityRatio.toFixed(2)}`}
          </div>
        </div>
      </div>
    </div>
  );
}

function ConnectedGfdTheoryBadge({ compact }: { compact?: boolean }) {
  const { scenario } = useLabStore();
  return <GfdTheoryBadgeView scenario={scenario} compact={compact} />;
}

/**
 * Live analytical geophysical fluid dynamics scale overlay (δ_S, δ_M, R_d, L_eq, c = √(gH)).
 */
export function GfdTheoryBadge({ scenario, compact = false }: GfdTheoryBadgeProps) {
  if (scenario) {
    return <GfdTheoryBadgeView scenario={scenario} compact={compact} />;
  }
  return <ConnectedGfdTheoryBadge compact={compact} />;
}
