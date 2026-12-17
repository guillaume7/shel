import { BookOpen, Compass, Layers, Waves, Wind } from 'lucide-react';
import { useMemo } from 'react';
import type { ScenarioConfig } from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { computeGfdAnalyticalScales } from './gfdPresets';

export interface GfdTheoryBadgeProps {
  /** Optional explicit scenario; falls back to active `useLabStore().scenario` when omitted. */
  scenario?: ScenarioConfig;
  /** Compact inline layout suitable for toolbar/header badges. */
  compact?: boolean;
  /** Optional callback to open the Lexicon directly on a dimensionless number or Vaschy–Buckingham theorem. */
  onOpenLexicon?: (entryId: string) => void;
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

function formatDimless(v: number | null, opts?: { inviscidLabel?: string }): string {
  if (v === null || !Number.isFinite(v)) return opts?.inviscidLabel ?? '—';
  const abs = Math.abs(v);
  if (abs === 0) return '0';
  if (abs >= 1e5 || abs < 1e-3) return v.toExponential(1);
  if (abs >= 100) return v.toFixed(0);
  if (abs >= 10) return v.toFixed(1);
  return v.toFixed(2);
}

function GfdTheoryBadgeView({
  scenario,
  compact = false,
  onOpenLexicon,
}: {
  scenario: ScenarioConfig;
  compact?: boolean;
  onOpenLexicon?: (entryId: string) => void;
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
        {scales.reynoldsNumber !== null && (
          <span className="text-slate-400">
            Re = <strong className="text-cyan-200">{formatDimless(scales.reynoldsNumber)}</strong>
          </span>
        )}
        {scales.rossbyNumber !== null && (
          <span className="text-slate-400">
            Ro = <strong className="text-emerald-300">{formatDimless(scales.rossbyNumber)}</strong>
          </span>
        )}
        {scales.burgerNumber !== null && (
          <span className="text-slate-400">
            Bu = <strong className="text-fuchsia-300">{formatDimless(scales.burgerNumber)}</strong>
          </span>
        )}
        <span className="text-slate-400">
          Fr = <strong className="text-amber-200">{formatDimless(scales.internalFroudeNumber ?? scales.froudeNumber)}</strong>
        </span>
        <span className="text-slate-400">
          Ma = <strong className="text-slate-300">{formatDimless(scales.machNumber)}</strong>
        </span>
        {scales.rossbyRadiusM !== null && (
          <span className="text-slate-400">
            R<sub>d</sub> = <strong className="text-emerald-300">{formatLength(scales.internalRossbyRadiusM ?? scales.rossbyRadiusM)}</strong>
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

  const dimlessGroups: Array<{
    symbol: string;
    name: string;
    value: string;
    detail: string;
    lexiconId: string;
    accent: string;
  }> = [
    {
      symbol: 'Re',
      name: 'Reynolds',
      value: formatDimless(scales.reynoldsNumber, { inviscidLabel: '∞ (inviscid)' }),
      detail: scales.strouhalPeriodSec
        ? `U·L/ν · T_shed≈${scales.strouhalPeriodSec.toFixed(0)}s`
        : 'U·L / ν_eff',
      lexiconId: 'dim-reynolds',
      accent: 'text-cyan-300',
    },
    {
      symbol: 'Ro',
      name: 'Rossby',
      value: formatDimless(scales.rossbyNumber),
      detail: scales.rossbyNumber !== null
        ? scales.rossbyNumber < 0.2
          ? 'Geostrophic (Ro ≪ 1)'
          : scales.rossbyNumber <= 1.2
            ? 'Ageostrophic / cyclostrophic'
            : 'Inertia-dominated'
        : 'Non-rotating (f₀ = 0)',
      lexiconId: 'dim-rossby',
      accent: 'text-emerald-300',
    },
    {
      symbol: 'Bu',
      name: 'Burger',
      value: formatDimless(scales.burgerNumber),
      detail: scales.internalRossbyRadiusM !== null
        ? `(R_d1/L)² · R_d1=${formatLength(scales.internalRossbyRadiusM)}`
        : scales.rossbyRadiusM !== null
          ? `(R_d/L)² · barotropic`
          : 'Requires f₀ ≠ 0',
      lexiconId: 'dim-burger',
      accent: 'text-fuchsia-300',
    },
    {
      symbol: scales.internalFroudeNumber !== null ? 'Fr / Fr_i' : 'Fr',
      name: 'Froude (Ma_sw)',
      value: scales.internalFroudeNumber !== null
        ? `${formatDimless(scales.froudeNumber)} / ${formatDimless(scales.internalFroudeNumber)}`
        : formatDimless(scales.froudeNumber),
      detail: scales.internalFroudeNumber !== null
        ? `${scales.internalFroudeLabel} (${scales.internalFroudeNumber >= 1 ? 'supercritical' : 'subcritical'})`
        : `U / √(gH) (${scales.froudeNumber >= 1 ? 'supercritical' : 'subcritical'})`,
      lexiconId: 'dim-mach-froude',
      accent: 'text-amber-300',
    },
    {
      symbol: 'Ma',
      name: 'Acoustic Mach',
      value: formatDimless(scales.machNumber),
      detail: 'U / c_s (1500 m/s) ≪ 1 → Boussinesq valid',
      lexiconId: 'dim-mach-froude',
      accent: 'text-sky-300',
    },
    {
      symbol: 'Ek',
      name: 'Ekman',
      value: formatDimless(scales.ekmanNumber),
      detail: scales.ekmanNumber !== null ? 'ν / (|f₀|·H² or L²)' : 'Requires f₀ ≠ 0 & ν > 0',
      lexiconId: 'dim-ekman',
      accent: 'text-violet-300',
    },
    {
      symbol: 'Ri',
      name: 'Richardson',
      value: formatDimless(scales.richardsonNumber),
      detail: scales.richardsonNumber !== null
        ? scales.richardsonNumber < 0.25
          ? 'Ri < 0.25 (K–H shear unstable)'
          : 'Stratification-stabilized'
        : 'Barotropic (N = 0)',
      lexiconId: 'dim-richardson',
      accent: 'text-rose-300',
    },
    {
      symbol: 'Pe',
      name: 'Péclet',
      value: formatDimless(scales.pecletNumber, { inviscidLabel: '∞ (K=0)' }),
      detail: scales.gridPecletNumber !== null
        ? `Pe_Δ = ${formatDimless(scales.gridPecletNumber)} (adv/diff)`
        : 'Advection-only (K = 0)',
      lexiconId: 'dim-peclet-aspect',
      accent: 'text-teal-300',
    },
    {
      symbol: 'δ',
      name: 'Aspect H/L',
      value: formatDimless(scales.aspectRatio),
      detail: scales.aspectRatio < 0.05
        ? 'Hydrostatic (δ² ≪ 1)'
        : 'Non-hydrostatic regime (δ ~ O(0.1–1))',
      lexiconId: 'dim-peclet-aspect',
      accent: 'text-indigo-300',
    },
  ];

  return (
    <div
      className="rounded-lg border border-slate-800 bg-slate-950/75 p-3 space-y-3 text-slate-200"
      data-testid="gfd-theory-badge"
    >
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex items-center gap-1.5">
          <Compass className="h-4 w-4 text-cyan-400" />
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-100">
            GFD Analytical Scales &amp; Similitude (Π-Groups)
          </h3>
        </div>
        <div className="flex items-center gap-1.5">
          {onOpenLexicon && (
            <button
              type="button"
              onClick={() => onOpenLexicon('theory-vaschy-buckingham')}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-900 px-1.5 py-0.5 text-[10px] font-medium text-cyan-300 hover:border-cyan-500/60 hover:text-cyan-200"
              title="Open Vaschy–Buckingham Π-Theorem & Similitude Theory in Lexicon"
            >
              <BookOpen className="h-3 w-3" />
              <span>Π-Theorem</span>
            </button>
          )}
          <span className="rounded border border-cyan-500/40 bg-cyan-500/15 px-2 py-0.5 text-[10px] font-semibold text-cyan-200">
            {scales.dominantRegimeLabel}
          </span>
        </div>
      </div>

      {/* Characteristic Scales Summary Strip */}
      <div className="flex flex-wrap items-center gap-x-3 gap-y-1 rounded-md border border-slate-800/80 bg-slate-900/50 px-2.5 py-1.5 font-mono text-[10px] text-slate-300">
        <span>
          H = <strong className="text-slate-100">{scales.depthMeanM.toFixed(1)} m</strong>
        </span>
        <span>
          L = <strong className="text-slate-100">{formatLength(scales.lengthScaleM)}</strong>{' '}
          <span className="text-slate-500">({scales.lengthScaleLabel})</span>
        </span>
        <span>
          U = <strong className="text-slate-100">{scales.velocityScaleMs.toFixed(2)} m/s</strong>{' '}
          <span className="text-slate-500">({scales.velocityScaleLabel})</span>
        </span>
        {scales.buoyancyFreqS1 !== null && (
          <span>
            N = <strong className="text-cyan-300">{scales.buoyancyFreqS1.toExponential(2)} s⁻¹</strong>
          </span>
        )}
      </div>

      {/* Dimensionless Vaschy–Buckingham Numbers Grid */}
      <div>
        <div className="mb-1.5 flex items-center gap-1 text-[10px] font-semibold uppercase tracking-wider text-slate-400">
          <Layers className="h-3 w-3 text-cyan-400" />
          <span>Dimensionless Numbers</span>
        </div>
        <div className="grid grid-cols-3 gap-1.5 text-xs">
          {dimlessGroups.map((g) => {
            const inner = (
              <>
                <div className="flex items-center justify-between text-[10px] text-slate-400">
                  <span className="font-semibold text-slate-300">{g.name}</span>
                  <span className="font-mono text-[9px] text-slate-500">{g.symbol}</span>
                </div>
                <div className={`mt-0.5 font-mono text-xs font-semibold ${g.accent}`}>
                  {g.value}
                </div>
                <div className="truncate text-[9px] text-slate-400" title={g.detail}>
                  {g.detail}
                </div>
              </>
            );
            return onOpenLexicon ? (
              <button
                key={g.symbol}
                type="button"
                onClick={() => onOpenLexicon(g.lexiconId)}
                className="rounded-md border border-slate-800 bg-slate-900/70 p-2 text-left transition hover:border-cyan-500/50 hover:bg-slate-900"
                title={`${g.name} (${g.symbol}): ${g.detail} — Click to open in Lexicon`}
              >
                {inner}
              </button>
            ) : (
              <div
                key={g.symbol}
                className="rounded-md border border-slate-800 bg-slate-900/70 p-2"
                title={`${g.name} (${g.symbol}): ${g.detail}`}
              >
                {inner}
              </div>
            );
          })}
        </div>
      </div>

      {/* Dimensional GFD Length & Wave Speed Scales */}
      <div className="grid grid-cols-2 gap-2 text-xs">
        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="flex items-center gap-1 text-[10px] uppercase tracking-wide text-slate-400">
            <Waves className="h-3 w-3 text-sky-400" />
            <span>Wave Speed c = √(gH)</span>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-slate-100">
            {scales.gravityWaveSpeedMs.toFixed(2)} m/s
            {scales.internalWaveSpeedMs !== null && (
              <span className="ml-1.5 text-[11px] text-cyan-300">
                (c₁={scales.internalWaveSpeedMs.toFixed(2)})
              </span>
            )}
          </div>
          <div className="text-[10px] text-slate-400">
            H ≈ {scales.depthMeanM.toFixed(1)} m · CFL {scales.cfl1d.toFixed(3)}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            Rossby Radius R<sub>d</sub>{scales.internalRossbyRadiusM !== null ? ' / R_d1' : ' = c/|f₀|'}
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-emerald-300">
            {formatLength(scales.rossbyRadiusM)}
            {scales.internalRossbyRadiusM !== null && (
              <span className="ml-1.5 text-[11px] text-fuchsia-300">
                ({formatLength(scales.internalRossbyRadiusM)})
              </span>
            )}
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerRossby !== null ? formatCells(scales.cellsPerRossby) : 'f0 = 0 (equatorial / non-rot.)'}
          </div>
        </div>

        <div className="rounded-md border border-slate-800 bg-slate-900/70 p-2">
          <div className="text-[10px] uppercase tracking-wide text-slate-400">
            Equatorial L<sub>eq</sub> / Rhines L<sub>β</sub>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-sky-300">
            {formatLength(scales.equatorialRadiusM)}
            {scales.rhinesScaleM !== null && (
              <span className="ml-1.5 text-[11px] text-cyan-300">
                / {formatLength(scales.rhinesScaleM)}
              </span>
            )}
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
            <span>Stommel δ<sub>S</sub> / Munk δ<sub>M</sub></span>
          </div>
          <div className="mt-0.5 font-mono text-sm font-semibold text-amber-300">
            {formatLength(scales.stommelWidthM)}
            <span className="mx-1 text-slate-500">/</span>
            <span className="text-violet-300">{formatLength(scales.munkWidthM)}</span>
          </div>
          <div className="text-[10px] text-slate-400">
            {scales.cellsPerStommelWidth !== null
              ? `δ_S: ${formatCells(scales.cellsPerStommelWidth)}`
              : scales.cellsPerMunkWidth !== null
                ? `δ_M: ${formatCells(scales.cellsPerMunkWidth)}`
                : 'Requires β > 0 & drag/ν'}
          </div>
        </div>
      </div>
    </div>
  );
}

function ConnectedGfdTheoryBadge({
  compact,
  onOpenLexicon,
}: {
  compact?: boolean;
  onOpenLexicon?: (entryId: string) => void;
}) {
  const { scenario } = useLabStore();
  return <GfdTheoryBadgeView scenario={scenario} compact={compact} onOpenLexicon={onOpenLexicon} />;
}

/**
 * Live analytical geophysical fluid dynamics scale & Vaschy–Buckingham Π-group overlay.
 */
export function GfdTheoryBadge({ scenario, compact = false, onOpenLexicon }: GfdTheoryBadgeProps) {
  if (scenario) {
    return <GfdTheoryBadgeView scenario={scenario} compact={compact} onOpenLexicon={onOpenLexicon} />;
  }
  return <ConnectedGfdTheoryBadge compact={compact} onOpenLexicon={onOpenLexicon} />;
}
