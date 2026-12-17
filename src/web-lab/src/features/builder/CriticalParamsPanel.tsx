import { useMemo, useState } from 'react';
import { BookOpen, ChevronDown, ChevronRight, SlidersHorizontal } from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import { computeGfdAnalyticalScales, GfdTheoryBadge } from '../presets-gfd';
import { resolveCriticalSliders } from './criticalParamSliders';

export interface CriticalParamsPanelProps {
  scenario: ScenarioConfig;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
}

function fmtDim(v: number | null, fallback = '—'): string {
  if (v === null || !Number.isFinite(v)) return fallback;
  const a = Math.abs(v);
  if (a === 0) return '0';
  if (a >= 1e4 || a < 1e-2) return v.toExponential(1);
  if (a >= 100) return v.toFixed(0);
  if (a >= 10) return v.toFixed(1);
  return v.toFixed(2);
}

function fmtLen(m: number | null): string {
  if (m === null || !Number.isFinite(m)) return '—';
  return m >= 1000 ? `${(m / 1000).toFixed(m >= 100_000 ? 0 : 1)} km` : `${m.toFixed(0)} m`;
}

/**
 * Dynamic Critical-Parameter Sliders + Live Vaschy–Buckingham Dimensionless Strip
 * tailored to the active preset (or custom model) inside Model Builder.
 */
export function CriticalParamsPanel({
  scenario,
  onChangeScenario,
  onOpenLexicon,
}: CriticalParamsPanelProps) {
  const [expanded, setExpanded] = useState(true);
  const [showFullScales, setShowFullScales] = useState(false);

  const scales = useMemo(() => computeGfdAnalyticalScales(scenario), [scenario]);
  const sliders = useMemo(() => resolveCriticalSliders(scenario, scales), [scenario, scales]);

  const pills: Array<{ label: string; value: string; lexiconId: string; color: string }> = [
    {
      label: 'Re',
      value: fmtDim(scales.reynoldsNumber, '∞'),
      lexiconId: 'dim-reynolds',
      color: 'text-cyan-300',
    },
    ...(scales.rossbyNumber !== null
      ? [{ label: 'Ro', value: fmtDim(scales.rossbyNumber), lexiconId: 'dim-rossby', color: 'text-emerald-300' }]
      : []),
    ...(scales.burgerNumber !== null
      ? [{ label: 'Bu', value: fmtDim(scales.burgerNumber), lexiconId: 'dim-burger', color: 'text-fuchsia-300' }]
      : []),
    {
      label: scales.internalFroudeNumber !== null ? 'Fr_i' : 'Fr',
      value: fmtDim(scales.internalFroudeNumber ?? scales.froudeNumber),
      lexiconId: 'dim-mach-froude',
      color: 'text-amber-300',
    },
    {
      label: 'Ma',
      value: fmtDim(scales.machNumber),
      lexiconId: 'dim-mach-froude',
      color: 'text-sky-300',
    },
    ...(scales.richardsonNumber !== null
      ? [{ label: 'Ri', value: fmtDim(scales.richardsonNumber), lexiconId: 'dim-richardson', color: 'text-rose-300' }]
      : []),
    ...(scales.internalRossbyRadiusM !== null || scales.rossbyRadiusM !== null
      ? [
          {
            label: scales.internalRossbyRadiusM !== null ? 'R_d1' : 'R_d',
            value: fmtLen(scales.internalRossbyRadiusM ?? scales.rossbyRadiusM),
            lexiconId: 'var-rossby-radius',
            color: 'text-emerald-200',
          },
        ]
      : []),
    {
      label: 'δ',
      value: fmtDim(scales.aspectRatio),
      lexiconId: 'dim-peclet-aspect',
      color: 'text-indigo-300',
    },
  ];

  return (
    <div
      className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2 text-slate-200"
      data-testid="critical-params-panel"
    >
      {/* Header Row: Collapse toggle + Live Dimensionless Pills + Π-Theorem Lexicon link */}
      <div className="flex flex-wrap items-center justify-between gap-2">
        <button
          type="button"
          onClick={() => setExpanded((v) => !v)}
          className="inline-flex items-center gap-1.5 text-left text-[11px] font-semibold uppercase tracking-wider text-slate-200 hover:text-cyan-300"
        >
          {expanded ? (
            <ChevronDown className="h-3.5 w-3.5 text-cyan-400" />
          ) : (
            <ChevronRight className="h-3.5 w-3.5 text-cyan-400" />
          )}
          <SlidersHorizontal className="h-3.5 w-3.5 text-cyan-400" />
          <span>Critical GFD Controls</span>
          <span className="rounded border border-cyan-500/30 bg-cyan-500/10 px-1.5 py-0.2 font-normal normal-case tracking-normal text-[10px] text-cyan-200">
            {scales.dominantRegimeLabel}
          </span>
        </button>

        <div className="flex flex-wrap items-center gap-1">
          {pills.map((pill) => (
            <button
              key={pill.label}
              type="button"
              onClick={() => onOpenLexicon(pill.lexiconId)}
              title={`Open ${pill.label} definition in Lexicon`}
              className="rounded border border-slate-800 bg-slate-950/90 px-1.5 py-0.5 font-mono text-[10px] transition hover:border-cyan-500/60"
            >
              <span className="text-slate-400">{pill.label}=</span>
              <span className={`font-semibold ${pill.color}`}>{pill.value}</span>
            </button>
          ))}
          <button
            type="button"
            onClick={() => setShowFullScales((v) => !v)}
            data-testid="builder-toggle-full-gfd-btn"
            className={`rounded border px-1.5 py-0.5 text-[10px] font-medium transition ${
              showFullScales
                ? 'border-cyan-500/60 bg-cyan-500/20 text-cyan-200'
                : 'border-slate-700 bg-slate-800 text-slate-300 hover:text-white'
            }`}
            title="Show full GFD analytical scales & Vaschy–Buckingham dimensionless matrix"
          >
            All Π
          </button>
          <button
            type="button"
            onClick={() => onOpenLexicon('theory-vaschy-buckingham')}
            className="inline-flex items-center gap-0.5 rounded border border-slate-700 bg-slate-800 px-1.5 py-0.5 text-[10px] text-cyan-300 hover:border-cyan-500/60"
            title="Open Vaschy–Buckingham Π-Theorem & Similitude Theory in Lexicon"
          >
            <BookOpen className="h-3 w-3" />
            <span>Π</span>
          </button>
        </div>
      </div>

      {/* Dynamic Use-Case Sliders */}
      {expanded && sliders.length > 0 && (
        <div
          className="mt-2 grid grid-cols-1 gap-2 border-t border-slate-800/80 pt-2 sm:grid-cols-2 lg:grid-cols-3"
          data-testid="critical-params-sliders"
        >
          {sliders.map((sl) => (
            <div
              key={sl.id}
              className="rounded-lg border border-slate-800/80 bg-slate-950/60 px-2.5 py-1.5"
              data-testid={`critical-slider-${sl.id}`}
            >
              <div className="flex items-center justify-between gap-1 text-[11px]">
                <span className="font-medium text-slate-200">
                  {sl.label}{' '}
                  <span className="font-mono text-[10px] text-cyan-300">({sl.symbol})</span>
                </span>
                <div className="flex items-center gap-1">
                  <span className="font-mono text-[11px] font-semibold text-white">
                    {sl.displayValue}
                  </span>
                  {sl.lexiconId && (
                    <button
                      type="button"
                      onClick={() => onOpenLexicon(sl.lexiconId!)}
                      className="rounded px-1 text-[10px] text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
                      title={`Open ${sl.label} in Lexicon`}
                    >
                      ?
                    </button>
                  )}
                </div>
              </div>
              <input
                type="range"
                aria-label={`${sl.label} (${sl.symbol})`}
                min={sl.min}
                max={sl.max}
                step={sl.step}
                value={sl.value}
                onChange={(e) => {
                  const nextVal = Number(e.target.value);
                  if (Number.isFinite(nextVal)) {
                    onChangeScenario(sl.apply(scenario, nextVal));
                  }
                }}
                className="mt-1 h-1.5 w-full cursor-pointer accent-cyan-400"
              />
              {sl.regimeHint && (
                <div className="mt-0.5 truncate font-mono text-[9.5px] text-slate-400" title={sl.regimeHint}>
                  {sl.regimeHint}
                </div>
              )}
            </div>
          ))}
        </div>
      )}

      {/* Optional Expandable Full Vaschy-Buckingham Matrix */}
      {showFullScales && (
        <div className="mt-2 border-t border-slate-800/80 pt-2">
          <GfdTheoryBadge scenario={scenario} onOpenLexicon={onOpenLexicon} />
        </div>
      )}
    </div>
  );
}
