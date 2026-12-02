import { AlertTriangle, CheckCircle2, HelpCircle, ShieldAlert, Sparkles } from 'lucide-react';
import type { StabilityMetrics } from './physics';

export interface CflGuardBannerProps {
  metrics: StabilityMetrics;
  dt: number;
  onApplySafeDt: (safeDt: number) => void;
  onOpenLexicon: (entryId: string) => void;
  compact?: boolean;
}

export function CflGuardBanner({
  metrics,
  dt,
  onApplySafeDt,
  onOpenLexicon,
  compact = false,
}: CflGuardBannerProps) {
  const statusStyles = {
    safe: {
      border: 'border-emerald-500/40 bg-emerald-950/30',
      badge: 'bg-emerald-500/20 text-emerald-300 border-emerald-500/40',
      icon: <CheckCircle2 className="h-4 w-4 text-emerald-400" />,
      label: 'STABLE',
    },
    caution: {
      border: 'border-amber-500/50 bg-amber-950/30',
      badge: 'bg-amber-500/20 text-amber-300 border-amber-500/40',
      icon: <AlertTriangle className="h-4 w-4 text-amber-400" />,
      label: 'CAUTION',
    },
    danger: {
      border: 'border-rose-500/60 bg-rose-950/40',
      badge: 'bg-rose-500/20 text-rose-300 border-rose-500/50',
      icon: <ShieldAlert className="h-4 w-4 text-rose-400" />,
      label: 'UNSTABLE',
    },
  }[metrics.status];

  const rossbyText =
    metrics.rossbyRadiusM !== null
      ? `${(metrics.rossbyRadiusM / 1000).toFixed(1)} km${
          metrics.cellsPerRossby !== null ? ` (${metrics.cellsPerRossby.toFixed(1)} Δx)` : ''
        }`
      : '∞ (f = 0)';

  // Only recommend reducing Δt when stability is degraded or Δt exceeds the safe bound;
  // never nudge users to increase a conservative smaller Δt (e.g., 2 s).
  const needsSuggestion = metrics.status !== 'safe' || dt > metrics.suggestedSafeDt * 1.05;

  return (
    <div
      className={`rounded-lg border px-3 py-2 transition-colors ${statusStyles.border}`}
      data-testid="cfl-guard-banner"
      data-status={metrics.status}
    >
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex flex-wrap items-center gap-2.5 text-xs">
          <span
            className={`inline-flex items-center gap-1.5 rounded border px-2 py-0.5 font-mono text-[11px] font-semibold tracking-wider ${statusStyles.badge}`}
          >
            {statusStyles.icon}
            {statusStyles.label}
          </span>

          <div className="flex flex-wrap items-center gap-x-3 gap-y-1 font-mono text-[11px] text-slate-300">
            <span title="Max gravity-wave phase speed sqrt(g * H_max)">
              <span className="text-slate-500">c_max</span>{' '}
              <strong className="text-slate-100">{metrics.cMax.toFixed(2)}</strong> m/s
            </span>
            <span title="1D gravity-wave Courant number c_max * dt / min(dx, dy)">
              <span className="text-slate-500">CFL</span>{' '}
              <strong
                className={
                  metrics.status === 'danger'
                    ? 'text-rose-300'
                    : metrics.status === 'caution'
                      ? 'text-amber-300'
                      : 'text-emerald-300'
                }
              >
                {metrics.cfl.toFixed(3)}
              </strong>
              <span className="text-slate-500"> (2D {metrics.cfl2d.toFixed(3)})</span>
            </span>
            <span title="Explicit horizontal viscous diffusion number ν * dt / Δx²">
              <span className="text-slate-500">D_ν</span>{' '}
              <strong className="text-slate-100">
                {metrics.viscNumber > 0 ? metrics.viscNumber.toExponential(2) : '0'}
              </strong>
            </span>
            <span title="Barotropic Rossby deformation radius c_max / |f0|">
              <span className="text-slate-500">L_R</span>{' '}
              <strong className="text-cyan-300">{rossbyText}</strong>
            </span>
          </div>
        </div>

        <div className="flex items-center gap-1.5">
          {needsSuggestion && (
            <button
              type="button"
              onClick={() => onApplySafeDt(metrics.suggestedSafeDt)}
              className="inline-flex items-center gap-1 rounded bg-cyan-600/90 px-2.5 py-1 text-[11px] font-semibold text-white shadow-sm transition hover:bg-cyan-500"
              title={`Set Δt = ${metrics.suggestedSafeDt} s for safe gravity-wave & viscous stability`}
            >
              <Sparkles className="h-3.5 w-3.5" />
              Suggest Safe Δt ({metrics.suggestedSafeDt} s)
            </button>
          )}
          <button
            type="button"
            onClick={() => onOpenLexicon('var-cfl')}
            className="rounded p-1 text-slate-400 transition hover:bg-slate-800 hover:text-cyan-300"
            title="Open CFL & stability criteria in Lexicon"
            aria-label="Open CFL Lexicon entry"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>

      {!compact && metrics.warnings.length > 0 && (
        <ul className="mt-1.5 space-y-0.5 border-t border-slate-800/70 pt-1.5 text-[11px] text-amber-200/90">
          {metrics.warnings.map((w, idx) => (
            <li key={idx} className="flex items-start gap-1.5">
              <span className="mt-0.5 text-amber-400">•</span>
              <span>{w}</span>
            </li>
          ))}
        </ul>
      )}
    </div>
  );
}
