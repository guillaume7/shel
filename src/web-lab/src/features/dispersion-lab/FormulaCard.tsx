import { CheckCircle2, AlertTriangle, XOctagon } from 'lucide-react';
import { KatexMath } from '../lexicon/KatexMath';
import type { ArakawaGrid, DispersionParams, StabilitySummary } from './spectralMath';

export interface FormulaCardProps {
  params: DispersionParams;
  summary: StabilitySummary;
  grid: ArakawaGrid;
}

function fmt(n: number, digits = 3): string {
  if (!Number.isFinite(n)) return '\\infty';
  if (Math.abs(n) >= 1e4 || (Math.abs(n) > 0 && Math.abs(n) < 1e-3)) {
    return n.toExponential(2).replace('e', '\\times 10^{') + '}';
  }
  return n.toFixed(digits);
}

const VERDICT_STYLE = {
  STABLE: {
    badge: 'border-emerald-500/50 bg-emerald-500/15 text-emerald-300',
    icon: CheckCircle2,
    hint: 'All spectral modes satisfy |G(θ_x, θ_y)| ≤ 1 across [0, π]².',
  },
  MARGINAL: {
    badge: 'border-amber-500/50 bg-amber-500/15 text-amber-300',
    icon: AlertTriangle,
    hint: 'Neutrally stable or near stability boundary (undamped computational mode or high CFL).',
  },
  UNSTABLE: {
    badge: 'border-rose-500/60 bg-rose-500/15 text-rose-300',
    icon: XOctagon,
    hint: 'Spectral blow-up: |G|_max > 1. Reduce Δt, adjust ν, or switch scheme.',
  },
} as const;

export function FormulaCard({ params, summary, grid }: FormulaCardProps) {
  const verdictMeta = VERDICT_STYLE[summary.verdict];
  const VerdictIcon = verdictMeta.icon;

  const cflLatex = `\\text{CFL} = \\frac{c\\,\\Delta t}{\\Delta x} = \\frac{${fmt(summary.c, 2)} \\times ${fmt(params.dt, 2)}}{${fmt(params.dx, 0)}} = ${fmt(summary.cfl, 3)}`;

  const rdLatex = Number.isFinite(summary.rdOverDx)
    ? `\\frac{R_d}{\\Delta x} = \\frac{\\sqrt{gH}}{|f|\\,\\Delta x} = ${fmt(summary.rdOverDx, 2)}`
    : `\\frac{R_d}{\\Delta x} = \\infty \\quad (f = 0)`;

  const pecletLatex = `\\text{Pe}_{\\text{num}} = \\frac{U\\,\\Delta x}{2\\nu} = ${fmt(summary.pecletNumber, 2)}, \\qquad D_\\nu = \\frac{\\nu\\,\\Delta t}{\\Delta x^2} = ${fmt(summary.diffusionNumber, 4)}`;

  const schemeLatex =
    params.scheme === 'leapfrog_asselin'
      ? `G^2 - 2(\\mu + \\gamma)G + (2\\gamma - 1 + 2\\gamma\\mu) = 0, \\quad \\gamma = ${params.asselinNu.toFixed(3)}, \\quad |G|_{\\max} = ${summary.gMax.toFixed(4)}`
      : params.scheme === 'rk2_heun'
        ? `G(z) = 1 + z + \\tfrac{1}{2}z^2, \\quad z = (-i\\omega - \\nu k_{\\text{eff}}^2)\\Delta t, \\quad |G|_{\\max} = ${summary.gMax.toFixed(4)}`
        : `G(z) = 1 + z, \\quad z = (-i\\omega - \\nu k_{\\text{eff}}^2)\\Delta t, \\quad |G|_{\\max} = ${summary.gMax.toFixed(4)}`;

  const gridDispLatex: Record<ArakawaGrid, string> = {
    A: `\\left(\\frac{\\omega_A}{f}\\right)^2 = 1 + \\left(\\frac{R_d}{\\Delta x}\\right)^2 (\\sin^2\\theta_x + \\sin^2\\theta_y)`,
    B: `\\left(\\frac{\\omega_B}{f}\\right)^2 = 1 + 4\\left(\\frac{R_d}{\\Delta x}\\right)^2 \\left(\\sin^2\\tfrac{\\theta_x}{2}\\cos^2\\tfrac{\\theta_y}{2} + \\cos^2\\tfrac{\\theta_x}{2}\\sin^2\\tfrac{\\theta_y}{2}\\right)`,
    C: `\\left(\\frac{\\omega_C}{f}\\right)^2 = \\cos^2\\tfrac{\\theta_x}{2}\\cos^2\\tfrac{\\theta_y}{2} + 4\\left(\\frac{R_d}{\\Delta x}\\right)^2 \\left(\\sin^2\\tfrac{\\theta_x}{2} + \\sin^2\\tfrac{\\theta_y}{2}\\right)`,
    D: `\\left(\\frac{\\omega_D}{f}\\right)^2 = \\cos^2\\tfrac{\\theta_x}{2}\\cos^2\\tfrac{\\theta_y}{2} + \\left(\\frac{R_d}{\\Delta x}\\right)^2 \\left(\\sin^2\\theta_x\\cos^2\\tfrac{\\theta_y}{2} + \\sin^2\\theta_y\\cos^2\\tfrac{\\theta_x}{2}\\right)`,
  };

  return (
    <div className="rounded-xl border border-slate-800 bg-slate-900/80 p-4">
      <div className="mb-3 flex flex-wrap items-center justify-between gap-2">
        <div className="flex items-center gap-2">
          <span
            className={`inline-flex items-center gap-1.5 rounded-full border px-2.5 py-0.5 text-xs font-semibold tracking-wide ${verdictMeta.badge}`}
          >
            <VerdictIcon className="h-3.5 w-3.5" />
            {summary.verdict}
          </span>
          <span className="text-xs text-slate-400">{verdictMeta.hint}</span>
        </div>

        <div className="flex items-center gap-3 font-mono text-xs text-slate-300">
          <span>
            c = <strong className="text-cyan-300">{summary.c.toFixed(2)} m/s</strong>
          </span>
          {summary.energyHalfLifeSteps !== null && (
            <span>
              E₁/₂ ≈{' '}
              <strong className="text-violet-300">
                {summary.energyHalfLifeSteps > 1e4
                  ? summary.energyHalfLifeSteps.toExponential(1)
                  : Math.round(summary.energyHalfLifeSteps).toLocaleString()}{' '}
                steps
              </strong>
            </span>
          )}
        </div>
      </div>

      <div className="grid grid-cols-1 gap-3 lg:grid-cols-2">
        <div className="space-y-1.5 rounded-lg border border-slate-800/90 bg-slate-950/75 px-3 py-2.5">
          <div className="text-[10px] font-semibold uppercase tracking-wider text-slate-400">
            Dimensionless Numbers (Live Substitution)
          </div>
          <KatexMath latex={cflLatex} display className="text-xs" />
          <KatexMath latex={rdLatex} display className="text-xs" />
          <KatexMath latex={pecletLatex} display className="text-xs" />
        </div>

        <div className="space-y-1.5 rounded-lg border border-slate-800/90 bg-slate-950/75 px-3 py-2.5">
          <div className="text-[10px] font-semibold uppercase tracking-wider text-slate-400">
            Active Dispersion ({grid}-Grid) &amp; Amplification Factor
          </div>
          <KatexMath latex={gridDispLatex[grid]} display className="text-xs" />
          <KatexMath latex={schemeLatex} display className="text-xs" />
          <p className="text-[11px] text-slate-400">
            {summary.pecletNumber <= 2
              ? 'Pe_num ≤ 2: Physical viscosity dominates centered numerical dispersion (smooth non-oscillatory advection).'
              : 'Pe_num > 2: Centered advection dispersion exceeds viscous damping — watch for upstream 2Δx wiggles.'}
          </p>
        </div>
      </div>
    </div>
  );
}
