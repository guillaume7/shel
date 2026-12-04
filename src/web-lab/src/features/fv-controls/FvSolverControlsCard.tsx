import { Flame, Layers, ShieldCheck } from 'lucide-react';
import type { FiniteVolumeConfig, IntegratorKind, ScenarioConfig } from '../../contracts';

export interface FvSolverControlsCardProps {
  scenario: ScenarioConfig;
  onChangeScenario: (next: ScenarioConfig) => void;
}

const DEFAULT_FV_CONFIG: FiniteVolumeConfig = {
  reconstruction: 'muscl_minmod',
  wellBalanced: true,
  dryTolerance: 1e-4,
};

export function FvSolverControlsCard({
  scenario,
  onChangeScenario,
}: FvSolverControlsCardProps) {
  const integrator = scenario.time.integrator;
  const isFvActive = integrator === 'fv_hll' || integrator === 'fv_rusanov';
  const fv: FiniteVolumeConfig = {
    ...DEFAULT_FV_CONFIG,
    ...(scenario.finiteVolume ?? {}),
  };

  const setIntegrator = (nextIntegrator: IntegratorKind) => {
    onChangeScenario({
      ...scenario,
      time: { ...scenario.time, integrator: nextIntegrator },
      finiteVolume: fv,
    });
  };

  const updateFv = (patch: Partial<FiniteVolumeConfig>) => {
    onChangeScenario({
      ...scenario,
      finiteVolume: { ...fv, ...patch },
    });
  };

  return (
    <div
      className="rounded-lg border border-slate-800 bg-slate-950/60 p-3 space-y-3"
      data-testid="fv-solver-controls-card"
    >
      <div className="flex items-center justify-between gap-2">
        <div className="flex items-center gap-1.5">
          <Flame className="h-4 w-4 text-orange-400" />
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
            Finite-Volume Godunov Solver
          </h3>
        </div>
        <span
          className={`rounded px-1.5 py-0.5 text-[10px] font-semibold uppercase tracking-wide ${
            isFvActive
              ? 'border border-orange-500/40 bg-orange-500/15 text-orange-300'
              : 'border border-slate-700 bg-slate-900 text-slate-400'
          }`}
        >
          {isFvActive ? (integrator === 'fv_hll' ? 'HLL Active' : 'Rusanov Active') : 'C-Grid Mode'}
        </span>
      </div>

      {/* Riemann Flux Scheme: fv_hll vs fv_rusanov */}
      <div className="space-y-1.5">
        <div className="text-[11px] font-medium text-slate-300">Riemann Flux Scheme</div>
        <div className="grid grid-cols-2 gap-1.5">
          <button
            type="button"
            onClick={() => setIntegrator('fv_hll')}
            className={`rounded-md border px-2.5 py-1.5 text-left transition ${
              integrator === 'fv_hll'
                ? 'border-orange-500/60 bg-orange-500/15 text-orange-200'
                : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-700'
            }`}
          >
            <div className="text-xs font-semibold">HLL (Two-Wave)</div>
            <div className="text-[10px] text-slate-400">
              Sharp shocks &amp; rarefactions
            </div>
          </button>
          <button
            type="button"
            onClick={() => setIntegrator('fv_rusanov')}
            className={`rounded-md border px-2.5 py-1.5 text-left transition ${
              integrator === 'fv_rusanov'
                ? 'border-orange-500/60 bg-orange-500/15 text-orange-200'
                : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-700'
            }`}
          >
            <div className="text-xs font-semibold">Rusanov (LLF)</div>
            <div className="text-[10px] text-slate-400">
              Diffusive, maximally monotone
            </div>
          </button>
        </div>
      </div>

      {/* Spatial Reconstruction: piecewise_constant vs muscl_minmod */}
      <div className="space-y-1.5 border-t border-slate-800 pt-2.5">
        <div className="flex items-center gap-1 text-[11px] font-medium text-slate-300">
          <Layers className="h-3.5 w-3.5 text-cyan-400" />
          <span>Spatial Reconstruction</span>
        </div>
        <div className="grid grid-cols-2 gap-1.5">
          <button
            type="button"
            onClick={() => updateFv({ reconstruction: 'muscl_minmod' })}
            className={`rounded-md border px-2.5 py-1.5 text-left transition ${
              fv.reconstruction === 'muscl_minmod'
                ? 'border-cyan-500/60 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-700'
            }`}
          >
            <div className="text-xs font-semibold">MUSCL Minmod</div>
            <div className="text-[10px] text-slate-400">2nd-order TVD slope limiter</div>
          </button>
          <button
            type="button"
            onClick={() => updateFv({ reconstruction: 'piecewise_constant' })}
            className={`rounded-md border px-2.5 py-1.5 text-left transition ${
              fv.reconstruction === 'piecewise_constant'
                ? 'border-cyan-500/60 bg-cyan-500/15 text-cyan-200'
                : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-700'
            }`}
          >
            <div className="text-xs font-semibold">1st-Order Constant</div>
            <div className="text-[10px] text-slate-400">Piecewise constant Godunov</div>
          </button>
        </div>
      </div>

      {/* Audusse Hydrostatic Well-Balancing Toggle */}
      <div className="border-t border-slate-800 pt-2.5">
        <label className="flex cursor-pointer items-center justify-between gap-2">
          <div className="space-y-0.5">
            <div className="flex items-center gap-1 text-xs font-semibold text-slate-100">
              <ShieldCheck className="h-3.5 w-3.5 text-emerald-400" />
              <span>Well-Balanced Hydrostatic Reconstruction</span>
            </div>
            <div className="text-[10px] text-slate-400">
              Audusse et al. (2004) bed-slope balance — preserves Lake-at-Rest to machine precision over seamounts &amp; dry islands.
            </div>
          </div>
          <input
            type="checkbox"
            checked={fv.wellBalanced}
            onChange={(e) => updateFv({ wellBalanced: e.target.checked })}
            className="h-4 w-4 accent-emerald-400"
          />
        </label>
      </div>
    </div>
  );
}
