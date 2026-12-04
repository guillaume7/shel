import { useMemo, useState } from 'react';
import { Activity, RefreshCw, Sliders, Sparkles } from 'lucide-react';
import { useLabStore } from '../../state/labStore';
import { ArakawaGridCompareChart } from './ArakawaGridCompareChart';
import { FormulaCard } from './FormulaCard';
import { VonNeumannHeatmap } from './VonNeumannHeatmap';
import {
  computeStabilitySummary,
  DEFAULT_DISPERSION_PARAMS,
  paramsFromScenario,
  type ArakawaGrid,
  type DispersionParams,
  type TimeScheme,
} from './spectralMath';

interface PresetCase {
  id: string;
  label: string;
  hint: string;
  params: DispersionParams;
}

const PEDAGOGICAL_PRESETS: PresetCase[] = [
  {
    id: 'shel-shelf',
    label: 'SHEL Coastal Shelf',
    hint: 'Resolved R_d/Δx ≫ 1, stable Leapfrog + Asselin',
    params: { ...DEFAULT_DISPERSION_PARAMS },
  },
  {
    id: 'coarse-global',
    label: 'Coarse Global (R_d < Δx)',
    hint: 'Shows B-grid beating C-grid when R_d/Δx < 0.5',
    params: {
      dt: 900,
      dx: 120000,
      H: 40,
      g: 9.81,
      f: 1.2e-4,
      nu: 500,
      asselinNu: 0.05,
      U: 0.2,
      scheme: 'leapfrog_asselin',
    },
  },
  {
    id: 'cfl-blowup',
    label: 'CFL Blow-Up',
    hint: 'Red unstable corner in (θ_x, θ_y) plane',
    params: {
      ...DEFAULT_DISPERSION_PARAMS,
      dt: 30,
      asselinNu: 0.05,
    },
  },
  {
    id: 'undamped-lf',
    label: 'Undamped Leapfrog (γ=0)',
    hint: 'Neutral |G_comp| = 1 computational mode',
    params: {
      ...DEFAULT_DISPERSION_PARAMS,
      dt: 10,
      nu: 0,
      asselinNu: 0,
    },
  },
];

interface SliderRowProps {
  label: string;
  unit: string;
  value: number;
  min: number;
  max: number;
  step: number;
  format?: (v: number) => string;
  onChange: (v: number) => void;
}

function SliderRow({
  label,
  unit,
  value,
  min,
  max,
  step,
  format,
  onChange,
}: SliderRowProps) {
  const display = format ? format(value) : value.toFixed(step < 0.01 ? 4 : step < 1 ? 2 : 0);
  return (
    <div className="space-y-1">
      <div className="flex items-center justify-between text-xs">
        <span className="text-slate-300">{label}</span>
        <span className="font-mono text-cyan-300">
          {display} <span className="text-slate-500">{unit}</span>
        </span>
      </div>
      <input
        type="range"
        min={min}
        max={max}
        step={step}
        value={Math.max(min, Math.min(max, value))}
        onChange={(e) => onChange(Number(e.target.value))}
        className="h-1.5 w-full cursor-pointer appearance-none rounded-lg bg-slate-800 accent-cyan-400"
      />
    </div>
  );
}

export function DispersionLabWorkspace() {
  const { scenario } = useLabStore();
  const [params, setParams] = useState<DispersionParams>(() => paramsFromScenario(scenario));
  const [activeGrid, setActiveGrid] = useState<ArakawaGrid>('C');
  const [syncedName, setSyncedName] = useState<string | null>(scenario.name);

  const summary = useMemo(
    () => computeStabilitySummary(params, activeGrid, 48),
    [params, activeGrid],
  );

  const updateParam = <K extends keyof DispersionParams>(key: K, value: DispersionParams[K]) => {
    setSyncedName(null);
    setParams((prev) => ({ ...prev, [key]: value }));
  };

  const handleSyncFromScenario = () => {
    setParams(paramsFromScenario(scenario));
    setSyncedName(scenario.name);
  };

  const applyPreset = (preset: PresetCase) => {
    setParams({ ...preset.params });
    setSyncedName(null);
  };

  return (
    <div
      data-ai-handle="workspace-dispersion-lab"
      className="flex h-full min-h-0 flex-col overflow-y-auto bg-slate-950 text-slate-100"
    >
      {/* Top Header */}
      <div className="border-b border-slate-800 bg-slate-900/75 px-5 py-3.5">
        <div className="flex flex-wrap items-center justify-between gap-3">
          <div className="flex items-center gap-2.5">
            <Activity className="h-5 w-5 text-cyan-400" />
            <div>
              <h2 className="text-sm font-semibold tracking-wide text-slate-100">
                Interactive von Neumann Stability &amp; Spectral Dispersion Lab
              </h2>
              <p className="text-xs text-slate-400">
                Explore Arakawa A/B/C/D dispersion, exact amplification |G(θ_x, θ_y)|, Robert–Asselin
                computational damping, and SHEL numerical Péclet regimes.
              </p>
            </div>
          </div>

          <div className="flex flex-wrap items-center gap-2">
            {syncedName && (
              <span className="rounded-md border border-cyan-500/30 bg-cyan-500/10 px-2 py-1 text-[11px] text-cyan-300">
                Synced: {syncedName}
              </span>
            )}
            <button
              type="button"
              onClick={handleSyncFromScenario}
              className="inline-flex items-center gap-1.5 rounded-lg border border-cyan-500/50 bg-cyan-500/15 px-3 py-1.5 text-xs font-medium text-cyan-200 transition-colors hover:bg-cyan-500/25"
            >
              <RefreshCw className="h-3.5 w-3.5" />
              Sync from Current Scenario
            </button>
          </div>
        </div>

        {/* Quick Pedagogical Presets */}
        <div className="mt-3 flex flex-wrap items-center gap-1.5">
          <span className="inline-flex items-center gap-1 text-[11px] text-slate-400">
            <Sparkles className="h-3 w-3 text-violet-400" />
            Regimes:
          </span>
          {PEDAGOGICAL_PRESETS.map((preset) => (
            <button
              key={preset.id}
              type="button"
              title={preset.hint}
              onClick={() => applyPreset(preset)}
              className="rounded-md border border-slate-700/80 bg-slate-950/70 px-2.5 py-1 text-[11px] text-slate-300 transition-colors hover:border-cyan-500/50 hover:text-cyan-200"
            >
              {preset.label}
            </button>
          ))}
        </div>
      </div>

      {/* Main Content Layout */}
      <div className="grid flex-1 grid-cols-1 gap-4 p-4 xl:grid-cols-[310px_minmax(0,1fr)]">
        {/* Left Control Rail */}
        <aside className="flex flex-col gap-4 rounded-xl border border-slate-800 bg-slate-900/80 p-4">
          <div className="flex items-center gap-2 border-b border-slate-800 pb-2">
            <Sliders className="h-4 w-4 text-cyan-400" />
            <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
              Spectral &amp; Scheme Controls
            </h3>
          </div>

          {/* Time Scheme Selector */}
          <div className="space-y-1.5">
            <label className="text-[11px] font-medium uppercase tracking-wider text-slate-400">
              Time Integrator
            </label>
            <div className="grid grid-cols-1 gap-1.5">
              {(
                [
                  { id: 'leapfrog_asselin', label: 'Leapfrog + Robert–Asselin (γ)' },
                  { id: 'rk2_heun', label: 'RK2 / Heun (2-Stage)' },
                  { id: 'forward_euler', label: 'Forward Euler (Unstable Contrast)' },
                ] as Array<{ id: TimeScheme; label: string }>
              ).map((opt) => (
                <button
                  key={opt.id}
                  type="button"
                  onClick={() => updateParam('scheme', opt.id)}
                  className={`rounded-lg border px-2.5 py-1.5 text-left text-xs transition-colors ${
                    params.scheme === opt.id
                      ? 'border-cyan-500/60 bg-cyan-500/15 font-medium text-cyan-200'
                      : 'border-slate-800 bg-slate-950/60 text-slate-400 hover:border-slate-700 hover:text-slate-200'
                  }`}
                >
                  {opt.label}
                </button>
              ))}
            </div>
          </div>

          {/* Active Arakawa Grid Selector */}
          <div className="space-y-1.5">
            <label className="text-[11px] font-medium uppercase tracking-wider text-slate-400">
              Heatmap Grid Staggering
            </label>
            <div className="grid grid-cols-4 gap-1.5">
              {(['A', 'B', 'C', 'D'] as ArakawaGrid[]).map((g) => (
                <button
                  key={g}
                  type="button"
                  onClick={() => setActiveGrid(g)}
                  className={`rounded-lg border py-1.5 font-mono text-xs font-semibold transition-colors ${
                    activeGrid === g
                      ? 'border-cyan-500/60 bg-cyan-500/20 text-cyan-200'
                      : 'border-slate-800 bg-slate-950/60 text-slate-400 hover:border-slate-700 hover:text-slate-200'
                  }`}
                >
                  {g}
                </button>
              ))}
            </div>
          </div>

          {/* Interactive Parameter Sliders */}
          <div className="space-y-3 border-t border-slate-800 pt-3">
            <SliderRow
              label="Time step Δt"
              unit="s"
              value={params.dt}
              min={0.5}
              max={1200}
              step={0.5}
              format={(v) => (v >= 100 ? v.toFixed(0) : v.toFixed(1))}
              onChange={(v) => updateParam('dt', v)}
            />
            <SliderRow
              label="Grid spacing Δx"
              unit="m"
              value={params.dx}
              min={50}
              max={150000}
              step={50}
              format={(v) => (v >= 1000 ? `${(v / 1000).toFixed(2)}k` : v.toFixed(0))}
              onChange={(v) => updateParam('dx', v)}
            />
            <SliderRow
              label="Mean depth H"
              unit="m"
              value={params.H}
              min={1}
              max={4000}
              step={1}
              onChange={(v) => updateParam('H', v)}
            />
            <SliderRow
              label="Coriolis f"
              unit="s⁻¹"
              value={params.f}
              min={0}
              max={1.45e-4}
              step={5e-6}
              format={(v) => v.toExponential(2)}
              onChange={(v) => updateParam('f', v)}
            />
            <SliderRow
              label="Eddy viscosity ν"
              unit="m²/s"
              value={params.nu}
              min={0}
              max={2000}
              step={1}
              onChange={(v) => updateParam('nu', v)}
            />
            <SliderRow
              label="Robert–Asselin γ"
              unit=""
              value={params.asselinNu}
              min={0}
              max={0.3}
              step={0.005}
              format={(v) => v.toFixed(3)}
              onChange={(v) => updateParam('asselinNu', v)}
            />
            <SliderRow
              label="Flow speed U (Pe)"
              unit="m/s"
              value={params.U}
              min={0.05}
              max={5.0}
              step={0.05}
              format={(v) => v.toFixed(2)}
              onChange={(v) => updateParam('U', v)}
            />
          </div>
        </aside>

        {/* Right Analytical Visualizations */}
        <section className="flex min-w-0 flex-col gap-4">
          <FormulaCard params={params} summary={summary} grid={activeGrid} />

          <div className="grid grid-cols-1 gap-4 2xl:grid-cols-2">
            <ArakawaGridCompareChart
              params={params}
              activeGrid={activeGrid}
              onSelectGrid={setActiveGrid}
            />
            <VonNeumannHeatmap params={params} grid={activeGrid} summary={summary} />
          </div>
        </section>
      </div>
    </div>
  );
}
