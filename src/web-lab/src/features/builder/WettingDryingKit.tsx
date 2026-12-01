import { ArrowUpRight, Droplets, HelpCircle, Waves } from 'lucide-react';
import { BOUNDARY_BIT, type LexiconStencilLink, type ScenarioConfig } from '../../contracts';
import type { DryWetStats } from './fieldSynthesis';
import { getPresetById } from './presets';
import type { PreviewLayer } from './InteractiveCanvasSculptor';

export interface WettingDryingKitProps {
  scenario: ScenarioConfig;
  stats: DryWetStats;
  onChangeScenario: (next: ScenarioConfig) => void;
  onChangeLayer: (layer: PreviewLayer) => void;
  onOpenLexicon: (entryId: string) => void;
  onOpenStencil: (preset: LexiconStencilLink) => void;
}

export function WettingDryingKit({
  scenario,
  stats,
  onChangeScenario,
  onChangeLayer,
  onOpenLexicon,
  onOpenStencil,
}: WettingDryingKitProps) {
  const wd = scenario.wettingDrying;

  const updateWd = (patch: Partial<ScenarioConfig['wettingDrying']>) => {
    onChangeScenario({
      ...scenario,
      wettingDrying: { ...wd, ...patch },
    });
    if (patch.enabled === true) {
      onChangeLayer('wetdry');
    }
  };

  const loadCoastalPreset = (id: 'coastal-sloping-beach' | 'tidal-estuary-flooding') => {
    const preset = getPresetById(id);
    if (preset) {
      onChangeScenario(preset.create());
      onChangeLayer('wetdry');
    }
  };

  const intertidalDryCells = Math.max(0, stats.dryCells - stats.staticLandCells);
  const intertidalPct = stats.totalCells > 0 ? (intertidalDryCells / stats.totalCells) * 100 : 0;
  const staticLandPct = stats.totalCells > 0 ? (stats.staticLandCells / stats.totalCells) * 100 : 0;

  return (
    <div className="space-y-4">
      <div className="flex items-center justify-between">
        <div className="flex items-center gap-1.5">
          <Droplets className="h-4 w-4 text-amber-400" />
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
            Mass-Conserving Wetting & Drying Kit
          </h3>
        </div>
        <div className="flex items-center gap-1.5">
          <button
            type="button"
            onClick={() =>
              onOpenStencil({
                property: 'momentum_u',
                topology: 'dry_wet',
                boundaryMask: BOUNDARY_BIT.EAST,
              })
            }
            className="inline-flex items-center gap-1 rounded border border-violet-500/40 bg-violet-500/15 px-2 py-0.5 text-[11px] font-medium text-violet-200 hover:bg-violet-500/25"
          >
            Inspect Dry-Wet Stencil
            <ArrowUpRight className="h-3 w-3" />
          </button>
          <button
            type="button"
            onClick={() => onOpenLexicon('algo-wetdry')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open ROMS/Uchiyama wetting & drying face gating in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>

      {/* Master Toggle */}
      <div className="rounded-lg border border-slate-800 bg-slate-950/60 p-3 space-y-3">
        <label className="flex cursor-pointer items-center justify-between gap-2">
          <div>
            <div className="text-xs font-semibold text-slate-100">
              Enable Dynamic Wetting & Drying
            </div>
            <div className="text-[11px] text-slate-400">
              Activates thin-film face gating so waves & tides can flood dry beaches and drain cleanly with{' '}
              <code className="text-cyan-300">H ≥ H_min</code>.
            </div>
          </div>
          <input
            type="checkbox"
            checked={wd.enabled}
            onChange={(e) => updateWd({ enabled: e.target.checked })}
            className="h-5 w-5 accent-amber-400"
          />
        </label>

        {wd.enabled && (
          <div className="space-y-3 border-t border-slate-800 pt-3">
            <label className="block space-y-1">
              <div className="flex justify-between text-[11px]">
                <span className="text-slate-300">Dry Cell Threshold H_dry</span>
                <span className="font-mono text-amber-300">{wd.hDry.toFixed(3)} m</span>
              </div>
              <input
                type="range"
                min={0.005}
                max={0.5}
                step={0.005}
                value={wd.hDry}
                onChange={(e) => updateWd({ hDry: Number(e.target.value) })}
                className="w-full accent-amber-400"
              />
            </label>

            <label className="block space-y-1">
              <div className="flex justify-between text-[11px]">
                <span className="text-slate-300">Minimum Film Floor H_min</span>
                <span className="font-mono text-amber-300">{wd.hMin.toExponential(1)} m</span>
              </div>
              <input
                type="range"
                min={-5}
                max={-2}
                step={0.25}
                value={Math.log10(Math.max(1e-5, wd.hMin))}
                onChange={(e) => updateWd({ hMin: Number(Math.pow(10, Number(e.target.value)).toPrecision(2)) })}
                className="w-full accent-amber-400"
              />
            </label>

            <label className="block space-y-1">
              <div className="flex justify-between text-[11px]">
                <span className="text-slate-300">Thin-Film Drag Ramp Depth H_ramp</span>
                <span className="font-mono text-amber-300">{wd.dragRampDepth.toFixed(2)} m</span>
              </div>
              <input
                type="range"
                min={0.05}
                max={1.5}
                step={0.05}
                value={wd.dragRampDepth}
                onChange={(e) => updateWd({ dragRampDepth: Number(e.target.value) })}
                className="w-full accent-amber-400"
              />
            </label>
          </div>
        )}
      </div>

      {/* Live Dry / Wet Cell Distribution Preview */}
      <div className="rounded-lg border border-slate-800 bg-slate-950/60 p-3 space-y-2.5">
        <div className="flex items-center justify-between text-xs">
          <span className="font-semibold text-slate-200">Initial Domain Wet / Dry Breakdown</span>
          <button
            type="button"
            onClick={() => onChangeLayer('wetdry')}
            className="text-[11px] text-cyan-300 hover:underline"
          >
            Show Wet/Dry Map
          </button>
        </div>

        {/* Stacked Progress Bar */}
        <div className="flex h-3 w-full overflow-hidden rounded-full bg-slate-800">
          <div
            style={{ width: `${stats.wetPercent}%` }}
            className="bg-cyan-500 transition-all"
            title={`Wet cells: ${stats.wetPercent.toFixed(1)}%`}
          />
          <div
            style={{ width: `${intertidalPct}%` }}
            className="bg-amber-500 transition-all"
            title={`Intertidal dry terrain: ${intertidalPct.toFixed(1)}%`}
          />
          <div
            style={{ width: `${staticLandPct}%` }}
            className="bg-slate-600 transition-all"
            title={`Static land: ${staticLandPct.toFixed(1)}%`}
          />
        </div>

        <div className="grid grid-cols-3 gap-2 font-mono text-[11px]">
          <div className="rounded bg-slate-900/70 p-2">
            <div className="text-[10px] text-cyan-400">Wet Cells</div>
            <div className="font-bold text-slate-100">{stats.wetPercent.toFixed(1)}%</div>
            <div className="text-[10px] text-slate-500">{stats.wetCells} cells</div>
          </div>
          <div className="rounded bg-slate-900/70 p-2">
            <div className="text-[10px] text-amber-400">Floodable Dry</div>
            <div className="font-bold text-slate-100">{intertidalPct.toFixed(1)}%</div>
            <div className="text-[10px] text-slate-500">{intertidalDryCells} cells</div>
          </div>
          <div className="rounded bg-slate-900/70 p-2">
            <div className="text-[10px] text-slate-400">Static Land</div>
            <div className="font-bold text-slate-100">{staticLandPct.toFixed(1)}%</div>
            <div className="text-[10px] text-slate-500">{stats.staticLandCells} cells</div>
          </div>
        </div>
      </div>

      {/* 1-Click Switch to Coastal Run-Up / Tidal Flat Presets */}
      <div className="rounded-lg border border-amber-500/30 bg-amber-950/15 p-3 space-y-2">
        <div className="flex items-center gap-1.5 text-xs font-semibold text-amber-200">
          <Waves className="h-3.5 w-3.5" />
          1-Click Coastal Wetting & Drying Presets
        </div>
        <div className="grid grid-cols-1 gap-2 sm:grid-cols-2">
          <button
            type="button"
            onClick={() => loadCoastalPreset('coastal-sloping-beach')}
            className="rounded-md border border-amber-500/40 bg-slate-900/90 p-2.5 text-left transition hover:border-amber-400 hover:bg-slate-800"
          >
            <div className="text-xs font-semibold text-amber-200">Coastal Sloping Beach Run-Up</div>
            <div className="mt-0.5 text-[10px] text-slate-400">
              Incoming wave packet shoaling onto dry upland beach.
            </div>
          </button>
          <button
            type="button"
            onClick={() => loadCoastalPreset('tidal-estuary-flooding')}
            className="rounded-md border border-cyan-500/40 bg-slate-900/90 p-2.5 text-left transition hover:border-cyan-400 hover:bg-slate-800"
          >
            <div className="text-xs font-semibold text-cyan-200">Tidal Estuary Flooding (M2)</div>
            <div className="mt-0.5 text-[10px] text-slate-400">
              Periodic Flather η_ext(t) tide inundating intertidal flats.
            </div>
          </button>
        </div>
      </div>
    </div>
  );
}
