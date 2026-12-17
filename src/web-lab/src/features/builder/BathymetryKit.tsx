import { HelpCircle, Mountain, RotateCcw, Sparkles, TrendingDown, TrendingUp } from 'lucide-react';
import { labExtensionRegistry } from '../../app/labExtensionRegistry';
import type { BathymetryPreset, ScenarioConfig } from '../../contracts';
import type { DryWetStats } from './fieldSynthesis';
import type { SculptTool } from './InteractiveCanvasSculptor';

export interface BathymetryKitProps {
  scenario: ScenarioConfig;
  stats: DryWetStats;
  activeTool: SculptTool;
  onChangeTool: (tool: SculptTool) => void;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
}

const BATHY_PRESETS: Array<{ id: BathymetryPreset; label: string; hint: string }> = [
  { id: 'flat', label: 'Flat Shelf', hint: 'Uniform constant depth d₀' },
  { id: 'bump', label: 'Gaussian Bump', hint: 'Smooth submarine bank' },
  { id: 'seamount', label: 'Seamount', hint: 'Taylor-column underwater peak' },
  { id: 'step', label: 'Slanted Step', hint: 'MATLAB continental shelf break' },
  { id: 'island', label: 'Island', hint: 'Emergent circular landmass' },
  { id: 'sloping_beach', label: 'Sloping Beach', hint: 'Shoaling shore + dry upland' },
  { id: 'canyon', label: 'Canyon', hint: 'Deep incised shelf canyon' },
  { id: 'custom', label: 'Custom Sculpt', hint: 'Painted interactively on canvas' },
];

export function BathymetryKit({
  scenario,
  stats,
  activeTool,
  onChangeTool,
  onChangeScenario,
  onOpenLexicon,
}: BathymetryKitProps) {
  const { preset, params } = scenario.bathymetry;
  const lx = scenario.grid.nx * scenario.grid.dx;
  const ly = scenario.grid.ny * scenario.grid.dy;
  const domainMin = Math.min(lx, ly);

  const updateParam = (key: string, value: number) => {
    onChangeScenario({
      ...scenario,
      bathymetry: {
        ...scenario.bathymetry,
        preset: preset === 'custom' ? 'seamount' : preset,
        params: { ...params, [key]: value },
        customDepth: undefined,
      },
    });
  };

  const selectPreset = (nextPreset: BathymetryPreset) => {
    if (nextPreset === 'custom') {
      onChangeScenario({
        ...scenario,
        bathymetry: { ...scenario.bathymetry, preset: 'custom' },
      });
      onChangeTool('raise');
      return;
    }

    const defaultParams: Record<BathymetryPreset, Record<string, number>> = {
      flat: { depth0: params.depth0 ?? 50 },
      bump: { depth0: params.depth0 ?? 100, amp: 45, sigma: Math.round(domainMin * 0.16) },
      seamount: { depth0: params.depth0 ?? 120, amp: 60, sigma: Math.round(domainMin * 0.16) },
      step: { depth0: 100, depthShallow: 20, depthDeep: 120, vertical: 0 },
      island: {
        depth0: params.depth0 ?? 50,
        radius: Math.round(domainMin * 0.14),
        x0: Math.round(lx * 0.4),
        y0: Math.round(ly * 0.5),
        landHeight: 5,
      },
      sloping_beach: { depth0: 20, landHeight: 3.5, channelDepth: 0, channelWidth: Math.round(ly * 0.14) },
      shelf_slope: { depth_deep: 80, depth_shallow: 24, x_toe_frac: 0.62, x_shelf_frac: 0.92 },
      canyon: { depth0: 60, amp: 50, sigma: Math.round(ly * 0.12) },
      custom: params,
    };

    onChangeScenario({
      ...scenario,
      bathymetry: {
        preset: nextPreset,
        params: defaultParams[nextPreset],
        customDepth: undefined,
      },
    });
  };

  return (
    <div className="space-y-4">
      <div className="flex items-center justify-between">
        <div>
          <h3 className="text-xs font-semibold uppercase tracking-wider text-slate-200">
            Bathymetry & Topography <span className="font-mono text-cyan-300">d(x, y)</span>
          </h3>
          <p className="text-[11px] text-slate-400">
            Positive <code className="text-cyan-300">d &gt; 0</code> is underwater depth;{' '}
            <code className="text-amber-300">d ≤ 0</code> is dry land / upland terrain.
          </p>
        </div>
        <button
          type="button"
          onClick={() => onOpenLexicon('var-d')}
          className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
          title="Open bathymetry d(x,y) definition in Lexicon"
        >
          <HelpCircle className="h-4 w-4" />
        </button>
      </div>

      {/* Preset Selector Grid */}
      <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4">
        {BATHY_PRESETS.map((item) => (
          <button
            key={item.id}
            type="button"
            onClick={() => selectPreset(item.id)}
            title={item.hint}
            className={`rounded-md border px-2 py-1.5 text-left transition ${
              preset === item.id
                ? 'border-cyan-400 bg-cyan-600/25 text-cyan-100'
                : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-600 hover:bg-slate-800'
            }`}
          >
            <div className="text-[11px] font-semibold">{item.label}</div>
            <div className="truncate text-[10px] text-slate-400">{item.hint}</div>
          </button>
        ))}
      </div>

      {/* Physical Parameter Sliders */}
      {preset !== 'custom' && (
        <div className="space-y-3 rounded-lg border border-slate-800 bg-slate-950/60 p-3">
          {preset !== 'step' && (
            <SliderRow
              label="Reference Depth d₀"
              unit="m"
              value={params.depth0 ?? 50}
              min={2}
              max={500}
              step={1}
              onChange={(v) => updateParam('depth0', v)}
            />
          )}

          {(preset === 'bump' || preset === 'seamount' || preset === 'canyon') && (
            <>
              <SliderRow
                label={preset === 'canyon' ? 'Canyon Incision Depth' : 'Feature Height (amp)'}
                unit="m"
                value={params.amp ?? 40}
                min={0}
                max={Math.max(50, (params.depth0 ?? 100) * 1.2)}
                step={1}
                onChange={(v) => updateParam('amp', v)}
              />
              <SliderRow
                label="Width Scale σ"
                unit="m"
                value={params.sigma ?? Math.round(domainMin * 0.16)}
                min={Math.max(10, Math.round(scenario.grid.dx))}
                max={Math.round(domainMin * 0.6)}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.25))}
                onChange={(v) => updateParam('sigma', v)}
              />
            </>
          )}

          {preset === 'island' && (
            <>
              <SliderRow
                label="Island Radius"
                unit="m"
                value={params.radius ?? Math.round(domainMin * 0.12)}
                min={Math.max(10, Math.round(scenario.grid.dx))}
                max={Math.round(domainMin * 0.4)}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.25))}
                onChange={(v) => updateParam('radius', v)}
              />
              <SliderRow
                label="Center X₀"
                unit="m"
                value={params.x0 ?? Math.round(lx * 0.5)}
                min={0}
                max={lx}
                step={Math.max(1, Math.round(scenario.grid.dx * 0.5))}
                onChange={(v) => updateParam('x0', v)}
              />
              <SliderRow
                label="Center Y₀"
                unit="m"
                value={params.y0 ?? Math.round(ly * 0.5)}
                min={0}
                max={ly}
                step={Math.max(1, Math.round(scenario.grid.dy * 0.5))}
                onChange={(v) => updateParam('y0', v)}
              />
            </>
          )}

          {(preset === 'bump' || preset === 'seamount') && (
            <div className="grid grid-cols-2 gap-2">
              <SliderRow
                label="Center X₀"
                unit="m"
                value={params.x0 ?? Math.round(lx * 0.5)}
                min={0}
                max={lx}
                step={Math.max(1, Math.round(scenario.grid.dx))}
                onChange={(v) => updateParam('x0', v)}
              />
              <SliderRow
                label="Center Y₀"
                unit="m"
                value={params.y0 ?? Math.round(ly * 0.5)}
                min={0}
                max={ly}
                step={Math.max(1, Math.round(scenario.grid.dy))}
                onChange={(v) => updateParam('y0', v)}
              />
            </div>
          )}

          {preset === 'step' && (
            <>
              <SliderRow
                label="Shallow Shelf Depth"
                unit="m"
                value={params.depthShallow ?? 20}
                min={2}
                max={300}
                step={1}
                onChange={(v) => updateParam('depthShallow', v)}
              />
              <SliderRow
                label="Deep Basin Depth"
                unit="m"
                value={params.depthDeep ?? 120}
                min={5}
                max={500}
                step={1}
                onChange={(v) => updateParam('depthDeep', v)}
              />
              <label className="flex items-center justify-between text-xs text-slate-300">
                <span>Step Orientation</span>
                <select
                  value={(params.vertical ?? 0) > 0.5 ? 'vertical' : 'slanted'}
                  onChange={(e) => updateParam('vertical', e.target.value === 'vertical' ? 1 : 0)}
                  className="rounded border border-slate-700 bg-slate-900 px-2 py-1 text-xs text-slate-200"
                >
                  <option value="slanted">MATLAB Slanted Shelf</option>
                  <option value="vertical">Vertical West/East Split</option>
                </select>
              </label>
            </>
          )}

          {preset === 'sloping_beach' && (
            <>
              <SliderRow
                label="Upland Elevation (-d_min)"
                unit="m"
                value={params.landHeight ?? 3.5}
                min={0}
                max={15}
                step={0.5}
                onChange={(v) => updateParam('landHeight', v)}
              />
              <SliderRow
                label="Estuary Channel Depth"
                unit="m"
                value={params.channelDepth ?? 0}
                min={0}
                max={20}
                step={0.5}
                onChange={(v) => updateParam('channelDepth', v)}
              />
            </>
          )}
        </div>
      )}

      {/* Interactive 2D Sculpting Quick Bar */}
      <div className="rounded-lg border border-amber-500/30 bg-amber-950/15 p-3">
        <div className="flex items-center justify-between">
          <span className="text-xs font-semibold text-amber-200">Interactive Canvas Sculptor</span>
          {preset === 'custom' && (
            <button
              type="button"
              onClick={() => selectPreset('flat')}
              className="inline-flex items-center gap-1 rounded bg-slate-800 px-2 py-0.5 text-[11px] text-slate-300 hover:bg-slate-700"
            >
              <RotateCcw className="h-3 w-3" />
              Reset to Flat
            </button>
          )}
        </div>
        <p className="mt-1 text-[11px] text-slate-400">
          Pick a brush and paint directly on the 2D preview canvas to write <code className="text-amber-300">customDepth</code>.
        </p>
        <div className="mt-2 grid grid-cols-2 gap-1.5 sm:grid-cols-4">
          {(
            [
              { id: 'raise', label: 'Raise Bed', icon: <TrendingUp className="h-3.5 w-3.5" /> },
              { id: 'lower', label: 'Dig Trench', icon: <TrendingDown className="h-3.5 w-3.5" /> },
              { id: 'land', label: 'Paint Land', icon: <Mountain className="h-3.5 w-3.5" /> },
              { id: 'smooth', label: 'Smooth', icon: <Sparkles className="h-3.5 w-3.5" /> },
            ] as const
          ).map((b) => (
            <button
              key={b.id}
              type="button"
              onClick={() => onChangeTool(activeTool === b.id ? 'inspect' : b.id)}
              className={`inline-flex items-center justify-center gap-1.5 rounded border px-2 py-1.5 text-[11px] font-medium transition ${
                activeTool === b.id
                  ? 'border-amber-400 bg-amber-600 text-white shadow'
                  : 'border-slate-700 bg-slate-900 text-slate-200 hover:border-amber-500/50 hover:bg-slate-800'
              }`}
            >
              {b.icon}
              {b.label}
            </button>
          ))}
        </div>
      </div>

      {/* Registered Bathymetry Source Extensions (e.g. Wave 4 B2 Real Bathymetry Importer) */}
      {labExtensionRegistry.listBathymetrySourceTools().map((ext) => {
        const ToolComp = ext.component;
        return (
          <ToolComp
            key={ext.id}
            scenario={scenario}
            onApplyScenario={onChangeScenario}
          />
        );
      })}

      {/* Bathymetry Summary Telemetry */}
      <div className="grid grid-cols-3 gap-2 rounded-lg border border-slate-800 bg-slate-950/60 p-2.5 font-mono text-[11px]">
        <div>
          <div className="text-[10px] text-slate-500">Min d</div>
          <div className="text-slate-100">{stats.minDepth.toFixed(1)} m</div>
        </div>
        <div>
          <div className="text-[10px] text-slate-500">Max d</div>
          <div className="text-cyan-300">{stats.maxDepth.toFixed(1)} m</div>
        </div>
        <div>
          <div className="text-[10px] text-slate-500">Wet Fraction</div>
          <div className="text-emerald-300">{stats.wetPercent.toFixed(1)}%</div>
        </div>
      </div>
    </div>
  );
}

interface SliderRowProps {
  label: string;
  unit: string;
  value: number;
  min: number;
  max: number;
  step: number;
  onChange: (value: number) => void;
}

function SliderRow({ label, unit, value, min, max, step, onChange }: SliderRowProps) {
  return (
    <label className="block space-y-1">
      <div className="flex items-center justify-between text-[11px]">
        <span className="text-slate-300">{label}</span>
        <span className="font-mono text-cyan-300">
          {Number.isInteger(step) ? Math.round(value) : value.toFixed(2)} {unit}
        </span>
      </div>
      <input
        type="range"
        min={min}
        max={max}
        step={step}
        value={value}
        onChange={(e) => onChange(Number(e.target.value))}
        className="w-full accent-cyan-400"
      />
    </label>
  );
}
