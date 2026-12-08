/**
 * Two-Layer Reduced-Gravity Baroclinic Configuration Kit for `1. Model Builder`.
 *
 * All model-setup mutations (enable/disable, Δρ, h₁₀, interfacial drag r_i,
 * initial pycnocline preset, amplitude, width, and B4 preset launchers) live here
 * in Model Builder — keeping `2. Live Lab` strictly locked against accidental resets.
 */

import { useMemo } from 'react';
import { AlertTriangle, Layers, Play, Waves } from 'lucide-react';
import type { ScenarioConfig, TwoLayerConfig } from '../../contracts';
import {
  computeBaroclinicMetrics,
  computeBarotropicCfl,
  estimateScenarioDepthBounds,
} from './baroclinicMath';
import { BAROCLINIC_PRESETS } from './baroclinicPresets';

const DEFAULT_TWO_LAYER: TwoLayerConfig = {
  enabled: false,
  rho1: 1025.0,
  rho2: 1028.0,
  upperLayerRestDepth: 40.0,
  interfacialDrag: 1.0e-6,
  initialInterfacePreset: 'gaussian_pycnocline',
  interfaceAmp: 15.0,
  interfaceSigma: 12000.0,
};

export interface TwoLayerBuilderKitProps {
  scenario: ScenarioConfig;
  onChangeScenario: (next: ScenarioConfig) => void;
}

export function TwoLayerBuilderKit({ scenario, onChangeScenario }: TwoLayerBuilderKitProps) {
  const twoLayer: TwoLayerConfig = scenario.twoLayer ?? DEFAULT_TWO_LAYER;
  const depthBounds = useMemo(() => estimateScenarioDepthBounds(scenario), [scenario]);

  const analytics = useMemo(
    () =>
      computeBaroclinicMetrics({
        gravity: scenario.physics.gravity,
        rho1: twoLayer.rho1,
        rho2: twoLayer.rho2,
        h1Rest: twoLayer.upperLayerRestDepth,
        totalDepth: depthBounds.minDepth,
        f0: scenario.physics.coriolis.f0,
        coriolisEnabled: scenario.physics.coriolis.enabled,
        hMin: scenario.wettingDrying.hMin ?? 1e-3,
      }),
    [
      depthBounds.minDepth,
      scenario.physics.coriolis.enabled,
      scenario.physics.coriolis.f0,
      scenario.physics.gravity,
      scenario.wettingDrying.hMin,
      twoLayer.rho1,
      twoLayer.rho2,
      twoLayer.upperLayerRestDepth,
    ],
  );

  const barotropicCfl = useMemo(() => computeBarotropicCfl(scenario), [scenario]);
  const deltaRho = Math.max(0.1, Number((twoLayer.rho2 - twoLayer.rho1).toFixed(2)));
  const sliderMaxH1 = Math.max(10, Math.floor(depthBounds.maxDepth * 0.9));

  const patchTwoLayer = (patch: Partial<TwoLayerConfig>) => {
    const nextTwoLayer: TwoLayerConfig = { ...twoLayer, ...patch };
    onChangeScenario({
      ...scenario,
      time: {
        ...scenario.time,
        integrator: nextTwoLayer.enabled ? 'rk2_heun' : scenario.time.integrator,
      },
      twoLayer: nextTwoLayer,
    });
  };

  return (
    <div className="space-y-3.5 text-xs text-slate-200" data-testid="two-layer-builder-kit">
      {/* Header & Opt-In Toggle */}
      <div className="flex items-center justify-between gap-2 rounded-lg border border-indigo-500/30 bg-indigo-950/20 px-3 py-2">
        <div className="flex items-center gap-2">
          <Layers className="h-4 w-4 text-indigo-400" />
          <div>
            <div className="font-semibold text-indigo-200">
              Two-Layer Baroclinic Mode (2.5D: η₁, η₂)
            </div>
            <div className="text-[10px] text-slate-400">
              Coupled upper mixed layer (ρ₁, h₁) &amp; dense abyssal layer (ρ₂, h₂)
            </div>
          </div>
        </div>
        <button
          type="button"
          data-testid="builder-toggle-two-layer"
          onClick={() => patchTwoLayer({ enabled: !twoLayer.enabled })}
          className={`rounded-md border px-2.5 py-1 text-[11px] font-semibold transition ${
            twoLayer.enabled
              ? 'border-emerald-500/60 bg-emerald-500/20 text-emerald-200'
              : 'border-slate-700 bg-slate-900 text-slate-400 hover:border-slate-600 hover:text-slate-200'
          }`}
        >
          {twoLayer.enabled ? 'Enabled' : 'Disabled'}
        </button>
      </div>

      {/* Calibrated 2-Layer Preset Launchers */}
      <div className="space-y-1.5">
        <div className="text-[10px] font-semibold uppercase tracking-wider text-slate-400">
          One-Click 2.5D Baroclinic Presets
        </div>
        <div className="grid grid-cols-1 gap-1.5 sm:grid-cols-3">
          {BAROCLINIC_PRESETS.map((preset) => {
            const short =
              preset.id === 'b4-internal-gauss'
                ? 'Internal Dome'
                : preset.id === 'b4-internal-kelvin'
                  ? 'Internal Kelvin'
                  : 'Baroclinic Shear';
            const active = scenario.id === preset.id;
            return (
              <button
                key={preset.id}
                type="button"
                onClick={() => onChangeScenario(preset)}
                className={`flex items-center justify-center gap-1 rounded-md border px-2 py-1.5 text-[11px] font-medium transition ${
                  active
                    ? 'border-indigo-400/70 bg-indigo-500/20 text-indigo-100'
                    : 'border-slate-700 bg-slate-900 text-slate-300 hover:border-slate-600 hover:text-white'
                }`}
              >
                <Play className="h-3 w-3 shrink-0" />
                <span className="truncate">{short}</span>
              </button>
            );
          })}
        </div>
      </div>

      {/* Depth Validation Warning */}
      {twoLayer.enabled && !analytics.depthCheck.valid && (
        <div className="flex items-start gap-2 rounded-lg border border-amber-500/40 bg-amber-950/35 p-2 text-[11px] text-amber-200">
          <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-amber-400" />
          <span>{analytics.depthCheck.reason}</span>
        </div>
      )}

      {/* Stratification & Pycnocline Controls */}
      <div className="space-y-2.5 rounded-lg border border-slate-800 bg-slate-950/70 p-3">
        <div className="flex items-center gap-1.5 text-[10px] font-semibold uppercase tracking-wider text-slate-400">
          <Waves className="h-3.5 w-3.5 text-cyan-400" />
          Stratification &amp; Pycnocline Initial Condition
        </div>

        {/* Density Contrast Δρ */}
        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Density Contrast Δρ = ρ₂ − ρ₁</span>
            <span className="font-mono text-cyan-300">{deltaRho.toFixed(1)} kg/m³</span>
          </div>
          <input
            type="range"
            min={0.5}
            max={10.0}
            step={0.5}
            value={deltaRho}
            onChange={(e) => {
              const nextDelta = Number(e.target.value);
              patchTwoLayer({ rho2: Number((twoLayer.rho1 + nextDelta).toFixed(2)) });
            }}
            className="w-full accent-indigo-400"
          />
        </label>

        {/* Upper Layer Rest Depth h₁₀ */}
        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Rest Pycnocline Depth h₁₀</span>
            <span className="font-mono text-cyan-300">
              {twoLayer.upperLayerRestDepth.toFixed(0)} m (d_min={depthBounds.minDepth.toFixed(0)} m)
            </span>
          </div>
          <input
            type="range"
            min={5}
            max={sliderMaxH1}
            step={5}
            value={Math.min(sliderMaxH1, Math.max(5, twoLayer.upperLayerRestDepth))}
            onChange={(e) => patchTwoLayer({ upperLayerRestDepth: Number(e.target.value) })}
            className="w-full accent-indigo-400"
          />
        </label>

        {/* Interfacial Drag r_i */}
        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Interfacial Drag rᵢ</span>
            <span className="font-mono text-cyan-300">{twoLayer.interfacialDrag.toExponential(1)} s⁻¹</span>
          </div>
          <input
            type="range"
            min={0}
            max={2e-5}
            step={5e-7}
            value={twoLayer.interfacialDrag}
            onChange={(e) => patchTwoLayer({ interfacialDrag: Number(e.target.value) })}
            className="w-full accent-indigo-400"
          />
        </label>

        {/* Initial Interface Preset & Amplitude */}
        <div className="grid grid-cols-2 gap-2 pt-1">
          <label className="space-y-1">
            <span className="text-[10px] text-slate-400">Initial η₂ Preset</span>
            <select
              value={twoLayer.initialInterfacePreset}
              onChange={(e) =>
                patchTwoLayer({
                  initialInterfacePreset: e.target.value as TwoLayerConfig['initialInterfacePreset'],
                })
              }
              className="w-full rounded border border-slate-700 bg-slate-900 px-2 py-1 text-[11px] text-slate-100"
            >
              <option value="flat">Flat Pycnocline</option>
              <option value="gaussian_pycnocline">Gaussian Dome (η₂)</option>
              <option value="internal_kelvin">Internal Kelvin Wave</option>
              <option value="shear_jet">Baroclinic Shear Jet</option>
            </select>
          </label>
          <label className="space-y-1">
            <span className="text-[10px] text-slate-400">Interface Amp (m)</span>
            <input
              type="number"
              step={1}
              min={-50}
              max={50}
              value={twoLayer.interfaceAmp}
              onChange={(e) => patchTwoLayer({ interfaceAmp: Number(e.target.value) || 0 })}
              className="w-full rounded border border-slate-700 bg-slate-900 px-2 py-1 font-mono text-[11px] text-slate-100"
            />
          </label>
        </div>

        {/* Interface Width σ */}
        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Interface Width σ</span>
            <span className="font-mono text-cyan-300">
              {(twoLayer.interfaceSigma / 1000).toFixed(1)} km
            </span>
          </div>
          <input
            type="range"
            min={2000}
            max={40000}
            step={1000}
            value={Math.max(2000, Math.min(40000, twoLayer.interfaceSigma))}
            onChange={(e) => patchTwoLayer({ interfaceSigma: Number(e.target.value) })}
            className="w-full accent-indigo-400"
          />
        </label>
      </div>

      {/* Analytical Baroclinic Scales Preview */}
      <div className="grid grid-cols-2 gap-2 rounded-lg border border-slate-800 bg-slate-950/60 p-2.5 font-mono text-[11px]">
        <div>
          <div className="text-[10px] text-slate-500">Reduced Gravity g&apos;</div>
          <div className="text-cyan-300">{analytics.gPrime.toFixed(4)} m/s²</div>
        </div>
        <div>
          <div className="text-[10px] text-slate-500">Internal Speed c₁</div>
          <div className="text-emerald-300">
            {analytics.c1Ms.toFixed(2)} m/s
            {analytics.speedRatio !== null ? ` (${analytics.speedRatio.toFixed(0)}× slower)` : ''}
          </div>
        </div>
        <div>
          <div className="text-[10px] text-slate-500">Baroclinic R_d,1</div>
          <div className="text-indigo-300">
            {analytics.rd1M !== null ? `${(analytics.rd1M / 1000).toFixed(2)} km` : 'Non-rotating'}
          </div>
        </div>
        <div>
          <div className="text-[10px] text-slate-500">Barotropic CFL (2D)</div>
          <div className={barotropicCfl.cfl2d < 0.85 ? 'text-emerald-300' : 'text-rose-300'}>
            {barotropicCfl.cfl2d.toFixed(3)} ({barotropicCfl.cfl2d < 0.85 ? 'SAFE' : 'REDUCE Δt'})
          </div>
        </div>
      </div>
    </div>
  );
}
