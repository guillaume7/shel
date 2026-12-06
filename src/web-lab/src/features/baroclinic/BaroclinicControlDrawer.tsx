/**
 * Two-Layer Reduced-Gravity Baroclinic Control & Telemetry Drawer (Wave 4 Stream B4).
 *
 * Provides:
 * - Opt-in enable toggle & one-click B4 preset launcher (`B4-1` Gauss, `B4-2` Kelvin, `B4-3` Shear).
 * - Stratification sliders: Δρ = ρ₂ − ρ₁, rest pycnocline depth h₁₀ (with bathymetry validation),
 *   interfacial drag r_i, and initial interface preset selector.
 * - Live analytical & solver telemetry readout: g', c₁, R_{d,1}, keLayer1, keLayer2, apeInternal, maxAbsEta2.
 * - Quick-load buttons for baroclinic fields `40..47` (`eta2`, `h1`, `h2`, `u2_t`, `v2_t`, `baroclinic_shear`, `pv_layer1`, `pv_layer2`).
 * - Embedded toggleable `BaroclinicThreeView` translucent dual-surface 3D viewer.
 */

import { useCallback, useEffect, useMemo, useState } from 'react';
import { Activity, AlertTriangle, Layers, Play, Waves } from 'lucide-react';
import {
  FIELD_ID_MAP,
  type BaroclinicFieldKey,
  type FieldKey,
  type FrameEvent,
  type ScenarioConfig,
  type SimWorkerClient,
  type TwoLayerConfig,
} from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { evaluateBathymetry } from '../builder/fieldSynthesis';
import { formatScientific } from '../telemetry/fieldMetadata';
import {
  computeBaroclinicMetrics,
  estimateScenarioDepthBounds,
} from './baroclinicMath';
import { BAROCLINIC_PRESETS } from './baroclinicPresets';
import { BaroclinicThreeView } from './BaroclinicThreeView';

export const BAROCLINIC_FIELD_BUTTONS: Array<{
  key: BaroclinicFieldKey;
  shortLabel: string;
  id: number;
}> = [
  { key: 'eta2', shortLabel: 'η₂', id: FIELD_ID_MAP.eta2 },
  { key: 'h1', shortLabel: 'h₁', id: FIELD_ID_MAP.h1 },
  { key: 'h2', shortLabel: 'h₂', id: FIELD_ID_MAP.h2 },
  { key: 'u2_t', shortLabel: 'u₂', id: FIELD_ID_MAP.u2_t },
  { key: 'v2_t', shortLabel: 'v₂', id: FIELD_ID_MAP.v2_t },
  { key: 'baroclinic_shear', shortLabel: '|Δu|', id: FIELD_ID_MAP.baroclinic_shear },
  { key: 'pv_layer1', shortLabel: 'q₁', id: FIELD_ID_MAP.pv_layer1 },
  { key: 'pv_layer2', shortLabel: 'q₂', id: FIELD_ID_MAP.pv_layer2 },
];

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

export interface BaroclinicControlDrawerProps {
  scenarioOverride?: ScenarioConfig;
  workerClientOverride?: SimWorkerClient;
  onApplyScenario?: (next: ScenarioConfig) => void;
  onSelectField?: (field: FieldKey) => void;
}

interface ExtendedBaroclinicEnergy {
  keLayer1?: number;
  keLayer2?: number;
  ke1?: number;
  ke2?: number;
  apeInternal?: number;
  baroclinicRdM?: number;
  rdInternal?: number;
  maxAbsEta2?: number;
  gPrime?: number;
  c1Ms?: number;
}

export function BaroclinicControlDrawer({
  scenarioOverride,
  workerClientOverride,
  onApplyScenario,
  onSelectField,
}: BaroclinicControlDrawerProps = {}) {
  const store = useOptionalLabStore();
  const scenario = scenarioOverride ?? store?.scenario;
  const workerClient = workerClientOverride ?? store?.workerClient;
  const setScenario = onApplyScenario ?? store?.setScenario;

  const activeTwoLayer = scenario?.twoLayer ?? DEFAULT_TWO_LAYER;
  const [draft, setDraft] = useState<TwoLayerConfig>(() => ({ ...activeTwoLayer }));
  const [latestFrame, setLatestFrame] = useState<FrameEvent | null>(null);
  const [bathymetry, setBathymetry] = useState<Float32Array | null>(null);
  const [staticMask, setStaticMask] = useState<Uint8Array | null>(null);
  const [selectedField, setSelectedField] = useState<BaroclinicFieldKey>('eta2');
  const [show3D, setShow3D] = useState<boolean>(true);

  // Sync draft when scenario changes externally (e.g., preset selected)
  useEffect(() => {
    setDraft({ ...(scenario?.twoLayer ?? DEFAULT_TWO_LAYER) });
  }, [scenario?.id, scenario?.twoLayer]);

  // Subscribe to worker READY & FRAME events for live baroclinic telemetry & 3D fields
  useEffect(() => {
    if (!workerClient) return;
    return workerClient.subscribe((ev) => {
      if (ev.type === 'READY') {
        setBathymetry(ev.bathymetry);
        setStaticMask(ev.staticMask);
      } else if (ev.type === 'FRAME') {
        setLatestFrame(ev);
      }
    });
  }, [workerClient]);

  // Fallback bathymetry synthesis when drawer mounts after READY already fired
  const resolvedBathymetry = useMemo<Float32Array>(() => {
    if (
      bathymetry &&
      scenario &&
      bathymetry.length === scenario.grid.nx * scenario.grid.ny
    ) {
      return bathymetry;
    }
    if (scenario) {
      return evaluateBathymetry(scenario);
    }
    return new Float32Array(0);
  }, [bathymetry, scenario]);

  const depthBounds = useMemo(() => {
    if (!scenario) return { minDepth: 200, maxDepth: 200 };
    return estimateScenarioDepthBounds(scenario);
  }, [scenario]);

  const analytics = useMemo(() => {
    const g = scenario?.physics.gravity ?? 9.81;
    const f0 = scenario?.physics.coriolis.f0 ?? 1e-4;
    const coriolisEnabled = scenario?.physics.coriolis.enabled ?? true;
    return computeBaroclinicMetrics({
      gravity: g,
      rho1: draft.rho1,
      rho2: draft.rho2,
      h1Rest: draft.upperLayerRestDepth,
      totalDepth: depthBounds.minDepth,
      f0,
      coriolisEnabled,
      hMin: scenario?.wettingDrying.hMin ?? 1e-3,
    });
  }, [depthBounds.minDepth, draft.rho1, draft.rho2, draft.upperLayerRestDepth, scenario]);

  // Extract live baroclinic telemetry (supports both worker.ts keys and Rust extended keys)
  const liveTelemetry = useMemo(() => {
    const raw = latestFrame?.baroclinicEnergy as ExtendedBaroclinicEnergy | undefined;
    const eta2Field = latestFrame?.fields.eta2;
    let computedMaxAbsEta2 = 0;
    if (eta2Field) {
      for (let i = 0; i < eta2Field.length; i++) {
        const a = Math.abs(eta2Field[i]);
        if (a > computedMaxAbsEta2) computedMaxAbsEta2 = a;
      }
    }
    return {
      keLayer1: raw?.keLayer1 ?? raw?.ke1 ?? 0,
      keLayer2: raw?.keLayer2 ?? raw?.ke2 ?? 0,
      apeInternal: raw?.apeInternal ?? 0,
      baroclinicRdM: raw?.baroclinicRdM ?? raw?.rdInternal ?? analytics.rd1M ?? 0,
      maxAbsEta2: raw?.maxAbsEta2 ?? computedMaxAbsEta2,
      gPrime: raw?.gPrime ?? analytics.gPrime,
      c1Ms: raw?.c1Ms ?? analytics.c1Ms,
    };
  }, [analytics.c1Ms, analytics.gPrime, analytics.rd1M, latestFrame]);

  const applyDraftToScenario = useCallback(
    (nextTwoLayer: TwoLayerConfig) => {
      setDraft(nextTwoLayer);
      if (!scenario || !setScenario) return;
      const updated: ScenarioConfig = {
        ...scenario,
        time: {
          ...scenario.time,
          integrator: nextTwoLayer.enabled ? 'rk2_heun' : scenario.time.integrator,
        },
        twoLayer: { ...nextTwoLayer },
      };
      setScenario(updated);
      if (workerClient) {
        workerClient.init(updated);
        if (nextTwoLayer.enabled) {
          workerClient.setActiveFields(['eta', 'eta2', 'h1', 'h2', 'baroclinic_shear', 'wet_mask']);
        }
      }
    },
    [scenario, setScenario, workerClient],
  );

  const handleLoadPreset = useCallback(
    (preset: ScenarioConfig) => {
      if (setScenario) {
        setScenario(preset);
      }
      if (preset.twoLayer) {
        setDraft({ ...preset.twoLayer });
      }
      if (workerClient) {
        workerClient.init(preset);
        workerClient.setActiveFields(['eta', 'eta2', 'h1', 'h2', 'baroclinic_shear', 'wet_mask']);
      }
    },
    [setScenario, workerClient],
  );

  const handleSelectField = useCallback(
    (field: BaroclinicFieldKey) => {
      setSelectedField(field);
      if (workerClient) {
        workerClient.setActiveFields(['eta', 'eta2', field, 'wet_mask']);
      }
      onSelectField?.(field);
    },
    [onSelectField, workerClient],
  );

  const deltaRho = Math.max(0.1, Number((draft.rho2 - draft.rho1).toFixed(2)));
  const sliderMaxH1 = Math.max(10, Math.floor(depthBounds.maxDepth * 0.9));

  return (
    <div className="space-y-3 text-xs text-slate-200">
      {/* Header & Enable Toggle */}
      <div className="flex items-center justify-between gap-2">
        <div className="flex items-center gap-1.5 font-semibold text-cyan-300">
          <Waves className="h-4 w-4" />
          <span>Two-Layer Baroclinic (η₁, η₂)</span>
        </div>
        <button
          type="button"
          onClick={() => applyDraftToScenario({ ...draft, enabled: !draft.enabled })}
          className={`rounded-md border px-2 py-0.5 text-[11px] font-semibold transition ${
            draft.enabled
              ? 'border-emerald-500/60 bg-emerald-500/20 text-emerald-200'
              : 'border-slate-700 bg-slate-900 text-slate-400 hover:border-slate-600'
          }`}
        >
          {draft.enabled ? 'Enabled' : 'Disabled'}
        </button>
      </div>

      {/* B4 Quick Preset Launcher */}
      <div className="space-y-1">
        <div className="text-[10px] font-medium uppercase tracking-wider text-slate-400">
          Calibrated Baroclinic Presets
        </div>
        <div className="grid grid-cols-3 gap-1.5">
          {BAROCLINIC_PRESETS.map((preset) => {
            const short =
              preset.id === 'b4-internal-gauss'
                ? 'Internal Dome'
                : preset.id === 'b4-internal-kelvin'
                  ? 'Internal Kelvin'
                  : 'Shear Jet';
            const isCurrent = scenario?.id === preset.id;
            return (
              <button
                key={preset.id}
                type="button"
                onClick={() => handleLoadPreset(preset)}
                className={`rounded border px-1.5 py-1 text-[10px] font-medium transition ${
                  isCurrent
                    ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                    : 'border-slate-700 bg-slate-900/70 text-slate-300 hover:border-cyan-500/50 hover:text-white'
                }`}
                title={preset.name}
              >
                {short}
              </button>
            );
          })}
        </div>
      </div>

      {/* Stratification Parameter Controls */}
      <div className="space-y-2 rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Density Contrast Δρ = ρ₂ − ρ₁</span>
            <span className="font-mono text-cyan-300">{deltaRho.toFixed(2)} kg/m³</span>
          </div>
          <input
            type="range"
            min={0.5}
            max={12.0}
            step={0.25}
            value={deltaRho}
            onChange={(e) => {
              const nextDelta = Number(e.target.value);
              setDraft((prev) => ({ ...prev, rho2: Number((prev.rho1 + nextDelta).toFixed(3)) }));
            }}
            className="w-full accent-cyan-400"
            aria-label="Density contrast delta rho"
          />
        </label>

        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Rest Pycnocline Depth h₁₀</span>
            <span className="font-mono text-amber-300">
              {draft.upperLayerRestDepth.toFixed(1)} m / {depthBounds.minDepth.toFixed(0)} m
            </span>
          </div>
          <input
            type="range"
            min={5}
            max={sliderMaxH1}
            step={2}
            value={Math.min(sliderMaxH1, draft.upperLayerRestDepth)}
            onChange={(e) =>
              setDraft((prev) => ({ ...prev, upperLayerRestDepth: Number(e.target.value) }))
            }
            className="w-full accent-amber-400"
            aria-label="Upper layer rest depth"
          />
        </label>

        {!analytics.depthCheck.valid && (
          <div className="flex items-start gap-1.5 rounded border border-amber-500/50 bg-amber-500/10 p-1.5 text-[10px] text-amber-200">
            <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0" />
            <span>{analytics.depthCheck.reason}</span>
          </div>
        )}

        <label className="block space-y-1">
          <div className="flex items-center justify-between text-[11px]">
            <span className="text-slate-300">Interfacial Drag rᵢ</span>
            <span className="font-mono text-violet-300">
              {draft.interfacialDrag === 0 ? '0' : draft.interfacialDrag.toExponential(1)} s⁻¹
            </span>
          </div>
          <input
            type="range"
            min={0}
            max={50}
            step={1}
            value={Math.round(draft.interfacialDrag * 1e6)}
            onChange={(e) =>
              setDraft((prev) => ({ ...prev, interfacialDrag: Number(e.target.value) * 1e-6 }))
            }
            className="w-full accent-violet-400"
            aria-label="Interfacial drag coefficient"
          />
        </label>

        <div className="grid grid-cols-2 gap-2 pt-0.5">
          <label className="space-y-0.5">
            <span className="text-[10px] text-slate-400">Interface Preset</span>
            <select
              aria-label="Initial interface preset"
              value={draft.initialInterfacePreset}
              onChange={(e) =>
                setDraft((prev) => ({
                  ...prev,
                  initialInterfacePreset: e.target.value as TwoLayerConfig['initialInterfacePreset'],
                }))
              }
              className="w-full rounded border border-slate-700 bg-slate-950 px-1.5 py-1 text-[11px] text-slate-100"
            >
              <option value="flat">Flat (η₂ = 0)</option>
              <option value="gaussian_pycnocline">Gaussian Dome</option>
              <option value="internal_kelvin">Internal Kelvin</option>
              <option value="shear_jet">Baroclinic Shear Jet</option>
            </select>
          </label>
          <label className="space-y-0.5">
            <span className="text-[10px] text-slate-400">η₂ Amplitude (m)</span>
            <input
              type="number"
              step={1}
              value={draft.interfaceAmp}
              onChange={(e) =>
                setDraft((prev) => ({ ...prev, interfaceAmp: Number(e.target.value) || 0 }))
              }
              className="w-full rounded border border-slate-700 bg-slate-950 px-1.5 py-1 font-mono text-[11px] text-slate-100"
            />
          </label>
        </div>

        <button
          type="button"
          disabled={!analytics.depthCheck.valid}
          onClick={() => applyDraftToScenario({ ...draft, enabled: true })}
          className="flex w-full items-center justify-center gap-1.5 rounded bg-cyan-600 px-2.5 py-1.5 text-[11px] font-semibold text-white transition hover:bg-cyan-500 disabled:cursor-not-allowed disabled:opacity-40"
        >
          <Play className="h-3.5 w-3.5" />
          Apply &amp; Re-Initialize Two-Layer Solver
        </button>
      </div>

      {/* Live Baroclinic Scale & Energy Readouts */}
      <div className="space-y-1.5 rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
        <div className="flex items-center gap-1.5 text-[10px] font-semibold uppercase tracking-wider text-slate-400">
          <Activity className="h-3.5 w-3.5 text-emerald-400" />
          <span>Baroclinic Scales &amp; Live Energetics</span>
        </div>
        <div className="grid grid-cols-3 gap-1.5 font-mono text-[10px]">
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">g&apos; (m/s²)</div>
            <div className="font-semibold text-cyan-300">
              {liveTelemetry.gPrime.toFixed(4)}
            </div>
          </div>
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">c₁ (m/s)</div>
            <div className="font-semibold text-amber-300">
              {liveTelemetry.c1Ms.toFixed(3)}
            </div>
          </div>
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">R_d,1 (km)</div>
            <div className="font-semibold text-emerald-300">
              {liveTelemetry.baroclinicRdM > 0
                ? (liveTelemetry.baroclinicRdM / 1000).toFixed(2)
                : '∞'}
            </div>
          </div>
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">KE₁ (J)</div>
            <div className="text-sky-300">{formatScientific(liveTelemetry.keLayer1, 3)}</div>
          </div>
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">KE₂ (J)</div>
            <div className="text-indigo-300">{formatScientific(liveTelemetry.keLayer2, 3)}</div>
          </div>
          <div className="rounded bg-slate-950/80 p-1.5">
            <div className="text-[9px] text-slate-400">APE int (J)</div>
            <div className="text-amber-300">{formatScientific(liveTelemetry.apeInternal, 3)}</div>
          </div>
        </div>
        <div className="flex items-center justify-between pt-0.5 font-mono text-[10px] text-slate-400">
          <span>max |η₂|: <strong className="text-amber-200">{liveTelemetry.maxAbsEta2.toFixed(3)} m</strong></span>
          <span>
            c₀ / c₁:{' '}
            <strong className="text-cyan-200">
              {analytics.speedRatio ? `${analytics.speedRatio.toFixed(1)}×` : '—'}
            </strong>
          </span>
        </div>
      </div>

      {/* Baroclinic Field Quick-Load Buttons (IDs 40..47) */}
      <div className="space-y-1">
        <div className="text-[10px] font-medium uppercase tracking-wider text-slate-400">
          Inspect Baroclinic Field (IDs 40–47)
        </div>
        <div className="grid grid-cols-4 gap-1">
          {BAROCLINIC_FIELD_BUTTONS.map((btn) => (
            <button
              key={btn.key}
              type="button"
              onClick={() => handleSelectField(btn.key)}
              title={`${btn.key} (ID ${btn.id})`}
              className={`rounded border px-1.5 py-1 font-mono text-[10px] transition ${
                selectedField === btn.key
                  ? 'border-cyan-400 bg-cyan-500/20 font-semibold text-cyan-200'
                  : 'border-slate-700 bg-slate-900/70 text-slate-300 hover:bg-slate-800'
              }`}
            >
              {btn.shortLabel}
            </button>
          ))}
        </div>
      </div>

      {/* Collapsible Dual-Surface 3D Viewer */}
      <div className="space-y-1.5">
        <button
          type="button"
          onClick={() => setShow3D((v) => !v)}
          className="flex w-full items-center justify-between rounded border border-slate-800 bg-slate-900/80 px-2.5 py-1.5 text-[11px] font-medium text-slate-300 hover:border-cyan-500/50 hover:text-white"
        >
          <span className="flex items-center gap-1.5">
            <Layers className="h-3.5 w-3.5 text-cyan-400" />
            Translucent 3D Dual-Surface View
          </span>
          <span className="text-[10px] text-slate-400">{show3D ? 'Hide' : 'Show'}</span>
        </button>

        {show3D && scenario && (
          <BaroclinicThreeView
            nx={scenario.grid.nx}
            ny={scenario.grid.ny}
            dx={scenario.grid.dx}
            dy={scenario.grid.dy}
            bathymetry={resolvedBathymetry}
            staticMask={staticMask}
            eta1={latestFrame?.fields.eta ?? null}
            eta2={latestFrame?.fields.eta2 ?? null}
            upperLayerRestDepth={draft.upperLayerRestDepth}
          />
        )}
      </div>
    </div>
  );
}

function useOptionalLabStore() {
  try {
    return useLabStore();
  } catch {
    return null;
  }
}
