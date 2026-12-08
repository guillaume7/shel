/**
 * Read-Only Live Lab Baroclinic Diagnostics & Layer Inspector Drawer (`2. Live Lab`).
 *
 * Model setup (enabling 2-layer mode, Δρ, h₁₀, rᵢ, interface ICs, and presets) lives in
 * `1. Model Builder` (`TwoLayerBuilderKit.tsx`) so Live Lab conditions stay locked once
 * a simulation is running — preventing accidental full-model resets while allowing live
 * inspection of baroclinic fields (IDs 40–47) and energetics.
 */

import { useCallback, useEffect, useMemo, useState } from 'react';
import { Activity, Layers, Lock, Sliders, Waves } from 'lucide-react';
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
import { computeBaroclinicMetrics, estimateScenarioDepthBounds } from './baroclinicMath';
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
  onSelectField?: (field: FieldKey) => void;
  /** Optional navigation callback back to `1. Model Builder` to edit stratification. */
  onEditScenario?: () => void;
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

export function BaroclinicControlDrawer(props: BaroclinicControlDrawerProps) {
  const { scenarioOverride, workerClientOverride, onSelectField, onEditScenario } = props ?? {};
  const store = useOptionalLabStore();
  const scenario = scenarioOverride ?? store?.scenario;
  const workerClient = workerClientOverride ?? store?.workerClient;

  const activeTwoLayer = scenario?.twoLayer ?? DEFAULT_TWO_LAYER;
  const [latestFrame, setLatestFrame] = useState<FrameEvent | null>(null);
  const [bathymetry, setBathymetry] = useState<Float32Array | null>(null);
  const [staticMask, setStaticMask] = useState<Uint8Array | null>(null);
  const [selectedField, setSelectedField] = useState<BaroclinicFieldKey>('eta2');
  const [showMini3D, setShowMini3D] = useState<boolean>(false);

  // Subscribe to worker READY & FRAME events for live baroclinic telemetry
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

  const resolvedBathymetry = useMemo<Float32Array>(() => {
    if (bathymetry && scenario && bathymetry.length === scenario.grid.nx * scenario.grid.ny) {
      return bathymetry;
    }
    return scenario ? evaluateBathymetry(scenario) : new Float32Array(0);
  }, [bathymetry, scenario]);

  const depthBounds = useMemo(
    () => (scenario ? estimateScenarioDepthBounds(scenario) : { minDepth: 200, maxDepth: 200 }),
    [scenario],
  );

  const analytics = useMemo(() => {
    const g = scenario?.physics.gravity ?? 9.81;
    const f0 = scenario?.physics.coriolis.f0 ?? 1e-4;
    const coriolisEnabled = scenario?.physics.coriolis.enabled ?? true;
    return computeBaroclinicMetrics({
      gravity: g,
      rho1: activeTwoLayer.rho1,
      rho2: activeTwoLayer.rho2,
      h1Rest: activeTwoLayer.upperLayerRestDepth,
      totalDepth: depthBounds.minDepth,
      f0,
      coriolisEnabled,
      hMin: scenario?.wettingDrying.hMin ?? 1e-3,
    });
  }, [
    activeTwoLayer.rho1,
    activeTwoLayer.rho2,
    activeTwoLayer.upperLayerRestDepth,
    depthBounds.minDepth,
    scenario,
  ]);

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

  const handleSelectField = useCallback(
    (field: BaroclinicFieldKey) => {
      setSelectedField(field);
      onSelectField?.(field);
    },
    [onSelectField],
  );

  const deltaRho = Math.max(0, activeTwoLayer.rho2 - activeTwoLayer.rho1);

  return (
    <div className="space-y-3 text-xs text-slate-200" data-testid="baroclinic-live-drawer">
      {/* Locked Setup Banner */}
      <div className="rounded-lg border border-slate-700/80 bg-slate-900/80 p-2.5">
        <div className="flex items-center justify-between gap-2">
          <div className="flex items-center gap-1.5 font-semibold text-indigo-300">
            <Waves className="h-4 w-4" />
            <span>Two-Layer Baroclinic Inspector</span>
          </div>
          <span
            className={`inline-flex items-center gap-1 rounded px-1.5 py-0.5 font-mono text-[10px] font-bold ${
              activeTwoLayer.enabled
                ? 'bg-emerald-500/20 text-emerald-300 ring-1 ring-emerald-500/40'
                : 'bg-slate-800 text-slate-400'
            }`}
          >
            <Lock className="h-2.5 w-2.5" />
            {activeTwoLayer.enabled ? '2.5D ACTIVE' : 'BAROTROPIC'}
          </span>
        </div>
        <p className="mt-1 text-[11px] leading-relaxed text-slate-400">
          Model stratification is locked inside <strong className="text-slate-200">2. Live Lab</strong>{' '}
          to prevent accidental resets. Use the 2D <strong className="text-cyan-300">L1/L2 ▲▼</strong>{' '}
          stepper and main <strong className="text-emerald-300">3D Surface</strong> viewer to inspect
          both layers live.
        </p>
        {onEditScenario && (
          <button
            type="button"
            onClick={onEditScenario}
            className="mt-2 inline-flex w-full items-center justify-center gap-1.5 rounded border border-indigo-500/40 bg-indigo-950/40 px-2.5 py-1.5 text-[11px] font-medium text-indigo-200 transition hover:bg-indigo-900/50"
          >
            <Sliders className="h-3.5 w-3.5" />
            Configure 2-Layer Setup in 1. Model Builder
          </button>
        )}
      </div>

      {/* Read-Only Active Stratification Parameters */}
      {activeTwoLayer.enabled ? (
        <>
          <div className="grid grid-cols-2 gap-1.5 rounded-lg border border-slate-800 bg-slate-950/70 p-2.5 font-mono text-[10px]">
            <div>
              <span className="text-slate-500">ρ₁ / ρ₂:</span>{' '}
              <span className="text-slate-200">
                {activeTwoLayer.rho1.toFixed(1)} / {activeTwoLayer.rho2.toFixed(1)} kg/m³
              </span>
            </div>
            <div>
              <span className="text-slate-500">Δρ:</span>{' '}
              <span className="text-cyan-300">{deltaRho.toFixed(2)} kg/m³</span>
            </div>
            <div>
              <span className="text-slate-500">h₁₀:</span>{' '}
              <span className="text-amber-300">{activeTwoLayer.upperLayerRestDepth.toFixed(1)} m</span>
            </div>
            <div>
              <span className="text-slate-500">rᵢ:</span>{' '}
              <span className="text-violet-300">
                {activeTwoLayer.interfacialDrag === 0
                  ? '0'
                  : activeTwoLayer.interfacialDrag.toExponential(1)}{' '}
                s⁻¹
              </span>
            </div>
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
              <span>
                max |η₂|:{' '}
                <strong className="text-amber-200">{liveTelemetry.maxAbsEta2.toFixed(3)} m</strong>
              </span>
              <span>
                c₀ / c₁:{' '}
                <strong className="text-cyan-200">
                  {analytics.speedRatio ? `${analytics.speedRatio.toFixed(1)}×` : '—'}
                </strong>
              </span>
            </div>
          </div>

          {/* Non-Destructive Baroclinic Field Quick-Inspect Buttons (IDs 40..47) */}
          <div className="space-y-1">
            <div className="text-[10px] font-medium uppercase tracking-wider text-slate-400">
              Inspect 2D Baroclinic Field (IDs 40–47)
            </div>
            <div className="grid grid-cols-4 gap-1">
              {BAROCLINIC_FIELD_BUTTONS.map((btn) => (
                <button
                  key={btn.key}
                  type="button"
                  onClick={() => handleSelectField(btn.key)}
                  title={`Display ${btn.key} (ID ${btn.id}) on 2D map`}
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

          {/* Optional Mini Dual-Surface Cross-Check */}
          <div className="space-y-1.5">
            <button
              type="button"
              onClick={() => setShowMini3D((v) => !v)}
              className="flex w-full items-center justify-between rounded border border-slate-800 bg-slate-900/80 px-2.5 py-1.5 text-[11px] font-medium text-slate-300 hover:border-cyan-500/50 hover:text-white"
            >
              <span className="flex items-center gap-1.5">
                <Layers className="h-3.5 w-3.5 text-cyan-400" />
                Drawer Mini 3D Cross-Check
              </span>
              <span className="text-[10px] text-slate-400">{showMini3D ? 'Hide' : 'Show'}</span>
            </button>

            {showMini3D && scenario && (
              <BaroclinicThreeView
                nx={scenario.grid.nx}
                ny={scenario.grid.ny}
                dx={scenario.grid.dx}
                dy={scenario.grid.dy}
                bathymetry={resolvedBathymetry}
                staticMask={staticMask}
                eta1={latestFrame?.fields.eta ?? null}
                eta2={latestFrame?.fields.eta2 ?? null}
                upperLayerRestDepth={activeTwoLayer.upperLayerRestDepth}
              />
            )}
          </div>
        </>
      ) : (
        <div className="rounded-lg border border-slate-800 bg-slate-950/60 p-3 text-[11px] text-slate-400">
          This scenario is running in single-layer barotropic mode. To enable the two-layer reduced-gravity
          solver or load a 2.5D baroclinic preset, open <strong className="text-slate-200">1. Model Builder → 2-Layer (2.5D)</strong>.
        </div>
      )}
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
