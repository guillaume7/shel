/**
 * Twin-Engine Split-Screen A/B Diff Workspace (Wave 3 Stream A1).
 *
 * Runs two lock-stepped `ShelEngine` Web Workers (Model A vs Model B) side by side,
 * displaying synchronized 2D WebGL2 colormaps (A, B, and Δ = A − B), quantitative
 * L2/L∞/bias error cards, custom Model B parameter overrides, and overlaid uPlot
 * energy/error telemetry drift charts.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  AlertTriangle,
  Columns3,
  CopyPlus,
  Download,
  FileJson,
  GitCompareArrows,
  Lock,
  Pause,
  Play,
  RotateCcw,
  SlidersHorizontal,
  StepForward,
  Unlock,
  Zap,
} from 'lucide-react';
import {
  createDefaultSide,
  type AdvectionScheme,
  type BoundaryKind,
  type FieldKey,
  type IntegratorKind,
  type ScenarioConfig,
} from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { createSimWorkerClient } from '../../worker/wasmWorkerClient';
import {
  FIELD_DESCRIPTORS,
  formatScientific,
  formatSimTime,
} from '../telemetry/fieldMetadata';
import {
  createDualWorkerController,
  type DualControllerState,
  type DualWorkerController,
} from './dualWorkerController';
import {
  BUILT_IN_DUEL_PRESETS,
  cloneScenarioConfig,
  createCustomDuelFromScenario,
  mergeScenarioPatch,
  summarizeScenarioDiff,
  type TwinDuelPreset,
} from './duelPresets';
import { TwinDiffCanvasGrid } from './TwinDiffCanvasGrid';
import { TwinTelemetryChart } from './TwinTelemetryChart';
import { CpuVsWebGpuDuelPanel } from './CpuVsWebGpuDuelPanel';
import {
  buildTwinDiffMetadataJson,
  buildTwinDiffPaperCsv,
  triggerBlobDownload,
} from '../telemetry/paperExport';

const TWIN_FIELD_OPTIONS: FieldKey[] = [
  'eta',
  'speed',
  'u_t',
  'v_t',
  'curl_t',
  'pv_t',
  'okubo_weiss',
  'tracer',
  'H',
  'salt_surf_3d',
  'temp_surf_3d',
  'rho_prime_3d',
];

const INTEGRATOR_OPTIONS: Array<{ value: IntegratorKind; label: string }> = [
  { value: 'leapfrog_asselin', label: 'Leapfrog + Robert–Asselin' },
  { value: 'rk2_heun', label: 'RK2 / Heun' },
  { value: 'fv_hll', label: 'Finite-Volume HLL' },
  { value: 'fv_rusanov', label: 'Finite-Volume Rusanov' },
];

const ADVECTION_OPTIONS: Array<{ value: AdvectionScheme; label: string }> = [
  { value: 'centered_flux_matlab', label: 'Centered Flux (2nd-order)' },
  { value: 'upwind_first', label: '1st-Order Upwind' },
];

const BOUNDARY_OPTIONS: Array<{ value: BoundaryKind; label: string }> = [
  { value: 'flather', label: '4× Flather Open' },
  { value: 'radiative', label: '4× Sommerfeld Radiative' },
  { value: 'closed_noslip', label: '4× Closed No-Slip' },
  { value: 'closed_freeslip', label: '4× Closed Free-Slip' },
  { value: 'periodic', label: '4× Periodic' },
];

const STEP_BATCH_OPTIONS = [1, 2, 4, 8, 16];

export function TwinDiffWorkspace() {
  const { scenario: activeBuilderScenario, engineBackend } = useLabStore();

  const [selectedPresetId, setSelectedPresetId] = useState<string>(BUILT_IN_DUEL_PRESETS[0].id);
  const [activeDuel, setActiveDuel] = useState<TwinDuelPreset>(() => BUILT_IN_DUEL_PRESETS[0]);
  const [scenarioA, setScenarioA] = useState<ScenarioConfig>(() =>
    cloneScenarioConfig(BUILT_IN_DUEL_PRESETS[0].scenarioA),
  );
  const [scenarioB, setScenarioB] = useState<ScenarioConfig>(() =>
    cloneScenarioConfig(BUILT_IN_DUEL_PRESETS[0].scenarioB),
  );

  const [primaryField, setPrimaryField] = useState<FieldKey>(
    BUILT_IN_DUEL_PRESETS[0].recommendedField,
  );
  const [scaleLock, setScaleLock] = useState<boolean>(true);
  const [stepsPerBatch, setStepsPerBatch] = useState<number>(4);
  const [showCustomBEditor, setShowCustomBEditor] = useState<boolean>(false);

  // Draft overrides for Model B editor
  const [draftIntegratorB, setDraftIntegratorB] = useState<IntegratorKind>(
    scenarioB.time.integrator,
  );
  const [draftAsselinB, setDraftAsselinB] = useState<number>(scenarioB.time.asselinNu);
  const [draftAdvectionB, setDraftAdvectionB] = useState<AdvectionScheme>(
    scenarioB.physics.advection.scheme,
  );
  const [draftViscosityNuB, setDraftViscosityNuB] = useState<number>(
    scenarioB.physics.viscosity.nu,
  );
  const [draftCoriolisEnabledB, setDraftCoriolisEnabledB] = useState<boolean>(
    scenarioB.physics.coriolis.enabled,
  );
  const [draftCoriolisF0B, setDraftCoriolisF0B] = useState<number>(
    scenarioB.physics.coriolis.f0,
  );
  const [draftBoundaryB, setDraftBoundaryB] = useState<BoundaryKind>(
    scenarioB.boundaryConditions.sides.north.kind,
  );

  const controllerRef = useRef<DualWorkerController | null>(null);
  const [dualState, setDualState] = useState<DualControllerState>({
    status: 'idle',
    readyA: false,
    readyB: false,
    latest: null,
    history: [],
    primaryField: BUILT_IN_DUEL_PRESETS[0].recommendedField,
    stepsPerBatch: 4,
  });

  // Sync draft editor controls whenever scenarioB changes from preset switch
  const syncDraftFromScenarioB = useCallback((scB: ScenarioConfig) => {
    setDraftIntegratorB(scB.time.integrator);
    setDraftAsselinB(scB.time.asselinNu);
    setDraftAdvectionB(scB.physics.advection.scheme);
    setDraftViscosityNuB(scB.physics.viscosity.nu);
    setDraftCoriolisEnabledB(scB.physics.coriolis.enabled);
    setDraftCoriolisF0B(scB.physics.coriolis.f0);
    setDraftBoundaryB(scB.boundaryConditions.sides.north.kind);
  }, []);

  // Create & dispose the DualWorkerController whenever engineBackend changes
  useEffect(() => {
    const ctrl = createDualWorkerController({
      createClient: () => createSimWorkerClient(engineBackend),
      stepsPerBatch,
      targetFps: 30,
      primaryField,
    });
    controllerRef.current = ctrl;

    const unsub = ctrl.subscribe((next) => {
      setDualState(next);
    });

    ctrl.init(scenarioA, scenarioB);

    return () => {
      unsub();
      ctrl.dispose();
      controllerRef.current = null;
    };
    // Re-create controller only when engineBackend changes; scenario updates call ctrl.init() below
    // eslint-disable-next-line react-hooks/exhaustive-deps
  }, [engineBackend]);

  // Re-initialize workers when scenarioA or scenarioB changes
  const isFirstMountRef = useRef(true);
  useEffect(() => {
    if (isFirstMountRef.current) {
      isFirstMountRef.current = false;
      return;
    }
    controllerRef.current?.init(scenarioA, scenarioB);
  }, [scenarioA, scenarioB]);

  const handleSelectPreset = useCallback(
    (preset: TwinDuelPreset) => {
      const nextA = cloneScenarioConfig(preset.scenarioA);
      const nextB = cloneScenarioConfig(preset.scenarioB);
      setSelectedPresetId(preset.id);
      setActiveDuel(preset);
      setScenarioA(nextA);
      setScenarioB(nextB);
      setPrimaryField(preset.recommendedField);
      controllerRef.current?.setPrimaryField(preset.recommendedField);
      syncDraftFromScenarioB(nextB);
    },
    [syncDraftFromScenarioB],
  );

  const handleCloneActiveScenario = useCallback(() => {
    const custom = createCustomDuelFromScenario(activeBuilderScenario, {
      physics: {
        ...activeBuilderScenario.physics,
        coriolis: {
          ...activeBuilderScenario.physics.coriolis,
          enabled: !activeBuilderScenario.physics.coriolis.enabled,
          f0: activeBuilderScenario.physics.coriolis.enabled ? 0 : 1e-4,
        },
      },
    });
    setSelectedPresetId(custom.id);
    setActiveDuel(custom);
    setScenarioA(custom.scenarioA);
    setScenarioB(custom.scenarioB);
    setPrimaryField('eta');
    controllerRef.current?.setPrimaryField('eta');
    syncDraftFromScenarioB(custom.scenarioB);
    setShowCustomBEditor(true);
  }, [activeBuilderScenario, syncDraftFromScenarioB]);

  const handleApplyCustomBOverrides = useCallback(() => {
    const nextB = mergeScenarioPatch(scenarioB, {
      time: {
        ...scenarioB.time,
        integrator: draftIntegratorB,
        asselinNu: draftAsselinB,
      },
      physics: {
        ...scenarioB.physics,
        advection: {
          ...scenarioB.physics.advection,
          scheme: draftAdvectionB,
        },
        viscosity: {
          ...scenarioB.physics.viscosity,
          enabled: draftViscosityNuB > 0,
          nu: Math.max(0, draftViscosityNuB),
        },
        coriolis: {
          ...scenarioB.physics.coriolis,
          enabled: draftCoriolisEnabledB,
          f0: draftCoriolisEnabledB ? draftCoriolisF0B : 0,
        },
      },
      boundaryConditions: {
        ...scenarioB.boundaryConditions,
        sides: {
          north: createDefaultSide(draftBoundaryB),
          south: createDefaultSide(draftBoundaryB),
          east: createDefaultSide(draftBoundaryB),
          west: createDefaultSide(draftBoundaryB),
        },
      },
    });

    setScenarioB(nextB);
    setActiveDuel((prev) => ({
      ...prev,
      labelB: 'Model B (Custom)',
    }));
  }, [
    scenarioB,
    draftIntegratorB,
    draftAsselinB,
    draftAdvectionB,
    draftViscosityNuB,
    draftCoriolisEnabledB,
    draftCoriolisF0B,
    draftBoundaryB,
  ]);

  const handleFieldChange = useCallback((next: FieldKey) => {
    setPrimaryField(next);
    controllerRef.current?.setPrimaryField(next);
  }, []);

  const handleStepsPerBatchChange = useCallback((next: number) => {
    setStepsPerBatch(next);
    controllerRef.current?.setStepsPerBatch(next);
  }, []);

  const handlePlayPause = useCallback(() => {
    const ctrl = controllerRef.current;
    if (!ctrl) return;
    if (dualState.status === 'running') {
      ctrl.pause();
    } else {
      ctrl.play();
    }
  }, [dualState.status]);

  const handleStep = useCallback(() => {
    controllerRef.current?.stepOnce(stepsPerBatch);
  }, [stepsPerBatch]);

  const handleReset = useCallback(() => {
    controllerRef.current?.init(scenarioA, scenarioB);
  }, [scenarioA, scenarioB]);

  const diffEntries = useMemo(
    () => summarizeScenarioDiff(scenarioA, scenarioB),
    [scenarioA, scenarioB],
  );

  const descriptor = FIELD_DESCRIPTORS[primaryField] ?? FIELD_DESCRIPTORS.eta;
  const latest = dualState.latest;
  const metrics = latest?.metrics ?? null;
  const deltaTE =
    latest ? latest.frameA.telemetry.totalEnergy - latest.frameB.telemetry.totalEnergy : 0;
  const isRunning = dualState.status === 'running';
  const isReady = dualState.readyA && dualState.readyB;

  return (
    <div
      data-testid="twin-diff-workspace"
      className="flex flex-col gap-4 p-4 max-w-[1680px] mx-auto text-slate-100"
    >
      {/* Workspace Header & Curated Duel Selector */}
      <div className="rounded-xl border border-slate-800 bg-slate-900/80 p-4 flex flex-col gap-3 shadow-lg">
        <div className="flex flex-wrap items-start justify-between gap-3">
          <div className="min-w-0">
            <div className="flex items-center gap-2">
              <Columns3 className="w-4 h-4 text-cyan-400 shrink-0" />
              <h2 className="text-sm font-bold tracking-tight text-slate-100">
                Twin-Engine Split-Screen A/B Diff Lab
              </h2>
              <span className="px-2 py-0.5 rounded-full text-[10px] font-mono uppercase bg-cyan-500/15 text-cyan-300 border border-cyan-500/30">
                {engineBackend === 'wasm' ? '2× Rust WASM' : '2× Mock Engine'}
              </span>
              {latest && (
                <span
                  data-testid="twin-lockstep-badge"
                  className="px-2 py-0.5 rounded-full text-[10px] font-mono bg-emerald-500/15 text-emerald-300 border border-emerald-500/30"
                >
                  Lock-Step: A={latest.stepA} · B={latest.stepB} · t={formatSimTime(latest.time)}
                </span>
              )}
            </div>
            <p className="text-xs text-slate-400 mt-1">{activeDuel.pedagogicalGoal}</p>
          </div>

          <div className="flex flex-wrap items-center gap-2">
            <button
              type="button"
              onClick={handleCloneActiveScenario}
              className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg text-xs font-medium bg-slate-800 hover:bg-slate-700 text-slate-200 border border-slate-700 transition-colors"
              title="Clone your current Model Builder ScenarioConfig into Model A & Model B"
            >
              <CopyPlus className="w-3.5 h-3.5 text-cyan-400" />
              Clone Builder Scenario
            </button>
            <button
              type="button"
              onClick={() => setShowCustomBEditor((v) => !v)}
              className={`inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg text-xs font-medium border transition-colors ${
                showCustomBEditor
                  ? 'bg-amber-500/15 border-amber-500/40 text-amber-200'
                  : 'bg-slate-800 hover:bg-slate-700 text-slate-200 border-slate-700'
              }`}
            >
              <SlidersHorizontal className="w-3.5 h-3.5" />
              Model B Overrides
            </button>
          </div>
        </div>

        {/* 6 Curated Pedagogical Duel Pills + Embedded CPU vs. WebGPU Duel */}
        <div className="grid grid-cols-2 md:grid-cols-4 xl:grid-cols-7 gap-2">
          {BUILT_IN_DUEL_PRESETS.map((preset) => {
            const active = selectedPresetId === preset.id;
            return (
              <button
                key={preset.id}
                type="button"
                onClick={() => handleSelectPreset(preset)}
                className={`text-left px-3 py-2 rounded-lg border transition-all ${
                  active
                    ? 'bg-cyan-500/15 border-cyan-400/60 text-cyan-100 shadow-sm shadow-cyan-500/10'
                    : 'bg-slate-950/60 border-slate-800 text-slate-300 hover:border-slate-700 hover:bg-slate-900'
                }`}
              >
                <div className="text-[11px] font-semibold truncate">{preset.shortTitle}</div>
                <div className="text-[10px] text-slate-400 truncate mt-0.5">
                  {preset.labelA} vs {preset.labelB}
                </div>
              </button>
            );
          })}
          <button
            type="button"
            data-testid="twin-cpu-vs-webgpu-btn"
            onClick={() => {
              controllerRef.current?.pause();
              setSelectedPresetId('cpu-vs-webgpu');
            }}
            className={`text-left px-3 py-2 rounded-lg border transition-all ${
              selectedPresetId === 'cpu-vs-webgpu'
                ? 'bg-emerald-500/20 border-emerald-400/70 text-emerald-100 shadow-sm shadow-emerald-500/10'
                : 'bg-slate-950/60 border-emerald-500/30 text-emerald-200 hover:border-emerald-400/60 hover:bg-emerald-950/30'
            }`}
          >
            <div className="flex items-center gap-1 text-[11px] font-semibold truncate">
              <Zap className="w-3 h-3 text-emerald-400 shrink-0" />
              CPU vs. WebGPU
            </div>
            <div className="text-[10px] text-slate-400 truncate mt-0.5">
              WASM f64 vs GPU f32
            </div>
          </button>
        </div>

        {/* Active Parameter Diff Chips + Watch-For Callout */}
        <div className="flex flex-wrap items-center justify-between gap-2 pt-1 border-t border-slate-800/80 text-[11px]">
          <div className="flex flex-wrap items-center gap-1.5">
            <span className="inline-flex items-center gap-1 text-slate-400 font-medium mr-1">
              <GitCompareArrows className="w-3.5 h-3.5 text-violet-400" />
              Active Diff:
            </span>
            {diffEntries.length === 0 ? (
              <span className="px-2 py-0.5 rounded bg-slate-800 text-slate-300 font-mono text-[10px]">
                Identical A & B (Zero-Diff Baseline)
              </span>
            ) : (
              diffEntries.map((d) => (
                <span
                  key={d.key}
                  className="inline-flex items-center gap-1 px-2 py-0.5 rounded bg-slate-950 border border-slate-800 font-mono text-[10px]"
                >
                  <span className="text-slate-400">{d.label}:</span>
                  <span className="text-cyan-300">{d.valueA}</span>
                  <span className="text-slate-500">→</span>
                  <span className="text-amber-300">{d.valueB}</span>
                </span>
              ))
            )}
          </div>
          <span className="text-slate-400 italic">{activeDuel.watchFor}</span>
        </div>
      </div>

      {/* Collapsible Custom Model B Parameter Override Drawer */}
      {selectedPresetId === 'cpu-vs-webgpu' ? (
        <CpuVsWebGpuDuelPanel />
      ) : (
        <>
          {showCustomBEditor && (
        <div className="rounded-xl border border-amber-500/30 bg-slate-900/85 p-4 flex flex-col gap-3">
          <div className="flex items-center justify-between gap-2">
            <div>
              <h3 className="text-xs font-semibold text-amber-200">
                Custom Model B Parameter Overrides (Relative to Model A)
              </h3>
              <p className="text-[11px] text-slate-400">
                Modify any algorithm, boundary, or physical switch on Model B and apply to restart lock-step from t = 0.
              </p>
            </div>
            <button
              type="button"
              onClick={handleApplyCustomBOverrides}
              className="px-3 py-1.5 rounded-lg text-xs font-semibold bg-amber-500 hover:bg-amber-400 text-slate-950 transition-colors"
            >
              Apply & Reset Duel
            </button>
          </div>

          <div className="grid grid-cols-1 sm:grid-cols-2 lg:grid-cols-4 gap-3 text-xs">
            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Integrator</span>
              <select
                value={draftIntegratorB}
                onChange={(e) => setDraftIntegratorB(e.target.value as IntegratorKind)}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs"
              >
                {INTEGRATOR_OPTIONS.map((opt) => (
                  <option key={opt.value} value={opt.value}>
                    {opt.label}
                  </option>
                ))}
              </select>
            </label>

            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Asselin Filter ν</span>
              <input
                type="number"
                step="0.01"
                min="0"
                max="0.5"
                value={draftAsselinB}
                onChange={(e) => setDraftAsselinB(Number(e.target.value))}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs font-mono"
              />
            </label>

            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Advection Scheme</span>
              <select
                value={draftAdvectionB}
                onChange={(e) => setDraftAdvectionB(e.target.value as AdvectionScheme)}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs"
              >
                {ADVECTION_OPTIONS.map((opt) => (
                  <option key={opt.value} value={opt.value}>
                    {opt.label}
                  </option>
                ))}
              </select>
            </label>

            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Viscosity ν [m²/s]</span>
              <input
                type="number"
                step="50"
                min="0"
                max="50000"
                value={draftViscosityNuB}
                onChange={(e) => setDraftViscosityNuB(Number(e.target.value))}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs font-mono"
              />
            </label>

            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Boundary Condition (All 4 Sides)</span>
              <select
                value={draftBoundaryB}
                onChange={(e) => setDraftBoundaryB(e.target.value as BoundaryKind)}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs"
              >
                {BOUNDARY_OPTIONS.map((opt) => (
                  <option key={opt.value} value={opt.value}>
                    {opt.label}
                  </option>
                ))}
              </select>
            </label>

            <label className="flex flex-col gap-1">
              <span className="text-slate-400 text-[11px]">B Coriolis f₀ [s⁻¹]</span>
              <input
                type="number"
                step="1e-5"
                value={draftCoriolisF0B}
                disabled={!draftCoriolisEnabledB}
                onChange={(e) => setDraftCoriolisF0B(Number(e.target.value))}
                className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1.5 text-slate-100 text-xs font-mono disabled:opacity-40"
              />
            </label>

            <label className="flex items-center gap-2 pt-4 cursor-pointer">
              <input
                type="checkbox"
                checked={draftCoriolisEnabledB}
                onChange={(e) => setDraftCoriolisEnabledB(e.target.checked)}
                className="rounded border-slate-600 bg-slate-950 text-cyan-500"
              />
              <span className="text-xs text-slate-200">Enable Coriolis on Model B</span>
            </label>
          </div>
        </div>
      )}

      {/* Playback & Visualization Control Bar */}
      <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5 flex flex-wrap items-center justify-between gap-3">
        <div className="flex flex-wrap items-center gap-2">
          <button
            type="button"
            disabled={!isReady || dualState.status === 'unstable' || dualState.status === 'error'}
            onClick={handlePlayPause}
            className={`inline-flex items-center gap-1.5 px-3.5 py-1.5 rounded-lg text-xs font-semibold transition-colors disabled:opacity-40 ${
              isRunning
                ? 'bg-amber-500 hover:bg-amber-400 text-slate-950'
                : 'bg-cyan-500 hover:bg-cyan-400 text-slate-950'
            }`}
          >
            {isRunning ? <Pause className="w-3.5 h-3.5" /> : <Play className="w-3.5 h-3.5" />}
            {isRunning ? 'Pause' : 'Run Lock-Step'}
          </button>

          <button
            type="button"
            disabled={!isReady || isRunning}
            onClick={handleStep}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg text-xs font-medium bg-slate-800 hover:bg-slate-700 text-slate-200 border border-slate-700 disabled:opacity-40 transition-colors"
          >
            <StepForward className="w-3.5 h-3.5" />
            Step +{stepsPerBatch}
          </button>

          <button
            type="button"
            onClick={handleReset}
            className="inline-flex items-center gap-1.5 px-3 py-1.5 rounded-lg text-xs font-medium bg-slate-800 hover:bg-slate-700 text-slate-200 border border-slate-700 transition-colors"
          >
            <RotateCcw className="w-3.5 h-3.5" />
            Reset t=0
          </button>

          <label className="inline-flex items-center gap-1.5 text-xs text-slate-400 ml-1">
            <span>Steps/Batch:</span>
            <select
              value={stepsPerBatch}
              onChange={(e) => handleStepsPerBatchChange(Number(e.target.value))}
              className="rounded-md bg-slate-950 border border-slate-700 px-2 py-1 text-xs font-mono text-slate-100"
            >
              {STEP_BATCH_OPTIONS.map((n) => (
                <option key={n} value={n}>
                  {n}
                </option>
              ))}
            </select>
          </label>
        </div>

        <div className="flex flex-wrap items-center gap-2">
          <label className="inline-flex items-center gap-1.5 text-xs text-slate-400">
            <span>Field:</span>
            <select
              value={primaryField}
              onChange={(e) => handleFieldChange(e.target.value as FieldKey)}
              className="rounded-md bg-slate-950 border border-slate-700 px-2.5 py-1 text-xs text-slate-100"
            >
              {TWIN_FIELD_OPTIONS.map((key) => {
                const desc = FIELD_DESCRIPTORS[key];
                return (
                  <option key={key} value={key}>
                    {desc.label}
                  </option>
                );
              })}
            </select>
          </label>

          <button
            type="button"
            onClick={() => setScaleLock((v) => !v)}
            className={`inline-flex items-center gap-1.5 px-2.5 py-1.5 rounded-lg text-xs font-medium border transition-colors ${
              scaleLock
                ? 'bg-cyan-500/15 border-cyan-500/40 text-cyan-200'
                : 'bg-slate-800 border-slate-700 text-slate-300'
            }`}
          >
            {scaleLock ? <Lock className="w-3.5 h-3.5" /> : <Unlock className="w-3.5 h-3.5" />}
            Scale-Lock
          </button>

          <button
            type="button"
            disabled={dualState.history.length === 0}
            onClick={() => {
              const csv = buildTwinDiffPaperCsv(dualState.history);
              triggerBlobDownload(csv, `shel-twindiff-${activeDuel.id}.csv`, 'text/csv;charset=utf-8');
            }}
            title="Export lock-step A/B time series (L2, ΔTE, ΔRPE, APE, M_num, ms/step) as publication CSV"
            className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg text-xs font-medium border border-emerald-500/40 bg-emerald-950/30 text-emerald-200 hover:bg-emerald-500/20 disabled:opacity-40 transition-colors"
          >
            <Download className="w-3.5 h-3.5" />
            Paper CSV
          </button>

          <button
            type="button"
            disabled={!latest}
            onClick={() => {
              const json = buildTwinDiffMetadataJson(
                activeDuel,
                primaryField,
                latest,
                dualState.history.length,
              );
              triggerBlobDownload(
                json,
                `shel-twindiff-${activeDuel.id}.json`,
                'application/json;charset=utf-8',
              );
            }}
            title="Export exact reproducible Scenario A/B JSON + latest summary metrics"
            className="inline-flex items-center gap-1 px-2.5 py-1.5 rounded-lg text-xs font-medium border border-slate-700 bg-slate-800 text-slate-200 hover:border-cyan-500/50 hover:text-cyan-200 disabled:opacity-40 transition-colors"
          >
            <FileJson className="w-3.5 h-3.5" />
            JSON
          </button>
        </div>
      </div>

      {/* Instability / Error Alert Banner */}
      {(dualState.status === 'unstable' || dualState.status === 'error') && (
        <div className="rounded-lg border border-rose-500/40 bg-rose-950/50 px-3.5 py-2.5 flex items-center gap-2.5 text-xs text-rose-200">
          <AlertTriangle className="w-4 h-4 text-rose-400 shrink-0" />
          <span>{dualState.errorMessage ?? 'One of the twin workers encountered an error or CFL instability.'}</span>
        </div>
      )}

      {/* Quantitative Error Metrics Strip */}
      <div className="grid grid-cols-2 lg:grid-cols-5 gap-2.5">
        <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5">
          <div className="text-[10px] uppercase tracking-wider text-slate-400">
            L₂ Absolute (RMS)
          </div>
          <div className="text-sm font-mono font-semibold text-violet-300 mt-0.5">
            {metrics ? `${formatScientific(metrics.l2Abs, 3)} ${descriptor.units}` : '—'}
          </div>
        </div>

        <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5">
          <div className="text-[10px] uppercase tracking-wider text-slate-400">
            L₂ Relative Error
          </div>
          <div className="text-sm font-mono font-semibold text-fuchsia-300 mt-0.5">
            {metrics ? `${(metrics.l2Rel * 100).toFixed(2)}%` : '—'}
          </div>
        </div>

        <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5">
          <div className="text-[10px] uppercase tracking-wider text-slate-400">
            L∞ Peak |A − B|
          </div>
          <div className="text-sm font-mono font-semibold text-rose-300 mt-0.5">
            {metrics ? `${formatScientific(metrics.lInf, 3)} ${descriptor.units}` : '—'}
          </div>
        </div>

        <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5">
          <div className="text-[10px] uppercase tracking-wider text-slate-400">
            Signed Bias (A − B)
          </div>
          <div className="text-sm font-mono font-semibold text-cyan-300 mt-0.5">
            {metrics
              ? `${metrics.signedBias >= 0 ? '+' : ''}${formatScientific(metrics.signedBias, 3)} ${descriptor.units}`
              : '—'}
          </div>
        </div>

        <div className="rounded-xl border border-slate-800 bg-slate-900/75 px-3 py-2.5 col-span-2 lg:col-span-1">
          <div className="text-[10px] uppercase tracking-wider text-slate-400">
            Energy ΔTE (A − B)
          </div>
          <div className="text-sm font-mono font-semibold text-amber-300 mt-0.5">
            {latest
              ? `${deltaTE >= 0 ? '+' : ''}${formatScientific(deltaTE, 3)} J`
              : '—'}
          </div>
        </div>
      </div>

      {/* 3D Baroclinic Energetics, Spurious Mixing (ΔRPE) & Precision Speedup Strip */}
      {latest?.frameA.hydro3dTelemetry && latest?.frameB.hydro3dTelemetry && (() => {
        const hA = latest.frameA.hydro3dTelemetry;
        const hB = latest.frameB.hydro3dTelemetry;
        const drpeA = hA.deltaRpeJ ?? 0;
        const drpeB = hB.deltaRpeJ ?? 0;
        const mNumA = hA.rpeMixingRateW ?? 0;
        const mNumB = hB.rpeMixingRateW ?? 0;
        const apeA = hA.apeJ ?? 0;
        const apeB = hB.apeJ ?? 0;
        const bcKeA = hA.baroclinicKeJ ?? 0;
        const bcKeB = hB.baroclinicKeJ ?? 0;
        const msA = latest.frameA.stepMs ?? 0;
        const msB = latest.frameB.stepMs ?? 0;
        const speedup = msA > 1e-3 && msB > 1e-3 ? msB / msA : null;
        return (
          <div
            data-testid="twin-3d-baroclinic-metrics"
            className="grid grid-cols-2 lg:grid-cols-5 gap-2.5"
          >
            <div className="rounded-xl border border-emerald-500/30 bg-emerald-950/20 px-3 py-2">
              <div className="text-[10px] uppercase tracking-wider text-emerald-300/80">
                3D Mixing ΔRPE (A / B)
              </div>
              <div className="text-xs font-mono font-semibold text-emerald-200 mt-0.5">
                {formatScientific(drpeA, 2)} / {formatScientific(drpeB, 2)} J
              </div>
            </div>
            <div className="rounded-xl border border-emerald-500/30 bg-emerald-950/20 px-3 py-2">
              <div className="text-[10px] uppercase tracking-wider text-emerald-300/80">
                Mixing Power M_num (A / B)
              </div>
              <div className="text-xs font-mono font-semibold text-teal-200 mt-0.5">
                {formatScientific(mNumA, 2)} / {formatScientific(mNumB, 2)} W
              </div>
            </div>
            <div className="rounded-xl border border-cyan-500/30 bg-cyan-950/20 px-3 py-2">
              <div className="text-[10px] uppercase tracking-wider text-cyan-300/80">
                3D APE (A / B)
              </div>
              <div className="text-xs font-mono font-semibold text-cyan-200 mt-0.5">
                {formatScientific(apeA, 2)} / {formatScientific(apeB, 2)} J
              </div>
            </div>
            <div className="rounded-xl border border-cyan-500/30 bg-cyan-950/20 px-3 py-2">
              <div className="text-[10px] uppercase tracking-wider text-cyan-300/80">
                Baroclinic KE (A / B)
              </div>
              <div className="text-xs font-mono font-semibold text-sky-200 mt-0.5">
                {formatScientific(bcKeA, 2)} / {formatScientific(bcKeB, 2)} J
              </div>
            </div>
            <div className="rounded-xl border border-amber-500/30 bg-amber-950/20 px-3 py-2 col-span-2 lg:col-span-1">
              <div className="text-[10px] uppercase tracking-wider text-amber-300/80">
                Step Speed (B / A)
              </div>
              <div className="text-xs font-mono font-semibold text-amber-200 mt-0.5">
                {speedup !== null
                  ? `${speedup.toFixed(2)}× (${msA.toFixed(1)} vs ${msB.toFixed(1)} ms)`
                  : '—'}
              </div>
            </div>
          </div>
        );
      })()}

      {/* Three-Panel Synchronized Viewport */}
      <TwinDiffCanvasGrid
        snapshot={latest}
        fieldKey={primaryField}
        labelA={activeDuel.labelA}
        labelB={activeDuel.labelB}
        scaleLock={scaleLock}
        onToggleScaleLock={() => setScaleLock((v) => !v)}
      />

          {/* Overlaid Energy & Error Growth Telemetry Charts */}
          <TwinTelemetryChart
            history={dualState.history}
            labelA={activeDuel.labelA}
            labelB={activeDuel.labelB}
            fieldShortLabel={descriptor.shortLabel}
            fieldUnits={descriptor.units}
          />
        </>
      )}
    </div>
  );
}
