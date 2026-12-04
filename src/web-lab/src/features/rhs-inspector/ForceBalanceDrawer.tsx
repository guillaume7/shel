/**
 * Live Step-by-Step Momentum RHS Force-Balance Drawer (Stream A4).
 *
 * Provides:
 * - Pure `classifyForceRegime(...)` geophysical balance classifier.
 * - Live Force-Balance Capture toggle (dispatches `SET_RHS_ENABLED` / activates RHS fields).
 * - Quick-load buttons for all 14 RHS fields (`20..33`).
 * - Tug-of-War stacked horizontal bar chart for zonal (x) and meridional (y)
 *   accelerations in mm/s² (`10^-3 m/s²`), plus live regime badge.
 * - Integrated `WakeAndChannelDiagnosticsPanel` sub-view.
 */

import { useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  FIELD_ID_MAP,
  type FieldKey,
  type FrameEvent,
  type RhsFieldKey,
  type ScenarioConfig,
  type SimWorkerClient,
  type WorkerCommand,
} from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { WakeAndChannelDiagnosticsPanel } from './WakeAndChannelDiagnosticsPanel';
import {
  computeIslandForceCoefficients,
  computeSectionFluxBalance,
  computeStrouhalSpectrum,
  computeWakeBoxStats,
  HovmollerRingBuffer,
} from './wakeDiagnostics';

export interface CellForceBalanceSample {
  pgX: number;
  pgY: number;
  corX: number;
  corY: number;
  advX: number;
  advY: number;
  viscX: number;
  viscY: number;
  windX: number;
  windY: number;
  botX: number;
  botY: number;
  geostrophicResidual: number;
  rossbyLocal: number;
}

export type ForceRegimeId =
  | 'geostrophic'
  | 'ekman_wind_friction'
  | 'nonlinear_advective'
  | 'inertia_gravity_transient';

export interface ForceRegimeClassification {
  regime: ForceRegimeId;
  label: string;
  description: string;
  tone: 'emerald' | 'sky' | 'amber' | 'rose';
}

/**
 * Classify the dominant local momentum force balance regime at a cell or mooring probe.
 */
export function classifyForceRegime(sample: CellForceBalanceSample): ForceRegimeClassification {
  const magPg = Math.hypot(sample.pgX, sample.pgY);
  const magCor = Math.hypot(sample.corX, sample.corY);
  const magAdv = Math.hypot(sample.advX, sample.advY);
  const magVisc = Math.hypot(sample.viscX, sample.viscY);
  const magWind = Math.hypot(sample.windX, sample.windY);
  const magBot = Math.hypot(sample.botX, sample.botY);
  const totalMag = magPg + magCor + magAdv + magVisc + magWind + magBot;

  const windFrictionMag = magWind + magBot;
  if (
    totalMag > 1e-12 &&
    windFrictionMag > 1e-12 &&
    windFrictionMag >= 0.4 * totalMag &&
    windFrictionMag > magPg &&
    windFrictionMag >= magAdv
  ) {
    return {
      regime: 'ekman_wind_friction',
      label: 'Ekman / Wind–Friction Balance',
      description: 'Surface wind stress and bottom drag dominate the local momentum budget.',
      tone: 'sky',
    };
  }

  if (sample.rossbyLocal > 0.3 || (totalMag > 1e-12 && magAdv >= 0.35 * totalMag)) {
    return {
      regime: 'nonlinear_advective',
      label: 'Nonlinear Advective Regime',
      description: 'High local Rossby number (Ro > 0.3) or strong nonlinear momentum advection.',
      tone: 'amber',
    };
  }

  if (sample.geostrophicResidual < 0.15 && magPg + magCor > 1e-12) {
    return {
      regime: 'geostrophic',
      label: 'Geostrophic Balance',
      description: 'Pressure gradient and Coriolis accelerations nearly cancel (R_geo < 0.15).',
      tone: 'emerald',
    };
  }

  return {
    regime: 'inertia_gravity_transient',
    label: 'Inertia–Gravity Wave Transient',
    description: 'Ageostrophic pressure gradient imbalance driving propagating gravity waves.',
    tone: 'rose',
  };
}

export const ALL_RHS_FIELD_KEYS: RhsFieldKey[] = [
  'rhs_pg_x',
  'rhs_pg_y',
  'rhs_cor_x',
  'rhs_cor_y',
  'rhs_adv_x',
  'rhs_adv_y',
  'rhs_visc_x',
  'rhs_visc_y',
  'rhs_wind_x',
  'rhs_wind_y',
  'rhs_bot_x',
  'rhs_bot_y',
  'geostrophic_residual',
  'rossby_local',
];

interface RhsFieldButtonMeta {
  key: RhsFieldKey;
  shortLabel: string;
  id: number;
  colorClass: string;
}

export const RHS_FIELD_BUTTONS: RhsFieldButtonMeta[] = [
  { key: 'rhs_pg_x', shortLabel: 'PG x', id: FIELD_ID_MAP.rhs_pg_x, colorClass: 'border-rose-500/50 text-rose-300' },
  { key: 'rhs_pg_y', shortLabel: 'PG y', id: FIELD_ID_MAP.rhs_pg_y, colorClass: 'border-rose-500/50 text-rose-300' },
  { key: 'rhs_cor_x', shortLabel: 'Cor x', id: FIELD_ID_MAP.rhs_cor_x, colorClass: 'border-sky-500/50 text-sky-300' },
  { key: 'rhs_cor_y', shortLabel: 'Cor y', id: FIELD_ID_MAP.rhs_cor_y, colorClass: 'border-sky-500/50 text-sky-300' },
  { key: 'rhs_adv_x', shortLabel: 'Adv x', id: FIELD_ID_MAP.rhs_adv_x, colorClass: 'border-amber-500/50 text-amber-300' },
  { key: 'rhs_adv_y', shortLabel: 'Adv y', id: FIELD_ID_MAP.rhs_adv_y, colorClass: 'border-amber-500/50 text-amber-300' },
  { key: 'rhs_visc_x', shortLabel: 'Visc x', id: FIELD_ID_MAP.rhs_visc_x, colorClass: 'border-violet-500/50 text-violet-300' },
  { key: 'rhs_visc_y', shortLabel: 'Visc y', id: FIELD_ID_MAP.rhs_visc_y, colorClass: 'border-violet-500/50 text-violet-300' },
  { key: 'rhs_wind_x', shortLabel: 'Wind x', id: FIELD_ID_MAP.rhs_wind_x, colorClass: 'border-cyan-500/50 text-cyan-300' },
  { key: 'rhs_wind_y', shortLabel: 'Wind y', id: FIELD_ID_MAP.rhs_wind_y, colorClass: 'border-cyan-500/50 text-cyan-300' },
  { key: 'rhs_bot_x', shortLabel: 'Bot x', id: FIELD_ID_MAP.rhs_bot_x, colorClass: 'border-orange-500/50 text-orange-300' },
  { key: 'rhs_bot_y', shortLabel: 'Bot y', id: FIELD_ID_MAP.rhs_bot_y, colorClass: 'border-orange-500/50 text-orange-300' },
  {
    key: 'geostrophic_residual',
    shortLabel: 'R_geo',
    id: FIELD_ID_MAP.geostrophic_residual,
    colorClass: 'border-emerald-500/50 text-emerald-300',
  },
  {
    key: 'rossby_local',
    shortLabel: 'Ro_loc',
    id: FIELD_ID_MAP.rossby_local,
    colorClass: 'border-fuchsia-500/50 text-fuchsia-300',
  },
];

const FORCE_TERMS = [
  { key: 'pg', label: 'Pressure Grad', color: '#f43f5e' },
  { key: 'cor', label: 'Coriolis', color: '#38bdf8' },
  { key: 'adv', label: 'Advection', color: '#f59e0b' },
  { key: 'visc', label: 'Viscosity', color: '#a78bfa' },
  { key: 'wind', label: 'Wind', color: '#22d3ee' },
  { key: 'bot', label: 'Bottom Drag', color: '#fb923c' },
] as const;

const REGIME_TONE_CLASSES: Record<ForceRegimeClassification['tone'], string> = {
  emerald: 'border-emerald-500/50 bg-emerald-500/15 text-emerald-300',
  sky: 'border-sky-500/50 bg-sky-500/15 text-sky-300',
  amber: 'border-amber-500/50 bg-amber-500/15 text-amber-300',
  rose: 'border-rose-500/50 bg-rose-500/15 text-rose-300',
};

function TugOfWarBar({
  axisLabel,
  valuesMmS2,
}: {
  axisLabel: string;
  valuesMmS2: Array<{ key: string; label: string; color: string; value: number }>;
}) {
  const posSum = valuesMmS2.reduce((acc, item) => acc + (item.value > 0 ? item.value : 0), 0);
  const negSum = valuesMmS2.reduce((acc, item) => acc + (item.value < 0 ? -item.value : 0), 0);
  const maxSide = Math.max(posSum, negSum, 1e-9);
  const net = posSum - negSum;

  return (
    <div className="space-y-1">
      <div className="flex items-center justify-between font-mono text-[10px]">
        <span className="font-semibold text-slate-200">{axisLabel}</span>
        <span className="text-slate-400">net: {net >= 0 ? '+' : ''}{net.toFixed(3)} mm/s²</span>
      </div>
      <div className="relative flex h-4 w-full overflow-hidden rounded bg-slate-950/80 ring-1 ring-slate-800">
        {/* Negative half (left of center, growing leftward from 50%) */}
        <div className="flex h-full w-1/2 flex-row-reverse overflow-hidden">
          {valuesMmS2
            .filter((t) => t.value < 0)
            .map((t) => {
              const pct = (Math.abs(t.value) / maxSide) * 100;
              return (
                <div
                  key={t.key}
                  style={{ width: `${pct}%`, backgroundColor: t.color }}
                  title={`${t.label}: ${t.value.toFixed(4)} mm/s²`}
                  className="h-full transition-all duration-150"
                />
              );
            })}
        </div>
        {/* Zero centerline */}
        <div className="h-full w-px bg-slate-400/70" />
        {/* Positive half (right of center, growing rightward from 50%) */}
        <div className="flex h-full w-1/2 overflow-hidden">
          {valuesMmS2
            .filter((t) => t.value > 0)
            .map((t) => {
              const pct = (t.value / maxSide) * 100;
              return (
                <div
                  key={t.key}
                  style={{ width: `${pct}%`, backgroundColor: t.color }}
                  title={`${t.label}: +${t.value.toFixed(4)} mm/s²`}
                  className="h-full transition-all duration-150"
                />
              );
            })}
        </div>
      </div>
    </div>
  );
}

export interface ForceBalanceDrawerProps {
  /** Optional explicit scenario override (falls back to useLabStore). */
  scenarioOverride?: ScenarioConfig;
  /** Optional explicit workerClient override (falls back to useLabStore). */
  workerClientOverride?: SimWorkerClient;
  /** Optional callback when user clicks a quick-load RHS field button. */
  onSelectField?: (field: FieldKey) => void;
  /** Optional pre-populated sample for unit tests / storybook rendering. */
  sampleOverride?: CellForceBalanceSample;
}

export function ForceBalanceDrawer({
  scenarioOverride,
  workerClientOverride,
  onSelectField,
  sampleOverride,
}: ForceBalanceDrawerProps = {}) {
  const store = useOptionalLabStore();
  const scenario = scenarioOverride ?? store?.scenario;
  const workerClient = workerClientOverride ?? store?.workerClient;

  const nx = scenario?.grid.nx ?? 64;
  const ny = scenario?.grid.ny ?? 64;
  const dx = scenario?.grid.dx ?? 2000;
  const dy = scenario?.grid.dy ?? 2000;

  const [enabled, setEnabled] = useState<boolean>(Boolean(scenario?.rhsDiagnostics?.enabled));
  const [subTab, setSubTab] = useState<'balance' | 'wake'>('balance');
  const [cellIx, setCellIx] = useState<number>(() => Math.floor(nx / 2));
  const [cellIy, setCellIy] = useState<number>(() => Math.floor(ny / 2));
  const [transectRow, setTransectRow] = useState<number>(() => Math.floor(ny / 2));
  const [selectedRhsField, setSelectedRhsField] = useState<RhsFieldKey>('geostrophic_residual');
  const [latestFrame, setLatestFrame] = useState<FrameEvent | null>(null);
  const [staticMask, setStaticMask] = useState<Uint8Array | null>(null);

  const probeHistoryRef = useRef<number[]>([]);
  const probeTimesRef = useRef<number[]>([]);
  const hovmollerRef = useRef<HovmollerRingBuffer>(new HovmollerRingBuffer(96));

  useEffect(() => {
    setCellIx((prev) => Math.min(prev, Math.max(0, nx - 1)));
    setCellIy((prev) => Math.min(prev, Math.max(0, ny - 1)));
    setTransectRow((prev) => Math.min(prev, Math.max(0, ny - 1)));
  }, [nx, ny]);

  // Subscribe to worker READY & FRAME events for live RHS & wake telemetry
  useEffect(() => {
    if (!workerClient) return;
    return workerClient.subscribe((ev) => {
      if (ev.type === 'READY') {
        setStaticMask(ev.staticMask);
        probeHistoryRef.current = [];
        probeTimesRef.current = [];
        hovmollerRef.current.clear();
      } else if (ev.type === 'FRAME') {
        setLatestFrame(ev);
        const probeValues = Object.values(ev.probeSamples);
        const vSample =
          probeValues.length > 0
            ? probeValues[0].v
            : (ev.fields.v_t?.[cellIy * nx + cellIx] ?? 0);
        probeHistoryRef.current.push(vSample);
        probeTimesRef.current.push(ev.time);
        if (probeHistoryRef.current.length > 256) {
          probeHistoryRef.current.shift();
          probeTimesRef.current.shift();
        }
        const hovField = ev.fields.curl_t ?? ev.fields.eta;
        if (hovField) {
          hovmollerRef.current.push(ev.time, hovField, nx, ny, transectRow);
        }
      }
    });
  }, [workerClient, nx, ny, cellIx, cellIy, transectRow]);

  const handleToggleCapture = useCallback(
    (next: boolean) => {
      setEnabled(next);
      if (workerClient) {
        // Dispatch CONTRACTS_V2 SET_RHS_ENABLED if client supports raw command posting
        const maybePost = (
          workerClient as unknown as { postCommand?: (cmd: WorkerCommand) => void }
        ).postCommand;
        if (typeof maybePost === 'function') {
          maybePost({ type: 'SET_RHS_ENABLED', enabled: next });
        }
        if (next) {
          workerClient.setActiveFields([
            'eta',
            'u_t',
            'v_t',
            'curl_t',
            'okubo_weiss',
            ...ALL_RHS_FIELD_KEYS,
          ]);
        }
      }
      if (store && scenario) {
        store.setScenario({
          ...scenario,
          rhsDiagnostics: {
            ...scenario.rhsDiagnostics,
            enabled: next,
          },
        });
      }
    },
    [workerClient, store, scenario],
  );

  const handleQuickLoadField = useCallback(
    (field: RhsFieldKey) => {
      setSelectedRhsField(field);
      if (!enabled) {
        handleToggleCapture(true);
      }
      onSelectField?.(field);
    },
    [enabled, handleToggleCapture, onSelectField],
  );

  const cellSample = useMemo<CellForceBalanceSample>(() => {
    if (sampleOverride) return sampleOverride;
    const idx = Math.max(0, Math.min(nx * ny - 1, cellIy * nx + cellIx));
    const f = latestFrame?.fields;
    return {
      pgX: f?.rhs_pg_x?.[idx] ?? 0,
      pgY: f?.rhs_pg_y?.[idx] ?? 0,
      corX: f?.rhs_cor_x?.[idx] ?? 0,
      corY: f?.rhs_cor_y?.[idx] ?? 0,
      advX: f?.rhs_adv_x?.[idx] ?? 0,
      advY: f?.rhs_adv_y?.[idx] ?? 0,
      viscX: f?.rhs_visc_x?.[idx] ?? 0,
      viscY: f?.rhs_visc_y?.[idx] ?? 0,
      windX: f?.rhs_wind_x?.[idx] ?? 0,
      windY: f?.rhs_wind_y?.[idx] ?? 0,
      botX: f?.rhs_bot_x?.[idx] ?? 0,
      botY: f?.rhs_bot_y?.[idx] ?? 0,
      geostrophicResidual: f?.geostrophic_residual?.[idx] ?? 0,
      rossbyLocal: f?.rossby_local?.[idx] ?? 0,
    };
  }, [sampleOverride, latestFrame, nx, ny, cellIx, cellIy]);

  const regime = useMemo(() => classifyForceRegime(cellSample), [cellSample]);

  const zonalBars = useMemo(
    () => [
      { ...FORCE_TERMS[0], value: cellSample.pgX * 1e3 },
      { ...FORCE_TERMS[1], value: cellSample.corX * 1e3 },
      { ...FORCE_TERMS[2], value: cellSample.advX * 1e3 },
      { ...FORCE_TERMS[3], value: cellSample.viscX * 1e3 },
      { ...FORCE_TERMS[4], value: cellSample.windX * 1e3 },
      { ...FORCE_TERMS[5], value: cellSample.botX * 1e3 },
    ],
    [cellSample],
  );

  const meridionalBars = useMemo(
    () => [
      { ...FORCE_TERMS[0], value: cellSample.pgY * 1e3 },
      { ...FORCE_TERMS[1], value: cellSample.corY * 1e3 },
      { ...FORCE_TERMS[2], value: cellSample.advY * 1e3 },
      { ...FORCE_TERMS[3], value: cellSample.viscY * 1e3 },
      { ...FORCE_TERMS[4], value: cellSample.windY * 1e3 },
      { ...FORCE_TERMS[5], value: cellSample.botY * 1e3 },
    ],
    [cellSample],
  );

  // Wake & Channel derived diagnostics
  const wakeStats = useMemo(() => {
    const f = latestFrame?.fields;
    if (!f?.curl_t || !f?.okubo_weiss) return null;
    const wakeBox = scenario?.rhsDiagnostics?.wakeBox ?? {
      ixMin: Math.floor(nx * 0.15),
      ixMax: Math.floor(nx * 0.85),
      iyMin: Math.floor(ny * 0.15),
      iyMax: Math.floor(ny * 0.85),
    };
    return computeWakeBoxStats({
      nx,
      ny,
      dx,
      dy,
      curlT: f.curl_t,
      okuboWeiss: f.okubo_weiss,
      wetMask: f.wet_mask,
      f0: scenario?.physics.coriolis.enabled ? scenario.physics.coriolis.f0 : 0,
      wakeBox,
    });
  }, [latestFrame, scenario, nx, ny, dx, dy]);

  const strouhal = useMemo(() => {
    const samples = probeHistoryRef.current;
    const times = probeTimesRef.current;
    if (samples.length < 4) return null;
    const dtSample =
      times.length >= 2 && times[times.length - 1] > times[0]
        ? (times[times.length - 1] - times[0]) / (times.length - 1)
        : (scenario?.time.dt ?? 1);
    const radius = scenario?.bathymetry.params?.radius ?? 4 * dx;
    const u0 =
      scenario?.backgroundInflow?.u0 ??
      scenario?.initialVelocity.params?.u0 ??
      0.2;
    return computeStrouhalSpectrum(samples, dtSample, 2 * radius, u0);
  }, [latestFrame, scenario, dx]);

  const fluxBalance = useMemo(() => {
    const f = latestFrame?.fields;
    if (!f?.H || !f?.u_t) return null;
    const indices =
      scenario?.rhsDiagnostics?.sectionFluxIndices &&
      scenario.rhsDiagnostics.sectionFluxIndices.length > 0
        ? scenario.rhsDiagnostics.sectionFluxIndices
        : [Math.floor(nx * 0.15), Math.floor(nx * 0.85)];
    return computeSectionFluxBalance(nx, ny, dy, f.H, f.u_t, indices, f.wet_mask);
  }, [latestFrame, scenario, nx, ny, dy]);

  const islandForces = useMemo(() => {
    const f = latestFrame?.fields;
    if (!f?.H || !f?.u_t || !f?.v_t || !staticMask) return null;
    const u0 =
      scenario?.backgroundInflow?.u0 ??
      scenario?.initialVelocity.params?.u0 ??
      0.2;
    const refDepth = scenario?.bathymetry.params?.depth0 ?? 50;
    return computeIslandForceCoefficients({
      nx,
      ny,
      dx,
      dy,
      rho0: scenario?.physics.rho0 ?? 1033,
      gravity: scenario?.physics.gravity ?? 9.81,
      nu: scenario?.physics.viscosity.enabled ? scenario.physics.viscosity.nu : 0,
      hField: f.H,
      uField: f.u_t,
      vField: f.v_t,
      staticMask,
      inflowSpeedMs: u0,
      refDepthM: refDepth,
    });
  }, [latestFrame, staticMask, scenario, nx, ny, dx, dy]);

  const hovmoller = useMemo(() => {
    if (!latestFrame) return null;
    return hovmollerRef.current.snapshot();
  }, [latestFrame]);

  return (
    <div
      className="flex flex-col gap-3 rounded-xl border border-slate-800 bg-slate-950/90 p-3 text-xs text-slate-100"
      data-testid="force-balance-drawer"
    >
      {/* Header + Capture Toggle */}
      <div className="flex items-center justify-between gap-2 border-b border-slate-800 pb-2">
        <div>
          <h3 className="text-sm font-semibold text-slate-100">RHS Force-Balance Inspector</h3>
          <p className="text-[11px] text-slate-400">
            C-grid momentum term decomposition (IDs 20–33)
          </p>
        </div>
        <label className="flex cursor-pointer items-center gap-2 text-[11px] font-medium">
          <input
            type="checkbox"
            checked={enabled}
            onChange={(e) => handleToggleCapture(e.target.checked)}
            className="h-4 w-4 accent-sky-400"
          />
          <span>Live Force-Balance Capture</span>
        </label>
      </div>

      {/* Sub-navigation */}
      <div className="flex gap-1.5">
        <button
          type="button"
          onClick={() => setSubTab('balance')}
          className={`rounded-md px-2.5 py-1 text-[11px] font-medium transition ${
            subTab === 'balance'
              ? 'bg-sky-500/20 text-sky-300 ring-1 ring-sky-500/50'
              : 'bg-slate-900 text-slate-400 hover:text-slate-200'
          }`}
        >
          Force Tug-of-War
        </button>
        <button
          type="button"
          onClick={() => setSubTab('wake')}
          className={`rounded-md px-2.5 py-1 text-[11px] font-medium transition ${
            subTab === 'wake'
              ? 'bg-sky-500/20 text-sky-300 ring-1 ring-sky-500/50'
              : 'bg-slate-900 text-slate-400 hover:text-slate-200'
          }`}
        >
          Wake &amp; Channel
        </button>
      </div>

      {subTab === 'balance' ? (
        <>
          {/* Live Regime Badge */}
          <div
            className={`rounded-lg border px-2.5 py-2 ${REGIME_TONE_CLASSES[regime.tone]}`}
            data-testid="force-regime-badge"
          >
            <div className="flex items-center justify-between gap-2">
              <span className="font-semibold">{regime.label}</span>
              <span className="font-mono text-[10px]">
                R_geo={cellSample.geostrophicResidual.toFixed(3)} · Ro=
                {cellSample.rossbyLocal.toFixed(2)}
              </span>
            </div>
            <p className="mt-0.5 text-[11px] opacity-85">{regime.description}</p>
          </div>

          {/* Cell / Probe Selector */}
          <div className="flex flex-wrap items-center gap-3 rounded-lg border border-slate-800 bg-slate-900/60 px-2.5 py-1.5 font-mono text-[11px]">
            <span className="text-slate-400">Cell:</span>
            <label className="flex items-center gap-1">
              ix
              <input
                type="number"
                min={0}
                max={Math.max(0, nx - 1)}
                value={cellIx}
                onChange={(e) => setCellIx(Number(e.target.value))}
                className="w-12 rounded border border-slate-700 bg-slate-950 px-1 py-0.5 text-slate-100"
              />
            </label>
            <label className="flex items-center gap-1">
              iy
              <input
                type="number"
                min={0}
                max={Math.max(0, ny - 1)}
                value={cellIy}
                onChange={(e) => setCellIy(Number(e.target.value))}
                className="w-12 rounded border border-slate-700 bg-slate-950 px-1 py-0.5 text-slate-100"
              />
            </label>
          </div>

          {/* Tug-of-War Stacked Horizontal Bar Charts */}
          <div className="space-y-2.5 rounded-lg border border-slate-800 bg-slate-900/70 p-2.5">
            <TugOfWarBar axisLabel="Zonal (∂u/∂t)" valuesMmS2={zonalBars} />
            <TugOfWarBar axisLabel="Meridional (∂v/∂t)" valuesMmS2={meridionalBars} />
            {/* Legend */}
            <div className="flex flex-wrap gap-x-3 gap-y-1 pt-1 text-[10px] text-slate-300">
              {FORCE_TERMS.map((t) => (
                <span key={t.key} className="flex items-center gap-1">
                  <span
                    className="inline-block h-2 w-2 rounded-sm"
                    style={{ backgroundColor: t.color }}
                  />
                  {t.label}
                </span>
              ))}
            </div>
          </div>

          {/* Quick-load buttons for all 14 RHS fields (20..33) */}
          <div className="space-y-1.5">
            <div className="text-[11px] font-medium text-slate-400">
              Quick-Load RHS Field into Viewport
            </div>
            <div className="grid grid-cols-4 gap-1.5">
              {RHS_FIELD_BUTTONS.map((btn) => (
                <button
                  key={btn.key}
                  type="button"
                  onClick={() => handleQuickLoadField(btn.key)}
                  className={`rounded border px-1.5 py-1 font-mono text-[10px] transition ${
                    selectedRhsField === btn.key
                      ? 'bg-slate-800 font-semibold ring-1 ring-sky-400'
                      : 'bg-slate-900/70 hover:bg-slate-800'
                  } ${btn.colorClass}`}
                  title={`${btn.key} (ID ${btn.id})`}
                >
                  {btn.shortLabel}
                </button>
              ))}
            </div>
          </div>
        </>
      ) : (
        <WakeAndChannelDiagnosticsPanel
          wakeStats={wakeStats}
          strouhal={strouhal}
          fluxBalance={fluxBalance}
          islandForces={islandForces}
          hovmoller={hovmoller}
          transectRow={transectRow}
          onTransectRowChange={setTransectRow}
          ny={ny}
        />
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
