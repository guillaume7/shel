import { useEffect, useMemo, useRef, useState } from 'react';
import uPlot from 'uplot';
import { Activity, HelpCircle, MapPin, Plus, X } from 'lucide-react';
import type { FrameEvent, MooringProbeSpec } from '../../contracts';
import { formatScientific, formatSimTime } from './fieldMetadata';
import type { TelemetryHistoryBuffer } from './telemetryStore';

export type TelemetryTab = 'energy' | 'mass' | 'vorticity' | 'probes' | 'all';

export interface TimeSeriesDashboardProps {
  history: TelemetryHistoryBuffer;
  historyVersion: number;
  latestFrame: FrameEvent | null;
  probes: MooringProbeSpec[];
  onAddDefaultProbe: () => void;
  onRemoveProbe: (probeId: string) => void;
  onOpenLexicon: (entryId: string) => void;
  expanded?: boolean;
}

interface SeriesSpec {
  label: string;
  stroke: string;
  fill?: string;
  scale?: string;
  dash?: number[];
  width?: number;
  unit?: string;
}

interface UPlotPanelProps {
  title: string;
  lexiconId: string;
  onOpenLexicon: (entryId: string) => void;
  series: SeriesSpec[];
  data: uPlot.AlignedData;
  version: number;
  height?: number;
  rightAxisLabel?: string;
  leftAxisLabel?: string;
}

const SYNC_KEY = 'shel-telemetry-cursor-sync';

function formatAxisTick(v: number): string {
  if (!Number.isFinite(v)) return '';
  if (Math.abs(v) === 0) return '0';
  if (Math.abs(v) >= 1e4 || Math.abs(v) < 1e-2) {
    return v.toExponential(1);
  }
  return Number(v.toPrecision(3)).toString();
}

function UPlotPanel({
  title,
  lexiconId,
  onOpenLexicon,
  series,
  data,
  version,
  height = 150,
  leftAxisLabel,
  rightAxisLabel,
}: UPlotPanelProps) {
  const hostRef = useRef<HTMLDivElement | null>(null);
  const plotRef = useRef<uPlot | null>(null);
  const dataRef = useRef<uPlot.AlignedData>(data);
  dataRef.current = data;

  const hasRightAxis = series.some((s) => s.scale === 'y2');
  const seriesKey = useMemo(
    () => series.map((s) => `${s.label}|${s.stroke}|${s.scale ?? 'y'}`).join(';'),
    [series],
  );

  // Create uPlot instance only when structural series configuration changes
  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;

    const width = Math.max(200, Math.floor(el.clientWidth || 360));
    const uSeries: uPlot.Series[] = [
      {
        label: 't',
        value: (_u, raw) => (raw == null ? '—' : formatSimTime(raw)),
      },
      ...series.map<uPlot.Series>((s) => ({
        label: s.label,
        stroke: s.stroke,
        fill: s.fill,
        width: s.width ?? 1.7,
        dash: s.dash,
        scale: s.scale ?? 'y',
        spanGaps: false,
        points: { show: false },
        value: (_u, raw) =>
          raw == null ? '—' : `${formatScientific(raw, 3)}${s.unit ? ` ${s.unit}` : ''}`,
      })),
    ];

    const axes: uPlot.Axis[] = [
      {
        stroke: '#94a3b8',
        font: '10px ui-monospace, SFMono-Regular, monospace',
        grid: { stroke: 'rgba(51, 65, 85, 0.45)', width: 1 },
        ticks: { stroke: 'rgba(71, 85, 105, 0.7)', width: 1, size: 4 },
        values: (_u, splits) => splits.map((v) => formatSimTime(v)),
      },
      {
        scale: 'y',
        label: leftAxisLabel,
        labelFont: '10px ui-monospace, SFMono-Regular, monospace',
        labelSize: leftAxisLabel ? 14 : 0,
        stroke: '#94a3b8',
        font: '10px ui-monospace, SFMono-Regular, monospace',
        size: 56,
        grid: { stroke: 'rgba(51, 65, 85, 0.45)', width: 1 },
        ticks: { stroke: 'rgba(71, 85, 105, 0.7)', width: 1, size: 4 },
        values: (_u, splits) => splits.map((v) => formatAxisTick(v)),
      },
    ];

    if (hasRightAxis) {
      axes.push({
        scale: 'y2',
        side: 1,
        label: rightAxisLabel,
        labelFont: '10px ui-monospace, SFMono-Regular, monospace',
        labelSize: rightAxisLabel ? 14 : 0,
        stroke: '#cbd5e1',
        font: '10px ui-monospace, SFMono-Regular, monospace',
        size: 56,
        grid: { show: false },
        ticks: { stroke: 'rgba(71, 85, 105, 0.7)', width: 1, size: 4 },
        values: (_u, splits) => splits.map((v) => formatAxisTick(v)),
      });
    }

    const scales: uPlot.Scales = {
      x: { time: false },
      y: { auto: true },
    };
    if (hasRightAxis) {
      scales.y2 = { auto: true };
    }

    const opts: uPlot.Options = {
      width,
      height,
      scales,
      series: uSeries,
      axes,
      cursor: {
        sync: {
          key: SYNC_KEY,
          setSeries: true,
        },
        drag: { x: false, y: false },
      },
      legend: {
        show: true,
        live: true,
      },
    };

    let instance: uPlot | null = null;
    try {
      el.innerHTML = '';
      instance = new uPlot(opts, dataRef.current, el);
      plotRef.current = instance;
    } catch {
      // Safe fallback in jsdom or environments without Canvas2D
      plotRef.current = null;
    }

    const ro =
      typeof ResizeObserver !== 'undefined' && instance
        ? new ResizeObserver(() => {
            const w = Math.max(200, Math.floor(el.clientWidth || 360));
            instance?.setSize({ width: w, height });
          })
        : null;
    ro?.observe(el);

    return () => {
      ro?.disconnect();
      instance?.destroy();
      plotRef.current = null;
    };
  }, [hasRightAxis, height, leftAxisLabel, rightAxisLabel, seriesKey]);

  // Fast 60 FPS data update without recreating uPlot DOM
  useEffect(() => {
    const plot = plotRef.current;
    if (!plot) return;
    try {
      plot.setData(data, true);
    } catch {
      // ignore transient resize/unmount races
    }
  }, [data, version]);

  return (
    <div className="flex flex-col rounded-md border border-slate-800 bg-slate-950/80 p-2">
      <div className="mb-1 flex items-center justify-between">
        <span className="text-[11px] font-semibold tracking-wide text-slate-200">{title}</span>
        <button
          type="button"
          onClick={() => onOpenLexicon(lexiconId)}
          title={`Open Lexicon: ${title}`}
          className="rounded p-0.5 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
        >
          <HelpCircle className="h-3.5 w-3.5" />
        </button>
      </div>
      <div
        ref={hostRef}
        className="w-full overflow-hidden text-[10px] text-slate-300 [&_.u-legend]:mt-1 [&_.u-legend]:flex [&_.u-legend]:flex-wrap [&_.u-legend]:gap-x-3 [&_.u-legend]:gap-y-0.5 [&_.u-legend]:font-mono [&_.u-legend]:text-[10px]"
      />
    </div>
  );
}

function MetricCard({
  label,
  value,
  unit,
  accentClass = 'text-cyan-300',
  lexiconId,
  onOpenLexicon,
}: {
  label: string;
  value: string;
  unit?: string;
  accentClass?: string;
  lexiconId: string;
  onOpenLexicon: (entryId: string) => void;
}) {
  return (
    <div className="flex items-center justify-between rounded border border-slate-800 bg-slate-950/90 px-2.5 py-1.5">
      <div className="min-w-0">
        <div className="truncate text-[10px] text-slate-400">{label}</div>
        <div className={`font-mono text-xs font-semibold ${accentClass}`}>
          {value}
          {unit ? <span className="ml-1 text-[10px] font-normal text-slate-400">{unit}</span> : null}
        </div>
      </div>
      <button
        type="button"
        onClick={() => onOpenLexicon(lexiconId)}
        title={`Open Lexicon: ${label}`}
        className="ml-1 shrink-0 rounded p-0.5 text-slate-500 hover:bg-slate-800 hover:text-cyan-300"
      >
        <HelpCircle className="h-3.5 w-3.5" />
      </button>
    </div>
  );
}

export function TimeSeriesDashboard({
  history,
  historyVersion,
  latestFrame,
  probes,
  onAddDefaultProbe,
  onRemoveProbe,
  onOpenLexicon,
  expanded = false,
}: TimeSeriesDashboardProps) {
  const [activeTab, setActiveTab] = useState<TelemetryTab>(expanded ? 'all' : 'energy');

  useEffect(() => {
    if (expanded) {
      setActiveTab('all');
    } else if (activeTab === 'all') {
      setActiveTab('energy');
    }
  }, [expanded]);

  const tel = latestFrame?.telemetry;
  const h3 = latestFrame?.hydro3dTelemetry ?? null;
  const hasHydro3D = Boolean(h3 && h3.baroclinicEnabled);
  const hasAnalyticalCyl = Boolean(h3?.analyticalCylinder);
  const lastDrift =
    history.relativeEnergyDrift.length > 0
      ? history.relativeEnergyDrift[history.relativeEnergyDrift.length - 1]
      : 0;
  const ke3dNow = h3 ? h3.baroclinicKeJ + h3.barotropicKeJ : 0;
  const tartinvilleRatioH = h3 && h3.apeJ > 1e-12 ? ke3dNow / h3.apeJ : 0;

  // Aligned uPlot datasets (references updated per historyVersion)
  const energyData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.kineticEnergy, history.potentialEnergy, history.totalEnergy],
    [history, historyVersion],
  );

  const hydro3dApeKeData = useMemo<uPlot.AlignedData>(
    () =>
      hasAnalyticalCyl
        ? [
            history.time,
            history.ape3d,
            history.ke3dTotal,
            history.deltaRpe3d,
            history.apeInfTarget3d,
            history.keInfTarget3d,
          ]
        : [history.time, history.ape3d, history.ke3dTotal, history.deltaRpe3d],
    [hasAnalyticalCyl, history, historyVersion],
  );

  const hydro3dRpeData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.rpeAnom3d, history.deltaRpe3d, history.rpeMixingRateW],
    [history, historyVersion],
  );

  const driftData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.relativeEnergyDrift],
    [history, historyVersion],
  );

  const massData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.volume, history.tracerMass],
    [history, historyVersion],
  );

  const wetData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.wetPercent],
    [history, historyVersion],
  );

  const vortData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.enstrophy, history.sqStrain, history.okuboWeiss],
    [history, historyVersion],
  );

  const stabilityData = useMemo<uPlot.AlignedData>(
    () => [history.time, history.maxAbsEta, history.maxSpeed, history.cfl],
    [history, historyVersion],
  );

  const probeEtaData = useMemo<uPlot.AlignedData>(
    () => [
      history.time,
      ...probes.map((p) => history.probes[p.id]?.eta ?? new Array<number | null>(history.length).fill(null)),
    ],
    [history, historyVersion, probes],
  );

  const probeSpeedData = useMemo<uPlot.AlignedData>(
    () => [
      history.time,
      ...probes.map(
        (p) => history.probes[p.id]?.speed ?? new Array<number | null>(history.length).fill(null),
      ),
    ],
    [history, historyVersion, probes],
  );

  const probeTracerData = useMemo<uPlot.AlignedData>(
    () => [
      history.time,
      ...probes.map(
        (p) => history.probes[p.id]?.tracer ?? new Array<number | null>(history.length).fill(null),
      ),
    ],
    [history, historyVersion, probes],
  );

  const chartH = expanded ? 185 : 138;
  const showEnergy = activeTab === 'energy' || activeTab === 'all';
  const showMass = activeTab === 'mass' || activeTab === 'all';
  const showVorticity = activeTab === 'vorticity' || activeTab === 'all';
  const showProbes = activeTab === 'probes' || activeTab === 'all';

  return (
    <div className="flex h-full min-h-0 flex-col rounded-lg border border-slate-800 bg-slate-900/80 shadow-lg">
      {/* Header & Tabs */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 px-2.5 py-1.5">
        <div className="flex items-center gap-2">
          <Activity className="h-3.5 w-3.5 text-cyan-400" />
          <span className="text-xs font-semibold text-slate-100">
            Synchronized Telemetry (uPlot)
          </span>
          <span className="font-mono text-[10px] text-slate-500">
            {history.length} pts · hover synced
          </span>
        </div>

        <div className="flex flex-wrap items-center gap-1 text-[11px]">
          {(
            [
              ['energy', '1. Energy'],
              ['mass', '2. Mass & Wet'],
              ['vorticity', '3. Vorticity & CFL'],
              ['probes', `4. Moorings (${probes.length})`],
              ['all', 'All'],
            ] as const
          ).map(([id, label]) => (
            <button
              key={id}
              type="button"
              onClick={() => setActiveTab(id)}
              className={`rounded px-2 py-0.5 font-medium transition ${
                activeTab === id
                  ? 'bg-cyan-600 text-white shadow'
                  : 'bg-slate-800/70 text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              {label}
            </button>
          ))}
        </div>
      </div>

      {/* Scrollable Charts Body */}
      <div className="min-h-0 flex-1 space-y-2.5 overflow-y-auto p-2.5">
        {showEnergy && (
          <section className="space-y-2" data-testid="energy-telemetry-section">
            {hasHydro3D && h3 ? (
              <>
                <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4">
                  <MetricCard
                    label={
                      h3.analyticalCylinder
                        ? `3D APE (APE∞ ≈ ${formatScientific(h3.analyticalCylinder.apeInfJ, 2)} J)`
                        : '3D Available PE (APE)'
                    }
                    value={formatScientific(h3.apeJ, 3)}
                    unit="J"
                    accentClass="text-amber-300"
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label={`3D RPE Mixing ΔRPE (M=${formatScientific(h3.rpeMixingRateW, 2)} W)`}
                    value={`${h3.deltaRpeJ >= 0 ? '+' : ''}${formatScientific(h3.deltaRpeJ, 3)}`}
                    unit="J"
                    accentClass="text-fuchsia-300"
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label={
                      h3.analyticalCylinder
                        ? `3D KE (KE∞ ≈ ${formatScientific(h3.analyticalCylinder.keInfJ, 2)} J)`
                        : '3D Kinetic Energy (KE)'
                    }
                    value={formatScientific(ke3dNow, 3)}
                    unit="J"
                    accentClass="text-cyan-300"
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label={
                      h3.analyticalCylinder
                        ? `H = KE/APE (Bu=${h3.analyticalCylinder.burgerNumber.toFixed(2)}, Rd=${(h3.analyticalCylinder.rdM / 1000).toFixed(2)}km)`
                        : 'KE / APE Ratio (H)'
                    }
                    value={tartinvilleRatioH.toFixed(3)}
                    unit={tartinvilleRatioH > 0.02 ? `n≈${Math.sqrt(2 / tartinvilleRatioH).toFixed(1)}` : ''}
                    accentClass="text-emerald-300"
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                  />
                </div>

                <div className="grid grid-cols-1 gap-2 lg:grid-cols-2">
                  <UPlotPanel
                    title={
                      hasAnalyticalCyl
                        ? '3D Baroclinic Energetics: APE(t), KE(t), ΔRPE(t) & Bessel Targets'
                        : '3D Baroclinic Energetics: APE(t), KE(t), ΔRPE(t)'
                    }
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                    height={chartH}
                    data={hydro3dApeKeData}
                    version={historyVersion}
                    leftAxisLabel="J"
                    series={
                      hasAnalyticalCyl
                        ? [
                            { label: 'APE', stroke: '#facc15', width: 2.0, unit: 'J' },
                            { label: 'KE (3D)', stroke: '#22d3ee', width: 1.9, unit: 'J' },
                            { label: 'ΔRPE', stroke: '#e879f9', width: 1.7, unit: 'J' },
                            { label: 'APE∞ (Bessel)', stroke: '#f59e0b', dash: [5, 4], width: 1.3, unit: 'J' },
                            { label: 'KE∞ (Bessel)', stroke: '#06b6d4', dash: [5, 4], width: 1.3, unit: 'J' },
                          ]
                        : [
                            { label: 'APE', stroke: '#facc15', width: 2.0, unit: 'J' },
                            { label: 'KE (3D)', stroke: '#22d3ee', width: 1.9, unit: 'J' },
                            { label: 'ΔRPE', stroke: '#e879f9', width: 1.7, unit: 'J' },
                          ]
                    }
                  />
                  <UPlotPanel
                    title="Reference Potential Energy RPE(t) & Diapycnal Mixing M_num(t)"
                    lexiconId="diag-rpe-ape"
                    onOpenLexicon={onOpenLexicon}
                    height={chartH}
                    data={hydro3dRpeData}
                    version={historyVersion}
                    leftAxisLabel="RPE (J)"
                    rightAxisLabel="M (W)"
                    series={[
                      { label: 'RPE (anom)', stroke: '#a78bfa', width: 1.9, unit: 'J', scale: 'y' },
                      {
                        label: 'ΔRPE',
                        stroke: '#f472b6',
                        fill: 'rgba(244, 114, 182, 0.10)',
                        width: 1.6,
                        unit: 'J',
                        scale: 'y',
                      },
                      { label: 'M_num', stroke: '#34d399', dash: [4, 3], width: 1.5, unit: 'W', scale: 'y2' },
                    ]}
                  />
                </div>
              </>
            ) : (
              <>
                <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4">
                  <MetricCard
                    label="Kinetic Energy (Ek)"
                    value={tel ? formatScientific(tel.kineticEnergy, 3) : '—'}
                    unit="J"
                    accentClass="text-cyan-300"
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label="Potential Energy (Ep)"
                    value={tel ? formatScientific(tel.potentialEnergy, 3) : '—'}
                    unit="J"
                    accentClass="text-amber-300"
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label="Total Energy (Et)"
                    value={tel ? formatScientific(tel.totalEnergy, 3) : '—'}
                    unit="J"
                    accentClass="text-emerald-300"
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                  />
                  <MetricCard
                    label="Rel. Drift (ΔE/E₀)"
                    value={`${lastDrift >= 0 ? '+' : ''}${lastDrift.toFixed(3)}`}
                    unit="%"
                    accentClass={Math.abs(lastDrift) > 5 ? 'text-rose-400' : 'text-sky-300'}
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                  />
                </div>

                <div className="grid grid-cols-1 gap-2 lg:grid-cols-2">
                  <UPlotPanel
                    title="Energy Budget: Ek(t), Ep(t), Et(t)"
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                    height={chartH}
                    data={energyData}
                    version={historyVersion}
                    series={[
                      { label: 'Ek', stroke: '#22d3ee', unit: 'J' },
                      { label: 'Ep', stroke: '#facc15', unit: 'J' },
                      { label: 'Et', stroke: '#4ade80', width: 2.1, unit: 'J' },
                    ]}
                  />
                  <UPlotPanel
                    title="Relative Energy Drift ΔE / E₀ (%)"
                    lexiconId="eq-energy"
                    onOpenLexicon={onOpenLexicon}
                    height={chartH}
                    data={driftData}
                    version={historyVersion}
                    series={[
                      {
                        label: 'ΔE/E₀',
                        stroke: '#38bdf8',
                        fill: 'rgba(56, 189, 248, 0.12)',
                        unit: '%',
                      },
                    ]}
                  />
                </div>
              </>
            )}
          </section>
        )}

        {showMass && (
          <section className="space-y-2">
            <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-3">
              <MetricCard
                label="Perturbed Volume (ΔV)"
                value={tel ? formatScientific(tel.volume, 3) : '—'}
                unit="m³"
                accentClass="text-sky-300"
                lexiconId="eq-continuity"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Tracer Mass (Mc)"
                value={tel ? formatScientific(tel.tracerMass, 3) : '—'}
                unit="m²·c"
                accentClass="text-fuchsia-300"
                lexiconId="var-tracer"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Wet Cell Fraction"
                value={tel ? (tel.wetCellFraction * 100).toFixed(2) : '—'}
                unit="%"
                accentClass="text-emerald-300"
                lexiconId="algo-wetting-drying"
                onOpenLexicon={onOpenLexicon}
              />
            </div>

            <div className="grid grid-cols-1 gap-2 lg:grid-cols-2">
              <UPlotPanel
                title="Perturbed Volume ΔV(t) & Tracer Mass Mc(t)"
                lexiconId="eq-continuity"
                onOpenLexicon={onOpenLexicon}
                height={chartH}
                data={massData}
                version={historyVersion}
                series={[
                  { label: 'ΔV', stroke: '#38bdf8', scale: 'y', unit: 'm³' },
                  { label: 'Mc', stroke: '#e879f9', scale: 'y2', unit: 'm²·c' },
                ]}
              />
              <UPlotPanel
                title="Wet Cell Fraction (%)"
                lexiconId="algo-wetting-drying"
                onOpenLexicon={onOpenLexicon}
                height={chartH}
                data={wetData}
                version={historyVersion}
                series={[
                  {
                    label: 'Wet %',
                    stroke: '#34d399',
                    fill: 'rgba(52, 211, 153, 0.14)',
                    unit: '%',
                  },
                ]}
              />
            </div>
          </section>
        )}

        {showVorticity && (
          <section className="space-y-2">
            <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-6">
              <MetricCard
                label="Enstrophy"
                value={tel ? formatScientific(tel.enstrophy, 2) : '—'}
                accentClass="text-cyan-300"
                lexiconId="diag-enstrophy"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Sq. Strain"
                value={tel ? formatScientific(tel.sqStrain, 2) : '—'}
                accentClass="text-amber-300"
                lexiconId="diag-strechrate"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Okubo–Weiss"
                value={tel ? formatScientific(tel.okuboWeiss, 2) : '—'}
                accentClass="text-violet-300"
                lexiconId="diag-okubo-weiss"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Max |η|"
                value={
                  tel ? formatScientific(Math.max(Math.abs(tel.maxEta), Math.abs(tel.minEta)), 3) : '—'
                }
                unit="m"
                accentClass="text-sky-300"
                lexiconId="var-eta"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="Max |u|"
                value={tel ? formatScientific(tel.maxSpeed, 3) : '—'}
                unit="m/s"
                accentClass="text-emerald-300"
                lexiconId="var-u"
                onOpenLexicon={onOpenLexicon}
              />
              <MetricCard
                label="CFL"
                value={latestFrame ? latestFrame.cfl.toFixed(3) : '—'}
                accentClass={
                  latestFrame && latestFrame.cfl > 0.9
                    ? 'text-rose-400'
                    : latestFrame && latestFrame.cfl > 0.65
                      ? 'text-amber-300'
                      : 'text-emerald-300'
                }
                lexiconId="var-cfl"
                onOpenLexicon={onOpenLexicon}
              />
            </div>

            <div className="grid grid-cols-1 gap-2 lg:grid-cols-2">
              <UPlotPanel
                title="Enstrophy, Squared Strain & Okubo–Weiss Integral"
                lexiconId="diag-okubo-weiss"
                onOpenLexicon={onOpenLexicon}
                height={chartH}
                data={vortData}
                version={historyVersion}
                series={[
                  { label: 'Enstrophy', stroke: '#22d3ee' },
                  { label: 'SqStrain', stroke: '#facc15' },
                  { label: 'OkuboWeiss', stroke: '#a78bfa' },
                ]}
              />
              <UPlotPanel
                title="Extrema & Stability: Max |η|, Max |u| & CFL"
                lexiconId="var-cfl"
                onOpenLexicon={onOpenLexicon}
                height={chartH}
                data={stabilityData}
                version={historyVersion}
                series={[
                  { label: 'Max|η|', stroke: '#38bdf8', scale: 'y', unit: 'm' },
                  { label: 'Max|u|', stroke: '#4ade80', scale: 'y', unit: 'm/s' },
                  { label: 'CFL', stroke: '#fb7185', scale: 'y2', dash: [4, 3] },
                ]}
              />
            </div>
          </section>
        )}

        {showProbes && (
          <section className="space-y-2">
            {/* Active Mooring Probe Chips */}
            <div className="flex flex-wrap items-center justify-between gap-2 rounded border border-slate-800 bg-slate-950/80 px-2.5 py-1.5 text-[11px]">
              <div className="flex flex-wrap items-center gap-1.5">
                <MapPin className="h-3.5 w-3.5 text-amber-400" />
                {probes.length === 0 ? (
                  <span className="text-slate-400">
                    No mooring probes pinned. Switch 2D Map to <b>Probe</b> tool and click anywhere, or:
                  </span>
                ) : (
                  probes.map((p) => {
                    const sample = latestFrame?.probeSamples[p.id];
                    return (
                      <div
                        key={p.id}
                        className="flex items-center gap-1.5 rounded bg-slate-900 px-2 py-0.5 font-mono text-[10px] ring-1 ring-slate-700"
                      >
                        <span
                          className="inline-block h-2 w-2 rounded-full"
                          style={{ backgroundColor: p.color }}
                        />
                        <span className="font-bold text-slate-100">{p.label}</span>
                        <span className="text-slate-400">
                          ({p.ix},{p.iy})
                        </span>
                        {sample && (
                          <span className="text-cyan-300">
                            η={sample.wet ? sample.eta.toFixed(3) : 'DRY'} |u|={sample.speed.toFixed(2)}
                          </span>
                        )}
                        <button
                          type="button"
                          onClick={() => onRemoveProbe(p.id)}
                          className="text-slate-500 hover:text-rose-400"
                          title={`Remove ${p.label}`}
                        >
                          <X className="h-3 w-3" />
                        </button>
                      </div>
                    );
                  })
                )}
              </div>

              <button
                type="button"
                onClick={onAddDefaultProbe}
                className="flex items-center gap-1 rounded bg-slate-800 px-2 py-0.5 text-[11px] text-cyan-200 hover:bg-slate-700"
              >
                <Plus className="h-3 w-3" />
                Add Probe
              </button>
            </div>

            {probes.length > 0 && (
              <div className="grid grid-cols-1 gap-2 lg:grid-cols-3">
                <UPlotPanel
                  title="Mooring Surface Elevation η(t)"
                  lexiconId="var-eta"
                  onOpenLexicon={onOpenLexicon}
                  height={chartH}
                  data={probeEtaData}
                  version={historyVersion}
                  series={probes.map((p) => ({
                    label: `${p.label} η`,
                    stroke: p.color,
                    unit: 'm',
                  }))}
                />
                <UPlotPanel
                  title="Mooring Current Speed |u(t)|"
                  lexiconId="var-u"
                  onOpenLexicon={onOpenLexicon}
                  height={chartH}
                  data={probeSpeedData}
                  version={historyVersion}
                  series={probes.map((p) => ({
                    label: `${p.label} |u|`,
                    stroke: p.color,
                    unit: 'm/s',
                  }))}
                />
                <UPlotPanel
                  title="Mooring Passive Tracer C(t)"
                  lexiconId="var-tracer"
                  onOpenLexicon={onOpenLexicon}
                  height={chartH}
                  data={probeTracerData}
                  version={historyVersion}
                  series={probes.map((p) => ({
                    label: `${p.label} C`,
                    stroke: p.color,
                  }))}
                />
              </div>
            )}
          </section>
        )}
      </div>
    </div>
  );
}
