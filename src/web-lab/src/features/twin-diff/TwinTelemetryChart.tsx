/**
 * Overlaid Twin-Engine Telemetry Time-Series Charts using uPlot
 * (with graceful responsive SVG fallback if uPlot cannot initialize in headless/jsdom).
 *
 * Plots:
 * 1. Total & Kinetic Energy Drift: TE_A (solid) vs TE_B (dashed), KE_A (solid) vs KE_B (dashed)
 * 2. Field Difference Growth & Enstrophy: L2(A − B)(t), L∞(A − B)(t), or Enstrophy_A vs Enstrophy_B
 */

import { useEffect, useMemo, useRef, useState } from 'react';
import type uPlot from 'uplot';
import { Activity } from 'lucide-react';
import { formatScientific, formatSimTime } from '../telemetry/fieldMetadata';
import type { DualTelemetrySample } from './dualWorkerController';

export interface TwinTelemetryChartProps {
  history: DualTelemetrySample[];
  labelA: string;
  labelB: string;
  fieldShortLabel: string;
  fieldUnits: string;
}

interface SeriesConfig {
  label: string;
  stroke: string;
  dash?: number[];
  width?: number;
  unit?: string;
}

function formatAxisTick(v: number): string {
  if (!Number.isFinite(v)) return '';
  if (Math.abs(v) === 0) return '0';
  if (Math.abs(v) >= 1e4 || Math.abs(v) < 1e-2) {
    return v.toExponential(1);
  }
  return Number(v.toPrecision(3)).toString();
}

function SvgFallbackChart({
  times,
  seriesData,
  series,
  height,
}: {
  times: number[];
  seriesData: number[][];
  series: SeriesConfig[];
  height: number;
}) {
  const width = 480;
  const padL = 48;
  const padR = 12;
  const padT = 10;
  const padB = 22;
  const plotW = width - padL - padR;
  const plotH = height - padT - padB;

  if (times.length < 2) {
    return (
      <div
        className="flex items-center justify-center text-[11px] text-slate-500 font-mono"
        style={{ height }}
      >
        Step simulation to plot time series…
      </div>
    );
  }

  const tMin = times[0];
  const tMax = Math.max(tMin + 1e-9, times[times.length - 1]);
  let yMin = Infinity;
  let yMax = -Infinity;
  for (const arr of seriesData) {
    for (const v of arr) {
      if (Number.isFinite(v)) {
        if (v < yMin) yMin = v;
        if (v > yMax) yMax = v;
      }
    }
  }
  if (!Number.isFinite(yMin) || !Number.isFinite(yMax)) {
    yMin = 0;
    yMax = 1;
  }
  if (Math.abs(yMax - yMin) < 1e-30) {
    yMin -= 1;
    yMax += 1;
  }

  return (
    <svg
      viewBox={`0 0 ${width} ${height}`}
      className="w-full h-auto block"
      style={{ height }}
    >
      <rect x={padL} y={padT} width={plotW} height={plotH} fill="rgba(15,23,42,0.5)" stroke="#1e293b" />
      {seriesData.map((arr, idx) => {
        const s = series[idx];
        const pts = arr
          .map((v, i) => {
            const x = padL + ((times[i] - tMin) / (tMax - tMin)) * plotW;
            const y = padT + (1 - (v - yMin) / (yMax - yMin)) * plotH;
            return `${x.toFixed(1)},${y.toFixed(1)}`;
          })
          .join(' ');
        return (
          <polyline
            key={s.label}
            fill="none"
            stroke={s.stroke}
            strokeWidth={s.width ?? 1.7}
            strokeDasharray={s.dash ? s.dash.join(',') : undefined}
            points={pts}
          />
        );
      })}
      <text x={padL - 4} y={padT + 9} textAnchor="end" fill="#94a3b8" fontSize="9" fontFamily="monospace">
        {formatAxisTick(yMax)}
      </text>
      <text x={padL - 4} y={padT + plotH} textAnchor="end" fill="#94a3b8" fontSize="9" fontFamily="monospace">
        {formatAxisTick(yMin)}
      </text>
      <text x={padL} y={height - 5} fill="#94a3b8" fontSize="9" fontFamily="monospace">
        {formatSimTime(tMin)}
      </text>
      <text x={padL + plotW} y={height - 5} textAnchor="end" fill="#94a3b8" fontSize="9" fontFamily="monospace">
        {formatSimTime(tMax)}
      </text>
    </svg>
  );
}

function TwinUPlotCard({
  title,
  subtitle,
  series,
  data,
  height = 175,
  yAxisLabel,
  headerRight,
}: {
  title: string;
  subtitle: string;
  series: SeriesConfig[];
  data: uPlot.AlignedData;
  height?: number;
  yAxisLabel?: string;
  headerRight?: React.ReactNode;
}) {
  const hostRef = useRef<HTMLDivElement | null>(null);
  const plotRef = useRef<uPlot | null>(null);
  const dataRef = useRef<uPlot.AlignedData>(data);
  dataRef.current = data;

  const [useFallback, setUseFallback] = useState(false);

  const seriesKey = useMemo(
    () => series.map((s) => `${s.label}|${s.stroke}|${(s.dash ?? []).join(',')}`).join(';'),
    [series],
  );

  useEffect(() => {
    const el = hostRef.current;
    if (!el) return;

    const width = Math.max(240, Math.floor(el.clientWidth || 420));
    const uSeries: uPlot.Series[] = [
      {
        label: 't',
        value: (_u, raw) => (raw == null ? '—' : formatSimTime(raw)),
      },
      ...series.map<uPlot.Series>((s) => ({
        label: s.label,
        stroke: s.stroke,
        width: s.width ?? 1.8,
        dash: s.dash,
        spanGaps: false,
        points: { show: false },
        value: (_u, raw) =>
          raw == null ? '—' : `${formatScientific(raw, 3)}${s.unit ? ` ${s.unit}` : ''}`,
      })),
    ];

    const opts: uPlot.Options = {
      width,
      height,
      cursor: {
        drag: { x: false, y: false },
        points: { size: 5 },
      },
      legend: { show: false },
      scales: {
        x: { time: false },
        y: { auto: true },
      },
      axes: [
        {
          stroke: '#94a3b8',
          font: '10px ui-monospace, SFMono-Regular, monospace',
          grid: { stroke: 'rgba(51, 65, 85, 0.45)', width: 1 },
          ticks: { stroke: 'rgba(71, 85, 105, 0.7)', width: 1, size: 4 },
          values: (_u, splits) => splits.map((v) => formatSimTime(v)),
        },
        {
          scale: 'y',
          label: yAxisLabel,
          labelFont: '10px ui-monospace, SFMono-Regular, monospace',
          labelSize: yAxisLabel ? 14 : 0,
          stroke: '#94a3b8',
          font: '10px ui-monospace, SFMono-Regular, monospace',
          size: 56,
          grid: { stroke: 'rgba(51, 65, 85, 0.45)', width: 1 },
          ticks: { stroke: 'rgba(71, 85, 105, 0.7)', width: 1, size: 4 },
          values: (_u, splits) => splits.map((v) => formatAxisTick(v)),
        },
      ],
      series: uSeries,
    };

    if (typeof window === 'undefined' || typeof window.matchMedia !== 'function') {
      setUseFallback(true);
      return undefined;
    }

    let cancelled = false;
    let ro: ResizeObserver | null = null;
    let plot: uPlot | null = null;

    import('uplot')
      .then(({ default: UPlotCtor }) => {
        if (cancelled || !hostRef.current) return;
        plot = new UPlotCtor(opts, dataRef.current, hostRef.current);
        plotRef.current = plot;
        setUseFallback(false);

        if (typeof ResizeObserver !== 'undefined') {
          ro = new ResizeObserver((entries) => {
            for (const entry of entries) {
              const w = Math.max(200, Math.floor(entry.contentRect.width));
              plotRef.current?.setSize({ width: w, height });
            }
          });
          ro.observe(hostRef.current);
        }
      })
      .catch(() => {
        if (!cancelled) {
          setUseFallback(true);
        }
      });

    return () => {
      cancelled = true;
      ro?.disconnect();
      plot?.destroy();
      plotRef.current = null;
    };
  }, [seriesKey, height, yAxisLabel]);

  // Update uPlot data without recreating the instance
  useEffect(() => {
    if (plotRef.current) {
      plotRef.current.setData(data);
    }
  }, [data]);

  const times = Array.from(data[0] as ArrayLike<number>);
  const yArrays = data.slice(1).map((arr) => Array.from(arr as ArrayLike<number>));

  return (
    <div className="rounded-xl border border-slate-800 bg-slate-900/75 p-3 flex flex-col gap-2">
      <div className="flex items-start justify-between gap-2">
        <div>
          <h4 className="text-xs font-semibold text-slate-100 flex items-center gap-1.5">
            <Activity className="w-3.5 h-3.5 text-cyan-400" />
            {title}
          </h4>
          <p className="text-[11px] text-slate-400">{subtitle}</p>
        </div>
        {headerRight}
      </div>

      {/* Compact inline legend */}
      <div className="flex flex-wrap items-center gap-x-3 gap-y-1 text-[10px] font-mono text-slate-300">
        {series.map((s) => (
          <span key={s.label} className="inline-flex items-center gap-1.5">
            <span
              className="inline-block w-4 h-0.5"
              style={{
                backgroundColor: s.dash ? 'transparent' : s.stroke,
                borderTop: s.dash ? `2px dashed ${s.stroke}` : undefined,
              }}
            />
            <span>{s.label}</span>
          </span>
        ))}
      </div>

      {useFallback ? (
        <SvgFallbackChart times={times} seriesData={yArrays} series={series} height={height} />
      ) : (
        <div ref={hostRef} className="w-full min-h-[175px]" />
      )}
    </div>
  );
}

export function TwinTelemetryChart({
  history,
  labelA,
  labelB,
  fieldShortLabel,
  fieldUnits,
}: TwinTelemetryChartProps) {
  const [rightMode, setRightMode] = useState<'error' | 'enstrophy'>('error');

  const energyData = useMemo<uPlot.AlignedData>(() => {
    const t = history.map((h) => h.time);
    const teA = history.map((h) => h.teA);
    const teB = history.map((h) => h.teB);
    const keA = history.map((h) => h.keA);
    const keB = history.map((h) => h.keB);
    return [t, teA, teB, keA, keB];
  }, [history]);

  const errorData = useMemo<uPlot.AlignedData>(() => {
    const t = history.map((h) => h.time);
    const l2 = history.map((h) => h.l2Abs);
    const lInf = history.map((h) => h.lInf);
    return [t, l2, lInf];
  }, [history]);

  const enstrophyData = useMemo<uPlot.AlignedData>(() => {
    const t = history.map((h) => h.time);
    const zA = history.map((h) => h.enstrophyA);
    const zB = history.map((h) => h.enstrophyB);
    return [t, zA, zB];
  }, [history]);

  const energySeries = useMemo<SeriesConfig[]>(
    () => [
      { label: `TE_A (${labelA})`, stroke: '#22d3ee', width: 2, unit: 'J' },
      { label: `TE_B (${labelB})`, stroke: '#fbbf24', dash: [6, 4], width: 2, unit: 'J' },
      { label: 'KE_A', stroke: '#34d399', width: 1.5, unit: 'J' },
      { label: 'KE_B', stroke: '#fb7185', dash: [4, 3], width: 1.5, unit: 'J' },
    ],
    [labelA, labelB],
  );

  const errorSeries = useMemo<SeriesConfig[]>(
    () => [
      {
        label: `L₂(${fieldShortLabel}_A − ${fieldShortLabel}_B)`,
        stroke: '#a78bfa',
        width: 2,
        unit: fieldUnits,
      },
      {
        label: `L∞(${fieldShortLabel}_A − ${fieldShortLabel}_B)`,
        stroke: '#f472b6',
        dash: [5, 4],
        width: 1.6,
        unit: fieldUnits,
      },
    ],
    [fieldShortLabel, fieldUnits],
  );

  const enstrophySeries = useMemo<SeriesConfig[]>(
    () => [
      { label: `Enstrophy_A (${labelA})`, stroke: '#38bdf8', width: 2, unit: 'm²/s²' },
      { label: `Enstrophy_B (${labelB})`, stroke: '#f59e0b', dash: [6, 4], width: 2, unit: 'm²/s²' },
    ],
    [labelA, labelB],
  );

  return (
    <div className="grid grid-cols-1 lg:grid-cols-2 gap-3" data-testid="twin-telemetry-charts">
      <TwinUPlotCard
        title="Energy Drift: TE_A vs TE_B & KE_A vs KE_B"
        subtitle="Solid = Model A, Dashed = Model B (compare dissipation & conservation)"
        series={energySeries}
        data={energyData}
        yAxisLabel="Energy [J]"
      />

      <TwinUPlotCard
        title={
          rightMode === 'error'
            ? `Difference Growth: L₂ & L∞ (${fieldShortLabel}_A − ${fieldShortLabel}_B)`
            : 'Enstrophy Drift: Enstrophy_A vs Enstrophy_B'
        }
        subtitle={
          rightMode === 'error'
            ? 'RMS L₂ and peak L∞ discrepancy across wet cells over time'
            : 'Domain-integrated vorticity variance (highlights viscous & upwind damping)'
        }
        series={rightMode === 'error' ? errorSeries : enstrophySeries}
        data={rightMode === 'error' ? errorData : enstrophyData}
        yAxisLabel={rightMode === 'error' ? `Δ [${fieldUnits}]` : 'Enstrophy'}
        headerRight={
          <div className="inline-flex rounded-md border border-slate-700 bg-slate-950/80 p-0.5 text-[10px]">
            <button
              type="button"
              onClick={() => setRightMode('error')}
              className={`px-2 py-0.5 rounded transition-colors ${
                rightMode === 'error'
                  ? 'bg-violet-500/25 text-violet-200 font-semibold'
                  : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              L₂ / L∞
            </button>
            <button
              type="button"
              onClick={() => setRightMode('enstrophy')}
              className={`px-2 py-0.5 rounded transition-colors ${
                rightMode === 'enstrophy'
                  ? 'bg-cyan-500/25 text-cyan-200 font-semibold'
                  : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              Enstrophy
            </button>
          </div>
        }
      />
    </div>
  );
}
