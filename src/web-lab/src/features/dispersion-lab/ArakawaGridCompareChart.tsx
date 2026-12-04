import { useMemo, useState } from 'react';
import { AlertCircle } from 'lucide-react';
import {
  computeDispersionCut,
  gravityWaveSpeed,
  rossbyRadius,
  type ArakawaGrid,
  type CutDirection,
  type DispersionParams,
  type DispersionPoint,
} from './spectralMath';

export type DispersionMetric = 'omega' | 'cp' | 'cg';

export interface ArakawaGridCompareChartProps {
  params: DispersionParams;
  activeGrid?: ArakawaGrid;
  onSelectGrid?: (grid: ArakawaGrid) => void;
}

const GRID_STYLES: Record<
  ArakawaGrid,
  { label: string; color: string; strokeWidth: number; dash?: string }
> = {
  A: { label: 'Arakawa A (Collocated)', color: '#fb7185', strokeWidth: 1.75 },
  B: { label: 'Arakawa B (Corner u,v)', color: '#fbbf24', strokeWidth: 1.75 },
  C: { label: 'Arakawa C (SHEL Staggered)', color: '#22d3ee', strokeWidth: 3 },
  D: { label: 'Arakawa D (Vorticity)', color: '#a78bfa', strokeWidth: 1.75 },
};

const METRIC_META: Record<
  DispersionMetric,
  { label: string; yLabel: string; description: string }
> = {
  omega: {
    label: 'ω / ω_max',
    yLabel: 'ω / ω_exact(π)',
    description: 'Normalized angular frequency across wavenumber θ = kΔx ∈ [0, π]',
  },
  cp: {
    label: 'c_p / c_exact',
    yLabel: 'c_p / c_p,exact',
    description: 'Numerical-to-exact phase speed ratio (1.0 = zero phase error)',
  },
  cg: {
    label: 'c_g / c',
    yLabel: 'c_g / √(gH)',
    description: 'Normalized group velocity ∂ω/∂k (0 or negative = trapped / reversed energy!)',
  },
};

const NUM_POINTS = 120;
const SVG_W = 580;
const SVG_H = 300;
const PAD = { top: 20, right: 24, bottom: 42, left: 54 };
const PLOT_W = SVG_W - PAD.left - PAD.right;
const PLOT_H = SVG_H - PAD.top - PAD.bottom;

export function ArakawaGridCompareChart({
  params,
  activeGrid = 'C',
  onSelectGrid,
}: ArakawaGridCompareChartProps) {
  const [metric, setMetric] = useState<DispersionMetric>('cg');
  const [direction, setDirection] = useState<CutDirection>('axial');
  const [hoverIdx, setHoverIdx] = useState<number | null>(null);

  const rdOverDx = useMemo(() => {
    const rd = rossbyRadius(params.f, params.g, params.H);
    return Number.isFinite(rd) ? rd / params.dx : Infinity;
  }, [params.f, params.g, params.H, params.dx]);

  const cuts = useMemo(() => {
    const grids: ArakawaGrid[] = ['A', 'B', 'C', 'D'];
    const result = {} as Record<ArakawaGrid, DispersionPoint[]>;
    for (const g of grids) {
      result[g] = computeDispersionCut(g, direction, params, NUM_POINTS);
    }
    return result;
  }, [direction, params.dx, params.H, params.g, params.f]);

  const c = gravityWaveSpeed(params.g, params.H);
  const omegaMaxExact = cuts.C[NUM_POINTS]?.omegaExact || 1;

  const extractY = (pt: DispersionPoint, isExact: boolean): number => {
    if (metric === 'omega') {
      return (isExact ? pt.omegaExact : pt.omega) / (omegaMaxExact > 1e-15 ? omegaMaxExact : 1);
    }
    if (metric === 'cp') {
      return isExact ? 1 : pt.cpRatio;
    }
    // metric === 'cg'
    return isExact ? (c > 1e-12 ? pt.cgExact / c : 0) : pt.cgOverC;
  };

  const { yMin, yMax } = useMemo(() => {
    if (metric === 'omega') return { yMin: 0, yMax: 1.08 };
    if (metric === 'cp') return { yMin: 0, yMax: 1.2 };
    // Group velocity can go negative (A-grid past π/2, or C-grid when R_d/Δx < 0.5)
    let minV = -0.15;
    let maxV = 1.1;
    for (const g of ['A', 'B', 'C', 'D'] as ArakawaGrid[]) {
      for (const pt of cuts[g]) {
        if (pt.cgOverC < minV) minV = pt.cgOverC;
        if (pt.cgOverC > maxV) maxV = pt.cgOverC;
      }
    }
    return {
      yMin: Math.max(-1.2, Math.floor((minV - 0.08) * 10) / 10),
      yMax: Math.min(1.5, Math.ceil((maxV + 0.08) * 10) / 10),
    };
  }, [metric, cuts]);

  const xScale = (thetaOverPi: number) => PAD.left + thetaOverPi * PLOT_W;
  const yScale = (v: number) => {
    const clamped = Math.max(yMin, Math.min(yMax, v));
    return PAD.top + ((yMax - clamped) / (yMax - yMin)) * PLOT_H;
  };

  const buildPath = (points: DispersionPoint[], isExact: boolean): string => {
    return points
      .map((pt, idx) => {
        const x = xScale(pt.thetaOverPi);
        const y = yScale(extractY(pt, isExact));
        return `${idx === 0 ? 'M' : 'L'}${x.toFixed(2)},${y.toFixed(2)}`;
      })
      .join(' ');
  };

  const exactPath = useMemo(() => buildPath(cuts.C, true), [cuts.C, metric, yMin, yMax]);
  const gridPaths = useMemo(
    () => ({
      A: buildPath(cuts.A, false),
      B: buildPath(cuts.B, false),
      C: buildPath(cuts.C, false),
      D: buildPath(cuts.D, false),
    }),
    [cuts, metric, yMin, yMax],
  );

  const yTicks = useMemo(() => {
    const count = 5;
    const arr: number[] = [];
    for (let i = 0; i <= count; i += 1) {
      arr.push(yMin + ((yMax - yMin) * i) / count);
    }
    return arr;
  }, [yMin, yMax]);

  const aEndPt = cuts.A[NUM_POINTS];
  const aEndY = yScale(extractY(aEndPt, false));
  const hoveredPt = hoverIdx !== null ? cuts.C[hoverIdx] : null;

  const handleMouseMove = (e: React.MouseEvent<SVGSVGElement>) => {
    const rect = e.currentTarget.getBoundingClientRect();
    const svgX = ((e.clientX - rect.left) / rect.width) * SVG_W;
    const rel = (svgX - PAD.left) / PLOT_W;
    if (rel < 0 || rel > 1) {
      setHoverIdx(null);
      return;
    }
    setHoverIdx(Math.round(rel * NUM_POINTS));
  };

  return (
    <div className="flex flex-col rounded-xl border border-slate-800 bg-slate-900/80 p-4">
      {/* Header + Controls */}
      <div className="mb-3 flex flex-wrap items-center justify-between gap-2">
        <div>
          <h3 className="text-xs font-semibold uppercase tracking-wider text-cyan-300">
            Arakawa A / B / C / D Dispersion Comparison
          </h3>
          <p className="text-[11px] text-slate-400">{METRIC_META[metric].description}</p>
        </div>

        <div className="flex flex-wrap items-center gap-1.5">
          {/* Metric toggle */}
          <div className="flex rounded-lg border border-slate-700/80 bg-slate-950/70 p-0.5 text-[11px]">
            {(['omega', 'cp', 'cg'] as DispersionMetric[]).map((m) => (
              <button
                key={m}
                type="button"
                onClick={() => setMetric(m)}
                className={`rounded-md px-2 py-1 font-mono transition-colors ${
                  metric === m
                    ? 'bg-cyan-500/20 font-semibold text-cyan-200'
                    : 'text-slate-400 hover:text-slate-200'
                }`}
              >
                {METRIC_META[m].label}
              </button>
            ))}
          </div>

          {/* Direction toggle */}
          <div className="flex rounded-lg border border-slate-700/80 bg-slate-950/70 p-0.5 text-[11px]">
            <button
              type="button"
              onClick={() => setDirection('axial')}
              className={`rounded-md px-2 py-1 transition-colors ${
                direction === 'axial'
                  ? 'bg-violet-500/20 font-semibold text-violet-200'
                  : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              Axial (θ_y=0)
            </button>
            <button
              type="button"
              onClick={() => setDirection('diagonal')}
              className={`rounded-md px-2 py-1 transition-colors ${
                direction === 'diagonal'
                  ? 'bg-violet-500/20 font-semibold text-violet-200'
                  : 'text-slate-400 hover:text-slate-200'
              }`}
            >
              Diagonal (θ_x=θ_y)
            </button>
          </div>
        </div>
      </div>

      {/* SVG Plot */}
      <div className="relative w-full">
        <svg
          viewBox={`0 0 ${SVG_W} ${SVG_H}`}
          className="h-auto w-full select-none"
          onMouseMove={handleMouseMove}
          onMouseLeave={() => setHoverIdx(null)}
        >
          {/* Plot background */}
          <rect
            x={PAD.left}
            y={PAD.top}
            width={PLOT_W}
            height={PLOT_H}
            fill="#020617"
            stroke="#1e293b"
            strokeWidth={1}
            rx={4}
          />

          {/* Horizontal gridlines */}
          {yTicks.map((tv) => {
            const y = yScale(tv);
            const isZero = Math.abs(tv) < 1e-6;
            return (
              <g key={tv.toFixed(3)}>
                <line
                  x1={PAD.left}
                  y1={y}
                  x2={PAD.left + PLOT_W}
                  y2={y}
                  stroke={isZero ? '#475569' : '#1e293b'}
                  strokeWidth={isZero ? 1.2 : 1}
                  strokeDasharray={isZero ? undefined : '3,3'}
                />
                <text
                  x={PAD.left - 8}
                  y={y + 3.5}
                  textAnchor="end"
                  className="fill-slate-400 font-mono text-[10px]"
                >
                  {tv.toFixed(2)}
                </text>
              </g>
            );
          })}

          {/* Explicit y=0 line if not on a tick */}
          {yMin < 0 && yMax > 0 && (
            <line
              x1={PAD.left}
              y1={yScale(0)}
              x2={PAD.left + PLOT_W}
              y2={yScale(0)}
              stroke="#64748b"
              strokeWidth={1}
              strokeDasharray="4,3"
            />
          )}

          {/* Vertical gridlines at 0, π/4, π/2, 3π/4, π */}
          {[0, 0.25, 0.5, 0.75, 1].map((frac) => {
            const x = xScale(frac);
            const label =
              frac === 0
                ? '0'
                : frac === 0.25
                  ? 'π/4'
                  : frac === 0.5
                    ? 'π/2'
                    : frac === 0.75
                      ? '3π/4'
                      : 'π (2Δx)';
            return (
              <g key={frac}>
                <line
                  x1={x}
                  y1={PAD.top}
                  x2={x}
                  y2={PAD.top + PLOT_H}
                  stroke="#1e293b"
                  strokeWidth={1}
                  strokeDasharray="3,3"
                />
                <text
                  x={x}
                  y={PAD.top + PLOT_H + 16}
                  textAnchor={frac === 1 ? 'end' : frac === 0 ? 'start' : 'middle'}
                  className="fill-slate-400 font-mono text-[10px]"
                >
                  {label}
                </text>
              </g>
            );
          })}

          {/* Axis Titles */}
          <text
            x={PAD.left + PLOT_W / 2}
            y={SVG_H - 6}
            textAnchor="middle"
            className="fill-slate-300 text-[11px] font-medium"
          >
            Dimensionless Wavenumber θ = k Δx
          </text>
          <text
            x={14}
            y={PAD.top + PLOT_H / 2}
            textAnchor="middle"
            transform={`rotate(-90, 14, ${PAD.top + PLOT_H / 2})`}
            className="fill-slate-300 font-mono text-[11px]"
          >
            {METRIC_META[metric].yLabel}
          </text>

          {/* Exact Continuous Curve */}
          <path
            d={exactPath}
            fill="none"
            stroke="#e2e8f0"
            strokeWidth={1.6}
            strokeDasharray="6,4"
            opacity={0.85}
          />

          {/* Arakawa A, B, D curves first, then C on top */}
          {(['A', 'B', 'D', 'C'] as ArakawaGrid[]).map((g) => {
            const style = GRID_STYLES[g];
            const isSelected = g === activeGrid;
            return (
              <path
                key={g}
                d={gridPaths[g]}
                fill="none"
                stroke={style.color}
                strokeWidth={g === 'C' ? 3 : isSelected ? 2.5 : style.strokeWidth}
                opacity={g === 'C' || isSelected ? 1 : 0.78}
              />
            );
          })}

          {/* 2Δx Checkerboard Callout on A-grid at θ = π */}
          <g>
            <circle
              cx={xScale(1)}
              cy={aEndY}
              r={4.5}
              fill="#fb7185"
              stroke="#020617"
              strokeWidth={1.5}
            />
            <rect
              x={xScale(1) - 168}
              y={Math.max(PAD.top + 6, Math.min(PAD.top + PLOT_H - 36, aEndY - 34))}
              width={160}
              height={28}
              rx={5}
              fill="#1e1b2e"
              stroke="#fb7185"
              strokeWidth={1}
              opacity={0.94}
            />
            <text
              x={xScale(1) - 160}
              y={Math.max(PAD.top + 18, Math.min(PAD.top + PLOT_H - 24, aEndY - 22))}
              className="fill-rose-300 font-mono text-[9.5px] font-semibold"
            >
              2Δx Checkerboard Trap
            </text>
            <text
              x={xScale(1) - 160}
              y={Math.max(PAD.top + 29, Math.min(PAD.top + PLOT_H - 13, aEndY - 11))}
              className="fill-slate-300 font-mono text-[9px]"
            >
              A-grid: c_g(π) = 0, ω_A = f
            </text>
          </g>

          {/* Interactive Hover Crosshair */}
          {hoverIdx !== null && hoveredPt && (
            <g>
              <line
                x1={xScale(hoveredPt.thetaOverPi)}
                y1={PAD.top}
                x2={xScale(hoveredPt.thetaOverPi)}
                y2={PAD.top + PLOT_H}
                stroke="#94a3b8"
                strokeWidth={1}
                strokeDasharray="2,2"
              />
              {(['A', 'B', 'C', 'D'] as ArakawaGrid[]).map((g) => {
                const pt = cuts[g][hoverIdx];
                return (
                  <circle
                    key={g}
                    cx={xScale(pt.thetaOverPi)}
                    cy={yScale(extractY(pt, false))}
                    r={g === 'C' ? 4 : 3}
                    fill={GRID_STYLES[g].color}
                    stroke="#020617"
                    strokeWidth={1}
                  />
                );
              })}
            </g>
          )}
        </svg>
      </div>

      {/* Interactive Legend + Live Hover Readout */}
      <div className="mt-2.5 flex flex-wrap items-center justify-between gap-2 border-t border-slate-800/80 pt-2.5 text-[11px]">
        <div className="flex flex-wrap items-center gap-2">
          <span className="inline-flex items-center gap-1.5 text-slate-300">
            <span className="inline-block h-0.5 w-4 border-t-2 border-dashed border-slate-200" />
            Exact
          </span>
          {(['A', 'B', 'C', 'D'] as ArakawaGrid[]).map((g) => {
            const st = GRID_STYLES[g];
            const val = hoverIdx !== null ? extractY(cuts[g][hoverIdx], false) : null;
            return (
              <button
                key={g}
                type="button"
                onClick={() => onSelectGrid?.(g)}
                className={`inline-flex items-center gap-1.5 rounded-md border px-2 py-0.5 transition-colors ${
                  activeGrid === g
                    ? 'border-cyan-500/60 bg-cyan-500/10 text-slate-100'
                    : 'border-slate-800 bg-slate-950/60 text-slate-300 hover:border-slate-700'
                }`}
              >
                <span
                  className="inline-block h-2 w-2 rounded-full"
                  style={{ backgroundColor: st.color }}
                />
                <span className="font-mono font-semibold">{g}</span>
                {val !== null && <span className="font-mono text-slate-400">{val.toFixed(3)}</span>}
              </button>
            );
          })}
        </div>

        <div className="flex items-center gap-1.5 text-[11px] text-slate-400">
          <AlertCircle className="h-3.5 w-3.5 text-cyan-400" />
          {Number.isFinite(rdOverDx) && rdOverDx < 0.5 ? (
            <span className="text-amber-300">
              Coarse regime (R_d/Δx = {rdOverDx.toFixed(2)} &lt; 0.5): B-grid beats C-grid!
            </span>
          ) : (
            <span>
              Resolved regime (R_d/Δx ={' '}
              {Number.isFinite(rdOverDx) ? rdOverDx.toFixed(1) : '∞'}): C-grid monotonic, zero 2Δx
              mode.
            </span>
          )}
        </div>
      </div>
    </div>
  );
}
