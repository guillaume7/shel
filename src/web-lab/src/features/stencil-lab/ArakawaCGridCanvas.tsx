import { useMemo } from 'react';
import type {
  EvaluatedStencil,
  StaggerGridKind,
  StencilArrow,
  StencilContributor,
  TimeLevelTag,
} from '../../contracts';
import { KatexMath } from '../lexicon/KatexMath';
import { decodeBoundaryMask } from './stencilGenerator';

export interface ArakawaCGridCanvasProps {
  stencil: EvaluatedStencil;
  hoveredId: string | null;
  selectedId: string | null;
  onHoverChange: (id: string | null) => void;
  onSelectChange: (id: string | null) => void;
}

const BASE_CELL_SIZE = 128;
const ORIGIN_X = 270;
const ORIGIN_Y = 230;

const GRID_COLOR: Record<StaggerGridKind, { fill: string; stroke: string; text: string }> = {
  T: { fill: '#06b6d4', stroke: '#67e8f9', text: '#ecfeff' },
  U: { fill: '#8b5cf6', stroke: '#c4b5fd', text: '#f5f3ff' },
  V: { fill: '#f59e0b', stroke: '#fcd34d', text: '#fffbeb' },
  W: { fill: '#f43f5e', stroke: '#fda4af', text: '#fff1f2' },
};

const TIME_BADGE_COLOR: Record<TimeLevelTag, string> = {
  'n-1': '#fbbf24',
  n: '#38bdf8',
  'n+1': '#34d399',
  avg: '#c084fc',
};

const ARROW_COLOR: Record<StencilArrow['kind'], string> = {
  flux: '#22d3ee',
  gradient: '#fb7185',
  radiation: '#34d399',
  coriolis: '#f59e0b',
  diffusion: '#a78bfa',
};

function renderNodeMarker(
  grid: StaggerGridKind,
  x: number,
  y: number,
  radius: number,
  fill: string,
  stroke: string,
  strokeWidth: number,
  opacity: number,
) {
  switch (grid) {
    case 'T':
      return (
        <circle
          cx={x}
          cy={y}
          r={radius}
          fill={fill}
          stroke={stroke}
          strokeWidth={strokeWidth}
          opacity={opacity}
        />
      );
    case 'U':
      // Horizontal pill/triangle-ended bar for U-face
      return (
        <polygon
          points={`${x - radius - 2},${y - radius * 0.72} ${x + radius * 0.4},${y - radius * 0.72} ${x + radius + 4},${y} ${x + radius * 0.4},${y + radius * 0.72} ${x - radius - 2},${y + radius * 0.72}`}
          fill={fill}
          stroke={stroke}
          strokeWidth={strokeWidth}
          opacity={opacity}
        />
      );
    case 'V':
      // Vertical upward chevron/bar for V-face
      return (
        <polygon
          points={`${x},${y - radius - 4} ${x + radius * 0.75},${y - radius * 0.35} ${x + radius * 0.75},${y + radius + 2} ${x - radius * 0.75},${y + radius + 2} ${x - radius * 0.75},${y - radius * 0.35}`}
          fill={fill}
          stroke={stroke}
          strokeWidth={strokeWidth}
          opacity={opacity}
        />
      );
    case 'W':
      // Diamond for W-corner
      return (
        <polygon
          points={`${x},${y - radius - 2} ${x + radius + 2},${y} ${x},${y + radius + 2} ${x - radius - 2},${y}`}
          fill={fill}
          stroke={stroke}
          strokeWidth={strokeWidth}
          opacity={opacity}
        />
      );
  }
}

export function ArakawaCGridCanvas({
  stencil,
  hoveredId,
  selectedId,
  onHoverChange,
  onSelectChange,
}: ArakawaCGridCanvasProps) {
  const decoded = useMemo(
    () => decodeBoundaryMask(stencil.query.boundaryMask),
    [stencil.query.boundaryMask],
  );

  // Adaptive grid half-extent (radius 1 -> 3x3, radius 2 -> 5x5, radius 3 -> 7x7)
  const gridRadius = useMemo(() => {
    let maxCoord = 1;
    for (const c of stencil.contributors) {
      maxCoord = Math.max(maxCoord, Math.ceil(Math.abs(c.dx)), Math.ceil(Math.abs(c.dy)));
    }
    for (const a of stencil.arrows) {
      maxCoord = Math.max(
        maxCoord,
        Math.ceil(Math.abs(a.fromDx)),
        Math.ceil(Math.abs(a.fromDy)),
        Math.ceil(Math.abs(a.toDx)),
        Math.ceil(Math.abs(a.toDy)),
      );
    }
    return Math.min(4, Math.max(1, maxCoord));
  }, [stencil.contributors, stencil.arrows]);

  const gridSpan = 2 * gridRadius + 1;
  const cellSize = gridRadius === 1 ? BASE_CELL_SIZE : Math.floor(388 / gridSpan);
  const scale = cellSize / BASE_CELL_SIZE;
  const gridIndices = useMemo(
    () => Array.from({ length: gridSpan }, (_, idx) => idx - gridRadius),
    [gridSpan, gridRadius],
  );
  const toSvg = (dx: number, dy: number): { x: number; y: number } => ({
    x: ORIGIN_X + dx * cellSize,
    y: ORIGIN_Y - dy * cellSize,
  });

  // Deduplicate co-located contributors slightly so stacked nodes remain readable & clickable
  const positionedContributors = useMemo(() => {
    const coordCount = new Map<string, number>();
    return stencil.contributors.map((c) => {
      const key = `${c.dx.toFixed(2)},${c.dy.toFixed(2)}`;
      const seen = coordCount.get(key) ?? 0;
      coordCount.set(key, seen + 1);
      const base = {
        x: ORIGIN_X + c.dx * cellSize,
        y: ORIGIN_Y - c.dy * cellSize,
      };
      // Small deterministic radial offset if two contributors share exact coordinate (e.g. η and H on (0,0))
      const offsetX = seen === 0 ? 0 : (seen % 2 === 1 ? -22 : 22) * scale;
      const offsetY = seen === 0 ? 0 : -18 * scale;
      return { contributor: c, x: base.x + offsetX, y: base.y + offsetY };
    });
  }, [stencil.contributors, cellSize, scale]);

  const activeFocusId = hoveredId ?? selectedId;

  const inspectedContributor: StencilContributor | null = useMemo(() => {
    if (!activeFocusId) return null;
    return stencil.contributors.find((c) => c.id === activeFocusId) ?? null;
  }, [activeFocusId, stencil.contributors]);

  const inspectedArrow: StencilArrow | null = useMemo(() => {
    if (!activeFocusId) return null;
    return stencil.arrows.find((a) => a.id === activeFocusId) ?? null;
  }, [activeFocusId, stencil.arrows]);

  const targetSvg = toSvg(stencil.targetNode.dx, stencil.targetNode.dy);

  // Determine which cells in the adaptive neighborhood are shaded as land (closed) or dry (dry_wet)
  const cellDecor = (ci: number, cj: number): 'water' | 'land' | 'dry' | 'open_ext' => {
    if (stencil.query.topology === 'inner') return 'water';
    const isEastSide = ci >= 1 && decoded.east;
    const isWestSide = ci <= -1 && decoded.west;
    const isNorthSide = cj >= 1 && decoded.north;
    const isSouthSide = cj <= -1 && decoded.south;
    if (isEastSide || isWestSide || isNorthSide || isSouthSide) {
      if (stencil.query.topology === 'closed') return 'land';
      if (stencil.query.topology === 'dry_wet') return 'dry';
      if (stencil.query.topology === 'open') return 'open_ext';
    }
    return 'water';
  };

  return (
    <div className="space-y-3 rounded-xl border border-slate-800 bg-slate-900/60 p-4">
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div>
          <h3 className="text-xs font-semibold tracking-wider text-slate-200 uppercase">
            2D Arakawa C-Grid Stencil Diagram ({gridSpan}×{gridSpan} Adaptive Cell Neighborhood)
          </h3>
          <p className="text-[11px] text-slate-400">{stencil.topologySummary}</p>
        </div>
        <div className="flex flex-wrap items-center gap-2 text-[10px] font-mono text-slate-400">
          <span className="inline-flex items-center gap-1">
            <span className="inline-block h-2.5 w-2.5 rounded-full bg-cyan-400" /> T (η,H,C)
          </span>
          <span className="inline-flex items-center gap-1">
            <span className="inline-block h-2.5 w-3 rounded-sm bg-violet-500" /> U (u)
          </span>
          <span className="inline-flex items-center gap-1">
            <span className="inline-block h-3 w-2.5 rounded-sm bg-amber-500" /> V (v)
          </span>
          <span className="inline-flex items-center gap-1">
            <span className="inline-block h-2.5 w-2.5 rotate-45 bg-rose-500" /> W (ζ,q)
          </span>
        </div>
      </div>

      {/* Main SVG Viewport */}
      <div className="overflow-hidden rounded-lg border border-slate-800 bg-slate-950">
        <svg
          viewBox="0 0 540 460"
          className="h-auto w-full select-none"
          role="img"
          aria-label={`Arakawa C-Grid stencil diagram for ${stencil.title}`}
        >
          <defs>
            {/* Closed land diagonal hatch */}
            <pattern id="hatch-land" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(45)">
              <rect width="10" height="10" fill="#1e293b" />
              <line x1="0" y1="0" x2="0" y2="10" stroke="#475569" strokeWidth="2.5" />
            </pattern>
            {/* Dry shoreline sand hatch */}
            <pattern id="hatch-dry" width="10" height="10" patternUnits="userSpaceOnUse" patternTransform="rotate(-45)">
              <rect width="10" height="10" fill="#451a03" fillOpacity="0.45" />
              <line x1="0" y1="0" x2="0" y2="10" stroke="#d97706" strokeOpacity="0.5" strokeWidth="2" />
            </pattern>
            {/* Open exterior ocean tint */}
            <pattern id="hatch-open" width="14" height="14" patternUnits="userSpaceOnUse">
              <rect width="14" height="14" fill="#083344" fillOpacity="0.28" />
              <circle cx="7" cy="7" r="1" fill="#22d3ee" fillOpacity="0.3" />
            </pattern>

            {/* Arrowhead markers per kind */}
            {(Object.keys(ARROW_COLOR) as Array<StencilArrow['kind']>).map((kind) => (
              <marker
                key={kind}
                id={`arrow-head-${kind}`}
                viewBox="0 0 10 10"
                refX="8"
                refY="5"
                markerWidth="6"
                markerHeight="6"
                orient="auto-start-reverse"
              >
                <path d="M 0 1.5 L 10 5 L 0 8.5 z" fill={ARROW_COLOR[kind]} />
              </marker>
            ))}
            <marker
              id="arrow-head-inactive"
              viewBox="0 0 10 10"
              refX="8"
              refY="5"
              markerWidth="6"
              markerHeight="6"
              orient="auto-start-reverse"
            >
              <path d="M 0 1.5 L 10 5 L 0 8.5 z" fill="#475569" />
            </marker>
          </defs>

          {/* Adaptive C-grid cells (3x3, 5x5, or 7x7) */}
          {gridIndices.map((cj) =>
            gridIndices.map((ci) => {
              const center = toSvg(ci, cj);
              const x0 = center.x - cellSize / 2;
              const y0 = center.y - cellSize / 2;
              const decor = cellDecor(ci, cj);
              const fill =
                decor === 'land'
                  ? 'url(#hatch-land)'
                  : decor === 'dry'
                    ? 'url(#hatch-dry)'
                    : decor === 'open_ext'
                      ? 'url(#hatch-open)'
                      : ci === 0 && cj === 0
                        ? '#0f172a'
                        : '#0b1120';

              const fmtIdx = (axis: 'i' | 'j', off: number) =>
                off === 0 ? axis : off > 0 ? `${axis}+${off}` : `${axis}${off}`;
              const coordText = `(${fmtIdx('i', ci)},${fmtIdx('j', cj)})`;

              return (
                <g key={`cell-${ci}-${cj}`}>
                  <rect
                    x={x0}
                    y={y0}
                    width={cellSize}
                    height={cellSize}
                    fill={fill}
                    stroke={ci === 0 && cj === 0 ? '#334155' : '#1e293b'}
                    strokeWidth={ci === 0 && cj === 0 ? 1.8 : 1}
                  />
                  <text
                    x={x0 + (gridRadius >= 3 ? 3 : 7)}
                    y={y0 + (gridRadius >= 3 ? 11 : 15)}
                    fontSize={gridRadius >= 3 ? '7.5' : gridRadius === 2 ? '8.5' : '10'}
                    fontFamily="ui-monospace, SFMono-Regular, monospace"
                    fill={ci === 0 && cj === 0 ? '#94a3b8' : '#475569'}
                  >
                    {coordText}
                  </text>
                  {gridRadius <= 2 && decor === 'land' && (
                    <text
                      x={center.x}
                      y={y0 + cellSize - 8}
                      textAnchor="middle"
                      fontSize={gridRadius === 2 ? '7.5' : '9'}
                      fontFamily="ui-monospace, monospace"
                      fill="#94a3b8"
                    >
                      LAND
                    </text>
                  )}
                  {gridRadius <= 2 && decor === 'dry' && (
                    <text
                      x={center.x}
                      y={y0 + cellSize - 8}
                      textAnchor="middle"
                      fontSize={gridRadius === 2 ? '7.5' : '9'}
                      fontFamily="ui-monospace, monospace"
                      fill="#fbbf24"
                    >
                      DRY
                    </text>
                  )}
                  {gridRadius <= 2 && decor === 'open_ext' && (
                    <text
                      x={center.x}
                      y={y0 + cellSize - 8}
                      textAnchor="middle"
                      fontSize={gridRadius === 2 ? '7.5' : '9'}
                      fontFamily="ui-monospace, monospace"
                      fill="#22d3ee"
                      opacity="0.7"
                    >
                      EXTERIOR
                    </text>
                  )}
                </g>
              );
            }),
          )}

          {/* Subtle W-corner reference dots on center cell corners */}
          {[
            [-0.5, 0.5],
            [0.5, 0.5],
            [-0.5, -0.5],
            [0.5, -0.5],
          ].map(([wx, wy], i) => {
            const p = toSvg(wx, wy);
            return (
              <polygon
                key={`w-ref-${i}`}
                points={`${p.x},${p.y - 4} ${p.x + 4},${p.y} ${p.x},${p.y + 4} ${p.x - 4},${p.y}`}
                fill="#334155"
                opacity="0.6"
              />
            );
          })}

          {/* Boundary Segments on Center Cell (i,j) edges */}
          {stencil.boundarySegments.map((seg) => {
            const half = cellSize / 2;
            const c = toSvg(0, 0);
            let x1 = c.x - half;
            let y1 = c.y - half;
            let x2 = c.x + half;
            let y2 = c.y - half;
            if (seg.edge === 'south') {
              y1 = c.y + half;
              y2 = c.y + half;
            } else if (seg.edge === 'east') {
              x1 = c.x + half;
              y1 = c.y - half;
              x2 = c.x + half;
              y2 = c.y + half;
            } else if (seg.edge === 'west') {
              x1 = c.x - half;
              y1 = c.y - half;
              x2 = c.x - half;
              y2 = c.y + half;
            }

            const stroke =
              seg.kind === 'closed_noslip'
                ? '#f59e0b'
                : seg.kind === 'closed_freeslip'
                  ? '#38bdf8'
                  : seg.kind === 'open'
                    ? '#22d3ee'
                    : '#fb923c';

            const dash =
              seg.kind === 'closed_noslip'
                ? undefined
                : seg.kind === 'closed_freeslip'
                  ? '10 5'
                  : seg.kind === 'open'
                    ? '6 4'
                    : '4 3';

            return (
              <g key={`seg-${seg.edge}`}>
                {seg.kind === 'open' && (
                  <line
                    x1={x1}
                    y1={y1}
                    x2={x2}
                    y2={y2}
                    stroke="#22d3ee"
                    strokeWidth={11}
                    strokeOpacity={0.18}
                    strokeLinecap="round"
                  />
                )}
                <line
                  x1={x1}
                  y1={y1}
                  x2={x2}
                  y2={y2}
                  stroke={stroke}
                  strokeWidth={seg.kind === 'closed_noslip' ? 6 : 4.5}
                  strokeDasharray={dash}
                  strokeLinecap="round"
                />
              </g>
            );
          })}

          {/* Flux / Gradient / Radiation / Coriolis / Diffusion Arrows */}
          {stencil.arrows.map((arrow) => {
            const p1 = toSvg(arrow.fromDx, arrow.fromDy);
            const p2 = toSvg(arrow.toDx, arrow.toDy);
            const midX = (p1.x + p2.x) / 2;
            const midY = (p1.y + p2.y) / 2;
            const isHighlighted = activeFocusId === arrow.id;
            const isDimmed = activeFocusId !== null && !isHighlighted;
            const color = arrow.active ? ARROW_COLOR[arrow.kind] : '#475569';

            return (
              <g
                key={arrow.id}
                className="cursor-pointer"
                opacity={isDimmed ? 0.35 : 1}
                onMouseEnter={() => onHoverChange(arrow.id)}
                onMouseLeave={() => onHoverChange(null)}
                onClick={() => onSelectChange(selectedId === arrow.id ? null : arrow.id)}
              >
                <line
                  x1={p1.x}
                  y1={p1.y}
                  x2={p2.x}
                  y2={p2.y}
                  stroke={color}
                  strokeWidth={isHighlighted ? 3.2 : arrow.active ? 2.2 : 1.6}
                  strokeDasharray={arrow.active ? undefined : '5 4'}
                  markerEnd={
                    arrow.active ? `url(#arrow-head-${arrow.kind})` : 'url(#arrow-head-inactive)'
                  }
                />
                {/* Label pill along arrow */}
                <rect
                  x={midX - 38}
                  y={midY - 10}
                  width={76}
                  height={16}
                  rx={4}
                  fill="#020617"
                  fillOpacity={0.86}
                  stroke={isHighlighted ? color : '#1e293b'}
                  strokeWidth={1}
                />
                <text
                  x={midX}
                  y={midY + 1}
                  textAnchor="middle"
                  fontSize="9"
                  fontFamily="ui-monospace, monospace"
                  fill={arrow.active ? color : '#64748b'}
                >
                  {arrow.label}
                </text>
              </g>
            );
          })}

          {/* Stencil Contributor Nodes */}
          {positionedContributors.map(({ contributor: c, x, y }) => {
            const colors = GRID_COLOR[c.grid];
            const isHighlighted = activeFocusId === c.id;
            const isDimmed = activeFocusId !== null && !isHighlighted;
            const fill = c.active ? colors.fill : '#1e293b';
            const stroke = isHighlighted ? '#ffffff' : c.active ? colors.stroke : '#64748b';
            const baseR = gridRadius >= 3 ? 8.5 : gridRadius === 2 ? 10 : 11.5;
            const radius = isHighlighted ? baseR + 2.5 : baseR;
            const showTimeBadge = gridRadius <= 2 || isHighlighted;

            return (
              <g
                key={c.id}
                className="cursor-pointer"
                opacity={isDimmed ? 0.4 : 1}
                onMouseEnter={() => onHoverChange(c.id)}
                onMouseLeave={() => onHoverChange(null)}
                onClick={() => onSelectChange(selectedId === c.id ? null : c.id)}
              >
                {renderNodeMarker(
                  c.grid,
                  x,
                  y,
                  radius,
                  fill,
                  stroke,
                  isHighlighted ? 2.5 : 1.5,
                  c.active ? 0.95 : 0.75,
                )}
                <text
                  x={x}
                  y={y + (gridRadius >= 3 ? 2.8 : 3.5)}
                  textAnchor="middle"
                  fontSize={gridRadius >= 3 ? '8.5' : gridRadius === 2 ? '9.5' : '11'}
                  fontWeight="700"
                  fontFamily="ui-monospace, monospace"
                  fill={c.active ? colors.text : '#94a3b8'}
                >
                  {c.symbol}
                </text>
                {/* Time-level micro badge */}
                {showTimeBadge && (
                  <>
                    <rect
                      x={x + 9}
                      y={y - 16}
                      width={22}
                      height={12}
                      rx={3}
                      fill="#020617"
                      stroke={TIME_BADGE_COLOR[c.timeLevel]}
                      strokeWidth={0.9}
                    />
                    <text
                      x={x + 20}
                      y={y - 7.5}
                      textAnchor="middle"
                      fontSize="8"
                      fontWeight="600"
                      fontFamily="ui-monospace, monospace"
                      fill={TIME_BADGE_COLOR[c.timeLevel]}
                    >
                      {c.timeLevel}
                    </text>
                  </>
                )}
                {/* Masked X indicator */}
                {!c.active && (
                  <text
                    x={x - 13}
                    y={y - 8}
                    textAnchor="middle"
                    fontSize="11"
                    fontWeight="700"
                    fill="#f87171"
                  >
                    ×
                  </text>
                )}
              </g>
            );
          })}

          {/* Primary Target Node (n+1) Halo */}
          <g pointerEvents="none">
            <circle
              cx={targetSvg.x}
              cy={targetSvg.y}
              r={21}
              fill="none"
              stroke="#34d399"
              strokeWidth={2}
              strokeDasharray="4 3"
            />
            {renderNodeMarker(
              stencil.targetNode.grid,
              targetSvg.x,
              targetSvg.y,
              14,
              '#059669',
              '#6ee7b7',
              2.2,
              1,
            )}
            <text
              x={targetSvg.x}
              y={targetSvg.y + 4}
              textAnchor="middle"
              fontSize="12"
              fontWeight="800"
              fontFamily="ui-monospace, monospace"
              fill="#ecfdf5"
            >
              {stencil.targetNode.symbol}
            </text>
            <rect
              x={targetSvg.x - 16}
              y={targetSvg.y + 16}
              width={32}
              height={13}
              rx={3}
              fill="#064e3b"
              stroke="#34d399"
              strokeWidth={1}
            />
            <text
              x={targetSvg.x}
              y={targetSvg.y + 25.5}
              textAnchor="middle"
              fontSize="8.5"
              fontWeight="700"
              fontFamily="ui-monospace, monospace"
              fill="#a7f3d0"
            >
              n+1
            </text>
          </g>

          {/* Compass Rose Overlay */}
          <g transform="translate(495, 42)" pointerEvents="none">
            <circle cx="0" cy="0" r="24" fill="#0f172a" stroke="#334155" strokeWidth="1" />
            <text x="0" y="-12" textAnchor="middle" fontSize="9" fontWeight="700" fill="#22d3ee">
              N (+y)
            </text>
            <text x="0" y="19" textAnchor="middle" fontSize="8" fill="#64748b">
              S
            </text>
            <text x="15" y="3" textAnchor="middle" fontSize="8" fill="#64748b">
              E
            </text>
            <text x="-15" y="3" textAnchor="middle" fontSize="8" fill="#64748b">
              W
            </text>
          </g>
        </svg>
      </div>

      {/* Live Hover / Selection Inspector Bar */}
      <div className="min-h-[74px] rounded-lg border border-slate-800 bg-slate-950/90 px-3.5 py-2.5 text-xs">
        {inspectedContributor ? (
          <div className="space-y-1">
            <div className="flex flex-wrap items-center gap-2">
              <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono font-bold text-cyan-300">
                {inspectedContributor.symbol} {inspectedContributor.indexLabel}
              </span>
              <span className="rounded border border-slate-700 px-1.5 py-0.5 font-mono text-[10px] text-slate-300">
                {inspectedContributor.grid}-grid &middot; level {inspectedContributor.timeLevel}
              </span>
              <span
                className={`rounded px-1.5 py-0.5 font-mono text-[10px] font-semibold ${
                  inspectedContributor.active
                    ? 'bg-emerald-500/20 text-emerald-300'
                    : 'bg-rose-500/20 text-rose-300'
                }`}
              >
                {inspectedContributor.active
                  ? `ACTIVE (sign ${inspectedContributor.sign > 0 ? '+' : inspectedContributor.sign < 0 ? '-' : '0'})`
                  : 'MASKED / ZEROED (0)'}
              </span>
              {inspectedContributor.maskFactor && (
                <span className="font-mono text-[10px] text-amber-300">
                  {inspectedContributor.maskFactor}
                </span>
              )}
              <span className="ml-auto text-slate-300">
                Weight: <KatexMath latex={inspectedContributor.weightFormula} />
              </span>
            </div>
            <p className="text-[11px] text-slate-300">
              <strong className="text-slate-100">{inspectedContributor.role}:</strong>{' '}
              {inspectedContributor.explanation}
            </p>
          </div>
        ) : inspectedArrow ? (
          <div className="flex flex-wrap items-center justify-between gap-2">
            <div>
              <span className="font-mono font-semibold text-cyan-300">{inspectedArrow.label}</span>
              <span className="ml-2 rounded border border-slate-700 px-1.5 py-0.5 font-mono text-[10px] text-slate-400">
                {inspectedArrow.kind}
              </span>
            </div>
            <span
              className={`rounded px-2 py-0.5 font-mono text-[10px] ${
                inspectedArrow.active
                  ? 'bg-emerald-500/20 text-emerald-300'
                  : 'bg-rose-500/20 text-rose-300'
              }`}
            >
              {inspectedArrow.active ? 'Active Flux / Operator' : 'Zeroed by Boundary Mask'}
            </span>
          </div>
        ) : (
          <div className="flex flex-wrap items-center justify-between gap-2 text-slate-400">
            <span>
              Hover or click any <strong className="text-slate-200">C-grid node</strong> or{' '}
              <strong className="text-slate-200">flux arrow</strong> to inspect its exact stagger
              index, time level, mask factor, and KaTeX weight.
            </span>
            <span className="font-mono text-[10px] text-emerald-300">
              Target: {stencil.targetNode.symbol}
              {stencil.targetNode.indexLabel} @ n+1
            </span>
          </div>
        )}
      </div>

      {/* Boundary & Time-Level Legend */}
      <div className="flex flex-wrap items-center gap-x-4 gap-y-1 text-[10px] text-slate-400">
        <span className="inline-flex items-center gap-1.5">
          <span className="inline-block h-1 w-4 bg-amber-500" /> Closed No-Slip
        </span>
        <span className="inline-flex items-center gap-1.5">
          <span className="inline-block h-1 w-4 border-t-2 border-dashed border-sky-400" /> Closed
          Free-Slip
        </span>
        <span className="inline-flex items-center gap-1.5">
          <span className="inline-block h-1 w-4 border-t-2 border-dashed border-cyan-400" /> Open
          Boundary
        </span>
        <span className="inline-flex items-center gap-1.5">
          <span className="inline-block h-1 w-4 border-t-2 border-dotted border-orange-400" /> Dry
          Shoreline
        </span>
        <span className="ml-auto flex items-center gap-2 font-mono">
          <span className="text-amber-300">n-1</span>
          <span className="text-sky-300">n</span>
          <span className="text-emerald-300">n+1</span>
          <span className="text-purple-300">avg</span>
        </span>
      </div>
    </div>
  );
}
