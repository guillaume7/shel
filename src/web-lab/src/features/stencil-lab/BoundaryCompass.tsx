import { BOUNDARY_BIT, type TopologyClass } from '../../contracts';
import { decodeBoundaryMask } from './stencilGenerator';

export interface BoundaryCompassProps {
  topology: TopologyClass;
  boundaryMask: number;
  onChangeMask: (mask: number) => void;
}

const PRESET_CHIPS: Array<{ label: string; mask: number }> = [
  { label: 'North (1)', mask: BOUNDARY_BIT.NORTH },
  { label: 'East (2)', mask: BOUNDARY_BIT.EAST },
  { label: 'South (4)', mask: BOUNDARY_BIT.SOUTH },
  { label: 'West (8)', mask: BOUNDARY_BIT.WEST },
  { label: 'N+E Corner (3)', mask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST },
  { label: 'S+W Corner (12)', mask: BOUNDARY_BIT.SOUTH | BOUNDARY_BIT.WEST },
  { label: 'N+S Channel (5)', mask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.SOUTH },
  { label: 'E+W Channel (10)', mask: BOUNDARY_BIT.EAST | BOUNDARY_BIT.WEST },
  { label: '3-Wall Bay (11)', mask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST | BOUNDARY_BIT.WEST },
  { label: 'All 4 Sides (15)', mask: 15 },
];

export function BoundaryCompass({
  topology,
  boundaryMask,
  onChangeMask,
}: BoundaryCompassProps) {
  const disabled = topology === 'inner';
  const effectiveMask = disabled ? 0 : boundaryMask & 15;
  const decoded = decodeBoundaryMask(effectiveMask);

  const toggleBit = (bit: number) => {
    if (disabled) return;
    const next = effectiveMask ^ bit;
    // Keep at least 1 side active for non-inner topologies
    if (next === 0) return;
    onChangeMask(next);
  };

  const activeColor =
    topology === 'closed'
      ? 'border-amber-400 bg-amber-500/25 text-amber-200 shadow-amber-500/20'
      : topology === 'open'
        ? 'border-cyan-400 bg-cyan-500/25 text-cyan-200 shadow-cyan-500/20'
        : 'border-orange-400 bg-orange-500/25 text-orange-200 shadow-orange-500/20';

  const inactiveColor =
    'border-slate-700 bg-slate-900 text-slate-400 hover:border-slate-500 hover:text-slate-200';

  const bitBinary = effectiveMask.toString(2).padStart(4, '0');

  return (
    <div className="space-y-3 rounded-xl border border-slate-800 bg-slate-900/70 p-3.5">
      <div className="flex items-center justify-between">
        <div>
          <h3 className="text-xs font-semibold tracking-wider text-slate-300 uppercase">
            N / E / S / W Boundary Bitmask
          </h3>
          <p className="text-[11px] text-slate-400">
            {disabled
              ? 'Inner cell (unbounded, bitmask = 0)'
              : `${decoded.shapeClass} · ${decoded.shortLabel}`}
          </p>
        </div>
        <span className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 font-mono text-[11px] text-cyan-300">
          0b{bitBinary} ({effectiveMask})
        </span>
      </div>

      {/* Interactive 3x3 Compass Grid */}
      <div className="mx-auto grid w-44 grid-cols-3 grid-rows-3 gap-1.5">
        <div />
        <button
          type="button"
          disabled={disabled}
          onClick={() => toggleBit(BOUNDARY_BIT.NORTH)}
          className={`flex h-9 items-center justify-center rounded-md border font-mono text-xs font-bold transition disabled:cursor-not-allowed disabled:opacity-40 ${
            decoded.north && !disabled ? activeColor : inactiveColor
          }`}
          title="Toggle North boundary bit (1)"
        >
          N (1)
        </button>
        <div />

        <button
          type="button"
          disabled={disabled}
          onClick={() => toggleBit(BOUNDARY_BIT.WEST)}
          className={`flex h-9 items-center justify-center rounded-md border font-mono text-xs font-bold transition disabled:cursor-not-allowed disabled:opacity-40 ${
            decoded.west && !disabled ? activeColor : inactiveColor
          }`}
          title="Toggle West boundary bit (8)"
        >
          W (8)
        </button>

        <div className="flex h-9 flex-col items-center justify-center rounded-md border border-slate-700/80 bg-slate-950 text-[10px] font-mono text-slate-300">
          <span>(i, j)</span>
          <span className="text-[9px] text-slate-500">T-cell</span>
        </div>

        <button
          type="button"
          disabled={disabled}
          onClick={() => toggleBit(BOUNDARY_BIT.EAST)}
          className={`flex h-9 items-center justify-center rounded-md border font-mono text-xs font-bold transition disabled:cursor-not-allowed disabled:opacity-40 ${
            decoded.east && !disabled ? activeColor : inactiveColor
          }`}
          title="Toggle East boundary bit (2)"
        >
          E (2)
        </button>

        <div />
        <button
          type="button"
          disabled={disabled}
          onClick={() => toggleBit(BOUNDARY_BIT.SOUTH)}
          className={`flex h-9 items-center justify-center rounded-md border font-mono text-xs font-bold transition disabled:cursor-not-allowed disabled:opacity-40 ${
            decoded.south && !disabled ? activeColor : inactiveColor
          }`}
          title="Toggle South boundary bit (4)"
        >
          S (4)
        </button>
        <div />
      </div>

      {/* Quick Bitmask Preset Chips */}
      {!disabled && (
        <div className="space-y-1.5 pt-1">
          <div className="text-[10px] font-medium tracking-wider text-slate-500 uppercase">
            Quick Topology Presets (All 15 Masks Clickable Above)
          </div>
          <div className="flex flex-wrap gap-1">
            {PRESET_CHIPS.map((chip) => {
              const selected = effectiveMask === chip.mask;
              return (
                <button
                  key={chip.mask}
                  type="button"
                  onClick={() => onChangeMask(chip.mask)}
                  className={`rounded border px-1.5 py-0.5 text-[10px] font-medium transition ${
                    selected
                      ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                      : 'border-slate-800 bg-slate-950 text-slate-400 hover:border-slate-600 hover:text-slate-200'
                  }`}
                >
                  {chip.label}
                </button>
              );
            })}
          </div>
        </div>
      )}
    </div>
  );
}
