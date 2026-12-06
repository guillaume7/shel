/**
 * Interactive Live Perturbation & Lagrangian Drifter Toolbar (Wave 4 Stream B3).
 *
 * Allows mid-simulation wave pulse drops, tracer dye injection, moving tropical
 * cyclone launch, and Lagrangian RK4 drifter release without resetting the run.
 */

import {
  Compass,
  Droplets,
  Eye,
  EyeOff,
  MousePointer2,
  Trash2,
  Waves,
  Wind,
  X,
} from 'lucide-react';
import type { LivePerturbation } from '../../contracts/worker';
import { formatDistanceM } from './dispersionStats';
import {
  buildClearCyclonePerturbation,
  buildDrifterPatternPoints,
  type ActiveCycloneVisual,
  type DispersionStats,
  type DrifterReleaseMode,
  type GridGeometry,
  type InteractiveToolMode,
  type PerturbToolSettings,
} from './types';

export interface PerturbDrifterToolbarProps {
  mode: InteractiveToolMode;
  onChangeMode: (mode: InteractiveToolMode) => void;
  settings: PerturbToolSettings;
  onChangeSettings: (next: PerturbToolSettings) => void;
  grid: GridGeometry;
  onInjectPerturbation?: (perturbation: LivePerturbation) => void;
  onSpawnDrifters?: (positions: Array<{ x: number; y: number }>) => void;
  onClearDrifters?: () => void;
  onRequestTracerField?: () => void;
  activeCyclone?: ActiveCycloneVisual | null;
  stats?: DispersionStats | null;
  compact?: boolean;
}

const MODE_OPTIONS: Array<{
  id: InteractiveToolMode;
  label: string;
  shortLabel: string;
  hint: string;
}> = [
  {
    id: 'inspect',
    label: 'Inspect',
    shortLabel: 'Inspect',
    hint: 'Default cursor for map inspection, probes, and transects',
  },
  {
    id: 'drop_wave',
    label: 'Drop Wave',
    shortLabel: 'Wave',
    hint: 'Click map to inject a Gaussian sea-surface elevation pulse mid-run',
  },
  {
    id: 'drop_dye',
    label: 'Drop Dye',
    shortLabel: 'Dye',
    hint: 'Click map to inject a passive tracer dye plume',
  },
  {
    id: 'launch_cyclone',
    label: 'Launch Cyclone',
    shortLabel: 'Cyclone',
    hint: 'Click & drag on map to set moving Holland tropical cyclone track & speed',
  },
  {
    id: 'release_drifters',
    label: 'Release Drifters',
    shortLabel: 'Drifters',
    hint: 'Click map or use quick patterns to seed RK4 Lagrangian drifters',
  },
];

function ModeIcon({ id }: { id: InteractiveToolMode }) {
  const cls = 'h-3.5 w-3.5 shrink-0';
  switch (id) {
    case 'inspect':
      return <MousePointer2 className={cls} />;
    case 'drop_wave':
      return <Waves className={cls} />;
    case 'drop_dye':
      return <Droplets className={cls} />;
    case 'launch_cyclone':
      return <Wind className={cls} />;
    case 'release_drifters':
      return <Compass className={cls} />;
  }
}

export function PerturbDrifterToolbar({
  mode,
  onChangeMode,
  settings,
  onChangeSettings,
  grid,
  onInjectPerturbation,
  onSpawnDrifters,
  onClearDrifters,
  onRequestTracerField,
  activeCyclone = null,
  stats = null,
  compact = false,
}: PerturbDrifterToolbarProps) {
  const domainMinM = Math.max(100, Math.min(grid.nx * grid.dx, grid.ny * grid.dy));
  const minSigmaKm = Math.max(0.1, Number(((domainMinM * 0.02) / 1000).toFixed(2)));
  const maxSigmaKm = Math.max(1, Number(((domainMinM * 0.35) / 1000).toFixed(1)));
  const sigmaStepKm = maxSigmaKm > 10 ? 0.5 : 0.1;

  const update = (patch: Partial<PerturbToolSettings>) => {
    onChangeSettings({ ...settings, ...patch });
  };

  const handleSelectMode = (nextMode: InteractiveToolMode) => {
    onChangeMode(nextMode);
    if (nextMode === 'drop_dye') {
      onRequestTracerField?.();
    }
  };

  const handleQuickSpawn = (pattern: DrifterReleaseMode) => {
    const pts = buildDrifterPatternPoints(pattern, grid);
    if (pts.length > 0) {
      onSpawnDrifters?.(pts);
    }
  };

  const handleClearCyclone = () => {
    onInjectPerturbation?.(buildClearCyclonePerturbation());
  };

  return (
    <div
      data-testid="perturb-drifter-toolbar"
      className="flex flex-col gap-2 rounded-lg border border-slate-800 bg-slate-900/90 px-2.5 py-2 text-xs text-slate-200"
    >
      {/* Mode selector strip */}
      <div className="flex flex-wrap items-center justify-between gap-1.5">
        <div className="flex flex-wrap items-center gap-1" role="group" aria-label="Interactive Tank Mode">
          {MODE_OPTIONS.map((opt) => {
            const active = mode === opt.id;
            return (
              <button
                key={opt.id}
                type="button"
                title={opt.hint}
                aria-pressed={active}
                onClick={() => handleSelectMode(opt.id)}
                className={`inline-flex items-center gap-1 rounded border px-2 py-1 text-[11px] font-medium transition-colors ${
                  active
                    ? 'border-cyan-400/80 bg-cyan-500/20 text-cyan-200 shadow-sm'
                    : 'border-slate-700/80 bg-slate-950/70 text-slate-300 hover:border-slate-600 hover:bg-slate-800'
                }`}
              >
                <ModeIcon id={opt.id} />
                <span>{compact ? opt.shortLabel : opt.label}</span>
              </button>
            );
          })}
        </div>

        {/* Visibility toggle & active cyclone clear pill */}
        <div className="flex items-center gap-1.5">
          {activeCyclone?.active && (
            <button
              type="button"
              onClick={handleClearCyclone}
              title="Stop and remove the active moving cyclone"
              className="inline-flex items-center gap-1 rounded border border-rose-500/60 bg-rose-500/15 px-2 py-0.5 text-[11px] text-rose-200 hover:bg-rose-500/25"
            >
              <X className="h-3 w-3" />
              <span>Clear Cyclone</span>
            </button>
          )}
          <button
            type="button"
            onClick={() => update({ showDrifters: !settings.showDrifters })}
            title={settings.showDrifters ? 'Hide drifter overlay' : 'Show drifter overlay'}
            aria-pressed={settings.showDrifters}
            className={`inline-flex items-center gap-1 rounded border px-2 py-0.5 text-[11px] ${
              settings.showDrifters
                ? 'border-sky-500/50 bg-sky-500/15 text-sky-200'
                : 'border-slate-700 bg-slate-950 text-slate-400'
            }`}
          >
            {settings.showDrifters ? <Eye className="h-3 w-3" /> : <EyeOff className="h-3 w-3" />}
            <span>Drifters</span>
          </button>
        </div>
      </div>

      {/* Mode-specific parameter controls */}
      {mode === 'drop_wave' && (
        <div className="flex flex-wrap items-center gap-3 border-t border-slate-800/80 pt-1.5">
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Amp (m):</span>
            <input
              type="range"
              aria-label="Wave Pulse Amplitude"
              min={-1.5}
              max={2.0}
              step={0.05}
              value={settings.waveAmplitudeM}
              onChange={(e) => update({ waveAmplitudeM: Number(e.target.value) })}
              className="w-24 accent-cyan-400"
            />
            <span className="w-11 font-mono text-cyan-300">
              {settings.waveAmplitudeM >= 0 ? '+' : ''}
              {settings.waveAmplitudeM.toFixed(2)}
            </span>
          </label>
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Radius σ:</span>
            <input
              type="range"
              aria-label="Wave Pulse Radius"
              min={minSigmaKm}
              max={maxSigmaKm}
              step={sigmaStepKm}
              value={Number((settings.waveSigmaM / 1000).toFixed(2))}
              onChange={(e) => update({ waveSigmaM: Number(e.target.value) * 1000 })}
              className="w-24 accent-cyan-400"
            />
            <span className="font-mono text-slate-200">{formatDistanceM(settings.waveSigmaM)}</span>
          </label>
          <span className="text-[11px] text-slate-400">Click anywhere on the 2D map to drop a ripple.</span>
        </div>
      )}

      {mode === 'drop_dye' && (
        <div className="flex flex-wrap items-center gap-3 border-t border-slate-800/80 pt-1.5">
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Conc:</span>
            <input
              type="range"
              aria-label="Dye Plume Concentration"
              min={0.2}
              max={5.0}
              step={0.1}
              value={settings.dyeConcentration}
              onChange={(e) => update({ dyeConcentration: Number(e.target.value) })}
              className="w-24 accent-emerald-400"
            />
            <span className="w-8 font-mono text-emerald-300">
              {settings.dyeConcentration.toFixed(1)}
            </span>
          </label>
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Radius σ:</span>
            <input
              type="range"
              aria-label="Dye Plume Radius"
              min={minSigmaKm}
              max={maxSigmaKm}
              step={sigmaStepKm}
              value={Number((settings.dyeSigmaM / 1000).toFixed(2))}
              onChange={(e) => update({ dyeSigmaM: Number(e.target.value) * 1000 })}
              className="w-24 accent-emerald-400"
            />
            <span className="font-mono text-slate-200">{formatDistanceM(settings.dyeSigmaM)}</span>
          </label>
          <span className="text-[11px] text-slate-400">Click map to inject tracer dye (switches view to Tracer).</span>
        </div>
      )}

      {mode === 'launch_cyclone' && (
        <div className="flex flex-wrap items-center gap-3 border-t border-slate-800/80 pt-1.5">
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Vmax:</span>
            <input
              type="range"
              aria-label="Cyclone Max Wind"
              min={15}
              max={75}
              step={1}
              value={settings.cycloneMaxWindMs}
              onChange={(e) => update({ cycloneMaxWindMs: Number(e.target.value) })}
              className="w-20 accent-amber-400"
            />
            <span className="w-12 font-mono text-amber-300">{settings.cycloneMaxWindMs} m/s</span>
          </label>
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">RMW:</span>
            <input
              type="range"
              aria-label="Cyclone Radius of Maximum Wind"
              min={minSigmaKm}
              max={maxSigmaKm}
              step={sigmaStepKm}
              value={Number((settings.cycloneRmwM / 1000).toFixed(2))}
              onChange={(e) => update({ cycloneRmwM: Number(e.target.value) * 1000 })}
              className="w-20 accent-amber-400"
            />
            <span className="font-mono text-slate-200">{formatDistanceM(settings.cycloneRmwM)}</span>
          </label>
          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">ΔP:</span>
            <input
              type="range"
              aria-label="Cyclone Pressure Drop"
              min={10}
              max={100}
              step={1}
              value={settings.cyclonePressureDropHpa}
              onChange={(e) => update({ cyclonePressureDropHpa: Number(e.target.value) })}
              className="w-20 accent-amber-400"
            />
            <span className="w-14 font-mono text-amber-200">
              {settings.cyclonePressureDropHpa} hPa
            </span>
          </label>
          <span className="text-[11px] text-slate-400">
            Click &amp; drag on 2D map to set cyclone track and speed.
          </span>
        </div>
      )}

      {mode === 'release_drifters' && (
        <div className="flex flex-wrap items-center justify-between gap-2 border-t border-slate-800/80 pt-1.5">
          <div className="flex flex-wrap items-center gap-1.5">
            <span className="text-slate-400">Click:</span>
            <button
              type="button"
              onClick={() => update({ drifterReleaseMode: 'single' })}
              className={`rounded border px-2 py-0.5 text-[11px] ${
                settings.drifterReleaseMode === 'single'
                  ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-700 bg-slate-950 text-slate-300'
              }`}
            >
              Single
            </button>
            <button
              type="button"
              onClick={() => update({ drifterReleaseMode: 'grid_5x5' })}
              className={`rounded border px-2 py-0.5 text-[11px] ${
                settings.drifterReleaseMode === 'grid_5x5'
                  ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-700 bg-slate-950 text-slate-300'
              }`}
            >
              5×5 Patch
            </button>

            <span className="mx-1 h-3.5 w-px bg-slate-700" />
            <span className="text-slate-400">Quick Seed:</span>
            <button
              type="button"
              onClick={() => handleQuickSpawn('grid_5x5')}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200 hover:border-cyan-500/60 hover:text-cyan-200"
            >
              5×5 Grid
            </button>
            <button
              type="button"
              onClick={() => handleQuickSpawn('eddy_ring')}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200 hover:border-cyan-500/60 hover:text-cyan-200"
            >
              Eddy Ring
            </button>
            <button
              type="button"
              onClick={() => handleQuickSpawn('cross_transect')}
              className="rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-slate-200 hover:border-cyan-500/60 hover:text-cyan-200"
            >
              Cross
            </button>
            <button
              type="button"
              onClick={() => onClearDrifters?.()}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-950 px-2 py-0.5 text-[11px] text-rose-300 hover:border-rose-500/60 hover:bg-rose-500/15"
            >
              <Trash2 className="h-3 w-3" />
              <span>Clear</span>
            </button>
          </div>

          <label className="flex items-center gap-1.5">
            <span className="text-slate-400">Trail:</span>
            <input
              type="range"
              aria-label="Drifter Trail Length"
              min={5}
              max={100}
              step={5}
              value={settings.trailLength}
              onChange={(e) => update({ trailLength: Number(e.target.value) })}
              className="w-20 accent-cyan-400"
            />
            <span className="w-7 font-mono text-slate-200">{settings.trailLength}</span>
          </label>
        </div>
      )}

      {/* Compact inline dispersion summary when drifters are active */}
      {stats && stats.totalCount > 0 && (
        <div className="flex flex-wrap items-center gap-3 border-t border-slate-800/70 pt-1 text-[11px] text-slate-300">
          <span>
            Buoys:{' '}
            <strong className="font-mono text-slate-100">
              {stats.aliveCount}/{stats.totalCount}
            </strong>
          </span>
          <span>
            Mean Sep:{' '}
            <strong className="font-mono text-sky-300">
              {formatDistanceM(stats.meanPairSeparationM)}
            </strong>
          </span>
          <span>
            Trapped (Q&lt;0):{' '}
            <strong className="font-mono text-cyan-300">
              {(stats.trappedFraction * 100).toFixed(0)}%
            </strong>
          </span>
          <span>
            Strained (Q&gt;0):{' '}
            <strong className="font-mono text-amber-300">
              {(stats.hyperbolicFraction * 100).toFixed(0)}%
            </strong>
          </span>
        </div>
      )}
    </div>
  );
}
