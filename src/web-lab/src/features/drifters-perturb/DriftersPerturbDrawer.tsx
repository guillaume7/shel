/**
 * Self-contained Live Lab Drawer for Interactive Perturbations & Lagrangian Drifters.
 * Registered into `labExtensionRegistry` via `registerDriftersPerturb`.
 */

import { useCallback, useEffect, useMemo, useState } from 'react';
import type {
  DrifterSnapshot,
  LivePerturbation,
  ScenarioConfig,
  SimWorkerClient,
  WorkerCommandV2,
} from '../../contracts';
import { useLabStore } from '../../state/labStore';
import { computeDispersionStats, formatDistanceM } from './dispersionStats';
import { PerturbDrifterToolbar } from './PerturbDrifterToolbar';
import {
  buildEtaPulsePerturbation,
  buildMovingCyclonePerturbation,
  buildTracerPlumePerturbation,
  createDefaultPerturbToolSettings,
  type ActiveCycloneVisual,
  type InteractiveToolMode,
  type PerturbToolSettings,
} from './types';

type WorkerClientWithV2 = SimWorkerClient & {
  sendCommand?: (cmd: WorkerCommandV2) => void;
  injectPerturbation?: (perturbation: LivePerturbation) => void;
  spawnDrifters?: (positions: Array<{ x: number; y: number }>) => void;
  clearDrifters?: () => void;
};

function useOptionalLabStore() {
  try {
    return useLabStore();
  } catch {
    return null;
  }
}

export interface DriftersPerturbDrawerProps {
  scenarioOverride?: ScenarioConfig;
  workerClientOverride?: SimWorkerClient;
  modeOverride?: InteractiveToolMode;
  onChangeModeOverride?: (mode: InteractiveToolMode) => void;
}

export function DriftersPerturbDrawer({
  scenarioOverride,
  workerClientOverride,
  modeOverride,
  onChangeModeOverride,
}: DriftersPerturbDrawerProps = {}) {
  const store = useOptionalLabStore();
  const scenario = scenarioOverride ?? store?.scenario;
  const workerClient = (workerClientOverride ?? store?.workerClient) as
    | WorkerClientWithV2
    | undefined;

  const grid = useMemo(
    () => ({
      nx: scenario?.grid.nx ?? 64,
      ny: scenario?.grid.ny ?? 64,
      dx: scenario?.grid.dx ?? 2000,
      dy: scenario?.grid.dy ?? 2000,
      xOrigin: scenario?.grid.xOrigin ?? 0,
      yOrigin: scenario?.grid.yOrigin ?? 0,
    }),
    [
      scenario?.grid.dx,
      scenario?.grid.dy,
      scenario?.grid.nx,
      scenario?.grid.ny,
      scenario?.grid.xOrigin,
      scenario?.grid.yOrigin,
    ],
  );

  const [internalMode, setInternalMode] = useState<InteractiveToolMode>('inspect');
  const mode = modeOverride ?? internalMode;
  const setMode = onChangeModeOverride ?? setInternalMode;

  const [settings, setSettings] = useState<PerturbToolSettings>(() =>
    createDefaultPerturbToolSettings(grid),
  );
  const [drifters, setDrifters] = useState<DrifterSnapshot | null>(null);
  const [activeCyclone, setActiveCyclone] = useState<ActiveCycloneVisual | null>(null);

  useEffect(() => {
    if (!workerClient) return;
    return workerClient.subscribe((ev) => {
      if (ev.type === 'READY') {
        setDrifters(null);
        setActiveCyclone(null);
      } else if (ev.type === 'FRAME' && ev.drifters) {
        setDrifters(ev.drifters);
      }
    });
  }, [workerClient]);

  const handleInjectPerturbation = useCallback(
    (perturbation: LivePerturbation) => {
      if (perturbation.kind === 'moving_cyclone') {
        setActiveCyclone(
          perturbation.active
            ? {
                active: true,
                xMeters: perturbation.xMeters,
                yMeters: perturbation.yMeters,
                vxMs: perturbation.vxMs,
                vyMs: perturbation.vyMs,
                maxWindMs: perturbation.maxWindMs,
                radiusMaxWindM: perturbation.radiusMaxWindM,
                pressureDropHpa: perturbation.pressureDropHpa,
              }
            : null,
        );
      }
      if (workerClient?.injectPerturbation) {
        workerClient.injectPerturbation(perturbation);
      } else {
        workerClient?.sendCommand?.({ type: 'INJECT_PERTURBATION', perturbation });
      }
    },
    [workerClient],
  );

  const handleSpawnDrifters = useCallback(
    (positions: Array<{ x: number; y: number }>) => {
      if (workerClient?.spawnDrifters) {
        workerClient.spawnDrifters(positions);
      } else {
        workerClient?.sendCommand?.({ type: 'SPAWN_DRIFTERS', positions });
      }
    },
    [workerClient],
  );

  const handleClearDrifters = useCallback(() => {
    setDrifters(null);
    if (workerClient?.clearDrifters) {
      workerClient.clearDrifters();
    } else {
      workerClient?.sendCommand?.({ type: 'CLEAR_DRIFTERS' });
    }
  }, [workerClient]);

  const stats = useMemo(() => computeDispersionStats(drifters), [drifters]);

  const centerX = grid.xOrigin + 0.5 * grid.nx * grid.dx;
  const centerY = grid.yOrigin + 0.5 * grid.ny * grid.dy;

  return (
    <div className="flex flex-col gap-3 p-3 text-xs text-slate-200">
      <div className="flex items-center justify-between">
        <div>
          <h3 className="text-sm font-semibold text-cyan-300">
            Interactive Tank &amp; Lagrangian Drifters
          </h3>
          <p className="text-[11px] text-slate-400">
            Inject wave pulses, dye plumes, moving Holland cyclones, or RK4 drifters mid-run.
          </p>
        </div>
      </div>

      <PerturbDrifterToolbar
        mode={mode}
        onChangeMode={setMode}
        settings={settings}
        onChangeSettings={setSettings}
        grid={grid}
        onInjectPerturbation={handleInjectPerturbation}
        onSpawnDrifters={handleSpawnDrifters}
        onClearDrifters={handleClearDrifters}
        activeCyclone={activeCyclone}
        stats={stats}
      />

      {/* Quick center-basin triggers (usable without clicking map directly) */}
      <div className="flex flex-wrap items-center gap-1.5 rounded-md border border-slate-800 bg-slate-950/60 p-2">
        <span className="text-[11px] text-slate-400">Quick Center Trigger:</span>
        <button
          type="button"
          onClick={() =>
            handleInjectPerturbation(buildEtaPulsePerturbation(centerX, centerY, settings))
          }
          className="rounded border border-cyan-500/40 bg-cyan-500/10 px-2 py-0.5 text-[11px] text-cyan-200 hover:bg-cyan-500/20"
        >
          Drop Center Wave
        </button>
        <button
          type="button"
          onClick={() =>
            handleInjectPerturbation(buildTracerPlumePerturbation(centerX, centerY, settings))
          }
          className="rounded border border-emerald-500/40 bg-emerald-500/10 px-2 py-0.5 text-[11px] text-emerald-200 hover:bg-emerald-500/20"
        >
          Inject Center Dye
        </button>
        <button
          type="button"
          onClick={() =>
            handleInjectPerturbation(
              buildMovingCyclonePerturbation(
                grid.xOrigin + 0.25 * grid.nx * grid.dx,
                centerY,
                8,
                0,
                settings,
              ),
            )
          }
          className="rounded border border-amber-500/40 bg-amber-500/10 px-2 py-0.5 text-[11px] text-amber-200 hover:bg-amber-500/20"
        >
          Launch Eastbound Cyclone
        </button>
      </div>

      {/* Okubo-Weiss Trapping & Dispersion Card */}
      <div className="grid grid-cols-3 gap-2 rounded-md border border-slate-800 bg-slate-950/60 p-2.5 font-mono">
        <div>
          <div className="text-[10px] uppercase text-slate-400">Active Buoys</div>
          <div className="text-sm font-semibold text-slate-100">
            {stats.aliveCount} / {stats.totalCount}
          </div>
        </div>
        <div>
          <div className="text-[10px] uppercase text-slate-400">Mean Pair Sep</div>
          <div className="text-sm font-semibold text-sky-300">
            {formatDistanceM(stats.meanPairSeparationM)}
          </div>
        </div>
        <div>
          <div className="text-[10px] uppercase text-slate-400">Eddy Trapped (Q&lt;0)</div>
          <div className="text-sm font-semibold text-cyan-300">
            {(stats.trappedFraction * 100).toFixed(1)}%
          </div>
        </div>
      </div>
    </div>
  );
}
