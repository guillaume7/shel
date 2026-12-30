import { useCallback, useEffect, useMemo, useRef, useState, type MutableRefObject } from 'react';
import {
  AlertTriangle,
  BookmarkPlus,
  Camera,
  Check,
  ChevronDown,
  Compass,
  Download,
  FastForward,
  FileArchive,
  FileSpreadsheet,
  Gauge,
  HelpCircle,
  Layers,
  LayoutGrid,
  Link2,
  Lock,
  Pause,
  Play,
  RotateCcw,
  Sliders,
  Sparkles,
  Square,
  StepForward,
  Video,
  X,
} from 'lucide-react';
import { downscalePngDataUrl, SavePresetModal } from '../atlas';
import { BaroclinicControlDrawer } from '../baroclinic';
import { reportMissionAchievement } from '../missions';
import {
  exportPublicationFigurePng,
  startCanvasWebmRecorder,
  type ActiveVideoRecorder,
} from './mediaExporter';
import { FIELD_DESCRIPTORS } from './fieldMetadata';
import {
  createDefaultPerturbToolSettings,
  DrifterCanvasOverlay,
  DriftersPerturbDrawer,
  type ActiveCycloneVisual,
  type InteractiveToolMode,
  type PerturbToolSettings,
} from '../drifters-perturb';
import { downloadMohidProjectZip } from '../mohid-import/mohidExporter';
import { ExperimentSheetModal } from '../experiment-sheets';
import { Globe3DViewport, MeridionalSlicePanel, ZonalMeanPanel } from '../planetary';
import { GfdTheoryBadge } from '../presets-gfd';
import { ForceBalanceDrawer } from '../rhs-inspector';
import type {
  ExportedSnapshot,
  FieldKey,
  FrameEvent,
  Hydro3DPropertyKey,
  LivePerturbation,
  MooringProbeSpec,
  ScenarioConfig,
  SimWorkerClient,
  StatusEvent,
  WorkerCommandV2,
} from '../../contracts';
import { formatSimTime } from './fieldMetadata';
import {
  trackLabFeatureUsed,
  trackSimulationRunStarted,
  trackSimulationRunSummary,
  trackToolUsed,
} from '../../telemetry/analytics';
import {
  Map2DViewport,
  type Map2DLayerFlags,
  type Map2DViewportHandle,
} from './Map2DViewport';
import { Surface3DViewport } from './Surface3DViewport';
import {
  computeRequiredActiveFields,
  createNextProbe,
  FrameReplayBuffer,
  TelemetryHistoryBuffer,
  type TransectEndpoints,
} from './telemetryStore';
import { TimeSeriesDashboard } from './TimeSeriesDashboard';

import type { LiveTelemetryBridgeHandle } from '../../app/useShelAiIntegration';

export type WorkspaceLayout = 'split' | '2d' | '3d' | 'telemetry';
type ActiveSideDrawer = 'none' | 'rhs' | 'perturb' | 'baroclinic' | 'gfd';

export interface TelemetryLabWorkspaceProps {
  scenario: ScenarioConfig;
  workerClient: SimWorkerClient;
  onOpenLexicon: (entryId: string) => void;
  onEditScenario: () => void;
  onShareScenario?: () => void;
  shareFeedback?: string | null;
  externalControllerRef?: MutableRefObject<LiveTelemetryBridgeHandle | null>;
}

function downloadBlob(blob: Blob, filename: string): void {
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

export function TelemetryLabWorkspace({
  scenario,
  workerClient,
  onOpenLexicon,
  onEditScenario,
  onShareScenario,
  shareFeedback,
  externalControllerRef,
}: TelemetryLabWorkspaceProps) {
  const is2dvTank = Boolean(scenario.stage2?.enabled && scenario.grid.ny <= 8);
  const is3dCsr = Boolean(scenario.stage2?.enabled);
  const isPlanetary = Boolean(scenario.planetary?.enabled);
  const isPlanetary3D = Boolean(scenario.planetary?.enabled && (scenario.planetary.nz ?? 0) >= 2);
  const [planetaryLayerK, setPlanetaryLayerK] = useState<number>(() =>
    scenario.planetary?.baroclinicMode === 'ocean_boussinesq' ? 0 : 1,
  );
  const [planetarySolarMult, setPlanetarySolarMult] = useState<number>(
    () => scenario.planetary?.solarMultiplier ?? 1.0,
  );

  useEffect(() => {
    setPlanetaryLayerK(scenario.planetary?.baroclinicMode === 'ocean_boussinesq' ? 0 : 1);
    setPlanetarySolarMult(scenario.planetary?.solarMultiplier ?? 1.0);
  }, [scenario.id, scenario.planetary?.baroclinicMode, scenario.planetary?.solarMultiplier]);

  const handleChangePlanetaryLayerK = useCallback(
    (k: number) => {
      setPlanetaryLayerK(k);
      const clientWithCmd = workerClient as SimWorkerClient & {
        postCommand?: (cmd: WorkerCommandV2) => void;
      };
      clientWithCmd.postCommand?.({ type: 'SET_PLANETARY_LAYER_K', layerK: k });
    },
    [workerClient],
  );

  const handleChangePlanetarySolar = useCallback(
    (s: number) => {
      setPlanetarySolarMult(s);
      const clientWithCmd = workerClient as SimWorkerClient & {
        postCommand?: (cmd: WorkerCommandV2) => void;
      };
      clientWithCmd.postCommand?.({
        type: 'SET_PLANETARY_SOLAR_MULTIPLIER',
        solarMultiplier: s,
      });
    },
    [workerClient],
  );
  const [layout, setLayout] = useState<WorkspaceLayout>(() => (is2dvTank ? '2d' : 'split'));
  const [activeDrawer, setActiveDrawer] = useState<ActiveSideDrawer>('none');
  const [analysisMenuOpen, setAnalysisMenuOpen] = useState<boolean>(false);
  const [exportMenuOpen, setExportMenuOpen] = useState<boolean>(false);
  const [sheetModalOpen, setSheetModalOpen] = useState<boolean>(false);
  const analysisMenuRef = useRef<HTMLDivElement | null>(null);
  const exportMenuRef = useRef<HTMLDivElement | null>(null);

  useEffect(() => {
    if (!analysisMenuOpen && !exportMenuOpen) return;
    const onOutside = (e: MouseEvent) => {
      const target = e.target as Node;
      if (analysisMenuOpen && analysisMenuRef.current && !analysisMenuRef.current.contains(target)) {
        setAnalysisMenuOpen(false);
      }
      if (exportMenuOpen && exportMenuRef.current && !exportMenuRef.current.contains(target)) {
        setExportMenuOpen(false);
      }
    };
    window.addEventListener('mousedown', onOutside);
    return () => window.removeEventListener('mousedown', onOutside);
  }, [analysisMenuOpen, exportMenuOpen]);
  const [perturbMode, setPerturbMode] = useState<InteractiveToolMode>('inspect');
  const [perturbSettings] = useState<PerturbToolSettings>(() =>
    createDefaultPerturbToolSettings({
      nx: scenario.grid.nx,
      ny: scenario.grid.ny,
      dx: scenario.grid.dx,
      dy: scenario.grid.dy,
      xOrigin: scenario.grid.xOrigin,
      yOrigin: scenario.grid.yOrigin,
    }),
  );
  const [activeCyclone, setActiveCyclone] = useState<ActiveCycloneVisual | null>(null);
  const [vector3DActive, setVector3DActive] = useState<boolean>(true);
  const [simState, setSimState] = useState<StatusEvent['state']>('idle');
  const [statusMessage, setStatusMessage] = useState<string | undefined>(undefined);
  const [stepsPerFrame, setStepsPerFrame] = useState<number>(2);
  const [active2DField, setActive2DField] = useState<FieldKey>('eta');
  const [active3DField, setActive3DField] = useState<FieldKey>('eta');
  const resolveDefaultHydro3dProp = (sc: ScenarioConfig): Hydro3DPropertyKey => {
    const bc = sc.stage2?.baroclinic3D;
    if (!bc) return 'temp';
    if (bc.initial3dPreset === 'tartinville_cylinder') return 'salt';
    const hasTemp = Math.abs(bc.tempStratDeltaC ?? 0) > 1e-6 || Math.abs(bc.vortexDeltaTC ?? 0) > 1e-6;
    const hasSalt = Math.abs(bc.saltStratDeltaPsu ?? 0) > 1e-6;
    return !hasTemp && hasSalt ? 'salt' : 'temp';
  };
  const defaultHydro3dProp: Hydro3DPropertyKey = resolveDefaultHydro3dProp(scenario);
  const [hydro3d2DProp, setHydro3d2DProp] = useState<Hydro3DPropertyKey>(defaultHydro3dProp);
  const [hydro3dSlicePropMode, setHydro3dSlicePropMode] = useState<Hydro3DPropertyKey | 'sync'>(
    'sync',
  );
  const [hydro3d3DColorProp, setHydro3d3DColorProp] = useState<Hydro3DPropertyKey>(defaultHydro3dProp);
  const [hydro3d3DIsoProp, setHydro3d3DIsoProp] = useState<Hydro3DPropertyKey>('rho_prime');
  const [hydro3dLayerK, setHydro3dLayerK] = useState<number>(() =>
    Math.max(0, (scenario.stage2?.verticalGrid?.nz ?? 1) - 1),
  );
  const [sharedTransect, setSharedTransect] = useState<TransectEndpoints | null>(() =>
    is2dvTank
      ? {
          x0: 0,
          y0: (scenario.grid.ny - 1) * 0.5,
          x1: Math.max(1, scenario.grid.nx - 1),
          y1: (scenario.grid.ny - 1) * 0.5,
        }
      : null,
  );
  const [layers, setLayers] = useState<Map2DLayerFlags>({
    quivers: true,
    streamlines: false,
    contours: true,
    obc: true,
    probes: true,
    dryHatch: true,
  });

  // Grid geometry & static bathymetry populated on READY
  const [gridState, setGridState] = useState<{
    nx: number;
    ny: number;
    dx: number;
    dy: number;
    bathymetry: Float32Array;
    staticMask: Uint8Array;
  }>(() => ({
    nx: scenario.grid.nx,
    ny: scenario.grid.ny,
    dx: scenario.grid.dx,
    dy: scenario.grid.dy,
    bathymetry: new Float32Array(0),
    staticMask: new Uint8Array(0),
  }));

  // Initial mooring probe near domain interior for instant probe telemetry
  const [probes, setProbes] = useState<MooringProbeSpec[]>(() => [
    {
      id: 'probe-1-init',
      label: 'P1',
      ix: Math.floor(scenario.grid.nx * 0.62),
      iy: Math.floor(scenario.grid.ny * 0.55),
      color: '#22d3ee',
    },
  ]);

  const [latestFrame, setLatestFrame] = useState<FrameEvent | null>(null);
  const [historyVersion, setHistoryVersion] = useState<number>(0);
  const [replayCount, setReplayCount] = useState<number>(0);
  // null means pinned to LIVE latest frame; integer index means scrubbing replay frame
  const [replayIndex, setReplayIndex] = useState<number | null>(null);
  const [fps, setFps] = useState<number>(0);

  const historyRef = useRef<TelemetryHistoryBuffer>(new TelemetryHistoryBuffer(1600));
  const replayRef = useRef<FrameReplayBuffer>(new FrameReplayBuffer(120));
  const map2DRef = useRef<Map2DViewportHandle | null>(null);
  const lastFrameTsRef = useRef<number>(0);
  const probesRef = useRef<MooringProbeSpec[]>(probes);
  probesRef.current = probes;
  const runStatsRef = useRef({
    startStep: 0,
    lastStep: 0,
    simTime: 0,
    stepMsSum: 0,
    frameCount: 0,
    maxCfl: 0,
    wetFraction: 1,
    unstable: false,
  });
  const scenarioRef = useRef(scenario);
  scenarioRef.current = scenario;

  const flushRunSummary = useCallback(
    (reason: 'pause' | 'reset' | 'unstable' | 'unmount') => {
      const st = runStatsRef.current;
      const stepsExecuted = st.lastStep - st.startStep;
      if (stepsExecuted > 0 || (reason === 'unstable' && st.unstable)) {
        trackSimulationRunSummary({
          scenario: scenarioRef.current,
          backend: workerClient.backendName,
          stepsExecuted,
          simTimeSec: st.simTime,
          avgStepMs: st.frameCount > 0 ? st.stepMsSum / st.frameCount : 0,
          maxCfl: st.maxCfl,
          finalWetFraction: st.wetFraction,
          unstable: st.unstable,
          reason,
        });
        st.startStep = st.lastStep;
        st.stepMsSum = 0;
        st.frameCount = 0;
      }
    },
    [workerClient.backendName],
  );

  const activeFields = useMemo(() => {
    const base = computeRequiredActiveFields(
      active2DField,
      active3DField,
      layers.quivers || vector3DActive,
      layers.streamlines || vector3DActive,
    );
    if (!scenario.twoLayer?.enabled) {
      return base;
    }
    const set = new Set<FieldKey>(base);
    set.add('eta2');
    set.add('h1');
    set.add('h2');
    set.add('u2_t');
    set.add('v2_t');
    return Array.from(set);
  }, [
    active2DField,
    active3DField,
    layers.quivers,
    layers.streamlines,
    scenario.twoLayer?.enabled,
    vector3DActive,
  ]);

  const sendWorkerV2 = useCallback(
    (cmd: WorkerCommandV2) => {
      const ext = workerClient as SimWorkerClient & {
        postCommand?: (c: WorkerCommandV2) => void;
        sendCommand?: (c: WorkerCommandV2) => void;
      };
      if (typeof ext.postCommand === 'function') {
        ext.postCommand(cmd);
      } else if (typeof ext.sendCommand === 'function') {
        ext.sendCommand(cmd);
      }
    },
    [workerClient],
  );

  const handleInjectPerturbation = useCallback(
    (perturbation: LivePerturbation) => {
      sendWorkerV2({ type: 'INJECT_PERTURBATION', perturbation });
      if (perturbation.kind === 'moving_cyclone') {
        setActiveCyclone(
          perturbation.active
            ? {
                active: true,
                xMeters: perturbation.xMeters,
                yMeters: perturbation.yMeters,
                vxMs: perturbation.vxMs,
                vyMs: perturbation.vyMs,
                radiusMaxWindM: perturbation.radiusMaxWindM,
                maxWindMs: perturbation.maxWindMs,
                pressureDropHpa: perturbation.pressureDropHpa,
              }
            : null,
        );
      }
    },
    [sendWorkerV2],
  );

  const handleSpawnDrifters = useCallback(
    (positions: Array<{ x: number; y: number }>) => {
      sendWorkerV2({ type: 'SPAWN_DRIFTERS', positions });
    },
    [sendWorkerV2],
  );
  const activeFieldsRef = useRef<FieldKey[]>(activeFields);
  activeFieldsRef.current = activeFields;

  // Keep worker activeFields synchronized
  useEffect(() => {
    workerClient.setActiveFields(activeFields);
  }, [activeFields, workerClient]);

  // Reset 3D vertical layer, default salinity/temp property, and auto-focus X-Z Hero section for 2DV tanks
  useEffect(() => {
    setHydro3dLayerK(Math.max(0, (scenario.stage2?.verticalGrid?.nz ?? 1) - 1));
    const nextProp = resolveDefaultHydro3dProp(scenario);
    setHydro3d2DProp(nextProp);
    setHydro3dSlicePropMode('sync');
    setHydro3d3DColorProp(nextProp);
    if (scenario.stage2?.enabled && scenario.grid.ny <= 8) {
      const midY = (scenario.grid.ny - 1) * 0.5;
      setSharedTransect({ x0: 0, y0: midY, x1: Math.max(1, scenario.grid.nx - 1), y1: midY });
      setLayout('2d');
    } else {
      setSharedTransect(null);
      setLayout('split');
    }
  }, [
    scenario.id,
    scenario.grid.nx,
    scenario.grid.ny,
    scenario.stage2?.enabled,
    scenario.stage2?.baroclinic3D?.initial3dPreset,
    scenario.stage2?.verticalGrid?.nz,
  ]);

  // Synchronize requested 3D hydrostatic volume properties with worker whenever Stage 2 is enabled
  useEffect(() => {
    if (!scenario.stage2?.enabled) return;
    const requested: Hydro3DPropertyKey[] = [
      hydro3d2DProp,
      hydro3d3DColorProp,
      hydro3d3DIsoProp,
    ];
    if (hydro3dSlicePropMode !== 'sync') {
      requested.push(hydro3dSlicePropMode);
    }
    const props = Array.from(new Set<Hydro3DPropertyKey>(requested));
    sendWorkerV2({ type: 'SET_HYDRO3D_VOLUME_PROPS', props });
  }, [
    hydro3d2DProp,
    hydro3dSlicePropMode,
    hydro3d3DColorProp,
    hydro3d3DIsoProp,
    scenario.id,
    scenario.stage2?.enabled,
    sendWorkerV2,
  ]);

  // Keep worker probes synchronized
  useEffect(() => {
    workerClient.setProbes(probes);
  }, [probes, workerClient]);

  // Attach live viewport/probe/history handle for window.__SHEL_LAB__ (Wave 2.5 AI Agency)
  const latestFrameRef = useRef<FrameEvent | null>(latestFrame);
  latestFrameRef.current = latestFrame;

  // Auto-verify Live Lab Guided GFD Missions (Flather OBC + Snowball Earth Hysteresis)
  useEffect(() => {
    if (!latestFrame) return;
    const sides = scenario.boundaryConditions.sides;
    const hasFlather = Object.values(sides).some((s) => s.kind === 'flather');
    if (hasFlather && latestFrame.step >= 40) {
      reportMissionAchievement(
        'mission-flather-obc',
        `Flather radiation active at step ${latestFrame.step} (E=${latestFrame.telemetry.totalEnergy.toExponential(2)} J)`,
      );
    }
    const p3d = latestFrame.planetary3dTelemetry;
    const iceFrac = p3d?.globalIceFraction ?? 0;
    const solarMult = p3d?.solarMultiplier ?? 1;
    if (p3d?.enableSeaIce && iceFrac >= 0.65) {
      reportMissionAchievement(
        'mission-snowball-hysteresis',
        `Snowball glaciation ${(iceFrac * 100).toFixed(0)}% ice at S/S₀=${solarMult.toFixed(2)}`,
      );
    }
  }, [latestFrame, scenario.boundaryConditions.sides]);
  const gridBathyRef = useRef<Float32Array>(gridState.bathymetry);
  gridBathyRef.current = gridState.bathymetry;
  const viewStateRef = useRef({
    map2dField: active2DField,
    map3dField: active3DField,
    showQuivers: layers.quivers,
    showStreamlines: layers.streamlines,
    showBathyContours: layers.contours,
    show3D: layout === 'split' || layout === '3d',
  });
  viewStateRef.current = {
    map2dField: active2DField,
    map3dField: active3DField,
    showQuivers: layers.quivers,
    showStreamlines: layers.streamlines,
    showBathyContours: layers.contours,
    show3D: layout === 'split' || layout === '3d',
  };

  useEffect(() => {
    if (!externalControllerRef) return;
    externalControllerRef.current = {
      getViewState: () => viewStateRef.current,
      setViewState: (patch) => {
        if (patch.map2dField) setActive2DField(patch.map2dField);
        if (patch.map3dField) setActive3DField(patch.map3dField);
        if (
          patch.showQuivers !== undefined ||
          patch.showStreamlines !== undefined ||
          patch.showBathyContours !== undefined
        ) {
          setLayers((prev) => ({
            ...prev,
            quivers: patch.showQuivers ?? prev.quivers,
            streamlines: patch.showStreamlines ?? prev.streamlines,
            contours: patch.showBathyContours ?? prev.contours,
          }));
        }
        if (patch.show3D === false) setLayout('2d');
        else if (patch.show3D === true && layout === '2d') setLayout('split');
        const next = { ...viewStateRef.current, ...patch };
        viewStateRef.current = next;
        return next;
      },
      getProbes: () => probesRef.current,
      addProbe: (probe) => {
        setProbes((prev) => [...prev, probe]);
      },
      removeProbe: (probeId) => {
        const exists = probesRef.current.some((p) => p.id === probeId);
        if (exists) {
          setProbes((prev) => prev.filter((p) => p.id !== probeId));
        }
        return exists;
      },
      getHistory: () => historyRef.current,
      getLatestFrame: () => latestFrameRef.current,
      getBathymetry: () => (gridBathyRef.current.length > 0 ? gridBathyRef.current : null),
    };
    return () => {
      externalControllerRef.current = null;
    };
  }, [externalControllerRef, layout]);

  // Subscribe to SimWorkerClient events
  useEffect(() => {
    const unsubscribe = workerClient.subscribe((event) => {
      if (event.type === 'READY') {
        setGridState({
          nx: event.nx,
          ny: event.ny,
          dx: event.dx,
          dy: event.dy,
          bathymetry: event.bathymetry,
          staticMask: event.staticMask,
        });
      } else if (event.type === 'FRAME') {
        const now = performance.now();
        if (lastFrameTsRef.current > 0) {
          const dtMs = now - lastFrameTsRef.current;
          if (dtMs > 0 && dtMs < 2000) {
            const instFps = 1000 / dtMs;
            setFps((prev) => (prev === 0 ? instFps : prev * 0.8 + instFps * 0.2));
          }
        }
        lastFrameTsRef.current = now;

        historyRef.current.push(event);
        replayRef.current.push(event);
        setLatestFrame(event);
        setReplayCount(replayRef.current.length);
        setHistoryVersion((v) => v + 1);

        const st = runStatsRef.current;
        st.lastStep = event.step;
        st.simTime = event.time;
        st.stepMsSum += event.stepMs;
        st.frameCount += 1;
        if (event.cfl > st.maxCfl) st.maxCfl = event.cfl;
        st.wetFraction = event.telemetry.wetCellFraction;
        if (event.unstable) {
          st.unstable = true;
          flushRunSummary('unstable');
        }
      } else if (event.type === 'STATUS') {
        setSimState(event.state);
        setStatusMessage(event.message);
        if (event.state !== 'running') {
          lastFrameTsRef.current = 0;
        }
        if (event.state === 'unstable') {
          runStatsRef.current.unstable = true;
          flushRunSummary('unstable');
        }
      } else if (event.type === 'SNAPSHOT') {
        const snap: ExportedSnapshot = event.snapshot;
        const blob = new Blob([JSON.stringify(snap, null, 2)], {
          type: 'application/json',
        });
        downloadBlob(blob, `shel-${snap.scenario.id}-step${snap.step}.json`);
        trackLabFeatureUsed('snapshot_exported', { format: 'json', use_case_id: snap.scenario.id });
        trackToolUsed('export', 'snapshot_json', { use_case_id: snap.scenario.id });
      }
    });

    return () => {
      flushRunSummary('unmount');
      workerClient.pause();
      unsubscribe();
    };
  }, [workerClient, flushRunSummary]);

  // Initialize simulation whenever scenario changes
  useEffect(() => {
    historyRef.current.reset();
    replayRef.current.reset();
    setReplayCount(0);
    setReplayIndex(null);
    setLatestFrame(null);
    setFps(0);
    lastFrameTsRef.current = 0;

    // Clamp existing probes to new grid bounds
    const clampedProbes = probesRef.current.map((p) => ({
      ...p,
      ix: Math.max(0, Math.min(scenario.grid.nx - 1, p.ix)),
      iy: Math.max(0, Math.min(scenario.grid.ny - 1, p.iy)),
    }));
    setProbes(clampedProbes);
    workerClient.setProbes(clampedProbes);
    if (scenario.stage2?.enabled) {
      const default3D: FieldKey = scenario.stage2.baroclinic3D?.enabled ? 'temp_surf_3d' : 'u_surf_3d';
      setActive2DField(default3D);
    }
    workerClient.setActiveFields(activeFieldsRef.current);
    workerClient.init(scenario);
    setHistoryVersion((v) => v + 1);
  }, [scenario, workerClient]);

  // Update play speed live if running
  const isRunning = simState === 'running';
  const handleChangeStepsPerFrame = (next: number) => {
    setStepsPerFrame(next);
    if (isRunning) {
      workerClient.play(next, 60, activeFieldsRef.current);
    }
  };

  const handleTogglePlay = () => {
    if (isRunning) {
      workerClient.pause();
      flushRunSummary('pause');
    } else {
      setReplayIndex(null);
      runStatsRef.current.startStep = runStatsRef.current.lastStep;
      runStatsRef.current.unstable = false;
      trackSimulationRunStarted({
        scenario,
        backend: workerClient.backendName,
        trigger: 'telemetry_play',
        stepsPerFrame,
      });
      workerClient.play(stepsPerFrame, 60, activeFieldsRef.current);
    }
  };

  const handleStep = (count: number) => {
    if (isRunning) {
      workerClient.pause();
      flushRunSummary('pause');
    }
    setReplayIndex(null);
    trackSimulationRunStarted({
      scenario,
      backend: workerClient.backendName,
      trigger: 'telemetry_step',
      stepsPerFrame: count,
    });
    workerClient.step(count, activeFieldsRef.current);
  };

  const handleReset = () => {
    flushRunSummary('reset');
    workerClient.pause();
    historyRef.current.reset();
    replayRef.current.reset();
    runStatsRef.current = {
      startStep: 0,
      lastStep: 0,
      simTime: 0,
      stepMsSum: 0,
      frameCount: 0,
      maxCfl: 0,
      wetFraction: 1,
      unstable: false,
    };
    setReplayCount(0);
    setReplayIndex(null);
    setFps(0);
    lastFrameTsRef.current = 0;
    workerClient.setProbes(probesRef.current);
    workerClient.setActiveFields(activeFieldsRef.current);
    workerClient.init(scenario);
    setHistoryVersion((v) => v + 1);
  };

  const handleAddProbe = useCallback((ix: number, iy: number) => {
    setProbes((prev) => {
      if (prev.length >= 8) return prev;
      const nextProbe = createNextProbe(prev, ix, iy);
      historyRef.current.ensureProbeSeries(nextProbe.id);
      trackLabFeatureUsed('mooring_probe_added', {
        use_case_id: scenarioRef.current.id,
        probe_count: prev.length + 1,
      });
      trackToolUsed('analyze', 'mooring_probe', {
        use_case_id: scenarioRef.current.id,
        probe_count: prev.length + 1,
      });
      return [...prev, nextProbe];
    });
  }, []);

  const handleAddDefaultProbe = useCallback(() => {
    const idx = probesRef.current.length;
    const angle = idx * 1.15;
    const rx = Math.round(gridState.nx * (0.5 + 0.22 * Math.cos(angle)));
    const ry = Math.round(gridState.ny * (0.5 + 0.22 * Math.sin(angle)));
    handleAddProbe(
      Math.max(1, Math.min(gridState.nx - 2, rx)),
      Math.max(1, Math.min(gridState.ny - 2, ry)),
    );
  }, [gridState.nx, gridState.ny, handleAddProbe]);

  const handleRemoveProbe = useCallback((probeId: string) => {
    setProbes((prev) => prev.filter((p) => p.id !== probeId));
    historyRef.current.removeProbeSeries(probeId);
    setHistoryVersion((v) => v + 1);
  }, []);

  const [saveModalOpen, setSaveModalOpen] = useState(false);
  const [capturedThumbUrl, setCapturedThumbUrl] = useState<string | undefined>(undefined);
  const [savedToast, setSavedToast] = useState<string | null>(null);
  const [isRecordingWebm, setIsRecordingWebm] = useState(false);
  const videoRecorderRef = useRef<ActiveVideoRecorder | null>(null);

  const findPrimaryViewportCanvas = useCallback((): HTMLCanvasElement | null => {
    const canvases = Array.from(document.querySelectorAll('canvas'));
    return canvases.find((c) => c.width >= 160 && c.height >= 160) ?? canvases[0] ?? null;
  }, []);

  const handleToggleWebmRecord = () => {
    if (isRecordingWebm && videoRecorderRef.current) {
      videoRecorderRef.current.stop();
      videoRecorderRef.current = null;
      return;
    }
    const canvas = findPrimaryViewportCanvas();
    if (!canvas) return;
    try {
      videoRecorderRef.current = startCanvasWebmRecorder(
        canvas,
        `shel-${scenario.id}-step${displayedFrame?.step ?? 0}`,
        () => {
          setIsRecordingWebm(false);
          setSavedToast('Saved WebM video animation');
          setTimeout(() => setSavedToast(null), 3200);
          trackToolUsed('export', 'video_webm', { use_case_id: scenario.id });
        },
      );
      setIsRecordingWebm(true);
    } catch (err) {
      setSavedToast(err instanceof Error ? err.message : 'WebM recording unavailable');
      setTimeout(() => setSavedToast(null), 3500);
    }
  };

  const handleExportPublicationFigure = () => {
    const canvas = findPrimaryViewportCanvas();
    if (!canvas) return;
    const desc = FIELD_DESCRIPTORS[active2DField];
    const data = displayedFrame?.fields[active2DField];
    let minV = -1;
    let maxV = 1;
    if (data && data.length > 0) {
      minV = Infinity;
      maxV = -Infinity;
      for (let k = 0; k < data.length; k += 1) {
        const v = data[k];
        if (Number.isFinite(v)) {
          if (v < minV) minV = v;
          if (v > maxV) maxV = v;
        }
      }
      if (!Number.isFinite(minV) || !Number.isFinite(maxV) || minV === maxV) {
        minV = -1;
        maxV = 1;
      }
    }
    exportPublicationFigurePng({
      sourceCanvas: canvas,
      title: scenario.name,
      subtitle: `${scenario.planetary?.enabled ? 'Planetary Cubed-Sphere' : 'Arakawa C-Grid'} · ${desc.label}`,
      fieldLabel: desc.shortLabel,
      units: desc.units,
      colormap: desc.defaultColormap,
      minVal: minV,
      maxVal: maxV,
      simTimeSec: displayedFrame?.time ?? 0,
      step: displayedFrame?.step ?? 0,
      gridLabel: `${scenario.grid.nx}×${scenario.grid.ny}`,
      filenameBase: `shel-pub-${scenario.id}-step${displayedFrame?.step ?? 0}`,
    });
    setSavedToast('Exported publication figure (.png)');
    setTimeout(() => setSavedToast(null), 3200);
    trackToolUsed('export', 'publication_figure_png', {
      use_case_id: scenario.id,
      field: active2DField,
    });
  };

  const captureLiveThumb = useCallback(async (): Promise<string | undefined> => {
    const raw = map2DRef.current?.capturePngDataUrl();
    if (!raw) return undefined;
    return downscalePngDataUrl(raw, 560, 280);
  }, []);

  const handleOpenSavePreset = async () => {
    const thumb = await captureLiveThumb();
    setCapturedThumbUrl(thumb);
    setSaveModalOpen(true);
  };

  const handleExportMohid = () => {
    const out = downloadMohidProjectZip(scenario);
    setSavedToast(`Exported ${out.filename}`);
    setTimeout(() => setSavedToast(null), 3200);
    trackLabFeatureUsed('snapshot_exported', { format: 'mohid_zip', use_case_id: scenario.id });
    trackToolUsed('export', 'mohid_zip', { use_case_id: scenario.id, source: 'live_lab' });
  };

  const handleExportPng = () => {
    const dataUrl = map2DRef.current?.capturePngDataUrl();
    if (!dataUrl) return;
    const a = document.createElement('a');
    a.href = dataUrl;
    a.download = `shel-${scenario.id}-step${displayedFrame?.step ?? 0}.png`;
    document.body.appendChild(a);
    a.click();
    document.body.removeChild(a);
    trackToolUsed('export', 'map_png', { use_case_id: scenario.id });
  };

  const handleExportJson = () => {
    workerClient.exportSnapshot();
  };

  // Frame currently displayed across 2D & 3D viewports (live or scrubbed replay)
  const displayedFrame: FrameEvent | null =
    replayIndex !== null ? (replayRef.current.get(replayIndex) ?? latestFrame) : latestFrame;

  const isScrubbing = replayIndex !== null && replayIndex < replayCount - 1;
  const isUnstable = Boolean(displayedFrame?.unstable || simState === 'unstable' || simState === 'error');
  const cflVal = displayedFrame?.cfl ?? 0;
  const wetPct = displayedFrame ? displayedFrame.telemetry.wetCellFraction * 100 : 100;

  return (
    <div className="flex h-full min-h-0 flex-col bg-slate-950 text-slate-100">
      {/* Top Simulation Control Bar */}
      <div className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/95 px-3 py-2">
        {/* Left: Transport & Speed */}
        <div data-shel-handle="telemetry.transport" className="flex flex-wrap items-center gap-1.5">
          <button
            type="button"
            onClick={handleTogglePlay}
            className={`flex items-center gap-1.5 rounded-md px-3 py-1 text-xs font-semibold shadow transition ${
              isRunning
                ? 'bg-amber-500 text-slate-950 hover:bg-amber-400'
                : 'bg-emerald-500 text-slate-950 hover:bg-emerald-400'
            }`}
          >
            {isRunning ? <Pause className="h-3.5 w-3.5" /> : <Play className="h-3.5 w-3.5" />}
            {isRunning ? 'Pause' : 'Play'}
          </button>

          <button
            type="button"
            onClick={() => handleStep(1)}
            title="Advance 1 time step"
            className="flex items-center gap-1 rounded-md border border-slate-700 bg-slate-800 px-2 py-1 text-xs text-slate-200 hover:bg-slate-700"
          >
            <StepForward className="h-3.5 w-3.5" />
            +1
          </button>

          <button
            type="button"
            onClick={() => handleStep(10)}
            title="Advance 10 time steps"
            className="flex items-center gap-1 rounded-md border border-slate-700 bg-slate-800 px-2 py-1 text-xs text-slate-200 hover:bg-slate-700"
          >
            <FastForward className="h-3.5 w-3.5" />
            +10
          </button>

          <button
            type="button"
            onClick={handleReset}
            title="Reset simulation to t=0"
            className="flex items-center gap-1 rounded-md border border-slate-700 bg-slate-800 px-2 py-1 text-xs text-slate-200 hover:bg-slate-700"
          >
            <RotateCcw className="h-3.5 w-3.5" />
            Reset
          </button>

          <label className="ml-1 flex items-center gap-1.5 rounded-md border border-slate-800 bg-slate-950/70 px-2 py-1 text-[11px] text-slate-300">
            <span className="text-slate-400">Steps/f:</span>
            <input
              type="range"
              min={1}
              max={20}
              value={stepsPerFrame}
              onChange={(e) => handleChangeStepsPerFrame(Number(e.target.value))}
              className="w-16 accent-cyan-500"
              aria-label="Steps per frame"
            />
            <span className="w-5 text-right font-mono font-semibold text-cyan-300">
              {stepsPerFrame}
            </span>
          </label>
        </div>

        {/* Center: Live Readout Pills */}
        <div className="flex flex-wrap items-center gap-1.5 font-mono text-[11px]">
          <span className="rounded bg-slate-950 px-2 py-0.5 text-slate-300 ring-1 ring-slate-800">
            Step <b className="text-white">{displayedFrame?.step ?? 0}</b>
          </span>
          <span className="rounded bg-slate-950 px-2 py-0.5 text-slate-300 ring-1 ring-slate-800">
            t <b className="text-cyan-300">{formatSimTime(displayedFrame?.time ?? 0)}</b>
          </span>
          <button
            type="button"
            onClick={() => onOpenLexicon('var-cfl')}
            title="Courant–Friedrichs–Lewy stability number — click for Lexicon"
            className={`flex items-center gap-1 rounded bg-slate-950 px-2 py-0.5 ring-1 transition ${
              cflVal > 0.9
                ? 'text-rose-300 ring-rose-500/60'
                : cflVal > 0.65
                  ? 'text-amber-300 ring-amber-500/50'
                  : 'text-emerald-300 ring-slate-800 hover:ring-cyan-500/60'
            }`}
          >
            CFL <b>{cflVal.toFixed(3)}</b>
            <HelpCircle className="h-3 w-3 opacity-70" />
          </button>
          <span className="rounded bg-slate-950 px-2 py-0.5 text-slate-300 ring-1 ring-slate-800">
            <b>{fps > 0 ? fps.toFixed(0) : '—'}</b> FPS
          </span>
          <span className="rounded bg-slate-950 px-2 py-0.5 text-slate-400 ring-1 ring-slate-800">
            {displayedFrame ? `${displayedFrame.stepMs.toFixed(1)} ms` : '— ms'}
          </span>
          <span className="rounded bg-slate-950 px-2 py-0.5 text-emerald-300 ring-1 ring-slate-800">
            Wet <b>{wetPct.toFixed(1)}%</b>
          </span>
          {isUnstable && (
            <span
              title={statusMessage ?? 'Numerical instability (NaN/Inf) detected'}
              className="flex animate-pulse items-center gap-1 rounded bg-rose-600/30 px-2 py-0.5 font-sans text-[11px] font-bold text-rose-200 ring-1 ring-rose-500"
            >
              <AlertTriangle className="h-3.5 w-3.5" />
              UNSTABLE
            </span>
          )}
        </div>

        {/* Right: Layout Switcher, Analysis/Perturb, Export Dropdown, Save Preset & Edit Setup */}
        <div className="flex flex-wrap items-center gap-1.5">
          <div className="flex items-center overflow-hidden rounded-md border border-slate-700 bg-slate-950 text-[11px]">
            <span className="px-1.5 text-slate-500">
              <LayoutGrid className="h-3.5 w-3.5" />
            </span>
            {(
              [
                ['split', 'Split'],
                ['2d', '2D'],
                ['3d', '3D'],
                ['telemetry', 'Charts'],
              ] as const
            ).map(([id, label]) => (
              <button
                key={id}
                type="button"
                onClick={() => setLayout(id)}
                className={`px-2 py-1 font-medium transition ${
                  layout === id
                    ? 'bg-cyan-600 text-white'
                    : 'text-slate-300 hover:bg-slate-800 hover:text-white'
                }`}
              >
                {label}
              </button>
            ))}
          </div>

          <button
            type="button"
            data-testid="toggle-perturb-drawer-btn"
            data-shel-handle="telemetry.perturbDrawer"
            onClick={() =>
              setActiveDrawer((prev) => {
                const next = prev === 'perturb' ? 'none' : 'perturb';
                if (next === 'perturb') {
                  trackToolUsed('analyze', 'perturb_drifters', { use_case_id: scenario.id });
                }
                return next;
              })
            }
            title="Live Perturbations (Wave, Dye, Cyclone) & Lagrangian RK4 Drifters"
            className={`flex items-center gap-1 rounded-md border px-2 py-1 text-[11px] font-medium transition ${
              activeDrawer === 'perturb' || perturbMode !== 'inspect'
                ? 'border-amber-400/60 bg-amber-500/20 text-amber-200'
                : 'border-slate-700 bg-slate-800 text-slate-200 hover:bg-slate-700'
            }`}
          >
            <Sparkles className="h-3 w-3" />
            Perturb
          </button>

          {/* Consolidated Context-Aware Analysis Drawers Menu */}
          <div className="relative" ref={analysisMenuRef}>
            <button
              type="button"
              data-testid="live-analysis-menu-btn"
              onClick={() => setAnalysisMenuOpen((prev) => !prev)}
              aria-expanded={analysisMenuOpen}
              className={`flex items-center gap-1 rounded-md border px-2 py-1 text-[11px] font-medium transition ${
                activeDrawer === 'rhs' || activeDrawer === 'gfd' || activeDrawer === 'baroclinic'
                  ? 'border-cyan-400/60 bg-cyan-500/20 text-cyan-200'
                  : 'border-slate-700 bg-slate-800 text-slate-200 hover:bg-slate-700'
              }`}
              title="Open physics & diagnostics drawers (Force Balance, GFD Scales, 2-Layer)"
            >
              <Gauge className="h-3 w-3" />
              <span>
                {activeDrawer === 'rhs'
                  ? 'Force Balance'
                  : activeDrawer === 'gfd'
                    ? 'GFD Scales'
                    : activeDrawer === 'baroclinic'
                      ? '2-Layer'
                      : 'Analysis'}
              </span>
              <ChevronDown className="h-3 w-3 opacity-75" />
            </button>

            {analysisMenuOpen && (
              <div
                data-testid="live-analysis-dropdown"
                className="absolute right-0 z-40 mt-1.5 w-48 overflow-hidden rounded-lg border border-slate-700 bg-slate-900 py-1 shadow-2xl"
              >
                <button
                  type="button"
                  data-testid="toggle-rhs-drawer-btn"
                  data-shel-handle="telemetry.rhsDrawer"
                  onClick={() => {
                    setActiveDrawer((prev) => {
                      const next = prev === 'rhs' ? 'none' : 'rhs';
                      if (next === 'rhs') {
                        trackToolUsed('analyze', 'rhs_force_balance', { use_case_id: scenario.id });
                      }
                      return next;
                    });
                    setAnalysisMenuOpen(false);
                  }}
                  className={`flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs transition ${
                    activeDrawer === 'rhs'
                      ? 'bg-cyan-500/20 font-semibold text-cyan-200'
                      : 'text-slate-200 hover:bg-slate-800'
                  }`}
                >
                  <Gauge className="h-3.5 w-3.5 text-cyan-400" />
                  Force Balance (RHS)
                </button>
                <button
                  type="button"
                  data-testid="toggle-gfd-drawer-btn"
                  onClick={() => {
                    setActiveDrawer((prev) => {
                      const next = prev === 'gfd' ? 'none' : 'gfd';
                      if (next === 'gfd') {
                        trackToolUsed('analyze', 'gfd_scales', { use_case_id: scenario.id });
                      }
                      return next;
                    });
                    setAnalysisMenuOpen(false);
                  }}
                  className={`flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs transition ${
                    activeDrawer === 'gfd'
                      ? 'bg-emerald-500/20 font-semibold text-emerald-200'
                      : 'text-slate-200 hover:bg-slate-800'
                  }`}
                >
                  <Compass className="h-3.5 w-3.5 text-emerald-400" />
                  GFD Theory &amp; Scales
                </button>
                {!is3dCsr && (
                  <button
                    type="button"
                    data-testid="toggle-baroclinic-drawer-btn"
                    data-shel-handle="telemetry.baroclinicDrawer"
                    onClick={() => {
                      setActiveDrawer((prev) => {
                        const next = prev === 'baroclinic' ? 'none' : 'baroclinic';
                        if (next === 'baroclinic') {
                          trackToolUsed('analyze', 'baroclinic_drawer', { use_case_id: scenario.id });
                        }
                        return next;
                      });
                      setAnalysisMenuOpen(false);
                    }}
                    className={`flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs transition ${
                      activeDrawer === 'baroclinic'
                        ? 'bg-indigo-500/20 font-semibold text-indigo-200'
                        : 'text-slate-200 hover:bg-slate-800'
                    }`}
                  >
                    <Layers className="h-3.5 w-3.5 text-indigo-400" />
                    2-Layer Telemetry
                  </button>
                )}
              </div>
            )}
          </div>

          {/* Live WebM Recording Active Pill */}
          {isRecordingWebm && (
            <button
              type="button"
              onClick={handleToggleWebmRecord}
              className="flex animate-pulse items-center gap-1 rounded-md border border-rose-500/70 bg-rose-500/20 px-2 py-1 text-[11px] font-semibold text-rose-200 hover:bg-rose-500/30"
              title="Click to stop recording and download .webm video"
            >
              <Square className="h-3 w-3 fill-rose-400 text-rose-400" />
              <span>REC · Stop</span>
            </button>
          )}

          {/* Consolidated Export & Share Menu */}
          <div className="relative" ref={exportMenuRef}>
            <button
              type="button"
              data-testid="live-export-menu-btn"
              data-shel-handle="telemetry.export"
              onClick={() => setExportMenuOpen((prev) => !prev)}
              aria-expanded={exportMenuOpen}
              title="Export PNG, JSON snapshot, MOHID Water project (.zip), or Share URL"
              className="flex items-center gap-1 rounded-md border border-slate-700 bg-slate-800 px-2 py-1 text-[11px] font-medium text-slate-200 transition hover:bg-slate-700"
            >
              <Download className="h-3 w-3 text-cyan-400" />
              <span>Export</span>
              <ChevronDown className="h-3 w-3 opacity-75" />
            </button>

            {exportMenuOpen && (
              <div
                data-testid="live-export-dropdown"
                className="absolute right-0 z-40 mt-1.5 w-48 overflow-hidden rounded-lg border border-slate-700 bg-slate-900 py-1 shadow-2xl"
              >
                <button
                  type="button"
                  onClick={() => {
                    handleExportPng();
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-slate-200 transition hover:bg-slate-800"
                >
                  <Camera className="h-3.5 w-3.5 text-cyan-400" />
                  Save 2D Map (.png)
                </button>
                <button
                  type="button"
                  data-testid="live-export-pub-fig-btn"
                  onClick={() => {
                    handleExportPublicationFigure();
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-amber-200 transition hover:bg-slate-800"
                >
                  <Camera className="h-3.5 w-3.5 text-amber-400" />
                  Publication Figure (.png)
                </button>
                <button
                  type="button"
                  data-testid="live-record-webm-btn"
                  onClick={() => {
                    handleToggleWebmRecord();
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-rose-200 transition hover:bg-slate-800"
                >
                  <Video className="h-3.5 w-3.5 text-rose-400" />
                  {isRecordingWebm ? 'Stop & Save Video (.webm)' : 'Record Video (.webm)'}
                </button>
                <button
                  type="button"
                  data-testid="live-export-setup-sheet-btn"
                  onClick={() => {
                    setSheetModalOpen(true);
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-cyan-200 transition hover:bg-slate-800"
                >
                  <FileSpreadsheet className="h-3.5 w-3.5 text-cyan-400" />
                  Setup Sheet (.md/.html/.tex/PDF)
                </button>
                <button
                  type="button"
                  onClick={() => {
                    handleExportJson();
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-slate-200 transition hover:bg-slate-800"
                >
                  <Download className="h-3.5 w-3.5 text-slate-400" />
                  Frame Snapshot (.json)
                </button>
                <button
                  type="button"
                  data-testid="live-export-mohid-btn"
                  onClick={() => {
                    handleExportMohid();
                    setExportMenuOpen(false);
                  }}
                  className="flex w-full items-center gap-2 px-3 py-1.5 text-left text-xs text-emerald-200 transition hover:bg-slate-800"
                >
                  <FileArchive className="h-3.5 w-3.5 text-emerald-400" />
                  MOHID Project (.zip)
                </button>
                {onShareScenario && (
                  <button
                    type="button"
                    data-testid="share-scenario-btn"
                    data-shel-handle="nav.share"
                    onClick={() => {
                      onShareScenario();
                      setExportMenuOpen(false);
                    }}
                    className="flex w-full items-center gap-2 border-t border-slate-800 px-3 py-1.5 text-left text-xs text-cyan-200 transition hover:bg-slate-800"
                  >
                    <Link2 className="h-3.5 w-3.5 text-cyan-400" />
                    {shareFeedback ?? 'Copy Share URL'}
                  </button>
                )}
              </div>
            )}
          </div>

          <button
            type="button"
            data-testid="live-save-preset-btn"
            onClick={() => void handleOpenSavePreset()}
            title="Capture live 2D map PNG & save this model to your Presets Library"
            className="flex items-center gap-1 rounded-md border border-amber-500/50 bg-amber-500/15 px-2 py-1 text-[11px] font-semibold text-amber-200 hover:bg-amber-500/25"
          >
            <BookmarkPlus className="h-3 w-3" />
            Save Preset
          </button>

          {(savedToast || shareFeedback) && (
            <span
              data-testid="live-action-toast"
              className="inline-flex items-center gap-1 rounded-md border border-emerald-500/40 bg-emerald-950/75 px-2 py-1 text-[10.5px] font-medium text-emerald-200"
            >
              <Check className="h-3 w-3 text-emerald-400" />
              {savedToast ?? shareFeedback}
            </span>
          )}

          <button
            type="button"
            onClick={onEditScenario}
            title="Model setup is locked while in 2. Live Lab (use Perturb/Drifters to nudge live, or click here to edit parameters in 1. Model Builder)"
            className="flex items-center gap-1 rounded-md border border-cyan-500/40 bg-cyan-950/50 px-2 py-1 text-[11px] text-cyan-200 hover:bg-cyan-900/60"
          >
            <Lock className="h-3 w-3 text-amber-300" />
            <Sliders className="h-3 w-3" />
            Edit Setup
          </button>
        </div>
      </div>

      {/* Timeline Scrubbing Replay Bar */}
      <div className="flex items-center gap-2.5 border-b border-slate-800/80 bg-slate-950/90 px-3 py-1 text-[11px]">
        <span className="shrink-0 font-medium text-slate-400">
          Replay Buffer ({replayCount}/{replayRef.current.capacity}):
        </span>
        <input
          type="range"
          min={0}
          max={Math.max(0, replayCount - 1)}
          value={replayIndex !== null ? replayIndex : Math.max(0, replayCount - 1)}
          disabled={replayCount <= 1}
          onChange={(e) => {
            const idx = Number(e.target.value);
            if (isRunning) workerClient.pause();
            setReplayIndex(idx >= replayCount - 1 ? null : idx);
          }}
          className="flex-1 accent-amber-400 disabled:opacity-40"
          aria-label="Replay timeline scrubber"
        />
        {isScrubbing ? (
          <button
            type="button"
            onClick={() => setReplayIndex(null)}
            className="shrink-0 rounded bg-amber-500/20 px-2 py-0.5 font-mono text-[10px] font-semibold text-amber-300 ring-1 ring-amber-500/50 hover:bg-amber-500/30"
          >
            REPLAY #{(replayIndex ?? 0) + 1} · Jump to LIVE
          </button>
        ) : (
          <span className="shrink-0 rounded bg-emerald-500/15 px-2 py-0.5 font-mono text-[10px] font-semibold text-emerald-300 ring-1 ring-emerald-500/40">
            ● LIVE
          </span>
        )}
        <span className="hidden truncate text-[10px] text-slate-500 md:inline">
          {scenario.name} ({gridState.nx}×{gridState.ny})
        </span>
      </div>

      {/* Multi-Viewport Grid */}
      <div className="min-h-0 flex-1 overflow-auto p-2.5">
        {layout === 'split' && (
          <div className="grid h-full min-h-[760px] grid-cols-1 gap-2.5 xl:grid-cols-12 xl:grid-rows-12">
            <div data-shel-handle="telemetry.map2d" className="min-h-[380px] overflow-hidden xl:col-span-7 xl:row-span-7">
              <Map2DViewport
                ref={map2DRef}
                scenario={scenario}
                nx={gridState.nx}
                ny={gridState.ny}
                dx={gridState.dx}
                dy={gridState.dy}
                bathymetry={gridState.bathymetry}
                staticMask={gridState.staticMask}
                frame={displayedFrame}
                activeField={active2DField}
                onChangeField={setActive2DField}
                layers={layers}
                onChangeLayers={setLayers}
                probes={probes}
                onAddProbe={handleAddProbe}
                onRemoveProbe={handleRemoveProbe}
                onOpenLexicon={onOpenLexicon}
                hydro3dProp={hydro3d2DProp}
                onChangeHydro3DProp={setHydro3d2DProp}
                hydro3dSlicePropMode={hydro3dSlicePropMode}
                onChangeHydro3DSlicePropMode={setHydro3dSlicePropMode}
                hydro3dLayerK={hydro3dLayerK}
                onChangeHydro3DLayerK={setHydro3dLayerK}
                sharedTransect={sharedTransect}
                onChangeTransect={setSharedTransect}
                canvasOverlay={
                  perturbMode !== 'inspect' ||
                  (displayedFrame?.drifters?.count ?? 0) > 0 ||
                  activeCyclone?.active ? (
                    <DrifterCanvasOverlay
                      grid={{
                        nx: gridState.nx,
                        ny: gridState.ny,
                        dx: gridState.dx,
                        dy: gridState.dy,
                        xOrigin: scenario.grid.xOrigin,
                        yOrigin: scenario.grid.yOrigin,
                      }}
                      drifters={displayedFrame?.drifters ?? null}
                      mode={perturbMode}
                      settings={perturbSettings}
                      activeCyclone={activeCyclone}
                      onInjectPerturbation={handleInjectPerturbation}
                      onSpawnDrifters={handleSpawnDrifters}
                      onRequestTracerField={() => setActive2DField('tracer')}
                    />
                  ) : null
                }
              />
            </div>

            <div data-shel-handle="telemetry.surface3d" className="min-h-[380px] overflow-hidden xl:col-span-5 xl:row-span-7">
              {isPlanetary && scenario.planetary ? (
                <Globe3DViewport
                  planetary={scenario.planetary}
                  frame={displayedFrame}
                  layerK={planetaryLayerK}
                  levelLabels={displayedFrame?.planetary3dTelemetry?.levelLabels}
                  onChangeLayerK={isPlanetary3D ? handleChangePlanetaryLayerK : undefined}
                />
              ) : (
                <Surface3DViewport
                  nx={gridState.nx}
                  ny={gridState.ny}
                  dx={gridState.dx}
                  dy={gridState.dy}
                  bathymetry={gridState.bathymetry}
                  staticMask={gridState.staticMask}
                  frame={displayedFrame}
                  activeField={active3DField}
                  onChangeField={setActive3DField}
                  onOpenLexicon={onOpenLexicon}
                  twoLayer={scenario.twoLayer ?? null}
                  onVectorOverlayChange={setVector3DActive}
                  stage2Enabled={Boolean(scenario.stage2?.enabled)}
                  hydro3dColorProp={hydro3d3DColorProp}
                  onChangeHydro3DColorProp={setHydro3d3DColorProp}
                  hydro3dIsoProp={hydro3d3DIsoProp}
                  onChangeHydro3DIsoProp={setHydro3d3DIsoProp}
                  hydro3dLayerK={hydro3dLayerK}
                  sharedTransect={sharedTransect}
                  onChangeTransect={setSharedTransect}
                />
              )}
            </div>

            <div data-shel-handle="telemetry.charts" className="min-h-[280px] xl:col-span-12 xl:row-span-5">
              {isPlanetary3D ? (
                <MeridionalSlicePanel
                  telemetry={displayedFrame?.planetary3dTelemetry ?? null}
                  activeLayerK={planetaryLayerK}
                  onSelectLayerK={handleChangePlanetaryLayerK}
                  solarMultiplier={planetarySolarMult}
                  onChangeSolarMultiplier={handleChangePlanetarySolar}
                />
              ) : isPlanetary ? (
                <ZonalMeanPanel telemetry={displayedFrame?.planetaryTelemetry ?? null} />
              ) : (
                <TimeSeriesDashboard
                  history={historyRef.current}
                  historyVersion={historyVersion}
                  latestFrame={displayedFrame}
                  probes={probes}
                  onAddDefaultProbe={handleAddDefaultProbe}
                  onRemoveProbe={handleRemoveProbe}
                  onOpenLexicon={onOpenLexicon}
                />
              )}
            </div>
          </div>
        )}

        {layout === '2d' && (
          <div className="flex h-full min-h-[540px] flex-col gap-2.5">
            <div className="min-h-[420px] flex-1">
              <Map2DViewport
                ref={map2DRef}
                scenario={scenario}
                nx={gridState.nx}
                ny={gridState.ny}
                dx={gridState.dx}
                dy={gridState.dy}
                bathymetry={gridState.bathymetry}
                staticMask={gridState.staticMask}
                frame={displayedFrame}
                activeField={active2DField}
                onChangeField={setActive2DField}
                layers={layers}
                onChangeLayers={setLayers}
                probes={probes}
                onAddProbe={handleAddProbe}
                onRemoveProbe={handleRemoveProbe}
                onOpenLexicon={onOpenLexicon}
                hydro3dProp={hydro3d2DProp}
                onChangeHydro3DProp={setHydro3d2DProp}
                hydro3dSlicePropMode={hydro3dSlicePropMode}
                onChangeHydro3DSlicePropMode={setHydro3dSlicePropMode}
                hydro3dLayerK={hydro3dLayerK}
                onChangeHydro3DLayerK={setHydro3dLayerK}
                sharedTransect={sharedTransect}
                onChangeTransect={setSharedTransect}
                canvasOverlay={
                  perturbMode !== 'inspect' ||
                  (displayedFrame?.drifters?.count ?? 0) > 0 ||
                  activeCyclone?.active ? (
                    <DrifterCanvasOverlay
                      grid={{
                        nx: gridState.nx,
                        ny: gridState.ny,
                        dx: gridState.dx,
                        dy: gridState.dy,
                        xOrigin: scenario.grid.xOrigin,
                        yOrigin: scenario.grid.yOrigin,
                      }}
                      drifters={displayedFrame?.drifters ?? null}
                      mode={perturbMode}
                      settings={perturbSettings}
                      activeCyclone={activeCyclone}
                      onInjectPerturbation={handleInjectPerturbation}
                      onSpawnDrifters={handleSpawnDrifters}
                      onRequestTracerField={() => setActive2DField('tracer')}
                    />
                  ) : null
                }
              />
            </div>
          </div>
        )}

        {layout === '3d' && (
          <div className="flex h-full min-h-[540px] flex-col gap-2.5">
            <div className="min-h-[420px] flex-1">
              {isPlanetary && scenario.planetary ? (
                <Globe3DViewport
                  planetary={scenario.planetary}
                  frame={displayedFrame}
                  layerK={planetaryLayerK}
                  levelLabels={displayedFrame?.planetary3dTelemetry?.levelLabels}
                  onChangeLayerK={isPlanetary3D ? handleChangePlanetaryLayerK : undefined}
                />
              ) : (
                <Surface3DViewport
                  nx={gridState.nx}
                  ny={gridState.ny}
                  dx={gridState.dx}
                  dy={gridState.dy}
                  bathymetry={gridState.bathymetry}
                  staticMask={gridState.staticMask}
                  frame={displayedFrame}
                  activeField={active3DField}
                  onChangeField={setActive3DField}
                  onOpenLexicon={onOpenLexicon}
                  twoLayer={scenario.twoLayer ?? null}
                  onVectorOverlayChange={setVector3DActive}
                  stage2Enabled={Boolean(scenario.stage2?.enabled)}
                  hydro3dColorProp={hydro3d3DColorProp}
                  onChangeHydro3DColorProp={setHydro3d3DColorProp}
                  hydro3dIsoProp={hydro3d3DIsoProp}
                  onChangeHydro3DIsoProp={setHydro3d3DIsoProp}
                  hydro3dLayerK={hydro3dLayerK}
                  sharedTransect={sharedTransect}
                  onChangeTransect={setSharedTransect}
                />
              )}
            </div>
          </div>
        )}

        {layout === 'telemetry' && (
          <div className="h-full min-h-[540px]">
            <TimeSeriesDashboard
              history={historyRef.current}
              historyVersion={historyVersion}
              latestFrame={displayedFrame}
              probes={probes}
              onAddDefaultProbe={handleAddDefaultProbe}
              onRemoveProbe={handleRemoveProbe}
              onOpenLexicon={onOpenLexicon}
              expanded
            />
          </div>
        )}
      </div>

      {/* Collapsible Live Lab Extension Drawer (A4 Force Balance / B3 Perturb & Drifters / B4 2-Layer / B1 GFD Scales) */}
      {activeDrawer !== 'none' && (
        <aside
          aria-label="Live Lab Analysis Drawer"
          className="fixed bottom-0 right-0 top-12 z-30 flex w-full max-w-md flex-col border-l border-slate-800 bg-slate-950/95 shadow-2xl backdrop-blur"
        >
          <div className="flex items-center justify-between border-b border-slate-800 px-3 py-2">
            <div className="flex items-center gap-2">
              {activeDrawer === 'rhs' && <Gauge className="h-4 w-4 text-cyan-400" />}
              {activeDrawer === 'perturb' && <Sparkles className="h-4 w-4 text-amber-400" />}
              {activeDrawer === 'baroclinic' && <Layers className="h-4 w-4 text-indigo-400" />}
              {activeDrawer === 'gfd' && <Compass className="h-4 w-4 text-emerald-400" />}
              <span className="text-xs font-semibold text-slate-100">
                {activeDrawer === 'rhs' && 'Momentum RHS Force-Balance & Wake Inspector'}
                {activeDrawer === 'perturb' && 'Live Perturbations & Lagrangian RK4 Drifters'}
                {activeDrawer === 'baroclinic' && 'Two-Layer Reduced-Gravity Baroclinic Mode'}
                {activeDrawer === 'gfd' && 'GFD Analytical Scales (Rd, δS, δM, Leq)'}
              </span>
            </div>
            <button
              type="button"
              onClick={() => setActiveDrawer('none')}
              className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-white"
              aria-label="Close Live Lab Drawer"
            >
              <X className="h-4 w-4" />
            </button>
          </div>
          <div className="min-h-0 flex-1 overflow-y-auto p-3">
            {activeDrawer === 'rhs' && (
              <ForceBalanceDrawer
                scenarioOverride={scenario}
                workerClientOverride={workerClient}
                onSelectField={(field) => setActive2DField(field)}
              />
            )}
            {activeDrawer === 'perturb' && (
              <DriftersPerturbDrawer
                scenarioOverride={scenario}
                workerClientOverride={workerClient}
                modeOverride={perturbMode}
                onChangeModeOverride={setPerturbMode}
              />
            )}
            {activeDrawer === 'baroclinic' && (
              <BaroclinicControlDrawer
                scenarioOverride={scenario}
                workerClientOverride={workerClient}
                onSelectField={(field) => setActive2DField(field)}
                onEditScenario={onEditScenario}
              />
            )}
            {activeDrawer === 'gfd' && (
              <GfdTheoryBadge scenario={scenario} onOpenLexicon={onOpenLexicon} />
            )}
          </div>
        </aside>
      )}

      <SavePresetModal
        open={saveModalOpen}
        scenario={scenario}
        initialThumbnailDataUrl={capturedThumbUrl}
        liveContext={{
          step: displayedFrame?.step,
          simTimeSec: displayedFrame?.time,
          activeFieldLabel: scenario.stage2?.enabled ? hydro3d2DProp : active2DField,
        }}
        onRecapturePng={captureLiveThumb}
        onSaved={(saved) => {
          setSavedToast(`Saved "${saved.title}" to Experiment Atlas`);
          setTimeout(() => setSavedToast(null), 3800);
          trackLabFeatureUsed('snapshot_exported', { format: 'user_preset', use_case_id: saved.id });
          trackToolUsed('export', 'user_preset_save', { use_case_id: saved.id });
        }}
        onClose={() => setSaveModalOpen(false)}
      />
      <ExperimentSheetModal
        open={sheetModalOpen}
        scenario={scenario}
        onClose={() => setSheetModalOpen(false)}
      />
    </div>
  );
}

export default TelemetryLabWorkspace;
