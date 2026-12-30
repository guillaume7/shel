/**
 * Gate X-INT integration hook wiring together:
 * - Stream X1 (`createShelLabBridge`, `mountWindowBridge`)
 * - Stream X3 (`createSecondBrainStore`, `createSecondBrainHandles`)
 * - Stream X4 (`AiAssistantDrawer` consumer props)
 * - Existing `useLabStore()` + `SimWorkerClient` + Live Lab viewport/probe bridge
 * - Privacy-safe anonymous PostHog handle counters (zero keys/prompts/note text)
 */

import { useEffect, useMemo, useRef, type MutableRefObject } from 'react';
import {
  FIELD_ID_MAP,
  type FieldKey,
  type FrameEvent,
  type MooringProbeSpec,
  type ScenarioConfig,
  type SecondBrainStore,
  type ShelLabAiBridge,
  type StatusEvent,
} from '../contracts';
import {
  createScientificWebHandles,
  createShelLabBridge,
  mountWindowBridge,
  type LabControlAdapter,
  type TelemetryViewState,
} from '../features/ai-handles';
import { encodeScenarioToUrlToken } from '../features/builder/serialization';
import { createSecondBrainHandles, createSecondBrainStore } from '../features/second-brain';
import { TelemetryHistoryBuffer } from '../features/telemetry/telemetryStore';
import { useLabStore, type LabTab } from '../state/labStore';
import { trackLabFeatureUsed, trackToolUsed } from '../telemetry/analytics';
import { labExtensionRegistry } from './labExtensionRegistry';

const ALL_CORE_FIELDS = Object.keys(FIELD_ID_MAP) as FieldKey[];

export interface LiveTelemetryBridgeHandle {
  getViewState(): TelemetryViewState;
  setViewState(patch: Partial<TelemetryViewState>): TelemetryViewState;
  getProbes(): MooringProbeSpec[];
  addProbe(probe: MooringProbeSpec): void;
  removeProbe(probeId: string): boolean;
  getHistory(): TelemetryHistoryBuffer;
  getLatestFrame(): FrameEvent | null;
  getBathymetry(): Float32Array | null;
}

export interface ShelAiIntegrationResult {
  bridge: ShelLabAiBridge;
  brainStore: SecondBrainStore;
  telemetryControllerRef: MutableRefObject<LiveTelemetryBridgeHandle | null>;
}

const VALID_CORE_TABS = new Set<LabTab>(['atlas', 'builder', 'telemetry', 'stencil', 'lexicon']);

export function useShelAiIntegration(): ShelAiIntegrationResult {
  const store = useLabStore();
  const storeRef = useRef(store);
  storeRef.current = store;

  // Persistent app-level fallback telemetry state so AI handles work even while on Builder/Stencil tabs
  const latestFrameRef = useRef<FrameEvent | null>(null);
  const bathymetryRef = useRef<Float32Array | null>(null);
  const historyRef = useRef<TelemetryHistoryBuffer>(new TelemetryHistoryBuffer(1600));
  const simStateRef = useRef<StatusEvent['state']>('idle');
  const fallbackProbesRef = useRef<MooringProbeSpec[]>([]);
  const fallbackViewRef = useRef<TelemetryViewState>({
    map2dField: 'eta',
    map3dField: 'eta',
    showQuivers: true,
    showStreamlines: false,
    showBathyContours: true,
    show3D: true,
  });

  // Optional live attachment from TelemetryLabWorkspace when mounted
  const telemetryControllerRef = useRef<LiveTelemetryBridgeHandle | null>(null);

  // Pending frame waiters for deterministic `sim.step` / `sim.runUntil`
  const frameWaitersRef = useRef<Array<(frame: FrameEvent) => void>>([]);

  // Subscribe persistently to the active workerClient
  useEffect(() => {
    const client = store.workerClient;
    const unsub = client.subscribe((event) => {
      if (event.type === 'READY') {
        bathymetryRef.current = event.bathymetry;
      } else if (event.type === 'STATUS') {
        simStateRef.current = event.state;
      } else if (event.type === 'FRAME') {
        latestFrameRef.current = event;
        historyRef.current.push(event);
        if (frameWaitersRef.current.length > 0) {
          const waiters = frameWaitersRef.current.splice(0, frameWaitersRef.current.length);
          for (const resolve of waiters) {
            resolve(event);
          }
        }
      }
    });
    return unsub;
  }, [store.workerClient]);

  // Singleton client-side IndexedDB Second Brain store
  const brainStore = useMemo<SecondBrainStore>(
    () =>
      createSecondBrainStore({
        extraSeedNotes: () => labExtensionRegistry.listTutorialSeedNotes(),
      }),
    [],
  );

  useEffect(() => {
    void brainStore.init();
  }, [brainStore]);

  // Singleton ShelLabAiBridge wired to live storeRef + workerClient + telemetryControllerRef
  const bridge = useMemo<ShelLabAiBridge>(() => {
    const waitForNextFrame = (timeoutMs = 8000): Promise<FrameEvent | null> =>
      new Promise((resolve) => {
        const timer = window.setTimeout(() => {
          const idx = frameWaitersRef.current.indexOf(onFrame);
          if (idx >= 0) frameWaitersRef.current.splice(idx, 1);
          resolve(latestFrameRef.current);
        }, timeoutMs);
        const onFrame = (frame: FrameEvent) => {
          window.clearTimeout(timer);
          resolve(frame);
        };
        frameWaitersRef.current.push(onFrame);
      });

    const adapter: LabControlAdapter = {
      getActiveTab: () => storeRef.current.tab,
      getAvailableTabs: () => [
        'builder',
        'telemetry',
        'stencil',
        'lexicon',
        ...labExtensionRegistry.listWorkspaceTabs().map((t) => t.id),
      ],
      getEngineBackend: () => storeRef.current.engineBackend,
      getSimState: () =>
        storeRef.current.workerStatus !== 'idle'
          ? storeRef.current.workerStatus
          : simStateRef.current,
      getScenario: () => storeRef.current.scenario,
      getLatestFrame: () =>
        telemetryControllerRef.current?.getLatestFrame() ?? latestFrameRef.current,
      getTelemetryHistory: () =>
        telemetryControllerRef.current?.getHistory() ?? historyRef.current,
      getBathymetryField: () =>
        telemetryControllerRef.current?.getBathymetry() ?? bathymetryRef.current,
      getProbes: () =>
        telemetryControllerRef.current?.getProbes() ?? fallbackProbesRef.current,
      getViewState: () =>
        telemetryControllerRef.current?.getViewState() ?? fallbackViewRef.current,
      getBaseUrl: () =>
        typeof window !== 'undefined'
          ? `${window.location.origin}${window.location.pathname}`
          : 'https://guillaume7.github.io/shel/',

      navigate(tab) {
        if (VALID_CORE_TABS.has(tab as LabTab)) {
          storeRef.current.setTab(tab as LabTab);
        }
      },
      openLexicon(entryId) {
        storeRef.current.openLexiconDrawer(entryId);
      },
      openStencil(req) {
        storeRef.current.openStencilLab({
          property: req.property,
          topology: req.topology ?? 'inner',
          boundaryMask: req.boundaryMask ?? 0,
          wallSlip: req.wallSlip,
          openBcScheme: req.openBcScheme,
        });
      },
      setScenario(next: ScenarioConfig) {
        storeRef.current.setScenario(next);
      },

      async simInit(scenarioOverride) {
        const target = scenarioOverride ?? storeRef.current.scenario;
        if (scenarioOverride) {
          storeRef.current.setScenario(scenarioOverride);
        }
        historyRef.current = new TelemetryHistoryBuffer(1600);
        const waiter = waitForNextFrame(6000);
        storeRef.current.workerClient.init(target);
        await waiter;
      },
      simPlay(opts) {
        const fields = opts?.activeFields ?? ALL_CORE_FIELDS;
        storeRef.current.workerClient.play(
          opts?.stepsPerFrame ?? 2,
          opts?.targetFps ?? 30,
          fields,
        );
      },
      simPause() {
        storeRef.current.workerClient.pause();
      },
      async simStep(count, activeFields) {
        if (!latestFrameRef.current) {
          historyRef.current = new TelemetryHistoryBuffer(1600);
          const initWait = waitForNextFrame(6000);
          storeRef.current.workerClient.init(storeRef.current.scenario);
          await initWait;
        }
        const waiter = waitForNextFrame(8000);
        storeRef.current.workerClient.step(count, activeFields ?? ALL_CORE_FIELDS);
        return waiter;
      },
      async simReset() {
        historyRef.current = new TelemetryHistoryBuffer(1600);
        const waiter = waitForNextFrame(6000);
        storeRef.current.workerClient.init(storeRef.current.scenario);
        await waiter;
      },

      addProbe(probe) {
        if (telemetryControllerRef.current) {
          telemetryControllerRef.current.addProbe(probe);
        } else {
          fallbackProbesRef.current = [...fallbackProbesRef.current, probe];
          storeRef.current.workerClient.setProbes(fallbackProbesRef.current);
        }
      },
      removeProbe(probeId) {
        if (telemetryControllerRef.current) {
          return telemetryControllerRef.current.removeProbe(probeId);
        }
        const before = fallbackProbesRef.current.length;
        fallbackProbesRef.current = fallbackProbesRef.current.filter((p) => p.id !== probeId);
        storeRef.current.workerClient.setProbes(fallbackProbesRef.current);
        return fallbackProbesRef.current.length < before;
      },
      setViewState(patch) {
        if (telemetryControllerRef.current) {
          return telemetryControllerRef.current.setViewState(patch);
        }
        fallbackViewRef.current = { ...fallbackViewRef.current, ...patch };
        return fallbackViewRef.current;
      },
    };

    return createShelLabBridge(adapter, { extensionRegistry: labExtensionRegistry });
  }, []);

  // Register Second Brain handles onto the bridge + mount window.__SHEL_LAB__ + privacy-safe analytics
  useEffect(() => {
    const brainHandles = createSecondBrainHandles(brainStore, {
      getCurrentLabContext: () => {
        const sc = storeRef.current.scenario;
        const frame =
          telemetryControllerRef.current?.getLatestFrame() ?? latestFrameRef.current;
        const { token } = encodeScenarioToUrlToken(sc, false);
        return {
          scenarioSummary: {
            id: sc.id,
            name: sc.name,
            nx: sc.grid.nx,
            ny: sc.grid.ny,
            dx: sc.grid.dx,
            dy: sc.grid.dy,
            dt: sc.time.dt,
            integrator: sc.time.integrator,
            coriolisEnabled: sc.physics.coriolis.enabled,
            wettingDryingEnabled: sc.wettingDrying.enabled,
          },
          telemetrySummary: frame
            ? {
                step: frame.step,
                timeSec: frame.time,
                totalEnergy: frame.telemetry.totalEnergy,
                kineticEnergy: frame.telemetry.kineticEnergy,
                potentialEnergy: frame.telemetry.potentialEnergy,
                volume: frame.telemetry.volume,
                maxEta: frame.telemetry.maxEta,
                maxSpeed: frame.telemetry.maxSpeed,
                cfl: frame.cfl,
              }
            : undefined,
          scenarioHash: `#scenario=${token}`,
        };
      },
    });

    const webHandles = createScientificWebHandles();
    const unregisterFns = [...brainHandles, ...webHandles].map((def) => bridge.registerHandle(def));
    const unmountWindow = mountWindowBridge(bridge);
    const unsubEvents = bridge.subscribe((ev) => {
      if (ev.type === 'HANDLE_INVOKED') {
        if (ev.name.startsWith('data.export')) {
          trackLabFeatureUsed('data_exported', { handle: ev.name, ok: ev.ok });
          trackToolUsed('export', 'ai_data_export', { handle: ev.name, ok: ev.ok });
        } else if (ev.name.startsWith('web.')) {
          trackLabFeatureUsed('ai_handle_invoked', { handle: ev.name, ok: ev.ok, kind: 'web' });
          trackToolUsed('ai-tutor', 'web_handle_invoked', { handle: ev.name, ok: ev.ok });
        } else if (ev.name === 'brain.upsertNote' || ev.name === 'brain.logExperiment') {
          trackLabFeatureUsed('second_brain_note_saved', { handle: ev.name, ok: ev.ok });
          trackToolUsed('ai-tutor', 'second_brain_note_saved', { handle: ev.name, ok: ev.ok });
        } else {
          trackLabFeatureUsed('ai_handle_invoked', { handle: ev.name, ok: ev.ok });
          trackToolUsed('ai-tutor', 'handle_invoked', { handle: ev.name, ok: ev.ok });
        }
      }
    });

    return () => {
      unsubEvents();
      unmountWindow();
      for (const rm of unregisterFns) {
        rm();
      }
    };
  }, [bridge, brainStore]);

  return { bridge, brainStore, telemetryControllerRef };
}
