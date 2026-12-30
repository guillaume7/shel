/**
 * Centralized lightweight React state store for the SHEL WASM Numerical Laboratory.
 * Coordinates workspace routing, ScenarioConfig state, WASM/Mock engine selection,
 * URL hash scenario sharing (#scenario=<base64-json>), instability recovery,
 * and cross-workspace deep links (Lexicon Drawer & C-Grid Stencil Lab).
 */

import {
  createContext,
  createElement,
  useCallback,
  useContext,
  useEffect,
  useMemo,
  useRef,
  useState,
  type ReactNode,
} from 'react';
import {
  createDefaultScenario,
  type LexiconStencilLink,
  type ScenarioConfig,
  type SimWorkerClient,
  type StatusEvent,
} from '../contracts';
import {
  computeStabilityMetrics,
  decodeScenarioFromUrlToken,
  encodeScenarioToUrlToken,
  evaluateBathymetry,
  evaluateInitialElevation,
  roundSafeDt,
} from '../features/builder';
import { resolveLexiconEntry } from '../features/lexicon/lexiconData';
import {
  initAnalytics,
  trackFixDtClicked,
  trackLabFeatureUsed,
  trackLabSessionStarted,
  trackLexiconEntryOpened,
  trackSimulationInstability,
  trackSimulationRunStarted,
  trackStencilMethodApplied,
  trackToolUsed,
  trackUseCaseSelected,
  trackWorkspaceTabViewed,
} from '../telemetry/analytics';
import { createSimWorkerClient, type EngineBackend } from '../worker/wasmWorkerClient';

export type LabTab =
  | 'atlas'
  | 'builder'
  | 'telemetry'
  | 'stencil'
  | 'lexicon'
  | 'twin-diff'
  | 'dispersion-lab'
  | 'assimilation'
  | 'missions'
  | 'webgpu';

export interface ShareResult {
  url: string;
  strippedCustomArrays: boolean;
  copied: boolean;
}

/**
 * Safely merge a partial ScenarioConfig patch (e.g. from Stencil Lab's Method Builder)
 * onto an existing ScenarioConfig without losing nested sibling properties.
 */
export function applyScenarioPatch(
  prev: ScenarioConfig,
  patch: Partial<ScenarioConfig>,
): ScenarioConfig {
  return {
    ...prev,
    ...patch,
    grid: patch.grid ? { ...prev.grid, ...patch.grid } : prev.grid,
    time: patch.time ? { ...prev.time, ...patch.time } : prev.time,
    physics: patch.physics
      ? {
          ...prev.physics,
          ...patch.physics,
          coriolis: patch.physics.coriolis
            ? { ...prev.physics.coriolis, ...patch.physics.coriolis }
            : prev.physics.coriolis,
          viscosity: patch.physics.viscosity
            ? { ...prev.physics.viscosity, ...patch.physics.viscosity }
            : prev.physics.viscosity,
          advection: patch.physics.advection
            ? { ...prev.physics.advection, ...patch.physics.advection }
            : prev.physics.advection,
          bottomFriction: patch.physics.bottomFriction
            ? { ...prev.physics.bottomFriction, ...patch.physics.bottomFriction }
            : prev.physics.bottomFriction,
          wind: patch.physics.wind
            ? { ...prev.physics.wind, ...patch.physics.wind }
            : prev.physics.wind,
        }
      : prev.physics,
    boundaryConditions: patch.boundaryConditions
      ? {
          ...prev.boundaryConditions,
          ...patch.boundaryConditions,
          sides: patch.boundaryConditions.sides
            ? {
                north: {
                  ...prev.boundaryConditions.sides.north,
                  ...patch.boundaryConditions.sides.north,
                },
                south: {
                  ...prev.boundaryConditions.sides.south,
                  ...patch.boundaryConditions.sides.south,
                },
                east: {
                  ...prev.boundaryConditions.sides.east,
                  ...patch.boundaryConditions.sides.east,
                },
                west: {
                  ...prev.boundaryConditions.sides.west,
                  ...patch.boundaryConditions.sides.west,
                },
              }
            : prev.boundaryConditions.sides,
        }
      : prev.boundaryConditions,
    wettingDrying: patch.wettingDrying
      ? { ...prev.wettingDrying, ...patch.wettingDrying }
      : prev.wettingDrying,
    bathymetry: patch.bathymetry ? { ...prev.bathymetry, ...patch.bathymetry } : prev.bathymetry,
    initialElevation: patch.initialElevation
      ? { ...prev.initialElevation, ...patch.initialElevation }
      : prev.initialElevation,
    initialVelocity: patch.initialVelocity
      ? { ...prev.initialVelocity, ...patch.initialVelocity }
      : prev.initialVelocity,
    tracer: patch.tracer ? { ...prev.tracer, ...patch.tracer } : prev.tracer,
  };
}

/**
 * Decode a ScenarioConfig from `window.location.hash` or `window.location.search` if present.
 */
export function readScenarioFromUrl(hash: string, search = ''): ScenarioConfig | null {
  const raw = hash.includes('scenario=') ? hash : search.includes('scenario=') ? search : '';
  if (!raw) return null;
  const res = decodeScenarioFromUrlToken(raw);
  return res.ok ? res.scenario : null;
}

/**
 * Build a `#scenario=<base64url-json>` hash string for URL sharing.
 */
export function buildScenarioShareHash(scenario: ScenarioConfig): {
  hash: string;
  strippedCustomArrays: boolean;
} {
  const { token, strippedCustomArrays } = encodeScenarioToUrlToken(scenario, false);
  return { hash: `#scenario=${token}`, strippedCustomArrays };
}

/**
 * Compute a safe conservative time step for recovery after CFL/NaN blow-up.
 */
export function computeSafeRecoveryDt(scenario: ScenarioConfig): number {
  const depthField = evaluateBathymetry(scenario);
  const etaField = evaluateInitialElevation(scenario, depthField);
  const metrics = computeStabilityMetrics(scenario, depthField, etaField);
  if (Number.isFinite(metrics.suggestedSafeDt) && metrics.suggestedSafeDt > 0) {
    // If suggestedSafeDt is somehow >= current dt (e.g. nonlinear bore instability), halve current dt
    const target =
      metrics.suggestedSafeDt < scenario.time.dt
        ? metrics.suggestedSafeDt
        : roundSafeDt(scenario.time.dt * 0.5);
    return Math.max(0.05, target);
  }
  return Math.max(0.05, roundSafeDt(scenario.time.dt * 0.5));
}

export interface LabStoreValue {
  tab: LabTab;
  setTab: (next: LabTab) => void;
  scenario: ScenarioConfig;
  setScenario: (next: ScenarioConfig) => void;
  engineBackend: EngineBackend;
  setEngineBackend: (next: EngineBackend) => void;
  workerClient: SimWorkerClient;
  workerStatus: StatusEvent['state'];
  workerStatusMessage?: string;
  dismissStatusBanner: () => void;
  drawerLexiconId: string | null;
  lexiconSelectedId: string | null;
  openLexiconDrawer: (entryId: string) => void;
  closeLexiconDrawer: () => void;
  stencilPreset: LexiconStencilLink | null;
  openStencilLab: (preset: LexiconStencilLink) => void;
  runScenarioInLab: () => void;
  launchScenarioInLab: (next: ScenarioConfig) => void;
  applyMethodAndRun: (patch: Partial<ScenarioConfig>) => void;
  returnToBuilderAndFixDt: () => void;
  shareScenarioUrl: () => Promise<ShareResult>;
}

const LabStoreContext = createContext<LabStoreValue | null>(null);

export function LabProvider({ children }: { children: ReactNode }) {
  const loadedFromUrlRef = useRef(false);
  const [scenario, setScenarioState] = useState<ScenarioConfig>(() => {
    if (typeof window !== 'undefined') {
      const fromUrl = readScenarioFromUrl(window.location.hash, window.location.search);
      if (fromUrl) {
        loadedFromUrlRef.current = true;
        return fromUrl;
      }
    }
    return createDefaultScenario();
  });
  const [tab, setTabState] = useState<LabTab>(() => (loadedFromUrlRef.current ? 'builder' : 'atlas'));

  // Default to real compiled Rust WASM engine
  const [engineBackend, setEngineBackendState] = useState<EngineBackend>('wasm');
  const [drawerLexiconId, setDrawerLexiconId] = useState<string | null>(null);
  const [lexiconSelectedId, setLexiconSelectedId] = useState<string | null>(null);
  const [stencilPreset, setStencilPreset] = useState<LexiconStencilLink | null>(null);
  const [workerStatus, setWorkerStatus] = useState<StatusEvent['state']>('idle');
  const [workerStatusMessage, setWorkerStatusMessage] = useState<string | undefined>(undefined);

  const scenarioRef = useRef(scenario);
  scenarioRef.current = scenario;
  const backendRef = useRef(engineBackend);
  backendRef.current = engineBackend;
  const lastInstabilityKeyRef = useRef<string | null>(null);

  // Initialize PostHog telemetry once on client mount
  useEffect(() => {
    initAnalytics();
    trackLabSessionStarted({
      scenario: scenarioRef.current,
      engineBackend: backendRef.current,
      fromSharedUrl: loadedFromUrlRef.current,
    });
  }, []);

  const setTab = useCallback((next: LabTab) => {
    setTabState(next);
    trackWorkspaceTabViewed(next, scenarioRef.current);
    if (
      next === 'stencil' ||
      next === 'twin-diff' ||
      next === 'dispersion-lab' ||
      next === 'assimilation' ||
      next === 'missions' ||
      next === 'webgpu'
    ) {
      trackToolUsed('analyze', next, { use_case_id: scenarioRef.current.id });
    }
  }, []);

  const [workerClient, setWorkerClient] = useState<SimWorkerClient>(() =>
    createSimWorkerClient(engineBackend),
  );
  const initialWorkerRef = useRef<SimWorkerClient | null>(workerClient);

  // Manage worker lifecycle safely under React 19 StrictMode double-mount and backend switches
  useEffect(() => {
    let client: SimWorkerClient;
    if (initialWorkerRef.current && initialWorkerRef.current.backendName === engineBackend) {
      client = initialWorkerRef.current;
      initialWorkerRef.current = null;
    } else {
      client = createSimWorkerClient(engineBackend);
      setWorkerClient(client);
    }
    return () => {
      client.dispose();
    };
  }, [engineBackend]);

  // Monitor worker status globally for instability/error recovery banner
  useEffect(() => {
    setWorkerStatus('idle');
    setWorkerStatusMessage(undefined);
    lastInstabilityKeyRef.current = null;
    const unsub = workerClient.subscribe((event) => {
      if (event.type === 'STATUS') {
        setWorkerStatus(event.state);
        setWorkerStatusMessage(event.message);
        if (event.state === 'unstable' || event.state === 'error') {
          const key = `${scenarioRef.current.id}:${event.state}:${event.message ?? ''}`;
          if (lastInstabilityKeyRef.current !== key) {
            lastInstabilityKeyRef.current = key;
            trackSimulationInstability({
              scenario: scenarioRef.current,
              backend: backendRef.current,
              message: event.message,
            });
          }
        }
      } else if (event.type === 'READY') {
        setWorkerStatus('paused');
        setWorkerStatusMessage(undefined);
        lastInstabilityKeyRef.current = null;
      } else if (event.type === 'FRAME' && event.unstable) {
        setWorkerStatus('unstable');
        const key = `${scenarioRef.current.id}:frame:${event.step}`;
        if (lastInstabilityKeyRef.current !== key) {
          lastInstabilityKeyRef.current = key;
          trackSimulationInstability({
            scenario: scenarioRef.current,
            backend: backendRef.current,
            step: event.step,
            cfl: event.cfl,
            message: 'Non-finite or CFL instability detected during stepping',
          });
        }
      }
    });
    return unsub;
  }, [workerClient]);

  // Listen to browser hashchange so shared #scenario=... URLs load dynamically
  useEffect(() => {
    if (typeof window === 'undefined') return;
    const onHashChange = () => {
      const parsed = readScenarioFromUrl(window.location.hash, window.location.search);
      if (parsed) {
        setScenarioState(parsed);
      }
    };
    window.addEventListener('hashchange', onHashChange);
    return () => window.removeEventListener('hashchange', onHashChange);
  }, []);

  const setScenario = useCallback((next: ScenarioConfig) => {
    if (next.id !== scenarioRef.current.id) {
      trackUseCaseSelected(next);
    }
    setScenarioState(next);
  }, []);

  const setEngineBackend = useCallback((next: EngineBackend) => {
    if (next !== backendRef.current) {
      trackLabFeatureUsed('engine_backend_switched', { from: backendRef.current, to: next });
    }
    setEngineBackendState(next);
  }, []);

  const dismissStatusBanner = useCallback(() => {
    setWorkerStatus('paused');
    setWorkerStatusMessage(undefined);
  }, []);

  const openLexiconDrawer = useCallback((entryId: string) => {
    setDrawerLexiconId(entryId);
    setLexiconSelectedId(entryId);
    const entry = resolveLexiconEntry(entryId);
    trackLexiconEntryOpened(entry?.id ?? entryId, 'drawer', {
      entryTitle: entry?.title,
      entryCategory: entry?.category,
      staggerLocation: entry?.staggerLocation,
    });
  }, []);

  const closeLexiconDrawer = useCallback(() => {
    setDrawerLexiconId(null);
  }, []);

  const openStencilLab = useCallback((preset: LexiconStencilLink) => {
    setDrawerLexiconId(null);
    setStencilPreset({ ...preset });
    setTabState('stencil');
    trackWorkspaceTabViewed('stencil', scenarioRef.current);
    trackToolUsed('analyze', 'stencil', {
      use_case_id: scenarioRef.current.id,
      via: 'lexicon_link',
    });
  }, []);

  const runScenarioInLab = useCallback(() => {
    setWorkerStatus('idle');
    setWorkerStatusMessage(undefined);
    trackSimulationRunStarted({
      scenario: scenarioRef.current,
      backend: backendRef.current,
      trigger: 'builder_run',
    });
    // Pass a fresh top-level reference so TelemetryLabWorkspace initializes cleanly
    setScenarioState((prev) => ({ ...prev }));
    setTabState('telemetry');
  }, []);

  const launchScenarioInLab = useCallback((next: ScenarioConfig) => {
    setWorkerStatus('idle');
    setWorkerStatusMessage(undefined);
    if (next.id !== scenarioRef.current.id) {
      trackUseCaseSelected(next);
    }
    trackSimulationRunStarted({
      scenario: next,
      backend: backendRef.current,
      trigger: 'builder_run',
    });
    setScenarioState({ ...next });
    setTabState('telemetry');
  }, []);

  const applyMethodAndRun = useCallback((patch: Partial<ScenarioConfig>) => {
    setWorkerStatus('idle');
    setWorkerStatusMessage(undefined);
    setScenarioState((prev) => {
      const merged = applyScenarioPatch(prev, patch);
      trackStencilMethodApplied(merged);
      trackSimulationRunStarted({
        scenario: merged,
        backend: backendRef.current,
        trigger: 'stencil_apply',
      });
      return merged;
    });
    setTabState('telemetry');
  }, []);

  const returnToBuilderAndFixDt = useCallback(() => {
    workerClient.pause();
    setScenarioState((prev) => {
      const safeDt = computeSafeRecoveryDt(prev);
      trackFixDtClicked({ scenario: prev, oldDt: prev.time.dt, newDt: safeDt });
      return {
        ...prev,
        time: {
          ...prev.time,
          dt: safeDt,
        },
      };
    });
    setWorkerStatus('paused');
    setWorkerStatusMessage(undefined);
    setTabState('builder');
  }, [workerClient]);

  const shareScenarioUrl = useCallback(async (): Promise<ShareResult> => {
    const { hash, strippedCustomArrays } = buildScenarioShareHash(scenario);
    let url = hash;
    if (typeof window !== 'undefined') {
      const base = `${window.location.origin}${window.location.pathname}${window.location.search}`;
      url = `${base}${hash}`;
      try {
        window.history.replaceState(null, '', hash);
      } catch {
        window.location.hash = hash;
      }
    }
    let copied = false;
    if (typeof navigator !== 'undefined' && navigator.clipboard?.writeText) {
      try {
        await navigator.clipboard.writeText(url);
        copied = true;
      } catch {
        copied = false;
      }
    }
    trackLabFeatureUsed('scenario_shared', {
      use_case_id: scenario.id,
      copied,
      stripped_custom_arrays: strippedCustomArrays,
    });
    trackToolUsed('export', 'share_url', {
      use_case_id: scenario.id,
      copied,
      stripped_custom_arrays: strippedCustomArrays,
    });
    return { url, strippedCustomArrays, copied };
  }, [scenario]);

  const value = useMemo<LabStoreValue>(
    () => ({
      tab,
      setTab,
      scenario,
      setScenario,
      engineBackend,
      setEngineBackend,
      workerClient,
      workerStatus,
      workerStatusMessage,
      dismissStatusBanner,
      drawerLexiconId,
      lexiconSelectedId,
      openLexiconDrawer,
      closeLexiconDrawer,
      stencilPreset,
      openStencilLab,
      runScenarioInLab,
      launchScenarioInLab,
      applyMethodAndRun,
      returnToBuilderAndFixDt,
      shareScenarioUrl,
    }),
    [
      tab,
      scenario,
      setScenario,
      engineBackend,
      setEngineBackend,
      workerClient,
      workerStatus,
      workerStatusMessage,
      dismissStatusBanner,
      drawerLexiconId,
      lexiconSelectedId,
      openLexiconDrawer,
      closeLexiconDrawer,
      stencilPreset,
      openStencilLab,
      runScenarioInLab,
      launchScenarioInLab,
      applyMethodAndRun,
      returnToBuilderAndFixDt,
      shareScenarioUrl,
    ],
  );

  return createElement(LabStoreContext.Provider, { value }, children);
}

export function useLabStore(): LabStoreValue {
  const ctx = useContext(LabStoreContext);
  if (!ctx) {
    throw new Error('useLabStore must be used inside a <LabProvider>');
  }
  return ctx;
}
