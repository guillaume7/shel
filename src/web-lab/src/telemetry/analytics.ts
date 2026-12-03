/**
 * Privacy-friendly PostHog analytics & scientific usage telemetry for the SHEL WASM Numerical Lab.
 *
 * Configured purely at build time via Vite env vars:
 *   - VITE_POSTHOG_KEY  (Project API key, e.g. phc_...)
 *   - VITE_POSTHOG_HOST (Ingestion endpoint, default https://eu.i.posthog.com)
 *
 * Gracefully no-ops when VITE_POSTHOG_KEY is unset (local dev, offline, Vitest, CI).
 * Collects zero PII; uses PostHog's anonymous distinct_id so dashboards can segregate
 * unique users by hydrodynamical use-case runs, stencils explored, and stability outcomes.
 */

import posthog from 'posthog-js';
import type { ScenarioConfig, StencilQuery } from '../contracts';
import { getPresetById } from '../features/builder/presets';

const OPT_OUT_STORAGE_KEY = 'shel-wasm-lab:analytics-opt-out';

let initialized = false;
let enabled = false;
let lastStencilTimer: ReturnType<typeof setTimeout> | null = null;

export interface ScenarioAnalyticsProps {
  use_case_id: string;
  use_case_code: string;
  use_case_category: string;
  scenario_name: string;
  grid_nx: number;
  grid_ny: number;
  grid_cells: number;
  dx: number;
  dy: number;
  dt: number;
  num_steps: number;
  integrator: string;
  advection_scheme: string;
  viscosity_enabled: boolean;
  viscosity_scheme: string;
  coriolis_enabled: boolean;
  coriolis_mode: string;
  wind_enabled: boolean;
  bottom_friction_scheme: string;
  wetting_drying_enabled: boolean;
  tracer_enabled: boolean;
  bathymetry_preset: string;
  elevation_preset: string;
  is_custom_bathymetry: boolean;
  obc_north: string;
  obc_south: string;
  obc_east: string;
  obc_west: string;
  obc_signature: string;
}

const SHORT_BC: Record<string, string> = {
  closed_noslip: 'cns',
  closed_freeslip: 'cfs',
  radiative: 'rad',
  flather: 'fla',
  neumann: 'neu',
};

/**
 * Extract structured PostHog event properties from any ScenarioConfig so dashboards
 * can cleanly segment unique users by use case, physics options, and OBC recipes.
 */
export function extractScenarioAnalyticsProps(scenario: ScenarioConfig): ScenarioAnalyticsProps {
  const preset = getPresetById(scenario.id);
  const isCustomBathy =
    scenario.bathymetry.preset === 'custom' ||
    Boolean(scenario.bathymetry.customDepth && scenario.bathymetry.customDepth.length > 0);
  const sides = scenario.boundaryConditions.sides;
  const obcSignature = [
    `N:${SHORT_BC[sides.north.kind] ?? sides.north.kind}`,
    `E:${SHORT_BC[sides.east.kind] ?? sides.east.kind}`,
    `S:${SHORT_BC[sides.south.kind] ?? sides.south.kind}`,
    `W:${SHORT_BC[sides.west.kind] ?? sides.west.kind}`,
  ].join('|');

  return {
    use_case_id: preset ? preset.id : scenario.id || 'custom-scenario',
    use_case_code: preset ? preset.code : 'CUSTOM',
    use_case_category: preset ? preset.category : 'custom',
    scenario_name: scenario.name,
    grid_nx: scenario.grid.nx,
    grid_ny: scenario.grid.ny,
    grid_cells: scenario.grid.nx * scenario.grid.ny,
    dx: scenario.grid.dx,
    dy: scenario.grid.dy,
    dt: scenario.time.dt,
    num_steps: scenario.time.numSteps,
    integrator: scenario.time.integrator,
    advection_scheme: scenario.physics.advection.scheme,
    viscosity_enabled: scenario.physics.viscosity.enabled,
    viscosity_scheme: scenario.physics.viscosity.scheme,
    coriolis_enabled: scenario.physics.coriolis.enabled,
    coriolis_mode: scenario.physics.coriolis.mode,
    wind_enabled: scenario.physics.wind.enabled,
    bottom_friction_scheme: scenario.physics.bottomFriction.scheme,
    wetting_drying_enabled: scenario.wettingDrying.enabled,
    tracer_enabled: scenario.tracer.enabled,
    bathymetry_preset: scenario.bathymetry.preset,
    elevation_preset: scenario.initialElevation.preset,
    is_custom_bathymetry: isCustomBathy,
    obc_north: sides.north.kind,
    obc_south: sides.south.kind,
    obc_east: sides.east.kind,
    obc_west: sides.west.kind,
    obc_signature: obcSignature,
  };
}

function getEnvConfig(): { apiKey: string; apiHost: string } {
  const env = (import.meta as unknown as { env?: Record<string, string | undefined> }).env ?? {};
  const apiKey = (env.VITE_POSTHOG_KEY ?? '').trim();
  const apiHost = (env.VITE_POSTHOG_HOST ?? 'https://eu.i.posthog.com').trim();
  return { apiKey, apiHost };
}

export function isAnalyticsConfigured(): boolean {
  return getEnvConfig().apiKey.length > 0;
}

export function isAnalyticsOptedOut(): boolean {
  if (typeof window === 'undefined') return true;
  try {
    return window.localStorage.getItem(OPT_OUT_STORAGE_KEY) === '1';
  } catch {
    return false;
  }
}

export function initAnalytics(): boolean {
  if (initialized) return enabled;
  initialized = true;
  if (typeof window === 'undefined') return false;

  const { apiKey, apiHost } = getEnvConfig();
  if (!apiKey) {
    enabled = false;
    return false;
  }

  const optedOut = isAnalyticsOptedOut();
  try {
    posthog.init(apiKey, {
      api_host: apiHost,
      autocapture: false,
      capture_pageview: false,
      capture_pageleave: true,
      disable_session_recording: true,
      persistence: 'localStorage+cookie',
      opt_out_capturing_by_default: optedOut,
      loaded: (ph) => {
        if (optedOut) ph.opt_out_capturing();
      },
    });
    enabled = !optedOut;
  } catch {
    enabled = false;
  }
  return enabled;
}

export function setAnalyticsOptOut(optOut: boolean): void {
  if (typeof window !== 'undefined') {
    try {
      window.localStorage.setItem(OPT_OUT_STORAGE_KEY, optOut ? '1' : '0');
    } catch {
      // Ignore storage quota errors
    }
  }
  if (!isAnalyticsConfigured()) {
    enabled = false;
    return;
  }
  if (!initialized) initAnalytics();
  try {
    if (optOut) {
      posthog.opt_out_capturing();
      enabled = false;
    } else {
      posthog.opt_in_capturing();
      enabled = true;
    }
  } catch {
    enabled = false;
  }
}

export function captureEvent(eventName: string, properties: Record<string, unknown> = {}): void {
  if (!initialized) initAnalytics();
  if (!enabled) return;
  try {
    posthog.capture(eventName, {
      app: 'shel-wasm-lab',
      ...properties,
    });
  } catch {
    // Telemetry must never break numerical simulations
  }
}

export function trackLabSessionStarted(params: {
  scenario: ScenarioConfig;
  engineBackend: 'wasm' | 'mock';
  fromSharedUrl: boolean;
}): void {
  let webgl2 = false;
  if (typeof document !== 'undefined') {
    try {
      const c = document.createElement('canvas');
      webgl2 = Boolean(c.getContext('webgl2'));
    } catch {
      webgl2 = false;
    }
  }
  const scProps = extractScenarioAnalyticsProps(params.scenario);
  captureEvent('lab_session_started', {
    engine_backend: params.engineBackend,
    webgl2_supported: webgl2,
    from_shared_url: params.fromSharedUrl,
    initial_use_case_id: scProps.use_case_id,
    initial_use_case_code: scProps.use_case_code,
    viewport_width: typeof window !== 'undefined' ? window.innerWidth : 0,
    viewport_height: typeof window !== 'undefined' ? window.innerHeight : 0,
  });
}

export function trackWorkspaceTabViewed(tab: string, scenario: ScenarioConfig): void {
  const scProps = extractScenarioAnalyticsProps(scenario);
  captureEvent('workspace_tab_viewed', {
    tab,
    use_case_id: scProps.use_case_id,
    use_case_code: scProps.use_case_code,
  });
}

export function trackUseCaseSelected(scenario: ScenarioConfig): void {
  captureEvent('use_case_selected', {
    ...extractScenarioAnalyticsProps(scenario),
  });
}

export function trackSimulationRunStarted(params: {
  scenario: ScenarioConfig;
  backend: 'wasm' | 'mock';
  trigger: 'builder_run' | 'telemetry_play' | 'telemetry_step' | 'stencil_apply';
  stepsPerFrame?: number;
}): void {
  captureEvent('simulation_run_started', {
    ...extractScenarioAnalyticsProps(params.scenario),
    backend: params.backend,
    trigger: params.trigger,
    steps_per_frame: params.stepsPerFrame ?? 1,
  });
}

export function trackSimulationRunSummary(params: {
  scenario: ScenarioConfig;
  backend: 'wasm' | 'mock';
  stepsExecuted: number;
  simTimeSec: number;
  avgStepMs: number;
  maxCfl: number;
  finalWetFraction: number;
  unstable: boolean;
  reason: 'pause' | 'reset' | 'unstable' | 'unmount';
}): void {
  if (params.stepsExecuted <= 0) return;
  const scProps = extractScenarioAnalyticsProps(params.scenario);
  captureEvent('simulation_run_summary', {
    use_case_id: scProps.use_case_id,
    use_case_code: scProps.use_case_code,
    use_case_category: scProps.use_case_category,
    grid_cells: scProps.grid_cells,
    dt: scProps.dt,
    backend: params.backend,
    steps_executed: params.stepsExecuted,
    sim_time_sec: Number(params.simTimeSec.toFixed(2)),
    avg_step_ms: Number(params.avgStepMs.toFixed(3)),
    max_cfl: Number(params.maxCfl.toFixed(4)),
    final_wet_fraction: Number(params.finalWetFraction.toFixed(4)),
    unstable: params.unstable,
    end_reason: params.reason,
  });
}

export function trackSimulationInstability(params: {
  scenario: ScenarioConfig;
  backend: 'wasm' | 'mock';
  step?: number;
  cfl?: number;
  message?: string;
}): void {
  const scProps = extractScenarioAnalyticsProps(params.scenario);
  captureEvent('simulation_instability', {
    ...scProps,
    backend: params.backend,
    step: params.step ?? 0,
    cfl: params.cfl ?? 0,
    message: params.message ?? 'unknown',
  });
}

export function trackFixDtClicked(params: {
  scenario: ScenarioConfig;
  oldDt: number;
  newDt: number;
}): void {
  const scProps = extractScenarioAnalyticsProps(params.scenario);
  captureEvent('simulation_fix_dt_clicked', {
    use_case_id: scProps.use_case_id,
    use_case_code: scProps.use_case_code,
    old_dt: params.oldDt,
    new_dt: params.newDt,
  });
}

export function trackStencilExplored(query: StencilQuery): void {
  if (lastStencilTimer) clearTimeout(lastStencilTimer);
  lastStencilTimer = setTimeout(() => {
    captureEvent('stencil_explored', {
      property: query.property,
      sub_term: query.subTerm,
      topology: query.topology,
      boundary_mask: query.boundaryMask,
      wall_slip: query.wallSlip,
      open_bc_scheme: query.openBcScheme,
    });
  }, 800);
}

export function trackStencilMethodApplied(scenario: ScenarioConfig): void {
  captureEvent('stencil_method_applied', {
    ...extractScenarioAnalyticsProps(scenario),
  });
}

export function trackLexiconEntryOpened(entryId: string, source: 'drawer' | 'workspace'): void {
  captureEvent('lexicon_entry_opened', {
    entry_id: entryId,
    source,
  });
}

export function trackLabFeatureUsed(
  action:
    | 'mooring_probe_added'
    | 'cross_section_drawn'
    | 'field_switched'
    | 'view_layout_changed'
    | 'bathymetry_sculpted'
    | 'snapshot_exported'
    | 'scenario_shared'
    | 'engine_backend_switched'
    | 'safe_dt_applied'
    | 'scenario_exported_json'
    | 'scenario_imported_json'
    | 'ai_assistant_opened'
    | 'ai_handle_invoked'
    | 'second_brain_note_saved'
    | 'data_exported',
  extra: Record<string, unknown> = {},
): void {
  captureEvent('lab_feature_used', {
    action,
    ...extra,
  });
}
