/**
 * Privacy-friendly PostHog analytics & scientific usage telemetry for the SHEL WASM Numerical Lab.
 *
 * Configured purely at build time via Vite env vars:
 *   - VITE_POSTHOG_KEY  (Project API key, e.g. phc_...)
 *   - VITE_POSTHOG_HOST (Ingestion endpoint, default https://eu.i.posthog.com)
 *
 * Gracefully no-ops when VITE_POSTHOG_KEY is unset (local dev, offline, Vitest, CI).
 * Collects zero PII; uses PostHog's anonymous distinct_id so dashboards can segregate
 * unique users by hydrodynamical use-case runs (defaults vs customized), tool usage,
 * lexicon reads, and version/citation interactions.
 */

import posthog from 'posthog-js';
import type { ScenarioConfig, StencilQuery } from '../contracts';
import { findBaselinePresetById } from '../features/atlas/atlasCatalog';

const OPT_OUT_STORAGE_KEY = 'shel-wasm-lab:analytics-opt-out';

let initialized = false;
let enabled = false;
let lastStencilTimer: ReturnType<typeof setTimeout> | null = null;

/** Cache canonical baseline ScenarioConfig instances per preset ID for fast diffing. */
const baselineScenarioCache = new Map<string, ScenarioConfig>();

export type ConfigMode = 'default' | 'customized' | 'custom_scenario';
export type ToolCategory = 'import' | 'export' | 'analyze' | 'ai-tutor';
export type RunOutcome = 'stable' | 'unstable';
export type DeploymentSite = 'cloudflare' | 'github' | 'localhost' | 'unknown';

/**
 * Classify the deployment host into a canonical `site` enum so dashboards can
 * cleanly segment Cloudflare Workers, GitHub Pages, local dev, and other hosts.
 */
export function detectDeploymentSite(hostname?: string): DeploymentSite {
  const host = (
    hostname ?? (typeof window !== 'undefined' ? window.location.hostname : '')
  )
    .trim()
    .toLowerCase();
  if (!host) return 'unknown';
  if (
    host === 'localhost' ||
    host === '127.0.0.1' ||
    host === '[::1]' ||
    host === '::1' ||
    host.endsWith('.local')
  ) {
    return 'localhost';
  }
  if (host.endsWith('.workers.dev') || host.endsWith('.pages.dev')) {
    return 'cloudflare';
  }
  if (host.endsWith('.github.io')) {
    return 'github';
  }
  return 'unknown';
}

export interface ScenarioAnalyticsProps {
  use_case_id: string;
  use_case_code: string;
  use_case_category: string;
  dimension: string;
  scenario_name: string;
  is_baseline_preset: boolean;
  is_customized: boolean;
  config_mode: ConfigMode;
  customized_param_count: number;
  customized_params: string[];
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

/** Non-physics descriptive metadata fields ignored when detecting parameter customizations. */
const IGNORED_DIFF_TOP_KEYS = new Set(['id', 'name', 'description', 'teaches', 'highlights', 'tags']);

const MAX_DIFF_KEYS_REPORTED = 12;

function numbersNearlyEqual(a: number, b: number): boolean {
  if (Object.is(a, b)) return true;
  if (Number.isNaN(a) && Number.isNaN(b)) return true;
  if (!Number.isFinite(a) || !Number.isFinite(b)) return false;
  return Math.abs(a - b) <= 1e-12 * Math.max(1, Math.abs(a), Math.abs(b));
}

function isNumericArrayLike(val: unknown): val is ArrayLike<number> {
  if (ArrayBuffer.isView(val)) return true;
  if (Array.isArray(val) && val.length > 16 && typeof val[0] === 'number') return true;
  return false;
}

function numericArraysEqual(a: ArrayLike<number>, b: ArrayLike<number>): boolean {
  if (a.length !== b.length) return false;
  for (let i = 0; i < a.length; i += 1) {
    if (!numbersNearlyEqual(a[i], b[i])) return false;
  }
  return true;
}

/**
 * Recursively collect dotted parameter paths where `actual` differs from `baseline`.
 * Stops collecting names beyond `MAX_DIFF_KEYS_REPORTED` while still counting total diffs.
 */
function collectConfigDiffs(
  actual: unknown,
  baseline: unknown,
  prefix: string,
  out: { count: number; keys: string[] },
): void {
  if (actual === baseline) return;
  if (actual == null && baseline == null) return;

  if (typeof actual === 'number' && typeof baseline === 'number') {
    if (!numbersNearlyEqual(actual, baseline)) {
      out.count += 1;
      if (out.keys.length < MAX_DIFF_KEYS_REPORTED) out.keys.push(prefix);
    }
    return;
  }

  if (
    typeof actual !== 'object' ||
    typeof baseline !== 'object' ||
    actual === null ||
    baseline === null
  ) {
    out.count += 1;
    if (out.keys.length < MAX_DIFF_KEYS_REPORTED) out.keys.push(prefix);
    return;
  }

  // Fast path for large numeric arrays (e.g. customDepth, customEta)
  if (isNumericArrayLike(actual) && isNumericArrayLike(baseline)) {
    if (!numericArraysEqual(actual, baseline)) {
      out.count += 1;
      if (out.keys.length < MAX_DIFF_KEYS_REPORTED) out.keys.push(prefix);
    }
    return;
  }

  if (Array.isArray(actual) || Array.isArray(baseline)) {
    if (!Array.isArray(actual) || !Array.isArray(baseline) || actual.length !== baseline.length) {
      out.count += 1;
      if (out.keys.length < MAX_DIFF_KEYS_REPORTED) out.keys.push(prefix);
      return;
    }
    for (let i = 0; i < actual.length; i += 1) {
      collectConfigDiffs(actual[i], baseline[i], `${prefix}[${i}]`, out);
    }
    return;
  }

  const aObj = actual as Record<string, unknown>;
  const bObj = baseline as Record<string, unknown>;
  const keys = new Set([...Object.keys(aObj), ...Object.keys(bObj)]);
  for (const key of keys) {
    if (!prefix && IGNORED_DIFF_TOP_KEYS.has(key)) continue;
    const nextPath = prefix ? `${prefix}.${key}` : key;
    collectConfigDiffs(aObj[key], bObj[key], nextPath, out);
  }
}

function inferScenarioDimension(scenario: ScenarioConfig): string {
  if (scenario.planetary?.enabled) return 'Planetary';
  if (scenario.stage2?.enabled) {
    if (
      scenario.stage2.baroclinic3D?.initial3dPreset === 'ows_papa' ||
      (scenario.grid.nx <= 10 && scenario.grid.ny <= 10)
    ) {
      return '1D';
    }
    return '3D';
  }
  if (scenario.twoLayer?.enabled) return '2.5D';
  return '2D';
}

/**
 * Compare a ScenarioConfig against its built-in baseline preset (if any) to determine
 * whether the run uses default parameters or user-customized parameters.
 */
export function evaluateScenarioCustomization(scenario: ScenarioConfig): {
  isBaselinePreset: boolean;
  isCustomized: boolean;
  configMode: ConfigMode;
  customizedParamCount: number;
  customizedParams: string[];
} {
  const baselineMeta = findBaselinePresetById(scenario.id);
  if (!baselineMeta) {
    return {
      isBaselinePreset: false,
      isCustomized: true,
      configMode: 'custom_scenario',
      customizedParamCount: 0,
      customizedParams: [],
    };
  }

  let baseline = baselineScenarioCache.get(baselineMeta.id);
  if (!baseline) {
    baseline = baselineMeta.create();
    baselineScenarioCache.set(baselineMeta.id, baseline);
  }

  const diff = { count: 0, keys: [] as string[] };
  collectConfigDiffs(scenario, baseline, '', diff);
  const isCustomized = diff.count > 0;
  return {
    isBaselinePreset: true,
    isCustomized,
    configMode: isCustomized ? 'customized' : 'default',
    customizedParamCount: diff.count,
    customizedParams: diff.keys,
  };
}

/**
 * Extract structured PostHog event properties from any ScenarioConfig so dashboards
 * can cleanly segment unique users by use case, defaults vs customized parameters,
 * physics options, and OBC recipes.
 */
export function extractScenarioAnalyticsProps(scenario: ScenarioConfig): ScenarioAnalyticsProps {
  const preset = findBaselinePresetById(scenario.id);
  const customEval = evaluateScenarioCustomization(scenario);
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
    dimension: preset ? preset.dimension : inferScenarioDimension(scenario),
    scenario_name: scenario.name,
    is_baseline_preset: customEval.isBaselinePreset,
    is_customized: customEval.isCustomized,
    config_mode: customEval.configMode,
    customized_param_count: customEval.customizedParamCount,
    customized_params: customEval.customizedParams,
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
      site: detectDeploymentSite(),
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
  if (params.stepsExecuted <= 0 && !params.unstable) return;
  const scProps = extractScenarioAnalyticsProps(params.scenario);
  const runOutcome: RunOutcome = params.unstable ? 'unstable' : 'stable';
  captureEvent('simulation_run_summary', {
    use_case_id: scProps.use_case_id,
    use_case_code: scProps.use_case_code,
    use_case_category: scProps.use_case_category,
    dimension: scProps.dimension,
    is_baseline_preset: scProps.is_baseline_preset,
    is_customized: scProps.is_customized,
    config_mode: scProps.config_mode,
    customized_param_count: scProps.customized_param_count,
    customized_params: scProps.customized_params,
    grid_cells: scProps.grid_cells,
    dt: scProps.dt,
    backend: params.backend,
    steps_executed: params.stepsExecuted,
    sim_time_sec: Number(params.simTimeSec.toFixed(2)),
    avg_step_ms: Number(params.avgStepMs.toFixed(3)),
    max_cfl: Number(params.maxCfl.toFixed(4)),
    final_wet_fraction: Number(params.finalWetFraction.toFixed(4)),
    unstable: params.unstable,
    run_outcome: runOutcome,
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

export function trackLexiconEntryOpened(
  entryId: string,
  source: 'drawer' | 'workspace' | 'drawer_crossref' | 'workspace_crossref',
  extra: {
    entryTitle?: string;
    entryCategory?: string;
    staggerLocation?: string;
  } = {},
): void {
  captureEvent('lexicon_entry_opened', {
    entry_id: entryId,
    source,
    ...(extra.entryTitle ? { entry_title: extra.entryTitle } : {}),
    ...(extra.entryCategory ? { entry_category: extra.entryCategory } : {}),
    ...(extra.staggerLocation ? { stagger_location: extra.staggerLocation } : {}),
  });
}

/**
 * Unified tool usage telemetry segregated by category (`import` | `export` | `analyze` | `ai-tutor`)
 * and specific tool name so PostHog dashboards can break down by category and by tool.
 */
export function trackToolUsed(
  toolCategory: ToolCategory,
  toolName: string,
  extra: Record<string, unknown> = {},
): void {
  captureEvent('tool_used', {
    tool_category: toolCategory,
    tool_name: toolName,
    ...extra,
  });
}

/**
 * Track reads of the Version / Credits / Citations modal.
 */
export function trackVersionModalOpened(params: {
  version: string;
  gitSha: string;
  buildDate: string;
}): void {
  captureEvent('version_modal_opened', {
    app_version: params.version,
    git_sha: params.gitSha,
    build_date: params.buildDate,
  });
}

/**
 * Track clicks on "Copy BibTeX" in the Version / Credits modal.
 */
export function trackBibtexCitationCopied(params: {
  version: string;
  gitSha: string;
  copied: boolean;
}): void {
  captureEvent('bibtex_citation_copied', {
    app_version: params.version,
    git_sha: params.gitSha,
    copied: params.copied,
    citation_keys: ['riflet2010downscaling', 'riflet2010shel'],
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
