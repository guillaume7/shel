/**
 * ScenarioConfig v1 JSON & `#scenario=` URL token serialization.
 * Byte-compatible with `src/web-lab/src/features/builder/serialization.ts`.
 */

import { createDefaultScenario, createDefaultSide } from './presets.mjs';

export const DEFAULT_SHARE_BASE_URL = 'https://guillaume7.github.io/shel/';

const VALID_INTEGRATORS = new Set([
  'leapfrog_asselin',
  'rk2_heun',
  'fv_rusanov',
  'fv_hll',
  'semi_implicit_adi',
  'leapfrog_asselin_matlab_start',
]);

export function serializeScenarioJson(scenario) {
  return JSON.stringify(scenario, null, 2);
}

export function parseScenarioJson(raw) {
  let parsed;
  try {
    parsed = JSON.parse(raw);
  } catch (err) {
    return { ok: false, error: `Invalid JSON: ${err instanceof Error ? err.message : String(err)}` };
  }

  if (!parsed || typeof parsed !== 'object' || Array.isArray(parsed)) {
    return { ok: false, error: 'Scenario JSON must be an object.' };
  }

  if (parsed.schemaVersion !== 'shel-scenario/v1') {
    return {
      ok: false,
      error: `Unsupported schemaVersion "${String(parsed.schemaVersion)}". Expected "shel-scenario/v1".`,
    };
  }

  const base = createDefaultScenario();
  const grid = parsed.grid;
  if (!grid || typeof grid.nx !== 'number' || typeof grid.ny !== 'number' || grid.nx < 4 || grid.ny < 4) {
    return { ok: false, error: 'Invalid grid: nx and ny must be numbers >= 4.' };
  }
  if (typeof grid.dx !== 'number' || typeof grid.dy !== 'number' || grid.dx <= 0 || grid.dy <= 0) {
    return { ok: false, error: 'Invalid grid: dx and dy must be positive numbers.' };
  }

  const time = parsed.time;
  if (!time || typeof time.dt !== 'number' || time.dt <= 0) {
    return { ok: false, error: 'Invalid time: dt must be a positive number.' };
  }

  const physics = parsed.physics ?? {};
  const bc = parsed.boundaryConditions ?? {};
  const sides = bc.sides ?? {};
  const wd = parsed.wettingDrying ?? {};
  const bathy = parsed.bathymetry ?? {};
  const elev = parsed.initialElevation ?? {};
  const vel = parsed.initialVelocity ?? {};
  const tracer = parsed.tracer ?? {};

  const merged = {
    schemaVersion: 'shel-scenario/v1',
    id: typeof parsed.id === 'string' && parsed.id.trim() ? parsed.id : base.id,
    name: typeof parsed.name === 'string' && parsed.name.trim() ? parsed.name : base.name,
    description: typeof parsed.description === 'string' ? parsed.description : '',
    grid: {
      nx: Math.round(grid.nx),
      ny: Math.round(grid.ny),
      dx: grid.dx,
      dy: grid.dy,
      xOrigin: typeof grid.xOrigin === 'number' ? grid.xOrigin : 0,
      yOrigin: typeof grid.yOrigin === 'number' ? grid.yOrigin : 0,
    },
    time: {
      dt: time.dt,
      numSteps: typeof time.numSteps === 'number' && time.numSteps > 0 ? Math.round(time.numSteps) : base.time.numSteps,
      asselinNu: typeof time.asselinNu === 'number' ? time.asselinNu : base.time.asselinNu,
      integrator: VALID_INTEGRATORS.has(time.integrator) ? time.integrator : 'leapfrog_asselin',
    },
    physics: {
      gravity: typeof physics.gravity === 'number' ? physics.gravity : base.physics.gravity,
      rho0: typeof physics.rho0 === 'number' ? physics.rho0 : base.physics.rho0,
      coriolis: { ...base.physics.coriolis, ...(physics.coriolis ?? {}) },
      viscosity: { ...base.physics.viscosity, ...(physics.viscosity ?? {}) },
      advection: { ...base.physics.advection, ...(physics.advection ?? {}) },
      bottomFriction: { ...base.physics.bottomFriction, ...(physics.bottomFriction ?? {}) },
      wind: { ...base.physics.wind, ...(physics.wind ?? {}) },
    },
    boundaryConditions: {
      openBoundaryNumerics: bc.openBoundaryNumerics === 'legacy' ? 'legacy' : 'matlab',
      noslipWalls: typeof bc.noslipWalls === 'boolean' ? bc.noslipWalls : base.boundaryConditions.noslipWalls,
      sides: {
        north: { ...createDefaultSide('radiative'), ...(sides.north ?? {}) },
        south: { ...createDefaultSide('radiative'), ...(sides.south ?? {}) },
        east: { ...createDefaultSide('radiative'), ...(sides.east ?? {}) },
        west: { ...createDefaultSide('radiative'), ...(sides.west ?? {}) },
      },
    },
    wettingDrying: { ...base.wettingDrying, ...wd },
    bathymetry: {
      preset: bathy.preset ?? base.bathymetry.preset,
      params: { ...(bathy.params ?? {}) },
      ...(Array.isArray(bathy.customDepth) ? { customDepth: bathy.customDepth.map(Number) } : {}),
    },
    initialElevation: {
      preset: elev.preset ?? base.initialElevation.preset,
      params: { ...(elev.params ?? {}) },
      ...(Array.isArray(elev.customEta) ? { customEta: elev.customEta.map(Number) } : {}),
    },
    initialVelocity: {
      preset: vel.preset ?? base.initialVelocity.preset,
      params: { ...(vel.params ?? {}) },
    },
    tracer: {
      enabled: typeof tracer.enabled === 'boolean' ? tracer.enabled : base.tracer.enabled,
      diffusivityK: typeof tracer.diffusivityK === 'number' ? tracer.diffusivityK : base.tracer.diffusivityK,
      initPreset: tracer.initPreset ?? base.tracer.initPreset,
      params: { ...(tracer.params ?? {}) },
      ...(Array.isArray(tracer.customTracer) ? { customTracer: tracer.customTracer.map(Number) } : {}),
      ...(typeof tracer.adaptiveDttr === 'boolean' ? { adaptiveDttr: tracer.adaptiveDttr } : {}),
      ...(typeof tracer.advectionScheme === 'string' ? { advectionScheme: tracer.advectionScheme } : {}),
    },
    ...(parsed.finiteVolume ? { finiteVolume: parsed.finiteVolume } : {}),
    ...(parsed.rhsDiagnostics ? { rhsDiagnostics: parsed.rhsDiagnostics } : {}),
    ...(parsed.windPattern ? { windPattern: parsed.windPattern } : {}),
    ...(parsed.backgroundInflow ? { backgroundInflow: parsed.backgroundInflow } : {}),
    ...(parsed.bathymetryMeta ? { bathymetryMeta: parsed.bathymetryMeta } : {}),
    ...(parsed.drifters ? { drifters: parsed.drifters } : {}),
    ...(Array.isArray(parsed.dyeEmitters) ? { dyeEmitters: parsed.dyeEmitters } : {}),
    ...(parsed.twoLayer ? { twoLayer: parsed.twoLayer } : {}),
    ...(typeof parsed.epochStartIso === 'string' ? { epochStartIso: parsed.epochStartIso } : {}),
    ...(parsed.tidalForcing ? { tidalForcing: parsed.tidalForcing } : {}),
    ...(parsed.atmosphereSeries ? { atmosphereSeries: parsed.atmosphereSeries } : {}),
    ...(Array.isArray(parsed.riverDischarges) ? { riverDischarges: parsed.riverDischarges } : {}),
    ...(Array.isArray(parsed.fluxBoxes) ? { fluxBoxes: parsed.fluxBoxes } : {}),
    ...(Array.isArray(parsed.mooringProbes) ? { mooringProbes: parsed.mooringProbes } : {}),
    ...(parsed.mohidImportReport ? { mohidImportReport: parsed.mohidImportReport } : {}),
    ...(parsed.waterQuality ? { waterQuality: parsed.waterQuality } : {}),
    ...(parsed.sediments ? { sediments: parsed.sediments } : {}),
    ...(parsed.lagrangian ? { lagrangian: parsed.lagrangian } : {}),
    ...(parsed.stage2 ? { stage2: parsed.stage2 } : {}),
  };

  return { ok: true, scenario: merged };
}

export function toBase64Url(str) {
  return Buffer.from(str, 'utf8').toString('base64url');
}

export function fromBase64Url(b64url) {
  const padded = b64url.replace(/-/g, '+').replace(/_/g, '/');
  const padLen = (4 - (padded.length % 4)) % 4;
  return Buffer.from(padded + '='.repeat(padLen), 'base64').toString('utf8');
}

export function encodeScenarioToUrlToken(scenario, includeLargeArrays = false) {
  const nt = scenario.grid.nx * scenario.grid.ny;
  const strip = !includeLargeArrays && nt > 2500;
  const payload = strip
    ? {
        ...scenario,
        bathymetry: { preset: scenario.bathymetry.preset, params: scenario.bathymetry.params },
        initialElevation: {
          preset: scenario.initialElevation.preset,
          params: scenario.initialElevation.params,
        },
        tracer: {
          enabled: scenario.tracer.enabled,
          diffusivityK: scenario.tracer.diffusivityK,
          initPreset: scenario.tracer.initPreset,
          params: scenario.tracer.params,
        },
      }
    : scenario;

  const hadArrays =
    strip &&
    Boolean(
      scenario.bathymetry?.customDepth?.length ||
        scenario.initialElevation?.customEta?.length ||
        scenario.tracer?.customTracer?.length,
    );

  return {
    token: toBase64Url(JSON.stringify(payload)),
    strippedCustomArrays: hadArrays,
  };
}

export function decodeScenarioFromUrlToken(input) {
  const cleaned = String(input ?? '').trim();
  let token = cleaned;
  const match = cleaned.match(/(?:^|[#?&])scenario=([A-Za-z0-9_-]+)/);
  if (match) {
    token = match[1];
  }
  if (!token) {
    return { ok: false, error: 'Empty scenario URL token.' };
  }
  try {
    const json = fromBase64Url(token);
    return parseScenarioJson(json);
  } catch (err) {
    return {
      ok: false,
      error: `Failed to decode scenario URL token: ${err instanceof Error ? err.message : String(err)}`,
    };
  }
}

export function buildShareUrl(scenario, baseUrl = DEFAULT_SHARE_BASE_URL, includeLargeArrays = false) {
  const { token, strippedCustomArrays } = encodeScenarioToUrlToken(scenario, includeLargeArrays);
  const cleanBase = baseUrl.replace(/#.*$/, '');
  return {
    url: `${cleanBase}#scenario=${token}`,
    token,
    strippedCustomArrays,
  };
}
