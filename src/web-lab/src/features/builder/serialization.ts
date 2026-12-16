import {
  createDefaultScenario,
  createDefaultSide,
  type IntegratorKind,
  type ScenarioConfig,
} from '../../contracts';

const VALID_INTEGRATORS: readonly IntegratorKind[] = [
  'leapfrog_asselin',
  'rk2_heun',
  'fv_rusanov',
  'fv_hll',
  'semi_implicit_adi',
  'leapfrog_asselin_matlab_start',
];

export type ParseScenarioResult =
  | { ok: true; scenario: ScenarioConfig }
  | { ok: false; error: string };

/**
 * Serialize a ScenarioConfig v1 to pretty-printed JSON.
 */
export function serializeScenarioJson(scenario: ScenarioConfig): string {
  return JSON.stringify(scenario, null, 2);
}

/**
 * Validate and parse a ScenarioConfig v1 JSON string.
 */
export function parseScenarioJson(raw: string): ParseScenarioResult {
  let parsed: unknown;
  try {
    parsed = JSON.parse(raw);
  } catch (err) {
    return { ok: false, error: `Invalid JSON: ${err instanceof Error ? err.message : String(err)}` };
  }

  if (!parsed || typeof parsed !== 'object') {
    return { ok: false, error: 'Scenario JSON must be an object.' };
  }

  const obj = parsed as Record<string, unknown>;
  if (obj.schemaVersion !== 'shel-scenario/v1') {
    return {
      ok: false,
      error: `Unsupported schemaVersion "${String(obj.schemaVersion)}". Expected "shel-scenario/v1".`,
    };
  }

  const base = createDefaultScenario();
  const grid = obj.grid as Partial<ScenarioConfig['grid']> | undefined;
  if (!grid || typeof grid.nx !== 'number' || typeof grid.ny !== 'number' || grid.nx < 4 || grid.ny < 4) {
    return { ok: false, error: 'Invalid grid: nx and ny must be numbers >= 4.' };
  }
  if (typeof grid.dx !== 'number' || typeof grid.dy !== 'number' || grid.dx <= 0 || grid.dy <= 0) {
    return { ok: false, error: 'Invalid grid: dx and dy must be positive numbers.' };
  }

  const time = obj.time as Partial<ScenarioConfig['time']> | undefined;
  if (!time || typeof time.dt !== 'number' || time.dt <= 0) {
    return { ok: false, error: 'Invalid time: dt must be a positive number.' };
  }

  const physics = (obj.physics ?? {}) as Partial<ScenarioConfig['physics']>;
  const bc = (obj.boundaryConditions ?? {}) as Partial<ScenarioConfig['boundaryConditions']>;
  const sides = (bc.sides ?? {}) as Partial<ScenarioConfig['boundaryConditions']['sides']>;
  const wd = (obj.wettingDrying ?? {}) as Partial<ScenarioConfig['wettingDrying']>;
  const bathy = (obj.bathymetry ?? {}) as Partial<ScenarioConfig['bathymetry']>;
  const elev = (obj.initialElevation ?? {}) as Partial<ScenarioConfig['initialElevation']>;
  const vel = (obj.initialVelocity ?? {}) as Partial<ScenarioConfig['initialVelocity']>;
  const tracer = (obj.tracer ?? {}) as Partial<ScenarioConfig['tracer']>;

  const merged: ScenarioConfig = {
    schemaVersion: 'shel-scenario/v1',
    id: typeof obj.id === 'string' && obj.id.trim() ? obj.id : base.id,
    name: typeof obj.name === 'string' && obj.name.trim() ? obj.name : base.name,
    description: typeof obj.description === 'string' ? obj.description : '',
    ...(typeof obj.teaches === 'string' && obj.teaches.trim() ? { teaches: obj.teaches } : {}),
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
      integrator: VALID_INTEGRATORS.includes(time.integrator as IntegratorKind)
        ? (time.integrator as IntegratorKind)
        : 'leapfrog_asselin',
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
      ...(typeof tracer.advectionScheme === 'string'
        ? { advectionScheme: tracer.advectionScheme }
        : {}),
    },
    ...(obj.finiteVolume ? { finiteVolume: obj.finiteVolume as ScenarioConfig['finiteVolume'] } : {}),
    ...(obj.rhsDiagnostics ? { rhsDiagnostics: obj.rhsDiagnostics as ScenarioConfig['rhsDiagnostics'] } : {}),
    ...(obj.windPattern ? { windPattern: obj.windPattern as ScenarioConfig['windPattern'] } : {}),
    ...(obj.backgroundInflow
      ? { backgroundInflow: obj.backgroundInflow as ScenarioConfig['backgroundInflow'] }
      : {}),
    ...(obj.bathymetryMeta ? { bathymetryMeta: obj.bathymetryMeta as ScenarioConfig['bathymetryMeta'] } : {}),
    ...(obj.drifters ? { drifters: obj.drifters as ScenarioConfig['drifters'] } : {}),
    ...(Array.isArray(obj.dyeEmitters) ? { dyeEmitters: obj.dyeEmitters as ScenarioConfig['dyeEmitters'] } : {}),
    ...(obj.twoLayer ? { twoLayer: obj.twoLayer as ScenarioConfig['twoLayer'] } : {}),
    ...(typeof obj.epochStartIso === 'string' ? { epochStartIso: obj.epochStartIso } : {}),
    ...(obj.tidalForcing ? { tidalForcing: obj.tidalForcing as ScenarioConfig['tidalForcing'] } : {}),
    ...(obj.atmosphereSeries
      ? { atmosphereSeries: obj.atmosphereSeries as ScenarioConfig['atmosphereSeries'] }
      : {}),
    ...(Array.isArray(obj.riverDischarges)
      ? { riverDischarges: obj.riverDischarges as ScenarioConfig['riverDischarges'] }
      : {}),
    ...(Array.isArray(obj.fluxBoxes) ? { fluxBoxes: obj.fluxBoxes as ScenarioConfig['fluxBoxes'] } : {}),
    ...(Array.isArray(obj.mooringProbes)
      ? { mooringProbes: obj.mooringProbes as ScenarioConfig['mooringProbes'] }
      : {}),
    ...(obj.mohidImportReport
      ? { mohidImportReport: obj.mohidImportReport as ScenarioConfig['mohidImportReport'] }
      : {}),
    ...(obj.waterQuality
      ? { waterQuality: obj.waterQuality as ScenarioConfig['waterQuality'] }
      : {}),
    ...(obj.sediments ? { sediments: obj.sediments as ScenarioConfig['sediments'] } : {}),
    ...(obj.lagrangian ? { lagrangian: obj.lagrangian as ScenarioConfig['lagrangian'] } : {}),
    ...(obj.stage2 ? { stage2: obj.stage2 as ScenarioConfig['stage2'] } : {}),
  };

  return { ok: true, scenario: merged };
}

function toBase64Url(str: string): string {
  const bytes = new TextEncoder().encode(str);
  let binary = '';
  for (let i = 0; i < bytes.length; i++) {
    binary += String.fromCharCode(bytes[i]);
  }
  return btoa(binary).replace(/\+/g, '-').replace(/\//g, '_').replace(/=+$/, '');
}

function fromBase64Url(b64url: string): string {
  const padded = b64url.replace(/-/g, '+').replace(/_/g, '/');
  const padLen = (4 - (padded.length % 4)) % 4;
  const binary = atob(padded + '='.repeat(padLen));
  const bytes = new Uint8Array(binary.length);
  for (let i = 0; i < binary.length; i++) {
    bytes[i] = binary.charCodeAt(i);
  }
  return new TextDecoder().decode(bytes);
}

/**
 * Encode a ScenarioConfig into a compact URL-safe token (`#scenario=...`).
 * For very large custom painted arrays (> 2500 cells), strips raw arrays to keep URLs shareable
 * unless `includeLargeArrays` is explicitly true.
 */
export function encodeScenarioToUrlToken(scenario: ScenarioConfig, includeLargeArrays = false): {
  token: string;
  strippedCustomArrays: boolean;
} {
  const nt = scenario.grid.nx * scenario.grid.ny;
  const strip = !includeLargeArrays && nt > 2500;
  const payload: ScenarioConfig = strip
    ? {
        ...scenario,
        bathymetry: { preset: scenario.bathymetry.preset, params: scenario.bathymetry.params },
        initialElevation: { preset: scenario.initialElevation.preset, params: scenario.initialElevation.params },
        tracer: {
          enabled: scenario.tracer.enabled,
          diffusivityK: scenario.tracer.diffusivityK,
          initPreset: scenario.tracer.initPreset,
          ...(scenario.tracer.advectionScheme ? { advectionScheme: scenario.tracer.advectionScheme } : {}),
          params: scenario.tracer.params,
        },
      }
    : scenario;

  const hadArrays =
    strip &&
    Boolean(
      scenario.bathymetry.customDepth?.length ||
        scenario.initialElevation.customEta?.length ||
        scenario.tracer.customTracer?.length
    );
  return {
    token: toBase64Url(JSON.stringify(payload)),
    strippedCustomArrays: hadArrays,
  };
}

/**
 * Decode a ScenarioConfig from a URL token (raw token, `#scenario=...`, or `?scenario=...`).
 */
export function decodeScenarioFromUrlToken(input: string): ParseScenarioResult {
  const cleaned = input.trim();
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
    return { ok: false, error: `Failed to decode scenario URL token: ${err instanceof Error ? err.message : String(err)}` };
  }
}
