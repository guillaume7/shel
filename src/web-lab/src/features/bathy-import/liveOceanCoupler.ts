/**
 * Live Real-Ocean Coupled Scenario Builder (SHEL v5.3).
 *
 * Combines our bundled real-world coastal bathymetry tiles (Tagus Estuary, Strait of Gibraltar,
 * Nazaré Submarine Canyon) with live zero-key Open-Meteo marine & 10m wind observations
 * (with automatic realistic climatology fallback if offline).
 */

import { createDefaultScenario, createDefaultSide, type ScenarioConfig } from '../../contracts';
import { applyBathymetryToScenario, conditionBathymetry } from './bathymetryPipeline';
import { BUNDLED_BATHYMETRY_TILES, fetchBundledTile, type BundledBathymetryTile } from './bundledTiles';

export interface LiveOceanSite {
  tileId: BundledBathymetryTile['id'];
  name: string;
  lat: number;
  lon: number;
  fallbackWindMs: number;
  fallbackWindFromDeg: number;
  fallbackWaveM: number;
  fallbackSstC: number;
  m2TideAmpM: number;
}

export const LIVE_OCEAN_SITES: readonly LiveOceanSite[] = [
  {
    tileId: 'tagus-estuary-shelf',
    name: 'Tagus Estuary (Lisbon)',
    lat: 38.68,
    lon: -9.32,
    fallbackWindMs: 7.4,
    fallbackWindFromDeg: 325,
    fallbackWaveM: 1.8,
    fallbackSstC: 16.4,
    m2TideAmpM: 1.15,
  },
  {
    tileId: 'gibraltar-strait',
    name: 'Strait of Gibraltar',
    lat: 35.98,
    lon: -5.62,
    fallbackWindMs: 9.2,
    fallbackWindFromDeg: 85,
    fallbackWaveM: 1.4,
    fallbackSstC: 17.8,
    m2TideAmpM: 0.72,
  },
  {
    tileId: 'nazare-canyon',
    name: 'Nazaré Canyon',
    lat: 39.6,
    lon: -9.15,
    fallbackWindMs: 8.8,
    fallbackWindFromDeg: 310,
    fallbackWaveM: 3.1,
    fallbackSstC: 15.6,
    m2TideAmpM: 1.05,
  },
] as const;

export interface LiveMarineSnapshot {
  siteName: string;
  source: 'open-meteo-live' | 'climatology-fallback';
  observedAtIso: string;
  windSpeedMs: number;
  windFromDeg: number;
  uWind: number;
  vWind: number;
  waveHeightM: number;
  sstC: number;
  f0: number;
}

export async function fetchLiveOceanConditions(
  site: LiveOceanSite,
  fetchImpl: typeof fetch = fetch,
): Promise<LiveMarineSnapshot> {
  const omega = 7.2921e-5;
  const f0 = 2 * omega * Math.sin((site.lat * Math.PI) / 180);

  let windSpeedMs = site.fallbackWindMs;
  let windFromDeg = site.fallbackWindFromDeg;
  let waveHeightM = site.fallbackWaveM;
  let sstC = site.fallbackSstC;
  let source: LiveMarineSnapshot['source'] = 'climatology-fallback';
  let observedAtIso = new Date().toISOString();

  try {
    const [wRes, mRes] = await Promise.all([
      fetchImpl(
        `https://api.open-meteo.com/v1/forecast?latitude=${site.lat}&longitude=${site.lon}&current=wind_speed_10m,wind_direction_10m&wind_speed_unit=ms`,
      ),
      fetchImpl(
        `https://marine-api.open-meteo.com/v1/marine?latitude=${site.lat}&longitude=${site.lon}&current=wave_height,sea_surface_temperature`,
      ),
    ]);
    if (wRes.ok) {
      const wJson = (await wRes.json()) as {
        current?: { time?: string; wind_speed_10m?: number; wind_direction_10m?: number };
      };
      if (typeof wJson.current?.wind_speed_10m === 'number') {
        windSpeedMs = wJson.current.wind_speed_10m;
        source = 'open-meteo-live';
      }
      if (typeof wJson.current?.wind_direction_10m === 'number') {
        windFromDeg = wJson.current.wind_direction_10m;
      }
      if (wJson.current?.time) observedAtIso = wJson.current.time;
    }
    if (mRes.ok) {
      const mJson = (await mRes.json()) as {
        current?: { wave_height?: number; sea_surface_temperature?: number };
      };
      if (typeof mJson.current?.wave_height === 'number') {
        waveHeightM = mJson.current.wave_height;
      }
      if (typeof mJson.current?.sea_surface_temperature === 'number') {
        sstC = mJson.current.sea_surface_temperature;
      }
    }
  } catch {
    // Graceful offline climatology fallback
  }

  // Meteorological "wind FROM" bearing -> oceanographic vector (uWind East, vWind North)
  const rad = (windFromDeg * Math.PI) / 180;
  const uWind = Number((-windSpeedMs * Math.sin(rad)).toFixed(2));
  const vWind = Number((-windSpeedMs * Math.cos(rad)).toFixed(2));

  return {
    siteName: site.name,
    source,
    observedAtIso,
    windSpeedMs: Number(windSpeedMs.toFixed(1)),
    windFromDeg: Math.round(windFromDeg),
    uWind,
    vWind,
    waveHeightM: Number(waveHeightM.toFixed(2)),
    sstC: Number(sstC.toFixed(1)),
    f0,
  };
}

export async function buildLiveRealOceanScenario(
  site: LiveOceanSite,
  fetchImpl: typeof fetch = fetch,
): Promise<{ scenario: ScenarioConfig; conditions: LiveMarineSnapshot }> {
  const tile = BUNDLED_BATHYMETRY_TILES.find((t) => t.id === site.tileId);
  if (!tile) throw new Error(`Unknown bundled tile: ${site.tileId}`);

  const [parsed, conditions] = await Promise.all([
    fetchBundledTile(tile, fetchImpl),
    fetchLiveOceanConditions(site, fetchImpl),
  ]);

  const conditioned = conditionBathymetry(parsed, {
    targetNx: 96,
    targetNy: 96,
    smoothingPasses: 2,
    verticalOffsetM: 0,
    landThresholdM: 2.5,
    wettingDryingMode: true,
  });

  // Enforce a smooth coastal minimum wet depth (>= 3.0 m) on active ocean cells to prevent
  // 1/H wind-stress and bottom-drag stiffness on steep shelf/canyon shorelines while preserving land (<0).
  for (let k = 0; k < conditioned.depth.length; k += 1) {
    if (conditioned.depth[k] > 0 && conditioned.depth[k] < 3.0) {
      conditioned.depth[k] = 3.0;
    }
  }

  const base = createDefaultScenario();
  const withBathy = applyBathymetryToScenario(base, conditioned, {
    applyGridSpacing: true,
    applySafeDt: true,
  });

  // Conservative CFL (~0.24) for nonlinear shoaling, wind forcing, and steep canyon topography
  const safeDt = Math.max(0.25, Number((withBathy.time.dt * 0.6).toFixed(2)));
  const sponge = { enabled: true, widthCells: 6, gamma: 0.08 };

  const openTideSide = {
    ...createDefaultSide('flather'),
    sponge,
    tidalForcing: {
      enabled: true,
      amplitude: site.m2TideAmpM,
      periodSec: 44714,
      phaseRad: 0,
    },
  };
  const openPassiveSide = {
    ...createDefaultSide('flather'),
    sponge,
  };

  const scenario: ScenarioConfig = {
    ...withBathy,
    id: `live-ocean-${site.tileId}`,
    name: `Live Today: ${site.name}`,
    description: `Live coupled coastal scenario (${conditions.source === 'open-meteo-live' ? 'Open-Meteo live' : 'climatology'}) — 10m wind ${conditions.windSpeedMs} m/s (${conditions.uWind}, ${conditions.vWind}), Hs=${conditions.waveHeightM} m, SST=${conditions.sstC}°C, M2 tide ${site.m2TideAmpM} m.`,
    time: {
      ...withBathy.time,
      dt: safeDt,
      numSteps: 1800,
      integrator: 'fv_hll',
    },
    physics: {
      ...withBathy.physics,
      coriolis: {
        enabled: true,
        mode: 'f_plane',
        f0: conditions.f0,
        beta: 0,
        latitudeDeg: site.lat,
      },
      viscosity: {
        ...withBathy.physics.viscosity,
        enabled: true,
        nu: 35,
      },
      wind: {
        ...withBathy.physics.wind,
        enabled: true,
        uWind: conditions.uWind,
        vWind: conditions.vWind,
      },
      bottomFriction: {
        ...withBathy.physics.bottomFriction,
        scheme: 'linear',
        linearDragR: 6e-4,
      },
    },
    boundaryConditions: {
      ...withBathy.boundaryConditions,
      sides: {
        west: openTideSide,
        south: openTideSide,
        north: openPassiveSide,
        east: openPassiveSide,
      },
    },
    wettingDrying: {
      ...withBathy.wettingDrying,
      enabled: true,
      hDry: 0.15,
      hMin: 0.05,
      dragRampDepth: 1.5,
    },
    initialElevation: {
      preset: 'flat',
      params: {},
    },
  };

  return { scenario, conditions };
}
