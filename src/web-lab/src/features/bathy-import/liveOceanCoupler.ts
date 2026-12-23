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

export type LiveOceanMode = '2d' | '3d_baroclinic';

/**
 * Find the best wet cell (depth > 0) near a target fractional (fx, fy) coordinate
 * inside a conditioned bathymetry grid, so river discharges always land on an active ocean cell.
 */
function findNearestWetCell(
  depth: ArrayLike<number>,
  nx: number,
  ny: number,
  targetFx: number,
  targetFy: number,
  searchBounds?: { minFx: number; maxFx: number; minFy: number; maxFy: number },
): { ix: number; iy: number } | null {
  const tx = targetFx * (nx - 1);
  const ty = targetFy * (ny - 1);
  const iMin = searchBounds ? Math.max(1, Math.floor(searchBounds.minFx * (nx - 1))) : 1;
  const iMax = searchBounds ? Math.min(nx - 2, Math.ceil(searchBounds.maxFx * (nx - 1))) : nx - 2;
  const jMin = searchBounds ? Math.max(1, Math.floor(searchBounds.minFy * (ny - 1))) : 1;
  const jMax = searchBounds ? Math.min(ny - 2, Math.ceil(searchBounds.maxFy * (ny - 1))) : ny - 2;

  let best: { ix: number; iy: number; dist2: number } | null = null;
  for (let j = jMin; j <= jMax; j += 1) {
    for (let i = iMin; i <= iMax; i += 1) {
      if ((depth[j * nx + i] ?? 0) > 0) {
        const d2 = (i - tx) * (i - tx) + (j - ty) * (j - ty);
        if (!best || d2 < best.dist2) {
          best = { ix: i, iy: j, dist2: d2 };
        }
      }
    }
  }
  return best ? { ix: best.ix, iy: best.iy } : null;
}

export async function buildLiveRealOceanScenario(
  site: LiveOceanSite,
  fetchImpl: typeof fetch = fetch,
  options?: {
    mode?: LiveOceanMode;
    verticalGridKind?: 'cartesian' | 'sigma' | 'sigma_top';
    precisionMode?: 'mixed_f64_f32' | 'strict_f64';
    advectionOrder3d?: 1 | 2 | 3 | 5;
  },
): Promise<{ scenario: ScenarioConfig; conditions: LiveMarineSnapshot }> {
  const mode: LiveOceanMode = options?.mode ?? '2d';
  const is3D = mode === '3d_baroclinic';
  const vGridKind = options?.verticalGridKind ?? 'cartesian';
  const precMode = options?.precisionMode ?? 'mixed_f64_f32';
  const advOrder = options?.advectionOrder3d ?? 3;

  const tile = BUNDLED_BATHYMETRY_TILES.find((t) => t.id === site.tileId);
  if (!tile) throw new Error(`Unknown bundled tile: ${site.tileId}`);

  const [parsed, conditions] = await Promise.all([
    fetchBundledTile(tile, fetchImpl),
    fetchLiveOceanConditions(site, fetchImpl),
  ]);

  const targetGrid = is3D ? 64 : 96;
  const conditioned = conditionBathymetry(parsed, {
    targetNx: targetGrid,
    targetNy: targetGrid,
    smoothingPasses: is3D ? 4 : 3,
    verticalOffsetM: 0,
    landThresholdM: 2.5,
    wettingDryingMode: false,
  });

  // Enforce a smooth regional coastal minimum wet depth on active ocean cells
  // while keeping all land cells strictly masked (d <= 0).
  const minWetDepth = is3D ? 6.0 : 5.0;
  let maxWetDepth = 50.0;
  for (let k = 0; k < conditioned.depth.length; k += 1) {
    if (conditioned.depth[k] > 0) {
      if (conditioned.depth[k] < minWetDepth) {
        conditioned.depth[k] = minWetDepth;
      }
      if (conditioned.depth[k] > maxWetDepth) {
        maxWetDepth = conditioned.depth[k];
      }
    }
  }

  const base = createDefaultScenario();
  const withBathy = applyBathymetryToScenario(base, conditioned, {
    applyGridSpacing: true,
    applySafeDt: true,
  });

  // Conservative CFL for nonlinear shoaling, wind forcing, and steep canyon/sill topography
  const safeDt = Math.max(
    0.25,
    Number((withBathy.time.dt * (is3D ? 0.55 : 0.6)).toFixed(2)),
  );
  const sponge = { enabled: true, widthCells: is3D ? 5 : 6, gamma: 0.08 };

  const openTideSide = {
    ...createDefaultSide('flather'),
    sponge,
    externalEta: {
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
  const closedSide = createDefaultSide('closed_freeslip');

  // Geographically accurate open vs. closed boundaries per site:
  // - Tagus Estuary: Atlantic open on West & South only; East & North are inner estuary / land
  //   (no eastern sponge injecting ocean saltwater into Mar da Palha!).
  // - Strait of Gibraltar: Atlantic on West, Mediterranean/Alboran on East; Iberia (N) & Morocco (S) closed.
  // - Nazaré Canyon: Atlantic open on West, South & North; Portuguese coast (East) closed.
  const boundarySides =
    site.tileId === 'tagus-estuary-shelf'
      ? { west: openTideSide, south: openTideSide, north: closedSide, east: closedSide }
      : site.tileId === 'gibraltar-strait'
        ? { west: openTideSide, east: openPassiveSide, north: closedSide, south: closedSide }
        : { west: openTideSide, south: openTideSide, north: openPassiveSide, east: closedSide };

  // Site-specific 3D baroclinic (T, S) stratification & freshwater river inputs
  let riverDischarges: ScenarioConfig['riverDischarges'] = [];
  let stage2: ScenarioConfig['stage2'] = undefined;
  let baroclinicSummary = '';

  if (is3D) {
    const nx = conditioned.nx;
    const ny = conditioned.ny;

    // Use stretched Geopotential Z-levels (`cartesian`) with MITgcm lopped bottom cells
    // (`removeLandBottomLayers: true`) so:
    //  1) Deeper layers naturally mask out shallow estuary/shelf cells into solid seabed/land
    //     as the user slices vertically down through the 3D volume.
    //  2) Steep bathymetry (56x depth jump in Tagus, 1500m Nazaré Canyon walls) has ZERO
    //     sigma-coordinate pressure-gradient error and uniform surface layer thickness (no
    //     thin-layer wind-stress blow-up inside shallow 6 m estuary flats).
    const zLayersBottomToTop =
      site.tileId === 'tagus-estuary-shelf'
        ? [120, 80, 55, 35, 22, 12, 8, 6] // sum = 338 m; top 6 m resolves Mar da Palha
        : site.tileId === 'gibraltar-strait'
          ? [260, 200, 160, 120, 80, 55, 35, 25] // sum = 935 m; Camarinal Sill blocks L1..L3
          : [420, 320, 260, 200, 140, 85, 50, 30]; // sum = 1505 m; shelf masked below ~150 m
    const zDomainDepth = zLayersBottomToTop.reduce((a, b) => a + b, 0);

    const baseStage2 = {
      enabled: true,
      precisionMode: precMode,
      csrActiveWaterPacking: true,
      barotropicCoupling: true,
      horizontalViscosityNu: 50,
      momentumAdvection3d: true,
      advectionOrder3d: advOrder,
      coriolisOrder3d: 2 as const,
      cubicSplinePg: true,
      verticalGrid: {
        kind: vGridKind,
        domainDepthM: Math.max(Math.round(maxWetDepth), zDomainDepth),
        layers: vGridKind === 'sigma' ? [] : zLayersBottomToTop,
        nz: zLayersBottomToTop.length,
        removeLandBottomLayers: true,
      },
      verticalMixing: {
        scheme: 'gotm_keps' as const,
        nuV0: 5.0e-4,
        nuVMax: 2.5e-2,
        kvBg: 5.0e-5,
        implicitThomasVertical: true,
      },
    };

    if (site.tileId === 'tagus-estuary-shelf') {
      // Tagus River freshwater inflow at the NE head of Mar da Palha (Vila Franca de Xira)
      const headCell = findNearestWetCell(conditioned.depth, nx, ny, 0.88, 0.94, {
        minFx: 0.68,
        maxFx: 0.96,
        minFy: 0.72,
        maxFy: 0.98,
      });
      if (headCell) {
        riverDischarges = [
          {
            id: 'tagus-river-head',
            name: 'Tagus River (Vila Franca de Xira)',
            ix: headCell.ix,
            iy: headCell.iy,
            slowStartSec: 1200,
            isOutflow: false,
            timesSec: [0, 500_000],
            flowM3S: [350, 350],
            tracerConc: [0, 0], // 0 psu freshwater
          },
        ];
      }
      stage2 = {
        ...baseStage2,
        baroclinic3D: {
          enabled: true,
          eos: 'unesco_1983',
          initial3dPreset: 'river_plume',
          initialTempC: conditions.sstC,
          tempStratDeltaC: 3.5,
          initialSaltPsu: 35.8,
          saltStratDeltaPsu: 12.0,
          vortexRadiusM: 14_000,
          vortexThicknessM: 10.0,
          horizontalDiffusivityK: 20.0,
          advectionEnabled: true,
          solarIrradianceWM2: 180,
        },
      };
      baroclinicSummary =
        '3D Baroclinic UNESCO-1983 (8 stretched Z-levels + GOTM k–ε), Tagus River 350 m³/s freshwater plume (0 psu vs 35.8 psu shelf)';
    } else if (site.tileId === 'gibraltar-strait') {
      // Atlantic-Mediterranean two-layer exchange across Camarinal Sill (36.2 psu vs 38.4 psu MOW)
      stage2 = {
        ...baseStage2,
        baroclinic3D: {
          enabled: true,
          eos: 'unesco_1983',
          initial3dPreset: 'gibraltar_exchange',
          initialTempC: conditions.sstC,
          tempStratDeltaC: 4.3,
          initialSaltPsu: 36.2,
          saltStratDeltaPsu: 2.2,
          pycnoclineDepthM: 120,
          pycnoclineWidthM: 45,
          horizontalDiffusivityK: 20.0,
          advectionEnabled: true,
          solarIrradianceWM2: 200,
        },
      };
      baroclinicSummary =
        '3D Baroclinic UNESCO-1983 (8 stretched Z-levels + GOTM k–ε), Atlantic (36.2 psu) ↔ Mediterranean Outflow (38.4 psu) across Camarinal Sill';
    } else {
      // Nazaré Submarine Canyon: strong ENACW thermocline + Nortada coastal upwelling + Alcoa coastal freshwater
      const headCell = findNearestWetCell(conditioned.depth, nx, ny, 0.86, 0.44, {
        minFx: 0.72,
        maxFx: 0.96,
        minFy: 0.30,
        maxFy: 0.56,
      });
      if (headCell) {
        riverDischarges = [
          {
            id: 'nazare-alcoa-river',
            name: 'Alcoa Coastal Freshwater Input (Nazaré)',
            ix: headCell.ix,
            iy: headCell.iy,
            slowStartSec: 1200,
            isOutflow: false,
            timesSec: [0, 500_000],
            flowM3S: [60, 60],
            tracerConc: [0, 0],
          },
        ];
      }
      stage2 = {
        ...baseStage2,
        baroclinic3D: {
          enabled: true,
          eos: 'unesco_1983',
          initial3dPreset: 'coastal_upwelling',
          initialTempC: conditions.sstC,
          tempStratDeltaC: 7.5,
          initialSaltPsu: 35.6,
          saltStratDeltaPsu: -0.3,
          pycnoclineDepthM: 60,
          pycnoclineWidthM: 25,
          horizontalDiffusivityK: 18.0,
          advectionEnabled: true,
          solarIrradianceWM2: 175,
        },
      };
      baroclinicSummary =
        '3D Baroclinic UNESCO-1983 (8 stretched Z-levels + GOTM k–ε), ENACW thermocline (ΔT=7.5°C), Alcoa coastal river (60 m³/s) & Nortada upwelling';
    }
  }

  const scenario: ScenarioConfig = {
    ...withBathy,
    id: is3D ? `live-ocean-3d-${site.tileId}` : `live-ocean-${site.tileId}`,
    name: is3D ? `3D Baroclinic Live: ${site.name}` : `Live Today: ${site.name}`,
    description: is3D
      ? `${baroclinicSummary} — coupled with ${conditions.source === 'open-meteo-live' ? 'Open-Meteo live' : 'climatology'} 10m wind ${conditions.windSpeedMs} m/s (${conditions.uWind}, ${conditions.vWind}), SST=${conditions.sstC}°C, M2 tide ${site.m2TideAmpM} m.`
      : `Live coupled coastal scenario (${conditions.source === 'open-meteo-live' ? 'Open-Meteo live' : 'climatology'}) — 10m wind ${conditions.windSpeedMs} m/s (${conditions.uWind}, ${conditions.vWind}), Hs=${conditions.waveHeightM} m, SST=${conditions.sstC}°C, M2 tide ${site.m2TideAmpM} m.`,
    time: {
      ...withBathy.time,
      dt: safeDt,
      numSteps: is3D ? 1200 : 1800,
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
        nu: 60,
        noslipWallStress: true,
      },
      wind: {
        ...withBathy.physics.wind,
        enabled: true,
        uWind: conditions.uWind,
        vWind: conditions.vWind,
      },
      bottomFriction: {
        ...withBathy.physics.bottomFriction,
        scheme: 'loglaw_matlab',
      },
    },
    boundaryConditions: {
      ...withBathy.boundaryConditions,
      sides: boundarySides,
    },
    wettingDrying: {
      ...withBathy.wettingDrying,
      enabled: false,
    },
    initialElevation: {
      preset: 'flat',
      params: {},
    },
    riverDischarges,
    stage2,
  };

  return { scenario, conditions };
}
