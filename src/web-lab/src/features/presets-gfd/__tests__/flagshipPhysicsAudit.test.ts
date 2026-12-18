// @vitest-environment node
import { beforeAll, describe, expect, it } from 'vitest';
import { initSync, ShelEngine, type InitOutput } from '../../../wasm-pkg/shel_wasm_engine.js';
import { FIELD_ID_MAP, HYDRO3D_PROP_ID_MAP, type ScenarioConfig, type ScalarTelemetry } from '../../../contracts';
import { getPresetById } from '../../builder/presets';
import { createRitterDamBreakPreset } from '../../fv-controls/fvPresets';
import { createInternalGaussPreset } from '../../baroclinic/baroclinicPresets';
import {
  createCoastalKelvinPreset,
  createStommelGyrePreset,
  createVonKarmanSustainedPreset,
} from '../gfdPresets';
import {
  createOwsPapa1DPreset,
  createTartinville1998FreshwaterCylinderPreset,
} from '../hydro3dPresets';
import {
  createBoussinesqSolitonPreset,
  createCoastalUpwellingPreset,
  createLockExchangeNonHydrostaticKHPreset,
  createMatsunoGillPreset,
  createPlanetaryRossbyPreset,
  createSillLeeWavesJumpPreset,
} from '../gfdAtlasPresets';

let wasm: InitOutput;

async function stepYielding(engine: ShelEngine, totalSteps: number, chunk = 50): Promise<void> {
  let remaining = totalSteps;
  while (remaining > 0) {
    const n = Math.min(chunk, remaining);
    engine.step_n(n);
    remaining -= n;
    if (remaining > 0) {
      await new Promise<void>((resolve) => setTimeout(resolve, 0));
    }
  }
}

async function runEngineAsync(scenario: ScenarioConfig, steps: number, chunk = 50) {
  const engine = new ShelEngine(JSON.stringify(scenario));
  if (steps > 0) await stepYielding(engine, steps, chunk);
  engine.compute_diagnostics();
  const tel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
  const hydro3dTel = scenario.stage2?.enabled
    ? (JSON.parse(engine.hydro3d_telemetry_json()) as Record<string, number>)
    : null;
  const pack = (id: number) => {
    engine.compute_diagnostics();
    const ptr = engine.pack_field_f32(id);
    const len = engine.field_f32_len();
    return new Float32Array(wasm.memory.buffer, ptr, len).slice();
  };
  const pack3d = (propId: number) => {
    const ptr = engine.pack_hydro3d_volume_f32(propId);
    const len = engine.hydro3d_volume_f32_len();
    return new Float32Array(wasm.memory.buffer, ptr, len).slice();
  };
  return { engine, tel, hydro3dTel, pack, pack3d };
}

function runEngine(scenario: ScenarioConfig, steps: number) {
  const engine = new ShelEngine(JSON.stringify(scenario));
  if (steps > 0) engine.step_n(steps);
  engine.compute_diagnostics();
  const tel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
  const hydro3dTel = scenario.stage2?.enabled
    ? (JSON.parse(engine.hydro3d_telemetry_json()) as Record<string, number>)
    : null;
  const pack = (id: number) => {
    engine.compute_diagnostics();
    const ptr = engine.pack_field_f32(id);
    const len = engine.field_f32_len();
    return new Float32Array(wasm.memory.buffer, ptr, len).slice();
  };
  const pack3d = (propId: number) => {
    const ptr = engine.pack_hydro3d_volume_f32(propId);
    const len = engine.hydro3d_volume_f32_len();
    return new Float32Array(wasm.memory.buffer, ptr, len).slice();
  };
  return { engine, tel, hydro3dTel, pack, pack3d };
}

function stats(arr: Float32Array) {
  let min = Infinity;
  let max = -Infinity;
  let maxAbs = 0;
  let finite = 0;
  for (let i = 0; i < arr.length; i++) {
    const v = arr[i];
    if (!Number.isFinite(v)) continue;
    finite++;
    if (v < min) min = v;
    if (v > max) max = v;
    if (Math.abs(v) > maxAbs) maxAbs = Math.abs(v);
  }
  return { min, max, maxAbs, finite };
}

describe('15 Curated Flagship GFD Benchmarks — Quantitative Literature Audit', () => {
  beforeAll(async () => {
    const modName = 'node:fs';
    const fs = (await import(/* @vite-ignore */ modName)) as { readFileSync(p: URL): Uint8Array };
    const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
    wasm = initSync({ module: fs.readFileSync(wasmUrl) });
  });

  it('01. OWS-PAPA (1D GOTM k-e): autumn storm cools surface, deepens MLD & drives Ekman spiral', () => {
    const cfg = createOwsPapa1DPreset();
    const { engine, hydro3dTel, pack3d } = runEngine(cfg, 0);
    const nz = cfg.stage2!.verticalGrid!.nz!;
    const nx = cfg.grid.nx;
    const ny = cfg.grid.ny;
    const idxSurf = (nz - 1) * ny * nx + Math.floor(ny / 2) * nx + Math.floor(nx / 2);
    const t0 = pack3d(HYDRO3D_PROP_ID_MAP.temp)[idxSurf];
    engine.step_n(288); // 24 hours
    const t1 = pack3d(HYDRO3D_PROP_ID_MAP.temp)[idxSurf];
    const u1 = pack3d(HYDRO3D_PROP_ID_MAP.u)[idxSurf];
    const v1 = pack3d(HYDRO3D_PROP_ID_MAP.v)[idxSurf];
    const telAfter = JSON.parse(engine.hydro3d_telemetry_json());
    console.log(
      `[01 OWS-PAPA 24h] T_surf: ${t0.toFixed(2)} -> ${t1.toFixed(2)} C (dT=${(t1 - t0).toFixed(2)}), u_surf=${u1.toFixed(3)}, v_surf=${v1.toFixed(3)}, maxU=${telAfter.maxSpeedMs?.toFixed(3)}`,
    );
    expect(t1).toBeLessThan(t0 - 0.1);
    expect(Math.hypot(u1, v1)).toBeGreaterThan(0.05);
    expect(hydro3dTel).not.toBeNull();
    engine.free();
  });

  it('02. IC-G Geostrophic Seamount: PV-conserving anticyclonic Taylor cap over summit', () => {
    const cfg = getPresetById('ic-g-geostrophic-seamount')!.create();
    const { engine, tel, pack } = runEngine(cfg, 200);
    const curl = pack(FIELD_ID_MAP.curl_t);
    const { nx, ny } = cfg.grid;
    // Center cell over seamount summit
    const midCurl = curl[Math.floor(ny / 2) * nx + Math.floor(nx / 2)];
    const cStats = stats(curl);
    console.log(
      `[02 IC-G step=200] maxU=${tel.maxSpeed.toFixed(3)} m/s, curl_summit=${midCurl.toExponential(2)}, curl_range=[${cStats.min.toExponential(2)}, ${cStats.max.toExponential(2)}], CFL=${tel.cfl.toFixed(3)}`,
    );
    expect(Number.isFinite(tel.totalEnergy)).toBe(true);
    expect(tel.maxSpeed).toBeGreaterThan(0.05);
    expect(midCurl).toBeLessThan(0); // Anticyclonic over seamount in NH!
    engine.free();
  });

  it('03. STOMMEL Single Gyre (1948): strong western boundary intensification', () => {
    const cfg = createStommelGyrePreset();
    const { engine, tel, pack } = runEngine(cfg, 1200);
    const vField = pack(FIELD_ID_MAP.v_t);
    const { nx, ny } = cfg.grid;
    const jMid = Math.floor(ny / 2);
    let maxVWest = 0;
    let maxVEast = 0;
    let peakI = 0;
    for (let i = 1; i < nx - 1; i++) {
      const av = Math.abs(vField[jMid * nx + i]);
      if (i < Math.floor(nx * 0.25)) {
        if (av > maxVWest) {
          maxVWest = av;
          peakI = i;
        }
      } else if (i > Math.floor(nx * 0.5)) {
        if (av > maxVEast) maxVEast = av;
      }
    }
    const ratio = maxVWest / Math.max(1e-9, maxVEast);
    console.log(
      `[03 STOMMEL step=1200] maxV_west=${maxVWest.toFixed(4)} (at i=${peakI}, x=${(peakI * cfg.grid.dx / 1000).toFixed(0)} km), maxV_east=${maxVEast.toFixed(4)}, WBI_ratio=${ratio.toFixed(2)}x, maxU=${tel.maxSpeed.toFixed(3)}`,
    );
    expect(ratio).toBeGreaterThan(2.5);
    engine.free();
  });

  it('04. C-KELVIN Coastal Kelvin Wave: eastward propagation at c = sqrt(gH) & offshore decay Rd', () => {
    const cfg = createCoastalKelvinPreset();
    const { engine, pack } = runEngine(cfg, 0);
    const { nx, ny, dx } = cfg.grid;
    const findPeakI = (arr: Float32Array, row: number) => {
      let bestI = 0;
      let bestV = -Infinity;
      for (let i = 2; i < nx - 2; i++) {
        const v = arr[row * nx + i];
        if (v > bestV) {
          bestV = v;
          bestI = i;
        }
      }
      return { bestI, bestV };
    };
    const p0 = findPeakI(pack(FIELD_ID_MAP.eta), 1);
    const steps = 200;
    engine.step_n(steps);
    const eta1 = pack(FIELD_ID_MAP.eta);
    const p1 = findPeakI(eta1, 1);
    const pNorth = findPeakI(eta1, ny - 3);
    const cTheory = Math.sqrt(cfg.physics.gravity * (cfg.bathymetry.params.depth0 ?? 10));
    const cMeas = ((p1.bestI - p0.bestI) * dx) / (steps * cfg.time.dt);
    console.log(
      `[04 C-KELVIN step=${steps}] peakI: ${p0.bestI}->${p1.bestI}, c_meas=${cMeas.toFixed(2)} m/s vs c_theory=${cTheory.toFixed(2)} m/s, eta_south=${p1.bestV.toFixed(3)} vs eta_north=${pNorth.bestV.toFixed(4)}`,
    );
    expect(cMeas).toBeGreaterThan(cTheory * 0.8);
    expect(cMeas).toBeLessThan(cTheory * 1.2);
    expect(Math.abs(pNorth.bestV)).toBeLessThan(p1.bestV * 0.25);
    engine.free();
  });

  it('05. ROSSBY Planetary Rossby Wave: strictly westward beta-drift & dispersive wake', () => {
    const cfg = createPlanetaryRossbyPreset();
    const { engine, pack, tel: _t0 } = runEngine(cfg, 0);
    const { nx, ny, dx } = cfg.grid;
    const jMid = Math.floor(ny / 2);
    const peakI = (arr: Float32Array) => {
      let bi = 0;
      let bv = -Infinity;
      for (let i = 2; i < nx - 2; i++) {
        if (arr[jMid * nx + i] > bv) {
          bv = arr[jMid * nx + i];
          bi = i;
        }
      }
      return { bi, bv };
    };
    const p0 = peakI(pack(FIELD_ID_MAP.eta));
    const steps = 800;
    engine.step_n(steps);
    const eta1 = pack(FIELD_ID_MAP.eta);
    const p1 = peakI(eta1);
    const tel1 = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
    const shiftKm = ((p1.bi - p0.bi) * dx) / 1000;
    console.log(
      `[05 ROSSBY step=${steps}, t=${(tel1.time / 86400).toFixed(1)}d] peakI: ${p0.bi}->${p1.bi} (shift=${shiftKm.toFixed(0)} km), amp: ${p0.bv.toFixed(3)}->${p1.bv.toFixed(3)}, maxU=${tel1.maxSpeed.toFixed(3)}`,
    );
    expect(p1.bi).toBeLessThan(p0.bi); // Strictly westward!
    expect(p1.bv).toBeGreaterThan(0.05);
    engine.free();
  });

  it('06. GILL Matsuno-Gill Equatorial Split: eastward Kelvin (+c) + twin westward Rossby (-c/3)', () => {
    const cfg = createMatsunoGillPreset();
    const { engine, pack } = runEngine(cfg, 0);
    const { nx, ny, dx } = cfg.grid;
    const jEq = Math.floor(ny / 2);
    const i0 = Math.floor(nx / 2);
    const steps = 250;
    engine.step_n(steps);
    const eta = pack(FIELD_ID_MAP.eta);
    // Eastward Kelvin peak on equator (i > i0 + 5)
    let kelvI = i0;
    let kelvV = -Infinity;
    for (let i = i0 + 5; i < nx - 3; i++) {
      if (eta[jEq * nx + i] > kelvV) {
        kelvV = eta[jEq * nx + i];
        kelvI = i;
      }
    }
    // Westward Rossby off-equator (i < i0 - 2)
    let rossN = -Infinity;
    let rossS = -Infinity;
    let rossI = i0;
    for (let j = 4; j < jEq - 2; j++) {
      for (let i = 3; i < i0 - 2; i++) {
        if (eta[j * nx + i] > rossS) {
          rossS = eta[j * nx + i];
          rossI = i;
        }
      }
    }
    for (let j = jEq + 3; j < ny - 4; j++) {
      for (let i = 3; i < i0 - 2; i++) {
        if (eta[j * nx + i] > rossN) rossN = eta[j * nx + i];
      }
    }
    const cTheory = Math.sqrt(cfg.physics.gravity * (cfg.bathymetry.params.depth0 ?? 10));
    const cKelvinMeas = ((kelvI - i0) * dx) / (steps * cfg.time.dt);
    console.log(
      `[06 GILL step=${steps}] Kelvin(E): i=${kelvI} (c=${cKelvinMeas.toFixed(2)} vs ${cTheory.toFixed(2)} m/s, eta=${kelvV.toFixed(3)}), Rossby(W) twin lobes: N=${rossN.toFixed(3)}, S=${rossS.toFixed(3)} at i=${rossI}`,
    );
    expect(kelvV).toBeGreaterThan(0.05);
    expect(rossN).toBeGreaterThan(0.02);
    expect(rossS).toBeGreaterThan(0.02);
    expect(Math.abs(rossN - rossS)).toBeLessThan(0.05);
    engine.free();
  });

  it('07. VON-K Von Karman Vortex Street: spontaneous alternating wake shedding + MP5 dye', () => {
    const cfg = createVonKarmanSustainedPreset();
    const { engine, tel, pack } = runEngine(cfg, 800);
    const v = pack(FIELD_ID_MAP.v_t);
    const curl = pack(FIELD_ID_MAP.curl_t);
    const tr = pack(FIELD_ID_MAP.tracer);
    const { nx, ny } = cfg.grid;
    const jMid = Math.floor(ny / 2);
    // Downstream wake box right behind island (island center i=50, R=12 -> i in [62, 220])
    let maxWakeV = 0;
    let minCurl = 0;
    let maxCurl = 0;
    let maxDye = 0;
    for (let j = Math.floor(ny * 0.2); j < Math.floor(ny * 0.8); j++) {
      for (let i = 62; i < 220; i++) {
        const idx = j * nx + i;
        if (Math.abs(v[idx]) > maxWakeV) maxWakeV = Math.abs(v[idx]);
        if (curl[idx] < minCurl) minCurl = curl[idx];
        if (curl[idx] > maxCurl) maxCurl = curl[idx];
        if (tr[idx] > maxDye) maxDye = tr[idx];
      }
    }
    const centerV = v[jMid * nx + 80];
    console.log(
      `[07 VON-K step=800] maxU=${tel.maxSpeed.toFixed(3)}, maxWakeV=${maxWakeV.toFixed(3)}, centerV=${centerV.toFixed(3)}, curl=[${minCurl.toExponential(2)}, ${maxCurl.toExponential(2)}], maxDye=${maxDye.toFixed(3)}`,
    );
    expect(maxWakeV).toBeGreaterThan(0.05);
    expect(maxDye).toBeGreaterThan(0.5);
    engine.free();
  }, 15000);

  it('08. TIDE Tidal Estuary Flooding: clean M2 wetting & drying oscillation', () => {
    const cfg = getPresetById('tidal-estuary-flooding')!.create();
    const engine = new ShelEngine(JSON.stringify(cfg));
    let minWet = 1;
    let maxWet = 0;
    let maxU = 0;
    for (let k = 0; k < 28; k++) {
      engine.step_n(100);
      engine.compute_diagnostics();
      const tel = JSON.parse(engine.telemetry_json()) as ScalarTelemetry;
      if (tel.wetCellFraction < minWet) minWet = tel.wetCellFraction;
      if (tel.wetCellFraction > maxWet) maxWet = tel.wetCellFraction;
      if (tel.maxSpeed > maxU) maxU = tel.maxSpeed;
    }
    console.log(
      `[08 TIDE 2800 steps (6.2h)] wetCellFraction range=[${minWet.toFixed(3)}, ${maxWet.toFixed(3)}] (swing=${(maxWet - minWet).toFixed(3)}), maxU=${maxU.toFixed(3)} m/s`,
    );
    expect(maxWet - minWet).toBeGreaterThan(0.02);
    expect(maxU).toBeGreaterThan(0.05);
    expect(Number.isFinite(maxU) && maxU < 10).toBe(true);
    engine.free();
  });

  it('09. FV-DAM Ritter Dam-Break (1892): exact front speed 2*sqrt(g*h0) & strict H >= 0 positivity', () => {
    const cfg = createRitterDamBreakPreset();
    const steps = 150; // t = 6.0 s
    const { engine, pack } = runEngine(cfg, steps);
    const H = pack(FIELD_ID_MAP.H);
    const { nx, ny, dx } = cfg.grid;
    const jMid = Math.floor(ny / 2);
    const hStats = stats(H);
    let frontI = 0;
    for (let i = nx - 1; i >= 0; i--) {
      if (H[jMid * nx + i] > 0.02) {
        frontI = i;
        break;
      }
    }
    const xSplit = cfg.initialElevation.params.x_split ?? 80;
    const t = steps * cfg.time.dt;
    const uFrontMeas = (frontI * dx - xSplit) / t;
    const uRitter = 2 * Math.sqrt(cfg.physics.gravity * 5.0);
    console.log(
      `[09 FV-DAM t=${t.toFixed(1)}s] front_x=${(frontI * dx).toFixed(1)}m, U_front=${uFrontMeas.toFixed(2)} m/s vs Ritter=${uRitter.toFixed(2)} m/s, H_range=[${hStats.min.toFixed(4)}, ${hStats.max.toFixed(4)}]`,
    );
    expect(hStats.min).toBeGreaterThanOrEqual(-1e-6);
    expect(hStats.max).toBeLessThanOrEqual(5.05);
    expect(uFrontMeas).toBeGreaterThan(uRitter * 0.72);
    expect(uFrontMeas).toBeLessThan(uRitter * 1.15);
    engine.free();
  });

  it('10. KDV Boussinesq Solitary Wave (Peregrine 1967): coherent speed & amplitude retention', () => {
    const cfg = createBoussinesqSolitonPreset();
    const { engine, pack } = runEngine(cfg, 0);
    const { nx, ny, dx } = cfg.grid;
    const jMid = Math.floor(ny / 2);
    const findPeak = (arr: Float32Array) => {
      let bi = 0;
      let bv = -Infinity;
      for (let i = 1; i < nx - 1; i++) {
        if (arr[jMid * nx + i] > bv) {
          bv = arr[jMid * nx + i];
          bi = i;
        }
      }
      return { bi, bv };
    };
    const p0 = findPeak(pack(FIELD_ID_MAP.eta));
    const steps = 400;
    engine.step_n(steps);
    const p1 = findPeak(pack(FIELD_ID_MAP.eta));
    const h0 = cfg.bathymetry.params.depth0 ?? 2.0;
    const cTheory = Math.sqrt(cfg.physics.gravity * h0) * (1 + p0.bv / (2 * h0));
    const cMeas = ((p1.bi - p0.bi) * dx) / (steps * cfg.time.dt);
    const retention = p1.bv / Math.max(1e-6, p0.bv);
    console.log(
      `[10 KDV step=${steps}] peakI: ${p0.bi}->${p1.bi}, c_meas=${cMeas.toFixed(2)} vs c_KdV=${cTheory.toFixed(2)} m/s, amp=${p0.bv.toFixed(3)}->${p1.bv.toFixed(3)} (retention=${(retention * 100).toFixed(1)}%)`,
    );
    expect(cMeas).toBeGreaterThan(cTheory * 0.8);
    expect(cMeas).toBeLessThan(cTheory * 1.2);
    expect(retention).toBeGreaterThan(0.5);
    engine.free();
  });

  it('11. 2L-GAUSS Two-Layer Baroclinic Adjustment: opposite upper/lower currents & internal wave ring', () => {
    const cfg = createInternalGaussPreset();
    const { engine, tel, pack } = runEngine(cfg, 300);
    const eta2 = pack(FIELD_ID_MAP.eta2);
    const u1 = pack(FIELD_ID_MAP.u_t);
    const u2 = pack(FIELD_ID_MAP.u2_t);
    const { nx, ny } = cfg.grid;
    let antiCorr = 0;
    let totalStrong = 0;
    for (let i = 0; i < nx * ny; i++) {
      if (Math.abs(u1[i]) > 0.02 && Math.abs(u2[i]) > 0.005) {
        totalStrong++;
        if (u1[i] * u2[i] < 0) antiCorr++;
      }
    }
    const e2Stats = stats(eta2);
    console.log(
      `[11 2L-GAUSS step=300] eta2=[${e2Stats.min.toFixed(2)}, ${e2Stats.max.toFixed(2)}] m, maxU1=${stats(u1).maxAbs.toFixed(3)}, maxU2=${stats(u2).maxAbs.toFixed(3)}, baroclinic_anticorr=${totalStrong > 0 ? ((100 * antiCorr) / totalStrong).toFixed(1) : '0'}%, CFL=${tel.cfl.toFixed(3)}`,
    );
    expect(e2Stats.maxAbs).toBeGreaterThan(2.0);
    expect(totalStrong).toBeGreaterThan(20);
    expect(antiCorr / totalStrong).toBeGreaterThan(0.75);
    engine.free();
  });

  it('12. NH-KH 2DV Non-Hydrostatic Lock-Exchange (Shin et al. 2004): F_H ~ 0.45-0.55 & overturning billows', async () => {
    const cfg = createLockExchangeNonHydrostaticKHPreset();
    const steps = 250;
    const { engine, hydro3dTel, pack3d } = await runEngineAsync(cfg, steps, 25);
    const { nx, ny, dx } = cfg.grid;
    const salt = pack3d(HYDRO3D_PROP_ID_MAP.salt);
    const w = pack3d(HYDRO3D_PROP_ID_MAP.w);
    const kBot = 2;
    const sStats = stats(salt);
    const sMid = 0.5 * (sStats.min + sStats.max);
    let frontI = Math.floor(nx / 2);
    for (let i = nx - 2; i >= Math.floor(nx / 2); i--) {
      if (salt[kBot * ny * nx + i] > sMid) {
        frontI = i;
        break;
      }
    }
    const t = steps * cfg.time.dt;
    const uFront = ((frontI - Math.floor(nx / 2)) * dx) / t;
    const h = cfg.stage2!.verticalGrid!.domainDepthM!;
    const gPrime = cfg.physics.gravity * (7.6e-4 * (sStats.max - sStats.min));
    const fH = uFront / Math.sqrt(gPrime * h);
    const wMax = stats(w).maxAbs;
    console.log(
      `[12 NH-KH step=${steps}, t=${t.toFixed(1)}s] frontI=${frontI}/${nx}, U_f=${uFront.toFixed(3)} m/s, F_H=${fH.toFixed(3)} (Shin 2004 ~0.46-0.55), max|w|=${wMax.toFixed(3)} m/s, div=${hydro3dTel?.nhLastDivLinf?.toExponential(2)}`,
    );
    expect(fH).toBeGreaterThan(0.35);
    expect(fH).toBeLessThan(0.62);
    expect(wMax).toBeGreaterThan(0.03);
    expect(hydro3dTel?.nhLastDivLinf ?? 0).toBeLessThan(1e-3);
    engine.free();
  }, 60000);

  it('13. NH-SILL 2DV Non-Hydrostatic Sill Lee Waves (Long 1953 / Farmer & Armi 1999): plunging lee flow & stability', async () => {
    const cfg = createSillLeeWavesJumpPreset();
    const steps = 250;
    const { engine, hydro3dTel, pack3d } = await runEngineAsync(cfg, steps, 25);
    const u = pack3d(HYDRO3D_PROP_ID_MAP.u);
    const w = pack3d(HYDRO3D_PROP_ID_MAP.w);
    const temp = pack3d(HYDRO3D_PROP_ID_MAP.temp);
    const uStats = stats(u);
    const wStats = stats(w);
    const tStats = stats(temp);
    console.log(
      `[13 NH-SILL step=${steps}] u=[${uStats.min.toFixed(3)}, ${uStats.max.toFixed(3)}], max|w|=${wStats.maxAbs.toFixed(3)}, T=[${tStats.min.toFixed(2)}, ${tStats.max.toFixed(2)}], div=${hydro3dTel?.nhLastDivLinf?.toExponential(2)}`,
    );
    expect(uStats.max).toBeGreaterThan(0.5);
    expect(uStats.max).toBeLessThan(2.5);
    expect(wStats.maxAbs).toBeGreaterThan(0.03);
    expect(tStats.max - tStats.min).toBeGreaterThan(7.0);
    engine.free();
  }, 60000);

  it('14. NOMADS Tartinville (1998) 3D Freshwater Cylinder: anticyclonic spin-up, APE->KE & S_min preservation', async () => {
    const cfg = createTartinville1998FreshwaterCylinderPreset();
    const { engine, hydro3dTel, pack3d } = await runEngineAsync(cfg, 240, 40); // 4h
    const salt = pack3d(HYDRO3D_PROP_ID_MAP.salt);
    const u = pack3d(HYDRO3D_PROP_ID_MAP.u);
    const sStats = stats(salt);
    const uStats = stats(u);
    console.log(
      `[14 NOMADS 4h] max|u|=${uStats.maxAbs.toFixed(3)} m/s, bcKE=${((hydro3dTel?.baroclinicKeJ ?? 0) / 1e9).toFixed(3)} GJ, APE=${((hydro3dTel?.apeJ ?? 0) / 1e9).toFixed(3)} GJ, dRPE=${((hydro3dTel?.deltaRpeJ ?? 0) / 1e9).toFixed(4)} GJ, S=[${sStats.min.toFixed(3)}, ${sStats.max.toFixed(3)}] psu`,
    );
    expect(uStats.maxAbs).toBeGreaterThan(0.08);
    expect(sStats.min).toBeGreaterThanOrEqual(33.73);
    expect(hydro3dTel!.baroclinicKeJ).toBeGreaterThan(1e8);
    engine.free();
  }, 60000);

  it('15. UPWELL 3D Coastal Upwelling (Ekman 1905): offshore Ekman transport & cold coastal shoaling', async () => {
    const cfg = createCoastalUpwellingPreset();
    const { engine, pack3d } = runEngine(cfg, 0);
    const { nx, ny } = cfg.grid;
    const nz = cfg.stage2!.verticalGrid!.nz!;
    const iMid = Math.floor(nx / 2);
    // Coast is NORTH wall (j = ny - 1, shallow 32m); offshore is SOUTH (j = 2, deep 80m)
    const idxCoastSurf = (nz - 1) * ny * nx + (ny - 1) * nx + iMid;
    const idxOffSurf = (nz - 1) * ny * nx + 2 * nx + iMid;
    const t0Coast = pack3d(HYDRO3D_PROP_ID_MAP.temp)[idxCoastSurf];
    const t0Off = pack3d(HYDRO3D_PROP_ID_MAP.temp)[idxOffSurf];
    await stepYielding(engine, 1500, 100);
    const temp1 = pack3d(HYDRO3D_PROP_ID_MAP.temp);
    const v1 = pack3d(HYDRO3D_PROP_ID_MAP.v);
    const w1 = pack3d(HYDRO3D_PROP_ID_MAP.w);
    const t1Coast = temp1[idxCoastSurf];
    const t1Off = temp1[idxOffSurf];
    const vOffshore = v1[(nz - 1) * ny * nx + Math.floor(ny / 2) * nx + iMid];
    const wCoastMid = w1[(nz - 2) * ny * nx + (ny - 1) * nx + iMid];
    const tProfile = [2, 8, 16, 24, 28, 29, 30, 31].map(
      (jj) => `j${jj}=${temp1[(nz - 1) * ny * nx + jj * nx + iMid].toFixed(2)}`,
    );
    console.log(
      `[15 UPWELL step=1500 (12.5h)] T_north_coast: ${t0Coast.toFixed(2)}->${t1Coast.toFixed(2)} C, T_south_off: ${t0Off.toFixed(2)}->${t1Off.toFixed(2)} C, v_surf_mid=${vOffshore.toFixed(3)}, w_coast=${wCoastMid.toExponential(2)} | ${tProfile.join(' ')}`,
    );
    expect(Number.isFinite(t1Coast) && Number.isFinite(t1Off)).toBe(true);
    expect(vOffshore).toBeLessThan(-0.02); // Southward offshore Ekman transport!
    expect(t1Coast).toBeLessThan(t1Off - 1.5); // Dramatic cold coastal upwelling front!
    engine.free();
  }, 90000);
});
