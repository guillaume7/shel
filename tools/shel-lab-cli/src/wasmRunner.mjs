/**
 * Headless Rust/WASM simulation runner for SHEL ScenarioConfig v1.
 * Loads `src/web-lab/src/wasm-pkg/shel_wasm_engine_bg.wasm` directly via `initSync`.
 */

import fs from 'node:fs';
import path from 'node:path';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { performance } from 'node:perf_hooks';
import { FIELD_ID_MAP, VALID_FIELDS } from './presets.mjs';
import { computeStabilityMetrics } from './physics.mjs';
import {
  buildShareUrl,
  DEFAULT_SHARE_BASE_URL,
  serializeScenarioJson,
} from './serialization.mjs';

const __filename = fileURLToPath(import.meta.url);
const __dirname = path.dirname(__filename);

const TELEMETRY_COLUMNS = [
  'step',
  'time',
  'volume',
  'totalVolume',
  'kineticEnergy',
  'potentialEnergy',
  'totalEnergy',
  'enstrophy',
  'sqStrain',
  'okuboWeiss',
  'momentumU',
  'momentumV',
  'maxEta',
  'minEta',
  'maxSpeed',
  'cfl',
  'wetCellFraction',
  'tracerMass',
];

let cachedWasmRuntime = null;

/**
 * Resolve the directory containing `shel_wasm_engine.js` and `shel_wasm_engine_bg.wasm`.
 */
export function resolveWasmPkgDir() {
  if (process.env.SHEL_WASM_DIR) {
    return path.resolve(process.env.SHEL_WASM_DIR);
  }
  const candidates = [
    path.resolve(__dirname, '../../../src/web-lab/src/wasm-pkg'),
    path.resolve(process.cwd(), 'src/web-lab/src/wasm-pkg'),
  ];
  for (const dir of candidates) {
    if (
      fs.existsSync(path.join(dir, 'shel_wasm_engine.js')) &&
      fs.existsSync(path.join(dir, 'shel_wasm_engine_bg.wasm'))
    ) {
      return dir;
    }
  }
  throw new Error(
    `Could not locate compiled SHEL WASM package (shel_wasm_engine_bg.wasm). Checked: ${candidates.join(', ')}. Set SHEL_WASM_DIR to override.`,
  );
}

/**
 * Initialize and cache the compiled Rust WASM runtime synchronously in Node.js.
 */
export async function loadWasmRuntime() {
  if (cachedWasmRuntime) return cachedWasmRuntime;
  const wasmDir = resolveWasmPkgDir();
  const jsPath = path.join(wasmDir, 'shel_wasm_engine.js');
  const wasmPath = path.join(wasmDir, 'shel_wasm_engine_bg.wasm');

  const mod = await import(pathToFileURL(jsPath).href);
  const wasmBytes = fs.readFileSync(wasmPath);
  const wasm = mod.initSync({ module: wasmBytes });
  cachedWasmRuntime = {
    ShelEngine: mod.ShelEngine,
    wasm,
    wasmDir,
  };
  return cachedWasmRuntime;
}

/**
 * Estimate energy half-life (seconds) from a telemetry series if total energy decays below 50% of E0
 * or via log-linear exponential decay fit on positive energy samples.
 */
export function estimateEnergyHalfLifeSec(series) {
  if (!Array.isArray(series) || series.length < 2) return null;
  const e0 = series[0].totalEnergy;
  const t0 = series[0].time;
  if (!Number.isFinite(e0) || e0 <= 0) return null;

  const target = 0.5 * e0;
  for (let i = 1; i < series.length; i++) {
    const eCurr = series[i].totalEnergy;
    const ePrev = series[i - 1].totalEnergy;
    if (Number.isFinite(eCurr) && eCurr <= target && ePrev > target) {
      const frac = (ePrev - target) / (ePrev - eCurr);
      const tCross = series[i - 1].time + frac * (series[i].time - series[i - 1].time);
      return tCross - t0;
    }
  }

  // Fallback: if energy decayed strictly monotonically overall, compute implied exponential half-life
  const last = series[series.length - 1];
  const dtTotal = last.time - t0;
  if (dtTotal > 0 && Number.isFinite(last.totalEnergy) && last.totalEnergy > 0 && last.totalEnergy < e0 * 0.999) {
    const lambda = -Math.log(last.totalEnergy / e0) / dtTotal;
    if (lambda > 0) return Math.LN2 / lambda;
  }
  return null;
}

function formatCsvValue(v) {
  if (v === null || v === undefined) return '';
  if (typeof v === 'number') {
    if (!Number.isFinite(v)) return String(v);
    return String(v);
  }
  return String(v);
}

function telemetryToCsv(rows) {
  const lines = [TELEMETRY_COLUMNS.join(',')];
  for (const row of rows) {
    lines.push(TELEMETRY_COLUMNS.map((col) => formatCsvValue(row[col])).join(','));
  }
  return `${lines.join('\n')}\n`;
}

function matrixToCsv(flatArray, nx, ny) {
  const lines = [];
  for (let iy = 0; iy < ny; iy++) {
    const row = new Array(nx);
    const base = iy * nx;
    for (let ix = 0; ix < nx; ix++) {
      row[ix] = Number.isFinite(flatArray[base + ix]) ? String(flatArray[base + ix]) : 'NaN';
    }
    lines.push(row.join(','));
  }
  return `${lines.join('\n')}\n`;
}

function relDrift(initial, final) {
  const abs = Math.abs(final - initial);
  const denom = Math.abs(initial);
  return denom > 1e-15 ? abs / denom : abs;
}

/**
 * Run a ScenarioConfig headless against the real compiled Rust WASM engine
 * and export `scenario.json`, `telemetry.csv`, `<field>_final.csv`, and `summary.json`.
 */
export async function runScenarioHeadless({
  scenario,
  steps,
  sampleEvery = 10,
  fields = ['eta'],
  outDir,
  baseUrl = DEFAULT_SHARE_BASE_URL,
}) {
  const totalSteps = Number.isInteger(steps) && steps >= 0 ? steps : scenario.time.numSteps;
  const stride = Number.isInteger(sampleEvery) && sampleEvery >= 1 ? sampleEvery : 10;

  const requestedFields = [];
  for (const f of fields) {
    const key = String(f).trim();
    if (!key) continue;
    if (!(key in FIELD_ID_MAP)) {
      throw new Error(`Unknown field "${key}". Valid fields: ${VALID_FIELDS.join(', ')}`);
    }
    if (!requestedFields.includes(key)) requestedFields.push(key);
  }

  const { ShelEngine, wasm } = await loadWasmRuntime();
  const engine = new ShelEngine(JSON.stringify(scenario));

  let unstable = false;
  const telemetryRows = [];
  let peaks = {
    maxAbsEta: 0,
    maxSpeed: 0,
    maxCfl: 0,
    minWetCellFraction: 1,
  };

  let stability;
  let finalFields = {};
  let stepsCompleted = 0;
  let wallTimeMs = 0;
  let memoryBytesEstimate = 0;
  let fluxBoxesTelemetry = null;
  let mooringProbes = null;
  let waterQualityTelemetry = null;

  try {
    const nx = engine.nx();
    const ny = engine.ny();
    const nt = nx * ny;

    // Exact initial d & eta fields for stability calculation
    const initialD = Array.from(new Float64Array(wasm.memory.buffer, engine.d_ptr(), nt));
    const initialEta = Array.from(new Float64Array(wasm.memory.buffer, engine.eta_ptr(), nt));
    stability = computeStabilityMetrics(scenario, initialD, initialEta);

    const recordTelemetry = () => {
      engine.compute_diagnostics();
      const tel = JSON.parse(engine.telemetry_json());
      telemetryRows.push(tel);
      const absEta = Math.max(Math.abs(tel.maxEta ?? 0), Math.abs(tel.minEta ?? 0));
      if (Number.isFinite(absEta) && absEta > peaks.maxAbsEta) peaks.maxAbsEta = absEta;
      if (Number.isFinite(tel.maxSpeed) && tel.maxSpeed > peaks.maxSpeed) peaks.maxSpeed = tel.maxSpeed;
      if (Number.isFinite(tel.cfl) && tel.cfl > peaks.maxCfl) peaks.maxCfl = tel.cfl;
      if (Number.isFinite(tel.wetCellFraction) && tel.wetCellFraction < peaks.minWetCellFraction) {
        peaks.minWetCellFraction = tel.wetCellFraction;
      }
      if (!Number.isFinite(tel.totalEnergy) || !Number.isFinite(tel.maxEta)) {
        unstable = true;
      }
      return tel;
    };

    recordTelemetry();

    const t0 = performance.now();
    let remaining = totalSteps;
    while (remaining > 0) {
      const batch = Math.min(stride, remaining);
      const ok = engine.step_n(batch);
      stepsCompleted = Number(engine.step_count());
      recordTelemetry();
      if (!ok || unstable) {
        unstable = true;
        break;
      }
      remaining -= batch;
    }
    wallTimeMs = performance.now() - t0;

    // Pack requested final 2D fields
    engine.compute_diagnostics();
    for (const fieldKey of requestedFields) {
      const ptr = engine.pack_field_f32(FIELD_ID_MAP[fieldKey]);
      const len = engine.field_f32_len();
      const copy = new Float32Array(len);
      copy.set(new Float32Array(wasm.memory.buffer, ptr, len));
      finalFields[fieldKey] = { nx, ny, data: copy };
    }
    memoryBytesEstimate = Number(engine.memory_bytes_estimate());
    if (Array.isArray(scenario.fluxBoxes) && scenario.fluxBoxes.length > 0) {
      fluxBoxesTelemetry = JSON.parse(engine.flux_boxes_telemetry_json());
    }
    if (Array.isArray(scenario.mooringProbes) && scenario.mooringProbes.length > 0) {
      mooringProbes = JSON.parse(engine.mooring_probes_json());
    }
    if (scenario.waterQuality?.enabled) {
      waterQualityTelemetry = JSON.parse(engine.water_quality_telemetry_json());
    }
  } finally {
    engine.free();
  }

  const initialTelemetry = telemetryRows[0];
  const finalTelemetry = telemetryRows[telemetryRows.length - 1];
  const stepsPerSec = wallTimeMs > 0 ? stepsCompleted / (wallTimeMs / 1000) : 0;
  const share = buildShareUrl(scenario, baseUrl);
  const energyHalfLifeSec = estimateEnergyHalfLifeSec(telemetryRows);

  const conservation = {
    volumeInitial: initialTelemetry.volume,
    volumeFinal: finalTelemetry.volume,
    volumeAbsDrift: Math.abs(finalTelemetry.volume - initialTelemetry.volume),
    volumeRelDrift: relDrift(initialTelemetry.volume, finalTelemetry.volume),
    totalVolumeInitial: initialTelemetry.totalVolume,
    totalVolumeFinal: finalTelemetry.totalVolume,
    totalVolumeAbsDrift: Math.abs(finalTelemetry.totalVolume - initialTelemetry.totalVolume),
    totalVolumeRelDrift: relDrift(initialTelemetry.totalVolume, finalTelemetry.totalVolume),
    energyInitial: initialTelemetry.totalEnergy,
    energyFinal: finalTelemetry.totalEnergy,
    energyRatio:
      initialTelemetry.totalEnergy > 0
        ? finalTelemetry.totalEnergy / initialTelemetry.totalEnergy
        : null,
    energyHalfLifeSec,
    tracerMassInitial: initialTelemetry.tracerMass,
    tracerMassFinal: finalTelemetry.tracerMass,
    tracerMassRelDrift: relDrift(initialTelemetry.tracerMass, finalTelemetry.tracerMass),
  };

  const writtenFiles = [];
  if (outDir) {
    const resolvedOut = path.resolve(outDir);
    fs.mkdirSync(resolvedOut, { recursive: true });

    const scenarioPath = path.join(resolvedOut, 'scenario.json');
    fs.writeFileSync(scenarioPath, `${serializeScenarioJson(scenario)}\n`, 'utf8');
    writtenFiles.push(scenarioPath);

    const telemetryPath = path.join(resolvedOut, 'telemetry.csv');
    fs.writeFileSync(telemetryPath, telemetryToCsv(telemetryRows), 'utf8');
    writtenFiles.push(telemetryPath);

    for (const fieldKey of requestedFields) {
      const { nx, ny, data } = finalFields[fieldKey];
      const fieldPath = path.join(resolvedOut, `${fieldKey}_final.csv`);
      fs.writeFileSync(fieldPath, matrixToCsv(data, nx, ny), 'utf8');
      writtenFiles.push(fieldPath);
    }

    const summaryPath = path.join(resolvedOut, 'summary.json');
    writtenFiles.push(summaryPath);

    if (scenario.mohidImportReport) {
      const reportPath = path.join(resolvedOut, 'mohid-import-report.json');
      fs.writeFileSync(reportPath, `${JSON.stringify(scenario.mohidImportReport, null, 2)}\n`, 'utf8');
      writtenFiles.push(reportPath);
    }

    const summaryPayload = {
      schemaVersion: 'shel-run-summary/v1',
      scenarioId: scenario.id,
      scenarioName: scenario.name,
      grid: scenario.grid,
      dt: scenario.time.dt,
      stepsRequested: totalSteps,
      stepsCompleted,
      sampleEvery: stride,
      unstable,
      wallTimeMs: Number(wallTimeMs.toFixed(2)),
      stepsPerSec: Number(stepsPerSec.toFixed(1)),
      memoryBytesEstimate,
      stability,
      initialTelemetry,
      finalTelemetry,
      conservation,
      peaks,
      ...(fluxBoxesTelemetry ? { fluxBoxesTelemetry } : {}),
      ...(mooringProbes ? { mooringProbes } : {}),
      ...(waterQualityTelemetry ? { waterQualityTelemetry } : {}),
      ...(scenario.mohidImportReport ? { mohidImportReport: scenario.mohidImportReport } : {}),
      shareUrl: share.url,
      files: writtenFiles.map((f) => path.basename(f)),
    };

    fs.writeFileSync(summaryPath, `${JSON.stringify(summaryPayload, null, 2)}\n`, 'utf8');
    return {
      summary: summaryPayload,
      telemetryRows,
      outDir: resolvedOut,
      writtenFiles,
    };
  }

  const summaryPayload = {
    schemaVersion: 'shel-run-summary/v1',
    scenarioId: scenario.id,
    scenarioName: scenario.name,
    grid: scenario.grid,
    dt: scenario.time.dt,
    stepsRequested: totalSteps,
    stepsCompleted,
    sampleEvery: stride,
    unstable,
    wallTimeMs: Number(wallTimeMs.toFixed(2)),
    stepsPerSec: Number(stepsPerSec.toFixed(1)),
    memoryBytesEstimate,
    stability,
    initialTelemetry,
    finalTelemetry,
    conservation,
    peaks,
    ...(fluxBoxesTelemetry ? { fluxBoxesTelemetry } : {}),
    ...(mooringProbes ? { mooringProbes } : {}),
    ...(waterQualityTelemetry ? { waterQualityTelemetry } : {}),
    ...(scenario.mohidImportReport ? { mohidImportReport: scenario.mohidImportReport } : {}),
    shareUrl: share.url,
    files: [],
  };

  return {
    summary: summaryPayload,
    telemetryRows,
    outDir: null,
    writtenFiles: [],
  };
}
