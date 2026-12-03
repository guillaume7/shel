/**
 * Parameter sweep runner for SHEL ScenarioConfig v1.
 */

import fs from 'node:fs';
import path from 'node:path';
import { parseCliValue, setDotPath } from './patch.mjs';
import { runScenarioHeadless } from './wasmRunner.mjs';
import { DEFAULT_SHARE_BASE_URL } from './serialization.mjs';

function sanitizeSegment(val) {
  return String(val)
    .trim()
    .replace(/[^a-zA-Z0-9._-]+/g, '_')
    .slice(0, 48);
}

export async function runParameterSweep({
  scenario,
  param,
  values,
  steps,
  sampleEvery = 10,
  fields = ['eta'],
  outDir,
  baseUrl = DEFAULT_SHARE_BASE_URL,
}) {
  if (!param || !String(param).trim()) {
    throw new Error('Missing --param <dot.path> for sweep.');
  }
  if (!Array.isArray(values) || values.length === 0) {
    throw new Error('Missing --values v1,v2,... for sweep.');
  }

  const resolvedOut = path.resolve(outDir);
  fs.mkdirSync(resolvedOut, { recursive: true });

  const results = [];
  for (let i = 0; i < values.length; i++) {
    const rawVal = values[i];
    const parsedVal = parseCliValue(rawVal);
    const patched = setDotPath(scenario, param, parsedVal);
    const runSlug = `run_${String(i + 1).padStart(2, '0')}_${sanitizeSegment(rawVal)}`;
    const runDir = path.join(resolvedOut, runSlug);

    const { summary } = await runScenarioHeadless({
      scenario: patched,
      steps,
      sampleEvery,
      fields,
      outDir: runDir,
      baseUrl,
    });

    results.push({
      index: i + 1,
      param,
      value: parsedVal,
      rawValue: String(rawVal),
      runDir: runSlug,
      stepsCompleted: summary.stepsCompleted,
      unstable: summary.unstable,
      cfl: summary.stability.cfl,
      wallTimeMs: summary.wallTimeMs,
      stepsPerSec: summary.stepsPerSec,
      energyInitial: summary.conservation.energyInitial,
      energyFinal: summary.conservation.energyFinal,
      energyRatio: summary.conservation.energyRatio,
      energyHalfLifeSec: summary.conservation.energyHalfLifeSec,
      totalVolumeRelDrift: summary.conservation.totalVolumeRelDrift,
      maxAbsEta: summary.peaks.maxAbsEta,
      maxSpeed: summary.peaks.maxSpeed,
      shareUrl: summary.shareUrl,
    });
  }

  const csvCols = [
    'index',
    'param',
    'value',
    'stepsCompleted',
    'unstable',
    'cfl',
    'energyInitial',
    'energyFinal',
    'energyRatio',
    'energyHalfLifeSec',
    'totalVolumeRelDrift',
    'maxAbsEta',
    'maxSpeed',
    'stepsPerSec',
    'runDir',
  ];

  const csvLines = [csvCols.join(',')];
  for (const r of results) {
    csvLines.push(csvCols.map((c) => (r[c] === null || r[c] === undefined ? '' : String(r[c]))).join(','));
  }

  const csvPath = path.join(resolvedOut, 'sweep_summary.csv');
  fs.writeFileSync(csvPath, `${csvLines.join('\n')}\n`, 'utf8');

  const jsonPath = path.join(resolvedOut, 'sweep_summary.json');
  const payload = {
    schemaVersion: 'shel-sweep-summary/v1',
    baseScenarioId: scenario.id,
    param,
    values: results.map((r) => r.value),
    steps,
    results,
  };
  fs.writeFileSync(jsonPath, `${JSON.stringify(payload, null, 2)}\n`, 'utf8');

  return {
    outDir: resolvedOut,
    csvPath,
    jsonPath,
    payload,
  };
}
