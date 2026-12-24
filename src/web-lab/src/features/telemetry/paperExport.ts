/**
 * Publication-Grade CSV & Reproducible JSON Metadata Exporters (Phase 3).
 *
 * Exports Twin-Diff A/B lock-step histories (including 3D Baroclinic ΔRPE, APE, M_num,
 * baroclinic KE & per-step wall timings) and CPU-vs-WebGPU throughput benchmarks directly
 * into paper-ready CSV / JSON files.
 */

import type { FieldKey } from '../../contracts';
import type { DualFrameSnapshot, DualTelemetrySample } from '../twin-diff/dualWorkerController';
import type { TwinDuelPreset } from '../twin-diff/duelPresets';

function csvCell(value: string | number | boolean | null | undefined): string {
  if (value === null || value === undefined) return '';
  if (typeof value === 'number' && !Number.isFinite(value)) return '';
  const s = String(value);
  return s.includes(',') || s.includes('"') || s.includes('\n')
    ? `"${s.replace(/"/g, '""')}"`
    : s;
}

export function buildTwinDiffPaperCsv(history: readonly DualTelemetrySample[]): string {
  const headers = [
    'step',
    'time_s',
    'l2_abs',
    'l2_rel',
    'l_inf',
    'signed_bias',
    'te_a_j',
    'te_b_j',
    'delta_te_j',
    'ke_a_j',
    'ke_b_j',
    'ape_a_j',
    'ape_b_j',
    'delta_rpe_a_j',
    'delta_rpe_b_j',
    'm_num_a_w',
    'm_num_b_w',
    'bc_ke_a_j',
    'bc_ke_b_j',
    'step_ms_a',
    'step_ms_b',
  ];
  const rows = history.map((h) => [
    h.step,
    h.time,
    h.l2Abs,
    h.l2Rel,
    h.lInf,
    h.signedBias,
    h.teA,
    h.teB,
    h.teA - h.teB,
    h.keA,
    h.keB,
    h.apeA ?? '',
    h.apeB ?? '',
    h.deltaRpeA ?? '',
    h.deltaRpeB ?? '',
    h.mNumA ?? '',
    h.mNumB ?? '',
    h.bcKeA ?? '',
    h.bcKeB ?? '',
    h.stepMsA ?? '',
    h.stepMsB ?? '',
  ]);
  return [headers.join(','), ...rows.map((r) => r.map(csvCell).join(','))].join('\n') + '\n';
}

export function buildTwinDiffMetadataJson(
  duel: TwinDuelPreset,
  fieldKey: FieldKey,
  latest: DualFrameSnapshot | null,
  historyCount: number,
): string {
  const payload = {
    schema: 'shel-paper-export/v1',
    exportedAtIso: new Date().toISOString(),
    userAgent: typeof navigator !== 'undefined' ? navigator.userAgent : 'node',
    duel: {
      id: duel.id,
      title: duel.title,
      category: duel.category,
      labelA: duel.labelA,
      labelB: duel.labelB,
      primaryField: fieldKey,
    },
    samplesRecorded: historyCount,
    latestSummary: latest
      ? {
          step: latest.step,
          timeSec: latest.time,
          metrics: latest.metrics,
          hydro3dA: latest.frameA.hydro3dTelemetry ?? null,
          hydro3dB: latest.frameB.hydro3dTelemetry ?? null,
          stepMsA: latest.frameA.stepMs ?? null,
          stepMsB: latest.frameB.stepMs ?? null,
        }
      : null,
    scenarioA: duel.scenarioA,
    scenarioB: duel.scenarioB,
  };
  return JSON.stringify(payload, null, 2) + '\n';
}

export interface WebGpuDuelExportRecord {
  timestampIso: string;
  gridN: number;
  cells: number;
  stepsCompleted: number;
  backendB: 'webgpu' | 'cpu_fallback';
  wasmStepsPerSec: number;
  gpuStepsPerSec: number;
  wasmMcellsPerSec: number;
  gpuMcellsPerSec: number;
  speedupX: number;
  l2EtaDiff: number;
  userAgent: string;
}

export function buildWebGpuBenchmarkCsv(records: readonly WebGpuDuelExportRecord[]): string {
  const headers = [
    'timestamp_iso',
    'grid_n',
    'cells',
    'steps_completed',
    'backend_b',
    'wasm_steps_per_s',
    'gpu_steps_per_s',
    'wasm_mcells_per_s',
    'gpu_mcells_per_s',
    'speedup_x',
    'l2_eta_diff',
    'user_agent',
  ];
  const rows = records.map((r) => [
    r.timestampIso,
    r.gridN,
    r.cells,
    r.stepsCompleted,
    r.backendB,
    Number(r.wasmStepsPerSec.toFixed(2)),
    Number(r.gpuStepsPerSec.toFixed(2)),
    Number(r.wasmMcellsPerSec.toFixed(3)),
    Number(r.gpuMcellsPerSec.toFixed(3)),
    Number(r.speedupX.toFixed(3)),
    r.l2EtaDiff.toExponential(4),
    r.userAgent,
  ]);
  return [headers.join(','), ...rows.map((r) => r.map(csvCell).join(','))].join('\n') + '\n';
}

export function triggerBlobDownload(
  content: string,
  filename: string,
  mimeType = 'text/csv;charset=utf-8',
): void {
  if (typeof document === 'undefined' || typeof URL === 'undefined') return;
  const blob = new Blob([content], { type: mimeType });
  const url = URL.createObjectURL(blob);
  const a = document.createElement('a');
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  document.body.removeChild(a);
  URL.revokeObjectURL(url);
}
