/**
 * Input & Output Scientific Data Exporters for SHEL Web Lab.
 *
 * Pure serialization helpers (RFC-4180 CSV & JSON) plus a safe browser file download trigger.
 */

import type { FieldKey, ScalarTelemetry, ScenarioConfig } from '../../contracts';
import type { TelemetryHistoryBuffer } from '../telemetry/telemetryStore';

export const TELEMETRY_CSV_COLUMNS = [
  'step',
  'time_s',
  'TE_J',
  'KE_J',
  'PE_J',
  'volume_m3',
  'enstrophy',
  'okubo_weiss',
  'max_eta_m',
  'max_speed_ms',
  'cfl',
  'wet_fraction',
  'tracer_mass',
] as const;

export interface TelemetryCsvRow {
  step: number;
  time_s: number;
  TE_J: number;
  KE_J: number;
  PE_J: number;
  volume_m3: number;
  enstrophy: number;
  okubo_weiss: number;
  max_eta_m: number;
  max_speed_ms: number;
  cfl: number;
  wet_fraction: number;
  tracer_mass: number;
}

/**
 * RFC-4180 CSV cell escaping.
 */
export function escapeCsvCell(value: string | number | boolean | null | undefined): string {
  if (value === null || value === undefined) return '';
  if (typeof value === 'number') {
    return Number.isFinite(value) ? String(value) : '';
  }
  const str = String(value);
  if (str.includes(',') || str.includes('"') || str.includes('\n') || str.includes('\r')) {
    return `"${str.replace(/"/g, '""')}"`;
  }
  return str;
}

/**
 * Serialize a ScenarioConfig v1 input archive to JSON.
 */
export function buildScenarioJson(scenario: ScenarioConfig, pretty = true): string {
  return pretty ? JSON.stringify(scenario, null, 2) : JSON.stringify(scenario);
}

function isHistoryBuffer(
  source: TelemetryHistoryBuffer | ReadonlyArray<ScalarTelemetry> | ReadonlyArray<TelemetryCsvRow>,
): source is TelemetryHistoryBuffer {
  return !Array.isArray(source) && typeof source === 'object' && source !== null && 'step' in source;
}

function isTelemetryCsvRow(row: ScalarTelemetry | TelemetryCsvRow): row is TelemetryCsvRow {
  return 'time_s' in row;
}

/**
 * Build an RFC-4180 CSV string for the scalar telemetry time series.
 *
 * Columns:
 * `step,time_s,TE_J,KE_J,PE_J,volume_m3,enstrophy,okubo_weiss,max_eta_m,max_speed_ms,cfl,wet_fraction,tracer_mass`
 */
export function buildTelemetryCsv(
  source: TelemetryHistoryBuffer | ReadonlyArray<ScalarTelemetry> | ReadonlyArray<TelemetryCsvRow>,
): string {
  const lines: string[] = [TELEMETRY_CSV_COLUMNS.join(',')];

  if (isHistoryBuffer(source)) {
    const n = source.time.length;
    for (let i = 0; i < n; i++) {
      const wetFrac = Number.isFinite(source.wetPercent[i]) ? source.wetPercent[i] / 100 : 0;
      const cells = [
        source.step[i],
        source.time[i],
        source.totalEnergy[i],
        source.kineticEnergy[i],
        source.potentialEnergy[i],
        source.volume[i],
        source.enstrophy[i],
        source.okuboWeiss[i],
        source.maxAbsEta[i],
        source.maxSpeed[i],
        source.cfl[i],
        wetFrac,
        source.tracerMass[i],
      ];
      lines.push(cells.map(escapeCsvCell).join(','));
    }
    return lines.join('\n');
  }

  for (const row of source) {
    if (isTelemetryCsvRow(row)) {
      const cells = [
        row.step,
        row.time_s,
        row.TE_J,
        row.KE_J,
        row.PE_J,
        row.volume_m3,
        row.enstrophy,
        row.okubo_weiss,
        row.max_eta_m,
        row.max_speed_ms,
        row.cfl,
        row.wet_fraction,
        row.tracer_mass,
      ];
      lines.push(cells.map(escapeCsvCell).join(','));
    } else {
      const maxAbsEta = Math.max(Math.abs(row.maxEta), Math.abs(row.minEta));
      const cells = [
        row.step,
        row.time,
        row.totalEnergy,
        row.kineticEnergy,
        row.potentialEnergy,
        row.volume,
        row.enstrophy,
        row.okuboWeiss,
        maxAbsEta,
        row.maxSpeed,
        row.cfl,
        row.wetCellFraction,
        row.tracerMass,
      ];
      lines.push(cells.map(escapeCsvCell).join(','));
    }
  }

  return lines.join('\n');
}

export interface BuildFieldCsvParams {
  fieldKey: FieldKey | string;
  data: ArrayLike<number>;
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  step: number;
  timeSec: number;
  precision?: number;
}

/**
 * Build a 2D `(ny x nx)` row-major numeric grid CSV with a metadata comment header:
 * `# field=<key>, step=<step>, time_s=<t>, dx=<dx>, dy=<dy>, nx=<nx>, ny=<ny>`
 */
export function buildFieldCsv(params: BuildFieldCsvParams): string {
  const { fieldKey, data, nx, ny, dx, dy, step, timeSec, precision } = params;
  if (!Number.isInteger(nx) || !Number.isInteger(ny) || nx <= 0 || ny <= 0) {
    throw new Error(`Invalid grid dimensions for field CSV: nx=${nx}, ny=${ny}`);
  }
  const expected = nx * ny;
  if (data.length < expected) {
    throw new Error(
      `Field "${fieldKey}" buffer length (${data.length}) is smaller than nx*ny (${expected}).`,
    );
  }

  const lines: string[] = [
    `# field=${fieldKey}, step=${step}, time_s=${timeSec}, dx=${dx}, dy=${dy}, nx=${nx}, ny=${ny}`,
  ];

  const useFixed = typeof precision === 'number' && Number.isInteger(precision) && precision >= 0;

  for (let j = 0; j < ny; j++) {
    const row = new Array<string>(nx);
    const rowOffset = j * nx;
    for (let i = 0; i < nx; i++) {
      const val = data[rowOffset + i];
      if (!Number.isFinite(val)) {
        row[i] = 'NaN';
      } else if (useFixed) {
        row[i] = val.toFixed(precision);
      } else {
        row[i] = String(val);
      }
    }
    lines.push(row.join(','));
  }

  return lines.join('\n');
}

export interface BuildSnapshotJsonParams {
  scenario: ScenarioConfig;
  step: number;
  timeSec: number;
  telemetry: ScalarTelemetry | null;
  fields: Partial<Record<FieldKey, ArrayLike<number>>>;
  selectedFields?: FieldKey[];
  pretty?: boolean;
}

/**
 * Build a self-contained JSON archive bundling input ScenarioConfig, scalar telemetry,
 * and selected 2D row-major field arrays.
 */
export function buildSnapshotJson(params: BuildSnapshotJsonParams): string {
  const { scenario, step, timeSec, telemetry, fields, selectedFields, pretty = true } = params;
  const keys = selectedFields ?? (Object.keys(fields) as FieldKey[]);
  const serializedFields: Partial<Record<FieldKey, number[]>> = {};

  for (const key of keys) {
    const arr = fields[key];
    if (arr && arr.length > 0) {
      const out = new Array<number>(arr.length);
      for (let i = 0; i < arr.length; i++) {
        out[i] = Number(arr[i]);
      }
      serializedFields[key] = out;
    }
  }

  const payload = {
    schemaVersion: 'shel-snapshot/v1' as const,
    exportedAt: new Date().toISOString(),
    scenario,
    step,
    timeSec,
    telemetry,
    fields: serializedFields,
  };

  return pretty ? JSON.stringify(payload, null, 2) : JSON.stringify(payload);
}

/**
 * Trigger a client-side file download in browser environments.
 * Returns `true` if the download was initiated, `false` in headless/non-DOM environments.
 */
export function triggerBrowserDownload(
  filename: string,
  content: string,
  mimeType = 'text/plain;charset=utf-8',
): boolean {
  if (
    typeof document === 'undefined' ||
    typeof Blob === 'undefined' ||
    typeof URL === 'undefined' ||
    typeof URL.createObjectURL !== 'function'
  ) {
    return false;
  }

  try {
    const blob = new Blob([content], { type: mimeType });
    const url = URL.createObjectURL(blob);
    const anchor = document.createElement('a');
    anchor.href = url;
    anchor.download = filename;
    anchor.style.display = 'none';
    document.body.appendChild(anchor);
    anchor.click();
    document.body.removeChild(anchor);
    if (typeof URL.revokeObjectURL === 'function') {
      URL.revokeObjectURL(url);
    }
    return true;
  } catch {
    return false;
  }
}
