/**
 * CSV / Whitespace Depth Matrix & Gridded XYZ Table parser (`.csv`, `.xyz`, `.txt`).
 *
 * Automatically distinguishes between:
 *  1. Gridded 3-column `(x, y, z)` tables (with or without headers like `lon,lat,depth`)
 *  2. Dense `ny x nx` depth matrices (comma, semicolon, tab, or whitespace delimited)
 *
 * Normalizes output into SHEL's `j = 0` South -> `j = nrows - 1` North layout.
 */

import {
  detectGeographicDegrees,
  detectSignConvention,
  isNodataValue,
  type ParsedBathymetryGrid,
} from './types';

export interface CsvMatrixParseOptions {
  sourceName?: string;
  mode?: 'auto' | 'matrix' | 'xyz';
  /** For dense matrices, whether row 0 in the file is North (default true). */
  northUp?: boolean;
  nodata?: number | null;
}

const XYZ_HEADER_REGEX = /\b(x|lon|longitude|easting)\b.*\b(y|lat|latitude|northing)\b/i;

function splitDelimitedRow(line: string): string[] {
  // Prefer explicit comma/semicolon/tab if present, otherwise whitespace
  if (line.includes(',')) {
    return line.split(',').map((s) => s.trim()).filter((s) => s.length > 0);
  }
  if (line.includes(';')) {
    return line.split(';').map((s) => s.trim()).filter((s) => s.length > 0);
  }
  if (line.includes('\t')) {
    return line.split('\t').map((s) => s.trim()).filter((s) => s.length > 0);
  }
  return line.trim().split(/\s+/).filter((s) => s.length > 0);
}

function parseCellToken(token: string): number {
  const lower = token.toLowerCase();
  if (lower === 'nan' || lower === 'na' || lower === 'null' || lower === 'nodata' || lower === '-') {
    return Number.NaN;
  }
  const num = Number(token);
  return Number.isFinite(num) ? num : Number.NaN;
}

function isRowNumeric(tokens: string[]): boolean {
  if (tokens.length === 0) return false;
  let numericCount = 0;
  for (const tok of tokens) {
    const lower = tok.toLowerCase();
    if (lower === 'nan' || lower === 'na' || lower === 'null' || lower === 'nodata') {
      numericCount++;
      continue;
    }
    if (Number.isFinite(Number(tok))) {
      numericCount++;
    }
  }
  return numericCount === tokens.length;
}

function quantizeCoord(v: number): number {
  return Math.round(v * 1e7) / 1e7;
}

function tryBuildXyzGrid(
  rows: number[][],
  explicitXyzHeader: boolean,
  options: CsvMatrixParseOptions
): ParsedBathymetryGrid | null {
  if (rows.length < 4) return null;
  if (!rows.every((r) => r.length === 3)) return null;

  const uniqueXSet = new Set<number>();
  const uniqueYSet = new Set<number>();
  const pairSet = new Set<string>();

  for (const r of rows) {
    if (!Number.isFinite(r[0]) || !Number.isFinite(r[1])) return null;
    const qx = quantizeCoord(r[0]);
    const qy = quantizeCoord(r[1]);
    uniqueXSet.add(qx);
    uniqueYSet.add(qy);
    pairSet.add(`${qx}|${qy}`);
  }

  const uniqueX = Array.from(uniqueXSet).sort((a, b) => a - b);
  const uniqueY = Array.from(uniqueYSet).sort((a, b) => a - b);
  const ncols = uniqueX.length;
  const nrows = uniqueY.length;

  if (ncols < 2 || nrows < 2) return null;
  const gridSize = ncols * nrows;

  if (!explicitXyzHeader) {
    // Reject N x 3 dense matrices where columns 0 and 1 are not gridded (x, y) coordinates
    const allPairsUnique = pairSet.size === rows.length;
    const density = rows.length / gridSize;
    if (!allPairsUnique || density < 0.5 || rows.length <= Math.max(ncols, nrows)) {
      return null;
    }
  }

  const xIndex = new Map<number, number>();
  uniqueX.forEach((x, idx) => xIndex.set(x, idx));
  const yIndex = new Map<number, number>();
  // uniqueY is sorted ascending -> j=0 is minY (South), j=nrows-1 is maxY (North)
  uniqueY.forEach((y, idx) => yIndex.set(y, idx));

  const nodata = options.nodata ?? null;
  const values = new Float64Array(gridSize);
  values.fill(Number.NaN);

  for (const r of rows) {
    const i = xIndex.get(quantizeCoord(r[0]));
    const j = yIndex.get(quantizeCoord(r[1]));
    if (i === undefined || j === undefined) continue;
    values[j * ncols + i] = isNodataValue(r[2], nodata) ? Number.NaN : r[2];
  }

  const cellsizeX = (uniqueX[ncols - 1] - uniqueX[0]) / (ncols - 1);
  const cellsizeY = (uniqueY[nrows - 1] - uniqueY[0]) / (nrows - 1);
  const xllcorner = uniqueX[0] - 0.5 * cellsizeX;
  const yllcorner = uniqueY[0] - 0.5 * cellsizeY;

  const isGeographicDegrees = detectGeographicDegrees(
    xllcorner,
    yllcorner,
    cellsizeX,
    cellsizeY,
    ncols,
    nrows
  );

  return {
    ncols,
    nrows,
    values,
    nodata,
    xllcorner,
    yllcorner,
    cellsizeX,
    cellsizeY,
    isGeographicDegrees,
    sourceFormat: 'csv',
    sourceName: options.sourceName ?? 'uploaded.xyz',
    detectedConvention: detectSignConvention(values),
  };
}

export function parseCsvBathymetry(
  text: string,
  options: CsvMatrixParseOptions = {}
): ParsedBathymetryGrid {
  const mode = options.mode ?? 'auto';
  const northUp = options.northUp ?? true;
  const nodata = options.nodata ?? null;

  const rawLines = text
    .replace(/\r\n?/g, '\n')
    .split('\n')
    .map((line) => line.trim())
    .filter((line) => line.length > 0 && !line.startsWith('#') && !line.startsWith('//'));

  if (rawLines.length === 0) {
    throw new Error('CSV/XYZ bathymetry input is empty.');
  }

  let headerLine: string | null = null;
  let startIdx = 0;
  const firstTokens = splitDelimitedRow(rawLines[0]);
  if (!isRowNumeric(firstTokens)) {
    headerLine = rawLines[0];
    startIdx = 1;
  }

  const numericRows: number[][] = [];
  for (let idx = startIdx; idx < rawLines.length; idx++) {
    const tokens = splitDelimitedRow(rawLines[idx]);
    if (tokens.length === 0) continue;
    numericRows.push(tokens.map(parseCellToken));
  }

  if (numericRows.length === 0) {
    throw new Error('CSV/XYZ bathymetry input contains no numeric data rows.');
  }

  const explicitXyzHeader = headerLine !== null && XYZ_HEADER_REGEX.test(headerLine);

  if (mode === 'xyz' || (mode === 'auto' && numericRows[0].length === 3)) {
    const xyzGrid = tryBuildXyzGrid(numericRows, mode === 'xyz' || explicitXyzHeader, options);
    if (xyzGrid) return xyzGrid;
    if (mode === 'xyz') {
      throw new Error('Input could not be parsed as a gridded 3-column (x, y, z) table.');
    }
  }

  // Dense ny x nx depth matrix
  const nrows = numericRows.length;
  const ncols = numericRows[0].length;
  if (ncols < 1) {
    throw new Error('CSV matrix must contain at least 1 column.');
  }

  for (let r = 1; r < nrows; r++) {
    if (numericRows[r].length !== ncols) {
      throw new Error(
        `Inconsistent CSV matrix column count on data row ${r + 1}: expected ${ncols}, got ${numericRows[r].length}.`
      );
    }
  }

  const values = new Float64Array(ncols * nrows);
  for (let r = 0; r < nrows; r++) {
    const shelJ = northUp ? nrows - 1 - r : r;
    const row = numericRows[r];
    for (let c = 0; c < ncols; c++) {
      const v = row[c];
      values[shelJ * ncols + c] = isNodataValue(v, nodata) ? Number.NaN : v;
    }
  }

  return {
    ncols,
    nrows,
    values,
    nodata,
    xllcorner: null,
    yllcorner: null,
    cellsizeX: null,
    cellsizeY: null,
    isGeographicDegrees: false,
    sourceFormat: 'csv',
    sourceName: options.sourceName ?? 'uploaded.csv',
    detectedConvention: detectSignConvention(values),
  };
}
