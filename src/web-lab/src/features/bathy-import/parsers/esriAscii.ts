/**
 * ESRI ASCII Grid (`.asc` / `.grd`) parser.
 *
 * Supports standard headers (`ncols`, `nrows`, `xllcorner`/`xllcenter`,
 * `yllcorner`/`yllcenter`, `cellsize` or `dx`/`dy`, `NODATA_value`) and flips
 * rows from ESRI's North-to-South order into SHEL's `j = 0` South -> `j = nrows - 1` North layout.
 */

import {
  type BathymetrySourceFormat,
  detectGeographicDegrees,
  detectSignConvention,
  isNodataValue,
  type ParsedBathymetryGrid,
} from './types';

export interface EsriAsciiParseOptions {
  sourceName?: string;
  sourceFormat?: BathymetrySourceFormat;
}

const HEADER_KEYS = new Set([
  'ncols',
  'nrows',
  'xllcorner',
  'xllcenter',
  'yllcorner',
  'yllcenter',
  'cellsize',
  'dx',
  'dy',
  'nodata_value',
]);

export function parseEsriAscii(
  text: string,
  options: EsriAsciiParseOptions = {}
): ParsedBathymetryGrid {
  const lines = text.replace(/\r\n?/g, '\n').split('\n');
  const headers = new Map<string, number>();

  let dataStartLine = 0;
  for (let lineIdx = 0; lineIdx < lines.length; lineIdx++) {
    const raw = lines[lineIdx].trim();
    if (!raw || raw.startsWith('#') || raw.startsWith('//')) {
      dataStartLine = lineIdx + 1;
      continue;
    }

    const match = raw.match(/^([A-Za-z_]+)\s*[:=]?\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)$/);
    if (match && HEADER_KEYS.has(match[1].toLowerCase())) {
      headers.set(match[1].toLowerCase(), Number.parseFloat(match[2]));
      dataStartLine = lineIdx + 1;
      continue;
    }

    // First non-header, non-comment line starts the raster payload
    dataStartLine = lineIdx;
    break;
  }

  const ncols = Math.round(headers.get('ncols') ?? Number.NaN);
  const nrows = Math.round(headers.get('nrows') ?? Number.NaN);
  if (!Number.isFinite(ncols) || !Number.isFinite(nrows) || ncols < 1 || nrows < 1) {
    throw new Error('ESRI ASCII header must define positive integer ncols and nrows.');
  }

  const cellsize = headers.get('cellsize') ?? null;
  const cellsizeX = headers.get('dx') ?? cellsize;
  const cellsizeY = headers.get('dy') ?? cellsize;

  let xllcorner: number | null = headers.get('xllcorner') ?? null;
  if (xllcorner === null && headers.has('xllcenter')) {
    const xllcenter = headers.get('xllcenter')!;
    xllcorner = cellsizeX !== null ? xllcenter - 0.5 * cellsizeX : xllcenter;
  }

  let yllcorner: number | null = headers.get('yllcorner') ?? null;
  if (yllcorner === null && headers.has('yllcenter')) {
    const yllcenter = headers.get('yllcenter')!;
    yllcorner = cellsizeY !== null ? yllcenter - 0.5 * cellsizeY : yllcenter;
  }

  const nodata = headers.has('nodata_value') ? headers.get('nodata_value')! : -9999;

  const expectedCount = ncols * nrows;
  const values = new Float64Array(expectedCount);
  values.fill(Number.NaN);

  let readCount = 0;
  for (let lineIdx = dataStartLine; lineIdx < lines.length && readCount < expectedCount; lineIdx++) {
    const raw = lines[lineIdx].trim();
    if (!raw || raw.startsWith('#') || raw.startsWith('//')) continue;

    const tokens = raw.split(/[\s,;]+/);
    for (let t = 0; t < tokens.length && readCount < expectedCount; t++) {
      const tok = tokens[t];
      if (!tok) continue;
      const v = Number.parseFloat(tok);
      const esriRow = Math.floor(readCount / ncols);
      const col = readCount % ncols;
      // Flip North-to-South ESRI row order into SHEL's j=0 South -> j=nrows-1 North
      const shelJ = nrows - 1 - esriRow;
      values[shelJ * ncols + col] = isNodataValue(v, nodata) ? Number.NaN : v;
      readCount++;
    }
  }

  if (readCount < expectedCount) {
    throw new Error(
      `ESRI ASCII grid truncated: expected ${expectedCount} values (${ncols}x${nrows}), found ${readCount}.`
    );
  }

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
    sourceFormat: options.sourceFormat ?? 'esri_asc',
    sourceName: options.sourceName ?? 'uploaded.asc',
    detectedConvention: detectSignConvention(values),
  };
}
