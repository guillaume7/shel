/**
 * Shared types and helpers for client-side real-world bathymetry parsers.
 *
 * All parsers normalize grids into SHEL's canonical row-major layout:
 *   index = j * ncols + i
 *   i = 0 (West)  -> ncols - 1 (East)
 *   j = 0 (South) -> nrows - 1 (North)
 * Missing/NODATA cells are represented as `NaN` in `values`.
 */

import type { ImportedBathymetryMeta } from '../../../contracts';

export type BathymetrySourceFormat = ImportedBathymetryMeta['format'];

export type BathymetrySignConvention = 'depth_positive_down' | 'elevation_positive_up';

export interface ParsedBathymetryGrid {
  ncols: number;
  nrows: number;
  /** Row-major (nrows, ncols) with j=0 South -> j=nrows-1 North. NaN indicates NODATA. */
  values: Float64Array;
  nodata: number | null;
  xllcorner: number | null;
  yllcorner: number | null;
  cellsizeX: number | null;
  cellsizeY: number | null;
  isGeographicDegrees: boolean;
  sourceFormat: BathymetrySourceFormat;
  sourceName: string;
  detectedConvention: BathymetrySignConvention;
}

/**
 * Automatically infer whether a bathymetry/topography grid encodes ocean depth
 * positive downward (`d > 0` water, SHEL convention) or topographic elevation
 * positive upward (`z < 0` water, GEBCO/SRTM convention).
 */
export function detectSignConvention(values: Float64Array): BathymetrySignConvention {
  let negCount = 0;
  let posCount = 0;
  let sumNeg = 0;
  let sumPos = 0;
  let minVal = Infinity;
  let maxVal = -Infinity;

  for (let k = 0; k < values.length; k++) {
    const v = values[k];
    if (!Number.isFinite(v)) continue;
    if (v < minVal) minVal = v;
    if (v > maxVal) maxVal = v;
    if (v < 0) {
      negCount++;
      sumNeg += -v;
    } else if (v > 0) {
      posCount++;
      sumPos += v;
    }
  }

  if (negCount === 0 && posCount === 0) return 'depth_positive_down';
  if (negCount === 0) return 'depth_positive_down';
  if (posCount === 0) return 'elevation_positive_up';

  const absMin = Math.abs(minVal);
  if (sumPos > sumNeg * 1.5 && maxVal > absMin * 1.5) {
    return 'depth_positive_down';
  }
  if (sumNeg > sumPos * 1.5 && absMin > maxVal * 1.5) {
    return 'elevation_positive_up';
  }

  return negCount > posCount ? 'elevation_positive_up' : 'depth_positive_down';
}

/**
 * Infer whether grid origin and cell spacing are in geographic degrees (lon/lat)
 * rather than projected meters.
 */
export function detectGeographicDegrees(
  xllcorner: number | null,
  yllcorner: number | null,
  cellsizeX: number | null,
  cellsizeY: number | null,
  ncols: number,
  nrows: number
): boolean {
  if (
    xllcorner === null ||
    yllcorner === null ||
    cellsizeX === null ||
    cellsizeY === null ||
    !Number.isFinite(xllcorner) ||
    !Number.isFinite(yllcorner) ||
    !Number.isFinite(cellsizeX) ||
    !Number.isFinite(cellsizeY)
  ) {
    return false;
  }

  if (cellsizeX <= 0 || cellsizeY <= 0 || cellsizeX > 5 || cellsizeY > 5) {
    return false;
  }

  const xMax = xllcorner + cellsizeX * ncols;
  const yMax = yllcorner + cellsizeY * nrows;
  const inGeoRange =
    xllcorner >= -180.5 && xMax <= 360.5 && yllcorner >= -90.5 && yMax <= 90.5;
  if (!inGeoRange) return false;

  // Origin (0, 0) with coarse >= 0.5 spacing is typically a synthetic metric test grid
  if (xllcorner === 0 && yllcorner === 0 && cellsizeX >= 0.5 && cellsizeY >= 0.5) {
    return false;
  }

  return true;
}

/**
 * Helper to check if a value matches a declared NODATA sentinel within float tolerance.
 */
export function isNodataValue(val: number, nodata: number | null): boolean {
  if (!Number.isFinite(val)) return true;
  if (nodata === null || !Number.isFinite(nodata)) return false;
  const tol = 1e-6 * Math.max(1, Math.abs(nodata));
  return Math.abs(val - nodata) <= tol;
}
