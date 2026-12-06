export { parseCsvBathymetry, type CsvMatrixParseOptions } from './csvMatrix';
export { parseEsriAscii, type EsriAsciiParseOptions } from './esriAscii';
export { decodePackBits, parseGeoTiffLite, type GeoTiffParseOptions } from './geotiffLite';
export {
  decodeHeightmapImageFile,
  heightmapRgbaToGrid,
  parseImageHeightmapFile,
  type DecodedHeightmapBuffer,
  type ImageHeightmapOptions,
} from './imageHeightmap';
export {
  detectGeographicDegrees,
  detectSignConvention,
  isNodataValue,
  type BathymetrySignConvention,
  type BathymetrySourceFormat,
  type ParsedBathymetryGrid,
} from './types';

import { parseCsvBathymetry } from './csvMatrix';
import { parseEsriAscii } from './esriAscii';
import { parseGeoTiffLite } from './geotiffLite';
import {
  decodeHeightmapImageFile,
  heightmapRgbaToGrid,
  type DecodedHeightmapBuffer,
} from './imageHeightmap';
import type { ParsedBathymetryGrid } from './types';

export interface ParsedFileResult {
  grid: ParsedBathymetryGrid;
  /** Present when the source was a heightmap image so min/max depth can be remapped interactively. */
  heightmapBuffer?: DecodedHeightmapBuffer;
}

export async function parseBathymetryFile(
  file: File,
  heightmapRange: { minDepthM: number; maxDepthM: number; invertLuminance?: boolean } = {
    minDepthM: -10,
    maxDepthM: 200,
  }
): Promise<ParsedFileResult> {
  const lower = file.name.toLowerCase();

  if (lower.endsWith('.asc') || lower.endsWith('.grd')) {
    const text = await file.text();
    return { grid: parseEsriAscii(text, { sourceName: file.name }) };
  }

  if (lower.endsWith('.tif') || lower.endsWith('.tiff')) {
    const buffer = await file.arrayBuffer();
    return { grid: parseGeoTiffLite(buffer, { sourceName: file.name }) };
  }

  if (
    lower.endsWith('.png') ||
    lower.endsWith('.jpg') ||
    lower.endsWith('.jpeg') ||
    lower.endsWith('.webp')
  ) {
    const heightmapBuffer = await decodeHeightmapImageFile(file);
    const grid = heightmapRgbaToGrid(
      heightmapBuffer.rgba,
      heightmapBuffer.width,
      heightmapBuffer.height,
      {
        minDepthM: heightmapRange.minDepthM,
        maxDepthM: heightmapRange.maxDepthM,
        invertLuminance: heightmapRange.invertLuminance,
        sourceName: file.name,
      }
    );
    return { grid, heightmapBuffer };
  }

  if (lower.endsWith('.csv') || lower.endsWith('.xyz') || lower.endsWith('.txt')) {
    const text = await file.text();
    // Auto-detect ESRI ASCII content even when saved with a .txt extension
    if (/^\s*ncols\s+\d+/im.test(text) && /^\s*nrows\s+\d+/im.test(text)) {
      return { grid: parseEsriAscii(text, { sourceName: file.name }) };
    }
    return {
      grid: parseCsvBathymetry(text, {
        sourceName: file.name,
        mode: lower.endsWith('.xyz') ? 'xyz' : 'auto',
      }),
    };
  }

  throw new Error(
    `Unsupported bathymetry file extension for "${file.name}". Supported: .asc, .grd, .csv, .xyz, .txt, .tif, .tiff, .png, .jpg, .webp.`
  );
}
