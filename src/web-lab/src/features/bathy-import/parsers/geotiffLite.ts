/**
 * Lightweight, zero-dependency pure-TypeScript GeoTIFF (`.tif` / `.tiff`) IFD parser.
 *
 * Supports:
 * - Little-endian (`II`) and big-endian (`MM`) Classic TIFF (magic 42)
 * - Uncompressed (1) and PackBits (32773) compression
 * - Strip-based and tiled rasters
 * - Single-band (or band 0 of multi-band) `Float32`, `Float64`, `Int16`, `UInt16`, `UInt8`, `Int8`, `Int32`, `UInt32`
 * - GeoTIFF metadata tags: `ModelPixelScaleTag` (33550), `ModelTiepointTag` (33922),
 *   `ModelTransformationTag` (34264), and `GDAL_NODATA` (42113)
 * - Automatic North-to-South row flip into SHEL's `j = 0` South -> `j = nrows - 1` North layout
 */

import {
  detectGeographicDegrees,
  detectSignConvention,
  isNodataValue,
  type ParsedBathymetryGrid,
} from './types';

export interface GeoTiffParseOptions {
  sourceName?: string;
}

const TIFF_TAG = {
  IMAGE_WIDTH: 256,
  IMAGE_LENGTH: 257,
  BITS_PER_SAMPLE: 258,
  COMPRESSION: 259,
  STRIP_OFFSETS: 273,
  SAMPLES_PER_PIXEL: 277,
  ROWS_PER_STRIP: 278,
  STRIP_BYTE_COUNTS: 279,
  PLANAR_CONFIGURATION: 284,
  TILE_WIDTH: 322,
  TILE_LENGTH: 323,
  TILE_OFFSETS: 324,
  TILE_BYTE_COUNTS: 325,
  SAMPLE_FORMAT: 339,
  MODEL_PIXEL_SCALE: 33550,
  MODEL_TIEPOINT: 33922,
  MODEL_TRANSFORMATION: 34264,
  GDAL_NODATA: 42113,
} as const;

const TYPE_SIZES: Record<number, number> = {
  1: 1, // BYTE
  2: 1, // ASCII
  3: 2, // SHORT
  4: 4, // LONG
  5: 8, // RATIONAL
  6: 1, // SBYTE
  7: 1, // UNDEFINED
  8: 2, // SSHORT
  9: 4, // SLONG
  10: 8, // SRATIONAL
  11: 4, // FLOAT
  12: 8, // DOUBLE
};

interface IfdEntry {
  tag: number;
  type: number;
  count: number;
  rawValues: number[];
  asciiValue?: string;
}

function readEntryValues(
  view: DataView,
  type: number,
  count: number,
  valueOffsetPos: number,
  littleEndian: boolean
): { rawValues: number[]; asciiValue?: string } {
  const elemSize = TYPE_SIZES[type];
  if (!elemSize) return { rawValues: [] };

  const totalBytes = elemSize * count;
  const dataOffset =
    totalBytes <= 4 ? valueOffsetPos : view.getUint32(valueOffsetPos, littleEndian);

  if (dataOffset + totalBytes > view.byteLength) {
    throw new Error('GeoTIFF tag payload extends past end of file.');
  }

  if (type === 2) {
    let str = '';
    for (let i = 0; i < count; i++) {
      const code = view.getUint8(dataOffset + i);
      if (code === 0) break;
      str += String.fromCharCode(code);
    }
    return { rawValues: [], asciiValue: str.trim() };
  }

  const values: number[] = new Array(count);
  for (let i = 0; i < count; i++) {
    const pos = dataOffset + i * elemSize;
    switch (type) {
      case 1: // BYTE
      case 7: // UNDEFINED
        values[i] = view.getUint8(pos);
        break;
      case 6: // SBYTE
        values[i] = view.getInt8(pos);
        break;
      case 3: // SHORT
        values[i] = view.getUint16(pos, littleEndian);
        break;
      case 8: // SSHORT
        values[i] = view.getInt16(pos, littleEndian);
        break;
      case 4: // LONG
        values[i] = view.getUint32(pos, littleEndian);
        break;
      case 9: // SLONG
        values[i] = view.getInt32(pos, littleEndian);
        break;
      case 5: {
        // RATIONAL
        const num = view.getUint32(pos, littleEndian);
        const den = view.getUint32(pos + 4, littleEndian);
        values[i] = den !== 0 ? num / den : 0;
        break;
      }
      case 10: {
        // SRATIONAL
        const num = view.getInt32(pos, littleEndian);
        const den = view.getInt32(pos + 4, littleEndian);
        values[i] = den !== 0 ? num / den : 0;
        break;
      }
      case 11: // FLOAT
        values[i] = view.getFloat32(pos, littleEndian);
        break;
      case 12: // DOUBLE
        values[i] = view.getFloat64(pos, littleEndian);
        break;
      default:
        values[i] = 0;
    }
  }

  return { rawValues: values };
}

/**
 * Decode TIFF PackBits (compression = 32773) byte stream.
 */
export function decodePackBits(src: Uint8Array, expectedBytes: number): Uint8Array {
  const out = new Uint8Array(expectedBytes);
  let srcIdx = 0;
  let dstIdx = 0;

  while (srcIdx < src.length && dstIdx < expectedBytes) {
    const header = src[srcIdx++];
    const n = header > 127 ? header - 256 : header;
    if (n >= 0) {
      const count = n + 1;
      for (let k = 0; k < count && srcIdx < src.length && dstIdx < expectedBytes; k++) {
        out[dstIdx++] = src[srcIdx++];
      }
    } else if (n >= -127) {
      const count = 1 - n;
      if (srcIdx >= src.length) break;
      const val = src[srcIdx++];
      for (let k = 0; k < count && dstIdx < expectedBytes; k++) {
        out[dstIdx++] = val;
      }
    }
    // n === -128 is a no-op
  }

  return out;
}

function readSample(
  view: DataView,
  byteOffset: number,
  bitsPerSample: number,
  sampleFormat: number,
  littleEndian: boolean
): number {
  if (bitsPerSample === 32 && sampleFormat === 3) {
    return view.getFloat32(byteOffset, littleEndian);
  }
  if (bitsPerSample === 64 && sampleFormat === 3) {
    return view.getFloat64(byteOffset, littleEndian);
  }
  if (bitsPerSample === 16 && sampleFormat === 2) {
    return view.getInt16(byteOffset, littleEndian);
  }
  if (bitsPerSample === 16 && sampleFormat === 1) {
    return view.getUint16(byteOffset, littleEndian);
  }
  if (bitsPerSample === 8 && sampleFormat === 1) {
    return view.getUint8(byteOffset);
  }
  if (bitsPerSample === 8 && sampleFormat === 2) {
    return view.getInt8(byteOffset);
  }
  if (bitsPerSample === 32 && sampleFormat === 2) {
    return view.getInt32(byteOffset, littleEndian);
  }
  if (bitsPerSample === 32 && sampleFormat === 1) {
    return view.getUint32(byteOffset, littleEndian);
  }
  throw new Error(
    `Unsupported GeoTIFF sample format (BitsPerSample=${bitsPerSample}, SampleFormat=${sampleFormat}).`
  );
}

function extractChunkBytes(
  bytes: Uint8Array,
  offset: number,
  byteCount: number,
  compression: number,
  expectedUncompressedBytes: number
): Uint8Array {
  if (offset + byteCount > bytes.byteLength) {
    throw new Error('GeoTIFF raster chunk extends past end of file.');
  }
  const slice = bytes.subarray(offset, offset + byteCount);
  if (compression === 1) {
    return slice;
  }
  if (compression === 32773) {
    return decodePackBits(slice, expectedUncompressedBytes);
  }
  throw new Error(
    `Unsupported GeoTIFF compression (${compression}). Export as Uncompressed or PackBits GeoTIFF, or ESRI ASCII (.asc).`
  );
}

export function parseGeoTiffLite(
  buffer: ArrayBuffer,
  options: GeoTiffParseOptions = {}
): ParsedBathymetryGrid {
  if (buffer.byteLength < 8) {
    throw new Error('File is too small to be a valid TIFF/GeoTIFF.');
  }

  const view = new DataView(buffer);
  const bytes = new Uint8Array(buffer);

  const b0 = view.getUint8(0);
  const b1 = view.getUint8(1);
  let littleEndian: boolean;
  if (b0 === 0x49 && b1 === 0x49) {
    littleEndian = true; // 'II'
  } else if (b0 === 0x4d && b1 === 0x4d) {
    littleEndian = false; // 'MM'
  } else {
    throw new Error('Invalid TIFF byte-order header (expected "II" or "MM").');
  }

  const magic = view.getUint16(2, littleEndian);
  if (magic === 43) {
    throw new Error('BigTIFF (magic 43) is not supported by geotiffLite; export as Classic GeoTIFF or ESRI ASCII (.asc).');
  }
  if (magic !== 42) {
    throw new Error(`Invalid TIFF magic number (${magic}, expected 42).`);
  }

  const firstIfdOffset = view.getUint32(4, littleEndian);
  if (firstIfdOffset + 2 > buffer.byteLength) {
    throw new Error('Invalid GeoTIFF IFD offset.');
  }

  const entryCount = view.getUint16(firstIfdOffset, littleEndian);
  const tags = new Map<number, IfdEntry>();

  for (let idx = 0; idx < entryCount; idx++) {
    const entryOffset = firstIfdOffset + 2 + idx * 12;
    if (entryOffset + 12 > buffer.byteLength) {
      throw new Error('GeoTIFF IFD entry extends past end of file.');
    }
    const tag = view.getUint16(entryOffset, littleEndian);
    const type = view.getUint16(entryOffset + 2, littleEndian);
    const count = view.getUint32(entryOffset + 4, littleEndian);
    const parsed = readEntryValues(view, type, count, entryOffset + 8, littleEndian);
    tags.set(tag, {
      tag,
      type,
      count,
      rawValues: parsed.rawValues,
      asciiValue: parsed.asciiValue,
    });
  }

  const ncols = tags.get(TIFF_TAG.IMAGE_WIDTH)?.rawValues[0] ?? 0;
  const nrows = tags.get(TIFF_TAG.IMAGE_LENGTH)?.rawValues[0] ?? 0;
  if (ncols < 1 || nrows < 1) {
    throw new Error('GeoTIFF missing valid ImageWidth (256) / ImageLength (257) tags.');
  }

  const bitsPerSample = tags.get(TIFF_TAG.BITS_PER_SAMPLE)?.rawValues[0] ?? 8;
  const sampleFormat = tags.get(TIFF_TAG.SAMPLE_FORMAT)?.rawValues[0] ?? 1;
  const compression = tags.get(TIFF_TAG.COMPRESSION)?.rawValues[0] ?? 1;
  const samplesPerPixel = tags.get(TIFF_TAG.SAMPLES_PER_PIXEL)?.rawValues[0] ?? 1;
  const planarConfig = tags.get(TIFF_TAG.PLANAR_CONFIGURATION)?.rawValues[0] ?? 1;
  const bytesPerSample = bitsPerSample / 8;

  if (![8, 16, 32, 64].includes(bitsPerSample)) {
    throw new Error(`Unsupported GeoTIFF BitsPerSample=${bitsPerSample}.`);
  }

  const pixelStrideBytes =
    planarConfig === 2 ? bytesPerSample : bytesPerSample * samplesPerPixel;

  const nodataEntry = tags.get(TIFF_TAG.GDAL_NODATA);
  let nodata: number | null = null;
  if (nodataEntry?.asciiValue) {
    const parsedNodata = Number.parseFloat(nodataEntry.asciiValue);
    if (Number.isFinite(parsedNodata)) {
      nodata = parsedNodata;
    }
  }

  const values = new Float64Array(ncols * nrows);
  values.fill(Number.NaN);

  const stripOffsets = tags.get(TIFF_TAG.STRIP_OFFSETS)?.rawValues;
  const tileOffsets = tags.get(TIFF_TAG.TILE_OFFSETS)?.rawValues;

  if (stripOffsets && stripOffsets.length > 0) {
    const rowsPerStrip = tags.get(TIFF_TAG.ROWS_PER_STRIP)?.rawValues[0] ?? nrows;
    const stripByteCounts = tags.get(TIFF_TAG.STRIP_BYTE_COUNTS)?.rawValues ?? [];

    for (let s = 0; s < stripOffsets.length; s++) {
      const startRow = s * rowsPerStrip;
      if (startRow >= nrows) break;
      const stripRows = Math.min(rowsPerStrip, nrows - startRow);
      const expectedBytes = stripRows * ncols * pixelStrideBytes;
      const rawCount = stripByteCounts[s] ?? expectedBytes;
      const chunk = extractChunkBytes(bytes, stripOffsets[s], rawCount, compression, expectedBytes);
      const chunkView = new DataView(chunk.buffer, chunk.byteOffset, chunk.byteLength);

      for (let r = 0; r < stripRows; r++) {
        const imgRow = startRow + r;
        const shelJ = nrows - 1 - imgRow;
        const dstRowOffset = shelJ * ncols;
        const srcRowOffset = r * ncols * pixelStrideBytes;
        for (let c = 0; c < ncols; c++) {
          const bytePos = srcRowOffset + c * pixelStrideBytes;
          if (bytePos + bytesPerSample > chunkView.byteLength) continue;
          const v = readSample(chunkView, bytePos, bitsPerSample, sampleFormat, littleEndian);
          values[dstRowOffset + c] = isNodataValue(v, nodata) ? Number.NaN : v;
        }
      }
    }
  } else if (tileOffsets && tileOffsets.length > 0) {
    const tileW = tags.get(TIFF_TAG.TILE_WIDTH)?.rawValues[0] ?? ncols;
    const tileH = tags.get(TIFF_TAG.TILE_LENGTH)?.rawValues[0] ?? nrows;
    const tileByteCounts = tags.get(TIFF_TAG.TILE_BYTE_COUNTS)?.rawValues ?? [];
    const tilesAcross = Math.ceil(ncols / tileW);
    const tilesDown = Math.ceil(nrows / tileH);

    for (let ty = 0; ty < tilesDown; ty++) {
      for (let tx = 0; tx < tilesAcross; tx++) {
        const tileIdx = ty * tilesAcross + tx;
        if (tileIdx >= tileOffsets.length) break;
        const expectedBytes = tileW * tileH * pixelStrideBytes;
        const rawCount = tileByteCounts[tileIdx] ?? expectedBytes;
        const chunk = extractChunkBytes(
          bytes,
          tileOffsets[tileIdx],
          rawCount,
          compression,
          expectedBytes
        );
        const chunkView = new DataView(chunk.buffer, chunk.byteOffset, chunk.byteLength);

        for (let r = 0; r < tileH; r++) {
          const imgRow = ty * tileH + r;
          if (imgRow >= nrows) break;
          const shelJ = nrows - 1 - imgRow;
          const dstRowOffset = shelJ * ncols;
          const srcRowOffset = r * tileW * pixelStrideBytes;
          for (let c = 0; c < tileW; c++) {
            const imgCol = tx * tileW + c;
            if (imgCol >= ncols) break;
            const bytePos = srcRowOffset + c * pixelStrideBytes;
            if (bytePos + bytesPerSample > chunkView.byteLength) continue;
            const v = readSample(chunkView, bytePos, bitsPerSample, sampleFormat, littleEndian);
            values[dstRowOffset + imgCol] = isNodataValue(v, nodata) ? Number.NaN : v;
          }
        }
      }
    }
  } else {
    throw new Error('GeoTIFF contains neither StripOffsets (273) nor TileOffsets (324).');
  }

  // Extract georeferencing metadata
  let cellsizeX: number | null = null;
  let cellsizeY: number | null = null;
  let xllcorner: number | null = null;
  let yllcorner: number | null = null;

  const pixelScale = tags.get(TIFF_TAG.MODEL_PIXEL_SCALE)?.rawValues;
  const tiepoints = tags.get(TIFF_TAG.MODEL_TIEPOINT)?.rawValues;
  const modelTransform = tags.get(TIFF_TAG.MODEL_TRANSFORMATION)?.rawValues;

  if (pixelScale && pixelScale.length >= 2 && pixelScale[0] > 0 && pixelScale[1] > 0) {
    cellsizeX = pixelScale[0];
    cellsizeY = pixelScale[1];
    if (tiepoints && tiepoints.length >= 6) {
      const ti = tiepoints[0];
      const tj = tiepoints[1];
      const tx = tiepoints[3];
      const ty = tiepoints[4];
      const xOrigin = tx - ti * cellsizeX;
      const yTop = ty + tj * cellsizeY;
      xllcorner = xOrigin;
      yllcorner = yTop - nrows * cellsizeY;
    }
  } else if (modelTransform && modelTransform.length >= 16) {
    const sx = Math.abs(modelTransform[0]);
    const sy = Math.abs(modelTransform[5]);
    if (sx > 0 && sy > 0) {
      cellsizeX = sx;
      cellsizeY = sy;
      const xOrigin = modelTransform[3];
      const yOrigin = modelTransform[7];
      xllcorner = xOrigin;
      yllcorner = modelTransform[5] < 0 ? yOrigin - nrows * sy : yOrigin;
    }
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
    sourceFormat: 'geotiff',
    sourceName: options.sourceName ?? 'uploaded.tif',
    detectedConvention: detectSignConvention(values),
  };
}
