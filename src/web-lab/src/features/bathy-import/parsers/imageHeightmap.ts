/**
 * Grayscale Heightmap Image parser (`.png`, `.jpg`, `.webp`).
 *
 * Maps pixel luminance (`0..255`) linearly between `minDepthM` and `maxDepthM`,
 * flipping image rows from top-down (North) into SHEL's bottom-up (`j = 0` South) layout.
 * Exports a pure-TypeScript RGBA luminance mapper for deterministic unit testing.
 */

import { detectSignConvention, type ParsedBathymetryGrid } from './types';

export interface ImageHeightmapOptions {
  minDepthM: number;
  maxDepthM: number;
  sourceName?: string;
  /** When true, dark pixels map to maxDepthM and bright pixels to minDepthM (useful when land=white, deep=black). */
  invertLuminance?: boolean;
  /** Optional downscale cap for very large browser images (default 512). */
  maxDimension?: number;
}

/**
 * Pure-TS conversion from RGBA pixel buffer (top-down row order) to a SHEL
 * `ParsedBathymetryGrid` (`j = 0` South -> `j = height - 1` North).
 */
export function heightmapRgbaToGrid(
  rgba: Uint8ClampedArray | Uint8Array,
  width: number,
  height: number,
  options: ImageHeightmapOptions
): ParsedBathymetryGrid {
  if (width < 1 || height < 1) {
    throw new Error('Heightmap image must have positive width and height.');
  }
  const expectedLen = width * height * 4;
  if (rgba.length < expectedLen) {
    throw new Error(`RGBA buffer too small: expected ${expectedLen} bytes, got ${rgba.length}.`);
  }

  const { minDepthM, maxDepthM, invertLuminance = false } = options;
  const span = maxDepthM - minDepthM;
  const values = new Float64Array(width * height);

  for (let row = 0; row < height; row++) {
    const shelJ = height - 1 - row;
    const dstRowOffset = shelJ * width;
    const srcRowOffset = row * width * 4;

    for (let col = 0; col < width; col++) {
      const p = srcRowOffset + col * 4;
      const a = rgba[p + 3];
      if (a === 0) {
        values[dstRowOffset + col] = Number.NaN;
        continue;
      }
      const r = rgba[p];
      const g = rgba[p + 1];
      const b = rgba[p + 2];
      // Rec. 601 luminance normalized to [0, 1]
      const lum = (0.299 * r + 0.587 * g + 0.114 * b) / 255;
      const t = invertLuminance ? 1 - lum : lum;
      values[dstRowOffset + col] = minDepthM + t * span;
    }
  }

  return {
    ncols: width,
    nrows: height,
    values,
    nodata: null,
    xllcorner: null,
    yllcorner: null,
    cellsizeX: null,
    cellsizeY: null,
    isGeographicDegrees: false,
    sourceFormat: 'png_heightmap',
    sourceName: options.sourceName ?? 'heightmap.png',
    detectedConvention: detectSignConvention(values),
  };
}

async function decodeImageToRgba(
  file: Blob,
  maxDimension: number
): Promise<{ rgba: Uint8ClampedArray; width: number; height: number }> {
  if (typeof createImageBitmap === 'function' && typeof document !== 'undefined') {
    const bitmap = await createImageBitmap(file);
    try {
      const scale = Math.min(1, maxDimension / Math.max(bitmap.width, bitmap.height));
      const width = Math.max(1, Math.round(bitmap.width * scale));
      const height = Math.max(1, Math.round(bitmap.height * scale));
      const canvas = document.createElement('canvas');
      canvas.width = width;
      canvas.height = height;
      const ctx = canvas.getContext('2d');
      if (!ctx) throw new Error('Could not initialize Canvas2D context for heightmap decoding.');
      ctx.drawImage(bitmap, 0, 0, width, height);
      const imageData = ctx.getImageData(0, 0, width, height);
      return { rgba: imageData.data, width, height };
    } finally {
      bitmap.close();
    }
  }

  if (typeof document === 'undefined' || typeof URL === 'undefined') {
    throw new Error('Browser Canvas2D API is required to decode image files.');
  }

  const url = URL.createObjectURL(file);
  try {
    const img = await new Promise<HTMLImageElement>((resolve, reject) => {
      const el = new Image();
      el.onload = () => resolve(el);
      el.onerror = () => reject(new Error('Failed to decode heightmap image file.'));
      el.src = url;
    });
    const scale = Math.min(1, maxDimension / Math.max(img.naturalWidth, img.naturalHeight));
    const width = Math.max(1, Math.round(img.naturalWidth * scale));
    const height = Math.max(1, Math.round(img.naturalHeight * scale));
    const canvas = document.createElement('canvas');
    canvas.width = width;
    canvas.height = height;
    const ctx = canvas.getContext('2d');
    if (!ctx) throw new Error('Could not initialize Canvas2D context for heightmap decoding.');
    ctx.drawImage(img, 0, 0, width, height);
    const imageData = ctx.getImageData(0, 0, width, height);
    return { rgba: imageData.data, width, height };
  } finally {
    URL.revokeObjectURL(url);
  }
}

export interface DecodedHeightmapBuffer {
  rgba: Uint8ClampedArray;
  width: number;
  height: number;
  sourceName: string;
}

/**
 * Decode an uploaded image File/Blob into an RGBA buffer once so the UI can
 * interactively adjust `minDepthM`/`maxDepthM` without re-decoding the image.
 */
export async function decodeHeightmapImageFile(
  file: Blob & { name?: string },
  maxDimension = 512
): Promise<DecodedHeightmapBuffer> {
  const { rgba, width, height } = await decodeImageToRgba(file, maxDimension);
  return {
    rgba,
    width,
    height,
    sourceName: file.name ?? 'heightmap.png',
  };
}

/**
 * Decode a browser image File/Blob (`.png`, `.jpg`, `.webp`) directly into a
 * `ParsedBathymetryGrid`.
 */
export async function parseImageHeightmapFile(
  file: Blob & { name?: string },
  options: ImageHeightmapOptions
): Promise<ParsedBathymetryGrid> {
  const decoded = await decodeHeightmapImageFile(file, options.maxDimension ?? 512);
  return heightmapRgbaToGrid(decoded.rgba, decoded.width, decoded.height, {
    ...options,
    sourceName: options.sourceName ?? decoded.sourceName,
  });
}
