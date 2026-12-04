/**
 * Scientific perceptually-balanced 256-entry RGBA lookup tables for 2D WebGL2/Canvas2D
 * and 3D Three.js visualization of geophysical shallow-water fields.
 */

export type ColormapName =
  | 'RdBu'
  | 'Viridis'
  | 'Turbo'
  | 'Thermal'
  | 'TopoBathy'
  | 'OkuboWeiss';

export const COLORMAP_NAMES: ColormapName[] = [
  'RdBu',
  'Viridis',
  'Turbo',
  'Thermal',
  'TopoBathy',
  'OkuboWeiss',
];

export interface ColormapLUT {
  name: ColormapName;
  /** 256 * 4 RGBA bytes in [0, 255] ready for WebGL2 RGBA8 textures & Canvas2D ImageData */
  rgba8: Uint8Array;
  /** 256 * 4 RGBA floats in [0, 1] */
  rgbaF32: Float32Array;
  /** CSS linear-gradient(...) string for crisp legend colorbars */
  cssGradient: string;
}

export type RGBA = [number, number, number, number];

export interface SampleColorOptions {
  /** True when cell is dynamically dry (wet_mask === 0 but staticMask === 1) */
  isDry?: boolean;
  /** True when cell is permanent static land (staticMask === 0) */
  isLand?: boolean;
  /** Use zero-centered shoreline pivot for TopoBathy (d < 0 land, d > 0 ocean) */
  topoZeroPivot?: boolean;
  /** Override RGBA for NaN/Inf values */
  nanColor?: RGBA;
  /** Override RGBA for dynamically dry cells */
  dryColor?: RGBA;
  /** Override RGBA for static land cells */
  landColor?: RGBA;
}

export const DEFAULT_NAN_COLOR: RGBA = [15, 23, 42, 255];
export const DEFAULT_DRY_COLOR: RGBA = [148, 127, 98, 255];
export const DEFAULT_LAND_COLOR: RGBA = [47, 61, 79, 255];

type Stop = [number, number, number, number]; // [t in 0..1, r, g, b in 0..255]

const COLORMAP_STOPS: Record<ColormapName, Stop[]> = {
  // Diverging Blue -> White/Slate -> Red (ColorBrewer RdBu reversed so negative = cool blue, positive = warm red)
  RdBu: [
    [0.0, 5, 48, 97],
    [0.125, 33, 102, 172],
    [0.25, 67, 147, 195],
    [0.375, 146, 197, 222],
    [0.5, 241, 245, 249],
    [0.625, 244, 165, 130],
    [0.75, 214, 96, 77],
    [0.875, 178, 24, 43],
    [1.0, 103, 0, 31],
  ],
  // Perceptually uniform matplotlib Viridis
  Viridis: [
    [0.0, 68, 1, 84],
    [0.14, 72, 40, 120],
    [0.28, 62, 74, 137],
    [0.43, 49, 104, 142],
    [0.57, 38, 130, 142],
    [0.71, 53, 183, 121],
    [0.86, 144, 215, 67],
    [1.0, 253, 231, 37],
  ],
  // Google AI Turbo (smooth high-contrast spectral without harsh rainbow banding)
  Turbo: [
    [0.0, 48, 18, 59],
    [0.14, 65, 69, 171],
    [0.28, 43, 131, 246],
    [0.42, 26, 199, 194],
    [0.56, 122, 235, 92],
    [0.7, 219, 226, 46],
    [0.84, 252, 141, 39],
    [0.94, 214, 56, 21],
    [1.0, 122, 4, 3],
  ],
  // cmocean-inspired Thermal (deep indigo -> magenta -> amber -> bright yellow)
  Thermal: [
    [0.0, 4, 35, 51],
    [0.17, 23, 51, 122],
    [0.33, 85, 59, 157],
    [0.5, 148, 70, 140],
    [0.67, 206, 94, 102],
    [0.83, 246, 155, 68],
    [1.0, 249, 239, 142],
  ],
  // TopoBathy: t in [0, 0.5) = land elevation (highland rock -> forest green -> coastal sand for d < 0),
  // t in [0.5, 1.0] = ocean depth (shallow turquoise -> shelf blue -> abyssal navy for d > 0).
  TopoBathy: [
    [0.0, 148, 124, 104], // high terrain / ridge (most negative d)
    [0.16, 126, 142, 86], // upland olive-brown
    [0.34, 88, 135, 82], // coastal green
    [0.48, 210, 190, 142], // beach / shoreline sand (d ≈ 0-)
    [0.5, 120, 214, 208], // surf zone / very shallow water (d ≈ 0+)
    [0.6, 56, 173, 196], // shallow shelf
    [0.75, 25, 114, 168], // mid shelf
    [0.9, 13, 64, 120], // deep slope
    [1.0, 6, 26, 64], // abyssal basin
  ],
  // Okubo–Weiss diverging: negative W (vorticity / eddy core) = cyan-indigo, 0 = dark slate, positive W (strain) = amber-crimson
  OkuboWeiss: [
    [0.0, 8, 52, 130],
    [0.2, 24, 138, 204],
    [0.38, 72, 212, 224],
    [0.5, 30, 41, 59],
    [0.62, 234, 179, 8],
    [0.8, 234, 88, 12],
    [1.0, 153, 27, 27],
  ],
};

const lutCache = new Map<ColormapName, ColormapLUT>();

function interpolateStops(stops: Stop[], t: number): [number, number, number] {
  const clamped = Math.max(0, Math.min(1, t));
  if (clamped <= stops[0][0]) {
    return [stops[0][1], stops[0][2], stops[0][3]];
  }
  for (let i = 0; i < stops.length - 1; i++) {
    const a = stops[i];
    const b = stops[i + 1];
    if (clamped >= a[0] && clamped <= b[0]) {
      const span = Math.max(1e-9, b[0] - a[0]);
      const u = (clamped - a[0]) / span;
      return [
        Math.round(a[1] + (b[1] - a[1]) * u),
        Math.round(a[2] + (b[2] - a[2]) * u),
        Math.round(a[3] + (b[3] - a[3]) * u),
      ];
    }
  }
  const last = stops[stops.length - 1];
  return [last[1], last[2], last[3]];
}

export function getColormapLUT(name: ColormapName): ColormapLUT {
  const cached = lutCache.get(name);
  if (cached) return cached;

  const stops = COLORMAP_STOPS[name];
  const rgba8 = new Uint8Array(256 * 4);
  const rgbaF32 = new Float32Array(256 * 4);

  for (let i = 0; i < 256; i++) {
    const t = i / 255;
    const [r, g, b] = interpolateStops(stops, t);
    const o = i * 4;
    rgba8[o] = r;
    rgba8[o + 1] = g;
    rgba8[o + 2] = b;
    rgba8[o + 3] = 255;

    rgbaF32[o] = r / 255;
    rgbaF32[o + 1] = g / 255;
    rgbaF32[o + 2] = b / 255;
    rgbaF32[o + 3] = 1;
  }

  const cssStops = stops
    .map(([pos, r, g, b]) => `rgb(${r}, ${g}, ${b}) ${(pos * 100).toFixed(1)}%`)
    .join(', ');
  const cssGradient = `linear-gradient(90deg, ${cssStops})`;

  const lut: ColormapLUT = { name, rgba8, rgbaF32, cssGradient };
  lutCache.set(name, lut);
  return lut;
}

/**
 * Normalize a scalar value to [0, 1] for LUT lookup.
 * When `topoZeroPivot` is enabled, values < 0 map to [0, 0.49] (land) and values >= 0 map to [0.5, 1.0] (ocean).
 */
export function normalizeScalarForColormap(
  value: number,
  min: number,
  max: number,
  topoZeroPivot = false,
): number {
  if (topoZeroPivot) {
    if (value < 0) {
      const landSpan = Math.max(1e-6, Math.abs(Math.min(min, -1)));
      // More negative d -> closer to 0 (highland); near 0- -> 0.49 (beach)
      const frac = Math.min(1, Math.abs(value) / landSpan);
      return Math.max(0, Math.min(0.49, 0.49 * (1 - frac)));
    }
    const oceanSpan = Math.max(1e-6, Math.max(max, 1));
    const frac = Math.min(1, value / oceanSpan);
    return Math.max(0.5, Math.min(1, 0.5 + 0.5 * frac));
  }

  const span = max - min;
  if (!Number.isFinite(span) || Math.abs(span) < 1e-30) {
    return 0.5;
  }
  return Math.max(0, Math.min(1, (value - min) / span));
}

/**
 * Map a scalar value directly to an RGBA 8-bit tuple using the specified colormap LUT,
 * handling NaN/Inf, static land, and dynamically dry cells consistently.
 */
export function sampleColormap(
  name: ColormapName,
  value: number,
  min: number,
  max: number,
  options: SampleColorOptions = {},
): RGBA {
  if (options.isLand) {
    return options.landColor ?? DEFAULT_LAND_COLOR;
  }
  if (options.isDry) {
    return options.dryColor ?? DEFAULT_DRY_COLOR;
  }
  if (!Number.isFinite(value)) {
    return options.nanColor ?? DEFAULT_NAN_COLOR;
  }

  const lut = getColormapLUT(name);
  const t = normalizeScalarForColormap(
    value,
    min,
    max,
    options.topoZeroPivot ?? name === 'TopoBathy',
  );
  const idx = Math.max(0, Math.min(255, Math.round(t * 255))) * 4;
  return [lut.rgba8[idx], lut.rgba8[idx + 1], lut.rgba8[idx + 2], lut.rgba8[idx + 3]];
}

export interface FieldRange {
  min: number;
  max: number;
  validCount: number;
}

/**
 * Compute robust [min, max] range for a scalar array, skipping NaN/Inf and optionally dry/masked cells.
 */
export function computeFieldRange(
  data: ArrayLike<number>,
  options: {
    wetMask?: ArrayLike<number> | null;
    staticMask?: ArrayLike<number> | null;
    ignoreDry?: boolean;
    symmetric?: boolean;
  } = {},
): FieldRange {
  const { wetMask = null, staticMask = null, ignoreDry = true, symmetric = false } = options;
  let min = Infinity;
  let max = -Infinity;
  let validCount = 0;

  for (let i = 0; i < data.length; i++) {
    if (ignoreDry) {
      if (staticMask && staticMask[i] === 0) continue;
      if (wetMask && wetMask[i] < 0.5) continue;
    }
    const v = data[i];
    if (!Number.isFinite(v)) continue;
    if (v < min) min = v;
    if (v > max) max = v;
    validCount++;
  }

  if (validCount === 0 || !Number.isFinite(min) || !Number.isFinite(max)) {
    return { min: -1, max: 1, validCount: 0 };
  }

  if (symmetric) {
    const absMax = Math.max(Math.abs(min), Math.abs(max));
    const safeMax = absMax < 1e-30 ? 1e-12 : absMax;
    return { min: -safeMax, max: safeMax, validCount };
  }

  if (Math.abs(max - min) < 1e-30) {
    const pad = Math.max(1e-12, Math.abs(min) * 0.1);
    return { min: min - pad, max: max + pad, validCount };
  }

  return { min, max, validCount };
}
