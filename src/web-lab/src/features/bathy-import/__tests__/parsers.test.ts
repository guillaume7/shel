// @vitest-environment node
import { describe, expect, it } from 'vitest';
import { createLabExtensionRegistry } from '../../../app/labExtensionRegistry';
import { createDefaultScenario } from '../../../contracts';
import {
  applyBathymetryToScenario,
  applyGaussianSmoothing,
  conditionBathymetry,
  METERS_PER_DEGREE_LAT,
  resampleBilinear,
} from '../bathymetryPipeline';
import { BUNDLED_BATHYMETRY_TILES, resolveBundledTileUrl } from '../bundledTiles';
import {
  decodePackBits,
  heightmapRgbaToGrid,
  parseCsvBathymetry,
  parseEsriAscii,
  parseGeoTiffLite,
} from '../parsers';
import { BATHY_IMPORT_TOOL_ID, registerBathyImport } from '../registerBathyImport';

interface NodeFsMinimal {
  readFileSync(path: URL, encoding: 'utf8'): string;
  statSync(path: URL): { size: number };
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

/**
 * Helper to synthesize a minimal valid single-band GeoTIFF binary buffer in memory
 * for deterministic unit testing of `parseGeoTiffLite`.
 */
function buildSyntheticGeoTiff(options: {
  littleEndian: boolean;
  width: number;
  height: number;
  bitsPerSample: 16 | 32;
  sampleFormat: 2 | 3; // 2 = Int16, 3 = Float32
  compression: 1 | 32773;
  pixelBytes: Uint8Array;
  pixelScale?: [number, number, number];
  tiepoint?: [number, number, number, number, number, number];
  gdalNodata?: string;
}): ArrayBuffer {
  const {
    littleEndian,
    width,
    height,
    bitsPerSample,
    sampleFormat,
    compression,
    pixelBytes,
    pixelScale,
    tiepoint,
    gdalNodata,
  } = options;

  interface TagSpec {
    tag: number;
    type: number;
    count: number;
    inlineVal?: number;
    extBytes?: Uint8Array;
  }

  const tags: TagSpec[] = [
    { tag: 256, type: 4, count: 1, inlineVal: width },
    { tag: 257, type: 4, count: 1, inlineVal: height },
    { tag: 258, type: 3, count: 1, inlineVal: bitsPerSample },
    { tag: 259, type: 3, count: 1, inlineVal: compression },
    { tag: 273, type: 4, count: 1, inlineVal: 0 }, // patched with stripOffset
    { tag: 277, type: 3, count: 1, inlineVal: 1 },
    { tag: 278, type: 4, count: 1, inlineVal: height },
    { tag: 279, type: 4, count: 1, inlineVal: pixelBytes.byteLength },
    { tag: 339, type: 3, count: 1, inlineVal: sampleFormat },
  ];

  const encodeDoubles = (arr: number[]): Uint8Array => {
    const buf = new ArrayBuffer(arr.length * 8);
    const dv = new DataView(buf);
    arr.forEach((val, idx) => dv.setFloat64(idx * 8, val, littleEndian));
    return new Uint8Array(buf);
  };

  if (pixelScale) {
    tags.push({
      tag: 33550,
      type: 12,
      count: pixelScale.length,
      extBytes: encodeDoubles(pixelScale),
    });
  }
  if (tiepoint) {
    tags.push({
      tag: 33922,
      type: 12,
      count: tiepoint.length,
      extBytes: encodeDoubles(tiepoint),
    });
  }
  if (gdalNodata !== undefined) {
    const ascii = new Uint8Array(gdalNodata.length + 1);
    for (let i = 0; i < gdalNodata.length; i++) ascii[i] = gdalNodata.charCodeAt(i);
    ascii[gdalNodata.length] = 0;
    tags.push({
      tag: 42113,
      type: 2,
      count: ascii.length,
      extBytes: ascii,
    });
  }

  // TIFF requires IFD entries sorted ascending by tag ID
  tags.sort((a, b) => a.tag - b.tag);

  const ifdOffset = 8;
  const ifdSize = 2 + tags.length * 12 + 4;
  let extCursor = ifdOffset + ifdSize;

  // Align to 4-byte boundary
  if (extCursor % 4 !== 0) extCursor += 4 - (extCursor % 4);

  const extOffsets = new Map<number, number>();
  for (const t of tags) {
    if (t.extBytes && t.extBytes.byteLength > 4) {
      extOffsets.set(t.tag, extCursor);
      extCursor += t.extBytes.byteLength;
      if (extCursor % 4 !== 0) extCursor += 4 - (extCursor % 4);
    }
  }

  const stripOffset = extCursor;
  const totalBytes = stripOffset + pixelBytes.byteLength;

  const outBuf = new ArrayBuffer(totalBytes);
  const view = new DataView(outBuf);
  const bytes = new Uint8Array(outBuf);

  // Header
  if (littleEndian) {
    bytes[0] = 0x49;
    bytes[1] = 0x49;
  } else {
    bytes[0] = 0x4d;
    bytes[1] = 0x4d;
  }
  view.setUint16(2, 42, littleEndian);
  view.setUint32(4, ifdOffset, littleEndian);

  // IFD
  view.setUint16(ifdOffset, tags.length, littleEndian);
  tags.forEach((t, idx) => {
    const pos = ifdOffset + 2 + idx * 12;
    view.setUint16(pos, t.tag, littleEndian);
    view.setUint16(pos + 2, t.type, littleEndian);
    view.setUint32(pos + 4, t.count, littleEndian);

    if (t.tag === 273) {
      view.setUint32(pos + 8, stripOffset, littleEndian);
    } else if (t.extBytes) {
      if (t.extBytes.byteLength <= 4) {
        bytes.set(t.extBytes, pos + 8);
      } else {
        const off = extOffsets.get(t.tag)!;
        view.setUint32(pos + 8, off, littleEndian);
        bytes.set(t.extBytes, off);
      }
    } else if (t.type === 3) {
      view.setUint16(pos + 8, t.inlineVal ?? 0, littleEndian);
    } else {
      view.setUint32(pos + 8, t.inlineVal ?? 0, littleEndian);
    }
  });
  view.setUint32(ifdOffset + 2 + tags.length * 12, 0, littleEndian);

  // Pixel strip payload
  bytes.set(pixelBytes, stripOffset);
  return outBuf;
}

describe('ESRI ASCII (.asc) parser', () => {
  it('parses headers, handles NODATA_value, and flips North-to-South rows into SHEL layout', () => {
    const asc = [
      'ncols         3',
      'nrows         2',
      'xllcorner     -9.5',
      'yllcorner     38.5',
      'cellsize      0.01',
      'NODATA_value  -9999',
      '10 20 -9999', // ESRI row 0 (North -> SHEL j=1)
      '30 40 50', // ESRI row 1 (South -> SHEL j=0)
    ].join('\n');

    const grid = parseEsriAscii(asc, { sourceName: 'mini.asc' });
    expect(grid.ncols).toBe(3);
    expect(grid.nrows).toBe(2);
    expect(grid.xllcorner).toBeCloseTo(-9.5, 6);
    expect(grid.yllcorner).toBeCloseTo(38.5, 6);
    expect(grid.cellsizeX).toBeCloseTo(0.01, 6);
    expect(grid.cellsizeY).toBeCloseTo(0.01, 6);
    expect(grid.isGeographicDegrees).toBe(true);
    expect(grid.detectedConvention).toBe('depth_positive_down');

    // SHEL j=0 (South) should match ESRI bottom row [30, 40, 50]
    expect(grid.values[0]).toBe(30);
    expect(grid.values[1]).toBe(40);
    expect(grid.values[2]).toBe(50);

    // SHEL j=1 (North) should match ESRI top row [10, 20, NaN]
    expect(grid.values[3]).toBe(10);
    expect(grid.values[4]).toBe(20);
    expect(Number.isNaN(grid.values[5])).toBe(true);
  });

  it('converts xllcenter/yllcenter and dx/dy headers to lower-left corner', () => {
    const asc = [
      'ncols 2',
      'nrows 2',
      'xllcenter 50',
      'yllcenter 100',
      'dx 20',
      'dy 40',
      '5 10',
      '15 20',
    ].join('\n');

    const grid = parseEsriAscii(asc);
    expect(grid.xllcorner).toBe(40);
    expect(grid.yllcorner).toBe(80);
    expect(grid.cellsizeX).toBe(20);
    expect(grid.cellsizeY).toBe(40);
    expect(grid.isGeographicDegrees).toBe(false);
  });
});

describe('CSV matrix & XYZ table parser', () => {
  it('parses dense CSV matrix and detects GEBCO elevation-positive-up sign convention', () => {
    const csv = [
      '-100, -50, 10', // North row (j=1)
      '-200, -80, 25', // South row (j=0)
    ].join('\n');

    const grid = parseCsvBathymetry(csv, { sourceName: 'gebco.csv' });
    expect(grid.ncols).toBe(3);
    expect(grid.nrows).toBe(2);
    expect(grid.detectedConvention).toBe('elevation_positive_up');
    expect(grid.values[0]).toBe(-200);
    expect(grid.values[2]).toBe(25);
    expect(grid.values[3]).toBe(-100);
    expect(grid.values[5]).toBe(10);
  });

  it('parses gridded 3-column (lon, lat, z) XYZ table with South-to-North ordering', () => {
    const xyz = [
      'lon,lat,depth',
      '-9.20, 38.60, 12',
      '-9.10, 38.60, 24',
      '-9.00, 38.60, 36',
      '-9.20, 38.70, 50',
      '-9.10, 38.70, 60',
      '-9.00, 38.70, 70',
    ].join('\n');

    const grid = parseCsvBathymetry(xyz, { sourceName: 'shelf.xyz' });
    expect(grid.ncols).toBe(3);
    expect(grid.nrows).toBe(2);
    expect(grid.isGeographicDegrees).toBe(true);
    expect(grid.cellsizeX).toBeCloseTo(0.1, 6);
    expect(grid.cellsizeY).toBeCloseTo(0.1, 6);
    // j=0 (lat 38.60 South)
    expect(Array.from(grid.values.slice(0, 3))).toEqual([12, 24, 36]);
    // j=1 (lat 38.70 North)
    expect(Array.from(grid.values.slice(3, 6))).toEqual([50, 60, 70]);
  });
});

describe('Image heightmap luminance mapper', () => {
  it('maps grayscale RGBA pixels linearly into [minDepthM, maxDepthM] and flips rows', () => {
    // 2x2 image: top row [black(0), white(255)], bottom row [mid(128), transparent]
    const rgba = new Uint8ClampedArray([
      0, 0, 0, 255,       255, 255, 255, 255,
      128, 128, 128, 255, 200, 200, 200, 0,
    ]);

    const grid = heightmapRgbaToGrid(rgba, 2, 2, {
      minDepthM: -10,
      maxDepthM: 190,
      sourceName: 'test.png',
    });

    expect(grid.ncols).toBe(2);
    expect(grid.nrows).toBe(2);
    // SHEL j=0 (bottom row): [~90.39, NaN]
    expect(grid.values[0]).toBeCloseTo(-10 + (128 / 255) * 200, 2);
    expect(Number.isNaN(grid.values[1])).toBe(true);
    // SHEL j=1 (top row): [-10, 190]
    expect(grid.values[2]).toBeCloseTo(-10, 5);
    expect(grid.values[3]).toBeCloseTo(190, 5);
  });
});

describe('GeoTIFF Lite parser', () => {
  it('parses a synthetic little-endian Float32 GeoTIFF with pixel scale, tiepoint, and GDAL_NODATA', () => {
    // 2x2 Float32 raster (top-down): row0=[-120, -9999], row1=[-30, 15]
    const pixBuf = new ArrayBuffer(4 * 4);
    const pixView = new DataView(pixBuf);
    pixView.setFloat32(0, -120, true);
    pixView.setFloat32(4, -9999, true);
    pixView.setFloat32(8, -30, true);
    pixView.setFloat32(12, 15, true);

    const tiff = buildSyntheticGeoTiff({
      littleEndian: true,
      width: 2,
      height: 2,
      bitsPerSample: 32,
      sampleFormat: 3,
      compression: 1,
      pixelBytes: new Uint8Array(pixBuf),
      pixelScale: [0.05, 0.05, 0],
      tiepoint: [0, 0, 0, -9.5, 39.0, 0],
      gdalNodata: '-9999',
    });

    const grid = parseGeoTiffLite(tiff, { sourceName: 'gebco_tile.tif' });
    expect(grid.ncols).toBe(2);
    expect(grid.nrows).toBe(2);
    expect(grid.sourceFormat).toBe('geotiff');
    expect(grid.isGeographicDegrees).toBe(true);
    expect(grid.xllcorner).toBeCloseTo(-9.5, 6);
    expect(grid.yllcorner).toBeCloseTo(38.9, 6);
    expect(grid.cellsizeX).toBeCloseTo(0.05, 6);
    expect(grid.cellsizeY).toBeCloseTo(0.05, 6);
    expect(grid.nodata).toBe(-9999);
    expect(grid.detectedConvention).toBe('elevation_positive_up');

    // SHEL j=0 (South = image row 1): [-30, 15]
    expect(grid.values[0]).toBeCloseTo(-30, 4);
    expect(grid.values[1]).toBeCloseTo(15, 4);
    // SHEL j=1 (North = image row 0): [-120, NaN]
    expect(grid.values[2]).toBeCloseTo(-120, 4);
    expect(Number.isNaN(grid.values[3])).toBe(true);
  });

  it('parses a big-endian Int16 GeoTIFF compressed with PackBits (32773)', () => {
    // 2x2 Int16 big-endian: [100, 100, 200, 300] -> bytes [0x00, 0x64, 0x00, 0x64, 0x00, 0xC8, 0x01, 0x2C]
    const raw = new Uint8Array([0x00, 0x64, 0x00, 0x64, 0x00, 0xc8, 0x01, 0x2c]);
    // PackBits literal run of 8 bytes: header = 7 followed by 8 bytes
    const packed = new Uint8Array([7, ...raw]);
    expect(Array.from(decodePackBits(packed, 8))).toEqual(Array.from(raw));

    const tiff = buildSyntheticGeoTiff({
      littleEndian: false,
      width: 2,
      height: 2,
      bitsPerSample: 16,
      sampleFormat: 2,
      compression: 32773,
      pixelBytes: packed,
    });

    const grid = parseGeoTiffLite(tiff, { sourceName: 'packbits.tif' });
    expect(grid.values[0]).toBe(200);
    expect(grid.values[1]).toBe(300);
    expect(grid.values[2]).toBe(100);
    expect(grid.values[3]).toBe(100);
  });
});

describe('Conditioning & Resampling Pipeline', () => {
  it('bilinear resampling preserves exact corners and constant fields', () => {
    // 2x2 corners: SW=10, SE=20, NW=30, NE=40
    const src = new Float64Array([10, 20, 30, 40]);
    const resampled = resampleBilinear(src, 2, 2, 5, 4);

    // Corners must match identically
    expect(resampled[0]).toBeCloseTo(10, 12); // SW (0, 0)
    expect(resampled[4]).toBeCloseTo(20, 12); // SE (4, 0)
    expect(resampled[3 * 5 + 0]).toBeCloseTo(30, 12); // NW (0, 3)
    expect(resampled[3 * 5 + 4]).toBeCloseTo(40, 12); // NE (4, 3)

    // Midpoint on South edge (i=2, j=0) should be exact average (10+20)/2 = 15
    expect(resampled[2]).toBeCloseTo(15, 12);

    // Constant field preservation
    const constant = new Float64Array(9).fill(42.5);
    const constResampled = resampleBilinear(constant, 3, 3, 7, 5);
    for (const v of constResampled) {
      expect(v).toBeCloseTo(42.5, 12);
    }
  });

  it('Gaussian smoothing preserves constant fields and attenuates sharp spikes', () => {
    const constant = new Float64Array(25).fill(75);
    const smoothedConst = applyGaussianSmoothing(constant, 5, 5, 3);
    for (const v of smoothedConst) {
      expect(v).toBeCloseTo(75, 12);
    }

    const spike = new Float64Array(25).fill(50);
    spike[2 * 5 + 2] = 150;
    const pass1 = applyGaussianSmoothing(spike, 5, 5, 1);
    const pass3 = applyGaussianSmoothing(spike, 5, 5, 3);
    expect(pass1[2 * 5 + 2]).toBeLessThan(150);
    expect(pass3[2 * 5 + 2]).toBeLessThan(pass1[2 * 5 + 2]);
    expect(pass1[2 * 5 + 2]).toBeCloseTo(50 + 100 / 4, 10);
  });

  it('inverts GEBCO elevation to SHEL depth, applies datum offset, and respects wettingDryingMode', () => {
    const csv = [
      '-100, -40, 12', // North
      '-80,  -20,  5', // South
    ].join('\n');
    const grid = parseCsvBathymetry(csv, { sourceName: 'gebco.csv' });

    const closed = conditionBathymetry(grid, {
      targetNx: 3,
      targetNy: 2,
      invertSign: true,
      verticalOffsetM: 2,
      landThresholdM: 0,
      smoothingPasses: 0,
      wettingDryingMode: false,
    });
    // South row: (-80 -> +80 + 2 = 82), (-20 -> +20 + 2 = 22), (5 -> -5 + 2 = -3 -> clamped 0 in closed mode)
    expect(closed.depth[0]).toBeCloseTo(82, 6);
    expect(closed.depth[1]).toBeCloseTo(22, 6);
    expect(closed.depth[2]).toBe(0);

    const wetDry = conditionBathymetry(grid, {
      targetNx: 3,
      targetNy: 2,
      invertSign: true,
      verticalOffsetM: 2,
      landThresholdM: 0,
      smoothingPasses: 0,
      wettingDryingMode: true,
    });
    // In Wetting & Drying mode, dry land keeps negative terrain elevation (-3m)
    expect(wetDry.depth[2]).toBeCloseTo(-3, 6);
  });

  it('computes geographic dx/dy via 111320 * cos(lat) and applies cleanly to ScenarioConfig', () => {
    const asc = [
      'ncols 4',
      'nrows 4',
      'xllcorner -9.4',
      'yllcorner 38.0',
      'cellsize 0.05',
      'NODATA_value -9999',
      '10 20 30 40',
      '10 20 30 40',
      '10 20 30 40',
      '10 20 30 40',
    ].join('\n');
    const grid = parseEsriAscii(asc, { sourceName: 'geo.asc' });
    const conditioned = conditionBathymetry(grid, {
      targetNx: 8,
      targetNy: 8,
      invertSign: false,
      verticalOffsetM: 0,
      landThresholdM: 0,
      smoothingPasses: 0,
      wettingDryingMode: false,
    });

    const meanLatRad = (38.1 * Math.PI) / 180;
    const expectedDx = Math.round(((0.2 * METERS_PER_DEGREE_LAT * Math.cos(meanLatRad)) / 8));
    const expectedDy = Math.round((0.2 * METERS_PER_DEGREE_LAT) / 8);
    expect(conditioned.stats.computedDx).toBeCloseTo(expectedDx, -1);
    expect(conditioned.stats.computedDy).toBeCloseTo(expectedDy, -1);

    const base = createDefaultScenario();
    const updated = applyBathymetryToScenario(base, conditioned, {
      applyGridSpacing: true,
      applySafeDt: true,
    });
    expect(updated.bathymetry.preset).toBe('custom');
    expect(updated.bathymetry.customDepth?.length).toBe(64);
    expect(updated.bathymetryMeta?.sourceName).toBe('geo.asc');
    expect(updated.grid.dx).toBe(conditioned.stats.computedDx);
    expect(updated.grid.dy).toBe(conditioned.stats.computedDy);
    expect(updated.time.dt).toBe(conditioned.stats.suggestedSafeDt);
  });
});

describe('Bundled Coastal Sample Tiles & Extension Registration', () => {
  it('parses all 3 bundled .asc tiles (< 25 KB each) with finite depths and both wet & land cells', async () => {
    const fs = await loadNodeFs();
    expect(BUNDLED_BATHYMETRY_TILES).toHaveLength(3);

    for (const tile of BUNDLED_BATHYMETRY_TILES) {
      const fileUrl = new URL(`../../../../public/samples/bathymetry/${tile.filename}`, import.meta.url);
      const stat = fs.statSync(fileUrl);
      expect(stat.size).toBeGreaterThan(1000);
      expect(stat.size).toBeLessThan(25 * 1024);

      const content = fs.readFileSync(fileUrl, 'utf8');
      const parsed = parseEsriAscii(content, {
        sourceName: tile.name,
        sourceFormat: 'bundled_tile',
      });

      expect(parsed.ncols).toBeGreaterThanOrEqual(32);
      expect(parsed.nrows).toBeGreaterThanOrEqual(24);
      expect(parsed.isGeographicDegrees).toBe(true);
      expect(parsed.detectedConvention).toBe('depth_positive_down');

      const conditioned = conditionBathymetry(parsed, {
        targetNx: 64,
        targetNy: 48,
        verticalOffsetM: 0,
        landThresholdM: 0,
        smoothingPasses: 1,
        wettingDryingMode: true,
      });

      expect(conditioned.depth.length).toBe(64 * 48);
      for (let k = 0; k < conditioned.depth.length; k++) {
        expect(Number.isFinite(conditioned.depth[k])).toBe(true);
      }
      expect(conditioned.stats.wetCount).toBeGreaterThan(0);
      expect(conditioned.stats.dryCount).toBeGreaterThan(0);
      expect(conditioned.stats.maxDepthM).toBeGreaterThan(50);
      expect(conditioned.stats.cMaxMs).toBeGreaterThan(10);
      expect(conditioned.stats.suggestedSafeDt).toBeGreaterThan(0);
    }
  });

  it('resolves bundled tile URLs cleanly across root "/" and subpath "/shel/" bases', () => {
    const tile = BUNDLED_BATHYMETRY_TILES[0];
    expect(resolveBundledTileUrl(tile, '/')).toBe('/samples/bathymetry/tagus-estuary-shelf.asc');
    expect(resolveBundledTileUrl(tile, '/shel/')).toBe(
      '/shel/samples/bathymetry/tagus-estuary-shelf.asc'
    );
    expect(resolveBundledTileUrl(tile, './')).toBe('./samples/bathymetry/tagus-estuary-shelf.asc');
  });

  it('registers BathymetryImporterPanel cleanly into LabExtensionRegistry', () => {
    const registry = createLabExtensionRegistry();
    const dispose = registerBathyImport(registry);

    const tools = registry.listBathymetrySourceTools();
    expect(tools).toHaveLength(1);
    expect(tools[0].id).toBe(BATHY_IMPORT_TOOL_ID);

    dispose();
    expect(registry.listBathymetrySourceTools()).toHaveLength(0);
  });
});
