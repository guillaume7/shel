/**
 * Native MOHID Project ZIP / Directory Importer -> SHEL `ScenarioConfig` (`CONTRACTS_V3`).
 *
 * Implements Stage 1 (2D barotropic + wet/dry + tidal harmonics/series + atmosphere +
 * inverted barometer + point river discharges + polygon flux boxes + mooring probes)
 * with explicit `MohidImportReport` auditability and mandatory CFL guard.
 */

import {
  createDefaultSide,
  type AtmosphereSeriesV3,
  type BoundaryKind,
  type FluxBoxPolygonV3,
  type MohidImportReport,
  type MooringProbeV3,
  type RiverDischargeV3,
  type ScenarioConfig,
  type TidalBoundaryForcingV3,
  type TidalConstituent,
  type WaterQualityConfigV3,
} from '../../contracts';
import { roundSafeDt } from '../builder/physics';
import {
  getBoolKey,
  getKeyLast,
  getNumberKey,
  getNumbersKey,
  parseEnterData,
  parseMohidDateToUtcMs,
  parseMohidTimeSerie,
  type EnterDataBlock,
  type EnterDataDoc,
} from './enterData';
import { decodeMohidText, readZipArchive, type ZipArchive } from './zipReader';

const OMEGA_EARTH = 7.292115e-5;
const EARTH_RADIUS_M = 6.371e6;
const METERS_PER_DEG_LAT = 111_320.0;

const STANDARD_OMEGA_RAD_S: Record<string, number> = {
  M2: 1.405_189_025e-4,
  S2: 1.454_441_043e-4,
  N2: 1.378_796_995e-4,
  K2: 1.458_423_172e-4,
  K1: 7.292_115_836e-5,
  O1: 6.759_774_415e-5,
  P1: 7.252_294_598e-5,
  Q1: 6.495_854_113e-5,
  M4: 2.810_378_050e-4,
  MS4: 2.859_630_068e-4,
};

export interface MohidLevelCandidate {
  /** Unique selector key (normalized path to Nomfich file) */
  nomfichPath: string;
  /** Human-readable level label (e.g. `Level_1` or `Root`) */
  levelName: string;
  /** Simulated MOHID `exe` base directory for resolving `../data/...` paths */
  exeBaseDir: string;
}

export interface MohidImportOptions {
  bundleName?: string;
  selectedLevel?: string;
  integrator?: 'semi_implicit_adi' | 'leapfrog_asselin' | 'rk2_heun';
  /** Cap automatic step count for interactive Stage 1 preview if > 0 (defaults to full clamped window <= 20000). */
  maxStepsCap?: number;
  /** Explicitly force Wave 6 pelagic biogeochemistry on/off when `WaterQuality_*.dat` is present. */
  enableWaterQuality?: boolean;
}

export interface MohidImportResult {
  scenario: ScenarioConfig;
  report: MohidImportReport;
  levels: MohidLevelCandidate[];
}

function parentDir(normPath: string): string {
  const idx = normPath.lastIndexOf('/');
  return idx >= 0 ? normPath.slice(0, idx) : '';
}

function resolvePosix(baseDir: string, relPath: string): string {
  const cleanRel = relPath.replace(/\\/g, '/').trim();
  const isAbs = cleanRel.startsWith('/');
  const combined = isAbs || !baseDir ? cleanRel : `${baseDir}/${cleanRel}`;
  const out: string[] = [];
  for (const seg of combined.split('/')) {
    if (!seg || seg === '.') continue;
    if (seg === '..') {
      if (out.length > 0 && out[out.length - 1] !== '..') out.pop();
      else out.push('..');
    } else {
      out.push(seg);
    }
  }
  return out.join('/');
}

/** Case-insensitive lookup helper against the unpacked archive VFS. */
function lookupArchiveFile(
  archive: ZipArchive,
  baseDir: string,
  fallbackBaseDir: string,
  rawTarget: string,
): { path: string; text: string } | null {
  const cleaned = rawTarget.replace(/\\/g, '/').trim();
  if (!cleaned || cleaned.startsWith('..//')) return null;

  const candidates = new Set<string>();
  candidates.add(resolvePosix(baseDir, cleaned));
  if (fallbackBaseDir && fallbackBaseDir !== baseDir) {
    candidates.add(resolvePosix(fallbackBaseDir, cleaned));
  }
  candidates.add(cleaned.replace(/^(\.\/)+/, '').replace(/^\/+/, ''));

  // Also try stripping leading `../` components in case user zipped from inside Level/
  let tail = cleaned;
  while (tail.startsWith('../')) {
    tail = tail.slice(3);
    candidates.add(tail);
  }

  for (const cand of candidates) {
    const exact = archive.files.get(cand);
    if (exact) return { path: cand, text: decodeMohidText(exact) };
    const lowerKey = archive.lowerIndex.get(cand.toLowerCase());
    if (lowerKey) {
      const bytes = archive.files.get(lowerKey);
      if (bytes) return { path: lowerKey, text: decodeMohidText(bytes) };
    }
  }

  // Last resort: basename match when unique in archive
  const baseName = cleaned.split('/').pop()?.toLowerCase();
  if (baseName) {
    const matches: string[] = [];
    for (const [lower, orig] of archive.lowerIndex.entries()) {
      if (lower.endsWith(`/${baseName}`) || lower === baseName) {
        matches.push(orig);
      }
    }
    if (matches.length === 1) {
      const bytes = archive.files.get(matches[0]);
      if (bytes) return { path: matches[0], text: decodeMohidText(bytes) };
    }
  }

  return null;
}

/** Discover candidate MOHID simulation levels inside an unpacked archive. */
export function listMohidLevels(archive: ZipArchive): MohidLevelCandidate[] {
  const out: MohidLevelCandidate[] = [];
  for (const path of archive.files.keys()) {
    const lower = path.toLowerCase();
    const base = lower.split('/').pop() ?? '';
    if (!base.startsWith('nomfich') || !base.endsWith('.dat')) continue;

    const nomDir = parentDir(path);
    const nomDirName = nomDir.split('/').pop()?.toLowerCase() ?? '';
    let exeBaseDir = nomDir;
    let levelName = 'Root';

    if (nomDirName === 'data') {
      const levelRoot = parentDir(nomDir);
      exeBaseDir = levelRoot ? `${levelRoot}/exe` : 'exe';
      const parentName = levelRoot.split('/').pop();
      levelName = parentName ? `${parentName} (${base})` : base;
    } else if (nomDirName === 'exe') {
      const levelRoot = parentDir(nomDir);
      exeBaseDir = nomDir;
      levelName = levelRoot.split('/').pop() || 'Root';
    } else if (nomDir) {
      levelName = `${nomDir.split('/').pop()} (${base})`;
    }

    out.push({ nomfichPath: path, levelName, exeBaseDir });
  }

  // Prefer canonical `exe/Nomfich.dat` first, then `Nomfich_1.dat`, ascending cleanly
  out.sort((a, b) => {
    const aExe = a.nomfichPath.toLowerCase().endsWith('/exe/nomfich.dat') ? 0 : 1;
    const bExe = b.nomfichPath.toLowerCase().endsWith('/exe/nomfich.dat') ? 0 : 1;
    if (aExe !== bExe) return aExe - bExe;
    return a.nomfichPath.localeCompare(b.nomfichPath, undefined, { numeric: true });
  });
  return out;
}

function isGeographicCoordTip(coordTip: number | undefined, dxRaw: number, dyRaw: number): boolean {
  if (coordTip === 1 || coordTip === 4) return true;
  if (coordTip !== undefined && coordTip > 0) return false;
  return dxRaw > 0 && dxRaw < 0.5 && dyRaw > 0 && dyRaw < 0.5;
}

interface ParsedGridMeta {
  nx: number;
  ny: number;
  origNy: number;
  origNx: number;
  dxM: number;
  dyM: number;
  dxDegOrUnit: number;
  dyDegOrUnit: number;
  origX: number;
  origY: number;
  latitude: number;
  longitude: number;
  isGeographic: boolean;
  coordTip: number;
  depth: number[];
  wetCount: number;
  hasIntertidalCells: boolean;
  minWetDepthM: number;
  maxWetDepthM: number;
}

function parseMohidBathymetry(
  text: string,
  approximated: string[],
  mapped: string[],
  warnings: string[],
): ParsedGridMeta {
  const doc = parseEnterData(text);
  const ilbIub = getNumbersKey(doc.keys, 'ILB_IUB');
  const jlbJub = getNumbersKey(doc.keys, 'JLB_JUB');
  if (ilbIub.length < 2 || jlbJub.length < 2) {
    throw new Error('Bathymetry file is missing ILB_IUB or JLB_JUB grid dimensions.');
  }
  const ny0 = Math.max(1, Math.round(ilbIub[1] - ilbIub[0] + 1));
  const nx0 = Math.max(1, Math.round(jlbJub[1] - jlbJub[0] + 1));

  const fillVal = getNumberKey(doc.keys, 'FILL_VALUE') ?? -99.0;
  const coordTip = Math.round(getNumberKey(doc.keys, 'COORD_TIP') ?? 4);
  const originNums = getNumbersKey(doc.keys, 'ORIGIN');
  const origX = originNums[0] ?? 0;
  const origY = originNums[1] ?? 0;
  const latitude = getNumberKey(doc.keys, 'LATITUDE') ?? origY ?? 0;
  const longitude = getNumberKey(doc.keys, 'LONGITUDE') ?? origX ?? 0;

  let dxUnit = getNumberKey(doc.keys, 'DX') ?? 0;
  let dyUnit = getNumberKey(doc.keys, 'DY') ?? 0;

  const xxBlock = doc.blocks.find((b) => b.tag === 'xx');
  const yyBlock = doc.blocks.find((b) => b.tag === 'yy');
  if (xxBlock) {
    const xs = xxBlock.rawLines
      .flatMap((l) => l.split(/\s+/))
      .map(Number)
      .filter((n) => Number.isFinite(n));
    if (xs.length >= 2) {
      dxUnit = Math.abs(xs[xs.length - 1] - xs[0]) / nx0;
      const dxs = xs.slice(1).map((x, idx) => Math.abs(x - xs[idx]));
      const spread = (Math.max(...dxs) - Math.min(...dxs)) / Math.max(1e-12, dxUnit);
      if (spread > 0.02) {
        approximated.push(`Variable <BeginXX> axis averaged to uniform dx=${dxUnit.toFixed(5)}`);
      }
    }
  }
  if (yyBlock) {
    const ys = yyBlock.rawLines
      .flatMap((l) => l.split(/\s+/))
      .map(Number)
      .filter((n) => Number.isFinite(n));
    if (ys.length >= 2) {
      dyUnit = Math.abs(ys[ys.length - 1] - ys[0]) / ny0;
      const dys = ys.slice(1).map((y, idx) => Math.abs(y - ys[idx]));
      const spread = (Math.max(...dys) - Math.min(...dys)) / Math.max(1e-12, dyUnit);
      if (spread > 0.02) {
        approximated.push(`Variable <BeginYY> axis averaged to uniform dy=${dyUnit.toFixed(5)}`);
      }
    }
  }

  if (dxUnit <= 0) dxUnit = dyUnit > 0 ? dyUnit : 1000;
  if (dyUnit <= 0) dyUnit = dxUnit > 0 ? dxUnit : 1000;

  const isGeographic = isGeographicCoordTip(coordTip, dxUnit, dyUnit);
  const cosLat = Math.max(0.1, Math.cos((latitude * Math.PI) / 180));
  const dxM = isGeographic ? dxUnit * METERS_PER_DEG_LAT * cosLat : dxUnit;
  const dyM = isGeographic ? dyUnit * METERS_PER_DEG_LAT : dyUnit;

  const gridBlock = doc.blocks.find((b) => b.tag.includes('griddata2d'));
  if (!gridBlock) {
    throw new Error('Bathymetry file does not contain an ASCII <BeginGridData2D> block.');
  }

  const rawVals = gridBlock.rawLines
    .flatMap((l) => l.trim().split(/\s+/))
    .filter(Boolean)
    .map(Number);

  const expectedCount = ny0 * nx0;
  if (rawVals.length < expectedCount) {
    throw new Error(
      `<BeginGridData2D> expected ${expectedCount} values (${ny0}x${nx0}), found ${rawVals.length}.`,
    );
  }
  if (rawVals.length > expectedCount) {
    warnings.push(
      `<BeginGridData2D> contained ${rawVals.length} values; truncated to ${ny0}x${nx0}.`,
    );
  }

  const rawGrid = new Array<number>(expectedCount);
  for (let k = 0; k < expectedCount; k++) {
    const v = rawVals[k];
    if (!Number.isFinite(v) || v <= fillVal + 1e-5) {
      rawGrid[k] = -99.0;
    } else {
      rawGrid[k] = v;
    }
  }

  // Pad quasi-1D strips cleanly so SHEL's ny >= 4 & nx >= 4 invariants hold
  const ny = Math.max(4, ny0);
  const nx = Math.max(4, nx0);
  const depth = new Array<number>(ny * nx);
  for (let j = 0; j < ny; j++) {
    const sj = Math.min(ny0 - 1, j);
    for (let i = 0; i < nx; i++) {
      const si = Math.min(nx0 - 1, i);
      depth[j * nx + i] = rawGrid[sj * nx0 + si];
    }
  }

  if (ny !== ny0 || nx !== nx0) {
    approximated.push(
      `Quasi-1D bathymetry padded from ${nx0}x${ny0} to ${nx}x${ny} (replicated boundary strip for SHEL C-grid minimum >= 4).`,
    );
  }

  let wetCount = 0;
  let hasIntertidalCells = false;
  let minWetDepthM = Infinity;
  let maxWetDepthM = 0;

  for (let k = 0; k < depth.length; k++) {
    const d = depth[k];
    if (d > 0) {
      wetCount++;
      if (d < minWetDepthM) minWetDepthM = d;
      if (d > maxWetDepthM) maxWetDepthM = d;
    } else if (d > -90) {
      hasIntertidalCells = true;
    }
  }

  if (!Number.isFinite(minWetDepthM)) minWetDepthM = 0;
  mapped.push(
    `Bathymetry <BeginGridData2D> ${nx0}x${ny0} (${Math.round(dxM)}m x ${Math.round(dyM)}m, ${wetCount} underwater cells, COORD_TIP=${coordTip})`,
  );

  return {
    nx,
    ny,
    origNy: ny0,
    origNx: nx0,
    dxM,
    dyM,
    dxDegOrUnit: dxUnit,
    dyDegOrUnit: dyUnit,
    origX,
    origY,
    latitude,
    longitude,
    isGeographic,
    coordTip,
    depth,
    wetCount,
    hasIntertidalCells,
    minWetDepthM,
    maxWetDepthM,
  };
}

function coordToGridCell(
  x: number,
  y: number,
  meta: ParsedGridMeta,
): { ix: number; iy: number; inBounds: boolean } {
  const dxStep = meta.dxDegOrUnit > 0 ? meta.dxDegOrUnit : 1;
  const dyStep = meta.dyDegOrUnit > 0 ? meta.dyDegOrUnit : 1;
  const fx = (x - meta.origX) / dxStep;
  const fy = (y - meta.origY) / dyStep;
  const inBounds = fx >= -0.5 && fx <= meta.nx - 0.5 && fy >= -0.5 && fy <= meta.ny - 0.5;
  return {
    ix: Math.max(0, Math.min(meta.nx - 1, Math.floor(fx))),
    iy: Math.max(0, Math.min(meta.ny - 1, Math.floor(fy))),
    inBounds,
  };
}

function coordToLocalMeters(x: number, y: number, meta: ParsedGridMeta): [number, number] {
  if (!meta.isGeographic) {
    return [x - meta.origX, y - meta.origY];
  }
  const cosLat = Math.max(0.1, Math.cos((meta.latitude * Math.PI) / 180));
  return [
    (x - meta.origX) * METERS_PER_DEG_LAT * cosLat,
    (y - meta.origY) * METERS_PER_DEG_LAT,
  ];
}

function parseHarmonicGaugeBlock(blk: EnterDataBlock): TidalBoundaryForcingV3 | null {
  const refLevelM = getNumberKey(blk.keys, 'REF_LEVEL') ?? 0;
  const constituents: TidalConstituent[] = [];

  // Look for nested harmonic blocks OR `AMPLITUDE_<NAME>` / `PHASE_<NAME>` OR `NAME : M2` triplets
  const known = Object.keys(STANDARD_OMEGA_RAD_S);
  for (const cname of known) {
    const amp = getNumberKey(blk.keys, `AMPLITUDE_${cname}`) ?? getNumberKey(blk.keys, `${cname}_AMP`);
    const phase = getNumberKey(blk.keys, `PHASE_${cname}`) ?? getNumberKey(blk.keys, `${cname}_PHASE`) ?? 0;
    if (amp !== undefined && amp !== 0) {
      constituents.push({
        name: cname,
        amplitudeM: amp,
        phaseDeg: phase,
        omegaRadS: STANDARD_OMEGA_RAD_S[cname],
      });
    }
  }

  for (const child of blk.children) {
    const cname = (getKeyLast(child.keys, 'NAME') ?? child.tag).trim().toUpperCase();
    const amp = getNumberKey(child.keys, 'AMPLITUDE') ?? 0;
    const phase = getNumberKey(child.keys, 'PHASE') ?? 0;
    const omega = getNumberKey(child.keys, 'OMEGA') ?? STANDARD_OMEGA_RAD_S[cname] ?? 0;
    if (amp !== 0 && omega > 0) {
      constituents.push({ name: cname, amplitudeM: amp, phaseDeg: phase, omegaRadS: omega });
    }
  }

  // Fallback raw lines inside `<begingauge>`: e.g. `M2 0.85 45.0`
  if (constituents.length === 0) {
    for (const line of blk.rawLines) {
      if (line.includes(':')) continue;
      const parts = line.trim().split(/\s+/);
      if (parts.length >= 2) {
        const cname = parts[0].toUpperCase();
        const amp = Number(parts[1]);
        const phase = parts.length >= 3 ? Number(parts[2]) : 0;
        const omega = STANDARD_OMEGA_RAD_S[cname] ?? 0;
        if (omega > 0 && Number.isFinite(amp) && amp !== 0) {
          constituents.push({
            name: cname,
            amplitudeM: amp,
            phaseDeg: Number.isFinite(phase) ? phase : 0,
            omegaRadS: omega,
          });
        }
      }
    }
  }

  if (constituents.length === 0) return null;
  return {
    mode: 'harmonics',
    refLevelM,
    constituents,
    edges: [],
  };
}

function determineOpenEdges(grid: ParsedGridMeta): {
  sides: Record<'north' | 'south' | 'east' | 'west', ReturnType<typeof createDefaultSide>>;
  openEdges: Array<'north' | 'south' | 'east' | 'west'>;
} {
  const { nx, ny, depth, origNy, origNx } = grid;
  const hasWetOnWest = Array.from({ length: ny }, (_, j) => depth[j * nx]).some((d) => d > 0);
  const hasWetOnEast = Array.from({ length: ny }, (_, j) => depth[j * nx + nx - 1]).some(
    (d) => d > 0,
  );
  const hasWetOnSouth =
    origNy >= 4 && Array.from({ length: nx }, (_, i) => depth[i]).some((d) => d > 0);
  const hasWetOnNorth =
    origNy >= 4 &&
    Array.from({ length: nx }, (_, i) => depth[(ny - 1) * nx + i]).some((d) => d > 0);

  const mkSide = (open: boolean) => {
    const kind: BoundaryKind = open ? 'flather' : origNy < 4 || origNx < 4 ? 'closed_freeslip' : 'closed_noslip';
    return createDefaultSide(kind);
  };

  const openEdges: Array<'north' | 'south' | 'east' | 'west'> = [];
  if (hasWetOnNorth) openEdges.push('north');
  if (hasWetOnSouth) openEdges.push('south');
  if (hasWetOnEast) openEdges.push('east');
  if (hasWetOnWest) openEdges.push('west');

  return {
    sides: {
      north: mkSide(hasWetOnNorth),
      south: mkSide(hasWetOnSouth),
      east: mkSide(hasWetOnEast),
      west: mkSide(hasWetOnWest),
    },
    openEdges,
  };
}

function checkHdfReference(pathVal: string | undefined): boolean {
  if (!pathVal) return false;
  const lower = pathVal.trim().toLowerCase();
  return lower.endsWith('.hdf') || lower.endsWith('.hdf5');
}

function extractPropertySeries(
  propBlock: EnterDataBlock,
  archive: ZipArchive,
  exeBaseDir: string,
  nomDir: string,
  modelEpochUtcMs: number | null,
  warnings: string[],
  deferredStage2: string[],
): { constantVal?: number; constantVec?: number[]; timesSec?: number[]; values?: number[] } {
  const fileInTime = (getKeyLast(propBlock.keys, 'FILE_IN_TIME') ?? 'NONE').trim().toUpperCase();
  const filename = getKeyLast(propBlock.keys, 'FILENAME');
  const dataCol = Math.max(1, Math.round(getNumberKey(propBlock.keys, 'DATA_COLUMN') ?? 2));
  const defaultVec = getNumbersKey(propBlock.keys, 'DEFAULTVALUE');

  if (fileInTime.includes('HDF') || checkHdfReference(filename)) {
    deferredStage2.push(
      `Gridded HDF5 time series "${filename ?? propBlock.tag}" deferred to Stage 2 / h5wasm reader`,
    );
  } else if (fileInTime === 'TIMESERIE' && filename) {
    const tsFile = lookupArchiveFile(archive, exeBaseDir, nomDir, filename);
    if (!tsFile) {
      warnings.push(`Time series file not found in archive: ${filename}`);
    } else {
      const ts = parseMohidTimeSerie(tsFile.text, modelEpochUtcMs);
      if (ts && ts.columns.length > 0 && ts.columns[0].length >= dataCol) {
        return {
          timesSec: ts.timesSec,
          values: ts.columns.map((row) => row[dataCol - 1]),
        };
      }
      warnings.push(`Could not extract column ${dataCol} from "${tsFile.path}".`);
    }
  }

  return {
    constantVal: defaultVec[0],
    constantVec: defaultVec.length > 0 ? defaultVec : undefined,
  };
}

/** Import an already-indexed virtual filesystem map into a verified SHEL `ScenarioConfig`. */
export function importMohidVirtualFs(
  archive: ZipArchive,
  options: MohidImportOptions = {},
): MohidImportResult {
  const levels = listMohidLevels(archive);
  if (levels.length === 0) {
    throw new Error(
      'No Nomfich.dat or nomfich_*.dat routing file found in MOHID bundle. Expected standard <Level>/exe/Nomfich.dat or <Level>/data/nomfich_1.dat.',
    );
  }

  const chosen =
    (options.selectedLevel
      ? levels.find(
          (l) =>
            l.nomfichPath === options.selectedLevel ||
            l.levelName.toLowerCase() === options.selectedLevel?.toLowerCase(),
        )
      : undefined) ?? levels[0];

  const nomBytes = archive.files.get(chosen.nomfichPath);
  if (!nomBytes) {
    throw new Error(`Selected level Nomfich not readable: ${chosen.nomfichPath}`);
  }

  const nomDir = parentDir(chosen.nomfichPath);
  const exeBase = chosen.exeBaseDir;
  const nomDoc: EnterDataDoc = parseEnterData(decodeMohidText(nomBytes));

  const mapped: string[] = [];
  const approximated: string[] = [];
  const deferredStage2: string[] = [];
  const warnings: string[] = [];

  // 1. Bathymetry (`IN_BATIM`)
  const batimTarget = getKeyLast(nomDoc.keys, 'IN_BATIM');
  if (!batimTarget) {
    throw new Error(`Nomfich "${chosen.nomfichPath}" is missing IN_BATIM bathymetry key.`);
  }
  if (checkHdfReference(batimTarget)) {
    throw new Error(
      `Bathymetry "${batimTarget}" is in HDF5 format; Stage 1 requires ASCII <BeginGridData2D> (.dat).`,
    );
  }
  const batimFile = lookupArchiveFile(archive, exeBase, nomDir, batimTarget);
  if (!batimFile) {
    throw new Error(`Referenced IN_BATIM file not found in archive: ${batimTarget}`);
  }
  const gridMeta = parseMohidBathymetry(batimFile.text, approximated, mapped, warnings);

  // 2. Clock (`IN_MODEL`)
  let startMs: number | null = null;
  let endMs: number | null = null;
  let mohidDt = 30.0;
  let epochStartIso: string | undefined;

  const modelTarget = getKeyLast(nomDoc.keys, 'IN_MODEL');
  const modelFile = modelTarget ? lookupArchiveFile(archive, exeBase, nomDir, modelTarget) : null;
  if (modelFile) {
    const modelDoc = parseEnterData(modelFile.text);
    startMs = parseMohidDateToUtcMs(getKeyLast(modelDoc.keys, 'START'));
    endMs = parseMohidDateToUtcMs(getKeyLast(modelDoc.keys, 'END'));
    const dtVal = getNumberKey(modelDoc.keys, 'DT');
    if (dtVal !== undefined && dtVal > 0) mohidDt = dtVal;
    if (startMs !== null) epochStartIso = new Date(startMs).toISOString();

    const lagr = getBoolKey(modelDoc.keys, 'LAGRANGIAN');
    const waves = getBoolKey(modelDoc.keys, 'WAVES');
    if (lagr) deferredStage2.push('Lagrangian particle tracking (ModuleLagrangian -> Wave 7)');
    if (waves) deferredStage2.push('Wave coupling module (ModuleWaves -> Stage 2)');
    mapped.push(
      `Model clock from "${modelFile.path}" (DT=${mohidDt}s${epochStartIso ? `, START=${epochStartIso}` : ''})`,
    );
  } else {
    warnings.push('IN_MODEL file not found; defaulting to dt=30s simulation clock.');
  }

  // 3. Vertical geometry check (`DOMAIN`)
  let stageMode: '2d_barotropic' | '3d_stage2_deferred' = '2d_barotropic';
  const domainTarget = getKeyLast(nomDoc.keys, 'DOMAIN');
  const domainFile = domainTarget ? lookupArchiveFile(archive, exeBase, nomDir, domainTarget) : null;
  if (domainFile) {
    const domDoc = parseEnterData(domainFile.text);
    const domainBlocks = domDoc.blocks.filter((b) => b.tag === 'domain');
    let maxLayers = 1;
    let layerKinds: string[] = [];
    for (const db of domainBlocks) {
      const layers = getNumberKey(db.keys, 'LAYERS') ?? 1;
      const dtype = getKeyLast(db.keys, 'TYPE') ?? 'SIGMA';
      if (layers > maxLayers) maxLayers = layers;
      layerKinds.push(`${Math.round(layers)} ${dtype}`);
    }
    if (maxLayers > 1) {
      stageMode = '3d_stage2_deferred';
      deferredStage2.push(
        `3D vertical discretization (${layerKinds.join(' + ')} layers in Geometry) -> Stage 1 runs depth-averaged 2D barotropic`,
      );
    } else {
      mapped.push(`2D vertical domain (${layerKinds.join(', ') || '1 layer'})`);
    }
  }

  // Record other active MOHID modules queued for Waves 6-8
  if (getKeyLast(nomDoc.keys, 'DISPQUAL')) {
    deferredStage2.push('Eulerian water properties T/S/tracer transport (WaterProperties -> Wave 6/8)');
  }
  let waterQualityCfg: WaterQualityConfigV3 | undefined;
  const wqTarget = getKeyLast(nomDoc.keys, 'WQDATA');
  if (wqTarget) {
    const wqFile = lookupArchiveFile(archive, exeBase, nomDir, wqTarget);
    if (wqFile) {
      const wqDoc = parseEnterData(wqFile.text);
      const num = (k: string) => getNumberKey(wqDoc.keys, k);
      const nit = num('NITRIREF');
      const wqEnabled = options.enableWaterQuality ?? stageMode === '2d_barotropic';
      waterQualityCfg = {
        enabled: wqEnabled,
        ...(num('GROWMAXF') !== undefined ? { phytoGrowMax: num('GROWMAXF') } : {}),
        ...(num('FENDREPC') !== undefined ? { phytoRespEndog: num('FENDREPC') } : {}),
        ...(num('PHOTORES') !== undefined ? { phytoPhotoresp: num('PHOTORES') } : {}),
        ...(num('EXCRCONS') !== undefined ? { phytoExcretion: num('EXCRCONS') } : {}),
        ...(num('FMORTMAX') !== undefined ? { phytoMortMax: num('FMORTMAX') } : {}),
        ...(num('FMORTCON') !== undefined ? { phytoMortKs: num('FMORTCON') } : {}),
        ...(num('NSATCONS') !== undefined ? { phytoNKs: num('NSATCONS') } : {}),
        ...(num('PSATCONS') !== undefined ? { phytoPKs: num('PSATCONS') } : {}),
        ...(num('PHOTOIN') !== undefined ? { phytoIOpt: num('PHOTOIN') } : {}),
        ...(num('TOPTFMIN') !== undefined ? { phytoTOptMin: num('TOPTFMIN') } : {}),
        ...(num('TOPTFMAX') !== undefined ? { phytoTOptMax: num('TOPTFMAX') } : {}),
        ...(num('TFMIN') !== undefined ? { phytoTMin: num('TFMIN') } : {}),
        ...(num('TFMAX') !== undefined ? { phytoTMax: num('TFMAX') } : {}),
        ...(num('FRATIONC') !== undefined ? { phytoNcRatio: num('FRATIONC') } : {}),
        ...(num('FRATIOPC') !== undefined ? { phytoPcRatio: num('FRATIOPC') } : {}),
        ...(num('FSOLEXCR') !== undefined ? { phytoSolExcrFrac: num('FSOLEXCR') } : {}),
        ...(num('FDISSDON') !== undefined ? { phytoDonExcrFrac: num('FDISSDON') } : {}),
        ...(num('GROWMAXZ') !== undefined ? { zooGrowMax: num('GROWMAXZ') } : {}),
        ...(num('ZINGMAX') !== undefined ? { zooIngMax: num('ZINGMAX') } : {}),
        ...(num('ASS_EFIC') !== undefined ? { zooAssimEff: num('ASS_EFIC') } : {}),
        ...(num('ZREFRESP') !== undefined ? { zooRespRef: num('ZREFRESP') } : {}),
        ...(num('ZPREDMOR') !== undefined ? { zooMortRate: num('ZPREDMOR') } : {}),
        ...(num('ZRATIONC') !== undefined ? { zooNcRatio: num('ZRATIONC') } : {}),
        ...(num('ZRATIOPC') !== undefined ? { zooPcRatio: num('ZRATIOPC') } : {}),
        ...(num('ZSOLEXCR') !== undefined ? { zooSolExcrFrac: num('ZSOLEXCR') } : {}),
        ...(num('ZDISSDON') !== undefined ? { zooDonExcrFrac: num('ZDISSDON') } : {}),
        ...(nit !== undefined ? { nitriK1Ref: nit } : {}),
        ...(num('NITSATCO') !== undefined ? { nitriO2Ks: num('NITSATCO') } : {}),
        ...(num('TNITCOEF') !== undefined ? { nitriTheta: num('TNITCOEF') } : {}),
        ...(num('DENITREF') !== undefined ? { denitRef: num('DENITREF') } : {}),
        ...(num('TDENCOEF') !== undefined ? { denitTheta: num('TDENCOEF') } : {}),
        ...(num('DENSATCO') !== undefined ? { denitO2Ks: num('DENSATCO') } : {}),
        ...(num('NOPREF') !== undefined ? { ponDecompRef: num('NOPREF') } : {}),
        ...(num('NOPCOEF') !== undefined ? { ponTheta: num('NOPCOEF') } : {}),
        ...(num('NMINENR') !== undefined ? { donMinRef: num('NMINENR') } : {}),
        ...(num('TMINNR') !== undefined ? { donTheta: num('TMINNR') } : {}),
        ...(num('PPARTMIN') !== undefined ? { popDecompRef: num('PPARTMIN') } : {}),
        ...(num('TPPARTMINCOEF') !== undefined ? { popTheta: num('TPPARTMINCOEF') } : {}),
        ...(num('PMINNR') !== undefined ? { dopMinRef: num('PMINNR') } : {}),
        ...(num('PMINNRCOEF') !== undefined ? { dopTheta: num('PMINNRCOEF') } : {}),
        ...(num('BODREF') !== undefined ? { bodRef: num('BODREF') } : {}),
        ...(num('BODCOEF') !== undefined ? { bodTheta: num('BODCOEF') } : {}),
        ...(num('BODOSSAT') !== undefined ? { bodO2Ks: num('BODOSSAT') } : {}),
        ...(num('OCRATIO') !== undefined ? { ocRatio: num('OCRATIO') } : {}),
        ...(num('NITONRAT') !== undefined ? { nit1OnRatio: num('NITONRAT') } : {}),
        ...(num('MINOXYGEN') !== undefined ? { minOxygen: num('MINOXYGEN') } : {}),
      };
      mapped.push(
        `WaterQuality parameters mapped from "${wqFile.path}" (${wqEnabled ? 'active 14-species pelagic solver' : 'ready / opt-in on 3D preview'})`,
      );
    } else {
      deferredStage2.push('Pelagic biogeochemistry (WaterQuality -> Wave 6)');
    }
  }
  if (getKeyLast(nomDoc.keys, 'TURB_GOTM')) {
    deferredStage2.push('1D GOTM k-epsilon vertical turbulence closure (GOTM -> Wave 8)');
  }

  // 4. Open/closed boundaries from bathymetry
  const { sides, openEdges } = determineOpenEdges(gridMeta);

  // 5. Hydrodynamics (`IN_DAD3D`)
  let coriolisEnabled = Math.abs(gridMeta.latitude) > 0.1;
  let viscosityNu = 10.0;
  let viscosityEnabled = true;
  let linearDragR = 0.0;
  let roughnessLb = 0.01;
  let frictionScheme: 'none' | 'linear' | 'loglaw_matlab' = 'loglaw_matlab';
  let invertedBarometer = false;
  let tidalForcing: TidalBoundaryForcingV3 | undefined;
  let fluxBoxes: FluxBoxPolygonV3[] | undefined;
  let mooringProbes: MooringProbeV3[] | undefined;

  const hydroTarget = getKeyLast(nomDoc.keys, 'IN_DAD3D');
  const hydroFile = hydroTarget ? lookupArchiveFile(archive, exeBase, nomDir, hydroTarget) : null;
  if (hydroFile) {
    const hydroDoc = parseEnterData(hydroFile.text);
    const cor = getBoolKey(hydroDoc.keys, 'CORIOLIS');
    if (cor !== undefined) coriolisEnabled = cor;

    const viscH = getNumberKey(hydroDoc.keys, 'VISCOSITY_H');
    if (viscH !== undefined) {
      viscosityNu = viscH;
      viscosityEnabled = viscH > 0;
    }

    const rug = getNumberKey(hydroDoc.keys, 'RUGOSITY');
    const bottomFric = getNumberKey(hydroDoc.keys, 'BOTTOM_FRICTION');
    if (bottomFric !== undefined && bottomFric >= 0) {
      frictionScheme = bottomFric === 0 ? 'none' : 'linear';
      linearDragR = bottomFric;
    } else if (rug !== undefined && rug > 0) {
      frictionScheme = 'loglaw_matlab';
      roughnessLb = rug;
    }

    invertedBarometer = Boolean(getBoolKey(hydroDoc.keys, 'IMPOSE_INVERTED_BAROMETER'));

    // Check `<begin_waterlevel>` time series first (used in Litter_Beaching)
    const wlBlock = hydroDoc.blocks.find((b) => b.tag.replace(/_/g, '') === 'waterlevel');
    if (wlBlock) {
      const wl = extractPropertySeries(
        wlBlock,
        archive,
        exeBase,
        parentDir(hydroFile.path),
        startMs,
        warnings,
        deferredStage2,
      );
      if (wl.timesSec && wl.values && openEdges.length > 0) {
        tidalForcing = {
          mode: 'timeseries',
          refLevelM: 0,
          seriesTimesSec: wl.timesSec,
          seriesEtaM: wl.values,
          edges: openEdges,
        };
        mapped.push(
          `Open-boundary water level time series (${wl.timesSec.length} samples) -> [${openEdges.join(', ')}]`,
        );
      } else if (wl.constantVal !== undefined && wl.constantVal !== 0 && openEdges.length > 0) {
        tidalForcing = {
          mode: 'timeseries',
          refLevelM: wl.constantVal,
          seriesTimesSec: [0],
          seriesEtaM: [0],
          edges: openEdges,
        };
      }
    }

    // Check `TIDE_FILE` harmonics or time series if not already bound
    const tideFileTarget = getKeyLast(hydroDoc.keys, 'TIDE_FILE');
    if (!tidalForcing && tideFileTarget && openEdges.length > 0) {
      if (checkHdfReference(tideFileTarget)) {
        deferredStage2.push(`HDF5 tidal forcing "${tideFileTarget}" deferred to Stage 2`);
      } else {
        const tideFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), tideFileTarget);
        if (tideFile) {
          const tDoc = parseEnterData(tideFile.text);
          const gaugeBlk = tDoc.blocks.find((b) => b.tag === 'gauge');
          if (gaugeBlk) {
            const harmonic = parseHarmonicGaugeBlock(gaugeBlk);
            if (harmonic) {
              harmonic.edges = openEdges;
              tidalForcing = harmonic;
              mapped.push(
                `Tidal harmonics (${harmonic.constituents?.map((c) => c.name).join(', ')}) -> [${openEdges.join(', ')}]`,
              );
            }
          } else {
            const ts = parseMohidTimeSerie(tideFile.text, startMs);
            if (ts && ts.columns[0].length >= 2) {
              tidalForcing = {
                mode: 'timeseries',
                refLevelM: 0,
                seriesTimesSec: ts.timesSec,
                seriesEtaM: ts.columns.map((r) => r[1]),
                edges: openEdges,
              };
              mapped.push(`Tidal time series "${tideFile.path}" -> [${openEdges.join(', ')}]`);
            }
          }
        } else {
          warnings.push(`Referenced TIDE_FILE not found: ${tideFileTarget}`);
        }
      }
    }

    // Operational default note (FES2014 external atlas)
    if (!tidalForcing && getBoolKey(hydroDoc.keys, 'OPERATIONAL_MODEL_DEFAULT') === false) {
      deferredStage2.push('External FES2014 astronomical tide synthesis not bundled in ZIP');
    }

    // Check `TIME_SERIE_LOCATION` -> `mooringProbes`
    const tsLocTarget = getKeyLast(hydroDoc.keys, 'TIME_SERIE_LOCATION');
    if (tsLocTarget && getBoolKey(hydroDoc.keys, 'TIME_SERIE') !== false) {
      const tsLocFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), tsLocTarget);
      if (tsLocFile) {
        const locDoc = parseEnterData(tsLocFile.text);
        const tsStations = locDoc.blocks.filter((b) => b.tag.includes('timeserie'));
        const probes: MooringProbeV3[] = [];
        for (const st of tsStations) {
          const name = getKeyLast(st.keys, 'NAME') ?? `Probe-${probes.length + 1}`;
          const locI = getNumberKey(st.keys, 'LOCALIZATION_I');
          const locJ = getNumberKey(st.keys, 'LOCALIZATION_J');
          if (locI !== undefined && locJ !== undefined) {
            const iy = Math.max(0, Math.min(gridMeta.ny - 1, Math.round(locI - 1)));
            const ix = Math.max(0, Math.min(gridMeta.nx - 1, Math.round(locJ - 1)));
            probes.push({ name, ix, iy });
          } else {
            const cx = getNumberKey(st.keys, 'COORD_X');
            const cy = getNumberKey(st.keys, 'COORD_Y');
            if (cx !== undefined && cy !== undefined) {
              const cell = coordToGridCell(cx, cy, gridMeta);
              if (cell.inBounds) {
                probes.push({ name, ix: cell.ix, iy: cell.iy });
              } else {
                warnings.push(
                  `Mooring "${name}" (${cx}, ${cy}) lies outside bathymetry domain bounds and was skipped.`,
                );
              }
            }
          }
        }
        if (probes.length > 0) {
          mooringProbes = probes;
          mapped.push(`${probes.length} mooring probe(s) mapped from "${tsLocFile.path}"`);
        }
      }
    }

    // Check `BOXES_FILE` / `BOXFLUXES`
    const boxesTarget = getKeyLast(hydroDoc.keys, 'BOXES_FILE');
    if (boxesTarget) {
      const boxesFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), boxesTarget);
      if (boxesFile) {
        const bDoc = parseEnterData(boxesFile.text);
        const polys = bDoc.blocks.filter((b) => b.tag.includes('polygon'));
        const parsedBoxes: FluxBoxPolygonV3[] = [];
        for (const p of polys) {
          const id = Math.round(getNumberKey(p.keys, 'ID') ?? parsedBoxes.length + 1);
          const name = getKeyLast(p.keys, 'NAME') ?? `Box ${id}`;
          const verticesXY: [number, number][] = [];
          for (const line of p.rawLines) {
            if (line.includes(':')) continue;
            const nums = line.trim().split(/\s+/).map(Number);
            if (nums.length >= 2 && Number.isFinite(nums[0]) && Number.isFinite(nums[1])) {
              verticesXY.push(coordToLocalMeters(nums[0], nums[1], gridMeta));
            }
          }
          if (verticesXY.length >= 3) {
            parsedBoxes.push({ id, name, verticesXY });
          }
        }
        if (parsedBoxes.length > 0) {
          fluxBoxes = parsedBoxes;
          mapped.push(`${parsedBoxes.length} flux-box polygon(s) mapped from "${boxesFile.path}"`);
        }
      }
    }
  }

  // 6. Atmosphere (`SURF_DAT`)
  let windEnabled = false;
  let uWindConst = 0;
  let vWindConst = 0;
  let atmosphereSeries: AtmosphereSeriesV3 | undefined;

  const surfTarget = getKeyLast(nomDoc.keys, 'SURF_DAT');
  const surfFile =
    surfTarget && !checkHdfReference(surfTarget)
      ? lookupArchiveFile(archive, exeBase, nomDir, surfTarget)
      : null;
  if (surfFile) {
    const surfDoc = parseEnterData(surfFile.text);
    const props = surfDoc.blocks.filter((b) => b.tag === 'property');
    let uSeries: { timesSec: number[]; values: number[] } | undefined;
    let vSeries: { timesSec: number[]; values: number[] } | undefined;
    let pSeries: { timesSec: number[]; values: number[] } | undefined;

    for (const pb of props) {
      const pname = (getKeyLast(pb.keys, 'NAME') ?? '').toLowerCase();
      const extracted = extractPropertySeries(
        pb,
        archive,
        exeBase,
        parentDir(surfFile.path),
        startMs,
        warnings,
        deferredStage2,
      );

      if (pname === 'wind velocity') {
        if (extracted.constantVec && extracted.constantVec.length >= 2) {
          uWindConst = extracted.constantVec[0];
          vWindConst = extracted.constantVec[1];
          windEnabled = windEnabled || uWindConst !== 0 || vWindConst !== 0;
        }
      } else if (pname.includes('wind velocity x')) {
        if (extracted.timesSec && extracted.values) {
          uSeries = { timesSec: extracted.timesSec, values: extracted.values };
        } else if (extracted.constantVal !== undefined) {
          uWindConst = extracted.constantVal;
          windEnabled = windEnabled || uWindConst !== 0;
        }
      } else if (pname.includes('wind velocity y')) {
        if (extracted.timesSec && extracted.values) {
          vSeries = { timesSec: extracted.timesSec, values: extracted.values };
        } else if (extracted.constantVal !== undefined) {
          vWindConst = extracted.constantVal;
          windEnabled = windEnabled || vWindConst !== 0;
        }
      } else if (pname.includes('atmospheric pressure')) {
        const units = (getKeyLast(pb.keys, 'UNITS') ?? 'Pa').toLowerCase();
        const scalePa = units.includes('atm') ? 101_325.0 : units.includes('hpa') || units.includes('mb') ? 100.0 : 1.0;
        if (extracted.timesSec && extracted.values) {
          pSeries = {
            timesSec: extracted.timesSec,
            values: extracted.values.map((v) => v * scalePa),
          };
        } else if (extracted.constantVal !== undefined && invertedBarometer) {
          pSeries = { timesSec: [0], values: [extracted.constantVal * scalePa] };
        }
      }
    }

    if (uSeries || vSeries || (pSeries && invertedBarometer)) {
      const times = uSeries?.timesSec ?? vSeries?.timesSec ?? pSeries!.timesSec;
      atmosphereSeries = {
        timesSec: times,
        uWindMs: uSeries ? uSeries.values : times.map(() => uWindConst),
        vWindMs: vSeries ? vSeries.values : times.map(() => vWindConst),
        ...(pSeries ? { pressurePa: pSeries.values } : {}),
        invertedBarometer,
        refPressurePa: 101325.0,
      };
      mapped.push(
        `Time-varying atmosphere series (${times.length} points${invertedBarometer ? ', inverted barometer ON' : ''})`,
      );
    } else if (windEnabled) {
      mapped.push(`Constant surface wind (${uWindConst}, ${vWindConst} m/s)`);
    }
  } else if (checkHdfReference(surfTarget)) {
    deferredStage2.push(`HDF5 meteorological forcing "${surfTarget}" deferred to Stage 2 / h5wasm`);
  }

  // 7. River Discharges (`DISCHARG`)
  const riverDischarges: RiverDischargeV3[] = [];
  const dischTarget = getKeyLast(nomDoc.keys, 'DISCHARG');
  const dischFile = dischTarget ? lookupArchiveFile(archive, exeBase, nomDir, dischTarget) : null;
  if (dischFile) {
    const dischDoc = parseEnterData(dischFile.text);
    const defaultSlowStart = getNumberKey(dischDoc.keys, 'SLOW_START') ?? 0;
    const dBlocks = dischDoc.blocks.filter((b) => b.tag.includes('discharge'));
    for (let idx = 0; idx < dBlocks.length; idx++) {
      const db = dBlocks[idx];
      const name = getKeyLast(db.keys, 'NAME') ?? `Discharge-${idx + 1}`;
      const slowStartSec = getNumberKey(db.keys, 'SLOW_START') ?? defaultSlowStart;
      const isOutflow = Boolean(getBoolKey(db.keys, 'IS_OUTFLOW'));

      let ix: number | null = null;
      let iy: number | null = null;
      let inBounds = true;

      const jCell = getNumberKey(db.keys, 'J_CELL');
      const iCell = getNumberKey(db.keys, 'I_CELL');
      if (jCell !== undefined && iCell !== undefined) {
        ix = Math.max(0, Math.min(gridMeta.nx - 1, Math.round(jCell - 1)));
        iy = Math.max(0, Math.min(gridMeta.ny - 1, Math.round(iCell - 1)));
      } else {
        const cx = getNumberKey(db.keys, 'COORD_X');
        const cy = getNumberKey(db.keys, 'COORD_Y');
        if (cx !== undefined && cy !== undefined) {
          const cell = coordToGridCell(cx, cy, gridMeta);
          ix = cell.ix;
          iy = cell.iy;
          inBounds = cell.inBounds;
          if (!inBounds) {
            warnings.push(
              `River discharge "${name}" at (${cx}, ${cy}) is outside the bathymetry grid bounds and was skipped.`,
            );
          }
        }
      }

      if (ix === null || iy === null || !inBounds) continue;

      let timesSec = [0];
      let flowM3S = [getNumberKey(db.keys, 'DEFAULT_FLOW_VALUE') ?? 0];
      const dbFile = getKeyLast(db.keys, 'DATA_BASE_FILE');
      const flowCol = Math.max(1, Math.round(getNumberKey(db.keys, 'FLOW_COLUMN') ?? 2));
      if (dbFile) {
        const flowTsFile = lookupArchiveFile(archive, exeBase, parentDir(dischFile.path), dbFile);
        if (flowTsFile) {
          const ts = parseMohidTimeSerie(flowTsFile.text, startMs);
          if (ts && ts.columns[0].length >= flowCol) {
            timesSec = ts.timesSec;
            flowM3S = ts.columns.map((r) => r[flowCol - 1]);
          }
        } else {
          warnings.push(`Discharge flow series file not found: ${dbFile}`);
        }
      }

      // Optional nested scalar tracer concentration (`<<beginproperty>>`)
      let tracerConc: number[] | undefined;
      if (db.children.length > 0) {
        const prop = db.children[0];
        const tsCol = Math.max(
          1,
          Math.round(
            getNumberKey(prop.keys, 'TIME_SERIE_COLUMN') ?? getNumberKey(prop.keys, 'DATA_COLUMN') ?? 2,
          ),
        );
        const propFileTarget = getKeyLast(prop.keys, 'FILENAME');
        const propDef = getNumberKey(prop.keys, 'DEFAULTVALUE');
        if (propFileTarget) {
          const pFile = lookupArchiveFile(archive, exeBase, parentDir(dischFile.path), propFileTarget);
          const ts = pFile ? parseMohidTimeSerie(pFile.text, startMs) : null;
          if (ts && ts.columns[0].length >= tsCol) {
            // Interpolate onto flow times if distinct or use direct default if scalar length differs
            tracerConc = ts.columns.map((r) => r[tsCol - 1]);
            timesSec = ts.timesSec.length === tracerConc.length && timesSec.length <= 2 ? ts.timesSec : timesSec;
          }
        }
        if (!tracerConc && propDef !== undefined) {
          tracerConc = timesSec.map(() => propDef);
        }
      }

      riverDischarges.push({
        id: `mohid-disch-${idx + 1}`,
        name,
        ix,
        iy,
        slowStartSec,
        isOutflow,
        timesSec,
        flowM3S,
        ...(tracerConc ? { tracerConc } : {}),
      });
    }
    if (riverDischarges.length > 0) {
      mapped.push(`${riverDischarges.length} river discharge(s) mapped from "${dischFile.path}"`);
    }
  }

  // 8. Latitude-derived Coriolis & CFL Safety Guard
  const latRad = (gridMeta.latitude * Math.PI) / 180;
  const f0 = 2 * OMEGA_EARTH * Math.sin(latRad);
  const beta = (2 * OMEGA_EARTH * Math.cos(latRad)) / EARTH_RADIUS_M;

  const integrator = options.integrator ?? 'semi_implicit_adi';
  const tideMax = tidalForcing
    ? Math.max(
        Math.abs(tidalForcing.refLevelM),
        ...(tidalForcing.seriesEtaM ?? [0]).map((v) => Math.abs(v + tidalForcing!.refLevelM)),
        ...(tidalForcing.constituents ?? []).map((c) => Math.abs(c.amplitudeM)),
      )
    : 0;
  const hMax = Math.max(1, gridMeta.maxWetDepthM + tideMax);
  const g = 9.81;
  const cMax = Math.sqrt(g * hMax);
  const minGrid = Math.max(1e-3, Math.min(gridMeta.dxM, gridMeta.dyM));
  const invD = Math.sqrt(1 / (gridMeta.dxM * gridMeta.dxM) + 1 / (gridMeta.dyM * gridMeta.dyM));

  let dt = mohidDt;
  const rawCfl = (cMax * dt) / minGrid;
  const rawCfl2d = cMax * dt * invD;

  if (integrator === 'semi_implicit_adi') {
    if (rawCfl > 10.0) {
      dt = roundSafeDt((7.5 * minGrid) / cMax);
      approximated.push(
        `Clamped MOHID DT=${mohidDt}s (ADI CFL=${rawCfl.toFixed(1)}) -> dt=${dt}s (CFL=${((cMax * dt) / minGrid).toFixed(2)}) for phase accuracy`,
      );
    }
  } else {
    if (rawCfl > 0.45 || rawCfl2d > 0.65) {
      dt = roundSafeDt((0.4 * minGrid) / cMax);
      approximated.push(
        `Explicit CFL guard clamped MOHID DT=${mohidDt}s (CFL=${rawCfl.toFixed(2)}) -> dt=${dt}s (CFL=${((cMax * dt) / minGrid).toFixed(2)})`,
      );
    }
  }

  const durSec =
    startMs !== null && endMs !== null && endMs > startMs ? (endMs - startMs) / 1000 : dt * 300;
  const maxCap = options.maxStepsCap && options.maxStepsCap > 0 ? options.maxStepsCap : 20000;
  const numSteps = Math.max(10, Math.min(maxCap, Math.round(durSec / dt)));

  const bundleName = options.bundleName ?? 'mohid-bundle.zip';
  const dedupe = (items: string[]) => Array.from(new Set(items));
  const report: MohidImportReport = {
    bundleName,
    selectedLevel: chosen.levelName,
    stageMode,
    mapped: dedupe(mapped),
    approximated: dedupe(approximated),
    deferredStage2: dedupe(deferredStage2),
    warnings: dedupe(warnings),
  };

  const scenario: ScenarioConfig = {
    schemaVersion: 'shel-scenario/v1',
    id: `mohid-${bundleName.replace(/[^a-zA-Z0-9]+/g, '-').replace(/^-|-$/g, '').toLowerCase() || 'import'}`,
    name: `MOHID: ${chosen.levelName} (${bundleName})`,
    description: `Imported Stage 1 2D barotropic configuration from MOHID bundle "${bundleName}" [${chosen.nomfichPath}].`,
    grid: {
      nx: gridMeta.nx,
      ny: gridMeta.ny,
      dx: Number(gridMeta.dxM.toFixed(3)),
      dy: Number(gridMeta.dyM.toFixed(3)),
      xOrigin: 0,
      yOrigin: 0,
    },
    time: {
      dt,
      numSteps,
      asselinNu: 0.1,
      integrator,
    },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: {
        enabled: coriolisEnabled,
        mode: 'f_plane',
        f0,
        beta,
        latitudeDeg: gridMeta.latitude,
      },
      viscosity: {
        enabled: viscosityEnabled,
        nu: viscosityNu,
        scheme: 'laplacian_matlab',
        noslipWallStress: false,
      },
      advection: {
        enabled: true,
        scheme: 'centered_flux_matlab',
      },
      bottomFriction: {
        scheme: frictionScheme,
        linearDragR,
        roughnessLb,
        karman: 0.4,
      },
      wind: {
        enabled: windEnabled,
        scheme: 'matlab_piecewise',
        uWind: uWindConst,
        vWind: vWindConst,
        rhoAir: 1.225,
      },
    },
    boundaryConditions: {
      openBoundaryNumerics: 'matlab',
      noslipWalls: true,
      sides,
    },
    wettingDrying: {
      enabled: gridMeta.hasIntertidalCells,
      hDry: 0.05,
      hMin: 1e-4,
      dragRampDepth: 0.25,
    },
    bathymetry: {
      preset: 'custom',
      params: { depth0: Math.max(10, Math.round(gridMeta.maxWetDepthM)) },
      customDepth: gridMeta.depth,
    },
    bathymetryMeta: {
      sourceName: `${bundleName} :: ${chosen.levelName}`,
      format: 'mohid_griddata_2d',
      ...(gridMeta.isGeographic
        ? {
            lonMinDeg: gridMeta.origX,
            lonMaxDeg: gridMeta.origX + gridMeta.nx * gridMeta.dxDegOrUnit,
            latMinDeg: gridMeta.origY,
            latMaxDeg: gridMeta.origY + gridMeta.ny * gridMeta.dyDegOrUnit,
          }
        : {}),
      verticalOffsetM: 0,
      landThresholdM: 0,
    },
    initialElevation: {
      preset: 'flat',
      params: { eta0: 0 },
    },
    initialVelocity: {
      preset: 'zero',
      params: {},
    },
    tracer: {
      enabled: riverDischarges.some((r) => Array.isArray(r.tracerConc)),
      diffusivityK: 10.0,
      initPreset: 'cylinder',
      params: { amp: 0 },
    },
    ...(epochStartIso ? { epochStartIso } : {}),
    ...(tidalForcing ? { tidalForcing } : {}),
    ...(atmosphereSeries ? { atmosphereSeries } : {}),
    ...(riverDischarges.length > 0 ? { riverDischarges } : {}),
    ...(fluxBoxes && fluxBoxes.length > 0 ? { fluxBoxes } : {}),
    ...(mooringProbes && mooringProbes.length > 0 ? { mooringProbes } : {}),
    ...(waterQualityCfg ? { waterQuality: waterQualityCfg } : {}),
    mohidImportReport: report,
  };

  return { scenario, report, levels };
}

/** Unpack a `.zip` ArrayBuffer/Uint8Array and import the selected MOHID project level. */
export async function importMohidZip(
  buffer: ArrayBuffer | Uint8Array,
  options: MohidImportOptions = {},
): Promise<MohidImportResult> {
  const archive = await readZipArchive(buffer);
  return importMohidVirtualFs(archive, options);
}
