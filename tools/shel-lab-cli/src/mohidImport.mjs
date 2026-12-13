/**
 * Native MOHID Project ZIP / Directory Importer -> SHEL ScenarioConfig (`CONTRACTS_V3`).
 * Zero-dependency Node.js ESM implementation (`node:zlib` + `node:fs`), byte-compatible
 * with `src/web-lab/src/features/mohid-import/`.
 */

import fs from 'node:fs';
import path from 'node:path';
import zlib from 'node:zlib';
import { createDefaultSide } from './presets.mjs';
import { roundSafeDt } from './physics.mjs';

const OMEGA_EARTH = 7.292115e-5;
const EARTH_RADIUS_M = 6.371e6;
const METERS_PER_DEG_LAT = 111_320.0;

const STANDARD_OMEGA_RAD_S = {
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

export function normalizeZipPath(rawPath) {
  return String(rawPath)
    .replace(/\\/g, '/')
    .replace(/^(\.\/)+/, '')
    .replace(/^\/+/, '')
    .replace(/\/{2,}/g, '/');
}

export function decodeMohidText(bytes) {
  const u8 = bytes instanceof Uint8Array ? bytes : new Uint8Array(bytes);
  const hasBom = u8.length >= 3 && u8[0] === 0xef && u8[1] === 0xbb && u8[2] === 0xbf;
  const slice = hasBom ? u8.subarray(3) : u8;
  try {
    return new TextDecoder('utf-8', { fatal: true }).decode(slice);
  } catch {
    return new TextDecoder('windows-1252').decode(slice);
  }
}

export function indexVirtualFiles(entries) {
  const files = new Map();
  const lowerIndex = new Map();
  for (const [rawPath, data] of entries) {
    const norm = normalizeZipPath(rawPath);
    if (!norm || norm.endsWith('/') || norm.startsWith('__MACOSX/')) continue;
    const u8 = data instanceof Uint8Array ? data : new Uint8Array(data);
    files.set(norm, u8);
    lowerIndex.set(norm.toLowerCase(), norm);
  }
  return { files, lowerIndex };
}

export function readZipArchiveSync(input) {
  const u8 = input instanceof Uint8Array ? input : new Uint8Array(input);
  const view = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);

  const minOffset = Math.max(0, u8.byteLength - 65557);
  let eocdOffset = -1;
  for (let i = u8.byteLength - 22; i >= minOffset; i--) {
    if (view.getUint32(i, true) === 0x06054b50) {
      const commentLen = view.getUint16(i + 20, true);
      if (i + 22 + commentLen <= u8.byteLength) {
        eocdOffset = i;
        break;
      }
    }
  }
  if (eocdOffset < 0) {
    throw new Error('Invalid ZIP archive: End of Central Directory record not found.');
  }

  const totalEntries = view.getUint16(eocdOffset + 10, true);
  const cdOffset = view.getUint32(eocdOffset + 16, true);
  if (cdOffset >= u8.byteLength) {
    throw new Error('Invalid ZIP archive: Central Directory offset out of bounds.');
  }

  const utf8Decoder = new TextDecoder('utf-8');
  const entries = [];
  let ptr = cdOffset;

  for (let idx = 0; idx < totalEntries; idx++) {
    if (ptr + 46 > u8.byteLength || view.getUint32(ptr, true) !== 0x02014b50) {
      throw new Error(`Invalid ZIP Central Directory header at entry ${idx}.`);
    }
    const compressionMethod = view.getUint16(ptr + 10, true);
    const compressedSize = view.getUint32(ptr + 20, true);
    const fileNameLen = view.getUint16(ptr + 28, true);
    const extraLen = view.getUint16(ptr + 30, true);
    const commentLen = view.getUint16(ptr + 32, true);
    const localHeaderOffset = view.getUint32(ptr + 42, true);

    const fileName = utf8Decoder.decode(u8.subarray(ptr + 46, ptr + 46 + fileNameLen));
    ptr += 46 + fileNameLen + extraLen + commentLen;

    const norm = normalizeZipPath(fileName);
    if (!norm || norm.endsWith('/') || norm.startsWith('__MACOSX/')) continue;

    if (
      localHeaderOffset + 30 > u8.byteLength ||
      view.getUint32(localHeaderOffset, true) !== 0x04034b50
    ) {
      throw new Error(`Invalid ZIP Local File Header for "${fileName}".`);
    }
    const lhNameLen = view.getUint16(localHeaderOffset + 26, true);
    const lhExtraLen = view.getUint16(localHeaderOffset + 28, true);
    const dataStart = localHeaderOffset + 30 + lhNameLen + lhExtraLen;
    const dataEnd = dataStart + compressedSize;
    if (dataEnd > u8.byteLength) {
      throw new Error(`Truncated ZIP entry data for "${fileName}".`);
    }
    const payload = u8.subarray(dataStart, dataEnd);
    if (compressionMethod === 0) {
      entries.push([norm, payload.slice()]);
    } else if (compressionMethod === 8) {
      entries.push([norm, new Uint8Array(zlib.inflateRawSync(payload))]);
    } else {
      throw new Error(
        `Unsupported ZIP compression method (${compressionMethod}) for "${fileName}".`,
      );
    }
  }

  return indexVirtualFiles(entries);
}

const CRC32_TABLE = (() => {
  const table = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    let c = i;
    for (let k = 0; k < 8; k++) c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    table[i] = c >>> 0;
  }
  return table;
})();

function crc32(bytes) {
  let crc = 0xffffffff;
  for (let i = 0; i < bytes.length; i++) crc = CRC32_TABLE[(crc ^ bytes[i]) & 0xff] ^ (crc >>> 8);
  return (crc ^ 0xffffffff) >>> 0;
}

export function createStoredZip(filesObj) {
  const utf8Encoder = new TextEncoder();
  const localParts = [];
  const cdParts = [];
  let offset = 0;
  let count = 0;

  for (const [rawName, content] of Object.entries(filesObj)) {
    const name = normalizeZipPath(rawName);
    const nameBytes = utf8Encoder.encode(name);
    const data = typeof content === 'string' ? utf8Encoder.encode(content) : new Uint8Array(content);
    const checksum = crc32(data);

    const lh = new Uint8Array(30 + nameBytes.length);
    const lhv = new DataView(lh.buffer);
    lhv.setUint32(0, 0x04034b50, true);
    lhv.setUint16(4, 20, true);
    lhv.setUint16(8, 0, true);
    lhv.setUint16(12, 0x5421, true);
    lhv.setUint32(14, checksum, true);
    lhv.setUint32(18, data.length, true);
    lhv.setUint32(22, data.length, true);
    lhv.setUint16(26, nameBytes.length, true);
    lh.set(nameBytes, 30);

    const cd = new Uint8Array(46 + nameBytes.length);
    const cdv = new DataView(cd.buffer);
    cdv.setUint32(0, 0x02014b50, true);
    cdv.setUint16(4, 20, true);
    cdv.setUint16(6, 20, true);
    cdv.setUint16(14, 0x5421, true);
    cdv.setUint32(16, checksum, true);
    cdv.setUint32(20, data.length, true);
    cdv.setUint32(24, data.length, true);
    cdv.setUint16(28, nameBytes.length, true);
    cdv.setUint32(42, offset, true);
    cd.set(nameBytes, 46);

    localParts.push(lh, data);
    cdParts.push(cd);
    offset += lh.length + data.length;
    count++;
  }

  let cdSize = 0;
  for (const c of cdParts) cdSize += c.length;
  const eocd = new Uint8Array(22);
  const eocdv = new DataView(eocd.buffer);
  eocdv.setUint32(0, 0x06054b50, true);
  eocdv.setUint16(8, count, true);
  eocdv.setUint16(10, count, true);
  eocdv.setUint32(12, cdSize, true);
  eocdv.setUint32(16, offset, true);

  const out = new Uint8Array(offset + cdSize + 22);
  let pos = 0;
  for (const p of localParts) {
    out.set(p, pos);
    pos += p.length;
  }
  for (const c of cdParts) {
    out.set(c, pos);
    pos += c.length;
  }
  out.set(eocd, pos);
  return out;
}

export function readDirectoryToVirtualFs(rootDir) {
  const entries = [];
  const skipExts = new Set(['.hdf', '.hdf5', '.exe', '.dll', '.lib', '.o', '.mod', '.pdf', '.docx']);
  const walk = (curr, relPrefix) => {
    for (const dirent of fs.readdirSync(curr, { withFileTypes: true })) {
      if (dirent.name.startsWith('.')) continue;
      const abs = path.join(curr, dirent.name);
      const rel = relPrefix ? `${relPrefix}/${dirent.name}` : dirent.name;
      if (dirent.isDirectory()) {
        if (dirent.name === '__MACOSX' || dirent.name === 'res') continue;
        walk(abs, rel);
      } else if (dirent.isFile()) {
        const ext = path.extname(dirent.name).toLowerCase();
        if (skipExts.has(ext)) continue;
        entries.push([rel, new Uint8Array(fs.readFileSync(abs))]);
      }
    }
  };
  walk(path.resolve(rootDir), '');
  return indexVirtualFiles(entries);
}

// ---- EnterData parser ----

function stripMohidComment(line) {
  const bang = line.indexOf('!');
  return (bang >= 0 ? line.slice(0, bang) : line).trim();
}

function addKey(map, key, val) {
  const norm = key.trim().toUpperCase();
  if (!norm) return;
  const list = map.get(norm);
  if (list) list.push(val.trim());
  else map.set(norm, [val.trim()]);
}

function parseKeyVal(line) {
  const colon = line.indexOf(':');
  if (colon <= 0) return null;
  const key = line.slice(0, colon).trim();
  if (!key || /\s{2,}/.test(key)) return null;
  return [key, line.slice(colon + 1).trim()];
}

export function parseEnterData(text) {
  const doc = { keys: new Map(), blocks: [], rawLines: [] };
  const stack = [];
  for (const rawLine of text.split(/\r?\n/)) {
    const clean = stripMohidComment(rawLine);
    if (!clean) continue;

    const dblBegin = clean.match(/^<<\s*begin([a-z0-9_\- ]+?)\s*>>$/i);
    if (dblBegin) {
      stack.push({
        block: { tag: dblBegin[1].replace(/^_+/, '').trim().toLowerCase(), keys: new Map(), rawLines: [], children: [] },
        doubleAngle: true,
      });
      continue;
    }
    const dblEnd = clean.match(/^<<\s*end([a-z0-9_\- ]+?)\s*>>$/i);
    if (dblEnd) {
      const top = stack[stack.length - 1];
      if (top && top.doubleAngle) {
        stack.pop();
        if (stack.length > 0) stack[stack.length - 1].block.children.push(top.block);
        else doc.blocks.push(top.block);
      }
      continue;
    }
    const sglBegin = clean.match(/^<\s*begin([a-z0-9_\- ]+?)\s*>$/i);
    if (sglBegin && !clean.startsWith('<<')) {
      stack.push({
        block: { tag: sglBegin[1].replace(/^_+/, '').trim().toLowerCase(), keys: new Map(), rawLines: [], children: [] },
        doubleAngle: false,
      });
      continue;
    }
    const sglEnd = clean.match(/^<\s*end([a-z0-9_\- ]+?)\s*>$/i);
    if (sglEnd && !clean.startsWith('<<')) {
      const top = stack[stack.length - 1];
      if (top && !top.doubleAngle) {
        stack.pop();
        if (stack.length > 0) stack[stack.length - 1].block.children.push(top.block);
        else doc.blocks.push(top.block);
      }
      continue;
    }

    if (stack.length > 0) {
      const curr = stack[stack.length - 1].block;
      curr.rawLines.push(clean);
      const kv = parseKeyVal(clean);
      if (kv) addKey(curr.keys, kv[0], kv[1]);
    } else {
      doc.rawLines.push(clean);
      const kv = parseKeyVal(clean);
      if (kv) addKey(doc.keys, kv[0], kv[1]);
    }
  }
  while (stack.length > 0) {
    const popped = stack.pop();
    if (stack.length > 0) stack[stack.length - 1].block.children.push(popped.block);
    else doc.blocks.push(popped.block);
  }
  return doc;
}

function getKeyLast(keys, key) {
  const vals = keys.get(key.toUpperCase());
  return vals && vals.length > 0 ? vals[vals.length - 1] : undefined;
}

function getNumberKey(keys, key) {
  const raw = getKeyLast(keys, key);
  if (raw === undefined) return undefined;
  const n = Number(raw.trim().split(/[\s,;]+/)[0]);
  return Number.isFinite(n) ? n : undefined;
}

function getNumbersKey(keys, key) {
  const raw = getKeyLast(keys, key);
  if (!raw) return [];
  return raw
    .trim()
    .split(/[\s,;]+/)
    .map(Number)
    .filter((n) => Number.isFinite(n));
}

function getBoolKey(keys, key) {
  const raw = getKeyLast(keys, key);
  if (raw === undefined) return undefined;
  const tok = raw.trim().toLowerCase().split(/\s+/)[0];
  if (tok === '1' || tok === 'true' || tok === '.true.') return true;
  if (tok === '0' || tok === 'false' || tok === '.false.') return false;
  return undefined;
}

function parseMohidDateToUtcMs(raw) {
  if (!raw) return null;
  const nums = raw
    .trim()
    .split(/[\s/:\-T]+/)
    .map(Number)
    .filter((n) => Number.isFinite(n));
  if (nums.length < 3) return null;
  const [y, m, d, hh = 0, mm = 0, ss = 0] = nums;
  if (y < 1800 || y > 2200 || m < 1 || m > 12 || d < 1 || d > 31) return null;
  return Date.UTC(y, m - 1, d, hh, mm, ss);
}

function unitScaleSeconds(unitsRaw) {
  const u = (unitsRaw ?? 'SECONDS').trim().toUpperCase();
  if (u.startsWith('DAY')) return { unit: 'DAYS', scaleSec: 86400 };
  if (u.startsWith('HOUR')) return { unit: 'HOURS', scaleSec: 3600 };
  if (u.startsWith('MIN')) return { unit: 'MINUTES', scaleSec: 60 };
  return { unit: 'SECONDS', scaleSec: 1 };
}

export function parseMohidTimeSerie(text, modelEpochUtcMs = null) {
  const doc = parseEnterData(text);
  const blk = doc.blocks.find((b) => b.tag.includes('timeserie'));
  if (!blk) return null;
  const { unit, scaleSec } = unitScaleSeconds(
    getKeyLast(blk.keys, 'TIME_UNITS') ?? getKeyLast(doc.keys, 'TIME_UNITS'),
  );
  const initMs = parseMohidDateToUtcMs(
    getKeyLast(blk.keys, 'SERIE_INITIAL_DATA') ?? getKeyLast(doc.keys, 'SERIE_INITIAL_DATA'),
  );
  const name = getKeyLast(blk.keys, 'NAME') ?? getKeyLast(doc.keys, 'NAME') ?? 'TimeSerie';
  const epochShiftSec = initMs !== null && modelEpochUtcMs !== null ? (initMs - modelEpochUtcMs) / 1000 : 0;

  const timesSec = [];
  const columns = [];
  for (const line of blk.rawLines) {
    if (line.includes(':')) continue;
    const parts = line.trim().split(/\s+/).map(Number);
    if (parts.length < 2 || parts.some((v) => !Number.isFinite(v))) continue;

    if (
      parts.length >= 7 &&
      parts[0] >= 1800 &&
      parts[0] <= 2200 &&
      Number.isInteger(parts[0]) &&
      parts[1] >= 1 &&
      parts[1] <= 12 &&
      Number.isInteger(parts[1]) &&
      parts[2] >= 1 &&
      parts[2] <= 31 &&
      Number.isInteger(parts[2])
    ) {
      const rowMs = Date.UTC(parts[0], parts[1] - 1, parts[2], parts[3], parts[4], parts[5]);
      const tSec =
        modelEpochUtcMs !== null
          ? (rowMs - modelEpochUtcMs) / 1000
          : initMs !== null
            ? (rowMs - initMs) / 1000
            : rowMs / 1000;
      timesSec.push(tSec);
      columns.push([tSec, ...parts.slice(6)]);
    } else {
      const tSec = parts[0] * scaleSec + epochShiftSec;
      const rowCols = parts.slice(0);
      rowCols[0] = tSec;
      timesSec.push(tSec);
      columns.push(rowCols);
    }
  }
  if (timesSec.length === 0) return null;
  return { name, timeUnits: unit, initialDateUtcMs: initMs, timesSec, columns };
}

function parentDir(normPath) {
  const idx = normPath.lastIndexOf('/');
  return idx >= 0 ? normPath.slice(0, idx) : '';
}

function resolvePosix(baseDir, relPath) {
  const cleanRel = relPath.replace(/\\/g, '/').trim();
  const isAbs = cleanRel.startsWith('/');
  const combined = isAbs || !baseDir ? cleanRel : `${baseDir}/${cleanRel}`;
  const out = [];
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

function lookupArchiveFile(archive, baseDir, fallbackBaseDir, rawTarget) {
  const cleaned = String(rawTarget).replace(/\\/g, '/').trim();
  if (!cleaned) return null;
  const candidates = new Set();
  candidates.add(resolvePosix(baseDir, cleaned));
  if (fallbackBaseDir && fallbackBaseDir !== baseDir) candidates.add(resolvePosix(fallbackBaseDir, cleaned));
  candidates.add(cleaned.replace(/^(\.\/)+/, '').replace(/^\/+/, ''));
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
  const baseName = cleaned.split('/').pop()?.toLowerCase();
  if (baseName) {
    const matches = [];
    for (const [lower, orig] of archive.lowerIndex.entries()) {
      if (lower.endsWith(`/${baseName}`) || lower === baseName) matches.push(orig);
    }
    if (matches.length === 1) {
      const bytes = archive.files.get(matches[0]);
      if (bytes) return { path: matches[0], text: decodeMohidText(bytes) };
    }
  }
  return null;
}

export function listMohidLevels(archive) {
  const out = [];
  for (const p of archive.files.keys()) {
    const lower = p.toLowerCase();
    const base = lower.split('/').pop() ?? '';
    if (!base.startsWith('nomfich') || !base.endsWith('.dat')) continue;
    const nomDir = parentDir(p);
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
    out.push({ nomfichPath: p, levelName, exeBaseDir });
  }
  out.sort((a, b) => {
    const aExe = a.nomfichPath.toLowerCase().endsWith('/exe/nomfich.dat') ? 0 : 1;
    const bExe = b.nomfichPath.toLowerCase().endsWith('/exe/nomfich.dat') ? 0 : 1;
    if (aExe !== bExe) return aExe - bExe;
    return a.nomfichPath.localeCompare(b.nomfichPath, undefined, { numeric: true });
  });
  return out;
}

function isGeographicCoordTip(coordTip, dxRaw, dyRaw) {
  if (coordTip === 1 || coordTip === 4) return true;
  if (coordTip !== undefined && coordTip > 0) return false;
  return dxRaw > 0 && dxRaw < 0.5 && dyRaw > 0 && dyRaw < 0.5;
}

function checkHdfReference(pathVal) {
  if (!pathVal) return false;
  const lower = pathVal.trim().toLowerCase();
  return lower.endsWith('.hdf') || lower.endsWith('.hdf5');
}

function parseHarmonicGaugeBlock(blk) {
  const refLevelM = getNumberKey(blk.keys, 'REF_LEVEL') ?? 0;
  const constituents = [];
  for (const cname of Object.keys(STANDARD_OMEGA_RAD_S)) {
    const amp = getNumberKey(blk.keys, `AMPLITUDE_${cname}`) ?? getNumberKey(blk.keys, `${cname}_AMP`);
    const phase = getNumberKey(blk.keys, `PHASE_${cname}`) ?? getNumberKey(blk.keys, `${cname}_PHASE`) ?? 0;
    if (amp !== undefined && amp !== 0) {
      constituents.push({ name: cname, amplitudeM: amp, phaseDeg: phase, omegaRadS: STANDARD_OMEGA_RAD_S[cname] });
    }
  }
  for (const child of blk.children) {
    const cname = (getKeyLast(child.keys, 'NAME') ?? child.tag).trim().toUpperCase();
    const amp = getNumberKey(child.keys, 'AMPLITUDE') ?? 0;
    const phase = getNumberKey(child.keys, 'PHASE') ?? 0;
    const omega = getNumberKey(child.keys, 'OMEGA') ?? STANDARD_OMEGA_RAD_S[cname] ?? 0;
    if (amp !== 0 && omega > 0) constituents.push({ name: cname, amplitudeM: amp, phaseDeg: phase, omegaRadS: omega });
  }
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
          constituents.push({ name: cname, amplitudeM: amp, phaseDeg: Number.isFinite(phase) ? phase : 0, omegaRadS: omega });
        }
      }
    }
  }
  return constituents.length > 0 ? { mode: 'harmonics', refLevelM, constituents, edges: [] } : null;
}

export function importMohidVirtualFs(archive, options = {}) {
  const levels = listMohidLevels(archive);
  if (levels.length === 0) {
    throw new Error('No Nomfich.dat or nomfich_*.dat routing file found in MOHID bundle.');
  }
  const chosen =
    (options.selectedLevel
      ? levels.find(
          (l) =>
            l.nomfichPath === options.selectedLevel ||
            l.levelName.toLowerCase() === options.selectedLevel.toLowerCase(),
        )
      : undefined) ?? levels[0];

  const nomDir = parentDir(chosen.nomfichPath);
  const exeBase = chosen.exeBaseDir;
  const nomDoc = parseEnterData(decodeMohidText(archive.files.get(chosen.nomfichPath)));

  const mapped = [];
  const approximated = [];
  const deferredStage2 = [];
  const warnings = [];

  const batimTarget = getKeyLast(nomDoc.keys, 'IN_BATIM');
  if (!batimTarget) throw new Error(`Nomfich "${chosen.nomfichPath}" is missing IN_BATIM.`);
  if (checkHdfReference(batimTarget)) throw new Error(`Bathymetry "${batimTarget}" is HDF5; Stage 1 requires ASCII.`);
  const batimFile = lookupArchiveFile(archive, exeBase, nomDir, batimTarget);
  if (!batimFile) throw new Error(`Referenced IN_BATIM not found: ${batimTarget}`);

  const bDoc = parseEnterData(batimFile.text);
  const ilbIub = getNumbersKey(bDoc.keys, 'ILB_IUB');
  const jlbJub = getNumbersKey(bDoc.keys, 'JLB_JUB');
  if (ilbIub.length < 2 || jlbJub.length < 2) throw new Error('Bathymetry missing ILB_IUB/JLB_JUB.');
  const ny0 = Math.max(1, Math.round(ilbIub[1] - ilbIub[0] + 1));
  const nx0 = Math.max(1, Math.round(jlbJub[1] - jlbJub[0] + 1));
  const fillVal = getNumberKey(bDoc.keys, 'FILL_VALUE') ?? -99.0;
  const coordTip = Math.round(getNumberKey(bDoc.keys, 'COORD_TIP') ?? 4);
  const originNums = getNumbersKey(bDoc.keys, 'ORIGIN');
  const origX = originNums[0] ?? 0;
  const origY = originNums[1] ?? 0;
  const latitude = getNumberKey(bDoc.keys, 'LATITUDE') ?? origY ?? 0;

  let dxUnit = getNumberKey(bDoc.keys, 'DX') ?? 0;
  let dyUnit = getNumberKey(bDoc.keys, 'DY') ?? 0;
  const xxBlock = bDoc.blocks.find((b) => b.tag === 'xx');
  const yyBlock = bDoc.blocks.find((b) => b.tag === 'yy');
  if (xxBlock) {
    const xs = xxBlock.rawLines.flatMap((l) => l.split(/\s+/)).map(Number).filter((n) => Number.isFinite(n));
    if (xs.length >= 2) dxUnit = Math.abs(xs[xs.length - 1] - xs[0]) / nx0;
  }
  if (yyBlock) {
    const ys = yyBlock.rawLines.flatMap((l) => l.split(/\s+/)).map(Number).filter((n) => Number.isFinite(n));
    if (ys.length >= 2) dyUnit = Math.abs(ys[ys.length - 1] - ys[0]) / ny0;
  }
  if (dxUnit <= 0) dxUnit = dyUnit > 0 ? dyUnit : 1000;
  if (dyUnit <= 0) dyUnit = dxUnit > 0 ? dxUnit : 1000;

  const isGeographic = isGeographicCoordTip(coordTip, dxUnit, dyUnit);
  const cosLat = Math.max(0.1, Math.cos((latitude * Math.PI) / 180));
  const dxM = isGeographic ? dxUnit * METERS_PER_DEG_LAT * cosLat : dxUnit;
  const dyM = isGeographic ? dyUnit * METERS_PER_DEG_LAT : dyUnit;

  const gridBlock = bDoc.blocks.find((b) => b.tag.includes('griddata2d'));
  if (!gridBlock) throw new Error('Bathymetry missing <BeginGridData2D>.');
  const rawVals = gridBlock.rawLines.flatMap((l) => l.trim().split(/\s+/)).filter(Boolean).map(Number);
  const expectedCount = ny0 * nx0;
  if (rawVals.length < expectedCount) {
    throw new Error(`<BeginGridData2D> expected ${expectedCount} values, got ${rawVals.length}.`);
  }
  const rawGrid = new Array(expectedCount);
  for (let k = 0; k < expectedCount; k++) {
    const v = rawVals[k];
    rawGrid[k] = !Number.isFinite(v) || v <= fillVal + 1e-5 ? -99.0 : v;
  }
  const ny = Math.max(4, ny0);
  const nx = Math.max(4, nx0);
  const depth = new Array(ny * nx);
  for (let j = 0; j < ny; j++) {
    const sj = Math.min(ny0 - 1, j);
    for (let i = 0; i < nx; i++) depth[j * nx + i] = rawGrid[sj * nx0 + Math.min(nx0 - 1, i)];
  }
  if (ny !== ny0 || nx !== nx0) {
    approximated.push(`Quasi-1D bathymetry padded from ${nx0}x${ny0} to ${nx}x${ny}.`);
  }

  let wetCount = 0;
  let hasIntertidalCells = false;
  let maxWetDepthM = 0;
  for (const d of depth) {
    if (d > 0) {
      wetCount++;
      if (d > maxWetDepthM) maxWetDepthM = d;
    } else if (d > -90) {
      hasIntertidalCells = true;
    }
  }
  mapped.push(`Bathymetry <BeginGridData2D> ${nx0}x${ny0} (${Math.round(dxM)}m x ${Math.round(dyM)}m, ${wetCount} underwater cells, COORD_TIP=${coordTip})`);

  // Clock
  let startMs = null;
  let endMs = null;
  let mohidDt = 30.0;
  let epochStartIso;
  const modelTarget = getKeyLast(nomDoc.keys, 'IN_MODEL');
  const modelFile = modelTarget ? lookupArchiveFile(archive, exeBase, nomDir, modelTarget) : null;
  if (modelFile) {
    const mDoc = parseEnterData(modelFile.text);
    startMs = parseMohidDateToUtcMs(getKeyLast(mDoc.keys, 'START'));
    endMs = parseMohidDateToUtcMs(getKeyLast(mDoc.keys, 'END'));
    const dtVal = getNumberKey(mDoc.keys, 'DT');
    if (dtVal !== undefined && dtVal > 0) mohidDt = dtVal;
    if (startMs !== null) epochStartIso = new Date(startMs).toISOString();
    if (getBoolKey(mDoc.keys, 'LAGRANGIAN')) deferredStage2.push('Lagrangian particle tracking (ModuleLagrangian -> Wave 7)');
    if (getBoolKey(mDoc.keys, 'WAVES')) deferredStage2.push('Wave coupling module (ModuleWaves -> Stage 2)');
    mapped.push(`Model clock from "${modelFile.path}" (DT=${mohidDt}s)`);
  }

  // Geometry
  let stageMode = '2d_barotropic';
  const domainTarget = getKeyLast(nomDoc.keys, 'DOMAIN');
  const domainFile = domainTarget ? lookupArchiveFile(archive, exeBase, nomDir, domainTarget) : null;
  if (domainFile) {
    const domDoc = parseEnterData(domainFile.text);
    let maxLayers = 1;
    const kinds = [];
    for (const db of domDoc.blocks.filter((b) => b.tag === 'domain')) {
      const l = getNumberKey(db.keys, 'LAYERS') ?? 1;
      const t = getKeyLast(db.keys, 'TYPE') ?? 'SIGMA';
      if (l > maxLayers) maxLayers = l;
      kinds.push(`${Math.round(l)} ${t}`);
    }
    if (maxLayers > 1) {
      stageMode = '3d_stage2_deferred';
      deferredStage2.push(`3D vertical discretization (${kinds.join(' + ')} layers in Geometry) -> Stage 1 runs 2D barotropic`);
    } else {
      mapped.push(`2D vertical domain (${kinds.join(', ') || '1 layer'})`);
    }
  }

  if (getKeyLast(nomDoc.keys, 'DISPQUAL')) deferredStage2.push('Eulerian water properties (WaterProperties -> Wave 6/8)');
  let waterQualityCfg;
  const wqTarget = getKeyLast(nomDoc.keys, 'WQDATA');
  if (wqTarget) {
    const wqFile = lookupArchiveFile(archive, exeBase, nomDir, wqTarget);
    if (wqFile) {
      const wqDoc = parseEnterData(wqFile.text);
      const num = (k) => getNumberKey(wqDoc.keys, k);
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
        ...(num('FRATIONC') !== undefined ? { phytoNcRatio: num('FRATIONC') } : {}),
        ...(num('FRATIOPC') !== undefined ? { phytoPcRatio: num('FRATIOPC') } : {}),
        ...(num('GROWMAXZ') !== undefined ? { zooGrowMax: num('GROWMAXZ') } : {}),
        ...(num('ZRATIONC') !== undefined ? { zooNcRatio: num('ZRATIONC') } : {}),
        ...(num('ZRATIOPC') !== undefined ? { zooPcRatio: num('ZRATIOPC') } : {}),
        ...(num('NITRIREF') !== undefined ? { nitriK1Ref: num('NITRIREF') } : {}),
        ...(num('NITSATCO') !== undefined ? { nitriO2Ks: num('NITSATCO') } : {}),
        ...(num('TNITCOEF') !== undefined ? { nitriTheta: num('TNITCOEF') } : {}),
        ...(num('DENITREF') !== undefined ? { denitRef: num('DENITREF') } : {}),
        ...(num('TDENCOEF') !== undefined ? { denitTheta: num('TDENCOEF') } : {}),
        ...(num('DENSATCO') !== undefined ? { denitO2Ks: num('DENSATCO') } : {}),
        ...(num('NOPREF') !== undefined ? { ponDecompRef: num('NOPREF') } : {}),
        ...(num('NMINENR') !== undefined ? { donMinRef: num('NMINENR') } : {}),
        ...(num('PPARTMIN') !== undefined ? { popDecompRef: num('PPARTMIN') } : {}),
        ...(num('PMINNR') !== undefined ? { dopMinRef: num('PMINNR') } : {}),
        ...(num('BODREF') !== undefined ? { bodRef: num('BODREF') } : {}),
        ...(num('BODCOEF') !== undefined ? { bodTheta: num('BODCOEF') } : {}),
        ...(num('BODOSSAT') !== undefined ? { bodO2Ks: num('BODOSSAT') } : {}),
        ...(num('OCRATIO') !== undefined ? { ocRatio: num('OCRATIO') } : {}),
        ...(num('NITONRAT') !== undefined ? { nit1OnRatio: num('NITONRAT') } : {}),
        ...(num('MINOXYGEN') !== undefined ? { minOxygen: num('MINOXYGEN') } : {}),
      };
      mapped.push(`WaterQuality parameters mapped from "${wqFile.path}" (${wqEnabled ? 'active' : 'opt-in on 3D preview'})`);
    } else {
      deferredStage2.push('Pelagic biogeochemistry (WaterQuality -> Wave 6)');
    }
  }
  if (getKeyLast(nomDoc.keys, 'TURB_GOTM')) deferredStage2.push('GOTM vertical turbulence (Wave 8)');

  // Boundaries
  const hasWetOnWest = Array.from({ length: ny }, (_, j) => depth[j * nx]).some((d) => d > 0);
  const hasWetOnEast = Array.from({ length: ny }, (_, j) => depth[j * nx + nx - 1]).some((d) => d > 0);
  const hasWetOnSouth = ny0 >= 4 && Array.from({ length: nx }, (_, i) => depth[i]).some((d) => d > 0);
  const hasWetOnNorth = ny0 >= 4 && Array.from({ length: nx }, (_, i) => depth[(ny - 1) * nx + i]).some((d) => d > 0);
  const mkSide = (open) => createDefaultSide(open ? 'flather' : ny0 < 4 || nx0 < 4 ? 'closed_freeslip' : 'closed_noslip');
  const sides = {
    north: mkSide(hasWetOnNorth),
    south: mkSide(hasWetOnSouth),
    east: mkSide(hasWetOnEast),
    west: mkSide(hasWetOnWest),
  };
  const openEdges = [];
  if (hasWetOnNorth) openEdges.push('north');
  if (hasWetOnSouth) openEdges.push('south');
  if (hasWetOnEast) openEdges.push('east');
  if (hasWetOnWest) openEdges.push('west');

  const coordToGridCell = (cx, cy) => {
    const fx = (cx - origX) / (dxUnit > 0 ? dxUnit : 1);
    const fy = (cy - origY) / (dyUnit > 0 ? dyUnit : 1);
    const inBounds = fx >= -0.5 && fx <= nx - 0.5 && fy >= -0.5 && fy <= ny - 0.5;
    return { ix: Math.max(0, Math.min(nx - 1, Math.floor(fx))), iy: Math.max(0, Math.min(ny - 1, Math.floor(fy))), inBounds };
  };
  const coordToLocalMeters = (cx, cy) =>
    isGeographic ? [(cx - origX) * METERS_PER_DEG_LAT * cosLat, (cy - origY) * METERS_PER_DEG_LAT] : [cx - origX, cy - origY];

  const extractProp = (pb, fallbackDir) => {
    const fit = (getKeyLast(pb.keys, 'FILE_IN_TIME') ?? 'NONE').trim().toUpperCase();
    const fn = getKeyLast(pb.keys, 'FILENAME');
    const col = Math.max(1, Math.round(getNumberKey(pb.keys, 'DATA_COLUMN') ?? 2));
    const defs = getNumbersKey(pb.keys, 'DEFAULTVALUE');
    if (fit.includes('HDF') || checkHdfReference(fn)) {
      deferredStage2.push(`Gridded HDF5 forcing "${fn ?? pb.tag}" deferred to Stage 2`);
    } else if (fit === 'TIMESERIE' && fn) {
      const f = lookupArchiveFile(archive, exeBase, fallbackDir, fn);
      if (f) {
        const ts = parseMohidTimeSerie(f.text, startMs);
        if (ts && ts.columns[0].length >= col) return { timesSec: ts.timesSec, values: ts.columns.map((r) => r[col - 1]) };
      } else {
        warnings.push(`Time series file not found: ${fn}`);
      }
    }
    return { constantVal: defs[0], constantVec: defs.length > 0 ? defs : undefined };
  };

  // Hydrodynamics
  let coriolisEnabled = Math.abs(latitude) > 0.1;
  let viscosityNu = 10.0;
  let viscosityEnabled = true;
  let linearDragR = 0.0;
  let roughnessLb = 0.01;
  let frictionScheme = 'loglaw_matlab';
  let invertedBarometer = false;
  let tidalForcing;
  let fluxBoxes;
  let mooringProbes;

  const hydroTarget = getKeyLast(nomDoc.keys, 'IN_DAD3D');
  const hydroFile = hydroTarget ? lookupArchiveFile(archive, exeBase, nomDir, hydroTarget) : null;
  if (hydroFile) {
    const hDoc = parseEnterData(hydroFile.text);
    const cor = getBoolKey(hDoc.keys, 'CORIOLIS');
    if (cor !== undefined) coriolisEnabled = cor;
    const vh = getNumberKey(hDoc.keys, 'VISCOSITY_H');
    if (vh !== undefined) {
      viscosityNu = vh;
      viscosityEnabled = vh > 0;
    }
    const bf = getNumberKey(hDoc.keys, 'BOTTOM_FRICTION');
    const rug = getNumberKey(hDoc.keys, 'RUGOSITY');
    if (bf !== undefined && bf >= 0) {
      frictionScheme = bf === 0 ? 'none' : 'linear';
      linearDragR = bf;
    } else if (rug !== undefined && rug > 0) {
      frictionScheme = 'loglaw_matlab';
      roughnessLb = rug;
    }
    invertedBarometer = Boolean(getBoolKey(hDoc.keys, 'IMPOSE_INVERTED_BAROMETER'));

    const wlBlock = hDoc.blocks.find((b) => b.tag.replace(/_/g, '') === 'waterlevel');
    if (wlBlock && openEdges.length > 0) {
      const wl = extractProp(wlBlock, parentDir(hydroFile.path));
      if (wl.timesSec && wl.values) {
        tidalForcing = { mode: 'timeseries', refLevelM: 0, seriesTimesSec: wl.timesSec, seriesEtaM: wl.values, edges: openEdges };
        mapped.push(`Open-boundary water level time series (${wl.timesSec.length} samples) -> [${openEdges.join(', ')}]`);
      }
    }

    const tideTarget = getKeyLast(hDoc.keys, 'TIDE_FILE');
    if (!tidalForcing && tideTarget && openEdges.length > 0) {
      const tFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), tideTarget);
      if (tFile) {
        const tDoc = parseEnterData(tFile.text);
        const gaugeBlk = tDoc.blocks.find((b) => b.tag === 'gauge');
        if (gaugeBlk) {
          const harm = parseHarmonicGaugeBlock(gaugeBlk);
          if (harm) {
            harm.edges = openEdges;
            tidalForcing = harm;
            mapped.push(`Tidal harmonics (${harm.constituents.map((c) => c.name).join(', ')}) -> [${openEdges.join(', ')}]`);
          }
        }
      }
    }

    const tsLocTarget = getKeyLast(hDoc.keys, 'TIME_SERIE_LOCATION');
    if (tsLocTarget && getBoolKey(hDoc.keys, 'TIME_SERIE') !== false) {
      const locFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), tsLocTarget);
      if (locFile) {
        const locDoc = parseEnterData(locFile.text);
        const probes = [];
        for (const st of locDoc.blocks.filter((b) => b.tag.includes('timeserie'))) {
          const name = getKeyLast(st.keys, 'NAME') ?? `Probe-${probes.length + 1}`;
          const li = getNumberKey(st.keys, 'LOCALIZATION_I');
          const lj = getNumberKey(st.keys, 'LOCALIZATION_J');
          if (li !== undefined && lj !== undefined) {
            probes.push({ name, ix: Math.max(0, Math.min(nx - 1, Math.round(lj - 1))), iy: Math.max(0, Math.min(ny - 1, Math.round(li - 1))) });
          } else {
            const cx = getNumberKey(st.keys, 'COORD_X');
            const cy = getNumberKey(st.keys, 'COORD_Y');
            if (cx !== undefined && cy !== undefined) {
              const cell = coordToGridCell(cx, cy);
              if (cell.inBounds) probes.push({ name, ix: cell.ix, iy: cell.iy });
              else warnings.push(`Mooring "${name}" (${cx}, ${cy}) outside domain bounds; skipped.`);
            }
          }
        }
        if (probes.length > 0) {
          mooringProbes = probes;
          mapped.push(`${probes.length} mooring probe(s) mapped`);
        }
      }
    }

    const boxesTarget = getKeyLast(hDoc.keys, 'BOXES_FILE');
    if (boxesTarget) {
      const bFile = lookupArchiveFile(archive, exeBase, parentDir(hydroFile.path), boxesTarget);
      if (bFile) {
        const bDoc2 = parseEnterData(bFile.text);
        const parsedBoxes = [];
        for (const p of bDoc2.blocks.filter((b) => b.tag.includes('polygon'))) {
          const id = Math.round(getNumberKey(p.keys, 'ID') ?? parsedBoxes.length + 1);
          const name = getKeyLast(p.keys, 'NAME') ?? `Box ${id}`;
          const verticesXY = [];
          for (const line of p.rawLines) {
            if (line.includes(':')) continue;
            const nums = line.trim().split(/\s+/).map(Number);
            if (nums.length >= 2 && Number.isFinite(nums[0]) && Number.isFinite(nums[1])) {
              verticesXY.push(coordToLocalMeters(nums[0], nums[1]));
            }
          }
          if (verticesXY.length >= 3) parsedBoxes.push({ id, name, verticesXY });
        }
        if (parsedBoxes.length > 0) {
          fluxBoxes = parsedBoxes;
          mapped.push(`${parsedBoxes.length} flux-box polygon(s) mapped`);
        }
      }
    }
  }

  // Atmosphere
  let windEnabled = false;
  let uWindConst = 0;
  let vWindConst = 0;
  let atmosphereSeries;
  const surfTarget = getKeyLast(nomDoc.keys, 'SURF_DAT');
  const surfFile = surfTarget && !checkHdfReference(surfTarget) ? lookupArchiveFile(archive, exeBase, nomDir, surfTarget) : null;
  if (surfFile) {
    const sDoc = parseEnterData(surfFile.text);
    let uS;
    let vS;
    let pS;
    for (const pb of sDoc.blocks.filter((b) => b.tag === 'property')) {
      const pname = (getKeyLast(pb.keys, 'NAME') ?? '').toLowerCase();
      const ex = extractProp(pb, parentDir(surfFile.path));
      if (pname === 'wind velocity' && ex.constantVec && ex.constantVec.length >= 2) {
        uWindConst = ex.constantVec[0];
        vWindConst = ex.constantVec[1];
        windEnabled = windEnabled || uWindConst !== 0 || vWindConst !== 0;
      } else if (pname.includes('wind velocity x')) {
        if (ex.timesSec) uS = ex;
        else if (ex.constantVal !== undefined) {
          uWindConst = ex.constantVal;
          windEnabled = windEnabled || uWindConst !== 0;
        }
      } else if (pname.includes('wind velocity y')) {
        if (ex.timesSec) vS = ex;
        else if (ex.constantVal !== undefined) {
          vWindConst = ex.constantVal;
          windEnabled = windEnabled || vWindConst !== 0;
        }
      } else if (pname.includes('atmospheric pressure')) {
        const units = (getKeyLast(pb.keys, 'UNITS') ?? 'Pa').toLowerCase();
        const scale = units.includes('atm') ? 101325.0 : units.includes('hpa') || units.includes('mb') ? 100.0 : 1.0;
        if (ex.timesSec) pS = { timesSec: ex.timesSec, values: ex.values.map((v) => v * scale) };
        else if (ex.constantVal !== undefined && invertedBarometer) pS = { timesSec: [0], values: [ex.constantVal * scale] };
      }
    }
    if (uS || vS || (pS && invertedBarometer)) {
      const times = uS?.timesSec ?? vS?.timesSec ?? pS.timesSec;
      atmosphereSeries = {
        timesSec: times,
        uWindMs: uS ? uS.values : times.map(() => uWindConst),
        vWindMs: vS ? vS.values : times.map(() => vWindConst),
        ...(pS ? { pressurePa: pS.values } : {}),
        invertedBarometer,
        refPressurePa: 101325.0,
      };
      mapped.push(`Time-varying atmosphere series (${times.length} points${invertedBarometer ? ', IB ON' : ''})`);
    } else if (windEnabled) {
      mapped.push(`Constant surface wind (${uWindConst}, ${vWindConst} m/s)`);
    }
  } else if (checkHdfReference(surfTarget)) {
    deferredStage2.push(`HDF5 meteorological forcing "${surfTarget}" deferred to Stage 2`);
  }

  // Discharges
  const riverDischarges = [];
  const dischTarget = getKeyLast(nomDoc.keys, 'DISCHARG');
  const dischFile = dischTarget ? lookupArchiveFile(archive, exeBase, nomDir, dischTarget) : null;
  if (dischFile) {
    const dDoc = parseEnterData(dischFile.text);
    const defSlow = getNumberKey(dDoc.keys, 'SLOW_START') ?? 0;
    const dBlocks = dDoc.blocks.filter((b) => b.tag.includes('discharge'));
    for (let idx = 0; idx < dBlocks.length; idx++) {
      const db = dBlocks[idx];
      const name = getKeyLast(db.keys, 'NAME') ?? `Discharge-${idx + 1}`;
      const slowStartSec = getNumberKey(db.keys, 'SLOW_START') ?? defSlow;
      const isOutflow = Boolean(getBoolKey(db.keys, 'IS_OUTFLOW'));
      let ix = null;
      let iy = null;
      let inBounds = true;
      const jc = getNumberKey(db.keys, 'J_CELL');
      const ic = getNumberKey(db.keys, 'I_CELL');
      if (jc !== undefined && ic !== undefined) {
        ix = Math.max(0, Math.min(nx - 1, Math.round(jc - 1)));
        iy = Math.max(0, Math.min(ny - 1, Math.round(ic - 1)));
      } else {
        const cx = getNumberKey(db.keys, 'COORD_X');
        const cy = getNumberKey(db.keys, 'COORD_Y');
        if (cx !== undefined && cy !== undefined) {
          const c = coordToGridCell(cx, cy);
          ix = c.ix;
          iy = c.iy;
          inBounds = c.inBounds;
          if (!inBounds) warnings.push(`River discharge "${name}" (${cx}, ${cy}) outside domain bounds; skipped.`);
        }
      }
      if (ix === null || iy === null || !inBounds) continue;

      let timesSec = [0];
      let flowM3S = [getNumberKey(db.keys, 'DEFAULT_FLOW_VALUE') ?? 0];
      const dbFile = getKeyLast(db.keys, 'DATA_BASE_FILE');
      const flowCol = Math.max(1, Math.round(getNumberKey(db.keys, 'FLOW_COLUMN') ?? 2));
      if (dbFile) {
        const fts = lookupArchiveFile(archive, exeBase, parentDir(dischFile.path), dbFile);
        const ts = fts ? parseMohidTimeSerie(fts.text, startMs) : null;
        if (ts && ts.columns[0].length >= flowCol) {
          timesSec = ts.timesSec;
          flowM3S = ts.columns.map((r) => r[flowCol - 1]);
        }
      }
      let tracerConc;
      if (db.children.length > 0) {
        const p = db.children[0];
        const col = Math.max(1, Math.round(getNumberKey(p.keys, 'TIME_SERIE_COLUMN') ?? getNumberKey(p.keys, 'DATA_COLUMN') ?? 2));
        const pf = getKeyLast(p.keys, 'FILENAME');
        const pd = getNumberKey(p.keys, 'DEFAULTVALUE');
        if (pf) {
          const f = lookupArchiveFile(archive, exeBase, parentDir(dischFile.path), pf);
          const ts = f ? parseMohidTimeSerie(f.text, startMs) : null;
          if (ts && ts.columns[0].length >= col) tracerConc = ts.columns.map((r) => r[col - 1]);
        }
        if (!tracerConc && pd !== undefined) tracerConc = timesSec.map(() => pd);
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
    if (riverDischarges.length > 0) mapped.push(`${riverDischarges.length} river discharge(s) mapped`);
  }

  // CFL guard
  const latRad = (latitude * Math.PI) / 180;
  const f0 = 2 * OMEGA_EARTH * Math.sin(latRad);
  const beta = (2 * OMEGA_EARTH * Math.cos(latRad)) / EARTH_RADIUS_M;
  const integrator = options.integrator ?? 'semi_implicit_adi';
  const tideMax = tidalForcing
    ? Math.max(
        Math.abs(tidalForcing.refLevelM),
        ...(tidalForcing.seriesEtaM ?? [0]).map((v) => Math.abs(v + tidalForcing.refLevelM)),
        ...(tidalForcing.constituents ?? []).map((c) => Math.abs(c.amplitudeM)),
      )
    : 0;
  const hMax = Math.max(1, maxWetDepthM + tideMax);
  const cMax = Math.sqrt(9.81 * hMax);
  const minGrid = Math.max(1e-3, Math.min(dxM, dyM));
  const invD = Math.sqrt(1 / (dxM * dxM) + 1 / (dyM * dyM));

  let dt = mohidDt;
  const rawCfl = (cMax * dt) / minGrid;
  const rawCfl2d = cMax * dt * invD;
  if (integrator === 'semi_implicit_adi') {
    if (rawCfl > 10.0) {
      dt = roundSafeDt((7.5 * minGrid) / cMax);
      approximated.push(`Clamped MOHID DT=${mohidDt}s (ADI CFL=${rawCfl.toFixed(1)}) -> dt=${dt}s`);
    }
  } else if (rawCfl > 0.45 || rawCfl2d > 0.65) {
    dt = roundSafeDt((0.4 * minGrid) / cMax);
    approximated.push(`Explicit CFL guard clamped MOHID DT=${mohidDt}s -> dt=${dt}s`);
  }

  const durSec = startMs !== null && endMs !== null && endMs > startMs ? (endMs - startMs) / 1000 : dt * 300;
  const maxCap = options.maxStepsCap && options.maxStepsCap > 0 ? options.maxStepsCap : 20000;
  const numSteps = Math.max(10, Math.min(maxCap, Math.round(durSec / dt)));
  const bundleName = options.bundleName ?? 'mohid-bundle.zip';
  const dedupe = (items) => Array.from(new Set(items));

  const report = {
    bundleName,
    selectedLevel: chosen.levelName,
    stageMode,
    mapped: dedupe(mapped),
    approximated: dedupe(approximated),
    deferredStage2: dedupe(deferredStage2),
    warnings: dedupe(warnings),
  };

  const scenario = {
    schemaVersion: 'shel-scenario/v1',
    id: `mohid-${bundleName.replace(/[^a-zA-Z0-9]+/g, '-').replace(/^-|-$/g, '').toLowerCase() || 'import'}`,
    name: `MOHID: ${chosen.levelName} (${bundleName})`,
    description: `Imported Stage 1 2D barotropic configuration from MOHID bundle "${bundleName}" [${chosen.nomfichPath}].`,
    grid: { nx, ny, dx: Number(dxM.toFixed(3)), dy: Number(dyM.toFixed(3)), xOrigin: 0, yOrigin: 0 },
    time: { dt, numSteps, asselinNu: 0.1, integrator },
    physics: {
      gravity: 9.81,
      rho0: 1025.0,
      coriolis: { enabled: coriolisEnabled, mode: 'f_plane', f0, beta, latitudeDeg: latitude },
      viscosity: { enabled: viscosityEnabled, nu: viscosityNu, scheme: 'laplacian_matlab', noslipWallStress: false },
      advection: { enabled: true, scheme: 'centered_flux_matlab' },
      bottomFriction: { scheme: frictionScheme, linearDragR, roughnessLb, karman: 0.4 },
      wind: { enabled: windEnabled, scheme: 'matlab_piecewise', uWind: uWindConst, vWind: vWindConst, rhoAir: 1.225 },
    },
    boundaryConditions: { openBoundaryNumerics: 'matlab', noslipWalls: true, sides },
    wettingDrying: { enabled: hasIntertidalCells, hDry: 0.05, hMin: 1e-4, dragRampDepth: 0.25 },
    bathymetry: { preset: 'custom', params: { depth0: Math.max(10, Math.round(maxWetDepthM)) }, customDepth: depth },
    bathymetryMeta: {
      sourceName: `${bundleName} :: ${chosen.levelName}`,
      format: 'mohid_griddata_2d',
      ...(isGeographic
        ? {
            lonMinDeg: origX,
            lonMaxDeg: origX + nx * dxUnit,
            latMinDeg: origY,
            latMaxDeg: origY + ny * dyUnit,
          }
        : {}),
      verticalOffsetM: 0,
      landThresholdM: 0,
    },
    initialElevation: { preset: 'flat', params: { eta0: 0 } },
    initialVelocity: { preset: 'zero', params: {} },
    tracer: { enabled: riverDischarges.some((r) => Array.isArray(r.tracerConc)), diffusivityK: 10.0, initPreset: 'cylinder', params: { amp: 0 } },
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

export function importMohidZipBuffer(buffer, options = {}) {
  return importMohidVirtualFs(readZipArchiveSync(buffer), options);
}

export function importMohidBundle(zipOrDirPath, options = {}) {
  const resolved = path.resolve(zipOrDirPath);
  if (!fs.existsSync(resolved)) {
    throw new Error(`MOHID bundle path not found: ${resolved}`);
  }
  const stat = fs.statSync(resolved);
  const bundleName = options.bundleName ?? path.basename(resolved);
  if (stat.isDirectory()) {
    return importMohidVirtualFs(readDirectoryToVirtualFs(resolved), { ...options, bundleName });
  }
  return importMohidZipBuffer(new Uint8Array(fs.readFileSync(resolved)), { ...options, bundleName });
}
