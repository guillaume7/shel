/**
 * Pure TypeScript parser for MOHID `ModuleEnterData` keyword/block `.dat` files
 * and `<BeginTimeSerie>` tables.
 */

export interface EnterDataBlock {
  tag: string;
  keys: Map<string, string[]>;
  rawLines: string[];
  children: EnterDataBlock[];
}

export interface EnterDataDoc {
  keys: Map<string, string[]>;
  blocks: EnterDataBlock[];
  rawLines: string[];
}

export interface ParsedTimeSerie {
  name: string;
  timeUnits: 'SECONDS' | 'MINUTES' | 'HOURS' | 'DAYS';
  initialDateUtcMs: number | null;
  coordX: number | null;
  coordY: number | null;
  timesSec: number[];
  columns: number[][];
}

export function stripMohidComment(line: string): string {
  const bang = line.indexOf('!');
  return (bang >= 0 ? line.slice(0, bang) : line).trim();
}

function addKey(map: Map<string, string[]>, key: string, val: string): void {
  const norm = key.trim().toUpperCase();
  if (!norm) return;
  const list = map.get(norm);
  if (list) list.push(val.trim());
  else map.set(norm, [val.trim()]);
}

function parseKeyVal(line: string): [string, string] | null {
  const colon = line.indexOf(':');
  if (colon <= 0) return null;
  const key = line.slice(0, colon).trim();
  // Guard against timestamp-like colons or bare URLs with spaces
  if (!key || /\s{2,}/.test(key)) return null;
  return [key, line.slice(colon + 1).trim()];
}

export function parseEnterData(text: string): EnterDataDoc {
  const lines = text.split(/\r?\n/);
  const doc: EnterDataDoc = {
    keys: new Map(),
    blocks: [],
    rawLines: [],
  };
  const stack: Array<{ block: EnterDataBlock; doubleAngle: boolean }> = [];

  for (const rawLine of lines) {
    const clean = stripMohidComment(rawLine);
    if (!clean) continue;

    // Match <<begin...>> / <<end...>> OR <begin...> / <end...> (also handles spaced "< Begin... >")
    const dblBegin = clean.match(/^<<\s*begin([a-z0-9_\- ]+?)\s*>>$/i);
    if (dblBegin) {
      const blk: EnterDataBlock = {
        tag: dblBegin[1].replace(/^_+/, '').trim().toLowerCase(),
        keys: new Map(),
        rawLines: [],
        children: [],
      };
      stack.push({ block: blk, doubleAngle: true });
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
      const blk: EnterDataBlock = {
        tag: sglBegin[1].replace(/^_+/, '').trim().toLowerCase(),
        keys: new Map(),
        rawLines: [],
        children: [],
      };
      stack.push({ block: blk, doubleAngle: false });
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

  // Close unclosed blocks defensively on EOF
  while (stack.length > 0) {
    const popped = stack.pop()!;
    if (stack.length > 0) stack[stack.length - 1].block.children.push(popped.block);
    else doc.blocks.push(popped.block);
  }

  return doc;
}

export function getKeyLast(keys: Map<string, string[]>, key: string): string | undefined {
  const vals = keys.get(key.toUpperCase());
  return vals && vals.length > 0 ? vals[vals.length - 1] : undefined;
}

export function getNumberKey(keys: Map<string, string[]>, key: string): number | undefined {
  const raw = getKeyLast(keys, key);
  if (raw === undefined) return undefined;
  const firstToken = raw.trim().split(/[\s,;]+/)[0];
  const n = Number(firstToken);
  return Number.isFinite(n) ? n : undefined;
}

export function getNumbersKey(keys: Map<string, string[]>, key: string): number[] {
  const raw = getKeyLast(keys, key);
  if (!raw) return [];
  return raw
    .trim()
    .split(/[\s,;]+/)
    .map(Number)
    .filter((n) => Number.isFinite(n));
}

export function getBoolKey(keys: Map<string, string[]>, key: string): boolean | undefined {
  const raw = getKeyLast(keys, key);
  if (raw === undefined) return undefined;
  const tok = raw.trim().toLowerCase().split(/\s+/)[0];
  if (tok === '1' || tok === 'true' || tok === '.true.') return true;
  if (tok === '0' || tok === 'false' || tok === '.false.') return false;
  return undefined;
}

/** Parse MOHID date `YYYY MM DD HH MM SS` -> UTC ms. */
export function parseMohidDateToUtcMs(raw: string | undefined): number | null {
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

function unitScaleSeconds(unitsRaw: string | undefined): {
  unit: 'SECONDS' | 'MINUTES' | 'HOURS' | 'DAYS';
  scaleSec: number;
} {
  const u = (unitsRaw ?? 'SECONDS').trim().toUpperCase();
  if (u.startsWith('DAY')) return { unit: 'DAYS', scaleSec: 86400 };
  if (u.startsWith('HOUR')) return { unit: 'HOURS', scaleSec: 3600 };
  if (u.startsWith('MIN')) return { unit: 'MINUTES', scaleSec: 60 };
  return { unit: 'SECONDS', scaleSec: 1 };
}

/**
 * Parse a MOHID `<BeginTimeSerie> ... <EndTimeSerie>` file (or top-level block subset).
 * Time values are shifted by `(serieInitialUtcMs - modelEpochUtcMs) / 1000` when both exist.
 */
export function parseMohidTimeSerie(text: string, modelEpochUtcMs?: number | null): ParsedTimeSerie | null {
  const doc = parseEnterData(text);
  const tsBlocks = doc.blocks.filter((b) => b.tag.includes('timeserie'));
  const blk = tsBlocks[0];
  if (!blk) return null;

  const { unit, scaleSec } = unitScaleSeconds(
    getKeyLast(blk.keys, 'TIME_UNITS') ?? getKeyLast(doc.keys, 'TIME_UNITS'),
  );
  const initMs = parseMohidDateToUtcMs(
    getKeyLast(blk.keys, 'SERIE_INITIAL_DATA') ?? getKeyLast(doc.keys, 'SERIE_INITIAL_DATA'),
  );
  const name =
    getKeyLast(blk.keys, 'NAME') ?? getKeyLast(doc.keys, 'NAME') ?? 'TimeSerie';
  const coordX = getNumberKey(blk.keys, 'COORD_X') ?? getNumberKey(doc.keys, 'COORD_X') ?? null;
  const coordY = getNumberKey(blk.keys, 'COORD_Y') ?? getNumberKey(doc.keys, 'COORD_Y') ?? null;

  const epochShiftSec =
    initMs !== null && modelEpochUtcMs !== undefined && modelEpochUtcMs !== null
      ? (initMs - modelEpochUtcMs) / 1000
      : 0;

  const timesSec: number[] = [];
  const columns: number[][] = [];

  for (const line of blk.rawLines) {
    if (line.includes(':')) continue;
    const parts = line.trim().split(/\s+/).map(Number);
    if (parts.length < 2 || parts.some((v) => !Number.isFinite(v))) continue;

    // Detect 6-column calendar timestamp YYYY MM DD HH MM SS vs single scalar time offset
    let tSec: number;
    let dataStart = 1;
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
      tSec =
        modelEpochUtcMs !== undefined && modelEpochUtcMs !== null
          ? (rowMs - modelEpochUtcMs) / 1000
          : initMs !== null
            ? (rowMs - initMs) / 1000
            : rowMs / 1000;
      dataStart = 6;
    } else {
      tSec = parts[0] * scaleSec + epochShiftSec;
    }

    const rowCols = parts.slice(0); // preserve 1-based MOHID column alignment on simple time-value tables
    if (dataStart === 6) {
      // Shift column alignment so column index 1 = time, 2.. = values
      const normalizedRow = [tSec, ...parts.slice(6)];
      timesSec.push(tSec);
      columns.push(normalizedRow);
    } else {
      rowCols[0] = tSec;
      timesSec.push(tSec);
      columns.push(rowCols);
    }
  }

  if (timesSec.length === 0) return null;
  return {
    name,
    timeUnits: unit,
    initialDateUtcMs: initMs,
    coordX,
    coordY,
    timesSec,
    columns,
  };
}
