/**
 * Safe dot-path patching utility for ScenarioConfig objects.
 */

const FORBIDDEN_KEYS = new Set(['__proto__', 'constructor', 'prototype']);

/**
 * Parse a CLI value string into boolean, number, JSON array/object, or string.
 */
export function parseCliValue(raw) {
  const trimmed = String(raw).trim();
  if (trimmed === 'true') return true;
  if (trimmed === 'false') return false;
  if (trimmed === 'null') return null;

  if (
    (trimmed.startsWith('{') && trimmed.endsWith('}')) ||
    (trimmed.startsWith('[') && trimmed.endsWith(']')) ||
    (trimmed.startsWith('"') && trimmed.endsWith('"'))
  ) {
    try {
      return JSON.parse(trimmed);
    } catch {
      // fall through as string
    }
  }

  if (/^[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?$/.test(trimmed)) {
    const n = Number(trimmed);
    if (Number.isFinite(n)) return n;
  }

  return trimmed;
}

/**
 * Set a nested property by dot-path on a deep clone of `obj`.
 */
export function setDotPath(obj, dotPath, value) {
  const parts = String(dotPath)
    .split('.')
    .map((p) => p.trim())
    .filter(Boolean);
  if (parts.length === 0) {
    throw new Error('Dot-path cannot be empty.');
  }
  for (const part of parts) {
    if (FORBIDDEN_KEYS.has(part)) {
      throw new Error(`Forbidden property key "${part}" in path "${dotPath}".`);
    }
  }

  const clone = structuredClone(obj);
  let cursor = clone;
  for (let i = 0; i < parts.length - 1; i++) {
    const key = parts[i];
    if (cursor[key] === undefined || cursor[key] === null || typeof cursor[key] !== 'object') {
      cursor[key] = {};
    }
    cursor = cursor[key];
  }
  cursor[parts[parts.length - 1]] = value;
  return clone;
}

/**
 * Read a nested property by dot-path.
 */
export function getDotPath(obj, dotPath) {
  const parts = String(dotPath).split('.').filter(Boolean);
  let cursor = obj;
  for (const key of parts) {
    if (FORBIDDEN_KEYS.has(key) || cursor === null || cursor === undefined || typeof cursor !== 'object') {
      return undefined;
    }
    cursor = cursor[key];
  }
  return cursor;
}

/**
 * Apply an array of `key=value` assignments to a ScenarioConfig object.
 */
export function applyAssignments(scenario, assignments) {
  let updated = structuredClone(scenario);
  const applied = [];
  for (const expr of assignments) {
    const eqIdx = expr.indexOf('=');
    if (eqIdx <= 0) {
      throw new Error(`Invalid --set assignment "${expr}". Expected key.path=value.`);
    }
    const keyPath = expr.slice(0, eqIdx).trim();
    const rawVal = expr.slice(eqIdx + 1);
    const parsedVal = parseCliValue(rawVal);
    updated = setDotPath(updated, keyPath, parsedVal);
    applied.push({ path: keyPath, value: parsedVal });
  }
  return { scenario: updated, applied };
}
