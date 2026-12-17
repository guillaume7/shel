/**
 * Minimal, zero-dependency PKZIP Archive Writer (STORE method 0 + IEEE CRC-32).
 *
 * Produces standard `.zip` archives compatible with OS unpackers, Python `zipfile`,
 * `unzip`, and SHEL's own `zipReader.ts` in both browser and Node/Vitest environments.
 */

export interface ZipEntryInput {
  /** POSIX path inside the archive (e.g. `Level_1/exe/Nomfich.dat`) */
  path: string;
  /** UTF-8 string or raw binary payload */
  data: string | Uint8Array;
}

const CRC32_TABLE = (() => {
  const table = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    let c = i;
    for (let k = 0; k < 8; k++) {
      c = (c & 1) !== 0 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    }
    table[i] = c >>> 0;
  }
  return table;
})();

export function crc32(bytes: Uint8Array): number {
  let crc = 0xffffffff;
  for (let i = 0; i < bytes.length; i++) {
    crc = CRC32_TABLE[(crc ^ bytes[i]) & 0xff] ^ (crc >>> 8);
  }
  return (crc ^ 0xffffffff) >>> 0;
}

function dosDateTime(date: Date): { time: number; date: number } {
  const year = Math.max(1980, Math.min(2107, date.getUTCFullYear()));
  const month = date.getUTCMonth() + 1;
  const day = date.getUTCDate();
  const hours = date.getUTCHours();
  const minutes = date.getUTCMinutes();
  const seconds = Math.floor(date.getUTCSeconds() / 2);
  return {
    time: ((hours & 0x1f) << 11) | ((minutes & 0x3f) << 5) | (seconds & 0x1f),
    date: (((year - 1980) & 0x7f) << 9) | ((month & 0x0f) << 5) | (day & 0x1f),
  };
}

/**
 * Serialize a list of archive entries into a valid standard PKZIP `Uint8Array`.
 */
export function writeZipArchive(entries: ZipEntryInput[], timestamp = new Date()): Uint8Array {
  const encoder = new TextEncoder();
  const { time: dosTime, date: dosDate } = dosDateTime(timestamp);

  interface PreparedEntry {
    nameBytes: Uint8Array;
    payload: Uint8Array;
    crc: number;
    offset: number;
  }

  const prepared: PreparedEntry[] = [];
  let localTotal = 0;
  let centralTotal = 0;

  for (const entry of entries) {
    const normPath = entry.path.replace(/\\/g, '/').replace(/^\/+/, '');
    if (!normPath) continue;
    const nameBytes = encoder.encode(normPath);
    const payload = typeof entry.data === 'string' ? encoder.encode(entry.data) : entry.data;
    const crc = crc32(payload);
    prepared.push({ nameBytes, payload, crc, offset: localTotal });
    localTotal += 30 + nameBytes.length + payload.length;
    centralTotal += 46 + nameBytes.length;
  }

  const totalSize = localTotal + centralTotal + 22;
  const out = new Uint8Array(totalSize);
  const view = new DataView(out.buffer);

  let ptr = 0;

  // 1. Local file headers + file data (STORE method 0, UTF-8 general purpose flag 0x0800)
  for (const item of prepared) {
    view.setUint32(ptr, 0x04034b50, true); // Local file header signature
    view.setUint16(ptr + 4, 20, true); // Version needed to extract (2.0)
    view.setUint16(ptr + 6, 0x0800, true); // UTF-8 filename flag
    view.setUint16(ptr + 8, 0, true); // Compression method: 0 (STORE)
    view.setUint16(ptr + 10, dosTime, true);
    view.setUint16(ptr + 12, dosDate, true);
    view.setUint32(ptr + 14, item.crc, true);
    view.setUint32(ptr + 18, item.payload.length, true); // Compressed size
    view.setUint32(ptr + 22, item.payload.length, true); // Uncompressed size
    view.setUint16(ptr + 26, item.nameBytes.length, true);
    view.setUint16(ptr + 28, 0, true); // Extra field length
    ptr += 30;

    out.set(item.nameBytes, ptr);
    ptr += item.nameBytes.length;
    out.set(item.payload, ptr);
    ptr += item.payload.length;
  }

  // 2. Central directory records
  const centralOffset = ptr;
  for (const item of prepared) {
    view.setUint32(ptr, 0x02014b50, true); // Central directory file header signature
    view.setUint16(ptr + 4, 20, true); // Version made by
    view.setUint16(ptr + 6, 20, true); // Version needed to extract
    view.setUint16(ptr + 8, 0x0800, true); // UTF-8 filename flag
    view.setUint16(ptr + 10, 0, true); // Compression method: 0 (STORE)
    view.setUint16(ptr + 12, dosTime, true);
    view.setUint16(ptr + 14, dosDate, true);
    view.setUint32(ptr + 16, item.crc, true);
    view.setUint32(ptr + 20, item.payload.length, true);
    view.setUint32(ptr + 24, item.payload.length, true);
    view.setUint16(ptr + 28, item.nameBytes.length, true);
    view.setUint16(ptr + 30, 0, true); // Extra length
    view.setUint16(ptr + 32, 0, true); // Comment length
    view.setUint16(ptr + 34, 0, true); // Disk number start
    view.setUint16(ptr + 36, 0, true); // Internal attrs
    view.setUint32(ptr + 38, 0, true); // External attrs
    view.setUint32(ptr + 42, item.offset, true); // Relative offset of local header
    ptr += 46;

    out.set(item.nameBytes, ptr);
    ptr += item.nameBytes.length;
  }

  // 3. End of Central Directory (EOCD) record
  view.setUint32(ptr, 0x06054b50, true);
  view.setUint16(ptr + 4, 0, true); // Disk number
  view.setUint16(ptr + 6, 0, true); // Start disk
  view.setUint16(ptr + 8, prepared.length, true);
  view.setUint16(ptr + 10, prepared.length, true);
  view.setUint32(ptr + 12, centralTotal, true);
  view.setUint32(ptr + 16, centralOffset, true);
  view.setUint16(ptr + 20, 0, true); // Comment length

  return out;
}
