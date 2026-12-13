/**
 * Zero-dependency browser & Node >= 20 ZIP reader / writer + CP1252-safe text decoder
 * for native MOHID project archives.
 */

export interface ZipArchive {
  /** Normalized archive paths (`/` separators, no leading `./`) -> raw bytes */
  files: Map<string, Uint8Array>;
  /** Lowercased normalized path -> original normalized path */
  lowerIndex: Map<string, string>;
}

export function normalizeZipPath(rawPath: string): string {
  return rawPath
    .replace(/\\/g, '/')
    .replace(/^(\.\/)+/, '')
    .replace(/^\/+/, '')
    .replace(/\/{2,}/g, '/');
}

export function indexVirtualFiles(entries: Iterable<[string, Uint8Array]>): ZipArchive {
  const files = new Map<string, Uint8Array>();
  const lowerIndex = new Map<string, string>();
  for (const [rawPath, data] of entries) {
    const norm = normalizeZipPath(rawPath);
    if (!norm || norm.endsWith('/') || norm.startsWith('__MACOSX/')) continue;
    files.set(norm, data);
    lowerIndex.set(norm.toLowerCase(), norm);
  }
  return { files, lowerIndex };
}

/** Decode UTF-8 (BOM-safe) with automatic Windows-1252 fallback for MOHID `.dat` files. */
export function decodeMohidText(bytes: Uint8Array): string {
  const hasUtf8Bom =
    bytes.length >= 3 && bytes[0] === 0xef && bytes[1] === 0xbb && bytes[2] === 0xbf;
  const slice = hasUtf8Bom ? bytes.subarray(3) : bytes;
  try {
    return new TextDecoder('utf-8', { fatal: true }).decode(slice);
  } catch {
    return new TextDecoder('windows-1252').decode(slice);
  }
}

async function inflateRawBrowser(compressed: Uint8Array): Promise<Uint8Array> {
  if (typeof DecompressionStream === 'undefined') {
    throw new Error(
      'DecompressionStream("deflate-raw") is unavailable in this runtime to inflate compressed ZIP entries.',
    );
  }
  const ds = new DecompressionStream('deflate-raw');
  const writer = ds.writable.getWriter();
  const copy = new Uint8Array(compressed.byteLength);
  copy.set(compressed);
  void writer.write(copy).then(() => writer.close());
  const reader = ds.readable.getReader();
  const chunks: Uint8Array[] = [];
  let total = 0;
  for (;;) {
    const { value, done } = await reader.read();
    if (done) break;
    if (value) {
      chunks.push(value);
      total += value.byteLength;
    }
  }
  const out = new Uint8Array(total);
  let off = 0;
  for (const c of chunks) {
    out.set(c, off);
    off += c.byteLength;
  }
  return out;
}

const utf8Decoder = new TextDecoder('utf-8');
const utf8Encoder = new TextEncoder();

/** Parse a standard PKZIP buffer (STORED=0 and DEFLATE=8) using Central Directory sizes. */
export async function readZipArchive(input: ArrayBuffer | Uint8Array): Promise<ZipArchive> {
  const u8 = input instanceof Uint8Array ? input : new Uint8Array(input);
  const view = new DataView(u8.buffer, u8.byteOffset, u8.byteLength);

  // Locate End of Central Directory signature 0x06054b50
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

  const rawEntries: Array<[string, Uint8Array]> = [];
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

    const nameBytes = u8.subarray(ptr + 46, ptr + 46 + fileNameLen);
    const fileName = utf8Decoder.decode(nameBytes);
    ptr += 46 + fileNameLen + extraLen + commentLen;

    const norm = normalizeZipPath(fileName);
    if (!norm || norm.endsWith('/') || norm.startsWith('__MACOSX/')) {
      continue;
    }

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
      rawEntries.push([norm, payload.slice()]);
    } else if (compressionMethod === 8) {
      rawEntries.push([norm, await inflateRawBrowser(payload)]);
    } else {
      throw new Error(
        `Unsupported ZIP compression method (${compressionMethod}) for "${fileName}". Only STORE (0) and DEFLATE (8) are supported.`,
      );
    }
  }

  return indexVirtualFiles(rawEntries);
}

const CRC32_TABLE = (() => {
  const table = new Uint32Array(256);
  for (let i = 0; i < 256; i++) {
    let c = i;
    for (let k = 0; k < 8; k++) {
      c = c & 1 ? 0xedb88320 ^ (c >>> 1) : c >>> 1;
    }
    table[i] = c >>> 0;
  }
  return table;
})();

function crc32(bytes: Uint8Array): number {
  let crc = 0xffffffff;
  for (let i = 0; i < bytes.length; i++) {
    crc = CRC32_TABLE[(crc ^ bytes[i]) & 0xff] ^ (crc >>> 8);
  }
  return (crc ^ 0xffffffff) >>> 0;
}

/** Build a valid uncompressed (STORED) PKZIP archive in memory (useful for tests & offline bundles). */
export function createStoredZip(files: Record<string, string | Uint8Array>): Uint8Array {
  const localParts: Uint8Array[] = [];
  const cdParts: Uint8Array[] = [];
  let offset = 0;
  let count = 0;

  for (const [rawName, content] of Object.entries(files)) {
    const name = normalizeZipPath(rawName);
    const nameBytes = utf8Encoder.encode(name);
    const data = typeof content === 'string' ? utf8Encoder.encode(content) : content;
    const checksum = crc32(data);

    const lh = new Uint8Array(30 + nameBytes.length);
    const lhv = new DataView(lh.buffer);
    lhv.setUint32(0, 0x04034b50, true);
    lhv.setUint16(4, 20, true);
    lhv.setUint16(6, 0, true);
    lhv.setUint16(8, 0, true); // STORE
    lhv.setUint16(10, 0, true);
    lhv.setUint16(12, 0x5421, true);
    lhv.setUint32(14, checksum, true);
    lhv.setUint32(18, data.length, true);
    lhv.setUint32(22, data.length, true);
    lhv.setUint16(26, nameBytes.length, true);
    lhv.setUint16(28, 0, true);
    lh.set(nameBytes, 30);

    const cd = new Uint8Array(46 + nameBytes.length);
    const cdv = new DataView(cd.buffer);
    cdv.setUint32(0, 0x02014b50, true);
    cdv.setUint16(4, 20, true);
    cdv.setUint16(6, 20, true);
    cdv.setUint16(8, 0, true);
    cdv.setUint16(10, 0, true);
    cdv.setUint16(12, 0, true);
    cdv.setUint16(14, 0x5421, true);
    cdv.setUint32(16, checksum, true);
    cdv.setUint32(20, data.length, true);
    cdv.setUint32(24, data.length, true);
    cdv.setUint16(28, nameBytes.length, true);
    cdv.setUint16(30, 0, true);
    cdv.setUint16(32, 0, true);
    cdv.setUint16(34, 0, true);
    cdv.setUint16(36, 0, true);
    cdv.setUint32(38, 0, true);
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
  eocdv.setUint16(4, 0, true);
  eocdv.setUint16(6, 0, true);
  eocdv.setUint16(8, count, true);
  eocdv.setUint16(10, count, true);
  eocdv.setUint32(12, cdSize, true);
  eocdv.setUint32(16, offset, true);
  eocdv.setUint16(20, 0, true);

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
