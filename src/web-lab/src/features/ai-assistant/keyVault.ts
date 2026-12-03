/**
 * Client-Side BYOK Key Vault (`keyVault.ts`).
 *
 * Security & privacy invariants:
 * - Default storage is ephemeral `sessionStorage`; `localStorage` is strictly opt-in.
 * - Optional passphrase encryption via browser WebCrypto (PBKDF2-SHA256 + AES-256-GCM).
 * - Saving to one storage backend automatically wipes the other to prevent stale key copies.
 * - `clearAllKeys()` wipes both `sessionStorage` and `localStorage` immediately.
 * - API keys NEVER appear in logs, telemetry, errors, or debug snapshots.
 */

import type { ProviderConfig, ProviderId } from '../../contracts/aiProvider';

export const SESSION_VAULT_KEY = 'shel-ai-byok-session-v1';
export const LOCAL_VAULT_KEY = 'shel-ai-byok-local-v1';
export const SAFE_MODE_STORAGE_KEY = 'shel-ai-safe-mode-v1';

interface PlainVaultRecord {
  version: 1;
  encrypted: false;
  config: ProviderConfig;
  savedAt: string;
}

interface EncryptedVaultRecord {
  version: 1;
  encrypted: true;
  alg: 'AES-GCM';
  kdf: 'PBKDF2-SHA256';
  iterations: number;
  salt: string;
  iv: string;
  ciphertext: string;
  metadata: {
    provider: ProviderId;
    model: string;
    baseUrl?: string;
    storageMode: 'session' | 'local';
  };
  savedAt: string;
}

type StoredVaultRecord = PlainVaultRecord | EncryptedVaultRecord;

export type VaultLoadResult =
  | { status: 'empty' }
  | {
      status: 'locked';
      provider: ProviderId;
      model: string;
      baseUrl?: string;
      storageMode: 'session' | 'local';
    }
  | {
      status: 'unlocked';
      config: ProviderConfig;
      encrypted: boolean;
    };

export interface SafeDebugVaultInfo {
  provider: ProviderId;
  model: string;
  baseUrl: string | null;
  storageMode: 'session' | 'local';
  hasApiKey: boolean;
  maskedKey: string;
  encrypted: boolean;
}

const PBKDF2_ITERATIONS = 120_000;

function getStorage(mode: 'session' | 'local'): Storage | null {
  try {
    if (typeof window === 'undefined') return null;
    return mode === 'local' ? window.localStorage : window.sessionStorage;
  } catch {
    return null;
  }
}

function bytesToBase64(bytes: Uint8Array): string {
  let binary = '';
  for (let i = 0; i < bytes.length; i += 1) {
    binary += String.fromCharCode(bytes[i]);
  }
  return btoa(binary);
}

function base64ToBytes(b64: string): Uint8Array<ArrayBuffer> {
  const binary = atob(b64);
  const buffer = new ArrayBuffer(binary.length);
  const out = new Uint8Array(buffer);
  for (let i = 0; i < binary.length; i += 1) {
    out[i] = binary.charCodeAt(i);
  }
  return out;
}

function getSubtleCrypto(): SubtleCrypto {
  const subtle = globalThis.crypto?.subtle;
  if (!subtle) {
    throw new Error('WebCrypto subtle API is unavailable in this browser context.');
  }
  return subtle;
}

async function deriveAesKey(
  passphrase: string,
  salt: Uint8Array<ArrayBuffer>,
  iterations: number,
): Promise<CryptoKey> {
  const subtle = getSubtleCrypto();
  const encoder = new TextEncoder();
  const keyMaterial = await subtle.importKey(
    'raw',
    encoder.encode(passphrase),
    { name: 'PBKDF2' },
    false,
    ['deriveKey'],
  );
  return subtle.deriveKey(
    {
      name: 'PBKDF2',
      salt,
      iterations,
      hash: 'SHA-256',
    },
    keyMaterial,
    { name: 'AES-GCM', length: 256 },
    false,
    ['encrypt', 'decrypt'],
  );
}

export function isWebCryptoAvailable(): boolean {
  return Boolean(globalThis.crypto?.subtle && typeof globalThis.crypto?.getRandomValues === 'function');
}

export function maskApiKey(apiKey: string): string {
  const trimmed = apiKey.trim();
  if (!trimmed) return '(none)';
  if (trimmed.length <= 8) return '••••••••';
  return `${trimmed.slice(0, 4)}••••${trimmed.slice(-4)}`;
}

/**
 * Returns a safe, non-sensitive diagnostic object with zero raw API key leakage.
 */
export function serializeSafeDebugInfo(
  config: ProviderConfig | null,
  encrypted = false,
): SafeDebugVaultInfo | null {
  if (!config) return null;
  return {
    provider: config.provider,
    model: config.model,
    baseUrl: config.baseUrl?.trim() ? config.baseUrl.trim() : null,
    storageMode: config.storageMode,
    hasApiKey: config.apiKey.trim().length > 0,
    maskedKey: maskApiKey(config.apiKey),
    encrypted,
  };
}

/**
 * Saves the BYOK provider configuration to `sessionStorage` (default) or `localStorage`.
 * If `passphrase` is provided, encrypts the config using PBKDF2 + AES-256-GCM.
 */
export async function saveProviderConfig(
  config: ProviderConfig,
  options?: { passphrase?: string },
): Promise<void> {
  const sanitized: ProviderConfig = {
    provider: config.provider,
    apiKey: config.apiKey.trim(),
    model: config.model.trim(),
    baseUrl: config.baseUrl?.trim() ? config.baseUrl.trim() : undefined,
    storageMode: config.storageMode === 'local' ? 'local' : 'session',
  };

  const targetStorage = getStorage(sanitized.storageMode);
  const otherMode: 'session' | 'local' = sanitized.storageMode === 'local' ? 'session' : 'local';
  const otherStorage = getStorage(otherMode);

  // Enforce strict isolation between sessionStorage and localStorage
  otherStorage?.removeItem(otherMode === 'local' ? LOCAL_VAULT_KEY : SESSION_VAULT_KEY);

  if (!targetStorage) return;

  const targetKey = sanitized.storageMode === 'local' ? LOCAL_VAULT_KEY : SESSION_VAULT_KEY;
  const passphrase = options?.passphrase?.trim();

  let record: StoredVaultRecord;

  if (passphrase) {
    const saltBuffer = new ArrayBuffer(16);
    const salt = new Uint8Array(saltBuffer);
    const ivBuffer = new ArrayBuffer(12);
    const iv = new Uint8Array(ivBuffer);
    globalThis.crypto.getRandomValues(salt);
    globalThis.crypto.getRandomValues(iv);

    const aesKey = await deriveAesKey(passphrase, salt, PBKDF2_ITERATIONS);
    const plaintext = new TextEncoder().encode(JSON.stringify(sanitized));
    const encryptedBuf = await getSubtleCrypto().encrypt(
      { name: 'AES-GCM', iv },
      aesKey,
      plaintext,
    );

    record = {
      version: 1,
      encrypted: true,
      alg: 'AES-GCM',
      kdf: 'PBKDF2-SHA256',
      iterations: PBKDF2_ITERATIONS,
      salt: bytesToBase64(salt),
      iv: bytesToBase64(iv),
      ciphertext: bytesToBase64(new Uint8Array(encryptedBuf)),
      metadata: {
        provider: sanitized.provider,
        model: sanitized.model,
        baseUrl: sanitized.baseUrl,
        storageMode: sanitized.storageMode,
      },
      savedAt: new Date().toISOString(),
    };
  } else {
    record = {
      version: 1,
      encrypted: false,
      config: sanitized,
      savedAt: new Date().toISOString(),
    };
  }

  targetStorage.setItem(targetKey, JSON.stringify(record));
}

function readStoredRecord(): StoredVaultRecord | null {
  const sessionRaw = getStorage('session')?.getItem(SESSION_VAULT_KEY);
  const localRaw = getStorage('local')?.getItem(LOCAL_VAULT_KEY);
  const raw = sessionRaw ?? localRaw;
  if (!raw) return null;

  try {
    const parsed = JSON.parse(raw) as StoredVaultRecord;
    if (parsed && parsed.version === 1) {
      return parsed;
    }
    return null;
  } catch {
    return null;
  }
}

/**
 * Loads the saved BYOK provider configuration.
 * If encrypted and no passphrase is supplied, returns `{ status: 'locked', ... }`.
 */
export async function loadProviderConfig(passphrase?: string): Promise<VaultLoadResult> {
  const record = readStoredRecord();
  if (!record) return { status: 'empty' };

  if (!record.encrypted) {
    return {
      status: 'unlocked',
      config: record.config,
      encrypted: false,
    };
  }

  const secretPass = passphrase?.trim();
  if (!secretPass) {
    return {
      status: 'locked',
      provider: record.metadata.provider,
      model: record.metadata.model,
      baseUrl: record.metadata.baseUrl,
      storageMode: record.metadata.storageMode,
    };
  }

  try {
    const salt = base64ToBytes(record.salt);
    const iv = base64ToBytes(record.iv);
    const ciphertext = base64ToBytes(record.ciphertext);
    const aesKey = await deriveAesKey(secretPass, salt, record.iterations || PBKDF2_ITERATIONS);
    const decryptedBuf = await getSubtleCrypto().decrypt(
      { name: 'AES-GCM', iv },
      aesKey,
      ciphertext,
    );
    const jsonStr = new TextDecoder().decode(decryptedBuf);
    const config = JSON.parse(jsonStr) as ProviderConfig;
    return {
      status: 'unlocked',
      config,
      encrypted: true,
    };
  } catch {
    throw new Error('Incorrect passphrase — unable to unlock the encrypted API key vault.');
  }
}

/**
 * Immediately clears all stored API keys from both `sessionStorage` and `localStorage`.
 */
export function clearAllKeys(): void {
  getStorage('session')?.removeItem(SESSION_VAULT_KEY);
  getStorage('local')?.removeItem(LOCAL_VAULT_KEY);
}

export function loadSafeModePreference(): boolean {
  try {
    const raw = getStorage('local')?.getItem(SAFE_MODE_STORAGE_KEY);
    if (raw === null || raw === undefined) return true;
    return raw === 'true';
  } catch {
    return true;
  }
}

export function saveSafeModePreference(enabled: boolean): void {
  try {
    getStorage('local')?.setItem(SAFE_MODE_STORAGE_KEY, enabled ? 'true' : 'false');
  } catch {
    // Ignore storage quota errors
  }
}
