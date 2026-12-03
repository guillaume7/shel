import { beforeEach, describe, expect, it } from 'vitest';
import type { ProviderConfig } from '../../../contracts/aiProvider';
import {
  LOCAL_VAULT_KEY,
  SESSION_VAULT_KEY,
  clearAllKeys,
  loadProviderConfig,
  maskApiKey,
  saveProviderConfig,
  serializeSafeDebugInfo,
} from '../keyVault';

const SAMPLE_SESSION_CONFIG: ProviderConfig = {
  provider: 'gemini',
  apiKey: 'AIzaSySUPER_SECRET_KEY_987654321',
  model: 'gemini-2.5-flash',
  storageMode: 'session',
};

const SAMPLE_LOCAL_CONFIG: ProviderConfig = {
  provider: 'openai',
  apiKey: 'sk-proj-ULTRA_SECRET_OPENAI_KEY_1234',
  model: 'gpt-4.1',
  baseUrl: 'https://api.openai.com/v1',
  storageMode: 'local',
};

beforeEach(() => {
  window.sessionStorage.clear();
  window.localStorage.clear();
});

describe('BYOK Client-Side Key Vault', () => {
  it('isolates sessionStorage vs localStorage strictly when switching storage modes', async () => {
    await saveProviderConfig(SAMPLE_SESSION_CONFIG);
    expect(window.sessionStorage.getItem(SESSION_VAULT_KEY)).toBeTruthy();
    expect(window.localStorage.getItem(LOCAL_VAULT_KEY)).toBeNull();

    const loadedSession = await loadProviderConfig();
    expect(loadedSession.status).toBe('unlocked');
    if (loadedSession.status === 'unlocked') {
      expect(loadedSession.config.apiKey).toBe(SAMPLE_SESSION_CONFIG.apiKey);
      expect(loadedSession.config.storageMode).toBe('session');
    }

    // Switching to localStorage wipes sessionStorage copy
    await saveProviderConfig(SAMPLE_LOCAL_CONFIG);
    expect(window.sessionStorage.getItem(SESSION_VAULT_KEY)).toBeNull();
    expect(window.localStorage.getItem(LOCAL_VAULT_KEY)).toBeTruthy();

    const loadedLocal = await loadProviderConfig();
    expect(loadedLocal.status).toBe('unlocked');
    if (loadedLocal.status === 'unlocked') {
      expect(loadedLocal.config.provider).toBe('openai');
      expect(loadedLocal.config.apiKey).toBe(SAMPLE_LOCAL_CONFIG.apiKey);
    }
  });

  it('wipes both sessionStorage and localStorage completely on clearAllKeys()', async () => {
    await saveProviderConfig(SAMPLE_SESSION_CONFIG);
    window.localStorage.setItem(LOCAL_VAULT_KEY, '{"stale":true}');

    clearAllKeys();

    expect(window.sessionStorage.getItem(SESSION_VAULT_KEY)).toBeNull();
    expect(window.localStorage.getItem(LOCAL_VAULT_KEY)).toBeNull();
    expect(await loadProviderConfig()).toEqual({ status: 'empty' });
  });

  it('encrypts with WebCrypto AES-GCM passphrase so raw API key is never stored in plaintext', async () => {
    await saveProviderConfig(SAMPLE_LOCAL_CONFIG, { passphrase: 'correct-ocean-passphrase' });

    const storedRaw = window.localStorage.getItem(LOCAL_VAULT_KEY) ?? '';
    expect(storedRaw).toContain('"encrypted":true');
    expect(storedRaw).toContain('"alg":"AES-GCM"');
    expect(storedRaw).not.toContain(SAMPLE_LOCAL_CONFIG.apiKey);

    // Without passphrase, vault reports locked metadata without revealing key
    const locked = await loadProviderConfig();
    expect(locked).toEqual({
      status: 'locked',
      provider: 'openai',
      model: 'gpt-4.1',
      baseUrl: 'https://api.openai.com/v1',
      storageMode: 'local',
    });

    // Wrong passphrase rejects cleanly without leaking secret
    await expect(loadProviderConfig('wrong-passphrase')).rejects.toThrow(/Incorrect passphrase/);

    // Right passphrase decrypts original config
    const unlocked = await loadProviderConfig('correct-ocean-passphrase');
    expect(unlocked.status).toBe('unlocked');
    if (unlocked.status === 'unlocked') {
      expect(unlocked.encrypted).toBe(true);
      expect(unlocked.config).toEqual(SAMPLE_LOCAL_CONFIG);
    }
  });

  it('produces safe serialized debug info with zero raw key leakage', () => {
    const info = serializeSafeDebugInfo(SAMPLE_LOCAL_CONFIG, true);
    const serialized = JSON.stringify(info);

    expect(serialized).not.toContain(SAMPLE_LOCAL_CONFIG.apiKey);
    expect(serialized).not.toContain('ULTRA_SECRET');
    expect(info?.hasApiKey).toBe(true);
    expect(info?.maskedKey).toBe('sk-p••••1234');
    expect(maskApiKey('short')).toBe('••••••••');
    expect(maskApiKey('')).toBe('(none)');
  });
});
