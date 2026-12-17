import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { registerWave3Extensions } from '../../../app/registerExtensions';
import {
  createLockExchangeNonHydrostaticKHPreset,
  createRhinesTurbulenceJetsPreset,
} from '../../presets-gfd/gfdAtlasPresets';
import { listAtlasEntries } from '../atlasCatalog';
import {
  deleteUserPreset,
  generatePresetAutoMetadata,
  listUserPresets,
  saveUserPreset,
  subscribeUserPresets,
  updateUserPreset,
  USER_PRESETS_STORAGE_KEY,
} from '../userPresetsStore';

function installMockStorage() {
  const map = new Map<string, string>();
  const mockStorage: Storage = {
    get length() {
      return map.size;
    },
    clear: () => map.clear(),
    getItem: (k: string) => map.get(k) ?? null,
    key: (i: number) => Array.from(map.keys())[i] ?? null,
    removeItem: (k: string) => {
      map.delete(k);
    },
    setItem: (k: string, v: string) => {
      map.set(k, v);
    },
  };
  vi.stubGlobal('localStorage', mockStorage);
  return mockStorage;
}

describe('User Custom Presets Library & Auto-Metadata Generator', () => {
  beforeEach(() => {
    registerWave3Extensions();
    installMockStorage();
  });

  afterEach(() => {
    vi.unstubAllGlobals();
  });

  it('auto-generates rich scientific descriptions, parameter tags, and Teaches notes from model parameters', () => {
    const kh = createLockExchangeNonHydrostaticKHPreset();
    const metaKh = generatePresetAutoMetadata(kh, {
      step: 674,
      simTimeSec: 54,
      activeFieldLabel: 'rho_prime',
    });

    expect(metaKh.code).toBe('MY-NH');
    expect(metaKh.dimension).toBe('3D');
    expect(metaKh.description).toContain('288×1×88');
    expect(metaKh.description).toContain('non-hydrostatic Line-PCG');
    expect(metaKh.description).toContain('step 674');
    expect(metaKh.tags).toContain('288×1×88');
    expect(metaKh.tags).toContain('NH Line-PCG');
    expect(metaKh.tags).toContain('Beckers U5/MP5');
    expect(metaKh.teaches.length).toBeGreaterThan(30);

    const rhines = createRhinesTurbulenceJetsPreset();
    const metaRh = generatePresetAutoMetadata(rhines);
    expect(metaRh.code).toBe('MY-2D');
    expect(metaRh.topic).toBe('vortices-instability');
    expect(metaRh.description).toContain('β-plane');
    expect(metaRh.tags).toContain('β-Plane');
    expect(metaRh.tags).toContain('Biharmonic ν');
    expect(metaRh.tags).toContain('MP5 Dye');
  });

  it('persists saved presets with captured PNG preview, merges into Experiment Atlas, and supports editing Teaches & deletion', () => {
    const events = vi.fn();
    const unsub = subscribeUserPresets(events);

    const baseCount = listAtlasEntries().length;
    const kh = createLockExchangeNonHydrostaticKHPreset();
    const fakePng = 'data:image/png;base64,iVBORw0KGgoAAAANSUhEUgAAAAEAAAABCAYAAAAfFcSJAAAADUlEQVR42mNk+M9QDwADhgGAWjR9awAAAABJRU5ErkJggg==';

    const saved = saveUserPreset({
      title: 'My Spiral K–H Run',
      code: 'MY-KH',
      topic: 'stratified-mixing',
      description: 'Custom 288x1x88 high-Re lock exchange with crisp multi-turn spirals.',
      teaches: 'Demonstrates overturning Kelvin-Helmholtz roll-up under full 3D non-hydrostatic pressure.',
      tags: ['288×1×88', 'NH Line-PCG', 'K–H Spirals'],
      thumbnailDataUrl: fakePng,
      scenario: kh,
    });

    expect(events).toHaveBeenCalledTimes(1);
    expect(localStorage.getItem(USER_PRESETS_STORAGE_KEY)).toContain('My Spiral K–H Run');
    expect(listUserPresets()).toHaveLength(1);

    const merged = listAtlasEntries();
    expect(merged).toHaveLength(baseCount + 1);
    expect(merged[0].id).toBe(saved.id);
    expect(merged[0].isUserSaved).toBe(true);
    expect(merged[0].thumbnailDataUrl).toBe(fakePng);

    // Edit "Teaches..." metadata
    const edited = updateUserPreset(saved.id, {
      teaches: 'Enriched Teaches note: secondary Holmboe/K–H braid instability and diapycnal RPE mixing.',
      tags: ['288×1×88', 'RPE Mixing'],
    });
    expect(edited?.teaches).toContain('Enriched Teaches note');
    expect(listAtlasEntries()[0].teaches).toContain('Enriched Teaches note');

    // Delete cleanly
    expect(deleteUserPreset(saved.id)).toBe(true);
    expect(listUserPresets()).toHaveLength(0);
    expect(listAtlasEntries()).toHaveLength(baseCount);

    unsub();
  });
});
