import { describe, expect, it } from 'vitest';
import { registerWave3Extensions } from '../../app/registerExtensions';
import { createDefaultScenario } from '../../contracts';
import { listAtlasEntries } from '../../features/atlas/atlasCatalog';
import { SCENARIO_PRESETS } from '../../features/builder/presets';
import {
  detectDeploymentSite,
  evaluateScenarioCustomization,
  extractScenarioAnalyticsProps,
  isAnalyticsConfigured,
  trackBibtexCitationCopied,
  trackLexiconEntryOpened,
  trackSimulationRunStarted,
  trackSimulationRunSummary,
  trackToolUsed,
  trackVersionModalOpened,
} from '../analytics';

describe('PostHog telemetry & use-case segmentation properties', () => {
  it('defaults createDefaultScenario dt to 2s and extracts clean default baseline metadata', () => {
    const def = createDefaultScenario();
    expect(def.time.dt).toBe(2);

    const props = extractScenarioAnalyticsProps(def);
    expect(props.use_case_id).toBe('ic-b-gaussian-wave');
    expect(props.use_case_code).toBe('IC-B');
    expect(props.dimension).toBe('2D');
    expect(props.is_baseline_preset).toBe(true);
    expect(props.is_customized).toBe(false);
    expect(props.config_mode).toBe('default');
    expect(props.customized_param_count).toBe(0);
    expect(props.customized_params).toEqual([]);
    expect(props.dt).toBe(2);
    expect(props.obc_signature).toBe('N:fla|E:fla|S:fla|W:fla');
    expect(props.grid_cells).toBe(64 * 64);
  });

  it('distinguishes customized baseline experiment parameters from defaults', () => {
    const def = createDefaultScenario();
    const modified = {
      ...def,
      time: { ...def.time, dt: 4.5 },
      physics: {
        ...def.physics,
        coriolis: { ...def.physics.coriolis, enabled: !def.physics.coriolis.enabled },
      },
    };

    const evalRes = evaluateScenarioCustomization(modified);
    expect(evalRes.isBaselinePreset).toBe(true);
    expect(evalRes.isCustomized).toBe(true);
    expect(evalRes.configMode).toBe('customized');
    expect(evalRes.customizedParamCount).toBe(2);
    expect(evalRes.customizedParams).toContain('time.dt');
    expect(evalRes.customizedParams).toContain('physics.coriolis.enabled');

    const props = extractScenarioAnalyticsProps(modified);
    expect(props.use_case_code).toBe('IC-B');
    expect(props.config_mode).toBe('customized');
    expect(props.is_customized).toBe(true);
    expect(props.customized_param_count).toBe(2);
  });

  it('maps every curated core & registered Atlas baseline preset to its distinct use_case_code', () => {
    registerWave3Extensions();
    const codes = new Set<string>();
    for (const preset of SCENARIO_PRESETS) {
      const props = extractScenarioAnalyticsProps(preset.create());
      expect(props.use_case_id).toBe(preset.id);
      expect(props.use_case_code).toBe(preset.code);
      expect(props.use_case_category).toBe(preset.category);
      expect(props.is_baseline_preset).toBe(true);
      expect(props.config_mode).toBe('default');
      codes.add(props.use_case_code);
    }
    expect(codes.size).toBe(SCENARIO_PRESETS.length);

    // Also verify extended Atlas presets (GFD, 3D, Planetary) resolve cleanly as baseline defaults
    const atlasEntries = listAtlasEntries({ includeOptionalArchive: true }).filter(
      (e) => !e.isUserSaved,
    );
    expect(atlasEntries.length).toBeGreaterThan(SCENARIO_PRESETS.length);
    for (const entry of atlasEntries) {
      const props = extractScenarioAnalyticsProps(entry.create());
      expect(props.use_case_id).toBe(entry.id);
      expect(props.use_case_code).not.toBe('CUSTOM');
      expect(props.is_baseline_preset).toBe(true);
      expect(props.config_mode).toBe('default');
    }
  });

  it('tags custom scenarios cleanly and safely no-ops all new trackers when VITE_POSTHOG_KEY is unset', () => {
    expect(isAnalyticsConfigured()).toBe(false);
    const custom = {
      ...createDefaultScenario(),
      id: 'my-custom-estuary',
      name: 'My Custom Estuary',
      bathymetry: { preset: 'custom' as const, params: {}, customDepth: [10, 10, 10, 10] },
    };
    const props = extractScenarioAnalyticsProps(custom);
    expect(props.use_case_code).toBe('CUSTOM');
    expect(props.is_baseline_preset).toBe(false);
    expect(props.is_customized).toBe(true);
    expect(props.config_mode).toBe('custom_scenario');
    expect(props.is_custom_bathymetry).toBe(true);

    expect(() =>
      trackSimulationRunStarted({
        scenario: custom,
        backend: 'wasm',
        trigger: 'builder_run',
      }),
    ).not.toThrow();

    expect(() =>
      trackSimulationRunSummary({
        scenario: custom,
        backend: 'wasm',
        stepsExecuted: 50,
        simTimeSec: 100,
        avgStepMs: 0.42,
        maxCfl: 0.04,
        finalWetFraction: 1,
        unstable: false,
        reason: 'pause',
      }),
    ).not.toThrow();

    expect(() =>
      trackToolUsed('export', 'mohid_zip', { use_case_id: custom.id }),
    ).not.toThrow();

    expect(() =>
      trackLexiconEntryOpened('eq-continuity', 'workspace', {
        entryTitle: 'Continuity Equation',
        entryCategory: 'equation',
        staggerLocation: 'T',
      }),
    ).not.toThrow();

    expect(() =>
      trackVersionModalOpened({
        version: '6.3.0',
        gitSha: 'abc1234',
        buildDate: '2026-12-30',
      }),
    ).not.toThrow();

    expect(() =>
      trackBibtexCitationCopied({
        version: '6.3.0',
        gitSha: 'abc1234',
        copied: true,
      }),
    ).not.toThrow();
  });

  it('classifies deployment hostnames into the canonical site enum', () => {
    expect(detectDeploymentSite('shel-wasm-lab.guillaume-riflet.workers.dev')).toBe('cloudflare');
    expect(detectDeploymentSite('shel.pages.dev')).toBe('cloudflare');
    expect(detectDeploymentSite('guillaume7.github.io')).toBe('github');
    expect(detectDeploymentSite('localhost')).toBe('localhost');
    expect(detectDeploymentSite('127.0.0.1')).toBe('localhost');
    expect(detectDeploymentSite('my-machine.local')).toBe('localhost');
    expect(detectDeploymentSite('example.org')).toBe('unknown');
    expect(detectDeploymentSite('')).toBe('unknown');
  });
});
