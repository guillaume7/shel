import { describe, expect, it } from 'vitest';
import { createDefaultScenario } from '../../contracts';
import { SCENARIO_PRESETS } from '../../features/builder/presets';
import {
  extractScenarioAnalyticsProps,
  isAnalyticsConfigured,
  trackSimulationRunStarted,
  trackSimulationRunSummary,
} from '../analytics';

describe('PostHog telemetry & use-case segmentation properties', () => {
  it('defaults createDefaultScenario dt to 2s and extracts clean use-case metadata', () => {
    const def = createDefaultScenario();
    expect(def.time.dt).toBe(2);

    const props = extractScenarioAnalyticsProps(def);
    expect(props.use_case_id).toBe('ic-b-gaussian-wave');
    expect(props.use_case_code).toBe('IC-B');
    expect(props.dt).toBe(2);
    expect(props.obc_signature).toBe('N:fla|E:fla|S:fla|W:fla');
    expect(props.grid_cells).toBe(64 * 64);
  });

  it('maps every curated preset to its distinct use_case_code and category', () => {
    const codes = new Set<string>();
    for (const preset of SCENARIO_PRESETS) {
      const props = extractScenarioAnalyticsProps(preset.create());
      expect(props.use_case_id).toBe(preset.id);
      expect(props.use_case_code).toBe(preset.code);
      expect(props.use_case_category).toBe(preset.category);
      codes.add(props.use_case_code);
    }
    expect(codes.size).toBe(SCENARIO_PRESETS.length);
  });

  it('tags custom scenarios cleanly and safely no-ops when VITE_POSTHOG_KEY is unset', () => {
    expect(isAnalyticsConfigured()).toBe(false);
    const custom = {
      ...createDefaultScenario(),
      id: 'my-custom-estuary',
      name: 'My Custom Estuary',
      bathymetry: { preset: 'custom' as const, params: {}, customDepth: [10, 10, 10, 10] },
    };
    const props = extractScenarioAnalyticsProps(custom);
    expect(props.use_case_code).toBe('CUSTOM');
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
  });
});
