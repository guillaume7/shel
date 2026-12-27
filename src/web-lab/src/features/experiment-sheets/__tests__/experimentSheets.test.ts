import { describe, expect, it } from 'vitest';
import {
  ALL_EXPERIMENT_MODES,
  createDefaultScenario,
  EXPERIMENT_CONTRACT_SCHEMA,
} from '../../../contracts';
import { createInternalGaussPreset } from '../../baroclinic/baroclinicPresets';
import { PLANETARY_FLAGSHIP_PRESETS } from '../../planetary/planetaryPresets';
import {
  createOwsPapa1DPreset,
  createVerzicco1997VortexPreset,
} from '../../presets-gfd/hydro3dPresets';
import {
  buildExperimentContract,
  buildExperimentSheetFile,
  buildModeBaselineContract,
  createModeBaselineScenario,
  inferExperimentMode,
  renderExperimentSheetHtml,
  renderExperimentSheetLatex,
  renderExperimentSheetMarkdown,
} from '../index';

describe('Model-Agnostic Experiment Setup Contracts & Sheet Exporters', () => {
  it('generates clean, zero-diff baseline contracts for all 6 canonical modes', () => {
    for (const mode of ALL_EXPERIMENT_MODES) {
      const contract = buildModeBaselineContract(mode, {
        generatedAtIso: '2026-12-27T00:00:00.000Z',
      });
      expect(contract.schemaVersion).toBe(EXPERIMENT_CONTRACT_SCHEMA);
      expect(contract.mode).toBe(mode);
      expect(contract.isModeBaseline).toBe(true);
      expect(contract.totalParameters).toBeGreaterThanOrEqual(8);
      expect(contract.modifiedParameters).toBe(0);
      expect(contract.parameters.every((p) => p.isDefault)).toBe(true);
      expect(contract.derivedScales.length).toBeGreaterThan(0);
      expect(contract.modelCrosswalk.length).toBeGreaterThanOrEqual(3);
      expect(contract.fingerprint).toMatch(/^shel-exp-[0-9a-f]{16}$/);

      // Simplified sheet for a pure baseline reports zero modifications cleanly
      const mdSimplified = renderExperimentSheetMarkdown(contract, { variant: 'simplified' });
      expect(mdSimplified).toContain(`All ${contract.totalParameters} parameters match`);
    }
  });

  it('infers all 6 canonical modes univocally from real SHEL experiments', () => {
    const w2 = PLANETARY_FLAGSHIP_PRESETS.find((p) => p.id === 'p5-williamson-2')!;
    const hs3d = PLANETARY_FLAGSHIP_PRESETS.find((p) => p.id === 'p5-held-suarez-3d')!;
    const ogcm3d = PLANETARY_FLAGSHIP_PRESETS.find((p) => p.id === 'p5-earth-3d-ocean')!;

    expect(inferExperimentMode(createOwsPapa1DPreset())).toBe('1d_column');
    expect(inferExperimentMode(createDefaultScenario())).toBe('2d_barotropic');
    expect(inferExperimentMode(createInternalGaussPreset())).toBe('2.5d_isopycnal');
    expect(inferExperimentMode(createVerzicco1997VortexPreset())).toBe('3d_baroclinic');
    expect(inferExperimentMode(w2)).toBe('2d_planetary');
    expect(inferExperimentMode(hs3d)).toBe('3d_planetary');
    expect(inferExperimentMode(ogcm3d)).toBe('3d_planetary');
  });

  it('computes deterministic fingerprints and detects single-parameter mutations including Track 3/4 options', () => {
    const base3d = createModeBaselineScenario('3d_baroclinic');
    const c1 = buildExperimentContract(base3d, { generatedAtIso: '2026-12-27T00:00:00.000Z' });
    const c2 = buildExperimentContract(base3d, { generatedAtIso: '2026-12-27T00:00:00.000Z' });
    expect(c1.fingerprint).toBe(c2.fingerprint);
    expect(c1.modifiedParameters).toBe(0);

    const mutated = structuredClone(base3d);
    mutated.stage2!.precisionCureMode = 'bg_split_sr';
    mutated.stage2!.coriolisOrder3d = 4;
    mutated.stage2!.barotropicCoupling = true;

    const cMod = buildExperimentContract(mutated, { generatedAtIso: '2026-12-27T00:00:00.000Z' });
    expect(cMod.fingerprint).not.toBe(c1.fingerprint);
    expect(cMod.modifiedParameters).toBe(3);

    const modKeys = cMod.parameters.filter((p) => !p.isDefault).map((p) => p.key);
    expect(modKeys).toContain('numerics.3d.precision_cure_mode');
    expect(modKeys).toContain('numerics.3d.coriolis_order');
    expect(modKeys).toContain('numerics.3d.barotropic_coupling');
  });

  it('renders Baseline vs. Simplified sheets cleanly in Markdown, HTML, and LaTeX', () => {
    const exp = createVerzicco1997VortexPreset();
    const contract = buildExperimentContract(exp, { generatedAtIso: '2026-12-27T00:00:00.000Z' });
    expect(contract.modifiedParameters).toBeGreaterThan(0);
    expect(contract.modifiedParameters).toBeLessThan(contract.totalParameters);

    // Markdown
    const mdBase = renderExperimentSheetMarkdown(contract, { variant: 'baseline' });
    const mdSimp = renderExperimentSheetMarkdown(contract, { variant: 'simplified' });
    expect(mdBase).toContain('| Parameter | Symbol | Value | Default | Units | Status |');
    expect(mdSimp).toContain('| Parameter | Symbol | Value | Mode Default | Units |');
    expect(mdSimp.length).toBeLessThan(mdBase.length);
    expect(mdBase).toContain('ROMS');
    expect(mdBase).toContain('MOHID');
    expect(mdBase).toContain('NEMO');

    // HTML
    const htmlBase = renderExperimentSheetHtml(contract, { variant: 'baseline' });
    const htmlSimp = renderExperimentSheetHtml(contract, { variant: 'simplified' });
    expect(htmlBase).toContain('<!DOCTYPE html>');
    expect(htmlBase).toContain('@media print');
    expect(htmlBase).toContain(contract.fingerprint);
    expect(htmlSimp).toContain('Simplified Setup Sheet');
    expect(htmlSimp.length).toBeLessThan(htmlBase.length);

    // LaTeX (fragment & standalone)
    const texFrag = renderExperimentSheetLatex(contract, {
      variant: 'simplified',
      standaloneLatex: false,
    });
    const texStandalone = renderExperimentSheetLatex(contract, {
      variant: 'baseline',
      standaloneLatex: true,
    });
    expect(texFrag).toContain('\\begin{longtable}');
    expect(texFrag).toContain('\\toprule');
    expect(texFrag).not.toContain('\\documentclass');
    expect(texStandalone).toContain('\\documentclass[10pt,a4paper]{article}');
    expect(texStandalone).toContain('\\end{document}');
    expect(texStandalone).toContain('\\begin{longtable}');

    // File builder metadata
    const file = buildExperimentSheetFile(contract, 'latex', { variant: 'simplified' });
    expect(file.filename).toBe('verzicco-1997-baroclinic-vortex.simplified.sheet.tex');
    expect(file.mimeType).toContain('tex');
  });
});
