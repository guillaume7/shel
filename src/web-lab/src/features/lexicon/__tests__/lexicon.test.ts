import { describe, expect, it } from 'vitest';
import katex from 'katex';
import type { LexiconCategory } from '../../../contracts';
import { buildStencilSpec } from '../../stencil-lab';
import {
  LEXICON_BY_ID,
  LEXICON_ENTRIES,
  resolveLexiconEntry,
} from '../lexiconData';

describe('Embedded Geophysics & Numerical Methods Lexicon', () => {
  it('contains at least 35 unique entries covering all 6 categories', () => {
    expect(LEXICON_ENTRIES.length).toBeGreaterThanOrEqual(35);

    const ids = LEXICON_ENTRIES.map((e) => e.id);
    expect(new Set(ids).size).toBe(ids.length);

    const categories: LexiconCategory[] = [
      'equation',
      'variable',
      'algorithm',
      'boundary_condition',
      'diagnostic',
      'secret_recipe',
    ];
    for (const cat of categories) {
      const count = LEXICON_ENTRIES.filter((e) => e.category === cat).length;
      expect(count, `Category ${cat} should have entries`).toBeGreaterThanOrEqual(4);
    }
  });

  it('has zero broken relatedIds cross-references and no self-references', () => {
    for (const entry of LEXICON_ENTRIES) {
      for (const relId of entry.relatedIds) {
        expect(relId, `Self-link in ${entry.id}`).not.toBe(entry.id);
        expect(
          LEXICON_BY_ID.has(relId),
          `Broken relatedId "${relId}" referenced by "${entry.id}"`,
        ).toBe(true);
      }
    }
  });

  it('renders every symbolLatex and display equation cleanly with strict KaTeX', () => {
    for (const entry of LEXICON_ENTRIES) {
      if (entry.symbolLatex) {
        expect(() =>
          katex.renderToString(entry.symbolLatex!, {
            displayMode: false,
            throwOnError: true,
            strict: 'ignore',
          }),
        ).not.toThrow();
      }
      expect(entry.equationsLatex.length, `${entry.id} must have >= 1 equation`).toBeGreaterThan(0);
      for (const eq of entry.equationsLatex) {
        expect(() =>
          katex.renderToString(eq, {
            displayMode: true,
            throwOnError: true,
            strict: 'ignore',
          }),
        ).not.toThrow();
      }
    }
  });

  it('contains all canonical SHEL Secret Recipes and resolves stencilPreset jump links', () => {
    const requiredSecrets = [
      'recipe-rhseta-zero',
      'recipe-obc-order',
      'recipe-flather-sign',
      'recipe-hold-unfiltered',
    ];
    for (const id of requiredSecrets) {
      const entry = LEXICON_BY_ID.get(id);
      expect(entry, `Missing secret recipe ${id}`).toBeDefined();
      expect(entry?.category).toBe('secret_recipe');
    }

    const withPresets = LEXICON_ENTRIES.filter((e) => e.stencilPreset);
    expect(withPresets.length).toBeGreaterThanOrEqual(10);

    for (const entry of withPresets) {
      const p = entry.stencilPreset!;
      const stencil = buildStencilSpec({
        property: p.property,
        subTerm: 'full',
        topology: p.topology,
        boundaryMask: p.boundaryMask,
        wallSlip: p.wallSlip ?? 'noslip',
        openBcScheme: p.openBcScheme ?? 'radiative',
      });
      expect(stencil.contributors.length).toBeGreaterThan(0);
      expect(stencil.arrows.length).toBeGreaterThan(0);
    }
  });

  it('resolves exact, cross-stream alias, and fallback lexicon queries gracefully', () => {
    expect(resolveLexiconEntry('obc-flather')?.id).toBe('obc-flather');
    expect(resolveLexiconEntry('flather')?.id).toBe('obc-flather');
    expect(resolveLexiconEntry('algo-asselin')?.id).toBe('algo-leapfrog-asselin');
    expect(resolveLexiconEntry('var-f')?.id).toBe('var-f-beta');
    expect(resolveLexiconEntry('var-H')?.id).toBe('var-h');
    expect(resolveLexiconEntry('eq-momentum')?.id).toBe('eq-momentum-u');
    expect(resolveLexiconEntry('secret-obc-order')?.id).toBe('recipe-obc-order');
    expect(resolveLexiconEntry('algo-wetdry')?.id).toBe('algo-wetting-drying');
    expect(resolveLexiconEntry('obc-closed')?.id).toBe('bc-closed-noslip-freeslip');
    expect(resolveLexiconEntry('diag-enstrophy')?.id).toBe('diag-curl');
    expect(resolveLexiconEntry(null)).toBeNull();
    expect(resolveLexiconEntry('nonexistent-xyz-999')).toBeNull();
  });
});
