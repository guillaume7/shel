import { describe, expect, it } from 'vitest';
import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import katex from 'katex';
import { BOUNDARY_BIT, type StencilQuery } from '../../../contracts';
import { createTartinville1998FreshwaterCylinderPreset } from '../../presets-gfd/hydro3dPresets';
import { LEXICON_BY_ID } from '../../lexicon';
import { ArakawaCGridCanvas } from '../ArakawaCGridCanvas';
import { Hydro3DStencilPanel } from '../Hydro3DStencilPanel';
import {
  ALL_NONEMPTY_MASKS,
  ALL_OPEN_BC_SCHEMES,
  ALL_PROPERTIES,
  ALL_WALL_SLIPS,
  buildStencilSpec,
  decodeBoundaryMask,
  getValidSubTerms,
} from '../stencilGenerator';

describe('2D Arakawa C-Grid Stencil Generator — Exhaustive Matrix & SHEL Invariants', () => {
  it('covers ALL 484 property × topology × bitmask × BC combinations with valid KaTeX and cross-links', () => {
    let evaluatedCount = 0;

    const assertValidSpec = (query: StencilQuery) => {
      const spec = buildStencilSpec(query);
      evaluatedCount += 1;

      expect(spec.title.length).toBeGreaterThan(0);
      expect(spec.topologySummary.length).toBeGreaterThan(0);
      expect(spec.contributors.length, `contributors empty for ${JSON.stringify(query)}`).toBeGreaterThan(0);
      expect(spec.arrows.length, `arrows empty for ${JSON.stringify(query)}`).toBeGreaterThan(0);
      expect(spec.pseudocode.length).toBeGreaterThan(0);
      expect(spec.latexFormula.length).toBeGreaterThan(0);

      // Verify exact boundary segment count matches active bitmask popcount
      const expectedSegments =
        query.topology === 'inner' ? 0 : decodeBoundaryMask(query.boundaryMask).count;
      expect(spec.boundarySegments.length).toBe(expectedSegments);

      // Verify strict KaTeX compilation on formula and every contributor weight
      expect(
        () =>
          katex.renderToString(spec.latexFormula, {
            displayMode: true,
            throwOnError: true,
            strict: 'ignore',
          }),
        `Invalid LaTeX for ${JSON.stringify(query)}: ${spec.latexFormula}`,
      ).not.toThrow();

      for (const c of spec.contributors) {
        expect(
          () =>
            katex.renderToString(c.weightFormula, {
              displayMode: false,
              throwOnError: true,
              strict: 'ignore',
            }),
          `Invalid weightFormula for ${c.id} in ${JSON.stringify(query)}: ${c.weightFormula}`,
        ).not.toThrow();
      }

      // Verify every referenced lexiconId exists in LEXICON_BY_ID
      expect(spec.lexiconIds.length).toBeGreaterThan(0);
      for (const lexId of spec.lexiconIds) {
        expect(
          LEXICON_BY_ID.has(lexId),
          `Broken lexiconId "${lexId}" in stencil ${JSON.stringify(query)}`,
        ).toBe(true);
      }
    };

    for (const property of ALL_PROPERTIES) {
      // 1. Inner (bitmask = 0)
      assertValidSpec({
        property,
        subTerm: 'full',
        topology: 'inner',
        boundaryMask: 0,
        wallSlip: 'noslip',
        openBcScheme: 'radiative',
      });

      // 2. All 15 closed bitmasks × 2 wall slip modes = 30
      for (const mask of ALL_NONEMPTY_MASKS) {
        for (const wallSlip of ALL_WALL_SLIPS) {
          assertValidSpec({
            property,
            subTerm: 'full',
            topology: 'closed',
            boundaryMask: mask,
            wallSlip,
            openBcScheme: 'radiative',
          });
        }
      }

      // 3. All 15 open bitmasks × 5 open BC schemes = 75
      for (const mask of ALL_NONEMPTY_MASKS) {
        for (const openBcScheme of ALL_OPEN_BC_SCHEMES) {
          assertValidSpec({
            property,
            subTerm: 'full',
            topology: 'open',
            boundaryMask: mask,
            wallSlip: 'noslip',
            openBcScheme,
          });
        }
      }

      // 4. All 15 dry-wet bitmasks = 15
      for (const mask of ALL_NONEMPTY_MASKS) {
        assertValidSpec({
          property,
          subTerm: 'full',
          topology: 'dry_wet',
          boundaryMask: mask,
          wallSlip: 'noslip',
          openBcScheme: 'radiative',
        });
      }
    }

    // 4 properties × (1 + 30 + 75 + 15) = 4 × 121 = 484
    expect(evaluatedCount).toBe(484);
  });

  it('evaluates all sub-terms cleanly for momentum_u, momentum_v, and tracer', () => {
    for (const property of ALL_PROPERTIES) {
      for (const subTerm of getValidSubTerms(property)) {
        for (const topology of ['inner', 'closed', 'dry_wet'] as const) {
          const spec = buildStencilSpec({
            property,
            subTerm,
            topology,
            boundaryMask: topology === 'inner' ? 0 : BOUNDARY_BIT.NORTH | BOUNDARY_BIT.WEST,
            wallSlip: 'noslip',
            openBcScheme: 'radiative',
          });
          expect(spec.contributors.length).toBeGreaterThan(0);
          expect(spec.arrows.length).toBeGreaterThan(0);
          expect(() =>
            katex.renderToString(spec.latexFormula, {
              displayMode: true,
              throwOnError: true,
              strict: 'ignore',
            }),
          ).not.toThrow();
        }
      }
    }
  });

  it('matches canonical SHEL Flather outward-normal signs (East +, West -, North +, South -)', () => {
    // East open u => +sqrt(g/H) * eta
    const eastU = buildStencilSpec({
      property: 'momentum_u',
      subTerm: 'full',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.EAST,
      wallSlip: 'noslip',
      openBcScheme: 'flather',
    });
    expect(eastU.targetNode.dx).toBe(0.5);
    expect(eastU.latexFormula).toContain('+\\,m_u\\sqrt{\\frac{g}{H^{n+1}_{i,j}}}');
    expect(eastU.contributors.find((c) => c.id === 'flather-eta-new')?.sign).toBe(1);
    expect(eastU.pseudocode).toContain('+1.0 * mask_u[East]');

    // West open u => -sqrt(g/H) * eta
    const westU = buildStencilSpec({
      property: 'momentum_u',
      subTerm: 'full',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.WEST,
      wallSlip: 'noslip',
      openBcScheme: 'flather',
    });
    expect(westU.targetNode.dx).toBe(-0.5);
    expect(westU.latexFormula).toContain('-\\,m_u\\sqrt{\\frac{g}{H^{n+1}_{i,j}}}');
    expect(westU.contributors.find((c) => c.id === 'flather-eta-new')?.sign).toBe(-1);
    expect(westU.pseudocode).toContain('-1.0 * mask_u[West]');

    // North open v => +sqrt(g/H) * eta
    const northV = buildStencilSpec({
      property: 'momentum_v',
      subTerm: 'full',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.NORTH,
      wallSlip: 'noslip',
      openBcScheme: 'flather',
    });
    expect(northV.targetNode.dy).toBe(0.5);
    expect(northV.latexFormula).toContain('+\\,m_v\\sqrt{\\frac{g}{H^{n+1}_{i,j}}}');
    expect(northV.contributors.find((c) => c.id === 'flather-eta-new')?.sign).toBe(1);
    expect(northV.pseudocode).toContain('+1.0 * mask_v[North]');

    // South open v => -sqrt(g/H) * eta
    const southV = buildStencilSpec({
      property: 'momentum_v',
      subTerm: 'full',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.SOUTH,
      wallSlip: 'noslip',
      openBcScheme: 'flather',
    });
    expect(southV.targetNode.dy).toBe(-0.5);
    expect(southV.latexFormula).toContain('-\\,m_v\\sqrt{\\frac{g}{H^{n+1}_{i,j}}}');
    expect(southV.contributors.find((c) => c.id === 'flather-eta-new')?.sign).toBe(-1);
    expect(southV.pseudocode).toContain('-1.0 * mask_v[South]');
  });

  it('marks RHSeta = 0 on open T-strips and documents Pass 1/Pass 2 corner resolution', () => {
    for (const mask of ALL_NONEMPTY_MASKS) {
      for (const openBcScheme of ALL_OPEN_BC_SCHEMES) {
        const spec = buildStencilSpec({
          property: 'waterlevel_continuity',
          subTerm: 'full',
          topology: 'open',
          boundaryMask: mask,
          wallSlip: 'noslip',
          openBcScheme,
        });
        expect(spec.pseudocode).toContain('RHSeta[j, i] = 0.0');
        expect(spec.latexFormula).toContain('\\mathrm{RHS}_{\\eta;i,j}');
        expect(spec.lexiconIds).toContain('recipe-rhseta-zero');
      }
    }

    // Multi-side corner N+E explicitly highlights Pass 1 (S/N) -> Pass 2 (W/E) corner overwrite
    const neCorner = buildStencilSpec({
      property: 'waterlevel_continuity',
      subTerm: 'full',
      topology: 'open',
      boundaryMask: BOUNDARY_BIT.NORTH | BOUNDARY_BIT.EAST,
      wallSlip: 'noslip',
      openBcScheme: 'radiative',
    });
    expect(neCorner.latexFormula).toContain('Pass 1');
    expect(neCorner.latexFormula).toContain('Pass 2');
    expect(neCorner.secretRecipeNote).toContain('Pass 2 (W/E)');
  });

  it('zeroes tangential neighbor masks in closed no-slip while preserving them in closed free-slip', () => {
    // momentum_u along closed North wall (mask = 1)
    const uNoSlip = buildStencilSpec({
      property: 'momentum_u',
      subTerm: 'full',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.NORTH,
      wallSlip: 'noslip',
      openBcScheme: 'radiative',
    });
    const uFreeSlip = buildStencilSpec({
      property: 'momentum_u',
      subTerm: 'full',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.NORTH,
      wallSlip: 'freeslip',
      openBcScheme: 'radiative',
    });

    const uTanNoSlip = uNoSlip.contributors.find((c) => c.id === 'tan-pos-vel');
    const uTanFreeSlip = uFreeSlip.contributors.find((c) => c.id === 'tan-pos-vel');
    expect(uTanNoSlip?.active).toBe(false);
    expect(uTanNoSlip?.sign).toBe(0);
    expect(uTanNoSlip?.maskFactor).toContain('0');
    expect(uTanFreeSlip?.active).toBe(true);
    expect(uTanFreeSlip?.sign).toBe(1);
    expect(uTanFreeSlip?.maskFactor).toContain('1');

    // momentum_v along closed East+West channel (mask = 10)
    const vNoSlip = buildStencilSpec({
      property: 'momentum_v',
      subTerm: 'full',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.EAST | BOUNDARY_BIT.WEST,
      wallSlip: 'noslip',
      openBcScheme: 'radiative',
    });
    const vFreeSlip = buildStencilSpec({
      property: 'momentum_v',
      subTerm: 'full',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.EAST | BOUNDARY_BIT.WEST,
      wallSlip: 'freeslip',
      openBcScheme: 'radiative',
    });

    expect(vNoSlip.contributors.find((c) => c.id === 'tan-pos-vel')?.active).toBe(false);
    expect(vNoSlip.contributors.find((c) => c.id === 'tan-neg-vel')?.active).toBe(false);
    expect(vFreeSlip.contributors.find((c) => c.id === 'tan-pos-vel')?.active).toBe(true);
    expect(vFreeSlip.contributors.find((c) => c.id === 'tan-neg-vel')?.active).toBe(true);
  });

  it('renders 3D Baroclinic Stencil Lab panel cleanly with Beckers Vandermonde & Kronecker schemes', () => {
    const html = renderToStaticMarkup(
      createElement(Hydro3DStencilPanel, {
        scenario: createTartinville1998FreshwaterCylinderPreset(),
        onApplyMethodToScenario: () => {},
      }),
    );
    expect(html).toContain('Beckers Vandermonde 1D Face Reconstruction');
    expect(html).toContain('Kronecker Coriolis');
    expect(html).toContain('Div-Free U/V Control Volume');
    expect(html).toContain('Hydrostatic PG &amp; Continuity w');
    expect(html).toContain('Implicit Vertical Thomas');
    expect(html).toContain('Apply n=5 to Scenario');
    expect(html).toContain('katex');
  });

  it('adapts stencil grid (3×3 -> 5×5 -> 7×7) and renders exact KaTeX formulas for U1-2D..U5-2D & Beckers U3/U5', () => {
    const schemes = [
      { id: 'upwind_first' as const, expectedGrid: '3×3' },
      { id: 'muscl' as const, expectedGrid: '5×5' },
      { id: 'beckers_u3' as const, expectedGrid: '5×5' },
      { id: 'beckers_u5' as const, expectedGrid: '7×7' },
      { id: 'u1_2d' as const, expectedGrid: '3×3' },
      { id: 'muscl_2d' as const, expectedGrid: '5×5' },
      { id: 'u3_2d' as const, expectedGrid: '5×5' },
      { id: 'u5_2d' as const, expectedGrid: '7×7' },
    ];

    for (const { id, expectedGrid } of schemes) {
      const spec = buildStencilSpec({
        property: 'momentum_u',
        subTerm: 'advection',
        topology: 'inner',
        boundaryMask: 0,
        wallSlip: 'noslip',
        openBcScheme: 'radiative',
        advectionScheme: id,
      });

      // Strict KaTeX verification on formula and contributor weights
      expect(() =>
        katex.renderToString(spec.latexFormula, { displayMode: true, throwOnError: true, strict: 'ignore' }),
      ).not.toThrow();
      for (const c of spec.contributors) {
        expect(() =>
          katex.renderToString(c.weightFormula, { displayMode: false, throwOnError: true, strict: 'ignore' }),
        ).not.toThrow();
      }
      for (const lexId of spec.lexiconIds) {
        expect(LEXICON_BY_ID.has(lexId)).toBe(true);
      }

      const canvasHtml = renderToStaticMarkup(
        createElement(ArakawaCGridCanvas, {
          stencil: spec,
          hoveredId: null,
          selectedId: null,
          onHoverChange: () => {},
          onSelectChange: () => {},
        }),
      );
      expect(canvasHtml).toContain(`${expectedGrid} Adaptive Cell Neighborhood`);
    }

    // Verify U5-2D masks dry/land cells properly on East boundary
    const u5EastLand = buildStencilSpec({
      property: 'momentum_u',
      subTerm: 'advection',
      topology: 'closed',
      boundaryMask: BOUNDARY_BIT.EAST,
      wallSlip: 'noslip',
      openBcScheme: 'radiative',
      advectionScheme: 'u5_2d',
    });
    expect(u5EastLand.contributors.length).toBe(29);
    expect(u5EastLand.contributors.some((c) => c.dx > 0 && !c.active)).toBe(true);
    expect(u5EastLand.contributors.some((c) => c.dx <= 0 && c.active)).toBe(true);
  });

  it('renders adaptive Cor2 (2×2 -> 3×3), Cor4 (4×4 -> 5×5), and Cor6 (6×6 -> 7×7) Kronecker Coriolis stencils with strict KaTeX', () => {
    const cases = [
      { order: 2 as const, expectedNodes: 4, expectedGrid: '3×3' },
      { order: 4 as const, expectedNodes: 16, expectedGrid: '5×5' },
      { order: 6 as const, expectedNodes: 36, expectedGrid: '7×7' },
    ];

    for (const { order, expectedNodes, expectedGrid } of cases) {
      const spec = buildStencilSpec({
        property: 'momentum_u',
        subTerm: 'coriolis',
        topology: 'inner',
        boundaryMask: 0,
        wallSlip: 'noslip',
        openBcScheme: 'radiative',
        coriolisOrder: order,
      });

      expect(spec.contributors).toHaveLength(expectedNodes);
      expect(() =>
        katex.renderToString(spec.latexFormula, { displayMode: true, throwOnError: true, strict: 'ignore' }),
      ).not.toThrow();
      for (const c of spec.contributors) {
        expect(() =>
          katex.renderToString(c.weightFormula, { displayMode: false, throwOnError: true, strict: 'ignore' }),
        ).not.toThrow();
      }
      for (const lexId of spec.lexiconIds) {
        expect(LEXICON_BY_ID.has(lexId)).toBe(true);
      }

      const canvasHtml = renderToStaticMarkup(
        createElement(ArakawaCGridCanvas, {
          stencil: spec,
          hoveredId: null,
          selectedId: null,
          onHoverChange: () => {},
          onSelectChange: () => {},
        }),
      );
      expect(canvasHtml).toContain(`${expectedGrid} Adaptive Cell Neighborhood`);
    }
  });
});
