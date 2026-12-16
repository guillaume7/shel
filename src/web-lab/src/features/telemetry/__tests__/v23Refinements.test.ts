import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { describe, expect, it } from 'vitest';
import { CreditsModal, SHEL_BIBTEX_CITATIONS } from '../../../app/CreditsModal';
import { SHEL_BUILD_INFO } from '../../../app/buildInfo';
import { SCENARIO_PRESETS } from '../../builder/presets';
import { FV_PRESETS } from '../../fv-controls/fvPresets';
import { GFD_PRESETS, createVonKarmanSustainedPreset } from '../../presets-gfd/gfdPresets';
import { HYDRO3D_PRESETS } from '../../presets-gfd/hydro3dPresets';
import { BAROCLINIC_PRESETS, BaroclinicControlDrawer, TwoLayerBuilderKit, createInternalGaussPreset } from '../../baroclinic';
import { build3DQuiverSegments, build3DStreamlineSegments } from '../surface3DVectorHelpers';

describe('v2.3.0 Refinements: Presets, 3D Vectors/Streamlines, 2-Layer Split & Credits', () => {
  it('uses Flather for radiative open boundaries across core presets and max 256 zonal grid for Von Karman', () => {
    for (const meta of SCENARIO_PRESETS) {
      const s = meta.create();
      for (const side of Object.values(s.boundaryConditions.sides)) {
        expect(side.kind).not.toBe('radiative');
      }
    }

    expect(SCENARIO_PRESETS.some((p) => p.id === 'island-wake-vortex')).toBe(false);

    const b1Wake = createVonKarmanSustainedPreset();
    expect(b1Wake.grid.nx).toBe(256);
    expect(b1Wake.grid.ny).toBe(96);
    expect(b1Wake.boundaryConditions.sides.west.kind).toBe('inflow_geostrophic');
    expect(b1Wake.dyeEmitters?.length).toBeGreaterThan(0);
    expect(b1Wake.teaches?.trim().length).toBeGreaterThan(20);

    // Every preset across core + all extension packs must carry a pedagogical `teaches` note
    for (const p of [...FV_PRESETS, ...GFD_PRESETS, ...BAROCLINIC_PRESETS, ...HYDRO3D_PRESETS]) {
      expect(p.teaches?.trim().length, `Missing teaches note on ${p.id}`).toBeGreaterThan(20);
    }
  });

  it('builds finite 3D UV quiver and RK2 streamline segments draped on displaced 3D surface with +v -> -Z', () => {
    const nx = 16;
    const ny = 12;
    const count = nx * ny;
    const surfaceY = new Float32Array(count).fill(0.25);
    const uField = new Float32Array(count).fill(0.5); // Eastward (+X)
    const vField = new Float32Array(count).fill(0.5); // Northward (-Z)
    const staticMask = new Uint8Array(count).fill(1);

    const quivers = build3DQuiverSegments({
      nx,
      ny,
      widthX: 10,
      depthZ: 7.5,
      surfaceY,
      uField,
      vField,
      staticMask,
      yOffset: 0.05,
    });
    expect(quivers.length).toBeGreaterThan(0);
    expect(quivers.length % 18).toBe(0); // 3 line segments (shaft + 2 wings) * 2 verts * 3 coords
    // First quiver shaft: x1 > x0 (+u -> +X), z1 < z0 (+v -> -Z), y == 0.30
    expect(quivers[3]).toBeGreaterThan(quivers[0]);
    expect(quivers[5]).toBeLessThan(quivers[2]);
    expect(quivers[1]).toBeCloseTo(0.3, 4);

    const streams = build3DStreamlineSegments({
      nx,
      ny,
      widthX: 10,
      depthZ: 7.5,
      surfaceY,
      uField,
      vField,
      staticMask,
      yOffset: 0.06,
    });
    expect(streams.length).toBeGreaterThan(0);
    expect(streams.length % 6).toBe(0);
    expect(streams[1]).toBeCloseTo(0.31, 4);
  });

  it('splits 2-layer configuration into Model Builder (TwoLayerBuilderKit) and read-only locked Live Lab drawer', () => {
    const twoLayerScenario = createInternalGaussPreset();
    const builderHtml = renderToStaticMarkup(
      createElement(TwoLayerBuilderKit, {
        scenario: twoLayerScenario,
        onChangeScenario: () => {},
      }),
    );
    expect(builderHtml).toContain('Density Contrast');
    expect(builderHtml).toContain('Rest Pycnocline Depth');
    expect(builderHtml).toContain('One-Click 2.5D Baroclinic Presets');

    const liveDrawerHtml = renderToStaticMarkup(
      createElement(BaroclinicControlDrawer, {
        scenarioOverride: twoLayerScenario,
        onSelectField: () => {},
        onEditScenario: () => {},
      }),
    );
    expect(liveDrawerHtml).toContain('2.5D ACTIVE');
    expect(liveDrawerHtml).toContain('locked inside');
    expect(liveDrawerHtml).not.toContain('Apply &amp; Re-Initialize Two-Layer Solver');
    expect(liveDrawerHtml).toContain('Inspect 2D Baroclinic Field');
  });

  it('renders CreditsModal with build/version, Guillaume Riflet as Product Owner, PhD thesis and MATLAB SHEL citations', () => {
    const html = renderToStaticMarkup(
      createElement(CreditsModal, { isOpen: true, onClose: () => {} }),
    );
    expect(html).toContain(`v${SHEL_BUILD_INFO.version}`);
    expect(html).toContain('Guillaume Riflet');
    expect(html).toContain('Product Owner');
    expect(html).toContain('Downscaling large-scale ocean-basin solutions');
    expect(html).toContain('MATLAB');
    expect(SHEL_BIBTEX_CITATIONS).toContain('@phdthesis{riflet2010downscaling');
    expect(SHEL_BIBTEX_CITATIONS).toContain('@techreport{riflet2010shel');
  });
});
