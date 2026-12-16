import { createElement } from 'react';
import { renderToStaticMarkup } from 'react-dom/server';
import { beforeAll, describe, expect, it } from 'vitest';
import { registerWave3Extensions } from '../../../app/registerExtensions';
import { ExperimentAtlasWorkspace, listAtlasEntries, PresetThumbnail } from '../index';

describe('Experiment Atlas Discovery Workspace & Scientific Thumbnails', () => {
  beforeAll(() => {
    registerWave3Extensions();
  });

  it('indexes all 36 curated GFD presets with complete facets and teaches notes', () => {
    const entries = listAtlasEntries();
    expect(entries).toHaveLength(36);

    const ids = new Set(entries.map((e) => e.id));
    expect(ids.size).toBe(36);

    const dims = new Set(entries.map((e) => e.dimension));
    expect(dims).toEqual(new Set(['1D', '2D', '2.5D', '3D']));

    const newInV4 = entries.filter((e) => e.isNewV4);
    expect(newInV4).toHaveLength(15);

    for (const entry of entries) {
      expect(entry.title.length).toBeGreaterThan(4);
      expect(entry.teaches.length).toBeGreaterThan(20);
      expect(entry.solverLabel.length).toBeGreaterThan(2);
      expect(entry.gridSummary.length).toBeGreaterThan(4);
    }
  });

  it('renders crisp SVG scientific preview thumbnails for every preset in the catalog', () => {
    const entries = listAtlasEntries();
    for (const entry of entries) {
      const svg = renderToStaticMarkup(
        createElement(PresetThumbnail, { kind: entry.visualKind, dimension: entry.dimension }),
      );
      expect(svg).toContain('<svg');
      expect(svg).toContain('viewBox="0 0 280 140"');
    }
  });

  it('renders ExperimentAtlasWorkspace with search, filters, spotlight, and Run/Customize CTAs', () => {
    const html = renderToStaticMarkup(
      createElement(ExperimentAtlasWorkspace, {
        activeScenarioId: 'w9-boussinesq-soliton',
        onLaunchLive: () => {},
        onCustomizeInBuilder: () => {},
      }),
    );
    expect(html).toContain('GFD Experiment Atlas');
    expect(html).toContain('36 / 36 presets');
    expect(html).toContain('New in v4.0 (15)');
    expect(html).toContain('What This Experiment Teaches');
    expect(html).toContain('Run Live in Laboratory');
    expect(html).toContain('Customize in Model Builder');
    expect(html).toContain('KdV Solitary Wave');
  });
});
