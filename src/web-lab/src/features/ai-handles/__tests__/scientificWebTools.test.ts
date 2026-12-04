import { describe, expect, it, vi } from 'vitest';
import {
  createScientificWebHandles,
  reconstructOpenAlexAbstract,
  sanitizeShelRepoPath,
  windSpeedDirToUv,
} from '../scientificWebTools';

function mockJsonResponse(body: unknown, status = 200): Response {
  return new Response(JSON.stringify(body), {
    status,
    headers: { 'content-type': 'application/json' },
  });
}

describe('Wave 2.5b Direct Browser Scientific Web Tools & Relay Reader', () => {
  it('reconstructs OpenAlex inverted-index abstracts cleanly', () => {
    const abs = reconstructOpenAlexAbstract({
      Shallow: [0],
      water: [1],
      radiation: [2],
      conditions: [3],
    });
    expect(abs).toBe('Shallow water radiation conditions');
    expect(reconstructOpenAlexAbstract(null)).toBeNull();
  });

  it('sanitizes SHEL repo paths and rejects traversal / arbitrary paths', () => {
    expect(sanitizeShelRepoPath('docs/markdown/swe-part1.md')).toBe('docs/markdown/swe-part1.md');
    expect(sanitizeShelRepoPath('/README.md')).toBe('README.md');
    expect(sanitizeShelRepoPath('../etc/passwd')).toBeNull();
    expect(sanitizeShelRepoPath('docs/../.env')).toBeNull();
    expect(sanitizeShelRepoPath('secrets/key.txt')).toBeNull();
  });

  it('converts meteorological wind speed & direction-from to Cartesian (uWind, vWind)', () => {
    // Wind from North (0 deg) blows South -> u=0, v=-10
    const north = windSpeedDirToUv(10, 0);
    expect(Math.abs(north.uWind)).toBeLessThan(1e-6);
    expect(north.vWind).toBeCloseTo(-10, 3);
    // Wind from West (270 deg) blows East -> u=+10, v=0
    const west = windSpeedDirToUv(10, 270);
    expect(west.uWind).toBeCloseTo(10, 3);
    expect(Math.abs(west.vWind)).toBeLessThan(1e-3);
  });

  it('web.searchPapers queries OpenAlex and falls back to Crossref on failure', async () => {
    const fetchOpenAlex = vi.fn(async (input: RequestInfo | URL) => {
      expect(String(input)).toContain('api.openalex.org/works');
      return mockJsonResponse({
        results: [
          {
            display_name: 'A tidal model of the North-West European continental shelf',
            publication_year: 1976,
            doi: 'https://doi.org/10.1000/flather1976',
            cited_by_count: 850,
            authorships: [{ author: { display_name: 'R. A. Flather' } }],
            primary_location: { source: { display_name: 'Mem. Soc. R. Sci. Liege' } },
            abstract_inverted_index: { Radiation: [0], boundary: [1], condition: [2] },
          },
        ],
      });
    });

    const handles = createScientificWebHandles({ fetchImpl: fetchOpenAlex as typeof fetch });
    const searchPapers = handles.find((h) => h.name === 'web.searchPapers')!;
    const res = await searchPapers.execute({ query: 'Flather 1976', limit: 3 });
    expect(res.ok).toBe(true);
    const data = res.data as { source: string; papers: Array<{ title: string; abstractSnippet: string }> };
    expect(data.source).toBe('openalex');
    expect(data.papers[0].title).toContain('North-West European');
    expect(data.papers[0].abstractSnippet).toBe('Radiation boundary condition');

    // Crossref fallback when OpenAlex returns 503
    const fetchFallback = vi.fn(async (input: RequestInfo | URL) => {
      if (String(input).includes('openalex.org')) return new Response('down', { status: 503 });
      return mockJsonResponse({
        message: {
          items: [
            {
              title: ['Computational Design for Long-Term Numerical Integration'],
              DOI: '10.1016/0021-9991(66)90015-5',
              'is-referenced-by-count': 2400,
              'container-title': ['Journal of Computational Physics'],
              author: [{ given: 'Akio', family: 'Arakawa' }],
              issued: { 'date-parts': [[1966]] },
            },
          ],
        },
      });
    });

    const fbHandles = createScientificWebHandles({ fetchImpl: fetchFallback as typeof fetch });
    const fbSearch = fbHandles.find((h) => h.name === 'web.searchPapers')!;
    const fbRes = await fbSearch.execute({ query: 'Arakawa 1966' });
    expect(fbRes.ok).toBe(true);
    expect((fbRes.data as { source: string }).source).toBe('crossref');
  });

  it('web.lookupTopic, web.readShelDoc, and web.fetchMarineConditions return structured payloads', async () => {
    const mockFetch = vi.fn(async (input: RequestInfo | URL) => {
      const url = String(input);
      if (url.includes('wikipedia.org')) {
        return mockJsonResponse({
          title: 'Rossby radius of deformation',
          description: 'Length scale in geophysical fluid dynamics',
          extract: 'In geophysical fluid dynamics, the Rossby radius of deformation is the length scale at which rotational effects become as important as buoyancy or gravity wave effects.',
          content_urls: { desktop: { page: 'https://en.wikipedia.org/wiki/Rossby_radius_of_deformation' } },
        });
      }
      if (url.includes('raw.githubusercontent.com/guillaume7/shel')) {
        return new Response('# SHEL Part 1\nShallow-water equations...', { status: 200 });
      }
      if (url.includes('marine-api.open-meteo.com')) {
        return mockJsonResponse({
          current: {
            time: '2026-12-04T12:00',
            wave_height: 1.8,
            wave_period: 11.2,
            wave_direction: 300,
            sea_surface_temperature: 16.4,
          },
        });
      }
      if (url.includes('api.open-meteo.com')) {
        return mockJsonResponse({
          current: {
            time: '2026-12-04T12:00',
            wind_speed_10m: 8.0,
            wind_direction_10m: 270,
          },
        });
      }
      return new Response('not found', { status: 404 });
    });

    const handles = createScientificWebHandles({ fetchImpl: mockFetch as typeof fetch });
    const lookup = handles.find((h) => h.name === 'web.lookupTopic')!;
    const readDoc = handles.find((h) => h.name === 'web.readShelDoc')!;
    const marine = handles.find((h) => h.name === 'web.fetchMarineConditions')!;

    const wikiRes = await lookup.execute({ topic: 'Rossby radius of deformation' });
    expect(wikiRes.ok).toBe(true);
    expect((wikiRes.data as { title: string }).title).toContain('Rossby');

    const docRes = await readDoc.execute({ path: 'docs/markdown/swe-part1.md', maxChars: 500 });
    expect(docRes.ok).toBe(true);
    expect((docRes.data as { content: string }).content).toContain('SHEL Part 1');

    const badDocRes = await readDoc.execute({ path: '../../etc/passwd' });
    expect(badDocRes.ok).toBe(false);

    const marineRes = await marine.execute({ latitude: 38.68, longitude: -9.35 });
    expect(marineRes.ok).toBe(true);
    const mData = marineRes.data as {
      coriolis: { f0: number };
      marine: { waveHeightM: number };
      wind10m: { uWind: number };
    };
    expect(mData.coriolis.f0).toBeCloseTo(9.115e-5, 6);
    expect(mData.marine.waveHeightM).toBe(1.8);
    expect(mData.wind10m.uWind).toBeCloseTo(8.0, 2);
  });

  it('web.fetchViaRelay enforces localhost-only relayUrl and reads clean text from relay', async () => {
    const mockFetch = vi.fn(async () =>
      mockJsonResponse({
        ok: true,
        url: 'https://arxiv.org/abs/2401.00001',
        title: 'Shallow Water Test',
        contentType: 'text/html',
        truncated: false,
        text: 'Clean extracted text',
      }),
    );

    const handles = createScientificWebHandles({ fetchImpl: mockFetch as typeof fetch });
    const fetchRelay = handles.find((h) => h.name === 'web.fetchViaRelay')!;

    // Reject non-localhost relayUrl
    const badRelay = await fetchRelay.execute({
      url: 'https://arxiv.org/abs/2401.00001',
      relayUrl: 'https://evil.example.com',
    });
    expect(badRelay.ok).toBe(false);

    // Reject non-https target
    const badTarget = await fetchRelay.execute({ url: 'http://example.com' });
    expect(badTarget.ok).toBe(false);

    // Succeed against localhost relay
    const okRes = await fetchRelay.execute({ url: 'https://arxiv.org/abs/2401.00001' });
    expect(okRes.ok).toBe(true);
    expect((okRes.data as { text: string }).text).toBe('Clean extracted text');
  });
});
