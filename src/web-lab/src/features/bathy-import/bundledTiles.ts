/**
 * Manifest and loader for bundled real-world coastal ESRI ASCII bathymetry tiles
 * served from `public/samples/bathymetry/`.
 */

import { parseEsriAscii } from './parsers/esriAscii';
import type { ParsedBathymetryGrid } from './parsers/types';

export interface BundledBathymetryTile {
  id: 'tagus-estuary-shelf' | 'gibraltar-strait' | 'nazare-canyon';
  name: string;
  region: string;
  filename: string;
  relativePath: string;
  summary: string;
  highlightFeature: string;
  approxMaxDepthM: number;
  recommendedLatDeg: number;
}

export const BUNDLED_BATHYMETRY_TILES: readonly BundledBathymetryTile[] = [
  {
    id: 'tagus-estuary-shelf',
    name: 'Tagus Estuary & Lisbon Shelf',
    region: 'Portugal (38.5°N, 9.2°W)',
    filename: 'tagus-estuary-shelf.asc',
    relativePath: 'samples/bathymetry/tagus-estuary-shelf.asc',
    summary: 'Narrow Canal da Barra entrance feeding the wide Mar da Palha inner tidal basin and Atlantic shelf break.',
    highlightFeature: 'Estuarine bottleneck + tidal flats',
    approxMaxDepthM: 346,
    recommendedLatDeg: 38.7,
  },
  {
    id: 'gibraltar-strait',
    name: 'Strait of Gibraltar Sill',
    region: 'Iberia / Morocco (36.0°N, 5.6°W)',
    filename: 'gibraltar-strait.asc',
    relativePath: 'samples/bathymetry/gibraltar-strait.asc',
    summary: 'Deep Atlantic and Alboran basins linked across the shallow Camarinal Sill (~280 m) constriction.',
    highlightFeature: 'Camarinal Sill hydraulic acceleration',
    approxMaxDepthM: 933,
    recommendedLatDeg: 36.0,
  },
  {
    id: 'nazare-canyon',
    name: 'Nazaré Submarine Canyon',
    region: 'Portugal (39.6°N, 9.4°W)',
    filename: 'nazare-canyon.asc',
    relativePath: 'samples/bathymetry/nazare-canyon.asc',
    summary: 'Deep V-shaped submarine gorge incising the shallow Portuguese shelf right up to Nazaré headland.',
    highlightFeature: 'Wave refraction & canyon focusing',
    approxMaxDepthM: 1544,
    recommendedLatDeg: 39.6,
  },
] as const;

/**
 * Resolve a bundled sample asset path against Vite's `import.meta.env.BASE_URL`
 * so fetches work identically on Cloudflare Workers (`/`), GitHub Pages (`/shel/`),
 * and relative builds (`./`).
 */
export function resolveBundledTileUrl(
  tile: Pick<BundledBathymetryTile, 'relativePath'>,
  baseUrl?: string
): string {
  const viteBase = (import.meta as unknown as { env?: { BASE_URL?: string } }).env?.BASE_URL;
  const rawBase = baseUrl ?? viteBase ?? '/';
  const normalizedBase = rawBase.endsWith('/') ? rawBase : `${rawBase}/`;
  const cleanRel = tile.relativePath.replace(/^\/+/, '');
  return `${normalizedBase}${cleanRel}`;
}

export async function fetchBundledTile(
  tile: BundledBathymetryTile,
  fetchImpl: typeof fetch = fetch
): Promise<ParsedBathymetryGrid> {
  const url = resolveBundledTileUrl(tile);
  const response = await fetchImpl(url);
  if (!response.ok) {
    throw new Error(`Failed to fetch bundled tile "${tile.name}" (${response.status} ${response.statusText}).`);
  }
  const text = await response.text();
  return parseEsriAscii(text, {
    sourceName: tile.name,
    sourceFormat: 'bundled_tile',
  });
}
