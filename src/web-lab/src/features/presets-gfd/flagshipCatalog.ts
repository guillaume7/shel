/**
 * Canonical 15-Experiment GFD Flagship Curriculum for SHEL WASM Numerical Laboratory.
 *
 * Curated to cover every solver dimensionality (1D, 2D Barotropic, 2D Wet-Dry, 2D FV Shocks,
 * 2D Boussinesq Dispersion, 2.5D Two-Layer, 2DV Non-Hydrostatic Cartesian, and 3D Hydrostatic
 * Baroclinic) and every textbook geophysical fluid dynamics pillar—each quantitatively verified
 * against peer-reviewed literature and laboratory apparatus benchmarks.
 *
 * The remaining 29 legacy/specialized presets remain intact in `optionalPresetArchive.ts`
 * and as standalone JSON templates in `examples/optional-presets/`.
 */
export const FLAGSHIP_PRESET_IDS = [
  // 1D Vertical Column (1)
  'papa-1d-vertical-mixing', // 01. OWS Papa (50°N, 145°W) GOTM k-ε mixed-layer deepening
  // 2D Barotropic Waves, Rotation & Gyres (5)
  'ic-g-geostrophic-seamount', // 02. Taylor Column / PV conservation over seamount (SHEL 2010 golden)
  'b1-stommel-gyre', // 03. Stommel (1948) Western Boundary Intensification (Gulf Stream)
  'b1-coastal-kelvin', // 04. Coastal Kelvin Wave (Lord Kelvin 1879 / Gill 1982)
  'w9-planetary-rossby', // 05. Planetary Rossby Waves & β-Drift (Rossby 1939)
  'w9-matsuno-gill', // 06. Matsuno (1966) / Gill (1980) Equatorial Kelvin + Twin Rossby Split
  // 2D Viscous Vortex Street (1)
  'b1-von-karman-sustained', // 07. Von Kármán Vortex Street (Williamson 1996 / Roshko 1954, Re slider)
  // 2D Coastal Wet-Dry, Shocks & Non-Hydrostatic Solitons (3)
  'tidal-estuary-flooding', // 08. M₂ Flather Tidal Estuary Flooding & Drying
  'fv-ritter-dambreak', // 09. Ritter (1892) Dry-Bed Dam-Break (MUSCL-HLL Godunov)
  'w9-boussinesq-soliton', // 10. Peregrine (1967) KdV Solitary Wave
  // 2.5D Two-Layer Baroclinic (1)
  'b4-internal-gauss', // 11. Two-Layer Baroclinic Geostrophic Adjustment (R_d1)
  // 2DV Non-Hydrostatic Cartesian (2)
  'w9-lock-exchange-kh-nonhydrostatic', // 12. Shin, Dalziel & Linden (2004) Lock-Exchange & K-H Billows
  'w10-sill-lee-waves-jump', // 13. Long (1953) / Farmer & Armi (1999) Sill Lee Waves & Hydraulic Jump
  // 3D Hydrostatic Baroclinic (2)
  'tartinville-1998-freshwater-cylinder', // 14. Griffiths-Linden (1981) / Tartinville (1998) 3D Cylinder (Bu=0.69)
  'w9-coastal-upwelling', // 15. Ekman (1905) / Allen (1980) / ROMS 3D Coastal Upwelling & Downwelling
] as const;

export type FlagshipPresetId = (typeof FLAGSHIP_PRESET_IDS)[number];

export const FLAGSHIP_PRESET_ID_SET: ReadonlySet<string> = new Set(FLAGSHIP_PRESET_IDS);

export const FLAGSHIP_ORDER_INDEX: ReadonlyMap<string, number> = new Map(
  FLAGSHIP_PRESET_IDS.map((id, idx) => [id, idx]),
);

export function isFlagshipPresetId(id: string): boolean {
  return FLAGSHIP_PRESET_ID_SET.has(id);
}
