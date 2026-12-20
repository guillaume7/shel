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
  // Planetary Spherical Cubed-Sphere GFD — v5.0 (7)
  'p5-williamson-2', // 16. Williamson #2 (1992) Tilted Solid-Body Geostrophic Flow (alpha=45°)
  'p5-williamson-5', // 17. Williamson #5 (1992) Zonal Flow over Isolated Mountain
  'p5-williamson-6', // 18. Williamson #6 (1992) Rossby-Haurwitz Planetary Wave (m=4)
  'p5-galewsky-jet', // 19. Galewsky et al. (2004) Barotropically Unstable Mid-Latitude Jet
  'p5-earth-m2-tides', // 20. Earth Global M2 Lunar Tides & Amphidromic Points
  'p5-jupiter-jets', // 21. Jupiter Rhines-Scale Banded Zonal Jets & Great Red Spot
  'p5-tidally-locked', // 22. Tidally Locked Exoplanet Matsuno-Gill Superrotation
  // Planetary 3D Baroclinic Primitive Equations — v5.1 Phase 2 (3)
  'p5-held-suarez-3d', // 23. Held-Suarez (1994) 3D Baroclinic Atmospheric GCM (Hadley/Ferrel & Jets)
  'p5-tidally-locked-3d', // 24. Showman-Polvani (2011) 3D Tidally Locked Exoplanet GCM
  'p5-earth-3d-ocean', // 25. Earth 3D Global Baroclinic Ocean OGCM (Gyres, ACC & MOC)
  // Planetary Climate Feedbacks — v5.2 Phase 3 (2)
  'p5-moist-itcz-3d', // 26. Moist 3D Atmospheric GCM: Tropical ITCZ & Atmospheric Rivers
  'p5-snowball-earth-3d', // 27. Snowball Earth 3D GCM: Ice-Albedo Bifurcation & Hysteresis
] as const;

export type FlagshipPresetId = (typeof FLAGSHIP_PRESET_IDS)[number];

export const FLAGSHIP_PRESET_ID_SET: ReadonlySet<string> = new Set(FLAGSHIP_PRESET_IDS);

export const FLAGSHIP_ORDER_INDEX: ReadonlyMap<string, number> = new Map(
  FLAGSHIP_PRESET_IDS.map((id, idx) => [id, idx]),
);

export function isFlagshipPresetId(id: string): boolean {
  return FLAGSHIP_PRESET_ID_SET.has(id);
}
