# Optional Archived SHEL Presets (29 Scenarios)

The main **SHEL WASM Experiment Atlas** and **Model Builder** are curated to **15 flagship GFD benchmarks** covering every solver mode (1D, 2D, 2.5D, 2DV Non-Hydrostatic, and 3D Hydrostatic).

The remaining **29 specialized or legacy scenarios** are preserved here as ready-to-import `shel-scenario/v1` JSON files (and programmatically via `OPTIONAL_ARCHIVE_PRESETS` in `src/web-lab/src/features/presets-gfd/optionalPresetArchive.ts`).

## How to Load Any Optional Preset
1. Open **1. Model Builder → Presets & I/O → Import JSON** and select any file below, **or**
2. Run headlessly via CLI: `node tools/shel-lab-cli/shel-lab.mjs run --scenario examples/optional-presets/<id>.json`.

| ID | Mode | Name | File |
|---|---|---|---|
| `ic-b-gaussian-wave` | 2D | IC-B: Gaussian Surface Wave (Geostrophic Adjustment) | `ic-b-gaussian-wave.json` |
| `c-su-wind-shelf` | 2D | C-SU: Wind-Driven Rotating Shelf | `c-su-wind-shelf.json` |
| `t-ft-tracer-plume` | 2D | T-FT: Advected & Diffused Tracer Plume | `t-ft-tracer-plume.json` |
| `coastal-sloping-beach` | 2D | Coastal Sloping Beach Run-Up (Wet-Dry) | `coastal-sloping-beach.json` |
| `dam-break-channel` | 2D | Dam Break Channel (Closed Free-Slip) | `dam-break-channel.json` |
| `fv-transcritical-bump` | 2D | FV-2: Transcritical Flow Over Submerged Bump | `fv-transcritical-bump.json` |
| `b1-munk-double-gyre` | 2D | B1-Munk-DoubleGyre: Viscous Double-Gyre & Separating Jet | `b1-munk-double-gyre.json` |
| `b1-equatorial-kelvin` | 2D | B1-Equatorial-Kelvin: Equatorial β-Plane Eastward Waveguide | `b1-equatorial-kelvin.json` |
| `b4-internal-kelvin` | 2.5D | B4-2: Coastal Internal Kelvin Wave | `b4-internal-kelvin.json` |
| `b4-baroclinic-shear` | 2.5D | B4-3: Baroclinic Shear Jet (Mesoscale Eddies) | `b4-baroclinic-shear.json` |
| `verzicco-1997-baroclinic-vortex` | 3D | Verzicco et al. (1997): 3D Baroclinic Vortex Collapse (Griffiths–Linden) | `verzicco-1997-baroclinic-vortex.json` |
| `mahdinia-2017-gaussian-vortex` | 3D | Mahdinia et al. (2017): 3D Gaussian Pancake Vortex Stability | `mahdinia-2017-gaussian-vortex.json` |
| `w9-taylor-amphidrome` | 2D | Taylor's Problem: Rotating Gulf & Amphidromic Point | `w9-taylor-amphidrome.json` |
| `w9-topographic-rossby` | 2D | Topographic Rossby & Continental Shelf Waves | `w9-topographic-rossby.json` |
| `w9-bickley-kh-jet` | 2D | Barotropic Kelvin–Helmholtz Bickley Jet (MP5 Dye) | `w9-bickley-kh-jet.json` |
| `w9-vortex-merger` | 2D | Co-Rotating Vortex Merger (Fujiwhara Effect) | `w9-vortex-merger.json` |
| `w10-rhines-turbulence-jets` | 2D | 2D Turbulence, Inverse Cascade & Rhines Zonal Jets | `w10-rhines-turbulence-jets.json` |
| `w10-deep-convection-plumes` | 2DV | 2DV Deep Ocean Convection Plumes (Marshall–Schott) | `w10-deep-convection-plumes.json` |
| `w10-internal-soliton-fission` | 2DV | 2DV Internal Solitary Wave Fission & Shoaling Bolus | `w10-internal-soliton-fission.json` |
| `w10-holmboe-instability` | 2DV | 2DV Holmboe Shear Instability (Smyth–Winters) | `w10-holmboe-instability.json` |
| `w10-symmetric-instability` | 2DV | 2DV Symmetric Instability & Slantwise Convection | `w10-symmetric-instability.json` |
| `w10-taylor-proudman-column` | 3D | 3D Taylor–Proudman Column Over a Seamount | `w10-taylor-proudman-column.json` |
| `w10-eady-baroclinic-channel` | 3D | 3D Eady Baroclinic Instability Channel (Frontal Eddies) | `w10-eady-baroclinic-channel.json` |
| `w9-lock-exchange-ilicak` | 3D | 3D Lock-Exchange Gravity Current (Ilıcak 2012 RPE) | `w9-lock-exchange-ilicak.json` |
| `w9-ekman-pumping` | 3D | 3D Ekman Spiral, Pumping & Pycnocline Doming | `w9-ekman-pumping.json` |
| `w9-dome-overflow` | 3D | DOME Dense-Water Cascading Overflow (Legg 2006) | `w9-dome-overflow.json` |
| `w9-river-plume-yankovsky` | 3D | 3D Coastal Buoyant River Plume (Yankovsky–Chapman) | `w9-river-plume-yankovsky.json` |
| `w9-estuarine-salt-wedge` | 3D | 3D Estuarine Salt Wedge & Tidal Straining (SIPS) | `w9-estuarine-salt-wedge.json` |
| `w9-internal-tide-ridge` | 3D | 3D Internal Tide Generation Over a Submarine Ridge | `w9-internal-tide-ridge.json` |
