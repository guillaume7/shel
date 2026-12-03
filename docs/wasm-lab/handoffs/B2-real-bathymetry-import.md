# Handoff Brief — Stream `B2`: Real-World Bathymetry & Coastline Importer + Bundled Coastal Tiles

- **Wave:** 4 (Geophysical Fluid Physics Sandbox)
- **Git Branch:** `feat/b2-bathy-import` (branched from `develop` after Gate `C2`)
- **Language / Stack:** TypeScript, React 19, HTML5 Canvas (client-side binary/text parsing — zero backend required!)
- **Rust Changes Required:** **None** (outputs `bathymetry.preset = 'custom'` + `customDepth: number[]` + `bathymetryMeta` already supported by `ShelEngine`!)
- **Exclusive Owned Paths:**
  - `src/web-lab/src/features/bathy-import/**`
  - `src/web-lab/public/samples/bathymetry/**`
- **Read-Only Dependencies:** `src/web-lab/src/contracts/scenario.ts`

---

## 1. Mission

Let researchers, teachers, and students drag-and-drop **real coastal bathymetry datasets** straight into SHEL's Model Builder — or load curated open-data coastal tiles with one click — and immediately simulate tides, storm surge, tsunami run-up, or coastal eddies over real ocean topography!

---

## 2. Supported Import Formats (`src/web-lab/src/features/bathy-import/parsers/`)

All parsing runs 100% client-side in the browser (no uploads, zero server cost):

1. **ESRI ASCII Grid (`.asc` / `.grd`)** — standard GIS/GEBCO/EMODnet export (`ncols`, `nrows`, `xllcorner`, `yllcorner`, `cellsize`, `NODATA_value`).
2. **CSV / XYZ Gridded Depth Matrix (`.csv` / `.txt`)** — either dense `ny × nx` matrix or regular `(x, y, depth)` columns.
3. **Grayscale Heightmap Image (`.png` / `.jpg` / `.webp`)** — decoded via offscreen Canvas (`0..255` mapped linearly between user-specified `minDepthM` and `maxDepthM`).
4. **Minimal GeoTIFF (`.tif` / `.tiff`)** — lightweight uncompressed/Deflate single-band float32/int16 TIFF reader (either pure-TS IFD parser or small zero-bloat decoder `< 15 KB` gzipped) extracting elevation grid + pixel scale when available.

### Resampling & Conditioning Pipeline (`bathymetryPipeline.ts`)
- **Sign Convention Auto-Detector:** Automatically detects whether input uses **ocean depth positive downward** ($d > 0$ water, $d \le 0$ land — SHEL convention) OR **topographic elevation positive upward** (GEBCO/SRTM: $z < 0$ water, $z \ge 0$ land) and offers a 1-click **"Invert Elevation ↔ Depth"** toggle!
- **Bilinear Resampler:** Resamples arbitrary source `(srcW, srcH)` cleanly onto the active SHEL grid `(nx, ny)` (oriented `j = 0` South → `j = ny-1` North, matching SHEL's row-major layout!).
- **Interactive Conditioning Sliders:**
  - **Sea-Level / Datum Offset (`Δz`):** Raise/lower mean sea level (great for storm-surge / sea-level-rise flood experiments with Wetting & Drying!).
  - **Land Mask Threshold (`d_land`):** Cells with `d <= d_land` become land (`0` in closed mode, or dry emergent terrain `-z_b` in Wetting & Drying mode!).
  - **Gaussian Bathymetry Smoother (`0–3` passes):** Removes sub-grid steep-slope noise that can destabilize coarse finite-difference runs.
  - **Auto-compute `dx, dy`:** Derives physical cell spacing from geographic bounds (`Δlat`, `Δlon` at mean latitude) or `cellsize`, updating the CFL preview live!

---

## 3. Bundled Real-World Coastal Sample Tiles (`public/samples/bathymetry/`)

Ship **3 compact, lightweight (`< 25 KB` each) ESRI `.asc` coastal tiles** (open-domain / idealized realistic coastal shelf profiles):
1. **`tagus-estuary-shelf.asc`** — **Tagus Estuary & Portuguese Continental Shelf (Lisbon)** — homage to SHEL's IST Lisbon birthplace! Narrow bottleneck entrance (Canal da Barra), wide Mar da Palha inner basin, and outer Atlantic shelf break.
2. **`gibraltar-strait.asc`** — **Strait of Gibraltar Sill** — classic narrow strait connecting deep Atlantic & Mediterranean basins over Camarinal Sill (dramatic hydraulic/tidal flow acceleration!).
3. **`nazare-canyon.asc`** — **Nazaré Submarine Canyon** — deep V-shaped canyon incising a shallow shelf (spectacular wave refraction & focusing toward the coast!).

---

## 4. UI Components (`src/web-lab/src/features/bathy-import/`)

- **`BathymetryImporterModal.tsx` (or collapsible panel):** Drag-and-drop file zone, 3 one-click bundled tile cards, live Canvas 2D bathymetry preview (highlighting coastline contour $d = 0$ in white), sign-invert toggle, sea-level slider, smoothing slider, stats readout (`min/max depth`, `wet %`, estimated `c_max`, suggested `dt`), and **"Apply to Scenario"** button.
- **`registerBathyImport.ts`:** Registers via `registerBathymetrySourceTool(...)`.

---

## 5. Verification & Acceptance Criteria

- [ ] `src/web-lab/src/features/bathy-import/__tests__/parsers.test.ts`:
  - Parses valid ESRI `.asc` (including `NODATA_value`, North-to-South row flip into SHEL's `j=0` South convention).
  - Parses CSV matrix, applies sign inversion (GEBCO elevation → SHEL positive depth), bilinearly resamples to `(nx, ny)` with exact corner & constant-field preservation.
  - Verifies all 3 bundled `.asc` files parse cleanly with nonzero wet cells and finite depths.
- [ ] `cd src/web-lab && npm run typecheck && npm run test` — 100% green.
- [ ] Zero edits outside owned paths.
