import type { ScenarioConfig } from '../../contracts';
import { labExtensionRegistry } from '../../app/labExtensionRegistry';
import { SCENARIO_PRESETS } from '../builder/presets';
import { FLAGSHIP_ORDER_INDEX, isFlagshipPresetId } from '../presets-gfd/flagshipCatalog';
import { listUserPresets, type UserSavedPreset } from './userPresetsStore';

export type AtlasDimension = 'all' | '1D' | '2D' | '2.5D' | '3D' | 'Planetary';
export type AtlasTopic =
  | 'all'
  | 'waves-rotation'
  | 'vortices-instability'
  | 'coastal-tides'
  | 'stratified-mixing'
  | 'shocks-solitons'
  | 'planetary';

export type ThumbnailVisualKind =
  | 'seamount-jet'
  | 'poincare-ring'
  | 'wind-shelf'
  | 'tracer-advect'
  | 'sloping-beach'
  | 'tidal-estuary'
  | 'dam-break'
  | 'transcritical-bump'
  | 'stommel-gyre'
  | 'munk-double-gyre'
  | 'coastal-kelvin'
  | 'equatorial-kelvin'
  | 'von-karman'
  | 'two-layer-dome'
  | 'two-layer-kelvin'
  | 'two-layer-shear'
  | 'papa-column'
  | 'baroclinic-cylinder'
  | 'pancake-vortex'
  | 'rossby-drift'
  | 'matsuno-gill'
  | 'amphidrome'
  | 'topo-rossby'
  | 'bickley-jet'
  | 'vortex-merger'
  | 'kdv-soliton'
  | 'coastal-upwelling'
  | 'lock-exchange'
  | 'lock-exchange-kh'
  | 'ekman-pumping'
  | 'dome-overflow'
  | 'river-plume'
  | 'salt-wedge'
  | 'internal-tide-ridge'
  | 'deep-convection'
  | 'internal-soliton'
  | 'sill-lee-waves'
  | 'holmboe-shear'
  | 'symmetric-instability'
  | 'taylor-column'
  | 'eady-channel'
  | 'rhines-jets'
  | 'planetary-globe'
  | 'planetary-tides'
  | 'planetary-jupiter'
  | 'planetary-exoplanet';

export interface AtlasEntry {
  id: string;
  title: string;
  code: string;
  description: string;
  teaches: string;
  dimension: Exclude<AtlasDimension, 'all'>;
  topic: Exclude<AtlasTopic, 'all'>;
  visualKind: ThumbnailVisualKind;
  solverLabel: string;
  gridSummary: string;
  durationLabel: string;
  tags: string[];
  isNewV4: boolean;
  /** True when saved by the user from Live Lab into localStorage */
  isUserSaved?: boolean;
  /** Live-captured 2D/2DV PNG preview thumbnail for user-saved presets */
  thumbnailDataUrl?: string;
  /** Original stored user preset record (enables editing & deletion from Atlas) */
  userPreset?: UserSavedPreset;
  create: () => ScenarioConfig;
}

export const DIMENSION_FILTERS: Array<{ id: AtlasDimension; label: string }> = [
  { id: 'all', label: 'All Dimensions' },
  { id: 'Planetary', label: 'Planetary Globe' },
  { id: '2D', label: '2D Barotropic' },
  { id: '2.5D', label: '2.5D Two-Layer' },
  { id: '3D', label: '3D Hydrostatic' },
  { id: '1D', label: '1D Column' },
];

export const TOPIC_FILTERS: Array<{ id: AtlasTopic; label: string }> = [
  { id: 'all', label: 'All Topics' },
  { id: 'planetary', label: 'Planetary & Global' },
  { id: 'waves-rotation', label: 'Waves & Rotation' },
  { id: 'vortices-instability', label: 'Vortices & Instability' },
  { id: 'coastal-tides', label: 'Coastal & Tides' },
  { id: 'stratified-mixing', label: 'Stratified & Mixing' },
  { id: 'shocks-solitons', label: 'Shocks & Solitons' },
];

interface EntryMetaOverride {
  topic: Exclude<AtlasTopic, 'all'>;
  visualKind: ThumbnailVisualKind;
  code?: string;
  isNewV4?: boolean;
}

const ENTRY_META: Record<string, EntryMetaOverride> = {
  // Core 7
  'ic-g-geostrophic-seamount': { topic: 'waves-rotation', visualKind: 'seamount-jet', code: 'IC-G' },
  'ic-b-gaussian-wave': { topic: 'waves-rotation', visualKind: 'poincare-ring', code: 'IC-B' },
  'c-su-wind-shelf': { topic: 'coastal-tides', visualKind: 'wind-shelf', code: 'C-SU' },
  't-ft-tracer-plume': { topic: 'vortices-instability', visualKind: 'tracer-advect', code: 'T-FT' },
  'coastal-sloping-beach': { topic: 'coastal-tides', visualKind: 'sloping-beach', code: 'BEACH' },
  'tidal-estuary-flooding': { topic: 'coastal-tides', visualKind: 'tidal-estuary', code: 'TIDE' },
  'dam-break-channel': { topic: 'shocks-solitons', visualKind: 'dam-break', code: 'DAM' },
  // FV Pack
  'fv-ritter-dambreak': { topic: 'shocks-solitons', visualKind: 'dam-break', code: 'FV-DAM' },
  'fv-transcritical-bump': { topic: 'shocks-solitons', visualKind: 'transcritical-bump', code: 'FV-BUMP' },
  // B1 GFD Pack
  'b1-stommel-gyre': { topic: 'waves-rotation', visualKind: 'stommel-gyre', code: 'STOMMEL' },
  'b1-munk-double-gyre': { topic: 'waves-rotation', visualKind: 'munk-double-gyre', code: 'MUNK' },
  'b1-coastal-kelvin': { topic: 'waves-rotation', visualKind: 'coastal-kelvin', code: 'C-KELVIN' },
  'b1-equatorial-kelvin': { topic: 'waves-rotation', visualKind: 'equatorial-kelvin', code: 'EQ-KELVIN' },
  'b1-von-karman-sustained': { topic: 'vortices-instability', visualKind: 'von-karman', code: 'VON-K' },
  // B4 2.5D Baroclinic Pack
  'b4-internal-gauss': { topic: 'stratified-mixing', visualKind: 'two-layer-dome', code: '2L-GAUSS' },
  'b4-internal-kelvin': { topic: 'waves-rotation', visualKind: 'two-layer-kelvin', code: '2L-KELVIN' },
  'b4-baroclinic-shear': { topic: 'vortices-instability', visualKind: 'two-layer-shear', code: '2L-SHEAR' },
  // Stage 2 1D / 3D Benchmarks
  'papa-1d-vertical-mixing': { topic: 'stratified-mixing', visualKind: 'papa-column', code: 'OWS-PAPA' },
  'verzicco-1997-baroclinic-vortex': { topic: 'vortices-instability', visualKind: 'baroclinic-cylinder', code: 'VERZICCO' },
  'mahdinia-2017-gaussian-vortex': { topic: 'vortices-instability', visualKind: 'pancake-vortex', code: 'MAHDINIA' },
  'tartinville-1998-freshwater-cylinder': { topic: 'stratified-mixing', visualKind: 'baroclinic-cylinder', code: 'NOMADS' },
  // Wave 9A — Rotating Waves, Vortices & KdV Solitons (7)
  'w9-planetary-rossby': { topic: 'waves-rotation', visualKind: 'rossby-drift', code: 'ROSSBY', isNewV4: true },
  'w9-matsuno-gill': { topic: 'waves-rotation', visualKind: 'matsuno-gill', code: 'GILL', isNewV4: true },
  'w9-taylor-amphidrome': { topic: 'coastal-tides', visualKind: 'amphidrome', code: 'TAYLOR', isNewV4: true },
  'w9-topographic-rossby': { topic: 'waves-rotation', visualKind: 'topo-rossby', code: 'TRW', isNewV4: true },
  'w9-bickley-kh-jet': { topic: 'vortices-instability', visualKind: 'bickley-jet', code: 'BICKLEY', isNewV4: true },
  'w9-vortex-merger': { topic: 'vortices-instability', visualKind: 'vortex-merger', code: 'MERGER', isNewV4: true },
  'w9-boussinesq-soliton': { topic: 'shocks-solitons', visualKind: 'kdv-soliton', code: 'KDV', isNewV4: true },
  // Wave 9B — 3D Stratified Shelf, Overflows, Plumes & Internal Tides (8)
  'w9-lock-exchange-kh-nonhydrostatic': {
    topic: 'stratified-mixing',
    visualKind: 'lock-exchange-kh',
    code: 'NH-KH',
    isNewV4: true,
  },
  'w9-coastal-upwelling': { topic: 'coastal-tides', visualKind: 'coastal-upwelling', code: 'UPWELL', isNewV4: true },
  'w9-lock-exchange-ilicak': { topic: 'stratified-mixing', visualKind: 'lock-exchange', code: 'LOCK-EX', isNewV4: true },
  'w9-ekman-pumping': { topic: 'stratified-mixing', visualKind: 'ekman-pumping', code: 'EKMAN', isNewV4: true },
  'w9-dome-overflow': { topic: 'stratified-mixing', visualKind: 'dome-overflow', code: 'DOME', isNewV4: true },
  'w9-river-plume-yankovsky': { topic: 'coastal-tides', visualKind: 'river-plume', code: 'PLUME', isNewV4: true },
  'w9-estuarine-salt-wedge': { topic: 'coastal-tides', visualKind: 'salt-wedge', code: 'SIPS', isNewV4: true },
  'w9-internal-tide-ridge': { topic: 'waves-rotation', visualKind: 'internal-tide-ridge', code: 'ITIDE', isNewV4: true },
  // Wave 10 — Capstone GFD Benchmarks (8): Non-Hydrostatic 2DV + Rotating 2D/3D Classics
  'w10-deep-convection-plumes': { topic: 'stratified-mixing', visualKind: 'deep-convection', code: 'NH-CONV', isNewV4: true },
  'w10-internal-soliton-fission': { topic: 'shocks-solitons', visualKind: 'internal-soliton', code: 'NH-ISW', isNewV4: true },
  'w10-sill-lee-waves-jump': { topic: 'shocks-solitons', visualKind: 'sill-lee-waves', code: 'NH-SILL', isNewV4: true },
  'w10-holmboe-instability': { topic: 'vortices-instability', visualKind: 'holmboe-shear', code: 'NH-HOLM', isNewV4: true },
  'w10-symmetric-instability': { topic: 'vortices-instability', visualKind: 'symmetric-instability', code: 'NH-SI', isNewV4: true },
  'w10-taylor-proudman-column': { topic: 'waves-rotation', visualKind: 'taylor-column', code: 'TAYLOR-3D', isNewV4: true },
  'w10-eady-baroclinic-channel': { topic: 'vortices-instability', visualKind: 'eady-channel', code: 'EADY-3D', isNewV4: true },
  'w10-rhines-turbulence-jets': { topic: 'vortices-instability', visualKind: 'rhines-jets', code: 'RHINES', isNewV4: true },
  // v5.0 — Planetary Spherical Cubed-Sphere GFD (7)
  'p5-williamson-2': { topic: 'planetary', visualKind: 'planetary-globe', code: 'W2-SPHERE', isNewV4: true },
  'p5-williamson-5': { topic: 'planetary', visualKind: 'planetary-globe', code: 'W5-MTN', isNewV4: true },
  'p5-williamson-6': { topic: 'planetary', visualKind: 'planetary-globe', code: 'W6-RH4', isNewV4: true },
  'p5-galewsky-jet': { topic: 'planetary', visualKind: 'planetary-globe', code: 'GALEWSKY', isNewV4: true },
  'p5-earth-m2-tides': { topic: 'planetary', visualKind: 'planetary-tides', code: 'EARTH-M2', isNewV4: true },
  'p5-jupiter-jets': { topic: 'planetary', visualKind: 'planetary-jupiter', code: 'JUPITER', isNewV4: true },
  'p5-tidally-locked': { topic: 'planetary', visualKind: 'planetary-exoplanet', code: 'EXO-LOCK', isNewV4: true },
  // v5.1 Phase 2 — 3D Baroclinic Planetary GCMs (3)
  'p5-held-suarez-3d': { topic: 'planetary', visualKind: 'planetary-globe', code: 'HS94-3D', isNewV4: true },
  'p5-tidally-locked-3d': { topic: 'planetary', visualKind: 'planetary-exoplanet', code: 'EXO-3D', isNewV4: true },
  'p5-earth-3d-ocean': { topic: 'planetary', visualKind: 'planetary-tides', code: 'OGCM-3D', isNewV4: true },
  // v5.2 Phase 3 — Planetary Climate Feedbacks (2)
  'p5-moist-itcz-3d': { topic: 'planetary', visualKind: 'planetary-globe', code: 'ITCZ-3D', isNewV4: true },
  'p5-snowball-earth-3d': { topic: 'planetary', visualKind: 'planetary-globe', code: 'SNOWBALL', isNewV4: true },
};

function inferDimension(cfg: ScenarioConfig): Exclude<AtlasDimension, 'all'> {
  if (cfg.planetary?.enabled) return 'Planetary';
  if (cfg.stage2?.enabled) {
    if (cfg.stage2.baroclinic3D?.initial3dPreset === 'ows_papa' || (cfg.grid.nx <= 10 && cfg.grid.ny <= 10)) {
      return '1D';
    }
    return '3D';
  }
  if (cfg.twoLayer?.enabled) return '2.5D';
  return '2D';
}

function formatDuration(dt: number, numSteps: number): string {
  const sec = dt * numSteps;
  if (sec < 180) return `${sec.toFixed(0)} s`;
  if (sec < 7200) return `${(sec / 60).toFixed(0)} min`;
  if (sec < 172800) return `${(sec / 3600).toFixed(1)} h`;
  return `${(sec / 86400).toFixed(1)} d`;
}

function buildSolverLabel(cfg: ScenarioConfig): string {
  if (cfg.planetary?.enabled) {
    if ((cfg.planetary.nz ?? 0) >= 2) {
      const modeTag = cfg.planetary.baroclinicMode === 'ocean_boussinesq' ? '3D OGCM' : '3D σ-GCM';
      return `${modeTag} C${cfg.planetary.nc}×${cfg.planetary.nz} · SSP-RK3`;
    }
    return `Cubed-Sphere C${cfg.planetary.nc} · SSP-RK3`;
  }
  if (cfg.stage2?.enabled) {
    const ord = cfg.stage2.advectionOrder3d ?? 3;
    const cor = cfg.stage2.coriolisOrder3d ?? 2;
    const nz = cfg.stage2.verticalGrid?.nz ?? 16;
    if (cfg.stage2.nonHydrostatic) {
      return `2DV/3D NH-PCG (${nz}L) · U${ord}/MP${ord === 5 ? 5 : ord}`;
    }
    return `3D CSR (${nz}L) · U${ord}/MP${ord === 5 ? 5 : ord}${cor === 4 ? ' + Cor4' : ''}`;
  }
  if (cfg.twoLayer?.enabled) {
    return cfg.physics.advection.scheme === 'beckers_u5'
      ? '2-Layer SSP-RK3 · Beckers U5'
      : '2-Layer SSP-RK3';
  }
  if (cfg.physics.boussinesqDispersion) {
    return 'RK2 + Peregrine Boussinesq';
  }
  if (cfg.time.integrator === 'fv_hll') return 'FV HLL + MUSCL';
  if (cfg.time.integrator === 'fv_rusanov') return 'FV Rusanov + MUSCL';
  if (cfg.time.integrator === 'semi_implicit_adi') return 'Semi-Implicit ADI';
  const tr = cfg.tracer.enabled && cfg.tracer.advectionScheme ? ` · ${cfg.tracer.advectionScheme.toUpperCase()}` : '';
  return `${cfg.time.integrator === 'rk2_heun' ? 'RK2 Heun' : 'Leapfrog + Asselin'}${tr}`;
}

function buildGridSummary(cfg: ScenarioConfig): string {
  if (cfg.planetary?.enabled) {
    const nc = cfg.planetary.nc;
    const nz = cfg.planetary.nz ?? 0;
    const rKm = Math.round(cfg.planetary.radiusM / 1000);
    if (nz >= 2) {
      return `6×${nc}×${nc}×${nz} (${(6 * nc * nc * nz).toLocaleString()} cells, R=${rKm.toLocaleString()} km)`;
    }
    return `6×${nc}×${nc} (${(6 * nc * nc).toLocaleString()} cells, R=${rKm.toLocaleString()} km)`;
  }
  const { nx, ny, dx, dy } = cfg.grid;
  const nz = cfg.stage2?.enabled ? cfg.stage2.verticalGrid?.nz : undefined;
  const dims = nz ? `${nx}×${ny}×${nz}` : `${nx}×${ny}`;
  const res = dx >= 1000 ? `${(dx / 1000).toFixed(dx % 1000 === 0 ? 0 : 1)} km` : `${dx} m`;
  const domX = nx * dx >= 2000 ? `${((nx * dx) / 1000).toFixed(1).replace(/\.0$/, '')} km` : `${(nx * dx).toFixed(0)} m`;
  if (ny === 1 && nz) {
    const depth = cfg.stage2?.verticalGrid?.domainDepthM ?? 10;
    return `${dims} (${res}, ${domX}×${depth} m)`;
  }
  const domY = ny * dy >= 2000 ? `${((ny * dy) / 1000).toFixed(1).replace(/\.0$/, '')} km` : `${(ny * dy).toFixed(0)} m`;
  return `${dims} (${res}, ${domX}×${domY})`;
}

function buildTags(cfg: ScenarioConfig, highlights?: string[]): string[] {
  if (highlights && highlights.length > 0) return highlights;
  const tags: string[] = [];
  if (cfg.planetary?.enabled) {
    tags.push('Cubed-Sphere S²');
    if (cfg.planetary.useEarthContinents) tags.push('Earth Continents');
    if (cfg.planetary.enableM2Tides) tags.push('M₂ Lunar Potential');
    if ((cfg.planetary.radRelaxTauS ?? 0) > 0) tags.push('Day/Night Radiative');
    if (cfg.planetary.preset === 'jupiter_jets') tags.push('Rhines Jets');
    return tags.slice(0, 4);
  }
  if (cfg.stage2?.enabled) {
    const mix = cfg.stage2.verticalMixing?.scheme;
    if (mix === 'gotm_keps') tags.push('GOTM k–ε');
    else if (mix === 'pacanowski_philander') tags.push('PP Mixing');
    if (cfg.stage2.barotropicCoupling) tags.push('Barotropic Coupling');
    else tags.push('Rigid-Lid RPE');
  }
  if (cfg.physics.boussinesqDispersion) tags.push('Non-Hydrostatic KdV');
  if (cfg.physics.coriolis.enabled) {
    tags.push(cfg.physics.coriolis.mode === 'beta_plane' ? 'β-Plane' : 'f-Plane');
  }
  if (cfg.physics.wind.enabled) tags.push('Wind Forced');
  if (cfg.tidalForcing || Object.values(cfg.boundaryConditions.sides).some((s) => s.externalEta.enabled)) {
    tags.push('M₂ Tide');
  }
  if (cfg.riverDischarges && cfg.riverDischarges.length > 0) tags.push('River Inflow');
  if (cfg.tracer.enabled && cfg.tracer.advectionScheme === 'mp5') tags.push('MP5 Dye');
  return tags.slice(0, 4);
}

export interface BaselinePresetMeta {
  id: string;
  code: string;
  category: string;
  dimension: Exclude<AtlasDimension, 'all'>;
  create: () => ScenarioConfig;
}

/**
 * Look up any built-in baseline experiment (Core 7 + all registered Wave 3/4/9/10 & Planetary packs)
 * by scenario ID, excluding user-saved localStorage presets.
 */
export function findBaselinePresetById(id: string): BaselinePresetMeta | undefined {
  if (!id) return undefined;

  const core = SCENARIO_PRESETS.find((p) => p.id === id);
  if (core) {
    const sample = core.create();
    return {
      id: core.id,
      code: core.code,
      category: core.category,
      dimension: inferDimension(sample),
      create: () => core.create(),
    };
  }

  for (const pack of labExtensionRegistry.listPresetPacks()) {
    const preset = pack.presets.find((p) => p.id === id);
    if (preset) {
      const override = ENTRY_META[preset.id];
      return {
        id: preset.id,
        code: override?.code ?? preset.id.slice(0, 8).toUpperCase(),
        category: override?.topic ?? pack.id,
        dimension: inferDimension(preset),
        create: () => structuredClone(preset),
      };
    }
  }

  return undefined;
}

/**
 * Collect the 15 curated Flagship GFD presets (ordered pedagogically from 1D → 2D → 2.5D → 2DV → 3D)
 * plus any user-saved custom presets from localStorage.
 *
 * Non-flagship optional scenarios remain available via `OPTIONAL_ARCHIVE_PRESETS` and
 * `examples/optional-presets/*.json` (Import JSON in Model Builder).
 */
export function listAtlasEntries(options?: { includeOptionalArchive?: boolean }): AtlasEntry[] {
  const includeArchive = options?.includeOptionalArchive ?? true;
  const entries: AtlasEntry[] = [];
  const seen = new Set<string>();

  for (const core of SCENARIO_PRESETS) {
    if (!includeArchive && !isFlagshipPresetId(core.id)) continue;
    seen.add(core.id);
    const sample = core.create();
    const override = ENTRY_META[core.id];
    entries.push({
      id: core.id,
      title: core.title,
      code: override?.code ?? core.code,
      description: sample.description,
      teaches: core.teaches ?? sample.teaches ?? core.subtitle,
      dimension: inferDimension(sample),
      topic: override?.topic ?? 'waves-rotation',
      visualKind: override?.visualKind ?? 'poincare-ring',
      solverLabel: buildSolverLabel(sample),
      gridSummary: buildGridSummary(sample),
      durationLabel: formatDuration(sample.time.dt, sample.time.numSteps),
      tags: buildTags(sample, core.highlights),
      isNewV4: Boolean(override?.isNewV4),
      create: () => core.create(),
    });
  }

  for (const pack of labExtensionRegistry.listPresetPacks()) {
    for (const preset of pack.presets) {
      if (seen.has(preset.id)) continue;
      if (!includeArchive && !isFlagshipPresetId(preset.id)) continue;
      seen.add(preset.id);
      const override = ENTRY_META[preset.id];
      entries.push({
        id: preset.id,
        title: preset.name,
        code: override?.code ?? preset.id.slice(0, 8).toUpperCase(),
        description: preset.description,
        teaches: preset.teaches ?? preset.description,
        dimension: inferDimension(preset),
        topic: override?.topic ?? 'waves-rotation',
        visualKind: override?.visualKind ?? 'poincare-ring',
        solverLabel: buildSolverLabel(preset),
        gridSummary: buildGridSummary(preset),
        durationLabel: formatDuration(preset.time.dt, preset.time.numSteps),
        tags: buildTags(preset),
        isNewV4: Boolean(override?.isNewV4),
        create: () => structuredClone(preset),
      });
    }
  }

  // Sort curated flagship entries in canonical pedagogical order (1D → 2D → 2.5D → 2DV → 3D)
  entries.sort((a, b) => {
    const ia = FLAGSHIP_ORDER_INDEX.get(a.id) ?? 999;
    const ib = FLAGSHIP_ORDER_INDEX.get(b.id) ?? 999;
    return ia - ib;
  });

  // Prepend user-saved custom presets from localStorage so they are immediately discoverable
  const userEntries: AtlasEntry[] = [];
  for (const saved of listUserPresets()) {
    if (seen.has(saved.id)) continue;
    seen.add(saved.id);
    userEntries.push({
      id: saved.id,
      title: saved.title,
      code: saved.code,
      description: saved.description,
      teaches: saved.teaches,
      dimension: inferDimension(saved.scenario),
      topic: saved.topic,
      visualKind: saved.scenario.stage2?.nonHydrostatic ? 'lock-exchange-kh' : 'poincare-ring',
      solverLabel: buildSolverLabel(saved.scenario),
      gridSummary: buildGridSummary(saved.scenario),
      durationLabel: formatDuration(saved.scenario.time.dt, saved.scenario.time.numSteps),
      tags: saved.tags.length > 0 ? saved.tags : buildTags(saved.scenario),
      isNewV4: false,
      isUserSaved: true,
      thumbnailDataUrl: saved.thumbnailDataUrl,
      userPreset: saved,
      create: () => structuredClone(saved.scenario),
    });
  }

  return [...userEntries, ...entries];
}
