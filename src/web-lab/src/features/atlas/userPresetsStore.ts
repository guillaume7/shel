/**
 * User Custom Presets Library (`localStorage` persisted) + Automatic Scientific Metadata Generator.
 *
 * Allows users in `2. Live Lab & Telemetry` to snapshot a live simulation (capturing a crisp
 * 2D Map / 2DV X–Z PNG preview), auto-fill scientific description, parameter tags, and a
 * starter "What This Experiment Teaches..." note, edit/enrich them, and store them directly
 * in the `0. Experiment Atlas` library.
 */

import type { ScenarioConfig } from '../../contracts';
import type { AtlasDimension, AtlasTopic } from './atlasCatalog';

export const USER_PRESETS_STORAGE_KEY = 'shel.userPresets.v1';

export interface LiveSnapshotContext {
  step?: number;
  simTimeSec?: number;
  activeFieldLabel?: string;
}

export interface UserSavedPreset {
  id: string;
  title: string;
  code: string;
  topic: Exclude<AtlasTopic, 'all'>;
  description: string;
  teaches: string;
  tags: string[];
  /** Base64 PNG/WebP data-URL captured from the live 2D Map or 2DV X–Z Hero canvas */
  thumbnailDataUrl?: string;
  /** Full cloned ScenarioConfig so launching/customizing restores exact model setup */
  scenario: ScenarioConfig;
  createdAtIso: string;
  updatedAtIso: string;
}

export interface AutoPresetMetadata {
  title: string;
  code: string;
  dimension: Exclude<AtlasDimension, 'all'>;
  topic: Exclude<AtlasTopic, 'all'>;
  description: string;
  teaches: string;
  tags: string[];
}

type Listener = () => void;
const listeners = new Set<Listener>();

export function subscribeUserPresets(fn: Listener): () => void {
  listeners.add(fn);
  return () => {
    listeners.delete(fn);
  };
}

function notifyListeners(): void {
  for (const fn of listeners) {
    try {
      fn();
    } catch {
      // Ignore subscriber errors
    }
  }
}

function getStorage(): Storage | null {
  try {
    if (typeof window !== 'undefined' && window.localStorage) {
      return window.localStorage;
    }
    if (typeof globalThis !== 'undefined' && 'localStorage' in globalThis) {
      return (globalThis as { localStorage?: Storage }).localStorage ?? null;
    }
  } catch {
    return null;
  }
  return null;
}

function cloneScenario(sc: ScenarioConfig): ScenarioConfig {
  return JSON.parse(JSON.stringify(sc)) as ScenarioConfig;
}

function formatSpan(meters: number): string {
  if (meters >= 2000) return `${(meters / 1000).toFixed(1).replace(/\.0$/, '')} km`;
  return `${meters.toFixed(0)} m`;
}

function formatDurationSec(sec: number): string {
  if (sec < 180) return `${sec.toFixed(0)} s`;
  if (sec < 7200) return `${(sec / 60).toFixed(1).replace(/\.0$/, '')} min`;
  if (sec < 172800) return `${(sec / 3600).toFixed(1).replace(/\.0$/, '')} h`;
  return `${(sec / 86400).toFixed(1).replace(/\.0$/, '')} d`;
}

function inferDimensionFromScenario(sc: ScenarioConfig): Exclude<AtlasDimension, 'all'> {
  if (sc.planetary?.enabled) return 'Planetary';
  if (sc.stage2?.enabled) {
    if (sc.stage2.baroclinic3D?.initial3dPreset === 'ows_papa' || (sc.grid.nx <= 10 && sc.grid.ny <= 10)) {
      return '1D';
    }
    return '3D';
  }
  if (sc.twoLayer?.enabled) return '2.5D';
  return '2D';
}

function inferTopicFromScenario(sc: ScenarioConfig): Exclude<AtlasTopic, 'all'> {
  if (sc.planetary?.enabled) return 'planetary';
  if (
    sc.physics.boussinesqDispersion ||
    sc.time.integrator === 'fv_hll' ||
    sc.time.integrator === 'fv_rusanov' ||
    sc.initialElevation.preset === 'dam_break' ||
    sc.initialElevation.preset === 'solitary_wave' ||
    sc.stage2?.baroclinic3D?.initial3dPreset === 'internal_soliton' ||
    sc.stage2?.baroclinic3D?.initial3dPreset === 'lee_waves_sill'
  ) {
    return 'shocks-solitons';
  }
  if (
    sc.wettingDrying.enabled ||
    sc.tidalForcing ||
    (sc.riverDischarges && sc.riverDischarges.length > 0) ||
    Object.values(sc.boundaryConditions.sides).some((s) => s.externalEta.enabled)
  ) {
    return 'coastal-tides';
  }
  if (sc.stage2?.enabled && sc.stage2.baroclinic3D?.enabled) {
    const p = sc.stage2.baroclinic3D.initial3dPreset ?? '';
    if (['verzicco_cylinder', 'mahdinia_gaussian', 'eady_channel', 'holmboe_shear', 'symmetric_instability'].includes(p)) {
      return 'vortices-instability';
    }
    return 'stratified-mixing';
  }
  if (
    sc.initialVelocity.preset === 'bickley_jet' ||
    sc.initialElevation.preset === 'vortex_merger' ||
    sc.initialElevation.preset === 'turbulent_eddies' ||
    sc.bathymetry.preset === 'island'
  ) {
    return 'vortices-instability';
  }
  return 'waves-rotation';
}

/**
 * Inspect a SHEL `ScenarioConfig` (+ optional live telemetry frame) and synthesize
 * a concise, publication-grade scientific description, parameter tags, badge code,
 * and starter "What This Experiment Teaches..." note.
 */
export function generatePresetAutoMetadata(
  scenario: ScenarioConfig,
  live?: LiveSnapshotContext,
): AutoPresetMetadata {
  const { grid, time, physics, bathymetry, stage2, twoLayer, tracer } = scenario;
  const dimension = inferDimensionFromScenario(scenario);
  const topic = inferTopicFromScenario(scenario);
  const nz = stage2?.enabled ? stage2.verticalGrid?.nz ?? 16 : undefined;
  const is2dv = Boolean(stage2?.enabled && grid.ny <= 4);

  const dimsText = nz ? `${grid.nx}×${grid.ny}×${nz}` : `${grid.nx}×${grid.ny}`;
  const lxText = formatSpan(grid.nx * grid.dx);
  const lyText = is2dv
    ? `${stage2?.verticalGrid?.domainDepthM ?? bathymetry.params.depth0 ?? 10} m depth`
    : formatSpan(grid.ny * grid.dy);
  const resText = grid.dx >= 1000 ? `${(grid.dx / 1000).toFixed(2).replace(/\.?0+$/, '')} km` : `${grid.dx} m`;
  const horizonText = formatDurationSec(time.dt * time.numSteps);

  // Solver label
  let solverDesc: string;
  if (stage2?.enabled) {
    const ord = stage2.advectionOrder3d ?? 3;
    const vKind = stage2.verticalGrid?.kind ?? 'sigma';
    solverDesc = stage2.nonHydrostatic
      ? `full non-hydrostatic Line-PCG (${nz} ${vKind} layers, Beckers U${ord}/MP${ord === 5 ? 5 : ord})`
      : `3D hydrostatic CSR (${nz} ${vKind} layers, Beckers U${ord}${stage2.coriolisOrder3d === 4 ? ' + Cor4' : ''})`;
  } else if (twoLayer?.enabled) {
    solverDesc = `2.5D two-layer baroclinic SSP-RK3 (ρ₁=${twoLayer.rho1}, ρ₂=${twoLayer.rho2} kg/m³)`;
  } else if (physics.boussinesqDispersion) {
    solverDesc = `Peregrine (1967) weakly non-hydrostatic Boussinesq dispersion (${time.integrator})`;
  } else {
    solverDesc = `${time.integrator.replace(/_/g, ' ')} shallow-water solver`;
  }

  // Physics clauses
  const clauses: string[] = [];
  if (physics.coriolis.enabled) {
    clauses.push(
      physics.coriolis.mode === 'beta_plane'
        ? `β-plane rotation (f₀=${physics.coriolis.f0.toExponential(1)} s⁻¹, β=${physics.coriolis.beta.toExponential(1)} m⁻¹s⁻¹)`
        : `f-plane rotation (f₀=${physics.coriolis.f0.toExponential(1)} s⁻¹)`,
    );
  } else {
    clauses.push('non-rotating (f=0)');
  }

  if (stage2?.enabled && stage2.baroclinic3D?.enabled) {
    const bc = stage2.baroclinic3D;
    const t0 = bc.initialTempC ?? 15;
    const s0 = bc.initialSaltPsu ?? 35;
    clauses.push(`baroclinic EOS (${bc.eos ?? 'unesco_1983'}, T₀=${t0}°C, S₀=${s0} psu)`);
    if (bc.surfaceHeatFluxWM2 && Math.abs(bc.surfaceHeatFluxWM2) > 0) {
      clauses.push(`surface heat flux Q=${bc.surfaceHeatFluxWM2} W/m²`);
    }
  }
  if (physics.wind.enabled) {
    const pat = scenario.windPattern?.kind;
    clauses.push(
      pat && pat !== 'uniform'
        ? `${pat.replace(/_/g, ' ')} wind forcing (τ₀=${scenario.windPattern?.tau0 ?? 0.1} Pa)`
        : `wind forcing (${physics.wind.uWind}, ${physics.wind.vWind} m/s)`,
    );
  }
  if (physics.viscosity.enabled && physics.viscosity.nu > 0) {
    clauses.push(`${physics.viscosity.scheme === 'biharmonic' ? 'biharmonic' : 'Laplacian'} viscosity ν=${physics.viscosity.nu}`);
  } else if (stage2?.enabled && (stage2.horizontalViscosityNu ?? 0) > 0) {
    clauses.push(`horizontal viscosity ν_H=${stage2.horizontalViscosityNu} m²/s`);
  }
  if (physics.bottomFriction.scheme !== 'none') {
    clauses.push(`${physics.bottomFriction.scheme.replace(/_/g, ' ')} bottom drag`);
  }
  if (scenario.wettingDrying.enabled) {
    clauses.push(`wetting-and-drying (h_dry=${scenario.wettingDrying.hDry} m)`);
  }
  if (scenario.riverDischarges && scenario.riverDischarges.length > 0) {
    clauses.push(`${scenario.riverDischarges.length} river discharge(s)`);
  }
  if (tracer.enabled) {
    clauses.push(`passive tracer (${(tracer.advectionScheme ?? 'upwind').toUpperCase()})`);
  }

  const snapClause =
    live && typeof live.step === 'number' && live.step > 0
      ? ` Snapshot captured live at step ${live.step} (t=${formatDurationSec(live.simTimeSec ?? live.step * time.dt)}${live.activeFieldLabel ? `, viewing ${live.activeFieldLabel}` : ''}).`
      : '';

  const description = `${dimension} ${is2dv ? '2DV vertical-slice ' : ''}experiment on a ${dimsText} grid (${lxText} × ${lyText}, Δx=${resText}, ${bathymetry.preset.replace(/_/g, ' ')} bathymetry) integrated with ${solverDesc} at Δt=${time.dt} s over ${horizonText}. Active physics: ${clauses.join('; ')}.${snapClause}`;

  // Auto-generated parameter tags (max 6)
  const tags: string[] = [dimsText];
  if (stage2?.enabled) {
    tags.push(stage2.nonHydrostatic ? 'NH Line-PCG' : `3D ${stage2.verticalGrid?.kind ?? 'sigma'}`);
    if ((stage2.advectionOrder3d ?? 3) >= 5) tags.push('Beckers U5/MP5');
    const mix = stage2.verticalMixing?.scheme;
    if (mix && mix !== 'constant') tags.push(mix.replace(/_/g, ' '));
  } else if (twoLayer?.enabled) {
    tags.push('2-Layer Baroclinic');
  } else if (physics.boussinesqDispersion) {
    tags.push('Boussinesq KdV');
  } else {
    tags.push(time.integrator === 'semi_implicit_adi' ? 'ADI' : time.integrator.toUpperCase());
  }
  if (physics.coriolis.enabled) {
    tags.push(physics.coriolis.mode === 'beta_plane' ? 'β-Plane' : 'f-Plane');
  }
  if (physics.wind.enabled) tags.push('Wind Forced');
  if (physics.viscosity.enabled && physics.viscosity.scheme === 'biharmonic') tags.push('Biharmonic ν');
  if (scenario.wettingDrying.enabled) tags.push('Wet-Dry');
  if (tracer.enabled) tags.push(`${(tracer.advectionScheme ?? 'upwind').toUpperCase()} Dye`);
  if (bathymetry.preset === 'custom') tags.push('Custom Bathy');
  const uniqueTags = Array.from(new Set(tags)).slice(0, 6);

  // Starter "What This Experiment Teaches..." note (preserves original teaches if present, else synthesizes!)
  const teaches =
    scenario.teaches && scenario.teaches.trim().length > 15
      ? scenario.teaches.trim()
      : stage2?.nonHydrostatic
        ? `Non-hydrostatic vertical dynamics and overturning stratified motion resolved explicitly via Marshall et al. (1997) 3D Poisson pressure projection on a ${dimsText} grid.`
        : stage2?.enabled
          ? `3D stratified baroclinic dynamics, vertical shear, and potential-energy conversion (APE/RPE) on a ${dimsText} ${stage2.verticalGrid?.kind ?? 'sigma'} grid.`
          : physics.coriolis.enabled
            ? `Rotating shallow-water geophysical fluid dynamics (${physics.coriolis.mode === 'beta_plane' ? 'Rossby/β-plane' : 'geostrophic f-plane'} balance) on a ${dimsText} basin with ${bathymetry.preset.replace(/_/g, ' ')} topography.`
            : `Free-surface gravity-wave propagation, nonlinear advection, and topographic response on a ${dimsText} shallow-water domain.`;

  const baseTitle = scenario.name.replace(/\s*\(Saved\)$/i, '').trim();
  const title = baseTitle.startsWith('My ') ? baseTitle : `${baseTitle} (Custom)`;
  const code = stage2?.nonHydrostatic
    ? 'MY-NH'
    : stage2?.enabled
      ? 'MY-3D'
      : twoLayer?.enabled
        ? 'MY-2L'
        : 'MY-2D';

  return {
    title,
    code,
    dimension,
    topic,
    description,
    teaches,
    tags: uniqueTags,
  };
}

/** Read all user-saved presets from `localStorage` (newest first). */
export function listUserPresets(): UserSavedPreset[] {
  const storage = getStorage();
  if (!storage) return [];
  try {
    const raw = storage.getItem(USER_PRESETS_STORAGE_KEY);
    if (!raw) return [];
    const parsed = JSON.parse(raw) as unknown;
    if (!Array.isArray(parsed)) return [];
    return parsed.filter(
      (item): item is UserSavedPreset =>
        Boolean(item) &&
        typeof item === 'object' &&
        typeof (item as UserSavedPreset).id === 'string' &&
        typeof (item as UserSavedPreset).title === 'string' &&
        Boolean((item as UserSavedPreset).scenario),
    );
  } catch {
    return [];
  }
}

function writeUserPresets(items: UserSavedPreset[]): void {
  const storage = getStorage();
  if (!storage) return;
  try {
    storage.setItem(USER_PRESETS_STORAGE_KEY, JSON.stringify(items));
  } catch {
    // If quota exceeded due to large PNG thumbnails, strip oldest thumbnails gracefully and retry
    const trimmed = items.map((item, idx) =>
      idx >= 6 ? { ...item, thumbnailDataUrl: undefined } : item,
    );
    try {
      storage.setItem(USER_PRESETS_STORAGE_KEY, JSON.stringify(trimmed));
    } catch {
      // Final fallback: keep newest 12 without thumbnails
      storage.setItem(
        USER_PRESETS_STORAGE_KEY,
        JSON.stringify(items.slice(0, 12).map((item) => ({ ...item, thumbnailDataUrl: undefined }))),
      );
    }
  }
  notifyListeners();
}

/** Save a new custom preset to the user's library. */
export function saveUserPreset(input: {
  id?: string;
  title: string;
  code: string;
  topic: Exclude<AtlasTopic, 'all'>;
  description: string;
  teaches: string;
  tags: string[];
  thumbnailDataUrl?: string;
  scenario: ScenarioConfig;
}): UserSavedPreset {
  const now = new Date().toISOString();
  const slug = input.title
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, '-')
    .replace(/^-+|-+$/g, '')
    .slice(0, 36);
  const id = input.id ?? `user-${slug || 'model'}-${Date.now().toString(36)}`;

  const cloned = cloneScenario(input.scenario);
  cloned.id = id;
  cloned.name = input.title.trim();
  cloned.description = input.description.trim();
  cloned.teaches = input.teaches.trim();

  const record: UserSavedPreset = {
    id,
    title: input.title.trim() || 'Untitled Custom Experiment',
    code: (input.code.trim() || 'MY-LAB').toUpperCase().slice(0, 12),
    topic: input.topic,
    description: input.description.trim(),
    teaches: input.teaches.trim(),
    tags: input.tags.map((t) => t.trim()).filter(Boolean).slice(0, 8),
    thumbnailDataUrl: input.thumbnailDataUrl,
    scenario: cloned,
    createdAtIso: now,
    updatedAtIso: now,
  };

  const existing = listUserPresets().filter((p) => p.id !== id);
  writeUserPresets([record, ...existing]);
  return record;
}

/** Update metadata (`title`, `code`, `topic`, `description`, `teaches`, `tags`, `thumbnailDataUrl`) of an existing user preset. */
export function updateUserPreset(
  id: string,
  patch: Partial<Pick<UserSavedPreset, 'title' | 'code' | 'topic' | 'description' | 'teaches' | 'tags' | 'thumbnailDataUrl'>>,
): UserSavedPreset | null {
  const existing = listUserPresets();
  const idx = existing.findIndex((p) => p.id === id);
  if (idx < 0) return null;
  const cur = existing[idx];
  const updatedScenario = cloneScenario(cur.scenario);
  if (patch.title !== undefined) updatedScenario.name = patch.title.trim();
  if (patch.description !== undefined) updatedScenario.description = patch.description.trim();
  if (patch.teaches !== undefined) updatedScenario.teaches = patch.teaches.trim();

  const next: UserSavedPreset = {
    ...cur,
    ...patch,
    title: (patch.title ?? cur.title).trim() || cur.title,
    code: (patch.code ?? cur.code).trim().toUpperCase().slice(0, 12) || cur.code,
    description: (patch.description ?? cur.description).trim(),
    teaches: (patch.teaches ?? cur.teaches).trim(),
    tags: (patch.tags ?? cur.tags).map((t) => t.trim()).filter(Boolean).slice(0, 8),
    scenario: updatedScenario,
    updatedAtIso: new Date().toISOString(),
  };

  const nextList = [...existing];
  nextList[idx] = next;
  writeUserPresets(nextList);
  return next;
}

/** Delete a saved user preset by ID. */
export function deleteUserPreset(id: string): boolean {
  const existing = listUserPresets();
  const next = existing.filter((p) => p.id !== id);
  if (next.length === existing.length) return false;
  writeUserPresets(next);
  return true;
}

/**
 * Downscale a captured full-resolution PNG data-URL into a crisp 2:1 Atlas thumbnail
 * (`560 × 280` PNG) so saved previews look sharp while keeping `localStorage` footprint small.
 */
export async function downscalePngDataUrl(
  rawDataUrl: string,
  targetWidth = 560,
  targetHeight = 280,
): Promise<string> {
  if (typeof document === 'undefined' || typeof Image === 'undefined') {
    return rawDataUrl;
  }
  return new Promise((resolve) => {
    const img = new Image();
    img.onload = () => {
      try {
        const canvas = document.createElement('canvas');
        canvas.width = targetWidth;
        canvas.height = targetHeight;
        const ctx = canvas.getContext('2d');
        if (!ctx) {
          resolve(rawDataUrl);
          return;
        }
        ctx.fillStyle = '#07111e';
        ctx.fillRect(0, 0, targetWidth, targetHeight);
        // Center-fit preserving aspect ratio so 2DV X-Z tanks and square 2D maps both look crisp
        const scale = Math.min(targetWidth / Math.max(1, img.width), targetHeight / Math.max(1, img.height));
        const dw = img.width * scale;
        const dh = img.height * scale;
        const dx = (targetWidth - dw) * 0.5;
        const dy = (targetHeight - dh) * 0.5;
        ctx.drawImage(img, dx, dy, dw, dh);
        resolve(canvas.toDataURL('image/png'));
      } catch {
        resolve(rawDataUrl);
      }
    };
    img.onerror = () => resolve(rawDataUrl);
    img.src = rawDataUrl;
  });
}
