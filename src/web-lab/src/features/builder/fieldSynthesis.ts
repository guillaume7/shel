import type { ScenarioConfig } from '../../contracts';

export type BathymetryBrushTool = 'raise' | 'lower' | 'land' | 'smooth';
export type ElevationBrushTool = 'water_bump' | 'water_trough' | 'water_flatten';

export interface DryWetStats {
  totalCells: number;
  wetCells: number;
  dryCells: number;
  staticLandCells: number;
  wetPercent: number;
  dryPercent: number;
  minDepth: number;
  maxDepth: number;
  minH: number;
  maxH: number;
}

/**
 * Evaluate 2D bathymetry field d(y, x) in row-major (ny, nx) order (j=0 South, i=0 West).
 * Convention: d > 0 underwater depth (m), d <= 0 dry land / elevated terrain.
 */
export function evaluateBathymetry(scenario: ScenarioConfig): Float32Array {
  const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
  const nt = nx * ny;
  const out = new Float32Array(nt);
  const { preset, params, customDepth } = scenario.bathymetry;

  if (customDepth && customDepth.length === nt && (preset === 'custom' || customDepth.length === nt)) {
    // When preset === 'custom' or explicit sculpted customDepth is attached, honor it directly.
    if (preset === 'custom') {
      for (let k = 0; k < nt; k++) out[k] = customDepth[k];
      return out;
    }
  }

  const lx = nx * dx;
  const ly = ny * dy;
  const xCenter = params.x0 ?? xOrigin + lx * 0.5;
  const yCenter = params.y0 ?? yOrigin + ly * 0.5;
  const depth0 = params.depth0 ?? 100;
  const amp = params.amp ?? 45;
  const sigma = Math.max(1e-6, params.sigma ?? Math.min(lx, ly) * 0.16);
  const radius = Math.max(1e-6, params.radius ?? Math.min(lx, ly) * 0.12);
  const slope = params.slope ?? 0.001;
  const depthShallow = params.depthShallow ?? Math.max(5, depth0 * 0.25);
  const depthDeep = params.depthDeep ?? depth0;
  const landSentinel = scenario.wettingDrying.enabled ? -(params.landHeight ?? 4.0) : -99.0;

  for (let j = 0; j < ny; j++) {
    const y = yOrigin + (j + 0.5) * dy;
    for (let i = 0; i < nx; i++) {
      const x = xOrigin + (i + 0.5) * dx;
      const idx = j * nx + i;
      let d = depth0;

      switch (preset) {
        case 'flat':
          d = depth0;
          break;
        case 'bump':
        case 'seamount': {
          const rx = x - xCenter;
          const ry = y - yCenter;
          const factor = preset === 'seamount' ? 2 * sigma * sigma : sigma * sigma;
          d = depth0 - amp * Math.exp(-(rx * rx + ry * ry) / factor);
          if (!scenario.wettingDrying.enabled && d <= 0) {
            d = Math.max(1.0, d);
          }
          break;
        }
        case 'step': {
          // Matches SHEL MATLAB makestep (slanted shelf) unless params.vertical > 0.5
          if ((params.vertical ?? 0) > 0.5) {
            const xFrac = params.xFrac ?? 0.4;
            d = i < Math.floor(xFrac * nx) ? depthShallow : depthDeep;
          } else {
            const j0 = ny / 5.0;
            const i1 = i + 1;
            const j1 = j + 1;
            d = j1 < 0.9 * i1 + j0 ? depthShallow : depthDeep;
          }
          break;
        }
        case 'island': {
          const rx = x - xCenter;
          const ry = y - yCenter;
          const r = Math.hypot(rx, ry);
          if (scenario.wettingDrying.enabled) {
            // Smooth emergent island cone for wetting & drying
            const peak = depth0 + (params.landHeight ?? 5.0);
            d = depth0 - peak * Math.exp(-(r * r) / (2 * radius * radius));
          } else {
            d = r <= radius ? landSentinel : depth0;
          }
          break;
        }
        case 'sloping_beach': {
          // Linearly shoaling along x (default) or along y (when params.along_y > 0.5)
          const alongY = (params.along_y ?? 0) > 0.5;
          const coordNorm = alongY ? j / Math.max(1, ny - 1) : i / Math.max(1, nx - 1);
          const coordDist = alongY ? j * dy : i * dx;
          const beachDrop =
            params.slope !== undefined ? slope * coordDist : (depth0 + (params.landHeight ?? 3.0)) * coordNorm;
          d = depth0 - beachDrop;
          if (!scenario.wettingDrying.enabled && (params.min_depth ?? 0) > 0) {
            d = Math.max(params.min_depth, d);
          }
          // Optional alongshore tidal channel incision
          if ((params.channelDepth ?? 0) > 0) {
            const ry = y - yCenter;
            const chSigma = Math.max(dy, params.channelWidth ?? ly * 0.14);
            d += params.channelDepth * Math.exp(-(ry * ry) / (2 * chSigma * chSigma)) * (1 - 0.55 * coordNorm);
          }
          break;
        }
        case 'shelf_slope': {
          const dDeep = params.depth_deep ?? params.depthDeep ?? depth0;
          const dShallow = params.depth_shallow ?? params.depthShallow ?? 24.0;
          const xToe = Math.max(0.05, Math.min(0.9, params.x_toe_frac ?? params.xToeFrac ?? 0.62));
          const xShelf = Math.max(xToe + 0.02, Math.min(1.0, params.x_shelf_frac ?? params.xShelfFrac ?? 0.92));
          const xf = (x - xOrigin) / Math.max(1e-6, lx);
          const s = xf <= xToe ? 0 : xf >= xShelf ? 1 : 0.5 * (1 - Math.cos(Math.PI * ((xf - xToe) / (xShelf - xToe))));
          d = Math.max(1.0, dDeep + (dShallow - dDeep) * s);
          break;
        }
        case 'canyon': {
          // Shelf with deep submarine canyon cutting through center y
          const xNorm = i / Math.max(1, nx - 1);
          const shelfDepth = depth0 * (0.4 + 0.6 * (1 - xNorm));
          const ry = y - yCenter;
          const canyonCut = amp * Math.exp(-(ry * ry) / (2 * sigma * sigma));
          d = shelfDepth + canyonCut;
          break;
        }
        case 'custom':
        default:
          d = depth0;
          break;
      }

      // Optional channel North/South land walls if requested via params.channelWalls > 0.5
      if ((params.channelWalls ?? 0) > 0.5 && (j === 0 || j === ny - 1)) {
        d = landSentinel;
      }

      out[idx] = d;
    }
  }

  return out;
}

/**
 * Evaluate initial surface elevation η₀(y, x) in row-major (ny, nx) order.
 */
export function evaluateInitialElevation(
  scenario: ScenarioConfig,
  depthField?: Float32Array
): Float32Array {
  const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
  const nt = nx * ny;
  const out = new Float32Array(nt);
  const { preset, params, customEta } = scenario.initialElevation;

  if (preset === 'custom' && customEta && customEta.length === nt) {
    for (let k = 0; k < nt; k++) out[k] = customEta[k];
    return out;
  }

  const lx = nx * dx;
  const ly = ny * dy;
  const xCenter = params.x0 ?? xOrigin + lx * 0.5;
  const yCenter = params.y0 ?? yOrigin + ly * 0.5;
  const amp = params.amp ?? 0.5;
  const sigma = Math.max(1e-6, params.sigma ?? Math.min(lx, ly) * 0.12);

  if (preset === 'geostrophic_from_u') {
    const depth = depthField ?? evaluateBathymetry(scenario);
    const u0 = scenario.initialVelocity.params.u0 ?? scenario.initialVelocity.params.u ?? 0.03;
    const f0 = scenario.physics.coriolis.enabled ? scenario.physics.coriolis.f0 : 0;
    const g = Math.max(1e-6, scenario.physics.gravity);
    const dEtaDy = -(f0 * u0) / g;

    for (let i = 0; i < nx; i++) {
      let acc = 0;
      for (let j = 0; j < ny; j++) {
        const idx = j * nx + i;
        if (depth[idx] <= 0) {
          out[idx] = 0;
        } else {
          acc += dEtaDy * dy;
          out[idx] = acc;
        }
      }
    }
    return out;
  }

  for (let j = 0; j < ny; j++) {
    const y = yOrigin + (j + 0.5) * dy;
    for (let i = 0; i < nx; i++) {
      const x = xOrigin + (i + 0.5) * dx;
      const idx = j * nx + i;
      let eta = 0;

      switch (preset) {
        case 'flat':
          eta = params.eta0 ?? 0;
          break;
        case 'gaussian': {
          const rx = x - xCenter;
          const ry = y - yCenter;
          eta = amp * Math.exp(-(rx * rx + ry * ry) / (sigma * sigma));
          break;
        }
        case 'dipole': {
          const sep = params.separation ?? sigma * 1.6;
          const r1sq = (x - (xCenter - sep * 0.5)) ** 2 + (y - yCenter) ** 2;
          const r2sq = (x - (xCenter + sep * 0.5)) ** 2 + (y - yCenter) ** 2;
          eta = amp * (Math.exp(-r1sq / (sigma * sigma)) - Math.exp(-r2sq / (sigma * sigma)));
          break;
        }
        case 'dam_break': {
          const xSplit = xOrigin + (params.xFrac ?? 0.45) * lx;
          eta = x < xSplit ? amp : params.etaRight ?? 0;
          break;
        }
        case 'turbulent_eddies': {
          // Lightweight preview of band-limited doubly-periodic random eddy sea
          const kMin = params.k_min ?? params.kMin ?? 5;
          const kx = (2 * Math.PI * (x - xOrigin)) / Math.max(1e-6, lx);
          const ky = (2 * Math.PI * (y - yOrigin)) / Math.max(1e-6, ly);
          eta =
            amp *
            0.35 *
            (Math.cos(kMin * kx + (kMin + 1) * ky + 0.7) +
              Math.sin((kMin + 2) * kx - kMin * ky + 1.9) +
              0.8 * Math.cos((kMin + 3) * kx + (kMin + 2) * ky + 2.8));
          break;
        }
        case 'plane_wave': {
          const wavelength = Math.max(dx * 2, params.wavelength ?? lx * 0.4);
          const angleRad = ((params.angleDeg ?? 0) * Math.PI) / 180;
          const kProj = (x - xOrigin) * Math.cos(angleRad) + (y - yOrigin) * Math.sin(angleRad);
          const envCenter = params.x0 ?? xOrigin + lx * 0.25;
          const envWidth = params.sigma ?? lx * 0.14;
          const envelope =
            (params.localized ?? 1) > 0.5
              ? Math.exp(-((x - envCenter) ** 2) / (2 * envWidth * envWidth))
              : 1;
          eta = amp * Math.cos((2 * Math.PI * kProj) / wavelength) * envelope;
          break;
        }
        case 'vortex_merger': {
          const sep = params.sep ?? params.separation ?? sigma * 2.4;
          const r1sq = (x - (xCenter - sep * 0.5)) ** 2 + (y - yCenter) ** 2;
          const r2sq = (x - (xCenter + sep * 0.5)) ** 2 + (y - yCenter) ** 2;
          eta = amp * (Math.exp(-r1sq / (sigma * sigma)) + Math.exp(-r2sq / (sigma * sigma)));
          break;
        }
        case 'solitary_wave': {
          const d0 = Math.max(0.2, scenario.bathymetry.params.depth0 ?? 1.0);
          const x0 = params.x0 ?? xOrigin + lx * 0.25;
          const kappa = Math.sqrt((0.75 * Math.abs(amp)) / (d0 * d0 * d0));
          const sech = 1.0 / Math.cosh(kappa * (x - x0));
          eta = amp * sech * sech;
          break;
        }
        case 'custom':
        default:
          eta = 0;
          break;
      }

      if (depthField && !scenario.wettingDrying.enabled && depthField[idx] <= 0) {
        eta = 0;
      }
      out[idx] = eta;
    }
  }

  return out;
}

/**
 * Evaluate collocated T-cell initial velocity preview (u, v) in m/s for vector overlay.
 */
export function evaluateInitialVelocity(
  scenario: ScenarioConfig,
  etaField?: Float32Array,
  depthField?: Float32Array
): { u: Float32Array; v: Float32Array } {
  const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
  const nt = nx * ny;
  const u = new Float32Array(nt);
  const v = new Float32Array(nt);
  const { preset, params } = scenario.initialVelocity;
  if (preset === 'zero') return { u, v };

  const lx = nx * dx;
  const ly = ny * dy;
  const xCenter = xOrigin + lx * 0.5;
  const yCenter = yOrigin + ly * 0.5;
  const depth = depthField ?? evaluateBathymetry(scenario);

  if (preset === 'uniform_jet') {
    const u0 = params.u0 ?? params.u ?? 0.2;
    const v0 = params.v0 ?? params.v ?? 0.0;
    for (let k = 0; k < nt; k++) {
      if (depth[k] > 0) {
        u[k] = u0;
        v[k] = v0;
      }
    }
    return { u, v };
  }

  if (preset === 'solid_body') {
    const omega = params.omega ?? 2e-5;
    for (let j = 0; j < ny; j++) {
      const y = yOrigin + (j + 0.5) * dy;
      for (let i = 0; i < nx; i++) {
        const x = xOrigin + (i + 0.5) * dx;
        const idx = j * nx + i;
        if (depth[idx] > 0) {
          u[idx] = -omega * (y - yCenter);
          v[idx] = omega * (x - xCenter);
        }
      }
    }
    return { u, v };
  }

  if (preset === 'bickley_jet') {
    const u0 = params.u0 ?? 0.8;
    const jetWidth = Math.max(dy, params.jet_width ?? ly * 0.12);
    const pertAmp = params.pert_amp ?? 0.08 * u0;
    const pertMode = params.pert_mode ?? 3.0;
    for (let j = 0; j < ny; j++) {
      const y = yOrigin + (j + 0.5) * dy;
      const ys = (y - yCenter) / jetWidth;
      const sech = 1.0 / Math.cosh(ys);
      const sech2 = sech * sech;
      for (let i = 0; i < nx; i++) {
        const x = xOrigin + (i + 0.5) * dx;
        const idx = j * nx + i;
        if (depth[idx] > 0) {
          u[idx] = u0 * sech2;
          v[idx] = pertAmp * sech2 * Math.sin((2 * Math.PI * pertMode * (x - xOrigin)) / Math.max(dx, lx));
        }
      }
    }
    return { u, v };
  }

  if (preset === 'solitary_wave') {
    const eta = etaField ?? evaluateInitialElevation(scenario, depth);
    const g = scenario.physics.gravity;
    const d0 = Math.max(0.2, scenario.bathymetry.params.depth0 ?? 1.0);
    const amp = Math.abs(scenario.initialElevation.params.amp ?? 0.2);
    const cSol = Math.sqrt(g * (d0 + amp));
    for (let k = 0; k < nt; k++) {
      if (depth[k] > 0) {
        u[k] = (cSol * eta[k]) / Math.max(0.1, d0 + eta[k]);
      }
    }
    return { u, v };
  }

  if (preset === 'geostrophic_gyre') {
    const eta = etaField ?? evaluateInitialElevation(scenario, depth);
    const g = scenario.physics.gravity;
    const f0 = Math.abs(scenario.physics.coriolis.f0) > 1e-12 ? scenario.physics.coriolis.f0 : 1e-4;
    const sigma = Math.max(dx, params.sigma ?? scenario.initialElevation.params.sigma ?? Math.min(lx, ly) * 0.14);
    for (let j = 0; j < ny; j++) {
      const y = yOrigin + (j + 0.5) * dy;
      for (let i = 0; i < nx; i++) {
        const x = xOrigin + (i + 0.5) * dx;
        const idx = j * nx + i;
        if (depth[idx] > 0) {
          u[idx] = (g / f0) * ((2 * (y - yCenter)) / (sigma * sigma)) * eta[idx];
          v[idx] = -(g / f0) * ((2 * (x - xCenter)) / (sigma * sigma)) * eta[idx];
        }
      }
    }
  }

  return { u, v };
}

/**
 * Evaluate initial passive tracer concentration C₀(y, x) in row-major (ny, nx) order.
 */
export function evaluateInitialTracer(scenario: ScenarioConfig, depthField?: Float32Array): Float32Array {
  const { nx, ny, dx, dy, xOrigin, yOrigin } = scenario.grid;
  const nt = nx * ny;
  const out = new Float32Array(nt);
  if (!scenario.tracer.enabled) return out;

  const { initPreset, params, customTracer } = scenario.tracer;
  if (initPreset === 'custom' && customTracer && customTracer.length === nt) {
    for (let k = 0; k < nt; k++) out[k] = customTracer[k];
    return out;
  }

  const lx = nx * dx;
  const ly = ny * dy;
  const c0 = params.c0 ?? 1.0;
  const xOffset = params.x_offset ?? 0;
  const yOffset = params.y_offset ?? 0;
  // Matches SHEL CylinderTracer (xc = xOrigin + Lx/2 - x_offset, yc = yOrigin + Ly/2 - y_offset)
  const xc = xOrigin + lx * 0.5 - xOffset;
  const yc = yOrigin + ly * 0.5 - yOffset;
  const radius = Math.max(Math.min(dx, dy), params.radius ?? Math.min(lx, ly) * 0.15);
  const width = Math.max(dx, params.width ?? lx * 0.12);

  for (let j = 0; j < ny; j++) {
    const y = yOrigin + (j + 0.5) * dy;
    for (let i = 0; i < nx; i++) {
      const x = xOrigin + (i + 0.5) * dx;
      const idx = j * nx + i;
      if (depthField && depthField[idx] <= 0) {
        out[idx] = 0;
        continue;
      }
      let val = 0;
      switch (initPreset) {
        case 'cylinder': {
          const rSq = (x - xc) ** 2 + (y - yc) ** 2;
          val = rSq < radius * radius ? c0 : 0;
          break;
        }
        case 'gaussian': {
          const rSq = (x - xc) ** 2 + (y - yc) ** 2;
          val = c0 * Math.exp(-rSq / (2 * radius * radius));
          break;
        }
        case 'stripe': {
          val =
            (params.horizontal ?? 0) > 0.5
              ? Math.abs(y - yc) <= width * 0.5
                ? c0
                : 0
              : Math.abs(x - xc) <= width * 0.5
                ? c0
                : 0;
          break;
        }
        case 'custom':
        default:
          val = 0;
          break;
      }
      out[idx] = val;
    }
  }

  return out;
}

/**
 * Compute live dry/wet/land statistics for the current bathymetry + initial elevation.
 */
export function computeDryWetStats(
  scenario: ScenarioConfig,
  depth: Float32Array | number[],
  eta: Float32Array | number[]
): DryWetStats {
  const totalCells = depth.length;
  const hDry = scenario.wettingDrying.enabled ? scenario.wettingDrying.hDry : 0;

  let wetCells = 0;
  let dryCells = 0;
  let staticLandCells = 0;
  let minDepth = Infinity;
  let maxDepth = -Infinity;
  let minH = Infinity;
  let maxH = -Infinity;

  for (let k = 0; k < totalCells; k++) {
    const d = depth[k];
    const e = eta[k] ?? 0;
    const h = d + e;
    if (d < minDepth) minDepth = d;
    if (d > maxDepth) maxDepth = d;

    if (!scenario.wettingDrying.enabled) {
      if (d > 0) {
        wetCells++;
        if (h < minH) minH = h;
        if (h > maxH) maxH = h;
      } else {
        staticLandCells++;
        dryCells++;
      }
    } else {
      if (d <= -90) {
        staticLandCells++;
        dryCells++;
      } else if (h > hDry) {
        wetCells++;
        if (h < minH) minH = h;
        if (h > maxH) maxH = h;
      } else {
        dryCells++;
      }
    }
  }

  return {
    totalCells,
    wetCells,
    dryCells,
    staticLandCells,
    wetPercent: totalCells > 0 ? (wetCells / totalCells) * 100 : 0,
    dryPercent: totalCells > 0 ? (dryCells / totalCells) * 100 : 0,
    minDepth: Number.isFinite(minDepth) ? minDepth : 0,
    maxDepth: Number.isFinite(maxDepth) ? maxDepth : 0,
    minH: Number.isFinite(minH) ? minH : 0,
    maxH: Number.isFinite(maxH) ? maxH : 0,
  };
}

/**
 * Apply an interactive 2D sculpting brush stroke to a row-major (ny, nx) bathymetry array.
 * Index convention: idx = j * nx + i (j=0 South, i=0 West).
 *
 * - `raise`: decreases depth d (raises seabed toward surface / creates shoals & islands)
 * - `lower`: increases depth d (digs trenches & submarine canyons)
 * - `land`: sets cell to dry land (-99 when wetting/drying off, or -abs(strength) elevation when on)
 * - `smooth`: blends each cell inside radius with its 3x3 neighborhood mean
 */
export function applyBathymetryBrush(
  depth: Float32Array | number[],
  nx: number,
  ny: number,
  centerI: number,
  centerJ: number,
  opts: {
    tool: BathymetryBrushTool;
    radiusCells: number;
    strength: number;
    wettingDryingEnabled: boolean;
  }
): number[] {
  const next = Array.from(depth);
  const r = Math.max(0.5, opts.radiusCells);
  const rCeil = Math.ceil(r);
  const jMin = Math.max(0, Math.floor(centerJ - rCeil));
  const jMax = Math.min(ny - 1, Math.ceil(centerJ + rCeil));
  const iMin = Math.max(0, Math.floor(centerI - rCeil));
  const iMax = Math.min(nx - 1, Math.ceil(centerI + rCeil));

  for (let j = jMin; j <= jMax; j++) {
    for (let i = iMin; i <= iMax; i++) {
      const dist = Math.hypot(i - centerI, j - centerJ);
      if (dist > r) continue;
      const idx = j * nx + i;
      const weight = Math.exp(-((dist / r) ** 2) * 2.5);

      if (opts.tool === 'raise') {
        // Raising seabed decreases positive depth d
        const base = depth[idx] <= -90 ? 0 : depth[idx];
        const updated = base - opts.strength * weight;
        next[idx] = opts.wettingDryingEnabled ? Math.max(-25, updated) : updated <= 0 ? -99 : updated;
      } else if (opts.tool === 'lower') {
        // Lowering seabed increases depth d (excavating land restores water)
        const base = depth[idx] <= -90 ? 0 : depth[idx];
        next[idx] = Math.min(5000, base + opts.strength * weight);
      } else if (opts.tool === 'land') {
        next[idx] = opts.wettingDryingEnabled ? -Math.max(1, Math.abs(opts.strength)) : -99;
      } else if (opts.tool === 'smooth') {
        let sum = 0;
        let count = 0;
        for (let dj = -1; dj <= 1; dj++) {
          for (let di = -1; di <= 1; di++) {
            const nj = j + dj;
            const ni = i + di;
            if (nj >= 0 && nj < ny && ni >= 0 && ni < nx) {
              const v = depth[nj * nx + ni];
              if (v > -90) {
                sum += v;
                count++;
              }
            }
          }
        }
        if (count > 0 && depth[idx] > -90) {
          const avg = sum / count;
          next[idx] = depth[idx] + (avg - depth[idx]) * Math.min(1, 0.65 * weight);
        }
      }
    }
  }

  return next;
}

/**
 * Apply an interactive 2D surface elevation brush stroke to row-major (ny, nx) η₀ array.
 */
export function applyElevationBrush(
  eta: Float32Array | number[],
  nx: number,
  ny: number,
  centerI: number,
  centerJ: number,
  opts: {
    tool: ElevationBrushTool;
    radiusCells: number;
    strength: number;
  }
): number[] {
  const next = Array.from(eta);
  const r = Math.max(0.5, opts.radiusCells);
  const rCeil = Math.ceil(r);
  const jMin = Math.max(0, Math.floor(centerJ - rCeil));
  const jMax = Math.min(ny - 1, Math.ceil(centerJ + rCeil));
  const iMin = Math.max(0, Math.floor(centerI - rCeil));
  const iMax = Math.min(nx - 1, Math.ceil(centerI + rCeil));

  for (let j = jMin; j <= jMax; j++) {
    for (let i = iMin; i <= iMax; i++) {
      const dist = Math.hypot(i - centerI, j - centerJ);
      if (dist > r) continue;
      const idx = j * nx + i;
      const weight = Math.exp(-((dist / r) ** 2) * 2.5);

      if (opts.tool === 'water_bump') {
        next[idx] = eta[idx] + opts.strength * weight;
      } else if (opts.tool === 'water_trough') {
        next[idx] = eta[idx] - opts.strength * weight;
      } else {
        next[idx] = eta[idx] * (1 - Math.min(1, weight));
      }
    }
  }

  return next;
}
