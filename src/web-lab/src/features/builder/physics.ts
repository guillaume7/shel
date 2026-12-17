import type { ScenarioConfig } from '../../contracts';

/** Earth angular rotation rate Ω (rad/s). */
export const OMEGA_EARTH = 7.292115e-5;

/** Mean Earth radius R_E (m). */
export const EARTH_RADIUS_M = 6.371e6;

export type StabilityStatus = 'safe' | 'caution' | 'danger';

export interface StabilityMetrics {
  hMax: number;
  hMinWet: number;
  cMax: number;
  cfl: number;
  cfl2d: number;
  viscNumber: number;
  tracerDiffNumber: number;
  rossbyRadiusM: number | null;
  cellsPerRossby: number | null;
  inertialPeriodHours: number | null;
  suggestedSafeDt: number;
  status: StabilityStatus;
  warnings: string[];
}

/**
 * Compute f-plane Coriolis parameter f0 (1/s) and beta-plane gradient β (1/(m·s))
 * from geographic latitude φ in degrees [-90, 90].
 */
export function coriolisFromLatitude(latitudeDeg: number): { f0: number; beta: number } {
  const clamped = Math.max(-90, Math.min(90, latitudeDeg));
  const rad = (clamped * Math.PI) / 180;
  const f0 = 2 * OMEGA_EARTH * Math.sin(rad);
  const beta = (2 * OMEGA_EARTH * Math.cos(rad)) / EARTH_RADIUS_M;
  return { f0, beta };
}

/**
 * Inverse mapping from Coriolis f0 (1/s) to geographic latitude in degrees [-90, 90].
 */
export function latitudeFromF0(f0: number): number {
  const ratio = Math.max(-1, Math.min(1, f0 / (2 * OMEGA_EARTH)));
  return (Math.asin(ratio) * 180) / Math.PI;
}

/**
 * Compute MATLAB piecewise air-sea drag coefficient Cd(|U|) from 10m wind speed (m/s).
 * Matches SHEL `windstress.m`.
 */
export function computeWindDragCd(speedMs: number, scheme: 'matlab_piecewise' | 'constant_cd'): number {
  if (scheme === 'constant_cd') return 1.3e-3;
  if (speedMs < 11) return 1.2e-3;
  if (speedMs <= 25) return (0.49 + 0.065 * speedMs) * 1e-3;
  return 2.115e-3;
}

/**
 * Compute wind stress vector (τ_x, τ_y) in N/m² (Pa) and magnitude.
 */
export function computeWindStress(
  uWind: number,
  vWind: number,
  rhoAir: number,
  scheme: 'matlab_piecewise' | 'constant_cd'
): { speed: number; cd: number; tauX: number; tauY: number; tauMag: number } {
  const speed = Math.hypot(uWind, vWind);
  const cd = computeWindDragCd(speed, scheme);
  const tauX = rhoAir * cd * speed * uWind;
  const tauY = rhoAir * cd * speed * vWind;
  return { speed, cd, tauX, tauY, tauMag: Math.hypot(tauX, tauY) };
}

/**
 * Convert wind speed (m/s) and vector heading in compass degrees (0°=N, 90°=E, 180°=S, 270°=W)
 * into Cartesian (uWind, vWind).
 */
export function windFromSpeedAngle(speed: number, compassDeg: number): { uWind: number; vWind: number } {
  const rad = (compassDeg * Math.PI) / 180;
  return {
    uWind: Number((speed * Math.sin(rad)).toFixed(3)),
    vWind: Number((speed * Math.cos(rad)).toFixed(3)),
  };
}

/**
 * Convert Cartesian (uWind, vWind) into wind speed (m/s) and compass heading [0, 360).
 */
export function windToSpeedAngle(uWind: number, vWind: number): { speed: number; compassDeg: number } {
  const speed = Math.hypot(uWind, vWind);
  if (speed < 1e-9) return { speed: 0, compassDeg: 0 };
  const deg = (Math.atan2(uWind, vWind) * 180) / Math.PI;
  return { speed, compassDeg: ((deg % 360) + 360) % 360 };
}

/** Round a raw safe dt downward to a clean scientific step value. */
export function roundSafeDt(rawDt: number): number {
  if (!Number.isFinite(rawDt) || rawDt <= 0) return 0.1;
  if (rawDt >= 100) return Math.max(1, Math.floor(rawDt / 5) * 5);
  if (rawDt >= 10) return Math.max(1, Math.floor(rawDt));
  if (rawDt >= 1) return Math.max(0.1, Math.floor(rawDt * 10) / 10);
  return Math.max(0.01, Math.floor(rawDt * 100) / 100);
}

/**
 * Compute live gravity-wave CFL, viscous diffusion number, Rossby deformation radius,
 * and recommended safe timestep for a ScenarioConfig.
 */
export function computeStabilityMetrics(
  scenario: ScenarioConfig,
  depthField?: Float32Array | number[],
  etaField?: Float32Array | number[]
): StabilityMetrics {
  const { dx, dy } = scenario.grid;
  const { dt, integrator } = scenario.time;
  const { gravity, coriolis, viscosity } = scenario.physics;
  const hDry = scenario.wettingDrying.enabled ? scenario.wettingDrying.hDry : 0;

  let hMax = 0;
  let hMinWet = Infinity;

  if (depthField && depthField.length > 0) {
    for (let k = 0; k < depthField.length; k++) {
      const d = depthField[k];
      const e = etaField && etaField.length === depthField.length ? etaField[k] : 0;
      const h = d + e;
      const wet = scenario.wettingDrying.enabled ? h > hDry : d > 0;
      if (wet) {
        if (h > hMax) hMax = h;
        if (h < hMinWet) hMinWet = h;
      }
    }
  } else if (Array.isArray(scenario.bathymetry.customDepth) && scenario.bathymetry.customDepth.length > 0) {
    const customD = scenario.bathymetry.customDepth;
    const customE = Array.isArray(scenario.initialElevation.customEta) ? scenario.initialElevation.customEta : null;
    for (let k = 0; k < customD.length; k++) {
      const d = customD[k];
      const e = customE && customE.length === customD.length ? customE[k] : 0;
      const h = d + e;
      const wet = scenario.wettingDrying.enabled ? h > hDry : d > 0;
      if (wet) {
        if (h > hMax) hMax = h;
        if (h < hMinWet) hMinWet = h;
      }
    }
  } else {
    const fallbackDepth = Math.max(
      scenario.bathymetry.params.depth0 ?? 0,
      scenario.bathymetry.params.depthDeep ?? 0,
      10
    );
    hMax = fallbackDepth + Math.max(0, scenario.initialElevation.params.amp ?? 0);
    hMinWet = fallbackDepth;
  }

  if (!Number.isFinite(hMinWet)) hMinWet = 0;
  const minGrid = Math.max(1e-6, Math.min(dx, dy));
  const cMax = Math.sqrt(Math.max(0, gravity * Math.max(0, hMax)));
  const cfl = cMax > 0 ? (cMax * dt) / minGrid : 0;
  const invD = Math.sqrt(1 / (dx * dx) + 1 / (dy * dy));
  const cfl2d = cMax * dt * invD;

  const viscNumber = viscosity.enabled
    ? viscosity.scheme === 'biharmonic'
      ? (viscosity.nu * dt) / Math.pow(minGrid, 4)
      : (viscosity.nu * dt) / (minGrid * minGrid)
    : 0;

  const tracerDiffNumber = scenario.tracer.enabled
    ? (scenario.tracer.diffusivityK * dt) / (minGrid * minGrid)
    : 0;

  const absF = coriolis.enabled ? Math.abs(coriolis.f0) : 0;
  const rossbyRadiusM = absF > 1e-12 && cMax > 0 ? cMax / absF : null;
  const cellsPerRossby = rossbyRadiusM !== null ? rossbyRadiusM / minGrid : null;
  const inertialPeriodHours = absF > 1e-12 ? (2 * Math.PI) / absF / 3600 : null;

  // 2D Leapfrog stability: c_max * dt * sqrt(1/dx^2 + 1/dy^2) <= 1 (target <= 0.45 * 1D CFL)
  // Semi-implicit ADI removes the gravity-wave CFL barrier (recommended CFL <= 6..12)
  const isAdi = integrator === 'semi_implicit_adi';
  const targetCfl1D = isAdi ? 6.0 : integrator === 'rk2_heun' ? 0.5 : 0.4;
  let safeDtRaw = cMax > 0 ? (targetCfl1D * minGrid) / cMax : dt;
  if (viscosity.enabled && viscosity.nu > 0) {
    const dtVisc =
      viscosity.scheme === 'biharmonic'
        ? (0.04 * Math.pow(minGrid, 4)) / viscosity.nu
        : (0.08 * minGrid * minGrid) / viscosity.nu;
    safeDtRaw = Math.min(safeDtRaw, dtVisc);
  }
  const suggestedSafeDt = roundSafeDt(safeDtRaw);

  const warnings: string[] = [];
  if (hMax <= 0) {
    warnings.push('No wet water cells found (H_max <= 0). Lower seabed or raise water surface.');
  }
  if (isAdi) {
    if (cfl > 20.0) {
      warnings.push(
        `ADI gravity-wave CFL (${cfl.toFixed(2)}) is very high (> 20); phase accuracy or explicit advection may degrade. Suggested dt = ${suggestedSafeDt} s.`
      );
    } else if (cfl > 12.0) {
      warnings.push(
        `ADI gravity-wave CFL (${cfl.toFixed(2)}) exceeds 12; verify barotropic phase accuracy.`
      );
    }
  } else if (cfl2d > 0.95 || cfl > 0.7) {
    warnings.push(
      `Gravity-wave CFL (${cfl.toFixed(3)}, 2D ${cfl2d.toFixed(3)}) exceeds stable Leapfrog limit. Click "Suggest Safe Δt".`
    );
  } else if (cfl > 0.5 || cfl2d > 0.7) {
    warnings.push(`Gravity-wave CFL (${cfl.toFixed(3)}) is near the 2D stability margin.`);
  }
  if (viscosity.enabled && viscNumber > 0.25) {
    warnings.push(
      `Explicit viscous diffusion number (${viscNumber.toExponential(2)}) exceeds stability limit (0.25). Reduce ν or Δt.`
    );
  } else if (viscosity.enabled && viscNumber > 0.125) {
    warnings.push(`Viscous diffusion number (${viscNumber.toExponential(2)}) is elevated for Leapfrog.`);
  }
  if (cellsPerRossby !== null && cellsPerRossby < 2) {
    warnings.push(
      `Rossby radius L_R (${(rossbyRadiusM! / 1000).toFixed(1)} km) is under-resolved (< 2 grid cells).`
    );
  }

  const isRigidLid3D = Boolean(scenario.stage2?.enabled && scenario.stage2.barotropicCoupling === false);

  let status: StabilityStatus = 'safe';
  if (
    hMax <= 0 ||
    (!isRigidLid3D && !isAdi && (cfl > 0.7 || cfl2d > 0.95)) ||
    (!isRigidLid3D && isAdi && cfl > 20.0) ||
    (viscosity.enabled && viscNumber > 0.25)
  ) {
    status = 'danger';
  } else if (
    (!isRigidLid3D && !isAdi && (cfl > 0.5 || cfl2d > 0.7)) ||
    (!isRigidLid3D && isAdi && cfl > 12.0) ||
    (viscosity.enabled && viscNumber > 0.125)
  ) {
    status = 'caution';
  }

  return {
    hMax,
    hMinWet,
    cMax,
    cfl,
    cfl2d,
    viscNumber,
    tracerDiffNumber,
    rossbyRadiusM,
    cellsPerRossby,
    inertialPeriodHours,
    suggestedSafeDt,
    status,
    warnings,
  };
}
