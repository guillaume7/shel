/**
 * Pure TypeScript Wake & Channel Validation Diagnostics for Stream A4.
 *
 * Provides:
 * - Boundary-masked interior `wakeBox` statistics (enstrophy, Okubo-Weiss elliptic
 *   vortex fraction, cyclone/anticyclone asymmetry, inertial instability count).
 * - Radix-2 FFT / DFT Mooring Strouhal spectrum & shedding frequency `f_s`, `St = f_s D / U_0`.
 * - Zonal section volume flux `Q(x, t) = ∫ H u dy` & island perimeter `C_D, C_L`.
 * - Centerline Hovmöller `(x, t)` ring-buffer helper.
 */

import type { RhsWakeBox } from '../../contracts';

export interface WakeBoxStatsInput {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  /** Relative vorticity ζ on T-cells, row-major (ny, nx) */
  curlT: ArrayLike<number>;
  /** Okubo-Weiss parameter W on T-cells, row-major (ny, nx) */
  okuboWeiss: ArrayLike<number>;
  /** Optional wet mask (1 = wet, 0 = dry/land) */
  wetMask?: ArrayLike<number>;
  /** Coriolis parameter f0 [s^-1] (or per-cell fField if beta-plane) */
  f0: number;
  fField?: ArrayLike<number>;
  /** Interior wake-box bounds excluding boundary sponge corners */
  wakeBox: RhsWakeBox;
}

export interface WakeBoxStats {
  cellCount: number;
  enstrophyWake: number;
  ellipticFraction: number;
  cycloneAnticycloneRatio: number;
  inertialInstabilityCount: number;
  maxAbsVorticity: number;
  meanOkuboWeiss: number;
  sigmaOkuboWeiss: number;
}

/**
 * Compute interior wake-box diagnostics strictly inside `[ixMin..ixMax] x [iyMin..iyMax]`
 * so boundary sponge layers and domain corners never corrupt wake metrics.
 */
export function computeWakeBoxStats(input: WakeBoxStatsInput): WakeBoxStats {
  const { nx, ny, dx, dy, curlT, okuboWeiss, wetMask, f0, fField, wakeBox } = input;
  if (nx <= 0 || ny <= 0) {
    return {
      cellCount: 0,
      enstrophyWake: 0,
      ellipticFraction: 0,
      cycloneAnticycloneRatio: 1,
      inertialInstabilityCount: 0,
      maxAbsVorticity: 0,
      meanOkuboWeiss: 0,
      sigmaOkuboWeiss: 0,
    };
  }

  const ixMin = Math.max(0, Math.min(nx - 1, Math.floor(wakeBox.ixMin)));
  const ixMax = Math.max(ixMin, Math.min(nx - 1, Math.floor(wakeBox.ixMax)));
  const iyMin = Math.max(0, Math.min(ny - 1, Math.floor(wakeBox.iyMin)));
  const iyMax = Math.max(iyMin, Math.min(ny - 1, Math.floor(wakeBox.iyMax)));

  const da = dx * dy;
  let cellCount = 0;
  let sumEnst = 0;
  let sumPosZeta = 0;
  let sumNegZeta = 0;
  let maxAbsVorticity = 0;
  let inertialInstabilityCount = 0;
  let sumOw = 0;
  let sumOw2 = 0;

  for (let j = iyMin; j <= iyMax; j++) {
    const row = j * nx;
    for (let i = ixMin; i <= ixMax; i++) {
      const idx = row + i;
      if (wetMask && wetMask[idx] === 0) continue;

      const z = curlT[idx] ?? 0;
      const w = okuboWeiss[idx] ?? 0;
      if (!Number.isFinite(z) || !Number.isFinite(w)) continue;

      cellCount++;
      sumEnst += 0.5 * z * z;
      if (z > 0) sumPosZeta += z;
      else if (z < 0) sumNegZeta += -z;

      const absZ = Math.abs(z);
      if (absZ > maxAbsVorticity) maxAbsVorticity = absZ;

      const fLoc = fField ? (fField[idx] ?? f0) : f0;
      // Inertial / centrifugal instability criterion: f * (zeta + f) < 0
      if (fLoc !== 0 && fLoc * (z + fLoc) < 0) {
        inertialInstabilityCount++;
      }

      sumOw += w;
      sumOw2 += w * w;
    }
  }

  if (cellCount === 0) {
    return {
      cellCount: 0,
      enstrophyWake: 0,
      ellipticFraction: 0,
      cycloneAnticycloneRatio: 1,
      inertialInstabilityCount: 0,
      maxAbsVorticity: 0,
      meanOkuboWeiss: 0,
      sigmaOkuboWeiss: 0,
    };
  }

  const meanOw = sumOw / cellCount;
  const varOw = Math.max(0, sumOw2 / cellCount - meanOw * meanOw);
  const sigmaOw = Math.sqrt(varOw);
  const ellipticThreshold = -0.2 * sigmaOw;

  let ellipticCount = 0;
  if (sigmaOw > 0) {
    for (let j = iyMin; j <= iyMax; j++) {
      const row = j * nx;
      for (let i = ixMin; i <= ixMax; i++) {
        const idx = row + i;
        if (wetMask && wetMask[idx] === 0) continue;
        const w = okuboWeiss[idx] ?? 0;
        if (Number.isFinite(w) && w < ellipticThreshold) {
          ellipticCount++;
        }
      }
    }
  }

  const cycloneAnticycloneRatio =
    sumNegZeta > 1e-15
      ? sumPosZeta / sumNegZeta
      : sumPosZeta > 1e-15
        ? Number.POSITIVE_INFINITY
        : 1.0;

  return {
    cellCount,
    enstrophyWake: da * sumEnst,
    ellipticFraction: ellipticCount / cellCount,
    cycloneAnticycloneRatio,
    inertialInstabilityCount,
    maxAbsVorticity,
    meanOkuboWeiss: meanOw,
    sigmaOkuboWeiss: sigmaOw,
  };
}

export interface StrouhalSpectrumResult {
  frequenciesHz: number[];
  psd: number[];
  dominantFreqHz: number;
  dominantPeriodSec: number;
  strouhalNumber: number;
  peakPower: number;
  sampleCount: number;
}

/**
 * In-place radix-2 Cooley-Tukey FFT on real/imag Float64Arrays of power-of-2 length `n`.
 */
function fftRadix2(re: Float64Array, im: Float64Array): void {
  const n = re.length;
  // Bit-reversal permutation
  for (let i = 1, j = 0; i < n; i++) {
    let bit = n >> 1;
    for (; (j & bit) !== 0; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) {
      const tr = re[i];
      re[i] = re[j];
      re[j] = tr;
      const ti = im[i];
      im[i] = im[j];
      im[j] = ti;
    }
  }

  for (let len = 2; len <= n; len <<= 1) {
    const ang = (-2 * Math.PI) / len;
    const wlenRe = Math.cos(ang);
    const wlenIm = Math.sin(ang);
    const half = len >> 1;
    for (let i = 0; i < n; i += len) {
      let wRe = 1.0;
      let wIm = 0.0;
      for (let j = 0; j < half; j++) {
        const uRe = re[i + j];
        const uIm = im[i + j];
        const vRe = re[i + j + half] * wRe - im[i + j + half] * wIm;
        const vIm = re[i + j + half] * wIm + im[i + j + half] * wRe;
        re[i + j] = uRe + vRe;
        im[i + j] = uIm + vIm;
        re[i + j + half] = uRe - vRe;
        im[i + j + half] = uIm - vIm;
        const nextWRe = wRe * wlenRe - wIm * wlenIm;
        wIm = wRe * wlenIm + wIm * wlenRe;
        wRe = nextWRe;
      }
    }
  }
}

function isPowerOfTwo(n: number): boolean {
  return n > 0 && (n & (n - 1)) === 0;
}

/**
 * Compute Mooring Strouhal FFT / PSD from a uniformly sampled probe time series
 * (`v(t)` or `zeta(t)`), returning dominant shedding frequency `f_s` and Strouhal
 * number `St = f_s * D / U_0`.
 */
export function computeStrouhalSpectrum(
  samples: ArrayLike<number>,
  dtSec: number,
  obstacleDiameterM: number,
  inflowSpeedMs: number,
): StrouhalSpectrumResult {
  const n = samples.length;
  if (n < 4 || !(dtSec > 0)) {
    return {
      frequenciesHz: [],
      psd: [],
      dominantFreqHz: 0,
      dominantPeriodSec: 0,
      strouhalNumber: 0,
      peakPower: 0,
      sampleCount: n,
    };
  }

  // Demean and apply Hann window to minimize spectral leakage
  let mean = 0;
  for (let i = 0; i < n; i++) {
    mean += samples[i];
  }
  mean /= n;

  const halfN = Math.floor(n / 2);
  const frequenciesHz: number[] = new Array(halfN + 1);
  const psd: number[] = new Array(halfN + 1);

  const window = new Float64Array(n);
  let windowNorm = 0;
  for (let i = 0; i < n; i++) {
    const w = 0.5 * (1 - Math.cos((2 * Math.PI * i) / (n - 1)));
    window[i] = w;
    windowNorm += w * w;
  }
  const scale = windowNorm > 0 ? 1 / (n * windowNorm) : 1 / (n * n);

  if (isPowerOfTwo(n)) {
    const re = new Float64Array(n);
    const im = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      re[i] = (samples[i] - mean) * window[i];
    }
    fftRadix2(re, im);
    for (let k = 0; k <= halfN; k++) {
      frequenciesHz[k] = k / (n * dtSec);
      const mag2 = re[k] * re[k] + im[k] * im[k];
      psd[k] = (k === 0 || k === halfN ? 1 : 2) * mag2 * scale;
    }
  } else {
    // Exact DFT for non-power-of-two lengths
    const windowed = new Float64Array(n);
    for (let i = 0; i < n; i++) {
      windowed[i] = (samples[i] - mean) * window[i];
    }
    const twoPiOverN = (2 * Math.PI) / n;
    for (let k = 0; k <= halfN; k++) {
      let re = 0;
      let im = 0;
      const step = twoPiOverN * k;
      for (let t = 0; t < n; t++) {
        const ang = step * t;
        re += windowed[t] * Math.cos(ang);
        im -= windowed[t] * Math.sin(ang);
      }
      frequenciesHz[k] = k / (n * dtSec);
      const mag2 = re * re + im * im;
      psd[k] = (k === 0 || k === halfN ? 1 : 2) * mag2 * scale;
    }
  }

  // Locate peak excluding DC bin (k = 0)
  let peakBin = 1;
  let peakPower = psd[1] ?? 0;
  for (let k = 2; k <= halfN; k++) {
    if (psd[k] > peakPower) {
      peakPower = psd[k];
      peakBin = k;
    }
  }

  // Parabolic interpolation around peak bin for sub-bin frequency accuracy
  let refinedBin = peakBin;
  if (peakBin > 1 && peakBin < halfN && peakPower > 0) {
    const yL = Math.log(Math.max(psd[peakBin - 1], 1e-30));
    const yC = Math.log(Math.max(psd[peakBin], 1e-30));
    const yR = Math.log(Math.max(psd[peakBin + 1], 1e-30));
    const denom = yL - 2 * yC + yR;
    if (Math.abs(denom) > 1e-12) {
      const delta = 0.5 * ((yL - yR) / denom);
      if (Math.abs(delta) <= 0.5) {
        refinedBin = peakBin + delta;
      }
    }
  }

  const dominantFreqHz = peakPower > 0 ? refinedBin / (n * dtSec) : 0;
  const dominantPeriodSec = dominantFreqHz > 1e-15 ? 1 / dominantFreqHz : 0;
  const strouhalNumber =
    Math.abs(inflowSpeedMs) > 1e-12 && obstacleDiameterM > 0
      ? (dominantFreqHz * obstacleDiameterM) / Math.abs(inflowSpeedMs)
      : 0;

  return {
    frequenciesHz,
    psd,
    dominantFreqHz,
    dominantPeriodSec,
    strouhalNumber,
    peakPower,
    sampleCount: n,
  };
}

export interface SectionFluxEntry {
  ix: number;
  fluxM3s: number;
  fluxSv: number;
}

export interface SectionFluxBalance {
  sections: SectionFluxEntry[];
  maxImbalanceM3s: number;
  relativeImbalance: number;
}

/**
 * Compute zonal volume flux `Q(x, t) = ∫ H u dy` across a vertical grid column `ix`.
 */
export function computeSectionVolumeFlux(
  nx: number,
  ny: number,
  dy: number,
  hField: ArrayLike<number>,
  uField: ArrayLike<number>,
  ix: number,
  wetMask?: ArrayLike<number>,
): number {
  if (nx <= 0 || ny <= 0 || ix < 0 || ix >= nx) return 0;
  let flux = 0;
  for (let j = 0; j < ny; j++) {
    const idx = j * nx + ix;
    if (wetMask && wetMask[idx] === 0) continue;
    const h = hField[idx] ?? 0;
    const u = uField[idx] ?? 0;
    if (Number.isFinite(h) && Number.isFinite(u) && h > 0) {
      flux += h * u * dy;
    }
  }
  return flux;
}

/**
 * Compute zonal section volume flux balance across multiple x-sections (e.g. inflow & outflow).
 */
export function computeSectionFluxBalance(
  nx: number,
  ny: number,
  dy: number,
  hField: ArrayLike<number>,
  uField: ArrayLike<number>,
  sectionIndices: number[],
  wetMask?: ArrayLike<number>,
): SectionFluxBalance {
  const sections: SectionFluxEntry[] = sectionIndices.map((ix) => {
    const clamped = Math.max(0, Math.min(nx - 1, Math.floor(ix)));
    const fluxM3s = computeSectionVolumeFlux(nx, ny, dy, hField, uField, clamped, wetMask);
    return {
      ix: clamped,
      fluxM3s,
      fluxSv: fluxM3s * 1e-6,
    };
  });

  if (sections.length < 2) {
    return { sections, maxImbalanceM3s: 0, relativeImbalance: 0 };
  }

  let minQ = sections[0].fluxM3s;
  let maxQ = sections[0].fluxM3s;
  let maxAbsQ = Math.abs(sections[0].fluxM3s);
  for (let k = 1; k < sections.length; k++) {
    const q = sections[k].fluxM3s;
    if (q < minQ) minQ = q;
    if (q > maxQ) maxQ = q;
    if (Math.abs(q) > maxAbsQ) maxAbsQ = Math.abs(q);
  }
  const maxImbalanceM3s = maxQ - minQ;
  const relativeImbalance = maxAbsQ > 1e-12 ? maxImbalanceM3s / maxAbsQ : 0;

  return { sections, maxImbalanceM3s, relativeImbalance };
}

export interface IslandForceInput {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  rho0: number;
  gravity: number;
  nu: number;
  /** Depth H on T-cells */
  hField: ArrayLike<number>;
  /** Zonal velocity u_t on T-cells */
  uField: ArrayLike<number>;
  /** Meridional velocity v_t on T-cells */
  vField: ArrayLike<number>;
  /** Static land mask (0 = land/island, 1 = water) */
  staticMask: ArrayLike<number>;
  /** Reference inflow speed U_0 [m/s] */
  inflowSpeedMs: number;
  /** Reference depth H_0 [m] */
  refDepthM: number;
  /** Optional explicit obstacle diameter D [m]; inferred from island bounding box if omitted */
  obstacleDiameterM?: number;
}

export interface IslandForceCoefficients {
  cd: number;
  cl: number;
  fxN: number;
  fyN: number;
  islandCellCount: number;
  estimatedDiameterM: number;
}

/**
 * Integrate hydrostatic pressure and viscous shear forces around interior land island
 * perimeter faces to estimate drag `C_D` and lift `C_L` coefficients.
 */
export function computeIslandForceCoefficients(input: IslandForceInput): IslandForceCoefficients {
  const {
    nx,
    ny,
    dx,
    dy,
    rho0,
    gravity,
    nu,
    hField,
    uField,
    vField,
    staticMask,
    inflowSpeedMs,
    refDepthM,
    obstacleDiameterM,
  } = input;

  let fx = 0;
  let fy = 0;
  let islandCellCount = 0;
  let iyMin = ny;
  let iyMax = -1;

  // Exclude outer border ring so closed basin walls aren't mistaken for an interior island
  for (let j = 1; j < ny - 1; j++) {
    for (let i = 1; i < nx - 1; i++) {
      const idx = j * nx + i;
      if (staticMask[idx] !== 0) continue;

      islandCellCount++;
      if (j < iyMin) iyMin = j;
      if (j > iyMax) iyMax = j;

      // West wet face -> pressure pushes island in +x; viscous shear in +y from v
      const idxW = j * nx + (i - 1);
      if (staticMask[idxW] !== 0) {
        const hw = Math.max(0, hField[idxW] ?? 0);
        fx += 0.5 * rho0 * gravity * hw * hw * dy;
        if (nu > 0) {
          fy += rho0 * nu * hw * ((vField[idxW] ?? 0) / dx) * dy;
        }
      }

      // East wet face -> pressure pushes island in -x; viscous shear in +y from v
      const idxE = j * nx + (i + 1);
      if (staticMask[idxE] !== 0) {
        const he = Math.max(0, hField[idxE] ?? 0);
        fx -= 0.5 * rho0 * gravity * he * he * dy;
        if (nu > 0) {
          fy += rho0 * nu * he * ((vField[idxE] ?? 0) / dx) * dy;
        }
      }

      // South wet face -> pressure pushes island in +y; viscous shear in +x from u
      const idxS = (j - 1) * nx + i;
      if (staticMask[idxS] !== 0) {
        const hs = Math.max(0, hField[idxS] ?? 0);
        fy += 0.5 * rho0 * gravity * hs * hs * dx;
        if (nu > 0) {
          fx += rho0 * nu * hs * ((uField[idxS] ?? 0) / dy) * dx;
        }
      }

      // North wet face -> pressure pushes island in -y; viscous shear in +x from u
      const idxN = (j + 1) * nx + i;
      if (staticMask[idxN] !== 0) {
        const hn = Math.max(0, hField[idxN] ?? 0);
        fy -= 0.5 * rho0 * gravity * hn * hn * dx;
        if (nu > 0) {
          fx += rho0 * nu * hn * ((uField[idxN] ?? 0) / dy) * dx;
        }
      }
    }
  }

  const inferredDiameter = iyMax >= iyMin ? (iyMax - iyMin + 1) * dy : 0;
  const diameter =
    obstacleDiameterM && obstacleDiameterM > 0 ? obstacleDiameterM : inferredDiameter;
  const fRef = 0.5 * rho0 * Math.max(refDepthM, 1e-6) * inflowSpeedMs * inflowSpeedMs * diameter;

  if (islandCellCount === 0 || !(fRef > 1e-12)) {
    return {
      cd: 0,
      cl: 0,
      fxN: fx,
      fyN: fy,
      islandCellCount,
      estimatedDiameterM: diameter,
    };
  }

  return {
    cd: fx / fRef,
    cl: fy / fRef,
    fxN: fx,
    fyN: fy,
    islandCellCount,
    estimatedDiameterM: diameter,
  };
}

export interface HovmollerSnapshot {
  nx: number;
  times: number[];
  rows: Float32Array[];
  minVal: number;
  maxVal: number;
}

/**
 * Fixed-capacity ring buffer storing centerline `(x, t)` Hovmöller transects.
 */
export class HovmollerRingBuffer {
  private readonly maxRows: number;
  private nx = 0;
  private times: number[] = [];
  private rows: Float32Array[] = [];

  constructor(maxRows = 96) {
    this.maxRows = Math.max(4, maxRows);
  }

  push(time: number, field: ArrayLike<number>, nx: number, ny: number, iy: number): void {
    if (nx <= 0 || ny <= 0) return;
    const clampedY = Math.max(0, Math.min(ny - 1, Math.floor(iy)));
    if (this.nx !== nx) {
      this.clear();
      this.nx = nx;
    }

    const row = new Float32Array(nx);
    const offset = clampedY * nx;
    for (let i = 0; i < nx; i++) {
      row[i] = field[offset + i] ?? 0;
    }

    if (this.rows.length >= this.maxRows) {
      this.times.shift();
      this.rows.shift();
    }
    this.times.push(time);
    this.rows.push(row);
  }

  clear(): void {
    this.times = [];
    this.rows = [];
  }

  snapshot(): HovmollerSnapshot {
    let minVal = Number.POSITIVE_INFINITY;
    let maxVal = Number.NEGATIVE_INFINITY;
    for (const row of this.rows) {
      for (let i = 0; i < row.length; i++) {
        const v = row[i];
        if (!Number.isFinite(v)) continue;
        if (v < minVal) minVal = v;
        if (v > maxVal) maxVal = v;
      }
    }
    if (!Number.isFinite(minVal)) minVal = 0;
    if (!Number.isFinite(maxVal)) maxVal = 0;

    return {
      nx: this.nx,
      times: this.times.slice(),
      rows: this.rows.slice(),
      minVal,
      maxVal,
    };
  }
}
