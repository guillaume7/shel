/**
 * Ring-buffer telemetry history store, frame replay buffer, and 1D cross-section transect sampler.
 * Pure TypeScript (zero DOM/WebGL dependencies) so it can be thoroughly unit-tested in isolation.
 */

import type { FieldKey, FrameEvent, MooringProbeSpec } from '../../contracts';

export const PROBE_COLORS = [
  '#22d3ee', // cyan
  '#f472b6', // pink
  '#facc15', // amber
  '#4ade80', // emerald
  '#a78bfa', // violet
  '#fb923c', // orange
  '#38bdf8', // sky
  '#f87171', // rose
];

export interface ProbeHistorySeries {
  eta: Array<number | null>;
  speed: Array<number | null>;
  u: Array<number | null>;
  v: Array<number | null>;
  tracer: Array<number | null>;
  h: Array<number | null>;
  pv: Array<number | null>;
}

export class TelemetryHistoryBuffer {
  readonly maxPoints: number;

  time: number[] = [];
  step: number[] = [];
  kineticEnergy: number[] = [];
  potentialEnergy: number[] = [];
  totalEnergy: number[] = [];
  relativeEnergyDrift: number[] = [];
  volume: number[] = [];
  totalVolume: number[] = [];
  tracerMass: number[] = [];
  wetPercent: number[] = [];
  enstrophy: number[] = [];
  sqStrain: number[] = [];
  okuboWeiss: number[] = [];
  maxAbsEta: number[] = [];
  maxSpeed: number[] = [];
  cfl: number[] = [];
  // Wave 8 v3.2: 3D Baroclinic Energetics (APE, RPE, ΔRPE, M_num, KE_3D, analytical Bessel targets)
  ape3d: number[] = [];
  rpeAnom3d: number[] = [];
  deltaRpe3d: number[] = [];
  ke3dTotal: number[] = [];
  ke3dBaroclinic: number[] = [];
  ke3dBarotropic: number[] = [];
  rpeMixingRateW: number[] = [];
  apeInfTarget3d: Array<number | null> = [];
  keInfTarget3d: Array<number | null> = [];

  probes: Record<string, ProbeHistorySeries> = {};

  private initialTotalEnergy: number | null = null;

  constructor(maxPoints = 1500) {
    this.maxPoints = Math.max(8, maxPoints);
  }

  get length(): number {
    return this.time.length;
  }

  reset(): void {
    this.time = [];
    this.step = [];
    this.kineticEnergy = [];
    this.potentialEnergy = [];
    this.totalEnergy = [];
    this.relativeEnergyDrift = [];
    this.volume = [];
    this.totalVolume = [];
    this.tracerMass = [];
    this.wetPercent = [];
    this.enstrophy = [];
    this.sqStrain = [];
    this.okuboWeiss = [];
    this.maxAbsEta = [];
    this.maxSpeed = [];
    this.cfl = [];
    this.ape3d = [];
    this.rpeAnom3d = [];
    this.deltaRpe3d = [];
    this.ke3dTotal = [];
    this.ke3dBaroclinic = [];
    this.ke3dBarotropic = [];
    this.rpeMixingRateW = [];
    this.apeInfTarget3d = [];
    this.keInfTarget3d = [];
    this.probes = {};
    this.initialTotalEnergy = null;
  }

  /**
   * Ensure a probe ID has aligned history arrays padded with `null` for earlier frames.
   */
  ensureProbeSeries(probeId: string): ProbeHistorySeries {
    let series = this.probes[probeId];
    if (!series) {
      const len = this.time.length;
      series = {
        eta: new Array<number | null>(len).fill(null),
        speed: new Array<number | null>(len).fill(null),
        u: new Array<number | null>(len).fill(null),
        v: new Array<number | null>(len).fill(null),
        tracer: new Array<number | null>(len).fill(null),
        h: new Array<number | null>(len).fill(null),
        pv: new Array<number | null>(len).fill(null),
      };
      this.probes[probeId] = series;
    }
    return series;
  }

  removeProbeSeries(probeId: string): void {
    delete this.probes[probeId];
  }

  push(frame: FrameEvent): void {
    const tel = frame.telemetry;
    // Avoid duplicate consecutive entries for identical step + time (e.g. pause/re-emit)
    const lastIdx = this.time.length - 1;
    if (lastIdx >= 0 && this.step[lastIdx] === frame.step && this.time[lastIdx] === frame.time) {
      this.overwriteLast(frame);
      return;
    }

    if (this.initialTotalEnergy === null && Number.isFinite(tel.totalEnergy)) {
      this.initialTotalEnergy = tel.totalEnergy;
    }
    const e0 = this.initialTotalEnergy ?? 0;
    const relDrift =
      Math.abs(e0) > 1e-12 ? ((tel.totalEnergy - e0) / Math.abs(e0)) * 100 : 0;

    this.time.push(frame.time);
    this.step.push(frame.step);
    this.kineticEnergy.push(tel.kineticEnergy);
    this.potentialEnergy.push(tel.potentialEnergy);
    this.totalEnergy.push(tel.totalEnergy);
    this.relativeEnergyDrift.push(relDrift);
    this.volume.push(tel.volume);
    this.totalVolume.push(tel.totalVolume);
    this.tracerMass.push(tel.tracerMass);
    this.wetPercent.push(tel.wetCellFraction * 100);
    this.enstrophy.push(tel.enstrophy);
    this.sqStrain.push(tel.sqStrain);
    this.okuboWeiss.push(tel.okuboWeiss);
    this.maxAbsEta.push(Math.max(Math.abs(tel.maxEta), Math.abs(tel.minEta)));
    this.maxSpeed.push(tel.maxSpeed);
    this.cfl.push(frame.cfl);

    const h3 = frame.hydro3dTelemetry;
    this.ape3d.push(h3 ? h3.apeJ : 0);
    this.rpeAnom3d.push(h3 ? h3.rpeAnomJ : 0);
    this.deltaRpe3d.push(h3 ? h3.deltaRpeJ : 0);
    this.ke3dBaroclinic.push(h3 ? h3.baroclinicKeJ : 0);
    this.ke3dBarotropic.push(h3 ? h3.barotropicKeJ : 0);
    this.ke3dTotal.push(h3 ? h3.baroclinicKeJ + h3.barotropicKeJ : 0);
    this.rpeMixingRateW.push(h3 ? h3.rpeMixingRateW : 0);
    this.apeInfTarget3d.push(h3?.analyticalCylinder ? h3.analyticalCylinder.apeInfJ : null);
    this.keInfTarget3d.push(h3?.analyticalCylinder ? h3.analyticalCylinder.keInfJ : null);

    // Ensure every probe present in frame.probeSamples is tracked
    const existingLenBeforePush = this.time.length - 1;
    for (const probeId of Object.keys(frame.probeSamples)) {
      if (!this.probes[probeId]) {
        this.probes[probeId] = {
          eta: new Array<number | null>(existingLenBeforePush).fill(null),
          speed: new Array<number | null>(existingLenBeforePush).fill(null),
          u: new Array<number | null>(existingLenBeforePush).fill(null),
          v: new Array<number | null>(existingLenBeforePush).fill(null),
          tracer: new Array<number | null>(existingLenBeforePush).fill(null),
          h: new Array<number | null>(existingLenBeforePush).fill(null),
          pv: new Array<number | null>(existingLenBeforePush).fill(null),
        };
      }
    }

    for (const [probeId, series] of Object.entries(this.probes)) {
      const sample = frame.probeSamples[probeId];
      if (sample && sample.wet) {
        series.eta.push(sample.eta);
        series.speed.push(sample.speed);
        series.u.push(sample.u);
        series.v.push(sample.v);
        series.tracer.push(sample.tracer);
        series.h.push(sample.h);
        series.pv.push(sample.pv);
      } else if (sample && !sample.wet) {
        // Still record 0/null appropriately: eta = null when dry so gauge shows dry gap
        series.eta.push(null);
        series.speed.push(0);
        series.u.push(0);
        series.v.push(0);
        series.tracer.push(0);
        series.h.push(sample.h);
        series.pv.push(0);
      } else {
        series.eta.push(null);
        series.speed.push(null);
        series.u.push(null);
        series.v.push(null);
        series.tracer.push(null);
        series.h.push(null);
        series.pv.push(null);
      }
    }

    // Window trim when exceeding maxPoints
    if (this.time.length > this.maxPoints) {
      const drop = this.time.length - this.maxPoints;
      this.time.splice(0, drop);
      this.step.splice(0, drop);
      this.kineticEnergy.splice(0, drop);
      this.potentialEnergy.splice(0, drop);
      this.totalEnergy.splice(0, drop);
      this.relativeEnergyDrift.splice(0, drop);
      this.volume.splice(0, drop);
      this.totalVolume.splice(0, drop);
      this.tracerMass.splice(0, drop);
      this.wetPercent.splice(0, drop);
      this.enstrophy.splice(0, drop);
      this.sqStrain.splice(0, drop);
      this.okuboWeiss.splice(0, drop);
      this.maxAbsEta.splice(0, drop);
      this.maxSpeed.splice(0, drop);
      this.cfl.splice(0, drop);
      this.ape3d.splice(0, drop);
      this.rpeAnom3d.splice(0, drop);
      this.deltaRpe3d.splice(0, drop);
      this.ke3dTotal.splice(0, drop);
      this.ke3dBaroclinic.splice(0, drop);
      this.ke3dBarotropic.splice(0, drop);
      this.rpeMixingRateW.splice(0, drop);
      this.apeInfTarget3d.splice(0, drop);
      this.keInfTarget3d.splice(0, drop);
      for (const series of Object.values(this.probes)) {
        series.eta.splice(0, drop);
        series.speed.splice(0, drop);
        series.u.splice(0, drop);
        series.v.splice(0, drop);
        series.tracer.splice(0, drop);
        series.h.splice(0, drop);
        series.pv.splice(0, drop);
      }
    }
  }

  private overwriteLast(frame: FrameEvent): void {
    const idx = this.time.length - 1;
    if (idx < 0) return;
    for (const [probeId, sample] of Object.entries(frame.probeSamples)) {
      const series = this.ensureProbeSeries(probeId);
      series.eta[idx] = sample.wet ? sample.eta : null;
      series.speed[idx] = sample.wet ? sample.speed : 0;
      series.u[idx] = sample.wet ? sample.u : 0;
      series.v[idx] = sample.wet ? sample.v : 0;
      series.tracer[idx] = sample.wet ? sample.tracer : 0;
      series.h[idx] = sample.h;
      series.pv[idx] = sample.wet ? sample.pv : 0;
    }
  }
}

/**
 * Fixed-capacity ring buffer of recent full FrameEvent snapshots for timeline scrubbing replay.
 */
export class FrameReplayBuffer {
  readonly capacity: number;
  private frames: FrameEvent[] = [];

  constructor(capacity = 120) {
    this.capacity = Math.max(2, capacity);
  }

  get length(): number {
    return this.frames.length;
  }

  reset(): void {
    this.frames = [];
  }

  push(frame: FrameEvent): void {
    const last = this.frames[this.frames.length - 1];
    if (last && last.step === frame.step && last.time === frame.time) {
      this.frames[this.frames.length - 1] = frame;
      return;
    }
    this.frames.push(frame);
    if (this.frames.length > this.capacity) {
      this.frames.shift();
    }
  }

  get(index: number): FrameEvent | null {
    if (index < 0 || index >= this.frames.length) return null;
    return this.frames[index];
  }

  latest(): FrameEvent | null {
    return this.frames.length > 0 ? this.frames[this.frames.length - 1] : null;
  }
}

export interface TransectEndpoints {
  x0: number; // grid cell coordinate in [0, nx - 1]
  y0: number; // grid cell coordinate in [0, ny - 1]
  x1: number;
  y1: number;
}

export interface TransectSamplePoint {
  /** Cumulative physical distance from start point (meters) */
  s: number;
  /** Normalized parameter along segment in [0, 1] */
  frac: number;
  ix: number;
  iy: number;
  /** Resting bathymetric depth d (>0 underwater, <0 land) */
  d: number;
  /** Seabed elevation z_bed = -d */
  zBed: number;
  /** Free surface elevation η */
  eta: number;
  /** Total water depth H = max(0, d + η) when wet */
  H: number;
  wet: boolean;
  /** Sampled value of active scalar field */
  scalar: number;
}

export interface TransectResult {
  points: TransectSamplePoint[];
  totalLengthMeters: number;
  minZ: number;
  maxZ: number;
  minEta: number;
  maxEta: number;
}

export function bilinearSample(
  field: ArrayLike<number>,
  nx: number,
  ny: number,
  x: number,
  y: number,
): number {
  const cx = Math.max(0, Math.min(nx - 1, x));
  const cy = Math.max(0, Math.min(ny - 1, y));
  const i0 = Math.floor(cx);
  const j0 = Math.floor(cy);
  const i1 = Math.min(nx - 1, i0 + 1);
  const j1 = Math.min(ny - 1, j0 + 1);
  const tx = cx - i0;
  const ty = cy - j0;

  const v00 = field[j0 * nx + i0];
  const v10 = field[j0 * nx + i1];
  const v01 = field[j1 * nx + i0];
  const v11 = field[j1 * nx + i1];

  const v0 = v00 * (1 - tx) + v10 * tx;
  const v1 = v01 * (1 - tx) + v11 * tx;
  return v0 * (1 - ty) + v1 * ty;
}

/**
 * Sample a 1D cross-section transect across bathymetry, free surface η, wet mask, and optional scalar field.
 */
export function sampleTransect1D(params: {
  nx: number;
  ny: number;
  dx: number;
  dy: number;
  bathymetry: ArrayLike<number>;
  eta?: ArrayLike<number> | null;
  wetMask?: ArrayLike<number> | null;
  scalarField?: ArrayLike<number> | null;
  endpoints: TransectEndpoints;
  numSamples?: number;
}): TransectResult {
  const {
    nx,
    ny,
    dx,
    dy,
    bathymetry,
    eta = null,
    wetMask = null,
    scalarField = null,
    endpoints,
    numSamples = 96,
  } = params;

  const count = Math.max(2, Math.round(numSamples));
  const dxPhys = (endpoints.x1 - endpoints.x0) * dx;
  const dyPhys = (endpoints.y1 - endpoints.y0) * dy;
  const totalLengthMeters = Math.hypot(dxPhys, dyPhys);

  const points: TransectSamplePoint[] = [];
  let minZ = Infinity;
  let maxZ = -Infinity;
  let minEta = Infinity;
  let maxEta = -Infinity;

  for (let k = 0; k < count; k++) {
    const frac = k / (count - 1);
    const ix = endpoints.x0 + (endpoints.x1 - endpoints.x0) * frac;
    const iy = endpoints.y0 + (endpoints.y1 - endpoints.y0) * frac;

    const d = bilinearSample(bathymetry, nx, ny, ix, iy);
    const zBed = -d;

    const nearI = Math.max(0, Math.min(nx - 1, Math.round(ix)));
    const nearJ = Math.max(0, Math.min(ny - 1, Math.round(iy)));
    const nearIdx = nearJ * nx + nearI;
    const wet = wetMask ? wetMask[nearIdx] >= 0.5 : d > 0;

    const etaVal = eta && wet ? bilinearSample(eta, nx, ny, ix, iy) : 0;
    const H = wet ? Math.max(0, d + etaVal) : 0;
    const scalar = scalarField ? bilinearSample(scalarField, nx, ny, ix, iy) : etaVal;

    const waterZ = wet ? etaVal : zBed;
    if (zBed < minZ) minZ = zBed;
    if (zBed > maxZ) maxZ = zBed;
    if (waterZ < minZ) minZ = waterZ;
    if (waterZ > maxZ) maxZ = waterZ;
    if (wet) {
      if (etaVal < minEta) minEta = etaVal;
      if (etaVal > maxEta) maxEta = etaVal;
    }

    points.push({
      s: frac * totalLengthMeters,
      frac,
      ix,
      iy,
      d,
      zBed,
      eta: etaVal,
      H,
      wet,
      scalar,
    });
  }

  if (!Number.isFinite(minZ)) {
    minZ = -10;
    maxZ = 1;
  }
  if (!Number.isFinite(minEta)) {
    minEta = -0.5;
    maxEta = 0.5;
  }

  return { points, totalLengthMeters, minZ, maxZ, minEta, maxEta };
}

export function createNextProbe(
  existing: MooringProbeSpec[],
  ix: number,
  iy: number,
): MooringProbeSpec {
  const usedNums = new Set(
    existing
      .map((p) => {
        const m = /^P(\d+)$/.exec(p.label);
        return m ? Number(m[1]) : 0;
      })
      .filter((n) => n > 0),
  );
  let nextNum = 1;
  while (usedNums.has(nextNum)) nextNum++;
  return {
    id: `probe-${nextNum}-${Date.now().toString(36)}`,
    label: `P${nextNum}`,
    ix,
    iy,
    color: PROBE_COLORS[(nextNum - 1) % PROBE_COLORS.length],
  };
}

export function computeRequiredActiveFields(
  map2DField: FieldKey,
  surface3DField: FieldKey,
  showQuivers: boolean,
  showStreamlines: boolean,
): FieldKey[] {
  const set = new Set<FieldKey>([
    'eta',
    'wet_mask',
    'd',
    'speed',
    'tracer',
    map2DField,
    surface3DField,
  ]);
  if (showQuivers || showStreamlines) {
    set.add('u_t');
    set.add('v_t');
    set.add('speed');
  }
  return Array.from(set);
}
