/**
 * Analytic synthetic SimWorkerClient used during Wave 1 development & testing
 * (Streams 2 & 3) before Stream 5 wires the live Rust WASM Web Worker.
 */

import type {
  FieldKey,
  MooringProbeSpec,
  ProbeSample,
  ScalarTelemetry,
  ScenarioConfig,
  SimWorkerClient,
  WorkerEvent,
} from '../contracts';

export class MockSimWorkerClient implements SimWorkerClient {
  readonly backendName = 'mock' as const;

  private scenario: ScenarioConfig | null = null;
  private listeners = new Set<(event: WorkerEvent) => void>();
  private probes: MooringProbeSpec[] = [];
  private activeFields: FieldKey[] = ['eta', 'u_t', 'v_t', 'speed', 'tracer', 'wet_mask'];
  private timer: ReturnType<typeof setInterval> | null = null;
  private stepCount = 0;
  private bathymetry = new Float32Array(0);
  private staticMask = new Uint8Array(0);

  init(scenario: ScenarioConfig): void {
    this.pause();
    this.scenario = scenario;
    this.stepCount = 0;
    const { nx, ny, dx, dy } = scenario.grid;
    const nt = nx * ny;
    this.bathymetry = new Float32Array(nt);
    this.staticMask = new Uint8Array(nt);
    const depth0 = scenario.bathymetry.params.depth0 ?? 100;
    const amp = scenario.bathymetry.params.amp ?? 40;
    const sigma = scenario.bathymetry.params.sigma ?? Math.min(nx * dx, ny * dy) * 0.18;
    const cx = (nx - 1) * 0.5 * dx;
    const cy = (ny - 1) * 0.5 * dy;

    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        let d = depth0;
        if (scenario.bathymetry.customDepth && scenario.bathymetry.customDepth.length === nt) {
          d = scenario.bathymetry.customDepth[idx];
        } else if (scenario.bathymetry.preset === 'seamount' || scenario.bathymetry.preset === 'bump') {
          const rx = i * dx - cx;
          const ry = j * dy - cy;
          d = depth0 - amp * Math.exp(-(rx * rx + ry * ry) / (2 * sigma * sigma));
        } else if (scenario.bathymetry.preset === 'sloping_beach') {
          d = depth0 * (1 - i / Math.max(1, nx - 1)) - 2.0;
        } else if (scenario.bathymetry.preset === 'island') {
          const rx = i * dx - cx;
          const ry = j * dy - cy;
          const r = Math.hypot(rx, ry);
          d = r < sigma * 0.65 ? -10 : depth0;
        }
        this.bathymetry[idx] = d;
        this.staticMask[idx] = d > 0 ? 1 : 0;
      }
    }

    this.emit({
      type: 'READY',
      nx,
      ny,
      dx,
      dy,
      bathymetry: new Float32Array(this.bathymetry),
      staticMask: new Uint8Array(this.staticMask),
    });
    this.emitFrame(0);
    this.emit({ type: 'STATUS', state: 'paused' });
  }

  play(stepsPerFrame: number, targetFps: number, activeFields: FieldKey[]): void {
    this.activeFields = activeFields;
    if (this.timer) clearInterval(this.timer);
    this.emit({ type: 'STATUS', state: 'running' });
    const intervalMs = Math.max(16, Math.round(1000 / Math.max(1, targetFps)));
    this.timer = setInterval(() => {
      this.stepCount += Math.max(1, stepsPerFrame);
      this.emitFrame(0.8);
    }, intervalMs);
  }

  pause(): void {
    if (this.timer) {
      clearInterval(this.timer);
      this.timer = null;
    }
    this.emit({ type: 'STATUS', state: 'paused' });
  }

  step(count: number, activeFields: FieldKey[]): void {
    this.activeFields = activeFields;
    this.stepCount += Math.max(1, count);
    this.emitFrame(0.5);
  }

  setActiveFields(activeFields: FieldKey[]): void {
    this.activeFields = activeFields;
  }

  setProbes(probes: MooringProbeSpec[]): void {
    this.probes = probes;
  }

  exportSnapshot(): void {
    if (!this.scenario) return;
    const frame = this.computeFrame(0.2);
    const fieldsJson: Partial<Record<FieldKey, number[]>> = {};
    for (const [k, v] of Object.entries(frame.fields)) {
      if (v) fieldsJson[k as FieldKey] = Array.from(v);
    }
    this.emit({
      type: 'SNAPSHOT',
      snapshot: {
        scenario: this.scenario,
        step: frame.step,
        time: frame.time,
        telemetry: frame.telemetry,
        fields: fieldsJson,
      },
    });
  }

  subscribe(listener: (event: WorkerEvent) => void): () => void {
    this.listeners.add(listener);
    return () => this.listeners.delete(listener);
  }

  dispose(): void {
    this.pause();
    this.listeners.clear();
  }

  private emit(event: WorkerEvent): void {
    for (const listener of this.listeners) {
      listener(event);
    }
  }

  private emitFrame(stepMs: number): void {
    if (!this.scenario) return;
    this.emit(this.computeFrame(stepMs));
  }

  private computeFrame(stepMs: number) {
    const sc = this.scenario!;
    const { nx, ny, dx, dy } = sc.grid;
    const nt = nx * ny;
    const t = this.stepCount * sc.time.dt;
    const g = sc.physics.gravity;
    const rho0 = sc.physics.rho0;
    const dA = dx * dy;
    const cx = (nx - 1) * 0.5 * dx;
    const cy = (ny - 1) * 0.5 * dy;
    const L = Math.min(nx * dx, ny * dy);
    const cWave = Math.sqrt(g * Math.max(5, sc.bathymetry.params.depth0 ?? 100));
    const amp0 = sc.initialElevation.params.amp ?? 0.5;
    const sigma = sc.initialElevation.params.sigma ?? L * 0.12;
    const hDry = sc.wettingDrying.enabled ? sc.wettingDrying.hDry : 0;

    const eta = new Float32Array(nt);
    const H = new Float32Array(nt);
    const u = new Float32Array(nt);
    const v = new Float32Array(nt);
    const speed = new Float32Array(nt);
    const curl = new Float32Array(nt);
    const div = new Float32Array(nt);
    const pv = new Float32Array(nt);
    const tracer = new Float32Array(nt);
    const wetMask = new Float32Array(nt);

    let vol = 0;
    let totalVol = 0;
    let ke = 0;
    let pe = 0;
    let enst = 0;
    let maxEta = -Infinity;
    let minEta = Infinity;
    let maxSpeed = 0;
    let wetCount = 0;
    let trMass = 0;

    const rFront = cWave * t * 0.25;
    const damp = Math.exp(-t / Math.max(1000, sc.time.numSteps * sc.time.dt * 0.9));
    const f0 = sc.physics.coriolis.enabled ? sc.physics.coriolis.f0 : 0;

    for (let j = 0; j < ny; j++) {
      for (let i = 0; i < nx; i++) {
        const idx = j * nx + i;
        const rx = i * dx - cx;
        const ry = j * dy - cy;
        const r = Math.hypot(rx, ry) + 1e-9;
        const d = this.bathymetry[idx];
        const wave =
          amp0 *
          damp *
          (0.65 * Math.exp(-((r - rFront) ** 2) / (2 * sigma * sigma)) * Math.cos(r / sigma) +
            0.35 * Math.exp(-(r * r) / (2 * sigma * sigma)));
        const hVal = d + wave;
        const wet = sc.wettingDrying.enabled ? hVal > hDry : d > 0;
        wetMask[idx] = wet ? 1 : 0;
        eta[idx] = wet ? wave : 0;
        H[idx] = wet ? Math.max(hVal, sc.wettingDrying.hMin) : 0;

        const swirl = wet ? (amp0 * 0.4 * Math.exp(-(r * r) / (2 * sigma * sigma * 1.4))) : 0;
        const ux = (-ry / r) * swirl + (rx / r) * wave * 0.15;
        const vy = (rx / r) * swirl + (ry / r) * wave * 0.15;
        u[idx] = ux;
        v[idx] = vy;
        const spd = Math.hypot(ux, vy);
        speed[idx] = spd;
        curl[idx] = wet ? (2 * swirl) / sigma : 0;
        div[idx] = wet ? (wave * 0.1) / sigma : 0;
        pv[idx] = wet && H[idx] > 1e-3 ? (curl[idx] + f0) / H[idx] : 0;

        const ang = t * 1.5e-4;
        const tx = rx * Math.cos(ang) - ry * Math.sin(ang) - L * 0.1;
        const ty = rx * Math.sin(ang) + ry * Math.cos(ang);
        const trVal = sc.tracer.enabled && wet ? Math.exp(-(tx * tx + ty * ty) / (2 * (sigma * 1.1) ** 2)) : 0;
        tracer[idx] = trVal;

        if (wet) {
          wetCount++;
          vol += eta[idx] * dA;
          totalVol += H[idx] * dA;
          ke += 0.5 * rho0 * dA * spd * spd * H[idx];
          pe += 0.5 * rho0 * g * dA * eta[idx] * eta[idx];
          enst += 0.5 * curl[idx] * curl[idx] * dA;
          trMass += trVal * dA;
          if (eta[idx] > maxEta) maxEta = eta[idx];
          if (eta[idx] < minEta) minEta = eta[idx];
          if (spd > maxSpeed) maxSpeed = spd;
        }
      }
    }

    const cfl = (cWave * sc.time.dt) / Math.min(dx, dy);
    const telemetry: ScalarTelemetry = {
      step: this.stepCount,
      time: t,
      volume: vol,
      totalVolume: totalVol,
      kineticEnergy: ke,
      potentialEnergy: pe,
      totalEnergy: ke + pe,
      enstrophy: enst,
      sqStrain: enst * 0.35,
      okuboWeiss: enst * -0.65,
      momentumU: 0,
      momentumV: 0,
      maxEta: Number.isFinite(maxEta) ? maxEta : 0,
      minEta: Number.isFinite(minEta) ? minEta : 0,
      maxSpeed,
      cfl,
      wetCellFraction: wetCount / Math.max(1, nt),
      tracerMass: trMass,
    };

    const allFields: Partial<Record<FieldKey, Float32Array>> = {
      eta,
      H,
      d: new Float32Array(this.bathymetry),
      u_t: u,
      v_t: v,
      speed,
      curl_t: curl,
      divergence_t: div,
      strechrate_t: div,
      shearrate_t: curl,
      okubo_weiss: curl,
      pv_t: pv,
      tracer,
      wet_mask: wetMask,
    };

    const fields: Partial<Record<FieldKey, Float32Array>> = {};
    for (const k of this.activeFields) {
      if (allFields[k]) {
        fields[k] = allFields[k];
      }
    }

    const probeSamples: Record<string, ProbeSample> = {};
    for (const p of this.probes) {
      const ix = Math.max(0, Math.min(nx - 1, p.ix));
      const iy = Math.max(0, Math.min(ny - 1, p.iy));
      const idx = iy * nx + ix;
      probeSamples[p.id] = {
        time: t,
        eta: eta[idx],
        h: H[idx],
        u: u[idx],
        v: v[idx],
        speed: speed[idx],
        pv: pv[idx],
        tracer: tracer[idx],
        wet: wetMask[idx] > 0.5,
      };
    }

    return {
      type: 'FRAME' as const,
      step: this.stepCount,
      time: t,
      cfl,
      unstable: false,
      telemetry,
      fields,
      probeSamples,
      stepMs,
    };
  }
}
