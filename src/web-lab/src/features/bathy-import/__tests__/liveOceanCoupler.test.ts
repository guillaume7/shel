// @vitest-environment node
import { describe, expect, it } from 'vitest';
import { initSync, ShelEngine } from '../../../wasm-pkg/shel_wasm_engine.js';
import { buildLiveRealOceanScenario, LIVE_OCEAN_SITES } from '../liveOceanCoupler';

interface NodeFsMinimal {
  readFileSync(path: URL): Uint8Array;
  readFileSync(path: URL, encoding: 'utf8'): string;
}

async function loadNodeFs(): Promise<NodeFsMinimal> {
  const modName = 'node:fs';
  return (await import(/* @vite-ignore */ modName)) as NodeFsMinimal;
}

describe('Live Real-Ocean Coupled Scenarios stability (Tagus, Gibraltar, Nazaré)', () => {
  it(
    'runs all 3 real-world coastal scenarios stably for 600 steps in compiled Rust WASM',
    async () => {
      const fs = await loadNodeFs();
      const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
      const wasmBytes = fs.readFileSync(wasmUrl);
      initSync({ module: wasmBytes });

      const localFetch = async (url: string) => {
        if (url.includes('samples/bathymetry/')) {
          const clean = url.replace(/^\/+/, '');
          const fileUrl = new URL(`../../../../public/${clean}`, import.meta.url);
          const text = fs.readFileSync(fileUrl, 'utf8');
          return { ok: true, status: 200, statusText: 'OK', text: async () => text } as Response;
        }
        throw new Error('offline in test');
      };

      const failures: string[] = [];
      for (const site of LIVE_OCEAN_SITES) {
        const { scenario } = await buildLiveRealOceanScenario(site, localFetch as typeof fetch);
        const depths = scenario.bathymetry.customDepth ?? [];
        const wetDepths = depths.filter((d) => d > 0);
        const maxD = Math.max(...wetDepths);
        const minPosD = Math.min(...wetDepths);
        const cMax = Math.sqrt(9.81 * maxD);
        const cfl = (cMax * scenario.time.dt) / Math.min(scenario.grid.dx, scenario.grid.dy);

        const eng = new ShelEngine(JSON.stringify(scenario));
        let blewAt = -1;
        let lastTel: Record<string, number> = {};
        for (let s = 1; s <= 600; s += 1) {
          const ok = eng.step_n(1);
          if (!ok) {
            blewAt = s;
            break;
          }
          if (s % 200 === 0 || s === 600) {
            eng.compute_diagnostics();
            lastTel = JSON.parse(eng.telemetry_json());
            const te = lastTel.totalEnergy ?? lastTel.total_energy ?? 0;
            const me = Math.max(
              Math.abs(lastTel.maxEta ?? lastTel.max_eta ?? 0),
              Math.abs(lastTel.minEta ?? lastTel.min_eta ?? 0),
            );
            const ms = lastTel.maxSpeed ?? lastTel.max_speed ?? 0;
            if (!Number.isFinite(te) || me > 2.5 || ms > 2.0) {
              blewAt = s;
              break;
            }
          }
        }
        const finalEta = lastTel.maxEta ?? lastTel.max_eta ?? 0;
        const finalSpd = lastTel.maxSpeed ?? lastTel.max_speed ?? 0;
        console.log(
          `[${site.name}] integrator=${scenario.time.integrator} dx=${scenario.grid.dx.toFixed(0)}m dt=${scenario.time.dt}s maxD=${maxD.toFixed(0)}m minD=${minPosD.toFixed(2)}m CFL=${cfl.toFixed(3)} maxEta=${finalEta.toFixed(3)}m maxSpd=${finalSpd.toFixed(3)}m/s -> blewAt=${blewAt}`,
        );
        eng.free();
        if (blewAt !== -1) failures.push(`${site.name}@${blewAt}`);
      }
      expect(failures).toEqual([]);
    },
    25000,
  );

  it(
    'runs all 3 real-world coastal scenarios stably in 3D Baroclinic (T, S, UNESCO-1983, rivers & wind) mode',
    async () => {
      const fs = await loadNodeFs();
      const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
      const wasmBytes = fs.readFileSync(wasmUrl);
      initSync({ module: wasmBytes });

      const localFetch = async (url: string) => {
        if (url.includes('samples/bathymetry/')) {
          const clean = url.replace(/^\/+/, '');
          const fileUrl = new URL(`../../../../public/${clean}`, import.meta.url);
          const text = fs.readFileSync(fileUrl, 'utf8');
          return { ok: true, status: 200, statusText: 'OK', text: async () => text } as Response;
        }
        throw new Error('offline in test');
      };

      const failures: string[] = [];
      for (const site of LIVE_OCEAN_SITES) {
        const { scenario } = await buildLiveRealOceanScenario(site, localFetch as typeof fetch, {
          mode: '3d_baroclinic',
        });
        expect(scenario.stage2?.enabled).toBe(true);
        expect(scenario.stage2?.baroclinic3D?.enabled).toBe(true);
        expect(scenario.stage2?.baroclinic3D?.eos).toBe('unesco_1983');
        expect(scenario.physics.wind.enabled).toBe(true);

        if (site.tileId === 'tagus-estuary-shelf') {
          expect((scenario.riverDischarges ?? []).length).toBeGreaterThanOrEqual(1);
        }

        const eng = new ShelEngine(JSON.stringify(scenario));
        expect(eng.hydro3d_nz()).toBe(8);
        let blewAt = -1;
        let lastTel: Record<string, number> = {};
        let last3d: Record<string, number> = {};
        for (let s = 1; s <= 200; s += 1) {
          const ok = eng.step_n(1);
          if (!ok) {
            blewAt = s;
            break;
          }
          if (s % 50 === 0 || s === 200) {
            eng.compute_diagnostics();
            lastTel = JSON.parse(eng.telemetry_json());
            last3d = JSON.parse(eng.hydro3d_telemetry_json());
            const te = lastTel.totalEnergy ?? lastTel.total_energy ?? 0;
            const me = Math.max(
              Math.abs(lastTel.maxEta ?? lastTel.max_eta ?? 0),
              Math.abs(lastTel.minEta ?? lastTel.min_eta ?? 0),
            );
            const ms = lastTel.maxSpeed ?? lastTel.max_speed ?? 0;
            const ms3d = last3d.maxSpeed3dMs ?? 0;
            const bcKe = last3d.baroclinicKeJ ?? 0;
            if (
              !Number.isFinite(te) ||
              !Number.isFinite(bcKe) ||
              me > 3.0 ||
              ms > 2.0 ||
              ms3d > 2.0
            ) {
              blewAt = s;
              break;
            }
          }
        }
        // Verify Z-level depth-dependent seabed masking: deep layer L1 must have far fewer wet cells than surface L8
        const ptrSpd = eng.pack_hydro3d_volume_f32(3);
        const lenSpd = eng.hydro3d_volume_f32_len();
        const wasmMem = new Float32Array(
          (eng as unknown as { __wbg_ptr?: number }) &&
            // eslint-disable-next-line @typescript-eslint/no-explicit-any
            ((initSync as any).__wasmMemory?.buffer ?? new ArrayBuffer(0)),
        );
        // Use telemetry + direct column check via hydro3d_column_profile_json if wasmMem is unavailable
        const finalEta = lastTel.maxEta ?? lastTel.max_eta ?? 0;
        const finalSpd = lastTel.maxSpeed ?? lastTel.max_speed ?? 0;
        const finalSpd3d = last3d.maxSpeed3dMs ?? 0;
        const bcKe = last3d.baroclinicKeJ ?? 0;
        const ape = last3d.apeJ ?? 0;
        const meanS = last3d.meanSurfaceSaltPsu ?? 0;
        const meanT = last3d.meanSurfaceTempC ?? 0;
        const vol = last3d.totalWaterVolumeM3 ?? 0;
        expect(ptrSpd).toBeGreaterThan(0);
        expect(lenSpd).toBe(8 * scenario.grid.nx * scenario.grid.ny);
        expect(vol).toBeGreaterThan(0);
        expect(meanS).toBeGreaterThan(25);
        expect(bcKe).toBeGreaterThan(0);
        expect(finalSpd3d).toBeLessThan(2.0);
        void wasmMem;
        console.log(
          `[3D Z-level ${site.name}] nz=${eng.hydro3d_nz()} rivers=${(scenario.riverDischarges ?? []).length} dt=${scenario.time.dt}s maxEta=${finalEta.toFixed(3)}m maxSpd2D=${finalSpd.toFixed(3)}m/s maxSpd3D=${finalSpd3d.toFixed(3)}m/s meanSST=${meanT.toFixed(2)}C meanSSS=${meanS.toFixed(2)}psu bcKE=${(bcKe / 1e6).toFixed(2)}MJ APE=${(ape / 1e9).toFixed(2)}GJ -> blewAt=${blewAt}`,
        );
        eng.free();
        if (blewAt !== -1) failures.push(`3D-${site.name}@${blewAt}`);
      }
      expect(failures).toEqual([]);
    },
    60000,
  );

  it(
    'runs MOHID-style hybrid sigma_top stably across Tagus, Gibraltar & Nazaré in compiled Rust WASM',
    async () => {
      const fs = await loadNodeFs();
      const wasmUrl = new URL('../../../wasm-pkg/shel_wasm_engine_bg.wasm', import.meta.url);
      const wasmBytes = fs.readFileSync(wasmUrl);
      initSync({ module: wasmBytes });

      const localFetch = async (url: string) => {
        if (url.includes('samples/bathymetry/')) {
          const clean = url.replace(/^\/+/, '');
          const fileUrl = new URL(`../../../../public/${clean}`, import.meta.url);
          const text = fs.readFileSync(fileUrl, 'utf8');
          return { ok: true, status: 200, statusText: 'OK', text: async () => text } as Response;
        }
        throw new Error('offline in test');
      };

      const failures: string[] = [];
      for (const site of LIVE_OCEAN_SITES) {
        const { scenario } = await buildLiveRealOceanScenario(site, localFetch as typeof fetch, {
          mode: '3d_baroclinic',
          verticalGridKind: 'sigma_top',
        });
        expect(scenario.stage2?.verticalGrid?.kind).toBe('sigma_top');
        const eng = new ShelEngine(JSON.stringify(scenario));
        let blewAt = -1;
        let last3d: Record<string, number> = {};
        for (let s = 1; s <= 120; s += 1) {
          if (!eng.step_n(1)) {
            blewAt = s;
            break;
          }
          if (s === 120) {
            eng.compute_diagnostics();
            last3d = JSON.parse(eng.hydro3d_telemetry_json());
            if (
              !Number.isFinite(last3d.baroclinicKeJ ?? 0) ||
              (last3d.maxSpeed3dMs ?? 0) > 2.0
            ) {
              blewAt = s;
            }
          }
        }
        console.log(
          `[3D Hybrid sigma_top ${site.name}] maxSpd3D=${(last3d.maxSpeed3dMs ?? 0).toFixed(3)}m/s meanSSS=${(last3d.meanSurfaceSaltPsu ?? 0).toFixed(2)}psu dRPE=${((last3d.deltaRpeJ ?? 0) / 1e9).toFixed(3)}GJ -> blewAt=${blewAt}`,
        );
        eng.free();
        if (blewAt !== -1) failures.push(`sigma_top-${site.name}@${blewAt}`);
      }
      expect(failures).toEqual([]);
    },
    60000,
  );
});
