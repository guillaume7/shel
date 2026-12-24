import { describe, expect, it } from 'vitest';
import {
  buildTwinDiffMetadataJson,
  buildTwinDiffPaperCsv,
  buildWebGpuBenchmarkCsv,
} from '../paperExport';
import { BUILT_IN_DUEL_PRESETS } from '../../twin-diff/duelPresets';

describe('Phase 3 Publication CSV & JSON Exporters (paperExport.ts)', () => {
  it('builds valid Twin-Diff CSV including 3D baroclinic ΔRPE, APE, M_num & step timings', () => {
    const csv = buildTwinDiffPaperCsv([
      {
        step: 10,
        time: 50,
        teA: 1000,
        teB: 995,
        keA: 200,
        keB: 198,
        peA: 800,
        peB: 797,
        enstrophyA: 1e-4,
        enstrophyB: 1e-4,
        l2Abs: 0.012,
        l2Rel: 0.004,
        lInf: 0.05,
        signedBias: 0.001,
        apeA: 1.5e9,
        apeB: 1.49e9,
        deltaRpeA: 1.0e7,
        deltaRpeB: 9.3e5,
        mNumA: 2.0e4,
        mNumB: 1.86e3,
        bcKeA: 4.2e6,
        bcKeB: 4.3e6,
        stepMsA: 4.5,
        stepMsB: 5.1,
      },
    ]);
    const lines = csv.trim().split('\n');
    expect(lines).toHaveLength(2);
    expect(lines[0]).toContain('delta_rpe_a_j,delta_rpe_b_j,m_num_a_w,m_num_b_w');
    expect(lines[1]).toContain('10,50,0.012');
    expect(lines[1]).toContain('4.5,5.1');
  });

  it('builds reproducible Twin-Diff JSON metadata with both scenarios', () => {
    const duel = BUILT_IN_DUEL_PRESETS[6]; // 3D f32 vs f64
    const jsonStr = buildTwinDiffMetadataJson(duel, 'salt_surf_3d', null, 12);
    const parsed = JSON.parse(jsonStr);
    expect(parsed.schema).toBe('shel-paper-export/v1');
    expect(parsed.duel.id).toBe(duel.id);
    expect(parsed.samplesRecorded).toBe(12);
    expect(parsed.scenarioA.id).toBe(duel.scenarioA.id);
    expect(parsed.scenarioB.id).toBe(duel.scenarioB.id);
  });

  it('builds valid CPU vs WebGPU benchmark CSV', () => {
    const csv = buildWebGpuBenchmarkCsv([
      {
        timestampIso: '2026-12-24T00:00:00Z',
        gridN: 256,
        cells: 65536,
        stepsCompleted: 200,
        backendB: 'webgpu',
        wasmStepsPerSec: 120.5,
        gpuStepsPerSec: 1850.25,
        wasmMcellsPerSec: 7.897,
        gpuMcellsPerSec: 121.258,
        speedupX: 15.355,
        l2EtaDiff: 1.42e-6,
        userAgent: 'Chrome/130',
      },
    ]);
    const lines = csv.trim().split('\n');
    expect(lines).toHaveLength(2);
    expect(lines[0]).toContain('speedup_x,l2_eta_diff');
    expect(lines[1]).toContain('256,65536,200,webgpu');
  });
});
