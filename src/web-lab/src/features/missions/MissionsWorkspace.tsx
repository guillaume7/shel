import { useEffect, useState } from 'react';
import {
  Award,
  BookOpen,
  CheckCircle2,
  Circle,
  Play,
  RotateCcw,
  Sparkles,
  Target,
} from 'lucide-react';
import { useLabStore, type LabTab } from '../../state/labStore';
import { labExtensionRegistry } from '../../app/labExtensionRegistry';
import { SCENARIO_PRESETS } from '../builder/presets';
import {
  loadMissionProgress,
  resetMissionProgress,
  subscribeMissionProgress,
  type MissionCompletionRecord,
  type MissionId,
} from './missionBridge';

export interface GuidedMissionSpec {
  id: MissionId;
  order: number;
  title: string;
  difficulty: 'Beginner' | 'Intermediate' | 'Advanced';
  domain: string;
  goal: string;
  steps: string[];
  verifyHint: string;
  lexiconId: string;
  launchAction:
    | { kind: 'preset'; presetId: string }
    | { kind: 'tab'; tab: LabTab; daSubMode?: 'enkf' | 'adjoint' | 'fourdvar' | 'planetary_enkf' };
}

export const GUIDED_MISSIONS: GuidedMissionSpec[] = [
  {
    id: 'mission-flather-obc',
    order: 1,
    title: 'Tame the Open Boundary (Flather Radiation)',
    difficulty: 'Beginner',
    domain: '2D Shallow Water & OBCs',
    goal: 'Let a gravity wave exit an open basin cleanly without bouncing back into the domain.',
    steps: [
      'Launch the calibrated IC-B / Multi-Open-Boundary preset in Live Lab.',
      'Press Play and observe the outward circular gravity wave crossing the Flather boundaries.',
      'Watch Total Energy (TE) drop smoothly as ~2/3 of the wave energy radiates away cleanly.',
    ],
    verifyHint: 'Auto-completes in Live Lab when an open-boundary run advances past 40 steps with Flather active.',
    lexiconId: 'obc-flather',
    launchAction: { kind: 'preset', presetId: 'ic-b-gaussian-wave' },
  },
  {
    id: 'mission-snowball-hysteresis',
    order: 2,
    title: 'Trigger Snowball Earth Ice–Albedo Hysteresis',
    difficulty: 'Intermediate',
    domain: 'Planetary Climate GCM',
    goal: 'Push Earth past its Budyko–Sellers radiative tipping point into a frozen Snowball state.',
    steps: [
      'Launch the Snowball Earth Hysteresis 3D cubed-sphere climate preset.',
      'Press Play and drag the live Solar Constant slider S/S₀ down below 0.90.',
      'Watch white sea ice advance to the equator (>65% global ice), then raise S/S₀ back to 1.00 — notice it stays frozen!',
    ],
    verifyHint: 'Auto-completes when Snowball Earth reaches >65% global sea-ice coverage.',
    lexiconId: 'climate-snowball-earth',
    launchAction: { kind: 'preset', presetId: 'planetary-snowball-earth' },
  },
  {
    id: 'mission-enkf-osse',
    order: 3,
    title: 'EnKF OSSE Mastery & Cross-Variate Velocity Recovery',
    difficulty: 'Beginner',
    domain: 'Inverse GFD (EnKF)',
    goal: 'Slash sea-surface height RMSE by >60% using sparse buoys/satellite while reconstructing unobserved currents.',
    steps: [
      'Open Tools → DA / Adjoint → 1. EnKF Buoy & Satellite OSSE.',
      'Click Run EnKF (or click the analysis map to drop extra yellow mooring buoys).',
      'Watch EnKF RMSE drop >60% below Free-Run RMSE AND Unobs u RMSE fall without any current meters!',
    ],
    verifyHint: 'Auto-completes in DA / Adjoint when EnKF achieves ≥60% η error reduction after ≥3 cycles.',
    lexiconId: 'algo-enkf-assimilation',
    launchAction: { kind: 'tab', tab: 'assimilation', daSubMode: 'enkf' },
  },
  {
    id: 'mission-adjoint-leak',
    order: 4,
    title: 'Pinpoint the Hidden Pollutant Leak (Exact Discrete Adjoint)',
    difficulty: 'Intermediate',
    domain: 'Inverse GFD (Adjoint Mᵀ)',
    goal: 'Run the exact backward advection–diffusion adjoint from a downstream sensor to locate the upstream leak.',
    steps: [
      'Open Tools → DA / Adjoint → 2. Exact Discrete Adjoint & Source Inversion.',
      'Keep Pollutant Source Inversion active and verify the live dot-product error ⟨Mδx,y⟩ = ⟨δx,Mᵀy⟩ is < 10⁻¹².',
      'Click the forward plume map to move the sensor and watch the backward sensitivity peak track the hidden leak!',
    ],
    verifyHint: 'Auto-completes when Pollutant Source Inversion verifies dot-product error < 1e-12.',
    lexiconId: 'algo-discrete-adjoint',
    launchAction: { kind: 'tab', tab: 'assimilation', daSubMode: 'adjoint' },
  },
  {
    id: 'mission-4dvar-reconstruct',
    order: 5,
    title: '4D-Var Variational Initial-State Reconstruction',
    difficulty: 'Advanced',
    domain: 'Inverse GFD (4D-Var)',
    goal: 'Use B-preconditioned Conjugate Gradient + exact discrete SWE adjoint to reconstruct a hidden coastal dipole.',
    steps: [
      'Open Tools → DA / Adjoint → 3. 4D-Var Variational Inversion.',
      'Click Run +10 CG Iters and watch the cost function J(η₀) plummet by >90%.',
      'Compare the hidden Truth η₀ against the 4D-Var Reconstructed η₀ as the dipole emerges from 16 sparse buoys!',
    ],
    verifyHint: 'Auto-completes when 4D-Var cuts cost J by ≥90% and initial-state RMSE by ≥45%.',
    lexiconId: 'algo-discrete-adjoint',
    launchAction: { kind: 'tab', tab: 'assimilation', daSubMode: 'fourdvar' },
  },
  {
    id: 'mission-planetary-enkf',
    order: 6,
    title: 'Global Satellite Altimetry EnKF on the Rotating Sphere',
    difficulty: 'Advanced',
    domain: 'Planetary Data Assimilation',
    goal: 'Assimilate a dual-plane polar-orbiting SWOT/Sentinel-6 swath using great-circle geodesic Gaspari–Cohn localization.',
    steps: [
      'Open Tools → DA / Adjoint → 4. Planetary Globe EnKF.',
      'Click Run Global EnKF and drag the orthographic 3D globes to inspect the sweeping polar orbital tracks.',
      'Achieve >50% global RMSE reduction across the rotating Rossby–Haurwitz wave field.',
    ],
    verifyHint: 'Auto-completes when Planetary Globe EnKF cuts global RMSE by ≥50%.',
    lexiconId: 'algo-enkf-assimilation',
    launchAction: { kind: 'tab', tab: 'assimilation', daSubMode: 'planetary_enkf' },
  },
];

export function MissionsWorkspace() {
  const { setTab, launchScenarioInLab, openLexiconDrawer } = useLabStore();
  const [progress, setProgress] = useState<Record<string, MissionCompletionRecord>>(() =>
    loadMissionProgress(),
  );

  useEffect(() => {
    return subscribeMissionProgress(setProgress);
  }, []);

  const completedCount = GUIDED_MISSIONS.filter((m) => Boolean(progress[m.id])).length;
  const pct = Math.round((completedCount / GUIDED_MISSIONS.length) * 100);

  const handleLaunch = (m: GuidedMissionSpec) => {
    const action = m.launchAction;
    if (action.kind === 'tab') {
      if (action.daSubMode && typeof window !== 'undefined') {
        window.sessionStorage.setItem('shel-da-initial-submode', action.daSubMode);
      }
      setTab(action.tab);
      return;
    }
    const allPresets = [
      ...SCENARIO_PRESETS.map((p) => p.create()),
      ...labExtensionRegistry.listPresetPacks().flatMap((p) => p.presets),
    ];
    const found = allPresets.find((p) => p.id === action.presetId);
    if (found) {
      launchScenarioInLab(found);
    } else {
      setTab('atlas');
    }
  };

  return (
    <div className="flex h-full flex-col gap-4 overflow-y-auto bg-slate-950 p-4 text-xs text-slate-200">
      {/* Header Banner */}
      <div className="flex flex-wrap items-center justify-between gap-3 rounded-xl border border-slate-800 bg-slate-900/90 px-4 py-3">
        <div className="flex items-center gap-3">
          <div className="flex h-9 w-9 items-center justify-center rounded-lg bg-amber-500/20 text-amber-300 ring-1 ring-amber-400/40">
            <Award className="h-5 w-5" />
          </div>
          <div>
            <h2 className="text-sm font-bold text-slate-100">
              Interactive Guided GFD Lab Missions
            </h2>
            <p className="text-[11px] text-slate-400">
              Hands-on scientific challenges with live auto-verified physics &amp; data-assimilation objectives.
            </p>
          </div>
        </div>

        <div className="flex items-center gap-3">
          <div className="flex items-center gap-2 rounded-lg border border-slate-700 bg-slate-950 px-3 py-1.5">
            <Sparkles className="h-3.5 w-3.5 text-emerald-400" />
            <span className="font-mono font-semibold text-emerald-300">
              {completedCount} / {GUIDED_MISSIONS.length} Completed ({pct}%)
            </span>
          </div>
          {completedCount > 0 && (
            <button
              type="button"
              onClick={() => resetMissionProgress()}
              className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-[11px] text-slate-300 hover:bg-slate-700"
              title="Reset mission progress"
            >
              <RotateCcw className="h-3.5 w-3.5" /> Reset
            </button>
          )}
        </div>
      </div>

      {/* Progress Bar */}
      <div className="h-2 w-full overflow-hidden rounded-full bg-slate-900 ring-1 ring-slate-800">
        <div
          className="h-full bg-gradient-to-r from-cyan-400 via-emerald-400 to-amber-400 transition-all duration-500"
          style={{ width: `${pct}%` }}
        />
      </div>

      {/* Mission Grid */}
      <div className="grid grid-cols-1 gap-3 lg:grid-cols-2">
        {GUIDED_MISSIONS.map((m) => {
          const rec = progress[m.id];
          const done = Boolean(rec);
          const diffClass =
            m.difficulty === 'Beginner'
              ? 'border-emerald-500/40 bg-emerald-500/15 text-emerald-300'
              : m.difficulty === 'Intermediate'
                ? 'border-sky-500/40 bg-sky-500/15 text-sky-300'
                : 'border-amber-500/40 bg-amber-500/15 text-amber-300';
          return (
            <div
              key={m.id}
              data-testid={`mission-card-${m.id}`}
              className={`flex flex-col justify-between gap-3 rounded-xl border p-3.5 transition ${
                done
                  ? 'border-emerald-500/50 bg-emerald-950/20'
                  : 'border-slate-800 bg-slate-900/75 hover:border-slate-700'
              }`}
            >
              <div className="flex flex-col gap-2">
                <div className="flex items-start justify-between gap-2">
                  <div className="flex items-center gap-2">
                    {done ? (
                      <CheckCircle2 className="h-4 w-4 shrink-0 text-emerald-400" />
                    ) : (
                      <Circle className="h-4 w-4 shrink-0 text-slate-500" />
                    )}
                    <span className="font-semibold text-slate-100">
                      Mission {m.order}: {m.title}
                    </span>
                  </div>
                  <span className={`shrink-0 rounded border px-1.5 py-0.5 text-[10px] font-semibold ${diffClass}`}>
                    {m.difficulty}
                  </span>
                </div>

                <div className="flex items-center gap-1.5 text-[10px] text-cyan-300">
                  <Target className="h-3 w-3" />
                  <span>{m.domain}</span>
                </div>

                <p className="text-[11px] leading-relaxed text-slate-300">{m.goal}</p>

                <ol className="list-decimal space-y-1 pl-4 text-[11px] text-slate-400">
                  {m.steps.map((s) => (
                    <li key={s}>{s}</li>
                  ))}
                </ol>
              </div>

              <div className="flex flex-col gap-2 border-t border-slate-800/80 pt-2.5">
                {done ? (
                  <div className="rounded-md border border-emerald-500/40 bg-emerald-500/10 px-2.5 py-1 font-mono text-[10px] text-emerald-300">
                    ✓ Achieved: {rec.metricSummary}
                  </div>
                ) : (
                  <div className="text-[10px] text-slate-500">{m.verifyHint}</div>
                )}

                <div className="flex items-center justify-between gap-2">
                  <button
                    type="button"
                    onClick={() => openLexiconDrawer(m.lexiconId)}
                    className="inline-flex items-center gap-1 rounded-lg border border-slate-700 bg-slate-950 px-2.5 py-1 text-[11px] text-slate-300 hover:border-cyan-500/50 hover:text-cyan-200"
                  >
                    <BookOpen className="h-3.5 w-3.5" /> Theory (KaTeX)
                  </button>
                  <button
                    type="button"
                    onClick={() => handleLaunch(m)}
                    className="inline-flex items-center gap-1.5 rounded-lg bg-cyan-500 px-3 py-1 text-[11px] font-semibold text-slate-950 hover:bg-cyan-400"
                  >
                    <Play className="h-3.5 w-3.5" /> {done ? 'Replay Mission' : 'Launch Mission'}
                  </button>
                </div>
              </div>
            </div>
          );
        })}
      </div>
    </div>
  );
}
