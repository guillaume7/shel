import { useMemo } from 'react';
import { AlertTriangle, CheckCircle2, Gauge, HelpCircle, Sparkles, Waves } from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import {
  analyzeScenarioWbbPrognostic,
  buildWbbObcPatch,
  type WbbObcTelemetry,
} from './wbbPrognostic';

export interface WbbObcTunerPanelProps {
  scenario: ScenarioConfig;
  liveWbb?: WbbObcTelemetry | null;
  onChangeScenario: (next: ScenarioConfig) => void;
  onOpenLexicon: (entryId: string) => void;
}

export function WbbObcTunerPanel({
  scenario,
  liveWbb = null,
  onChangeScenario,
  onOpenLexicon,
}: WbbObcTunerPanelProps) {
  const report = useMemo(
    () => analyzeScenarioWbbPrognostic(scenario, liveWbb),
    [scenario, liveWbb],
  );

  const handleApplyRecommendation = () => {
    if (!report.supported) return;
    const nextBc = buildWbbObcPatch(scenario, report);
    onChangeScenario({
      ...scenario,
      boundaryConditions: nextBc,
    });
  };

  // Map optical depth tau_sponge in [0, 3.0] to percentage for the U-curve gauge
  const tauPct = Math.min(100, Math.max(0, (report.currentOpticalDepth / 3.0) * 100));
  const optPct = Math.min(100, Math.max(0, (report.recommendedOpticalDepth / 3.0) * 100));

  return (
    <div
      data-shel-handle="obc.wbb.panel"
      className="space-y-2.5 rounded-lg border border-cyan-500/35 bg-slate-950/80 p-3 text-[11px]"
    >
      {/* Header */}
      <div className="flex flex-wrap items-center justify-between gap-2">
        <div className="flex items-center gap-1.5">
          <Gauge className="h-4 w-4 text-cyan-400" />
          <span className="text-xs font-semibold uppercase tracking-wider text-cyan-200">
            Track 5 WBB OBC Diagnostic &amp; Sponge γ* Tuner
          </span>
        </div>
        <div className="flex items-center gap-1.5">
          <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono text-[10px] text-slate-300">
            {report.mode}
          </span>
          <button
            type="button"
            onClick={() => onOpenLexicon('algo-wbb-sponge-tuner')}
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-cyan-300"
            title="Open Track 5 WBB OBC Diagnostic & Sponge Tuner in Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>
      </div>

      {!report.supported ? (
        <p className="text-slate-400">{report.summary}</p>
      ) : (
        <>
          {/* Status Banner */}
          <div
            data-shel-handle="obc.wbb.diagnose"
            className={`flex items-start gap-2 rounded border p-2 ${
              report.virtualWallWarning
                ? 'border-rose-500/45 bg-rose-950/35 text-rose-200'
                : report.underDampedWarning
                  ? 'border-amber-500/45 bg-amber-950/35 text-amber-200'
                  : 'border-emerald-500/40 bg-emerald-950/25 text-emerald-200'
            }`}
          >
            {report.virtualWallWarning || report.underDampedWarning ? (
              <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0" />
            ) : (
              <CheckCircle2 className="mt-0.5 h-3.5 w-3.5 shrink-0" />
            )}
            <div className="space-y-0.5">
              <div className="font-semibold">{report.summary}</div>
              {report.findings.map((f, idx) => (
                <div key={idx} className="text-[10px] opacity-90">
                  • {f}
                </div>
              ))}
            </div>
          </div>

          {/* Prognostic + Non-Flat / Dry-Wet Scalars Grid */}
          <div className="grid grid-cols-2 gap-1.5 sm:grid-cols-4 font-mono text-[10px]">
            <div className="rounded border border-slate-800 bg-slate-900/70 p-1.5">
              <div className="text-slate-400">c_eff / CFL_OBC</div>
              <div className="text-cyan-300 font-semibold">
                {report.cEffMs.toFixed(1)} m/s · {report.cflObc.toFixed(3)}
              </div>
            </div>
            <div className="rounded border border-slate-800 bg-slate-900/70 p-1.5">
              <div className="text-slate-400">Λ_f (Rotation)</div>
              <div className="text-indigo-300 font-semibold">
                {report.lambdaF.toFixed(2)}
                {report.rossbyRadiusKm !== null ? ` (R_d ${report.rossbyRadiusKm.toFixed(0)} km)` : ''}
              </div>
            </div>
            <div className="rounded border border-slate-800 bg-slate-900/70 p-1.5">
              <div className="text-slate-400">Topo α_topo / Wet</div>
              <div className="text-amber-300 font-semibold">
                {report.alphaTopo.toFixed(2)} · {(report.openWetFraction * 100).toFixed(0)}%
              </div>
            </div>
            <div
              data-shel-handle="obc.wbb.gamma"
              className="rounded border border-emerald-500/35 bg-emerald-950/20 p-1.5"
            >
              <div className="text-slate-400">Optimal γ* (W={report.recommendedSpongeWidth})</div>
              <div className="text-emerald-300 font-bold">
                γ* = {report.recommendedSpongeGamma.toFixed(4)}
              </div>
            </div>
          </div>

          {/* Sponge Optical Depth U-Curve Gauge */}
          <div className="space-y-1">
            <div className="flex items-center justify-between text-[10px] text-slate-400">
              <span className="flex items-center gap-1">
                <Waves className="h-3 w-3 text-cyan-400" />
                Sponge Optical Depth τ = γ·W / CFL_OBC
              </span>
              <span className="font-mono text-slate-200">
                Current: <strong>{report.currentOpticalDepth.toFixed(2)}</strong> · Target τ*:{' '}
                <strong className="text-emerald-300">{report.recommendedOpticalDepth.toFixed(2)}</strong>
              </span>
            </div>
            <div className="relative h-2.5 w-full overflow-hidden rounded-full bg-slate-800">
              {/* Optimal green band tau in [0.25, 0.85] -> [8.3%, 28.3%] */}
              <div
                className="absolute top-0 bottom-0 bg-emerald-500/35"
                style={{ left: '8.3%', width: '20%' }}
                title="Optimal impedance-matched zone (0.25 <= tau <= 0.85)"
              />
              {/* Virtual-wall danger zone tau > 2.0 -> [66.7%, 100%] */}
              <div
                className="absolute top-0 bottom-0 bg-rose-500/35"
                style={{ left: '66.7%', width: '33.3%' }}
                title="Virtual-wall reflection zone (tau > 2.0)"
              />
              {/* Optimal marker */}
              <div
                className="absolute top-0 bottom-0 w-0.5 bg-emerald-300"
                style={{ left: `${optPct}%` }}
              />
              {/* Current marker */}
              <div
                className="absolute top-0 bottom-0 w-1.5 -translate-x-1/2 rounded-full bg-cyan-300 shadow"
                style={{ left: `${tauPct}%` }}
              />
            </div>
            <div className="flex justify-between font-mono text-[9px] text-slate-500">
              <span>0 (Under-damped)</span>
              <span className="text-emerald-400">Optimal (0.25–0.85)</span>
              <span className="text-rose-400">Virtual Wall (&gt; 2.0)</span>
            </div>
          </div>

          {/* Live WASM WBB Closure & Bathymetric Collar Diagnostics (when available) */}
          {liveWbb && (
            <div className="grid grid-cols-3 gap-1.5 border-t border-slate-800 pt-2 font-mono text-[10px]">
              <div className="rounded bg-slate-900/60 p-1.5">
                <div className="text-slate-400">WBB Closure</div>
                <div className="text-emerald-300">{liveWbb.wbbRelClosure.toExponential(1)}</div>
              </div>
              <div className="rounded bg-slate-900/60 p-1.5">
                <div className="text-slate-400">R_26^topo / S_26</div>
                <div className="text-cyan-300">
                  {(liveWbb.collarR26Topo ?? liveWbb.collarR26).toFixed(3)} /{' '}
                  {(liveWbb.shoalingFactor26 ?? 1).toFixed(2)}
                </div>
              </div>
              <div className="rounded bg-slate-900/60 p-1.5">
                <div className="text-slate-400">B_OBC / B_coast</div>
                <div className="text-amber-300">
                  {liveWbb.bOuter.toExponential(1)} / {(liveWbb.bCoast ?? 0).toExponential(1)}
                </div>
              </div>
            </div>
          )}

          {/* 1-Click Apply Button */}
          {report.openSides.length > 0 && (
            <div className="flex items-center justify-end pt-0.5">
              <button
                type="button"
                data-shel-handle="obc.wbb.apply"
                onClick={handleApplyRecommendation}
                className="inline-flex items-center gap-1.5 rounded-md border border-cyan-500/60 bg-cyan-500/20 px-3 py-1.5 text-[11px] font-semibold text-cyan-100 transition hover:bg-cyan-500/30"
              >
                <Sparkles className="h-3.5 w-3.5 text-cyan-300" />
                Apply WBB Optimal OBC &amp; Sponge γ* ({report.recommendedSpongeGamma.toFixed(4)})
              </button>
            </div>
          )}
        </>
      )}
    </div>
  );
}
