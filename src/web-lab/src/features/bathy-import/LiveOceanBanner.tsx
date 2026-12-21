import { useState } from 'react';
import { Loader2, Radio, Waves, Wind } from 'lucide-react';
import type { ScenarioConfig } from '../../contracts';
import {
  buildLiveRealOceanScenario,
  LIVE_OCEAN_SITES,
  type LiveMarineSnapshot,
  type LiveOceanSite,
} from './liveOceanCoupler';

export function LiveOceanBanner({
  onLaunchScenario,
}: {
  onLaunchScenario: (scenario: ScenarioConfig) => void;
}) {
  const [loadingId, setLoadingId] = useState<string | null>(null);
  const [lastSnap, setLastSnap] = useState<LiveMarineSnapshot | null>(null);
  const [errorMsg, setErrorMsg] = useState<string | null>(null);

  const handleLaunchSite = async (site: LiveOceanSite) => {
    setLoadingId(site.tileId);
    setErrorMsg(null);
    try {
      const { scenario, conditions } = await buildLiveRealOceanScenario(site);
      setLastSnap(conditions);
      onLaunchScenario(scenario);
    } catch (err) {
      setErrorMsg(err instanceof Error ? err.message : String(err));
    } finally {
      setLoadingId(null);
    }
  };

  return (
    <div className="mb-3 flex flex-wrap items-center justify-between gap-2.5 rounded-xl border border-cyan-500/30 bg-gradient-to-r from-cyan-950/40 via-slate-900/90 to-slate-900/90 px-3.5 py-2.5 text-xs">
      <div className="flex items-center gap-2.5">
        <div className="flex h-7 w-7 shrink-0 items-center justify-center rounded-lg bg-cyan-500/20 text-cyan-300 ring-1 ring-cyan-400/40">
          <Radio className="h-4 w-4" />
        </div>
        <div>
          <div className="flex items-center gap-1.5 font-semibold text-cyan-200">
            <span>Simulate Today&apos;s Real Ocean</span>
            <span className="rounded bg-cyan-500/20 px-1.5 py-0.5 font-mono text-[9px] uppercase text-cyan-300">
              Live Open-Meteo + Real Bathymetry
            </span>
          </div>
          <div className="text-[10px] text-slate-400">
            {lastSnap
              ? `Loaded ${lastSnap.siteName} (${lastSnap.source}): Wind ${lastSnap.windSpeedMs} m/s, Hs ${lastSnap.waveHeightM} m, SST ${lastSnap.sstC}°C`
              : '1-click coupled real coastal topography + live 10m wind vector, Coriolis f₀ & M2 tide:'}
            {errorMsg && <span className="ml-2 text-rose-400">{errorMsg}</span>}
          </div>
        </div>
      </div>

      <div className="flex flex-wrap items-center gap-1.5">
        {LIVE_OCEAN_SITES.map((site) => {
          const busy = loadingId === site.tileId;
          return (
            <button
              key={site.tileId}
              type="button"
              disabled={loadingId !== null}
              onClick={() => void handleLaunchSite(site)}
              className="inline-flex items-center gap-1.5 rounded-lg border border-cyan-500/40 bg-slate-950/90 px-2.5 py-1 text-[11px] font-medium text-cyan-100 transition hover:border-cyan-400 hover:bg-cyan-500/20 disabled:opacity-50"
            >
              {busy ? (
                <Loader2 className="h-3 w-3 animate-spin text-cyan-300" />
              ) : (
                <Waves className="h-3 w-3 text-cyan-400" />
              )}
              <span>{site.name}</span>
              <Wind className="h-3 w-3 text-slate-400" />
            </button>
          );
        })}
      </div>
    </div>
  );
}
