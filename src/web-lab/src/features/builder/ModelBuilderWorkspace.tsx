import { useMemo, useState } from 'react';
import {
  Check,
  Compass,
  Droplets,
  FileSpreadsheet,
  Gauge,
  Layers,
  LayoutGrid,
  Link2,
  Mountain,
  Play,
  Sparkles,
  Waves,
} from 'lucide-react';
import type { LexiconStencilLink, ScenarioConfig } from '../../contracts';
import { labExtensionRegistry } from '../../app/labExtensionRegistry';
import { TwoLayerBuilderKit } from '../baroclinic';
import { ExperimentSheetModal } from '../experiment-sheets';
import { SCENARIO_PRESETS } from './presets';
import { BathymetryKit } from './BathymetryKit';
import { CflGuardBanner } from './CflGuardBanner';
import { CriticalParamsPanel } from './CriticalParamsPanel';
import {
  computeDryWetStats,
  evaluateBathymetry,
  evaluateInitialElevation,
  evaluateInitialTracer,
  evaluateInitialVelocity,
} from './fieldSynthesis';
import { InitialSurfaceKit } from './InitialSurfaceKit';
import {
  InteractiveCanvasSculptor,
  type PreviewLayer,
  type SculptTool,
} from './InteractiveCanvasSculptor';
import { OpenBoundaryKit } from './OpenBoundaryKit';
import { computeStabilityMetrics } from './physics';
import { PhysicsForcingKit } from './PhysicsForcingKit';
import { PresetGallery } from './PresetGallery';
import { WettingDryingKit } from './WettingDryingKit';

export interface ModelBuilderWorkspaceProps {
  scenario: ScenarioConfig;
  onChangeScenario: (next: ScenarioConfig) => void;
  onRunScenario: () => void;
  onOpenLexicon: (entryId: string) => void;
  onOpenStencil: (preset: LexiconStencilLink) => void;
  onOpenAtlas?: () => void;
  onShareScenario?: () => void;
  shareFeedback?: string | null;
  /** Optional initial sub-tab when jumping from Experiment Atlas "Customize in Model Builder". */
  initialTab?: BuilderTab;
}

type BuilderTab = 'presets' | 'bathymetry' | 'surface' | 'physics' | 'obc' | 'wetdry' | 'twolayer';

export function ModelBuilderWorkspace({
  scenario,
  onChangeScenario,
  onRunScenario,
  onOpenLexicon,
  onOpenStencil,
  onOpenAtlas,
  onShareScenario,
  shareFeedback,
  initialTab = 'physics',
}: ModelBuilderWorkspaceProps) {
  const [activeTab, setActiveTab] = useState<BuilderTab>(initialTab);
  const [activeLayer, setActiveLayer] = useState<PreviewLayer>('bathymetry');
  const [activeTool, setActiveTool] = useState<SculptTool>('inspect');
  const [sheetOpen, setSheetOpen] = useState(false);

  const depthField = useMemo(() => evaluateBathymetry(scenario), [scenario]);
  const etaField = useMemo(() => evaluateInitialElevation(scenario, depthField), [scenario, depthField]);
  const velocityField = useMemo(
    () => evaluateInitialVelocity(scenario, etaField, depthField),
    [scenario, etaField, depthField]
  );
  const tracerField = useMemo(() => evaluateInitialTracer(scenario, depthField), [scenario, depthField]);

  const dryWetStats = useMemo(
    () => computeDryWetStats(scenario, depthField, etaField),
    [scenario, depthField, etaField]
  );

  const stabilityMetrics = useMemo(
    () => computeStabilityMetrics(scenario, depthField, etaField),
    [scenario, depthField, etaField]
  );

  const handleResetSculpt = (kind: 'bathymetry' | 'elevation') => {
    if (kind === 'bathymetry') {
      onChangeScenario({
        ...scenario,
        bathymetry: {
          preset: 'flat',
          params: { depth0: scenario.bathymetry.params.depth0 ?? 50 },
          customDepth: undefined,
        },
      });
    } else {
      onChangeScenario({
        ...scenario,
        initialElevation: {
          preset: 'flat',
          params: { eta0: 0 },
          customEta: undefined,
        },
      });
    }
    setActiveTool('inspect');
  };

  const totalPresetsCount =
    SCENARIO_PRESETS.length +
    labExtensionRegistry
      .listPresetPacks()
      .reduce((acc, pack) => acc + pack.presets.length, 0);

  const tabs: Array<{ id: BuilderTab; label: string; icon: React.ReactNode; badge?: string }> = [
    {
      id: 'presets',
      label: 'Presets & I/O',
      icon: <Sparkles className="h-3.5 w-3.5" />,
      badge: String(totalPresetsCount),
    },
    { id: 'bathymetry', label: 'Bathymetry', icon: <Mountain className="h-3.5 w-3.5" /> },
    { id: 'surface', label: 'η₀ / u₀ / Tracer', icon: <Waves className="h-3.5 w-3.5" /> },
    { id: 'physics', label: 'Physics & Wind', icon: <Gauge className="h-3.5 w-3.5" /> },
    { id: 'obc', label: 'Boundaries', icon: <Compass className="h-3.5 w-3.5" /> },
    {
      id: 'wetdry',
      label: 'Wet-Dry',
      icon: <Droplets className="h-3.5 w-3.5" />,
      badge: scenario.wettingDrying.enabled ? 'ON' : undefined,
    },
    {
      id: 'twolayer',
      label: '2-Layer (2.5D)',
      icon: <Layers className="h-3.5 w-3.5" />,
      badge: scenario.twoLayer?.enabled ? 'ON' : undefined,
    },
  ];

  const handleSelectTab = (tab: BuilderTab) => {
    setActiveTab(tab);
    if (tab === 'bathymetry') setActiveLayer('bathymetry');
    else if (tab === 'surface') setActiveLayer('elevation');
    else if (tab === 'wetdry') setActiveLayer('wetdry');
  };

  return (
    <div className="flex h-full flex-col gap-3 p-3 sm:p-4" data-testid="model-builder-workspace">
      {/* Top Bar: Active Scenario Title + Atlas Shortcut + Primary Run CTA */}
      <div className="flex flex-wrap items-center justify-between gap-2 rounded-xl border border-slate-800 bg-slate-900/80 px-3 py-2">
        <div className="flex flex-wrap items-center gap-2.5">
          {onOpenAtlas && (
            <button
              type="button"
              onClick={onOpenAtlas}
              data-testid="builder-open-atlas-btn"
              className="inline-flex items-center gap-1.5 rounded-lg border border-cyan-500/40 bg-cyan-500/10 px-2.5 py-1 text-xs font-semibold text-cyan-200 transition hover:border-cyan-400 hover:bg-cyan-500/20"
            >
              <LayoutGrid className="h-3.5 w-3.5 text-cyan-400" />
              <span>Experiment Atlas</span>
              <span className="rounded bg-slate-950/70 px-1.5 py-0.2 font-mono text-[10px] text-cyan-300">
                {totalPresetsCount}
              </span>
            </button>
          )}
          <div className="hidden h-5 w-px bg-slate-800 sm:block" />
          <div className="flex items-center gap-2">
            <span className="rounded border border-slate-700 bg-slate-950 px-1.5 py-0.5 font-mono text-[10px] text-slate-400">
              {scenario.planetary?.enabled
                ? (scenario.planetary.nz ?? 0) >= 2
                  ? 'Planetary 3D'
                  : 'Planetary'
                : scenario.stage2?.enabled
                  ? '3D CSR'
                  : scenario.twoLayer?.enabled
                    ? '2.5D'
                    : '2D'}
            </span>
            <input
              type="text"
              value={scenario.name}
              onChange={(e) => onChangeScenario({ ...scenario, name: e.target.value })}
              aria-label="Scenario Name"
              className="w-60 rounded border border-transparent bg-transparent px-1.5 py-0.5 text-sm font-semibold text-slate-100 hover:border-slate-700 focus:border-cyan-500 focus:bg-slate-950 focus:outline-none sm:w-80"
            />
          </div>
        </div>

        <div className="flex items-center gap-2">
          <button
            type="button"
            data-testid="builder-setup-sheet-btn"
            onClick={() => setSheetOpen(true)}
            title="Export model-agnostic Experiment Setup Sheet (.md, .html, .tex, PDF)"
            className="inline-flex items-center gap-1.5 rounded-lg border border-cyan-500/40 bg-cyan-950/35 px-2.5 py-1.5 text-xs font-medium text-cyan-200 transition hover:border-cyan-400 hover:bg-cyan-900/50"
          >
            <FileSpreadsheet className="h-3.5 w-3.5 text-cyan-400" />
            <span>Setup Sheet</span>
          </button>
          {onShareScenario && (
            <button
              type="button"
              data-testid="share-scenario-btn"
              data-shel-handle="nav.share"
              onClick={onShareScenario}
              title="Copy a self-contained #scenario=... link for this model"
              className="inline-flex items-center gap-1.5 rounded-lg border border-slate-700 bg-slate-800 px-2.5 py-1.5 text-xs font-medium text-slate-200 transition hover:border-cyan-500/60 hover:bg-slate-700"
            >
              {shareFeedback ? (
                <>
                  <Check className="h-3.5 w-3.5 text-emerald-400" />
                  <span className="text-emerald-300">{shareFeedback}</span>
                </>
              ) : (
                <>
                  <Link2 className="h-3.5 w-3.5 text-cyan-400" />
                  <span>Share</span>
                </>
              )}
            </button>
          )}
          <button
            type="button"
            onClick={onRunScenario}
            data-testid="run-in-laboratory-btn"
            data-shel-handle="builder.launch"
            className={`inline-flex items-center gap-1.5 rounded-lg px-4 py-1.5 text-xs font-bold tracking-wide text-white shadow transition ${
              stabilityMetrics.status === 'danger'
                ? 'bg-rose-600 hover:bg-rose-500'
                : 'bg-cyan-600 hover:bg-cyan-500'
            }`}
            title={
              stabilityMetrics.status === 'danger'
                ? 'Warning: CFL or diffusion number is outside the stable region'
                : 'Launch this ScenarioConfig in the Live Laboratory'
            }
          >
            <Play className="h-3.5 w-3.5 fill-current" />
            Run in Laboratory
          </button>
        </div>
      </div>

      {/* Live Stability Health Strip */}
      <div data-shel-handle="builder.cfl-banner">
        <CflGuardBanner
          metrics={stabilityMetrics}
          dt={scenario.time.dt}
          onApplySafeDt={(safeDt) =>
            onChangeScenario({ ...scenario, time: { ...scenario.time, dt: safeDt } })
          }
          onOpenLexicon={onOpenLexicon}
          compact
        />
      </div>

      {/* Dynamic Critical-Parameter Sliders & Vaschy–Buckingham Dimensionless Strip */}
      <CriticalParamsPanel
        scenario={scenario}
        onChangeScenario={onChangeScenario}
        onOpenLexicon={onOpenLexicon}
      />

      {/* Main 2-Pane Construction Studio */}
      <div className="grid min-h-0 flex-1 grid-cols-1 gap-3 lg:grid-cols-12">
        {/* Left Pane: Tabbed Construction Kit */}
        <div className="flex min-h-0 flex-col rounded-xl border border-slate-800 bg-slate-900/70 lg:col-span-6 xl:col-span-5">
          <div className="flex flex-wrap gap-1 border-b border-slate-800 bg-slate-950/60 p-2">
            {tabs.map((t) => {
              const active = activeTab === t.id;
              const tabDomHandle: Record<BuilderTab, string> = {
                presets: 'builder.presets',
                bathymetry: 'builder.bathymetry',
                surface: 'builder.surface-ic',
                physics: 'builder.physics',
                obc: 'builder.obc-compass',
                wetdry: 'builder.wetdry',
                twolayer: 'builder.two-layer',
              };
              return (
                <button
                  key={t.id}
                  type="button"
                  onClick={() => handleSelectTab(t.id)}
                  data-testid={`builder-tab-${t.id}`}
                  data-shel-handle={tabDomHandle[t.id]}
                  className={`inline-flex items-center gap-1.5 rounded-md px-2.5 py-1.5 text-[11px] font-medium transition ${
                    active
                      ? 'bg-cyan-600 text-white shadow-sm'
                      : 'text-slate-300 hover:bg-slate-800 hover:text-white'
                  }`}
                >
                  {t.icon}
                  <span>{t.label}</span>
                  {t.badge && (
                    <span
                      className={`rounded px-1 py-0.2 font-mono text-[9px] font-bold ${
                        active ? 'bg-cyan-900/60 text-cyan-100' : 'bg-slate-800 text-cyan-300'
                      }`}
                    >
                      {t.badge}
                    </span>
                  )}
                </button>
              );
            })}
          </div>

          <div className="min-h-0 flex-1 overflow-y-auto p-3.5">
            {activeTab === 'presets' && (
              <PresetGallery
                scenario={scenario}
                onSelectScenario={onChangeScenario}
                onOpenAtlas={onOpenAtlas}
                variant="grid"
              />
            )}
            {activeTab === 'bathymetry' && (
              <BathymetryKit
                scenario={scenario}
                stats={dryWetStats}
                activeTool={activeTool}
                onChangeTool={setActiveTool}
                onChangeScenario={onChangeScenario}
                onOpenLexicon={onOpenLexicon}
              />
            )}
            {activeTab === 'surface' && (
              <InitialSurfaceKit
                scenario={scenario}
                activeTool={activeTool}
                onChangeTool={setActiveTool}
                onChangeLayer={setActiveLayer}
                onChangeScenario={onChangeScenario}
                onOpenLexicon={onOpenLexicon}
              />
            )}
            {activeTab === 'physics' && (
              <PhysicsForcingKit
                scenario={scenario}
                metrics={stabilityMetrics}
                onChangeScenario={onChangeScenario}
                onOpenLexicon={onOpenLexicon}
              />
            )}
            {activeTab === 'obc' && (
              <OpenBoundaryKit
                scenario={scenario}
                onChangeScenario={onChangeScenario}
                onOpenLexicon={onOpenLexicon}
                onOpenStencil={onOpenStencil}
              />
            )}
            {activeTab === 'wetdry' && (
              <WettingDryingKit
                scenario={scenario}
                stats={dryWetStats}
                onChangeScenario={onChangeScenario}
                onChangeLayer={setActiveLayer}
                onOpenLexicon={onOpenLexicon}
                onOpenStencil={onOpenStencil}
              />
            )}
            {activeTab === 'twolayer' && (
              <TwoLayerBuilderKit
                scenario={scenario}
                onChangeScenario={onChangeScenario}
              />
            )}
          </div>
        </div>

        {/* Right Pane: Live Interactive 2D Canvas Preview & Sculptor */}
        <div data-shel-handle="builder.sculptor" className="min-h-[420px] lg:col-span-6 xl:col-span-7">
          <InteractiveCanvasSculptor
            scenario={scenario}
            depthField={depthField}
            etaField={etaField}
            velocityField={velocityField}
            tracerField={tracerField}
            activeLayer={activeLayer}
            onChangeLayer={setActiveLayer}
            activeTool={activeTool}
            onChangeTool={setActiveTool}
            onChangeScenario={onChangeScenario}
            onResetSculpt={handleResetSculpt}
          />
        </div>
      </div>
      <ExperimentSheetModal
        open={sheetOpen}
        scenario={scenario}
        onClose={() => setSheetOpen(false)}
      />
    </div>
  );
}

export default ModelBuilderWorkspace;
