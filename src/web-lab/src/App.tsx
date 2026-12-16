import { lazy, Suspense, useEffect, useState } from 'react';
import {
  Activity,
  AlertTriangle,
  BookOpen,
  Check,
  Compass,
  Cpu,
  HelpCircle,
  Info,
  LayoutGrid,
  Link2,
  Sliders,
  Sparkles,
  Wrench,
  X,
} from 'lucide-react';
import { SpotlightOverlay } from './features/ai-handles';
import { ExperimentAtlasWorkspace } from './features/atlas';
import { ModelBuilderWorkspace } from './features/builder';
import { TelemetryLabWorkspace } from './features/telemetry';
import { StencilLabWorkspace } from './features/stencil-lab';
import { LexiconDrawer, LexiconWorkspace } from './features/lexicon';
import { SHEL_BUILD_INFO } from './app/buildInfo';
import { CreditsModal } from './app/CreditsModal';
import { labExtensionRegistry } from './app/labExtensionRegistry';
import { registerWave3Extensions } from './app/registerExtensions';
import { useShelAiIntegration } from './app/useShelAiIntegration';
import { LabProvider, useLabStore, type LabTab } from './state/labStore';

registerWave3Extensions();
import {
  isAnalyticsConfigured,
  isAnalyticsOptedOut,
  setAnalyticsOptOut,
  trackLabFeatureUsed,
} from './telemetry/analytics';

const AiAssistantLazyHost = lazy(() => import('./app/AiAssistantLazyHost'));

const WORKSPACE_TABS: Array<{ id: LabTab; label: string; shortLabel: string; icon: React.ReactNode }> = [
  {
    id: 'atlas',
    label: '0. Experiment Atlas',
    shortLabel: '0. Atlas',
    icon: <LayoutGrid className="h-3.5 w-3.5" />,
  },
  {
    id: 'builder',
    label: '1. Model Builder',
    shortLabel: '1. Builder',
    icon: <Sliders className="h-3.5 w-3.5" />,
  },
  {
    id: 'telemetry',
    label: '2. Live Lab & Telemetry',
    shortLabel: '2. Live Lab',
    icon: <Activity className="h-3.5 w-3.5" />,
  },
  {
    id: 'stencil',
    label: '3. C-Grid Stencil Lab',
    shortLabel: '3. Stencils',
    icon: <Compass className="h-3.5 w-3.5" />,
  },
  {
    id: 'lexicon',
    label: '4. Lexicon',
    shortLabel: '4. Lexicon',
    icon: <BookOpen className="h-3.5 w-3.5" />,
  },
];

const DEFAULT_LEXICON_BY_TAB: Record<LabTab, string> = {
  atlas: 'eq-continuity',
  builder: 'eq-continuity',
  telemetry: 'var-cfl',
  stencil: 'algo-cgrid',
  lexicon: 'eq-continuity',
  'twin-diff': 'algo-cgrid',
  'dispersion-lab': 'var-cfl',
};

function LabShell() {
  const {
    tab,
    setTab,
    scenario,
    setScenario,
    engineBackend,
    setEngineBackend,
    workerClient,
    workerStatus,
    workerStatusMessage,
    dismissStatusBanner,
    drawerLexiconId,
    lexiconSelectedId,
    openLexiconDrawer,
    closeLexiconDrawer,
    stencilPreset,
    openStencilLab,
    runScenarioInLab,
    launchScenarioInLab,
    applyMethodAndRun,
    returnToBuilderAndFixDt,
    shareScenarioUrl,
  } = useLabStore();

  const [shareFeedback, setShareFeedback] = useState<string | null>(null);
  const [aiDrawerOpen, setAiDrawerOpen] = useState<boolean>(false);
  const [creditsOpen, setCreditsOpen] = useState<boolean>(false);
  const { bridge, brainStore, telemetryControllerRef } = useShelAiIntegration();
  const analyticsConfigured = isAnalyticsConfigured();
  const [analyticsOptOut, setAnalyticsOptOutState] = useState<boolean>(() => isAnalyticsOptedOut());

  const handleToggleAiDrawer = (next?: boolean) => {
    setAiDrawerOpen((prev) => {
      const target = typeof next === 'boolean' ? next : !prev;
      if (target && !prev) {
        trackLabFeatureUsed('ai_assistant_opened');
      }
      return target;
    });
  };

  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') {
        e.preventDefault();
        handleToggleAiDrawer();
      }
    };
    window.addEventListener('keydown', onKeyDown);
    return () => window.removeEventListener('keydown', onKeyDown);
  }, []);

  const handleToggleAnalytics = () => {
    const next = !analyticsOptOut;
    setAnalyticsOptOut(next);
    setAnalyticsOptOutState(next);
  };

  const handleShare = async () => {
    const res = await shareScenarioUrl();
    setShareFeedback(
      res.copied
        ? res.strippedCustomArrays
          ? 'Link copied (preset params)'
          : 'URL copied!'
        : 'Hash updated',
    );
    window.setTimeout(() => setShareFeedback(null), 2600);
  };

  const showAlertBanner = workerStatus === 'unstable' || workerStatus === 'error';

  return (
    <div className="flex h-screen flex-col bg-slate-950 text-slate-100">
      {/* Top Application Header */}
      <header className="flex flex-wrap items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/95 px-4 py-2">
        <div className="flex items-center gap-2.5">
          <span className="rounded bg-cyan-500/20 px-2 py-0.5 font-mono text-xs font-bold text-cyan-300 ring-1 ring-cyan-500/40">
            SHEL WASM
          </span>
          <h1 className="hidden text-sm font-semibold tracking-wide text-slate-100 sm:block">
            Shallow-Water Numerical Laboratory
          </h1>
          <button
            type="button"
            data-testid="open-credits-btn"
            onClick={() => setCreditsOpen(true)}
            title={`SHEL WASM v${SHEL_BUILD_INFO.version} (build ${SHEL_BUILD_INFO.gitSha}) — Credits, Product Owner & Citations`}
            className="inline-flex items-center gap-1 rounded border border-slate-700/80 bg-slate-950/80 px-2 py-0.5 font-mono text-[10px] text-slate-300 transition hover:border-cyan-500/50 hover:text-cyan-200"
          >
            <Info className="h-3 w-3 text-cyan-400" />
            <span>v{SHEL_BUILD_INFO.version}</span>
            <span className="hidden lg:inline text-slate-500">· Credits</span>
          </button>
        </div>

        {/* Workspace Navigation Tabs */}
        <nav className="flex flex-wrap items-center gap-1" aria-label="Laboratory workspaces">
          {WORKSPACE_TABS.map((t) => (
            <button
              key={t.id}
              type="button"
              data-testid={`nav-tab-${t.id}`}
              data-shel-handle={`nav.tab.${t.id}`}
              onClick={() => setTab(t.id)}
              className={`inline-flex items-center gap-1.5 rounded-md px-3 py-1.5 text-xs font-medium transition ${
                tab === t.id
                  ? 'bg-cyan-600 text-white shadow'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              {t.icon}
              <span className="hidden md:inline">{t.label}</span>
              <span className="md:hidden">{t.shortLabel}</span>
            </button>
          ))}
          {labExtensionRegistry.listWorkspaceTabs().map((ext, idx) => (
            <button
              key={ext.id}
              type="button"
              data-testid={`nav-tab-${ext.id}`}
              data-shel-handle={ext.domHandle}
              onClick={() => setTab(ext.id as LabTab)}
              className={`inline-flex items-center gap-1.5 rounded-md px-3 py-1.5 text-xs font-medium transition ${
                tab === ext.id
                  ? 'bg-cyan-600 text-white shadow'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              <span>
                {5 + idx}. {ext.label}
              </span>
              {ext.badge && (
                <span className="rounded bg-slate-950/60 px-1 py-0.5 font-mono text-[9px] text-cyan-200">
                  {ext.badge}
                </span>
              )}
            </button>
          ))}
        </nav>

        {/* Right Utility Controls: Engine Backend Toggle, URL Share, Quick Lexicon */}
        <div className="flex items-center gap-2">
          {/* Live WASM vs Mock Toggle */}
          <div
            className="flex items-center overflow-hidden rounded-md border border-slate-700 bg-slate-950 text-[11px]"
            role="group"
            aria-label="Simulation engine backend"
          >
            <span className="flex items-center px-1.5 text-slate-500" title="Simulation Engine">
              <Cpu className="h-3.5 w-3.5" />
            </span>
            <button
              type="button"
              data-testid="engine-toggle-wasm"
              onClick={() => setEngineBackend('wasm')}
              className={`px-2 py-1 font-mono font-semibold transition ${
                engineBackend === 'wasm'
                  ? 'bg-emerald-600 text-white'
                  : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
              }`}
              title="Run calibrated Rust WebAssembly engine in dedicated Web Worker"
            >
              WASM
            </button>
            <button
              type="button"
              data-testid="engine-toggle-mock"
              onClick={() => setEngineBackend('mock')}
              className={`px-2 py-1 font-mono font-semibold transition ${
                engineBackend === 'mock'
                  ? 'bg-indigo-600 text-white'
                  : 'text-slate-400 hover:bg-slate-800 hover:text-slate-200'
              }`}
              title="Run synthetic analytic mock worker (fallback/preview)"
            >
              Mock
            </button>
          </div>

          {/* Share Scenario URL Hash */}
          <button
            type="button"
            data-testid="share-scenario-btn"
            data-shel-handle="nav.share"
            onClick={handleShare}
            title="Encode current ScenarioConfig into #scenario=... URL hash and copy link"
            className="inline-flex items-center gap-1.5 rounded-md border border-slate-700 bg-slate-800 px-2.5 py-1 text-xs font-medium text-slate-200 transition hover:border-cyan-500/60 hover:bg-slate-700"
          >
            {shareFeedback ? (
              <>
                <Check className="h-3.5 w-3.5 text-emerald-400" />
                <span className="text-emerald-300">{shareFeedback}</span>
              </>
            ) : (
              <>
                <Link2 className="h-3.5 w-3.5 text-cyan-400" />
                <span className="hidden sm:inline">Share</span>
              </>
            )}
          </button>

          {/* Built-in BYOK AI Lab Tutor + Second Brain Drawer Toggle */}
          <button
            type="button"
            data-testid="ai-assistant-toggle-btn"
            data-shel-handle="nav.ai-assistant"
            onClick={() => handleToggleAiDrawer()}
            title="Open BYOK AI Lab Tutor, Site Tutorials & Persistent Second Brain (Ctrl/Cmd+K)"
            className={`inline-flex items-center gap-1.5 rounded-md border px-2.5 py-1 text-xs font-semibold transition ${
              aiDrawerOpen
                ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200 shadow-sm'
                : 'border-cyan-500/40 bg-slate-800 text-cyan-200 hover:border-cyan-400 hover:bg-slate-700'
            }`}
          >
            <Sparkles className="h-3.5 w-3.5 text-cyan-400" />
            <span className="hidden sm:inline">AI Tutor</span>
          </button>

          {/* Optional Privacy-First PostHog Opt-Out Toggle (visible only when VITE_POSTHOG_KEY is set) */}
          {analyticsConfigured && (
            <button
              type="button"
              data-testid="analytics-opt-out-btn"
              onClick={handleToggleAnalytics}
              title={
                analyticsOptOut
                  ? 'Anonymous usage telemetry is paused — click to re-enable'
                  : 'Anonymous PostHog use-case telemetry active (zero PII) — click to opt out'
              }
              className={`rounded-md border px-2 py-1 font-mono text-[10px] font-medium transition ${
                analyticsOptOut
                  ? 'border-slate-700 bg-slate-900 text-slate-500 hover:text-slate-300'
                  : 'border-cyan-500/30 bg-cyan-950/40 text-cyan-300 hover:border-cyan-400/60'
              }`}
            >
              {analyticsOptOut ? 'Telemetry: Off' : 'Telemetry: On'}
            </button>
          )}

          {/* Contextual Quick Reference Drawer Trigger */}
          <button
            type="button"
            data-testid="global-lexicon-help-btn"
            onClick={() => openLexiconDrawer(DEFAULT_LEXICON_BY_TAB[tab])}
            title="Open GFD & Numerics Quick Reference Drawer"
            className="inline-flex items-center justify-center rounded-md border border-slate-700 bg-slate-800 p-1.5 text-amber-300 transition hover:border-amber-400/60 hover:bg-slate-700"
            aria-label="Open Quick Reference Lexicon"
          >
            <HelpCircle className="h-3.5 w-3.5" />
          </button>
        </div>
      </header>

      {/* Numerical Instability / Worker Error Recovery Banner */}
      {showAlertBanner && (
        <div
          role="alert"
          data-testid="instability-banner"
          className="flex flex-wrap items-center justify-between gap-2 border-b border-rose-500/50 bg-rose-950/85 px-4 py-2 text-xs text-rose-100"
        >
          <div className="flex items-center gap-2">
            <AlertTriangle className="h-4 w-4 shrink-0 text-rose-400" />
            <span>
              <strong className="font-semibold text-rose-200">
                {workerStatus === 'unstable' ? 'Numerical Instability:' : 'Engine Error:'}
              </strong>{' '}
              {workerStatusMessage ??
                'Simulation encountered NaN/Inf values or a CFL stability violation.'}
            </span>
          </div>
          <div className="flex items-center gap-2">
            <button
              type="button"
              data-testid="fix-dt-return-btn"
              onClick={returnToBuilderAndFixDt}
              className="inline-flex items-center gap-1.5 rounded-md bg-rose-500 px-3 py-1 font-semibold text-slate-950 shadow transition hover:bg-rose-400"
            >
              <Wrench className="h-3.5 w-3.5" />
              Return to Builder &amp; Fix Δt
            </button>
            {workerStatus === 'error' && engineBackend === 'wasm' && (
              <button
                type="button"
                onClick={() => setEngineBackend('mock')}
                className="rounded-md border border-rose-400/50 bg-rose-900/60 px-2.5 py-1 font-medium text-rose-100 hover:bg-rose-800/80"
              >
                Switch to Mock
              </button>
            )}
            <button
              type="button"
              onClick={dismissStatusBanner}
              aria-label="Dismiss banner"
              className="rounded p-1 text-rose-300 hover:bg-rose-900 hover:text-white"
            >
              <X className="h-3.5 w-3.5" />
            </button>
          </div>
        </div>
      )}

      {/* Active Workspace Viewport */}
      <main className="min-h-0 flex-1 overflow-auto">
        {tab === 'atlas' && (
          <ExperimentAtlasWorkspace
            activeScenarioId={scenario.id}
            onLaunchLive={launchScenarioInLab}
            onCustomizeInBuilder={(next) => {
              setScenario(next);
              setTab('builder');
            }}
          />
        )}
        {tab === 'builder' && (
          <ModelBuilderWorkspace
            scenario={scenario}
            onChangeScenario={setScenario}
            onRunScenario={runScenarioInLab}
            onOpenLexicon={openLexiconDrawer}
            onOpenStencil={openStencilLab}
            onOpenAtlas={() => setTab('atlas')}
          />
        )}
        {tab === 'telemetry' && (
          <TelemetryLabWorkspace
            scenario={scenario}
            workerClient={workerClient}
            onOpenLexicon={openLexiconDrawer}
            onEditScenario={() => setTab('builder')}
            externalControllerRef={telemetryControllerRef}
          />
        )}
        {tab === 'stencil' && (
          <StencilLabWorkspace
            scenario={scenario}
            initialPreset={stencilPreset}
            onOpenLexicon={openLexiconDrawer}
            onApplyMethodToScenario={applyMethodAndRun}
          />
        )}
        {tab === 'lexicon' && (
          <LexiconWorkspace selectedId={lexiconSelectedId} onOpenStencil={openStencilLab} />
        )}
        {labExtensionRegistry.listWorkspaceTabs().map((ext) => {
          if (tab !== ext.id) return null;
          const ExtComponent = ext.component;
          return <ExtComponent key={ext.id} />;
        })}
      </main>

      {/* Slide-Over Contextual Reference Drawer */}
      <LexiconDrawer
        entryId={drawerLexiconId}
        onClose={closeLexiconDrawer}
        onOpenStencil={openStencilLab}
      />

      {/* AI Visual Spotlight Overlay (driven by window.__SHEL_LAB__ & guided tours) */}
      <SpotlightOverlay bridge={bridge} />

      {/* Credits, Build Version & Academic Citations Modal */}
      <CreditsModal isOpen={creditsOpen} onClose={() => setCreditsOpen(false)} />

      {/* Lazy-loaded BYOK AI Assistant Chat & Client-Side Second Brain */}
      {aiDrawerOpen && (
        <Suspense fallback={null}>
          <AiAssistantLazyHost
            bridge={bridge}
            brainStore={brainStore}
            isOpen={aiDrawerOpen}
            onOpenChange={handleToggleAiDrawer}
          />
        </Suspense>
      )}
    </div>
  );
}

export default function App() {
  return (
    <LabProvider>
      <LabShell />
    </LabProvider>
  );
}
