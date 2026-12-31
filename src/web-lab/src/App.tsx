import { lazy, Suspense, useEffect, useRef, useState } from 'react';
import {
  Activity,
  AlertTriangle,
  BookOpen,
  ChevronDown,
  Compass,
  HelpCircle,
  Info,
  LayoutGrid,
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
import { getContextualScientificDocsUrl } from './app/scientificDocsUrl';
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
  trackToolUsed,
  trackVersionModalOpened,
} from './telemetry/analytics';

const AiAssistantLazyHost = lazy(() => import('./app/AiAssistantLazyHost'));

const PRIMARY_TABS: Array<{ id: LabTab; label: string; shortLabel: string; icon: React.ReactNode }> = [
  {
    id: 'atlas',
    label: 'Atlas',
    shortLabel: 'Atlas',
    icon: <LayoutGrid className="h-3.5 w-3.5" />,
  },
  {
    id: 'builder',
    label: 'Builder',
    shortLabel: 'Builder',
    icon: <Sliders className="h-3.5 w-3.5" />,
  },
  {
    id: 'telemetry',
    label: 'Live Lab',
    shortLabel: 'Live',
    icon: <Activity className="h-3.5 w-3.5" />,
  },
  {
    id: 'lexicon',
    label: 'Lexicon',
    shortLabel: 'Lexicon',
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
  assimilation: 'algo-enkf-assimilation',
  missions: 'algo-enkf-assimilation',
  webgpu: 'algo-cgrid',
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
  const [toolsMenuOpen, setToolsMenuOpen] = useState<boolean>(false);
  const toolsMenuRef = useRef<HTMLDivElement | null>(null);
  const { bridge, brainStore, telemetryControllerRef } = useShelAiIntegration();
  const analyticsConfigured = isAnalyticsConfigured();
  const [analyticsOptOut, setAnalyticsOptOutState] = useState<boolean>(() => isAnalyticsOptedOut());

  useEffect(() => {
    if (!toolsMenuOpen) return;
    const onOutside = (e: MouseEvent) => {
      if (toolsMenuRef.current && !toolsMenuRef.current.contains(e.target as Node)) {
        setToolsMenuOpen(false);
      }
    };
    window.addEventListener('mousedown', onOutside);
    return () => window.removeEventListener('mousedown', onOutside);
  }, [toolsMenuOpen]);

  const handleToggleAiDrawer = (next?: boolean) => {
    setAiDrawerOpen((prev) => {
      const target = typeof next === 'boolean' ? next : !prev;
      if (target && !prev) {
        trackLabFeatureUsed('ai_assistant_opened');
        trackToolUsed('ai-tutor', 'drawer_opened');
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
  const extensionTabs = labExtensionRegistry.listWorkspaceTabs();
  const isToolTabActive =
    tab === 'stencil' || extensionTabs.some((ext) => ext.id === tab);
  const activeToolLabel =
    tab === 'stencil'
      ? 'Stencils'
      : extensionTabs.find((ext) => ext.id === tab)?.label ?? 'Tools';

  return (
    <div className="flex h-screen flex-col bg-slate-950 text-slate-100">
      {/* Compact Single-Row Application Header */}
      <header className="flex items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/95 px-3 py-1.5">
        <div className="flex shrink-0 items-center gap-2">
          <span className="rounded bg-cyan-500/20 px-2 py-0.5 font-mono text-xs font-bold text-cyan-300 ring-1 ring-cyan-500/40">
            SHEL WASM
          </span>
          <button
            type="button"
            data-testid="open-credits-btn"
            onClick={() => {
              setCreditsOpen(true);
              trackVersionModalOpened({
                version: SHEL_BUILD_INFO.version,
                gitSha: SHEL_BUILD_INFO.gitSha,
                buildDate: SHEL_BUILD_INFO.buildDate,
              });
            }}
            title={`SHEL WASM v${SHEL_BUILD_INFO.version} (build ${SHEL_BUILD_INFO.gitSha}) — Credits, Engine Diagnostics & Privacy`}
            className="inline-flex items-center gap-1 rounded border border-slate-700/80 bg-slate-950/80 px-1.5 py-0.5 font-mono text-[10px] text-slate-300 transition hover:border-cyan-500/50 hover:text-cyan-200"
          >
            <Info className="h-3 w-3 text-cyan-400" />
            <span>v{SHEL_BUILD_INFO.version}</span>
          </button>
        </div>

        {/* Workspace Navigation Tabs (4 primary + Tools dropdown) */}
        <nav className="flex items-center gap-1" aria-label="Laboratory workspaces">
          {PRIMARY_TABS.map((t) => (
            <button
              key={t.id}
              type="button"
              data-testid={`nav-tab-${t.id}`}
              data-shel-handle={`nav.tab.${t.id}`}
              onClick={() => {
                setTab(t.id);
                setToolsMenuOpen(false);
              }}
              className={`inline-flex shrink-0 items-center gap-1.5 rounded-md px-2.5 py-1 text-xs font-medium transition ${
                tab === t.id
                  ? 'bg-cyan-600 text-white shadow'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              {t.icon}
              <span className="hidden sm:inline">{t.label}</span>
              <span className="sm:hidden">{t.shortLabel}</span>
            </button>
          ))}

          {/* Grouped Numerical Analysis Tools Dropdown (Stencils, Twin Diff, Dispersion) */}
          <div className="relative" ref={toolsMenuRef}>
            <button
              type="button"
              data-testid="nav-tools-menu-btn"
              onClick={() => setToolsMenuOpen((prev) => !prev)}
              aria-expanded={toolsMenuOpen}
              className={`inline-flex shrink-0 items-center gap-1 rounded-md px-2.5 py-1 text-xs font-medium transition ${
                isToolTabActive
                  ? 'bg-cyan-600 text-white shadow'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
              title="Open numerical analysis tools (C-Grid Stencil Lab, Twin Diff, Dispersion Lab)"
            >
              <Compass className="h-3.5 w-3.5" />
              <span>{isToolTabActive ? activeToolLabel : 'Tools'}</span>
              <ChevronDown className="h-3 w-3 opacity-80" />
            </button>

            {toolsMenuOpen && (
              <div
                data-testid="nav-tools-dropdown"
                className="absolute right-0 z-40 mt-1.5 w-52 overflow-hidden rounded-lg border border-slate-700 bg-slate-900 py-1 shadow-2xl"
              >
                <button
                  type="button"
                  data-testid="nav-tab-stencil"
                  data-shel-handle="nav.tab.stencil"
                  onClick={() => {
                    setTab('stencil');
                    setToolsMenuOpen(false);
                  }}
                  className={`flex w-full items-center justify-between px-3 py-2 text-left text-xs transition ${
                    tab === 'stencil'
                      ? 'bg-cyan-600/20 font-semibold text-cyan-200'
                      : 'text-slate-200 hover:bg-slate-800'
                  }`}
                >
                  <span className="inline-flex items-center gap-2">
                    <Compass className="h-3.5 w-3.5 text-cyan-400" />
                    C-Grid Stencil Lab
                  </span>
                  <span className="font-mono text-[9px] text-slate-400">484</span>
                </button>
                {extensionTabs.map((ext) => (
                  <button
                    key={ext.id}
                    type="button"
                    data-testid={`nav-tab-${ext.id}`}
                    data-shel-handle={ext.domHandle}
                    onClick={() => {
                      setTab(ext.id as LabTab);
                      setToolsMenuOpen(false);
                    }}
                    className={`flex w-full items-center justify-between px-3 py-2 text-left text-xs transition ${
                      tab === ext.id
                        ? 'bg-cyan-600/20 font-semibold text-cyan-200'
                        : 'text-slate-200 hover:bg-slate-800'
                    }`}
                  >
                    <span>{ext.label}</span>
                    {ext.badge && (
                      <span className="rounded bg-slate-950/70 px-1.5 py-0.5 font-mono text-[9px] text-cyan-300">
                        {ext.badge}
                      </span>
                    )}
                  </button>
                ))}
              </div>
            )}
          </div>
        </nav>

        {/* Compact Right Utility Controls: AI Tutor & Quick Reference */}
        <div className="flex shrink-0 items-center gap-1.5">
          <button
            type="button"
            data-testid="ai-assistant-toggle-btn"
            data-shel-handle="nav.ai-assistant"
            onClick={() => handleToggleAiDrawer()}
            title="Open BYOK AI Lab Tutor, Site Tutorials & Second Brain (Ctrl/Cmd+K)"
            className={`inline-flex items-center gap-1 rounded-md border px-2 py-1 text-xs font-semibold transition ${
              aiDrawerOpen
                ? 'border-cyan-400 bg-cyan-500/20 text-cyan-200 shadow-sm'
                : 'border-cyan-500/40 bg-slate-800 text-cyan-200 hover:border-cyan-400 hover:bg-slate-700'
            }`}
          >
            <Sparkles className="h-3.5 w-3.5 text-cyan-400" />
            <span className="hidden md:inline">AI Tutor</span>
          </button>

          <a
            href={getContextualScientificDocsUrl(tab, scenario)}
            target="_blank"
            rel="noopener noreferrer"
            data-testid="global-scientific-docs-link"
            data-shel-handle="nav.scientific-docs"
            title="Open Official SHEL Scientific Documentation (v6.8.0, v6.3.0 & legacy)"
            className="inline-flex items-center gap-1 rounded-md border border-slate-700 bg-slate-800 px-2 py-1 text-xs font-semibold text-sky-200 transition hover:border-sky-400/70 hover:bg-slate-700 hover:text-white"
          >
            <BookOpen className="h-3.5 w-3.5 text-sky-400" />
            <span className="hidden md:inline">Docs</span>
          </a>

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
              if (typeof window !== 'undefined' && window.location.hash.includes('scenario=')) {
                window.history.replaceState(null, '', window.location.pathname + window.location.search);
              }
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
            onShareScenario={handleShare}
            shareFeedback={shareFeedback}
          />
        )}
        {tab === 'telemetry' && (
          <TelemetryLabWorkspace
            scenario={scenario}
            workerClient={workerClient}
            onOpenLexicon={openLexiconDrawer}
            onEditScenario={() => setTab('builder')}
            onShareScenario={handleShare}
            shareFeedback={shareFeedback}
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

      {/* Credits, Build Version, Engine Diagnostics & Privacy Modal */}
      <CreditsModal
        isOpen={creditsOpen}
        onClose={() => setCreditsOpen(false)}
        engineBackend={engineBackend}
        onChangeEngineBackend={setEngineBackend}
        analyticsConfigured={analyticsConfigured}
        analyticsOptOut={analyticsOptOut}
        onToggleAnalytics={handleToggleAnalytics}
      />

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
