import { useEffect, useMemo, useState } from 'react';
import { createDefaultScenario, type LexiconStencilLink, type ScenarioConfig } from './contracts';
import { MockSimWorkerClient } from './worker/mockWorkerClient';
import { ModelBuilderWorkspace } from './features/builder';
import { TelemetryLabWorkspace } from './features/telemetry';
import { StencilLabWorkspace } from './features/stencil-lab';
import { LexiconDrawer, LexiconWorkspace } from './features/lexicon';

type LabTab = 'builder' | 'telemetry' | 'stencil' | 'lexicon';

export default function App() {
  const [tab, setTab] = useState<LabTab>('builder');
  const [scenario, setScenario] = useState<ScenarioConfig>(() => createDefaultScenario());
  const [drawerLexiconId, setDrawerLexiconId] = useState<string | null>(null);
  const [stencilPreset, setStencilPreset] = useState<LexiconStencilLink | null>(null);

  const workerClient = useMemo(() => new MockSimWorkerClient(), []);
  useEffect(() => () => workerClient.dispose(), [workerClient]);

  const handleOpenStencil = (preset: LexiconStencilLink) => {
    setStencilPreset(preset);
    setTab('stencil');
  };

  const handleApplyMethod = (patch: Partial<ScenarioConfig>) => {
    setScenario((prev) => ({ ...prev, ...patch }));
    setTab('telemetry');
  };

  const tabs: Array<{ id: LabTab; label: string }> = [
    { id: 'builder', label: '1. Model Builder' },
    { id: 'telemetry', label: '2. Live Lab & Telemetry' },
    { id: 'stencil', label: '3. C-Grid Stencil Lab' },
    { id: 'lexicon', label: '4. Lexicon' },
  ];

  return (
    <div className="flex h-screen flex-col bg-slate-950 text-slate-100">
      <header className="flex items-center justify-between border-b border-slate-800 bg-slate-900/90 px-4 py-2.5">
        <div className="flex items-center gap-3">
          <span className="rounded bg-cyan-500/20 px-2 py-0.5 font-mono text-xs font-bold text-cyan-300">
            SHEL WASM
          </span>
          <h1 className="text-sm font-semibold tracking-wide text-slate-100">
            Shallow-Water Numerical Laboratory
          </h1>
        </div>
        <nav className="flex items-center gap-1">
          {tabs.map((t) => (
            <button
              key={t.id}
              onClick={() => setTab(t.id)}
              className={`rounded-md px-3 py-1.5 text-xs font-medium transition ${
                tab === t.id
                  ? 'bg-cyan-600 text-white shadow'
                  : 'text-slate-300 hover:bg-slate-800 hover:text-white'
              }`}
            >
              {t.label}
            </button>
          ))}
        </nav>
      </header>

      <main className="min-h-0 flex-1 overflow-auto">
        {tab === 'builder' && (
          <ModelBuilderWorkspace
            scenario={scenario}
            onChangeScenario={setScenario}
            onRunScenario={() => setTab('telemetry')}
            onOpenLexicon={setDrawerLexiconId}
            onOpenStencil={handleOpenStencil}
          />
        )}
        {tab === 'telemetry' && (
          <TelemetryLabWorkspace
            scenario={scenario}
            workerClient={workerClient}
            onOpenLexicon={setDrawerLexiconId}
            onEditScenario={() => setTab('builder')}
          />
        )}
        {tab === 'stencil' && (
          <StencilLabWorkspace
            scenario={scenario}
            initialPreset={stencilPreset}
            onOpenLexicon={setDrawerLexiconId}
            onApplyMethodToScenario={handleApplyMethod}
          />
        )}
        {tab === 'lexicon' && (
          <LexiconWorkspace selectedId={drawerLexiconId} onOpenStencil={handleOpenStencil} />
        )}
      </main>

      <LexiconDrawer
        entryId={drawerLexiconId}
        onClose={() => setDrawerLexiconId(null)}
        onOpenStencil={handleOpenStencil}
      />
    </div>
  );
}
