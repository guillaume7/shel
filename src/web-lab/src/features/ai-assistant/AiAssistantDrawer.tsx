/**
 * Built-In Client-Side BYOK AI Assistant Dock (`AiAssistantDrawer.tsx`).
 *
 * Completely decoupled from X1/X3 internals: accepts `bridge: ShelLabAiBridge`,
 * optional `brainStore: SecondBrainStore`, and optional `renderBrainExplorer`
 * via props so Gate X-INT wires it cleanly in a few lines.
 */

import { type ReactNode, useCallback, useEffect, useMemo, useRef, useState } from 'react';
import {
  AlertTriangle,
  BookMarked,
  Bot,
  Check,
  ChevronDown,
  ChevronLeft,
  ChevronRight,
  Compass,
  Download,
  KeyRound,
  MessageSquare,
  Plus,
  Send,
  Settings,
  ShieldAlert,
  Sparkles,
  Square,
  Trash2,
  Wrench,
  X,
} from 'lucide-react';
import type { AiHandleDescriptor, ShelLabAiBridge } from '../../contracts/aiHandles';
import type {
  ChatTurnMessage,
  ProviderConfig,
  ProviderId,
  ToolCallRequest,
} from '../../contracts/aiProvider';
import type { BrainNote, SecondBrainStore } from '../../contracts/secondBrain';
import { runAgentLoop, type ToolExecutionRecord } from './agentLoop';
import {
  clearAllKeys,
  loadProviderConfig,
  loadSafeModePreference,
  saveProviderConfig,
  saveSafeModePreference,
} from './keyVault';
import { MarkdownMathRenderer } from './MarkdownMathRenderer';
import {
  OFFLINE_TOUR_STEPS,
  OfflineGuidedTourController,
  type OfflineTourStep,
} from './OfflineGuidedTour';
import { getProviderAdapter } from './providers';
import { ProviderSettingsPanel } from './ProviderSettingsPanel';
import { trackToolUsed } from '../../telemetry/analytics';

export type AssistantDrawerTab = 'chat' | 'brain' | 'setup';

export interface AiAssistantDrawerProps {
  bridge: ShelLabAiBridge;
  brainStore?: SecondBrainStore | null;
  isOpen: boolean;
  onOpenChange: (open: boolean) => void;
  renderBrainExplorer?: () => ReactNode;
  initialTab?: AssistantDrawerTab;
  className?: string;
}

export const CHAT_HISTORY_STORAGE_KEY = 'shel-ai-chat-history-v1';
const MAX_PERSISTED_MESSAGES = 60;

export const QUICK_START_JOURNEYS: Array<{ label: string; prompt: string; badge: string }> = [
  {
    badge: 'Spaces Tour',
    label: "Give me a guided tour of SHEL's 4 spaces",
    prompt:
      "Give me an interactive guided tour of SHEL's 4 workspaces (Model Builder, Live Lab, C-Grid Stencil Lab, and Lexicon), spotlighting key controls along the way.",
  },
  {
    badge: 'GFD Science',
    label: 'Teach me Geostrophic Adjustment live',
    prompt:
      'Teach me Geostrophic Adjustment live! Explain the Rossby deformation radius $R_d = \\sqrt{gH}/|f|$, load or configure a Coriolis adjustment case, step the simulation, and interpret what we observe.',
  },
  {
    badge: 'Numerics',
    label: 'Show me C-grid stencils & why Flather beats closed walls',
    prompt:
      'Show me the Arakawa C-grid stencils in the Stencil Lab and explain why Flather open boundary conditions beat reflective closed walls for outgoing coastal waves.',
  },
  {
    badge: 'OBC Tuner',
    label: 'Diagnose & tune OBC + sponge γ* with Track 5 WBB',
    prompt:
      'Run the Track 5 WBB OBC diagnostic (`scenario.diagnoseWbbObc`) on the current scenario, check for non-flat topographic shoaling, dry/wet coastal residuals, or virtual-wall sponge reflection, and apply the optimal impedance-matched sponge $\\gamma^*$ with `scenario.applyWbbObcRecommendation`.',
  },
  {
    badge: 'Model & Export',
    label: 'Help me model my own coastal scenario & export CSV/JSON',
    prompt:
      'Help me design, validate CFL stability for, run, and export (JSON + telemetry CSV) a custom coastal shallow-water scenario, and log our experiment to the Second Brain.',
  },
];

interface PendingApprovalState {
  toolCall: ToolCallRequest;
  handle: AiHandleDescriptor;
  resolve: (approved: boolean) => void;
}

function trimHistorySafely(messages: ChatTurnMessage[]): ChatTurnMessage[] {
  const sliced = messages.filter((m) => m.role !== 'system').slice(-MAX_PERSISTED_MESSAGES);
  // Ensure persisted history always starts on a clean user turn (never an orphaned assistant/tool turn)
  let startIdx = 0;
  while (startIdx < sliced.length && sliced[startIdx].role !== 'user') {
    startIdx += 1;
  }
  return sliced.slice(startIdx);
}

function loadChatHistory(): ChatTurnMessage[] {
  try {
    if (typeof window === 'undefined') return [];
    const raw = window.localStorage.getItem(CHAT_HISTORY_STORAGE_KEY);
    if (!raw) return [];
    const parsed = JSON.parse(raw) as ChatTurnMessage[];
    return Array.isArray(parsed) ? trimHistorySafely(parsed) : [];
  } catch {
    return [];
  }
}

function saveChatHistory(messages: ChatTurnMessage[]): void {
  try {
    if (typeof window === 'undefined') return;
    const trimmed = trimHistorySafely(messages);
    window.localStorage.setItem(CHAT_HISTORY_STORAGE_KEY, JSON.stringify(trimmed));
  } catch {
    // Ignore storage quota errors
  }
}

function isConfigReady(config: ProviderConfig | null): boolean {
  if (!config || !config.model.trim()) return false;
  if (config.provider === 'openai_compatible') return true;
  return config.apiKey.trim().length > 0;
}

function ToolCallPill({
  toolName,
  args,
  toolMessage,
  record,
}: {
  toolName: string;
  args: Record<string, unknown>;
  toolMessage?: ChatTurnMessage;
  record?: ToolExecutionRecord;
}) {
  const [expanded, setExpanded] = useState(false);

  let parsedResult: { ok?: boolean; warnings?: string[]; error?: string; skipped?: boolean } = {};
  if (toolMessage?.content) {
    try {
      parsedResult = JSON.parse(toolMessage.content);
    } catch {
      parsedResult = {};
    }
  }

  const isSkipped = record?.skipped ?? parsedResult.skipped ?? false;
  const isOk = record ? record.ok : (toolMessage?.toolOk ?? parsedResult.ok ?? true);
  const warnings = record?.warnings ?? parsedResult.warnings ?? [];
  const durationMs = record?.durationMs;

  const badgeClass = isSkipped
    ? 'bg-amber-500/20 text-amber-300 ring-amber-500/40'
    : isOk
      ? 'bg-emerald-500/15 text-emerald-300 ring-emerald-500/35'
      : 'bg-rose-500/20 text-rose-300 ring-rose-500/40';

  const statusLabel = isSkipped ? 'SKIP' : isOk ? 'OK' : 'ERR';

  return (
    <div className="rounded-md border border-slate-700/80 bg-slate-950/80 text-[11px]">
      <button
        type="button"
        onClick={() => setExpanded((prev) => !prev)}
        className="flex w-full items-center justify-between gap-2 px-2.5 py-1.5 text-left hover:bg-slate-900/70"
      >
        <div className="flex min-w-0 items-center gap-1.5">
          <Wrench className="h-3 w-3 shrink-0 text-cyan-400" />
          <span className="truncate font-mono font-semibold text-cyan-200">{toolName}</span>
          <span
            className={`rounded px-1.5 py-0.5 font-mono text-[9px] font-bold ring-1 ${badgeClass}`}
          >
            {statusLabel}
          </span>
          {warnings.length > 0 && (
            <span className="inline-flex items-center gap-0.5 rounded bg-amber-500/15 px-1.5 py-0.5 text-[9px] text-amber-300">
              <AlertTriangle className="h-2.5 w-2.5" />
              {warnings.length} warn
            </span>
          )}
        </div>
        <div className="flex shrink-0 items-center gap-1.5 text-slate-400">
          {typeof durationMs === 'number' && (
            <span className="font-mono text-[10px]">{durationMs}ms</span>
          )}
          {expanded ? <ChevronDown className="h-3 w-3" /> : <ChevronRight className="h-3 w-3" />}
        </div>
      </button>

      {expanded && (
        <div className="space-y-1.5 border-t border-slate-800 px-2.5 py-2 font-mono text-[10px]">
          <div>
            <div className="mb-0.5 text-slate-400">Arguments:</div>
            <pre className="max-h-28 overflow-auto rounded bg-slate-900/90 p-1.5 text-slate-200">
              {JSON.stringify(args, null, 2)}
            </pre>
          </div>
          {warnings.length > 0 && (
            <div className="rounded border border-amber-500/30 bg-amber-950/30 p-1.5 text-amber-200">
              {warnings.join(' | ')}
            </div>
          )}
          {toolMessage && (
            <div>
              <div className="mb-0.5 text-slate-400">Result:</div>
              <pre className="max-h-36 overflow-auto rounded bg-slate-900/90 p-1.5 text-slate-300">
                {toolMessage.content.slice(0, 1200)}
              </pre>
            </div>
          )}
        </div>
      )}
    </div>
  );
}

/**
 * Fallback Second Brain panel when `renderBrainExplorer` (X3 UI) is not yet injected.
 */
function FallbackBrainView({ brainStore }: { brainStore?: SecondBrainStore | null }) {
  const [notes, setNotes] = useState<BrainNote[]>([]);
  const [query, setQuery] = useState('');
  const [loading, setLoading] = useState(false);

  const refresh = useCallback(async () => {
    if (!brainStore) return;
    setLoading(true);
    try {
      if (query.trim()) {
        const hits = await brainStore.search(query.trim(), 20);
        setNotes(hits.map((h) => h.note));
      } else {
        const all = await brainStore.listNotes();
        setNotes(all);
      }
    } catch {
      setNotes([]);
    } finally {
      setLoading(false);
    }
  }, [brainStore, query]);

  useEffect(() => {
    void refresh();
  }, [refresh]);

  if (!brainStore) {
    return (
      <div className="p-4 text-xs text-slate-400">
        Second Brain store is not attached yet. Connect a `SecondBrainStore` instance to browse
        tutorials, GFD science notes, and logged experiments here.
      </div>
    );
  }

  return (
    <div className="space-y-2.5 p-3 text-xs">
      <input
        type="search"
        value={query}
        onChange={(e) => setQuery(e.target.value)}
        placeholder="Search Second Brain notes..."
        className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
      />
      {loading ? (
        <div className="text-slate-400">Loading notes...</div>
      ) : notes.length === 0 ? (
        <div className="rounded-md border border-slate-800 bg-slate-900/50 p-3 text-slate-400">
          No notes found. Ask the AI Tutor to log an experiment or save a note!
        </div>
      ) : (
        <div className="space-y-2">
          {notes.map((note) => (
            <div
              key={note.id}
              className="rounded-lg border border-slate-800 bg-slate-900/60 p-2.5"
            >
              <div className="flex items-center justify-between gap-2">
                <span className="font-semibold text-slate-100">{note.title}</span>
                <span className="rounded bg-cyan-500/15 px-1.5 py-0.5 font-mono text-[10px] text-cyan-300">
                  {note.category}
                </span>
              </div>
              <div className="mt-1 line-clamp-3 text-[11px] text-slate-400">
                {note.bodyMarkdown}
              </div>
            </div>
          ))}
        </div>
      )}
    </div>
  );
}

export function AiAssistantDrawer({
  bridge,
  brainStore = null,
  isOpen,
  onOpenChange,
  renderBrainExplorer,
  initialTab = 'chat',
  className = '',
}: AiAssistantDrawerProps) {
  const [activeTab, setActiveTab] = useState<AssistantDrawerTab>(initialTab);
  const [drawerWidth, setDrawerWidth] = useState<number>(430);
  const [config, setConfig] = useState<ProviderConfig | null>(null);
  const [vaultLocked, setVaultLocked] = useState<{
    provider: ProviderId;
    model: string;
    storageMode: 'session' | 'local';
  } | null>(null);
  const [safeMode, setSafeMode] = useState<boolean>(() => loadSafeModePreference());

  const [messages, setMessages] = useState<ChatTurnMessage[]>(() => loadChatHistory());
  const [toolRecords, setToolRecords] = useState<Record<string, ToolExecutionRecord>>({});
  const [input, setInput] = useState('');
  const [isRunning, setIsRunning] = useState(false);
  const [streamingText, setStreamingText] = useState('');
  const [runError, setRunError] = useState<string | null>(null);
  const [pendingApproval, setPendingApproval] = useState<PendingApprovalState | null>(null);
  const [exportFeedback, setExportFeedback] = useState<string | null>(null);

  // Offline spotlight tour state (works with zero API key!)
  const tourControllerRef = useRef<OfflineGuidedTourController | null>(null);
  const [activeTourStep, setActiveTourStep] = useState<OfflineTourStep | null>(null);
  const [tourStepIdx, setTourStepIdx] = useState<number>(-1);

  const abortControllerRef = useRef<AbortController | null>(null);
  const messagesEndRef = useRef<HTMLDivElement | null>(null);

  // Load saved BYOK config on mount
  useEffect(() => {
    let cancelled = false;
    void loadProviderConfig().then((res) => {
      if (cancelled) return;
      if (res.status === 'unlocked') {
        setConfig(res.config);
        setVaultLocked(null);
      } else if (res.status === 'locked') {
        setConfig(null);
        setVaultLocked({
          provider: res.provider,
          model: res.model,
          storageMode: res.storageMode,
        });
      } else {
        setConfig(null);
        setVaultLocked(null);
      }
    });
    return () => {
      cancelled = true;
    };
  }, []);

  // Persist chat history
  useEffect(() => {
    saveChatHistory(messages);
  }, [messages]);

  // Auto-scroll chat feed
  useEffect(() => {
    if (isOpen && activeTab === 'chat' && typeof messagesEndRef.current?.scrollIntoView === 'function') {
      messagesEndRef.current.scrollIntoView({ behavior: 'smooth', block: 'end' });
    }
  }, [isOpen, activeTab, messages, streamingText, pendingApproval]);

  // Global Ctrl+K / Cmd+K toggle shortcut
  useEffect(() => {
    const onKeyDown = (e: KeyboardEvent) => {
      if ((e.ctrlKey || e.metaKey) && e.key.toLowerCase() === 'k') {
        e.preventDefault();
        onOpenChange(!isOpen);
      }
    };
    window.addEventListener('keydown', onKeyDown);
    return () => window.removeEventListener('keydown', onKeyDown);
  }, [isOpen, onOpenChange]);

  const handleSaveConfig = async (
    nextConfig: ProviderConfig,
    options?: { passphrase?: string },
  ) => {
    await saveProviderConfig(nextConfig, options);
    setConfig(nextConfig);
    setVaultLocked(null);
  };

  const handleUnlockVault = async (passphrase: string) => {
    const res = await loadProviderConfig(passphrase);
    if (res.status === 'unlocked') {
      setConfig(res.config);
      setVaultLocked(null);
    }
  };

  const handleClearKeys = () => {
    clearAllKeys();
    setConfig(null);
    setVaultLocked(null);
  };

  const handleSafeModeChange = (enabled: boolean) => {
    setSafeMode(enabled);
    saveSafeModePreference(enabled);
  };

  // Drag resize handler for the left drawer border
  const handleStartResize = (e: React.MouseEvent<HTMLDivElement>) => {
    e.preventDefault();
    const startX = e.clientX;
    const startWidth = drawerWidth;
    const onMove = (moveEvt: MouseEvent) => {
      const delta = startX - moveEvt.clientX;
      const clamped = Math.max(340, Math.min(720, startWidth + delta));
      setDrawerWidth(clamped);
    };
    const onUp = () => {
      window.removeEventListener('mousemove', onMove);
      window.removeEventListener('mouseup', onUp);
    };
    window.addEventListener('mousemove', onMove);
    window.addEventListener('mouseup', onUp);
  };

  // Offline Guided Tour controls
  const ensureTourController = () => {
    if (!tourControllerRef.current) {
      tourControllerRef.current = new OfflineGuidedTourController(bridge);
    }
    return tourControllerRef.current;
  };

  const handleStartOfflineTour = async () => {
    trackToolUsed('ai-tutor', 'offline_tour_started');
    const ctrl = ensureTourController();
    const step = await ctrl.start();
    setActiveTourStep(step);
    setTourStepIdx(ctrl.activeIndex);
  };

  const handleNextTourStep = async () => {
    const ctrl = ensureTourController();
    const step = await ctrl.next();
    setActiveTourStep(step);
    setTourStepIdx(ctrl.activeIndex);
  };

  const handlePrevTourStep = async () => {
    const ctrl = ensureTourController();
    const step = await ctrl.previous();
    setActiveTourStep(step);
    setTourStepIdx(ctrl.activeIndex);
  };

  const handleStopTour = async () => {
    const ctrl = ensureTourController();
    await ctrl.stop();
    setActiveTourStep(null);
    setTourStepIdx(-1);
  };

  const handleQuickExportData = async () => {
    try {
      const res = await bridge.invoke('data.exportScenarioJson', { download: true });
      if (res.ok) {
        setExportFeedback('Exported current Scenario JSON.');
      } else {
        setExportFeedback(res.error ?? 'Export handle returned an error.');
      }
    } catch (err) {
      setExportFeedback(err instanceof Error ? err.message : 'Unable to export scenario data.');
    }
    window.setTimeout(() => setExportFeedback(null), 3000);
  };

  const handleStopGeneration = () => {
    abortControllerRef.current?.abort();
    if (pendingApproval) {
      pendingApproval.resolve(false);
      setPendingApproval(null);
    }
  };

  const handleNewChat = () => {
    handleStopGeneration();
    setMessages([]);
    setToolRecords({});
    setRunError(null);
    setStreamingText('');
  };

  const handleClearHistory = () => {
    handleNewChat();
    try {
      window.localStorage.removeItem(CHAT_HISTORY_STORAGE_KEY);
    } catch {
      // ignore
    }
  };

  const handleSendMessage = async (promptOverride?: string) => {
    const text = (promptOverride ?? input).trim();
    if (!text || isRunning) return;
    if (!config || !isConfigReady(config)) {
      setActiveTab('setup');
      return;
    }

    setInput('');
    setRunError(null);
    setStreamingText('');
    setIsRunning(true);
    trackToolUsed('ai-tutor', promptOverride ? 'quick_start_journey' : 'chat_prompt_sent', {
      provider: config.provider,
    });

    const abortController = new AbortController();
    abortControllerRef.current = abortController;

    const adapter = getProviderAdapter(config.provider);

    try {
      const result = await runAgentLoop({
        adapter,
        config,
        bridge,
        brainStore,
        history: messages,
        userMessage: text,
        maxToolRounds: 12,
        safeMode,
        signal: abortController.signal,
        requestConfirmation: (toolCall, handle) =>
          new Promise<boolean>((resolve) => {
            setPendingApproval({ toolCall, handle, resolve });
          }),
        onMessagesUpdate: (updated) => {
          setMessages(updated);
          setStreamingText('');
        },
        onStreamDelta: (delta) => {
          setStreamingText((prev) => prev + delta);
        },
        onToolExecution: (record) => {
          setToolRecords((prev) => ({ ...prev, [record.id]: record }));
        },
      });

      setMessages(result.messages);
      if (result.error) {
        setRunError(result.error);
      }
    } finally {
      setIsRunning(false);
      setStreamingText('');
      setPendingApproval(null);
      abortControllerRef.current = null;
    }
  };

  const toolMessagesByCallId = useMemo(() => {
    const map = new Map<string, ChatTurnMessage>();
    for (const msg of messages) {
      if (msg.role === 'tool' && msg.toolCallId) {
        map.set(msg.toolCallId, msg);
      }
    }
    return map;
  }, [messages]);

  if (!isOpen) return null;

  const ready = isConfigReady(config);

  return (
    <aside
      aria-label="SHEL AI Lab Tutor Drawer"
      style={{ width: `min(100vw, ${drawerWidth}px)` }}
      className={`fixed right-0 top-0 z-40 flex h-screen flex-col border-l border-slate-800 bg-slate-950/98 text-slate-100 shadow-2xl shadow-slate-950/90 backdrop-blur ${className}`}
    >
      {/* Left Drag-Resize Handle */}
      <div
        role="separator"
        aria-orientation="vertical"
        title="Drag to resize AI Assistant drawer"
        onMouseDown={handleStartResize}
        className="absolute bottom-0 left-0 top-0 hidden w-1.5 cursor-col-resize bg-transparent transition hover:bg-cyan-500/40 sm:block"
      />

      {/* Drawer Header */}
      <header className="flex items-center justify-between gap-2 border-b border-slate-800 bg-slate-900/95 px-3 py-2.5">
        <div className="flex min-w-0 items-center gap-2">
          <div className="flex h-7 w-7 shrink-0 items-center justify-center rounded-lg bg-cyan-500/20 text-cyan-300 ring-1 ring-cyan-500/40">
            <Bot className="h-4 w-4" />
          </div>
          <div className="min-w-0">
            <div className="flex items-center gap-1.5">
              <h2 className="truncate text-xs font-bold tracking-wide text-slate-100">
                AI Lab Tutor
              </h2>
              <span className="rounded bg-slate-800 px-1.5 py-0.5 font-mono text-[9px] text-slate-400">
                Ctrl+K
              </span>
            </div>
            <div className="truncate font-mono text-[10px] text-cyan-300/90">
              {ready && config
                ? `${getProviderAdapter(config.provider).displayName} · ${config.model}`
                : vaultLocked
                  ? 'Vault Locked (Enter passphrase)'
                  : 'No API Key — Offline Mode Ready'}
            </div>
          </div>
        </div>

        <div className="flex items-center gap-1">
          {activeTab === 'chat' && messages.length > 0 && (
            <>
              <button
                type="button"
                onClick={handleNewChat}
                title="Start a new chat thread"
                className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-900 px-2 py-1 text-[10px] font-medium text-slate-300 hover:border-slate-600 hover:text-white"
              >
                <Plus className="h-3 w-3" />
                New
              </button>
              <button
                type="button"
                onClick={handleClearHistory}
                title="Clear persisted chat history"
                className="rounded border border-slate-800 p-1 text-slate-400 hover:border-rose-500/40 hover:text-rose-300"
              >
                <Trash2 className="h-3.5 w-3.5" />
              </button>
            </>
          )}
          <button
            type="button"
            onClick={() => onOpenChange(false)}
            aria-label="Close AI Assistant drawer"
            className="rounded p-1 text-slate-400 hover:bg-slate-800 hover:text-slate-100"
          >
            <X className="h-4 w-4" />
          </button>
        </div>
      </header>

      {/* Sub-Tabs: Chat | Second Brain | BYOK Setup */}
      <nav
        aria-label="AI Assistant sections"
        className="grid grid-cols-3 border-b border-slate-800 bg-slate-900/60 px-2 py-1.5"
      >
        {(
          [
            { id: 'chat', label: 'Chat', icon: <MessageSquare className="h-3.5 w-3.5" /> },
            { id: 'brain', label: 'Second Brain', icon: <BookMarked className="h-3.5 w-3.5" /> },
            { id: 'setup', label: 'BYOK Setup', icon: <Settings className="h-3.5 w-3.5" /> },
          ] as const
        ).map((tabItem) => {
          const active = activeTab === tabItem.id;
          return (
            <button
              key={tabItem.id}
              type="button"
              onClick={() => setActiveTab(tabItem.id)}
              className={`flex items-center justify-center gap-1.5 rounded-md px-2 py-1.5 text-[11px] font-semibold transition ${
                active
                  ? 'bg-cyan-500/20 text-cyan-200 ring-1 ring-cyan-500/40'
                  : 'text-slate-400 hover:bg-slate-800/70 hover:text-slate-200'
              }`}
            >
              {tabItem.icon}
              <span>{tabItem.label}</span>
              {tabItem.id === 'setup' && !ready && (
                <span className="h-1.5 w-1.5 rounded-full bg-amber-400" />
              )}
            </button>
          );
        })}
      </nav>

      {/* Active Offline Spotlight Tour Banner */}
      {activeTourStep && (
        <div className="border-b border-cyan-500/30 bg-cyan-950/50 px-3 py-2 text-xs">
          <div className="flex items-center justify-between gap-2">
            <div className="flex items-center gap-1.5 font-semibold text-cyan-200">
              <Compass className="h-3.5 w-3.5 text-cyan-400" />
              <span>
                Offline Tour ({tourStepIdx + 1}/{OFFLINE_TOUR_STEPS.length})
              </span>
            </div>
            <button
              type="button"
              onClick={() => void handleStopTour()}
              className="text-[10px] text-slate-400 hover:text-slate-200"
            >
              End Tour
            </button>
          </div>
          <div className="mt-1 font-semibold text-slate-100">{activeTourStep.title}</div>
          <p className="mt-0.5 text-[11px] leading-relaxed text-slate-300">
            {activeTourStep.message}
          </p>
          <div className="mt-2 flex items-center justify-between">
            <button
              type="button"
              onClick={() => void handlePrevTourStep()}
              disabled={tourStepIdx <= 0}
              className="inline-flex items-center gap-1 rounded border border-slate-700 bg-slate-900 px-2 py-1 text-[10px] text-slate-200 hover:bg-slate-800 disabled:opacity-40"
            >
              <ChevronLeft className="h-3 w-3" />
              Prev
            </button>
            <span className="font-mono text-[10px] text-cyan-300">
              {activeTourStep.spaceLabel}
            </span>
            <button
              type="button"
              onClick={() => void handleNextTourStep()}
              className="inline-flex items-center gap-1 rounded bg-cyan-500 px-2.5 py-1 text-[10px] font-semibold text-slate-950 hover:bg-cyan-400"
            >
              {tourStepIdx + 1 >= OFFLINE_TOUR_STEPS.length ? 'Finish' : 'Next'}
              <ChevronRight className="h-3 w-3" />
            </button>
          </div>
        </div>
      )}

      {/* Main Scrollable Tab Body */}
      <div className="flex-1 overflow-y-auto">
        {activeTab === 'setup' && (
          <ProviderSettingsPanel
            config={config}
            vaultLocked={vaultLocked}
            safeMode={safeMode}
            onSafeModeChange={handleSafeModeChange}
            onSaveConfig={handleSaveConfig}
            onUnlockVault={handleUnlockVault}
            onClearKeys={handleClearKeys}
            onReadyToChat={() => setActiveTab('chat')}
          />
        )}

        {activeTab === 'brain' &&
          (renderBrainExplorer ? (
            renderBrainExplorer()
          ) : (
            <FallbackBrainView brainStore={brainStore} />
          ))}

        {activeTab === 'chat' && (
          <div className="flex flex-col gap-3 p-3">
            {/* No-Key Onboarding Card */}
            {!ready && messages.length === 0 && (
              <div className="space-y-3 rounded-xl border border-slate-800 bg-slate-900/70 p-3.5">
                <div className="flex items-start gap-2.5">
                  <div className="rounded-lg bg-cyan-500/15 p-2 text-cyan-300 ring-1 ring-cyan-500/30">
                    <Sparkles className="h-4 w-4" />
                  </div>
                  <div className="space-y-1">
                    <h3 className="text-xs font-bold text-slate-100">
                      Welcome to SHEL&apos;s Scientific AI Tutor
                    </h3>
                    <p className="text-[11px] leading-relaxed text-slate-300">
                      {vaultLocked
                        ? 'Your encrypted BYOK key vault is locked. Unlock it in BYOK Setup, or explore offline tools right away:'
                        : 'Connect your own API key (Gemini, OpenAI/Codex, Claude, GitHub Models, or local Ollama) for live interactive GFD tutoring, modeling, and tool control — or start immediately offline:'}
                    </p>
                  </div>
                </div>

                <div className="grid grid-cols-1 gap-1.5">
                  <button
                    type="button"
                    onClick={() => void handleStartOfflineTour()}
                    className="flex items-center gap-2 rounded-lg border border-cyan-500/30 bg-cyan-950/40 px-3 py-2 text-left text-xs font-medium text-cyan-100 hover:bg-cyan-950/70"
                  >
                    <Compass className="h-4 w-4 shrink-0 text-cyan-400" />
                    <div>
                      <div>Start Offline Spotlight Site Tour</div>
                      <div className="text-[10px] text-cyan-300/80">
                        Interactive walkthrough across all 4 SHEL spaces — no API key needed
                      </div>
                    </div>
                  </button>

                  <button
                    type="button"
                    onClick={() => setActiveTab('brain')}
                    className="flex items-center gap-2 rounded-lg border border-slate-700/80 bg-slate-950/70 px-3 py-2 text-left text-xs font-medium text-slate-200 hover:border-slate-600"
                  >
                    <BookMarked className="h-4 w-4 shrink-0 text-emerald-400" />
                    <div>
                      <div>Browse Second Brain Tutorials</div>
                      <div className="text-[10px] text-slate-400">
                        Offline GFD guides, numerical notes &amp; saved experiments
                      </div>
                    </div>
                  </button>

                  <button
                    type="button"
                    onClick={() => void handleQuickExportData()}
                    className="flex items-center gap-2 rounded-lg border border-slate-700/80 bg-slate-950/70 px-3 py-2 text-left text-xs font-medium text-slate-200 hover:border-slate-600"
                  >
                    <Download className="h-4 w-4 shrink-0 text-sky-400" />
                    <div>
                      <div>Export Current Scenario Data</div>
                      <div className="text-[10px] text-slate-400">
                        Download reproducible Scenario JSON directly from the lab
                      </div>
                    </div>
                  </button>

                  <button
                    type="button"
                    onClick={() => setActiveTab('setup')}
                    className="flex items-center gap-2 rounded-lg bg-cyan-500 px-3 py-2 text-left text-xs font-semibold text-slate-950 hover:bg-cyan-400"
                  >
                    <KeyRound className="h-4 w-4 shrink-0" />
                    <div>
                      <div>{vaultLocked ? 'Unlock API Key Vault' : 'Connect Your API Key (BYOK)'}</div>
                      <div className="text-[10px] text-slate-900/80">
                        Gemini, OpenAI/Codex, Anthropic Claude, GitHub Models, or Ollama
                      </div>
                    </div>
                  </button>
                </div>

                {exportFeedback && (
                  <div className="rounded border border-emerald-500/40 bg-emerald-950/40 px-2.5 py-1.5 text-[11px] text-emerald-200">
                    {exportFeedback}
                  </div>
                )}
              </div>
            )}

            {/* 4 Quick-Start Journey Chips (when ready & empty chat) */}
            {ready && messages.length === 0 && (
              <div className="space-y-2.5">
                <div className="rounded-lg border border-slate-800 bg-slate-900/60 p-3">
                  <div className="flex items-center justify-between">
                    <span className="text-xs font-semibold text-slate-100">
                      Quick-Start Journeys
                    </span>
                    <button
                      type="button"
                      onClick={() => void handleStartOfflineTour()}
                      className="inline-flex items-center gap-1 text-[10px] text-cyan-400 hover:text-cyan-300"
                    >
                      <Compass className="h-3 w-3" />
                      Offline Tour
                    </button>
                  </div>
                  <p className="mt-1 text-[11px] text-slate-400">
                    Pick a live guided session or ask anything about shallow-water physics, C-grid
                    numerics, or your own coastal use-case:
                  </p>
                </div>

                <div className="grid grid-cols-1 gap-1.5">
                  {QUICK_START_JOURNEYS.map((chip) => (
                    <button
                      key={chip.label}
                      type="button"
                      onClick={() => void handleSendMessage(chip.prompt)}
                      className="group flex flex-col items-start gap-1 rounded-lg border border-slate-800 bg-slate-900/70 px-3 py-2 text-left transition hover:border-cyan-500/50 hover:bg-cyan-950/30"
                    >
                      <span className="rounded bg-cyan-500/15 px-1.5 py-0.5 font-mono text-[9px] uppercase tracking-wider text-cyan-300">
                        {chip.badge}
                      </span>
                      <span className="text-xs font-medium text-slate-200 group-hover:text-cyan-100">
                        {chip.label}
                      </span>
                    </button>
                  ))}
                </div>
              </div>
            )}

            {/* Chat Message Thread */}
            {messages
              .filter((m) => m.role === 'user' || m.role === 'assistant')
              .map((msg) => {
                const isUser = msg.role === 'user';
                return (
                  <div
                    key={msg.id}
                    className={`flex flex-col gap-1.5 ${isUser ? 'items-end' : 'items-start'}`}
                  >
                    {isUser ? (
                      <div className="max-w-[90%] rounded-xl rounded-br-sm border border-cyan-500/30 bg-cyan-950/50 px-3 py-2 text-xs text-cyan-50">
                        {msg.content}
                      </div>
                    ) : (
                      <div className="w-full space-y-2 rounded-xl rounded-bl-sm border border-slate-800 bg-slate-900/75 px-3 py-2.5">
                        {msg.content && <MarkdownMathRenderer content={msg.content} />}

                        {msg.toolCalls && msg.toolCalls.length > 0 && (
                          <div className="space-y-1.5 pt-1">
                            {msg.toolCalls.map((tc) => (
                              <ToolCallPill
                                key={tc.id}
                                toolName={tc.name}
                                args={tc.arguments}
                                toolMessage={toolMessagesByCallId.get(tc.id)}
                                record={toolRecords[tc.id]}
                              />
                            ))}
                          </div>
                        )}
                      </div>
                    )}
                  </div>
                );
              })}

            {/* Live Streaming Assistant Bubble */}
            {isRunning && (
              <div className="w-full rounded-xl rounded-bl-sm border border-cyan-500/30 bg-slate-900/70 px-3 py-2.5">
                {streamingText ? (
                  <MarkdownMathRenderer content={streamingText} />
                ) : (
                  <div className="flex items-center gap-2 text-xs text-cyan-300">
                    <span className="h-2 w-2 animate-pulse rounded-full bg-cyan-400" />
                    <span>Thinking &amp; inspecting live lab state...</span>
                  </div>
                )}
              </div>
            )}

            {/* Error Banner */}
            {runError && (
              <div className="flex items-start gap-2 rounded-lg border border-rose-500/40 bg-rose-950/35 p-2.5 text-[11px] text-rose-200">
                <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-rose-400" />
                <div className="flex-1 space-y-1">
                  <div>{runError}</div>
                  {runError.toLowerCase().includes('cors') && (
                    <button
                      type="button"
                      onClick={() => setActiveTab('setup')}
                      className="text-cyan-300 underline hover:text-cyan-200"
                    >
                      Configure Custom Relay URL in BYOK Setup
                    </button>
                  )}
                </div>
              </div>
            )}

            <div ref={messagesEndRef} />
          </div>
        )}
      </div>

      {/* Safe Mode Inline Approve / Skip Bar */}
      {activeTab === 'chat' && pendingApproval && (
        <div className="border-t border-amber-500/40 bg-amber-950/50 px-3 py-2.5 text-xs">
          <div className="flex items-start gap-2">
            <ShieldAlert className="mt-0.5 h-4 w-4 shrink-0 text-amber-400" />
            <div className="min-w-0 flex-1 space-y-1">
              <div className="font-semibold text-amber-200">
                Safe Mode Confirmation: <code className="font-mono">{pendingApproval.toolCall.name}</code>
              </div>
              <p className="text-[11px] text-amber-100/80">{pendingApproval.handle.description}</p>
              <pre className="max-h-20 overflow-auto rounded bg-slate-950/80 p-1.5 font-mono text-[10px] text-slate-200">
                {JSON.stringify(pendingApproval.toolCall.arguments, null, 2)}
              </pre>
              <div className="flex items-center gap-2 pt-1">
                <button
                  type="button"
                  onClick={() => {
                    pendingApproval.resolve(true);
                    setPendingApproval(null);
                  }}
                  className="inline-flex items-center gap-1 rounded-md bg-emerald-500 px-3 py-1 text-[11px] font-semibold text-slate-950 hover:bg-emerald-400"
                >
                  <Check className="h-3 w-3" />
                  Approve
                </button>
                <button
                  type="button"
                  onClick={() => {
                    pendingApproval.resolve(false);
                    setPendingApproval(null);
                  }}
                  className="rounded-md border border-slate-600 bg-slate-900 px-3 py-1 text-[11px] font-medium text-slate-200 hover:bg-slate-800"
                >
                  Skip
                </button>
              </div>
            </div>
          </div>
        </div>
      )}

      {/* Chat Composer Footer */}
      {activeTab === 'chat' && (
        <footer className="border-t border-slate-800 bg-slate-900/90 p-2.5">
          <div className="flex items-end gap-2">
            <textarea
              rows={2}
              value={input}
              onChange={(e) => setInput(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === 'Enter' && !e.shiftKey) {
                  e.preventDefault();
                  void handleSendMessage();
                }
              }}
              disabled={!ready || isRunning}
              placeholder={
                ready
                  ? 'Ask about GFD physics, C-grid stencils, or say "tune dt and run 50 steps"...'
                  : 'Connect an API key in BYOK Setup to chat (or run the Offline Tour above)...'
              }
              className="flex-1 resize-none rounded-lg border border-slate-700 bg-slate-950 px-2.5 py-2 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none disabled:opacity-60"
            />
            {isRunning ? (
              <button
                type="button"
                onClick={handleStopGeneration}
                title="Stop generation"
                className="inline-flex h-9 items-center gap-1 rounded-lg bg-rose-500 px-3 text-xs font-semibold text-slate-950 hover:bg-rose-400"
              >
                <Square className="h-3.5 w-3.5 fill-current" />
                Stop
              </button>
            ) : (
              <button
                type="button"
                onClick={() => void handleSendMessage()}
                disabled={!ready || !input.trim()}
                title="Send message (Enter)"
                className="inline-flex h-9 items-center gap-1 rounded-lg bg-cyan-500 px-3 text-xs font-semibold text-slate-950 hover:bg-cyan-400 disabled:cursor-not-allowed disabled:opacity-40"
              >
                <Send className="h-3.5 w-3.5" />
                Send
              </button>
            )}
          </div>
        </footer>
      )}
    </aside>
  );
}
