/**
 * BYOK Multi-Provider Setup Panel (`ProviderSettingsPanel.tsx`).
 *
 * Dark-ocean Tailwind UI allowing users to:
 * - Select among Gemini, OpenAI/Codex, Anthropic Claude, GitHub Models/Copilot, or Custom OpenAI-Compatible
 * - Enter masked API key & optional Relay / Custom Base URL
 * - Dynamically discover models available to their token via live provider API calls
 * - Choose ephemeral sessionStorage vs opt-in localStorage + optional WebCrypto AES-GCM passphrase lock
 * - Toggle Safe Mode and clear all saved keys in one click
 */

import { useState } from 'react';
import {
  AlertTriangle,
  Check,
  ExternalLink,
  Eye,
  EyeOff,
  KeyRound,
  Lock,
  RefreshCw,
  Shield,
  ShieldCheck,
  Trash2,
  Unlock,
} from 'lucide-react';
import type { ModelDescriptor, ProviderConfig, ProviderId } from '../../contracts/aiProvider';
import { isWebCryptoAvailable } from './keyVault';
import { getProviderAdapter, PROVIDER_LIST, ProviderCorsError } from './providers';

export interface ProviderSettingsPanelProps {
  config: ProviderConfig | null;
  vaultLocked?: {
    provider: ProviderId;
    model: string;
    storageMode: 'session' | 'local';
  } | null;
  safeMode: boolean;
  onSafeModeChange: (enabled: boolean) => void;
  onSaveConfig: (config: ProviderConfig, options?: { passphrase?: string }) => Promise<void>;
  onUnlockVault?: (passphrase: string) => Promise<void>;
  onClearKeys: () => void;
  onReadyToChat?: () => void;
}

const DEFAULT_MODEL_HINTS: Record<ProviderId, string> = {
  gemini: 'gemini-2.5-flash',
  openai: 'gpt-4.1',
  anthropic: 'claude-sonnet-4-20250514',
  github_models: 'openai/gpt-4.1',
  openai_compatible: 'llama3.2',
};

export function ProviderSettingsPanel({
  config,
  vaultLocked,
  safeMode,
  onSafeModeChange,
  onSaveConfig,
  onUnlockVault,
  onClearKeys,
  onReadyToChat,
}: ProviderSettingsPanelProps) {
  const [provider, setProvider] = useState<ProviderId>(
    config?.provider ?? vaultLocked?.provider ?? 'gemini',
  );
  const [apiKey, setApiKey] = useState<string>(config?.apiKey ?? '');
  const [showKey, setShowKey] = useState(false);
  const [baseUrl, setBaseUrl] = useState<string>(config?.baseUrl ?? '');
  const [model, setModel] = useState<string>(
    config?.model ?? vaultLocked?.model ?? DEFAULT_MODEL_HINTS[config?.provider ?? 'gemini'],
  );
  const [storageMode, setStorageMode] = useState<'session' | 'local'>(
    config?.storageMode ?? vaultLocked?.storageMode ?? 'session',
  );

  // Optional WebCrypto passphrase lock
  const [usePassphrase, setUsePassphrase] = useState(false);
  const [passphrase, setPassphrase] = useState('');
  const [unlockPassphrase, setUnlockPassphrase] = useState('');
  const [unlockError, setUnlockError] = useState<string | null>(null);
  const [unlocking, setUnlocking] = useState(false);

  // Live model discovery state
  const [models, setModels] = useState<ModelDescriptor[]>([]);
  const [discovering, setDiscovering] = useState(false);
  const [discoveryError, setDiscoveryError] = useState<string | null>(null);
  const [corsRelaySuggestion, setCorsRelaySuggestion] = useState<string | null>(null);

  const [saveMessage, setSaveMessage] = useState<string | null>(null);
  const [saving, setSaving] = useState(false);

  const adapter = getProviderAdapter(provider);
  const webCryptoSupported = isWebCryptoAvailable();

  const handleSelectProvider = (nextProvider: ProviderId) => {
    setProvider(nextProvider);
    setModels([]);
    setDiscoveryError(null);
    setCorsRelaySuggestion(null);
    setSaveMessage(null);
    if (config && config.provider === nextProvider) {
      setModel(config.model);
      setBaseUrl(config.baseUrl ?? '');
    } else {
      setModel(DEFAULT_MODEL_HINTS[nextProvider]);
      setBaseUrl(nextProvider === 'openai_compatible' ? getProviderAdapter(nextProvider).defaultBaseUrl : '');
    }
  };

  const handleDiscoverModels = async () => {
    setDiscovering(true);
    setDiscoveryError(null);
    setCorsRelaySuggestion(null);
    try {
      const discovered = await adapter.listModels(apiKey, baseUrl.trim() || undefined);
      setModels(discovered);
      if (discovered.length === 0) {
        setDiscoveryError('Connected successfully, but no compatible chat models were returned.');
      } else {
        const preferred = discovered.find((m) => m.recommended) ?? discovered[0];
        if (!discovered.some((m) => m.id === model)) {
          setModel(preferred.id);
        }
      }
    } catch (err) {
      if (err instanceof ProviderCorsError) {
        setDiscoveryError(err.message);
        setCorsRelaySuggestion(err.suggestedRelayUrl);
      } else {
        setDiscoveryError(err instanceof Error ? err.message : 'Model discovery failed.');
      }
    } finally {
      setDiscovering(false);
    }
  };

  const handleSave = async () => {
    const trimmedModel = model.trim();
    if (!trimmedModel) {
      setDiscoveryError('Please choose or type a model ID before saving.');
      return;
    }
    if (provider !== 'openai_compatible' && !apiKey.trim()) {
      setDiscoveryError(`Please enter your ${adapter.displayName} API key.`);
      return;
    }
    if (usePassphrase && passphrase.trim().length < 4) {
      setDiscoveryError('Passphrase should be at least 4 characters (or disable passphrase lock).');
      return;
    }

    setSaving(true);
    setDiscoveryError(null);
    try {
      await onSaveConfig(
        {
          provider,
          apiKey: apiKey.trim(),
          model: trimmedModel,
          baseUrl: baseUrl.trim() || undefined,
          storageMode,
        },
        usePassphrase ? { passphrase: passphrase.trim() } : undefined,
      );
      setSaveMessage(
        usePassphrase
          ? `Encrypted & saved in ${storageMode}Storage`
          : `Saved in ${storageMode}Storage`,
      );
      setPassphrase('');
      window.setTimeout(() => setSaveMessage(null), 2800);
    } catch (err) {
      setDiscoveryError(err instanceof Error ? err.message : 'Unable to save key configuration.');
    } finally {
      setSaving(false);
    }
  };

  const handleUnlock = async () => {
    if (!onUnlockVault || !unlockPassphrase.trim()) return;
    setUnlocking(true);
    setUnlockError(null);
    try {
      await onUnlockVault(unlockPassphrase.trim());
      setUnlockPassphrase('');
    } catch (err) {
      setUnlockError(err instanceof Error ? err.message : 'Failed to unlock vault.');
    } finally {
      setUnlocking(false);
    }
  };

  const handleClear = () => {
    onClearKeys();
    setApiKey('');
    setModels([]);
    setDiscoveryError(null);
    setCorsRelaySuggestion(null);
    setSaveMessage('All saved keys wiped from browser storage.');
    window.setTimeout(() => setSaveMessage(null), 2600);
  };

  return (
    <div className="space-y-4 p-3 text-xs text-slate-200">
      {/* Zero-Server Privacy Banner */}
      <div className="flex items-start gap-2.5 rounded-lg border border-emerald-500/30 bg-emerald-950/30 p-2.5">
        <ShieldCheck className="mt-0.5 h-4 w-4 shrink-0 text-emerald-400" />
        <div className="space-y-0.5">
          <div className="font-semibold text-emerald-200">
            100% Client-Side BYOK — Zero SHEL Server Proxy
          </div>
          <p className="text-[11px] leading-relaxed text-emerald-100/80">
            Your API key stays strictly inside this browser&apos;s storage and is sent only directly
            to your chosen provider endpoint. Never logged or sent to telemetry.
          </p>
        </div>
      </div>

      {/* Encrypted Vault Unlock Card (when locked on page reload) */}
      {vaultLocked && (
        <div className="space-y-2 rounded-lg border border-amber-500/40 bg-amber-950/30 p-3">
          <div className="flex items-center gap-2 font-semibold text-amber-200">
            <Lock className="h-3.5 w-3.5" />
            <span>Encrypted Key Vault Locked ({vaultLocked.provider} / {vaultLocked.model})</span>
          </div>
          <p className="text-[11px] text-amber-100/80">
            Enter your passphrase to unlock your AES-GCM encrypted API key for this session.
          </p>
          <div className="flex gap-2">
            <input
              type="password"
              value={unlockPassphrase}
              onChange={(e) => setUnlockPassphrase(e.target.value)}
              onKeyDown={(e) => {
                if (e.key === 'Enter') void handleUnlock();
              }}
              placeholder="Vault passphrase..."
              className="flex-1 rounded-md border border-amber-500/40 bg-slate-950 px-2.5 py-1.5 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
            />
            <button
              type="button"
              onClick={() => void handleUnlock()}
              disabled={unlocking || !unlockPassphrase.trim()}
              className="inline-flex items-center gap-1 rounded-md bg-amber-500 px-3 py-1.5 font-semibold text-slate-950 hover:bg-amber-400 disabled:opacity-50"
            >
              <Unlock className="h-3.5 w-3.5" />
              {unlocking ? 'Unlocking...' : 'Unlock'}
            </button>
          </div>
          {unlockError && <p className="text-[11px] text-rose-300">{unlockError}</p>}
        </div>
      )}

      {/* Provider Selector Cards */}
      <div className="space-y-1.5">
        <label className="block text-[11px] font-semibold uppercase tracking-wider text-slate-400">
          1. Choose LLM Provider
        </label>
        <div className="grid grid-cols-1 gap-1.5 sm:grid-cols-2">
          {PROVIDER_LIST.map((item) => {
            const selected = item.id === provider;
            return (
              <button
                key={item.id}
                type="button"
                onClick={() => handleSelectProvider(item.id)}
                className={`flex flex-col items-start gap-1 rounded-lg border px-2.5 py-2 text-left transition ${
                  selected
                    ? 'border-cyan-400 bg-cyan-950/50 text-cyan-100 shadow-sm shadow-cyan-950/50'
                    : 'border-slate-800 bg-slate-900/70 text-slate-300 hover:border-slate-700 hover:bg-slate-800/70'
                }`}
              >
                <div className="flex w-full items-center justify-between gap-1">
                  <span className="font-semibold text-xs">{item.displayName}</span>
                  <span
                    className={`rounded px-1.5 py-0.5 text-[9px] font-mono uppercase ${
                      item.supportsDirectBrowserCors === 'native'
                        ? 'bg-emerald-500/15 text-emerald-300'
                        : 'bg-amber-500/15 text-amber-300'
                    }`}
                  >
                    {item.supportsDirectBrowserCors === 'native' ? 'Direct CORS' : 'Relay / Local'}
                  </span>
                </div>
                <span className="truncate font-mono text-[10px] text-slate-400">
                  {item.defaultBaseUrl.replace(/^https?:\/\//, '')}
                </span>
              </button>
            );
          })}
        </div>
      </div>

      {/* API Key Input */}
      <div className="space-y-1.5">
        <div className="flex items-center justify-between">
          <label
            htmlFor="shel-byok-apikey"
            className="text-[11px] font-semibold uppercase tracking-wider text-slate-400"
          >
            2. API Key / Token
          </label>
          <a
            href={adapter.docsUrl}
            target="_blank"
            rel="noreferrer"
            className="inline-flex items-center gap-1 text-[11px] text-cyan-400 hover:text-cyan-300"
          >
            Get key
            <ExternalLink className="h-3 w-3" />
          </a>
        </div>
        <div className="relative">
          <KeyRound className="pointer-events-none absolute left-2.5 top-2 h-3.5 w-3.5 text-slate-500" />
          <input
            id="shel-byok-apikey"
            type={showKey ? 'text' : 'password'}
            value={apiKey}
            onChange={(e) => setApiKey(e.target.value)}
            autoComplete="off"
            spellCheck={false}
            placeholder={adapter.keyPlaceholder}
            className="w-full rounded-md border border-slate-700 bg-slate-950 py-1.5 pl-8 pr-8 font-mono text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
          />
          <button
            type="button"
            onClick={() => setShowKey((prev) => !prev)}
            title={showKey ? 'Hide key' : 'Show key'}
            className="absolute right-2 top-1.5 rounded p-0.5 text-slate-400 hover:text-slate-200"
          >
            {showKey ? <EyeOff className="h-3.5 w-3.5" /> : <Eye className="h-3.5 w-3.5" />}
          </button>
        </div>
      </div>

      {/* Optional Custom / Relay Base URL */}
      <div className="space-y-1.5">
        <label
          htmlFor="shel-byok-baseurl"
          className="block text-[11px] font-semibold uppercase tracking-wider text-slate-400"
        >
          {provider === 'openai_compatible'
            ? '3. Endpoint Base URL'
            : provider === 'github_models'
              ? '3. Custom Relay Base URL (Optional for CORS)'
              : '3. Custom Base URL (Optional)'}
        </label>
        <input
          id="shel-byok-baseurl"
          type="url"
          value={baseUrl}
          onChange={(e) => setBaseUrl(e.target.value)}
          placeholder={
            provider === 'github_models'
              ? 'Default: https://models.github.ai (or http://127.0.0.1:8787/github)'
              : `Default: ${adapter.defaultBaseUrl}`
          }
          className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 font-mono text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
        />
      </div>

      {/* Dynamic Model Discovery */}
      <div className="space-y-2 rounded-lg border border-slate-800 bg-slate-900/60 p-2.5">
        <div className="flex items-center justify-between gap-2">
          <span className="text-[11px] font-semibold uppercase tracking-wider text-slate-300">
            4. Model Selection
          </span>
          <button
            type="button"
            onClick={() => void handleDiscoverModels()}
            disabled={discovering || (provider !== 'openai_compatible' && !apiKey.trim())}
            className="inline-flex items-center gap-1.5 rounded-md bg-cyan-500/20 px-2.5 py-1 text-[11px] font-semibold text-cyan-200 ring-1 ring-cyan-500/40 hover:bg-cyan-500/30 disabled:cursor-not-allowed disabled:opacity-50"
          >
            <RefreshCw className={`h-3 w-3 ${discovering ? 'animate-spin' : ''}`} />
            {discovering ? 'Discovering...' : 'Discover Available Models'}
          </button>
        </div>

        {models.length > 0 && (
          <select
            aria-label="Discovered models"
            value={model}
            onChange={(e) => setModel(e.target.value)}
            className="w-full rounded-md border border-cyan-500/40 bg-slate-950 px-2.5 py-1.5 font-mono text-xs text-cyan-100 focus:border-cyan-400 focus:outline-none"
          >
            {models.map((m) => (
              <option key={m.id} value={m.id}>
                {m.recommended ? '★ ' : ''}
                {m.label}
              </option>
            ))}
          </select>
        )}

        <input
          type="text"
          aria-label="Model identifier"
          value={model}
          onChange={(e) => setModel(e.target.value)}
          placeholder="Model ID (e.g., gemini-2.5-flash, gpt-4.1, claude-sonnet-4-20250514)"
          className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 font-mono text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
        />

        {models.length > 0 && (
          <p className="text-[11px] text-emerald-300">
            Found {models.length} live model{models.length === 1 ? '' : 's'} accessible to your key.
          </p>
        )}
      </div>

      {/* Error / CORS Fallback Relay Card */}
      {discoveryError && (
        <div className="space-y-2 rounded-lg border border-rose-500/40 bg-rose-950/30 p-2.5 text-[11px] text-rose-200">
          <div className="flex items-start gap-2">
            <AlertTriangle className="mt-0.5 h-3.5 w-3.5 shrink-0 text-rose-400" />
            <span>{discoveryError}</span>
          </div>
          {corsRelaySuggestion && (
            <div className="flex flex-wrap items-center gap-2 border-t border-rose-500/20 pt-2">
              <button
                type="button"
                onClick={() => setBaseUrl(corsRelaySuggestion)}
                className="rounded bg-slate-900 px-2 py-1 font-mono text-[10px] text-cyan-300 ring-1 ring-cyan-500/40 hover:bg-slate-800"
              >
                Use Relay: {corsRelaySuggestion}
              </button>
              <span className="font-mono text-[10px] text-slate-300">
                Run: npx shel-lab relay
              </span>
            </div>
          )}
        </div>
      )}

      {/* Storage Mode & Optional Passphrase Lock */}
      <div className="space-y-2.5 rounded-lg border border-slate-800 bg-slate-900/50 p-2.5">
        <div className="text-[11px] font-semibold uppercase tracking-wider text-slate-400">
          5. Storage &amp; Execution Safety
        </div>

        <div className="grid grid-cols-2 gap-1.5">
          <button
            type="button"
            onClick={() => setStorageMode('session')}
            className={`rounded-md border px-2 py-1.5 text-left text-[11px] transition ${
              storageMode === 'session'
                ? 'border-cyan-400 bg-cyan-950/40 text-cyan-100'
                : 'border-slate-800 bg-slate-950/60 text-slate-400 hover:text-slate-200'
            }`}
          >
            <div className="font-semibold">Ephemeral Session</div>
            <div className="text-[10px] opacity-80">sessionStorage (clears on close)</div>
          </button>
          <button
            type="button"
            onClick={() => setStorageMode('local')}
            className={`rounded-md border px-2 py-1.5 text-left text-[11px] transition ${
              storageMode === 'local'
                ? 'border-cyan-400 bg-cyan-950/40 text-cyan-100'
                : 'border-slate-800 bg-slate-950/60 text-slate-400 hover:text-slate-200'
            }`}
          >
            <div className="font-semibold">Remember in Browser</div>
            <div className="text-[10px] opacity-80">localStorage (opt-in)</div>
          </button>
        </div>

        {webCryptoSupported && (
          <div className="space-y-1.5">
            <label className="flex cursor-pointer items-center gap-2 text-[11px] text-slate-300">
              <input
                type="checkbox"
                checked={usePassphrase}
                onChange={(e) => setUsePassphrase(e.target.checked)}
                className="rounded border-slate-600 bg-slate-950 text-cyan-500 focus:ring-cyan-500"
              />
              <Lock className="h-3 w-3 text-cyan-400" />
              <span>Encrypt key with passphrase (WebCrypto AES-256-GCM)</span>
            </label>
            {usePassphrase && (
              <input
                type="password"
                value={passphrase}
                onChange={(e) => setPassphrase(e.target.value)}
                placeholder="Choose a vault passphrase..."
                className="w-full rounded-md border border-slate-700 bg-slate-950 px-2.5 py-1.5 text-xs text-slate-100 placeholder-slate-500 focus:border-cyan-400 focus:outline-none"
              />
            )}
          </div>
        )}

        <label className="flex cursor-pointer items-start gap-2 border-t border-slate-800 pt-2 text-[11px] text-slate-300">
          <input
            type="checkbox"
            checked={safeMode}
            onChange={(e) => onSafeModeChange(e.target.checked)}
            className="mt-0.5 rounded border-slate-600 bg-slate-950 text-cyan-500 focus:ring-cyan-500"
          />
          <div>
            <div className="flex items-center gap-1 font-semibold text-slate-200">
              <Shield className="h-3 w-3 text-amber-400" />
              <span>Safe Mode (Confirm Reset / Preset Actions)</span>
            </div>
            <div className="text-[10px] text-slate-400">
              Pauses with Approve / Skip buttons before executing handles marked{' '}
              <code>requiresConfirmation</code>.
            </div>
          </div>
        </label>
      </div>

      {/* Action Buttons */}
      <div className="flex flex-wrap items-center gap-2">
        <button
          type="button"
          onClick={() => void handleSave()}
          disabled={saving}
          className="inline-flex flex-1 items-center justify-center gap-1.5 rounded-md bg-cyan-500 px-3 py-2 text-xs font-semibold text-slate-950 hover:bg-cyan-400 disabled:opacity-50"
        >
          <Check className="h-3.5 w-3.5" />
          {saving ? 'Saving...' : 'Save Provider Setup'}
        </button>

        {config && onReadyToChat && (
          <button
            type="button"
            onClick={onReadyToChat}
            className="rounded-md border border-cyan-500/40 bg-cyan-950/40 px-3 py-2 text-xs font-semibold text-cyan-200 hover:bg-cyan-900/50"
          >
            Open Chat
          </button>
        )}

        <button
          type="button"
          onClick={handleClear}
          title="Wipe all saved API keys from sessionStorage and localStorage"
          className="inline-flex items-center gap-1 rounded-md border border-rose-500/40 bg-rose-950/30 px-2.5 py-2 text-xs font-medium text-rose-300 hover:bg-rose-950/60"
        >
          <Trash2 className="h-3.5 w-3.5" />
          Clear Keys
        </button>
      </div>

      {saveMessage && (
        <div className="rounded-md border border-emerald-500/40 bg-emerald-950/40 px-2.5 py-1.5 text-[11px] text-emerald-200">
          {saveMessage}
        </div>
      )}
    </div>
  );
}
