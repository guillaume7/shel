/**
 * Public barrel exports for Stream X4 — Built-In Client-Side BYOK AI Assistant.
 */

export {
  AiAssistantDrawer,
  CHAT_HISTORY_STORAGE_KEY,
  QUICK_START_JOURNEYS,
  type AiAssistantDrawerProps,
  type AssistantDrawerTab,
} from './AiAssistantDrawer';

export {
  ProviderSettingsPanel,
  type ProviderSettingsPanelProps,
} from './ProviderSettingsPanel';

export { MarkdownMathRenderer } from './MarkdownMathRenderer';

export {
  runAgentLoop,
  type AgentLoopOptions,
  type AgentLoopResult,
  type ToolExecutionRecord,
} from './agentLoop';

export { buildAutoRagHits, buildSystemPrompt } from './systemPrompt';

export {
  OFFLINE_TOUR_STEPS,
  OfflineGuidedTourController,
  type OfflineTourStep,
  type ShelSpaceTab,
} from './OfflineGuidedTour';

export {
  LOCAL_VAULT_KEY,
  SAFE_MODE_STORAGE_KEY,
  SESSION_VAULT_KEY,
  clearAllKeys,
  isWebCryptoAvailable,
  loadProviderConfig,
  loadSafeModePreference,
  maskApiKey,
  saveProviderConfig,
  saveSafeModePreference,
  serializeSafeDebugInfo,
  type SafeDebugVaultInfo,
  type VaultLoadResult,
} from './keyVault';

export {
  PROVIDER_ADAPTERS,
  PROVIDER_LIST,
  ProviderCorsError,
  anthropicProvider,
  geminiProvider,
  getProviderAdapter,
  githubCopilotProvider,
  openaiCompatibleProvider,
  openaiProvider,
  sanitizeGeminiSchema,
  scrubSecret,
} from './providers';
