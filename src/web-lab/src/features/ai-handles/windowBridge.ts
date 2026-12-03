/**
 * Browser Window Bridge for `window.__SHEL_LAB__`, `window.postMessage` RPC,
 * and progressive experimental WebMCP (`navigator.modelContext`) registration.
 */

import type { AiHandleResult, JsonSchema, ShelLabAiBridge } from '../../contracts';

export const SHEL_RPC_REQUEST_SOURCE = 'shel-ai-rpc' as const;
export const SHEL_RPC_REPLY_SOURCE = 'shel-ai-rpc-reply' as const;

export interface ShelRpcRequestMessage {
  source: typeof SHEL_RPC_REQUEST_SOURCE;
  id: string | number;
  handle: string;
  args?: Record<string, unknown>;
}

export interface ShelRpcReplyMessage {
  source: typeof SHEL_RPC_REPLY_SOURCE;
  id: string | number;
  result: AiHandleResult<unknown>;
}

interface ExperimentalWebMcpToolSpec {
  name: string;
  description: string;
  inputSchema: JsonSchema;
  execute: (args: Record<string, unknown>) => Promise<AiHandleResult<unknown>>;
}

interface ExperimentalModelContext {
  registerTool?: (tool: ExperimentalWebMcpToolSpec) => (() => void) | void;
  unregisterTool?: (name: string) => void;
}

type NavigatorWithModelContext = Navigator & {
  modelContext?: ExperimentalModelContext;
};

export interface MountWindowBridgeOptions {
  /** Optional explicit allowlist of message origins for cross-origin iframe RPC. */
  allowedOrigins?: string[];
  /** Enable progressive WebMCP `navigator.modelContext.registerTool` when available (default true). */
  enableWebMcp?: boolean;
}

function isRpcRequest(data: unknown): data is ShelRpcRequestMessage {
  if (!data || typeof data !== 'object') return false;
  const obj = data as Record<string, unknown>;
  return (
    obj.source === SHEL_RPC_REQUEST_SOURCE &&
    (typeof obj.id === 'string' || typeof obj.id === 'number') &&
    typeof obj.handle === 'string'
  );
}

function isAllowedOrigin(
  event: MessageEvent,
  allowedOrigins?: string[],
): boolean {
  if (typeof window === 'undefined') return false;
  if (event.source === window) return true;
  if (allowedOrigins && allowedOrigins.length > 0) {
    return allowedOrigins.includes(event.origin) || allowedOrigins.includes('*');
  }
  // Default: accept same-origin messages or empty origin (jsdom / file / sandboxed harness)
  return event.origin === '' || event.origin === window.location.origin;
}

/**
 * Mount `bridge` on `window.__SHEL_LAB__`, attach `postMessage` RPC handlers
 * (`shel-ai-rpc` -> `shel-ai-rpc-reply`), and progressively register handles with
 * experimental WebMCP (`navigator.modelContext`) when supported by the browser.
 *
 * Returns a disposer function that cleanly unmounts all listeners and registrations.
 */
export function mountWindowBridge(
  bridge: ShelLabAiBridge,
  options?: MountWindowBridgeOptions,
): () => void {
  if (typeof window === 'undefined') {
    return () => {};
  }

  window.__SHEL_LAB__ = bridge;

  const onMessage = async (event: MessageEvent) => {
    if (!isRpcRequest(event.data)) return;
    if (!isAllowedOrigin(event, options?.allowedOrigins)) return;

    const { id, handle, args } = event.data;
    let result: AiHandleResult<unknown>;
    try {
      if (handle === '__describe__') {
        result = { ok: true, data: bridge.describe() };
      } else if (handle === '__listHandles__') {
        result = { ok: true, data: bridge.listHandles() };
      } else {
        result = await bridge.invoke(handle, args);
      }
    } catch (err) {
      result = {
        ok: false,
        error: err instanceof Error ? err.message : String(err),
      };
    }

    const reply: ShelRpcReplyMessage = {
      source: SHEL_RPC_REPLY_SOURCE,
      id,
      result,
    };

    const targetOrigin = event.origin && event.origin !== 'null' ? event.origin : '*';
    const replyTarget =
      event.source && typeof (event.source as Window).postMessage === 'function'
        ? (event.source as Window)
        : window;

    try {
      replyTarget.postMessage(reply, targetOrigin);
    } catch {
      // Fallback for jsdom / restricted WindowProxy targets
      window.postMessage(reply, '*');
    }
  };

  window.addEventListener('message', onMessage);

  // Progressive experimental WebMCP registration (graceful no-op when unsupported)
  const webMcpDisposers: Array<() => void> = [];
  if (options?.enableWebMcp !== false && typeof navigator !== 'undefined') {
    const mc = (navigator as NavigatorWithModelContext).modelContext;
    if (mc && typeof mc.registerTool === 'function') {
      for (const desc of bridge.listHandles()) {
        try {
          const maybeDispose = mc.registerTool({
            name: desc.name,
            description: desc.description,
            inputSchema: desc.parameters,
            execute: (toolArgs) => bridge.invoke(desc.name, toolArgs),
          });
          if (typeof maybeDispose === 'function') {
            webMcpDisposers.push(maybeDispose);
          } else if (typeof mc.unregisterTool === 'function') {
            const toolName = desc.name;
            webMcpDisposers.push(() => {
              try {
                mc.unregisterTool?.(toolName);
              } catch {
                // Ignore browser teardown errors
              }
            });
          }
        } catch {
          // Graceful no-op if a browser rejects an individual tool registration
        }
      }
    }
  }

  return () => {
    window.removeEventListener('message', onMessage);
    for (const dispose of webMcpDisposers) {
      try {
        dispose();
      } catch {
        // Ignore teardown errors
      }
    }
    if (window.__SHEL_LAB__ === bridge) {
      delete window.__SHEL_LAB__;
    }
  };
}
