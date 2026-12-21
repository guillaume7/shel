/**
 * Persistent progress bridge for SHEL v5.2 Interactive Guided GFD Lab Missions.
 * Workspaces (Live Lab, DA / Adjoint Studio) call `reportMissionAchievement(...)`
 * whenever a user achieves a mission's physical/numerical objective live!
 */

export type MissionId =
  | 'mission-flather-obc'
  | 'mission-geostrophic-adjust'
  | 'mission-snowball-hysteresis'
  | 'mission-enkf-osse'
  | 'mission-adjoint-leak'
  | 'mission-4dvar-reconstruct'
  | 'mission-planetary-enkf';

export interface MissionCompletionRecord {
  id: MissionId;
  completedAt: string;
  metricSummary: string;
}

const STORAGE_KEY = 'shel-guided-missions-v1';
const EVENT_NAME = 'shel-mission-progress';

export function loadMissionProgress(): Record<string, MissionCompletionRecord> {
  if (typeof window === 'undefined') return {};
  try {
    const raw = window.localStorage.getItem(STORAGE_KEY);
    if (!raw) return {};
    const parsed = JSON.parse(raw);
    return parsed && typeof parsed === 'object' ? parsed : {};
  } catch {
    return {};
  }
}

export function reportMissionAchievement(id: MissionId, metricSummary: string): void {
  if (typeof window === 'undefined') return;
  const current = loadMissionProgress();
  if (current[id]?.metricSummary === metricSummary) return;
  const next: Record<string, MissionCompletionRecord> = {
    ...current,
    [id]: {
      id,
      completedAt: new Date().toISOString(),
      metricSummary,
    },
  };
  try {
    window.localStorage.setItem(STORAGE_KEY, JSON.stringify(next));
  } catch {
    // Ignore storage quota errors
  }
  window.dispatchEvent(new CustomEvent(EVENT_NAME, { detail: next }));
}

export function resetMissionProgress(): void {
  if (typeof window === 'undefined') return;
  try {
    window.localStorage.removeItem(STORAGE_KEY);
  } catch {
    // Ignore
  }
  window.dispatchEvent(new CustomEvent(EVENT_NAME, { detail: {} }));
}

export function subscribeMissionProgress(
  cb: (progress: Record<string, MissionCompletionRecord>) => void,
): () => void {
  if (typeof window === 'undefined') return () => {};
  const handler = () => cb(loadMissionProgress());
  window.addEventListener(EVENT_NAME, handler);
  window.addEventListener('storage', handler);
  return () => {
    window.removeEventListener(EVENT_NAME, handler);
    window.removeEventListener('storage', handler);
  };
}
