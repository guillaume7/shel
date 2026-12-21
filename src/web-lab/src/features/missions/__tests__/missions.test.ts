import { describe, expect, it } from 'vitest';
import {
  GUIDED_MISSIONS,
  loadMissionProgress,
  reportMissionAchievement,
  resetMissionProgress,
} from '../index';

describe('SHEL v5.2 Interactive Guided GFD Lab Missions', () => {
  it('defines 6 ordered progressive missions with unique IDs and valid lexicon links', () => {
    expect(GUIDED_MISSIONS).toHaveLength(6);
    const ids = new Set(GUIDED_MISSIONS.map((m) => m.id));
    expect(ids.size).toBe(6);
    for (let i = 0; i < GUIDED_MISSIONS.length; i += 1) {
      expect(GUIDED_MISSIONS[i].order).toBe(i + 1);
      expect(GUIDED_MISSIONS[i].steps.length).toBeGreaterThanOrEqual(3);
      expect(GUIDED_MISSIONS[i].lexiconId.length).toBeGreaterThan(2);
    }
  });

  it('records and resets mission achievements cleanly in browser storage', () => {
    resetMissionProgress();
    expect(Object.keys(loadMissionProgress())).toHaveLength(0);

    reportMissionAchievement('mission-4dvar-reconstruct', 'Cost J 99.1%↓');
    const prog = loadMissionProgress();
    expect(prog['mission-4dvar-reconstruct']?.metricSummary).toBe('Cost J 99.1%↓');

    resetMissionProgress();
    expect(Object.keys(loadMissionProgress())).toHaveLength(0);
  });
});
