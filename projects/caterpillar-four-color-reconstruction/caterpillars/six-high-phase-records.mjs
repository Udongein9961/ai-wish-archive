import { readJsonlObjects } from './read-jsonl-objects.mjs';

const resolvedModes = new Set(['affine', 'center', '2', '3', '5', '7', '13']);
const isCount = value => Number.isSafeInteger(value) && value >= 0;

export function highPhaseFlags(phase) {
  const [a, b, c, d, e, f] = phase;
  const palindromic = a === f && b === e && c === d;
  const swapped = !palindromic && (a + c + e - b - d - f) % 12 === 0;
  return { palindromic, swapped };
}

function candidateKey(record, location, source) {
  const { phase, modes } = record;
  if (!Array.isArray(phase) || phase.length !== 6 ||
      phase.some(n => !Number.isInteger(n) || n < 7 || n > 18)) {
    throw new Error(`${location}: phase must contain six integer representatives from 7 through 18`);
  }
  const label = `${location}: phase ${JSON.stringify(phase)}`;
  const { palindromic, swapped } = highPhaseFlags(phase);
  if (record.palindromic !== palindromic) {
    throw new Error(`${label}: palindromic must be ${palindromic}`);
  }
  if ((source === 'rank' || Object.hasOwn(record, 'swapped')) && record.swapped !== swapped) {
    throw new Error(`${label}: swapped must be ${swapped}`);
  }
  if (source === 'polar' || source === 'hensel' || Object.hasOwn(record, 'modes')) {
    const expected = swapped ? 2 : 1;
    if (!Array.isArray(modes) || modes.length !== expected) {
      const actual = Array.isArray(modes) ? modes.length : 'missing or not an array';
      throw new Error(`${label}: expected ${expected} directions in modes, got ${actual}`);
    }
    const pendingMode = palindromic ? 'palindromic' : 'open';
    for (const [index, mode] of modes.entries()) {
      if (mode !== pendingMode && !resolvedModes.has(mode)) {
        throw new Error(`${label}: invalid mode at direction ${index + 1}: ${JSON.stringify(mode)}`);
      }
    }
    if (!modes.includes(pendingMode)) throw new Error(`${label}: modes contains no pending direction`);
  }
  const i = phase.findIndex((n, j) => n !== phase[5 - j]);
  const canonical = i < 0 || phase[i] < phase[5 - i] ? phase : phase.toReversed();
  return JSON.stringify(canonical);
}

function summaryCount(record, location, source) {
  const key = source === 'rank' || (source === 'diagnostic' && !Object.hasOwn(record, 'remaining'))
    ? 'open' : 'remaining';
  const count = record[key];
  if (!isCount(record.types) || !isCount(count) || count > record.types) {
    throw new Error(`${location}: invalid ${source} summary (expected valid types and ${key} counts)`);
  }
  if (source === 'rank' && (!isCount(record.total) || record.total > 11)) {
    throw new Error(`${location}: rank summary total must be an integer from 0 through 11`);
  }
  return count;
}

// Validate the entire handoff before any candidate is processed. The unique
// key represents one reversal class, even when several files are supplied.
export function readHighPhaseFiles(paths, source, replayModes) {
  const seen = new Map();
  return paths.map(path => {
    const candidates = [], summaries = [];
    const rankCandidates = new Map(), rankSummaries = new Map();
    let expected = 0, summaryLocation;
    for (const { record, location } of readJsonlObjects(path)) {
      if (Object.hasOwn(record, 'phase')) {
        const key = candidateKey(record, location, source);
        if (seen.has(key)) {
          throw new Error(`${location}: duplicate phase ${key} (first seen at ${seen.get(key)})`);
        }
        seen.set(key, location);
        if (source === 'rank') {
          const total = record.phase.reduce((sum, n) => sum + n, 0) % 12;
          const entry = rankCandidates.get(total) ?? { count: 0, location, key };
          entry.count++;
          rankCandidates.set(total, entry);
        }
        if (replayModes && record.modes) {
          const modes = replayModes(record.phase);
          if (!record.modes.every((mode, i) => mode === modes[i])) {
            throw new Error(`${location}: phase ${key}: Polar replay expected modes ${JSON.stringify(modes)}, got ${JSON.stringify(record.modes)}`);
          }
        }
        candidates.push(record);
      } else {
        const count = summaryCount(record, location, source);
        expected += count;
        if (source === 'rank') {
          const previous = rankSummaries.get(record.total)?.count ?? 0;
          rankSummaries.set(record.total, { count: previous + count, location });
        }
        summaryLocation = location;
        summaries.push(record);
      }
    }
    if (rankSummaries.size) {
      for (const [total, { location, key }] of rankCandidates) {
        if (!rankSummaries.has(total)) {
          throw new Error(`${location}: phase ${key} belongs to undeclared rank partition ${total}`);
        }
      }
      for (const [total, { count, location }] of rankSummaries) {
        const actual = rankCandidates.get(total)?.count ?? 0;
        if (actual !== count) {
          throw new Error(`${location}: upstream summary for partition ${total} expected ${count} types, read ${actual}`);
        }
      }
    }
    if (summaryLocation && candidates.length !== expected) {
      throw new Error(`${summaryLocation}: upstream summary expected ${expected} types, read ${candidates.length}`);
    }
    return { path, candidates, summaries };
  });
}
