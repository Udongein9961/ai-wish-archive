import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { closeSync, mkdirSync, mkdtempSync, openSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';
import { readJsonlObjects } from './read-jsonl-objects.mjs';
import { readHighPhaseFiles } from './six-high-phase-records.mjs';

const partitions = process.argv.slice(2);
const totals = partitions.length ? partitions.map(Number) : Array.from({ length: 12 }, (_, i) => i);
const tooling = resolve('.tooling');
mkdirSync(tooling, { recursive: true });
const directory = mkdtempSync(join(tooling, 'six-spine-high-replay-'));
const env = { ...process.env, SIX_SPINE_RESIDUALS: '1' };

function runStage(script, name, args, summaryCount = 1, stageEnv = env) {
  const path = join(directory, `phase-${name}.jsonl`);
  const file = openSync(path, 'wx');
  try {
    const source = fileURLToPath(new URL(`./${script}.mjs`, import.meta.url));
    const result = spawnSync(process.execPath, [source, ...args], {
      stdio: ['ignore', file, 'inherit'], env: stageEnv,
    });
    if (result.error) throw result.error;
    assert.equal(result.status, 0, `${script} failed; output: ${path}`);
  } finally {
    closeSync(file);
  }
  const { candidates, summaries } = name === 'charts'
    ? { candidates: [], summaries: Array.from(readJsonlObjects(path), ({ record }) => record) }
    : readHighPhaseFiles([path], name)[0];
  assert.equal(summaries.length, summaryCount, `${name}: unexpected number of summaries`);
  return { path, summaries, typesWritten: candidates.length };
}

const rank = runStage('check-six-high-same-phases', 'rank', partitions, totals.length);
assert.deepEqual(rank.summaries.map(stats => stats.total), totals, 'rank: unexpected partitions');

const polar = runStage('check-six-high-same-polar', 'polar', [rank.path]);
assert.equal(polar.summaries[0].types, rank.typesWritten, 'polar: input count differs from rank output');

const hensel = runStage('check-six-high-hensel-root', 'hensel', [polar.path]);
assert.equal(hensel.summaries[0].types, polar.typesWritten, 'Hensel: input count differs from polar output');

const charts = runStage('check-six-high-same-charts', 'charts', [hensel.path], 1, {
  ...env, SIX_SPINE_PRIMES: '37', SIX_SPINE_REQUIRE_CLOSED: '1',
  SIX_SPINE_EXPECTED_TYPES: String(hensel.typesWritten),
});
const [final] = charts.summaries;
assert.equal(final.types, hensel.typesWritten, 'charts: input count differs from Hensel output');
assert.equal(final.remaining, 0, 'charts: unresolved types remain');

const representatives = rank.summaries.reduce((sum, stats) => sum + stats.types, 0);
const counts = [rank.typesWritten, polar.typesWritten, hensel.typesWritten, final.remaining];
if (!partitions.length) {
  assert.equal(representatives, 1_493_856, 'full replay: unexpected number of representatives');
  assert.deepEqual(counts, [10_785, 2_662, 125, 0], 'full replay: unexpected handoff counts');
}
console.log(JSON.stringify({ directory, totals, representatives, counts, chartsRead: final.types }));
