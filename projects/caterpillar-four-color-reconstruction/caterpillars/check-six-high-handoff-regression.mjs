import assert from 'node:assert/strict';
import { spawnSync } from 'node:child_process';
import { mkdirSync, mkdtempSync, writeFileSync } from 'node:fs';
import { join, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const tooling = resolve('.tooling');
mkdirSync(tooling, { recursive: true });
const directory = mkdtempSync(join(tooling, 'six-high-handoff-'));
const env = { ...process.env, SIX_SPINE_RESIDUALS: '1', SIX_SPINE_PRIMES: '37' };
delete env.SIX_SPINE_REQUIRE_CLOSED;
delete env.SIX_SPINE_EXPECTED_TYPES;

function fixture(name, records, prefix = '') {
  const path = join(directory, `${name}.jsonl`);
  writeFileSync(path, prefix + records.map(record => JSON.stringify(record)).join('\r\n') + '\r\n');
  return path;
}

function run(stage, path, expectedError) {
  const script = fileURLToPath(new URL(`./check-six-high-${stage}.mjs`, import.meta.url));
  const stageEnv = stage === 'same-charts'
    ? { ...env, SIX_SPINE_REQUIRE_CLOSED: '1', SIX_SPINE_EXPECTED_TYPES: '1' }
    : env;
  const result = spawnSync(process.execPath, [script, path], { encoding: 'utf8', env: stageEnv });
  if (result.error) throw result.error;
  if (expectedError) {
    assert.equal(result.status, 1, result.stderr);
    assert.equal(result.stdout, '');
    assert.match(result.stderr, expectedError);
    return;
  }
  assert.equal(result.status, 0, result.stderr);
  return result.stdout.trim().split(/\r?\n/).map(JSON.parse);
}

const phase = [8, 15, 15, 15, 13, 18];
const polarRecord = { phase, palindromic: false, swapped: true, modes: ['3', 'open'] };
const summary = { types: 1, remaining: 1 };
const polar = run('hensel-root', fixture('polar', [polarRecord, summary]));
assert.deepEqual(run('hensel-root', fixture('polar-bom-space', [polarRecord, summary], '\uFEFF \t')), polar);
assert.equal(polar.at(-1).remaining, 1);

const charts = run('same-charts', fixture('hensel', polar)).at(-1);
assert.deepEqual([charts.types, charts.modes, charts.remaining], [1, 1, 0]);

for (const [stage, record] of [['hensel-root', polarRecord], ['same-charts', polar[0]]]) {
  const exchanged = { ...record, modes: ['open', '3'] };
  run(stage, fixture(`exchanged-${stage}`, [exchanged, summary]),
    /Polar replay expected modes \["3","open"\], got \["open","3"\]/);
}

const fromPartitionTwo = { phase: [7, 11, 8, 7, 16, 13], palindromic: false, swapped: true };
run('same-polar', fixture('misplaced-rank', [fromPartitionTwo, { total: 0, types: 1, open: 1 }]),
  /belongs to undeclared rank partition 2/);

console.log(JSON.stringify({ directory, bomMatchesPlain: true, directionsChecked: 1,
  wrongPartitionRejected: true, exchangedDirectionLabelsRejected: true }));
