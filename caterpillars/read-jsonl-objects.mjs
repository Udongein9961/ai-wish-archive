import { readFileSync } from 'node:fs';

export function* readJsonlObjects(path) {
  const text = readFileSync(path, 'utf8').replace(/^\uFEFF/, '');
  const lines = text.split(/\r?\n/);
  for (const [index, line] of lines.entries()) {
    if (/^[ \t\r]*$/.test(line)) continue;
    const location = `${path}:${index + 1}`;
    let record;
    try {
      record = JSON.parse(line);
    } catch (error) {
      throw new Error(`${location}: invalid JSON: ${error.message}`, { cause: error });
    }
    if (!record || typeof record !== 'object' || Array.isArray(record)) {
      throw new Error(`${location}: expected a JSON object`);
    }
    yield { record, location };
  }
}
