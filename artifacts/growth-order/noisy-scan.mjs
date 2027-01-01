// Deterministic out-of-sample scan. These controls and the measurement grid
// are generated before decoding. Only one grain per population is measured.
import assert from 'node:assert/strict';
import {peel} from './rays.mjs';
import {grow} from './shield.mjs';
import {path, partitions} from './complements.mjs';
let state = 0x1a71a;
const rand = () => (state = (Math.imul(1664525, state) + 1013904223) >>> 0) / 2 ** 32;
let maxCut = 0,
  maxEdge = 0,
  minThickness = Infinity,
  intervalErrors = 0;
const n = 128;
let failures = 0,
  words = 0;
for (let j = 0; j < 64; j++) {
  const sim = {
    x: [-7 - rand(), 0, 7 + rand()],
    r: [0.9 + rand() * 0.3, 1.25 + rand() * 0.35, 1.7 + rand() * 0.3],
    dose: 30 + rand() * 20,
  };
  const i = j % 3;
  const k = 1 + (Math.floor(j / 2) % 7);
  const w = Array.from({length: k}, (_, m) => ((j + m) % 2 ? 'A' : 'B')).join('');
  const parts = Array.from({length: k}, () => 0.4 + rand());
  const total = parts.reduce((a, b) => a + b);
  let cum = 0;
  const cuts = parts.slice(0, -1).map((a) => (cum += a / total));
  const h = grow(sim, w, partitions(cuts), {degree: 10, steps: 24});
  const core = sim.r[i],
    maximum = Math.cbrt(sim.dose + core ** 3);
  const ref = h.layers.slice(1, w.at(-1) === 'A' ? k + 1 : k).map((r) => r[i]);
  minThickness = Math.min(minThickness, ...h.layers.slice(1).map((l, m) => l[i] - h.layers[m][i]));
  const p = Array.from({length: n}, (_, z) => core + ((maximum - core) * (n - z - 1)) / n);
  const y = p.map((b) => Number(Math.max(0, path(h, i, b) + 0.0005 * (2 * rand() - 1)).toFixed(3)));
  try {
    const t = peel(sim, i, p, y, 0.001000001);
    if (t.word !== w) throw new Error('wrong program ' + t.word);
    maxEdge = Math.max(maxEdge, 0, ...ref.map((v, k) => Math.abs(v - t.r[k])));
    maxCut = Math.max(maxCut, 0, ...cuts.map((v, k) => Math.abs(v - t.cuts[k])));
    if (!t.bounds.every(([l, u], j) => l <= ref[j] && ref[j] <= u)) intervalErrors++;
    words++;
  } catch (e) {
    console.log(j, w, e.message);
    failures++;
  }
}
console.log({words, maxEdge, maxCut, intervalErrors, failures, minThickness});
assert.equal(failures, 0);
assert.equal(words, 64);
assert.equal(intervalErrors, 0);
assert.ok(maxCut < 0.0001 && maxEdge < 0.0001);
