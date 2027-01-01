// Replay all C(8,4) interleavings. Each type keeps its own internal dose list.
import assert from 'node:assert/strict';
import './model.js';
const {mass, pulse, run, topShares} = GrowthOrder;

function* words(a, b, prefix = '') {
  if (!a && !b) yield prefix;
  if (a) yield* words(a - 1, b, prefix + 'A');
  if (b) yield* words(a, b - 1, prefix + 'B');
}
const schedules = [...words(4, 4)];
assert.equal(new Set(schedules).size, 70);
const seed = 0x15ea5e;
let state = seed;
function rand() {
  state = (Math.imul(state, 1664525) + 1013904223) >>> 0;
  return state / 2 ** 32;
}
function split(total) {
  const weights = Array.from({length: 4}, () => 10 ** (3 * rand()));
  const sum = weights.reduce((x, y) => x + y);
  return weights.map(v => total * v / sum);
}

let maxError = 0, maxExcess = 0, rankChecks = 0, trials = 0;
function experiment(radii, [high, low], doseA, doseB) {
  const start = mass(radii);
  const A = {length: high, dose: doseA};
  const B = {length: low, dose: doseB};
  const upper = topShares(run(radii, [A, B]));
  const lower = topShares(run(radii, [B, A]));
  const doses = {A: split(doseA), B: split(doseB)};
  const lengths = {A: high, B: low};

  for (const order of schedules) {
    const next = {A: 0, B: 0};
    let total = start;
    let r = radii;
    for (const type of order) {
      const dose = doses[type][next[type]++];
      r = pulse(r, dose, lengths[type]);
      total += dose;
      const err = Math.abs(mass(r) - total) / total;
      maxError = Math.max(maxError, err);
      assert.ok(err < 1e-11, `mass drift in pool ${trials}, ${order}`);
    }
    const measured = topShares(r);
    for (let k = 0; k < radii.length - 1; k++) {
      const excess = Math.max(measured[k] - upper[k], lower[k] - measured[k]);
      maxExcess = Math.max(maxExcess, excess);
      rankChecks++;
      assert.ok(excess < 1e-11, `bound failed in pool ${trials}, ${order}, top ${k + 1}`);
    }
  }
  trials++;
}

// Limit laws, mixed limits and finite reaction kinetics. Four decades of seed radii.
for (const lengths of [[Infinity, 0], [Infinity, 2], [4, 0], [4, 0.2]]) {
  for (const n of [2, 3, 5, 12, 24]) {
    for (let j = 0; j < 24; j++) {
      const radii = Array.from({length: n}, () => 10 ** (4 * rand() - 2));
      const start = mass(radii);
      experiment(radii, lengths, start * 10 ** (4 * rand() - 2), start * 10 ** (4 * rand() - 2));
    }
  }
}
experiment(Array.from({length: 1024}, () => 0.1 + rand() ** 4), [Infinity, 0], 600, 600);
console.log({seed, pools: trials, histories: trials * schedules.length, rankChecks, maxError, maxExcess});

for (const radii of [[1, 2], [...Array(9).fill(1), 6]]) {
  const dose = (radii.length === 2 ? 1 : 4) * mass(radii);
  for (const order of ['AB', 'BA']) {
    const final = run(radii, [...order].map(t => ({length: t === 'A' ? Infinity : 0, dose})));
    console.log({seeds: radii.length, dose, order, min: Math.min(...final), max: Math.max(...final),
      finalMass: mass(final), largestShare: topShares(final)[0]});
  }
}
