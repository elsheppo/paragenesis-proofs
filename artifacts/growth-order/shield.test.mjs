import {test} from 'node:test';
import assert from 'node:assert/strict';
import {flux, potential, grow} from './shield.mjs';
const {mass, topShares} = GrowthOrder;
const maxDiff = (a, b) => Math.max(...a.map((v, i) => Math.abs(v - b[i])));

// Independent bispherical-coordinate capacitance series at equal potentials.
// The focal length and two angular coordinates use only the pair geometry.
function pair(a, b, d) {
  const f = Math.sqrt((d * d - (a + b) ** 2) * (d * d - (a - b) ** 2)) / (2 * d);
  const alpha = Math.asinh(f / a),
    beta = Math.asinh(f / b);
  return [alpha, beta].map((theta) => {
    let q = 0;
    for (let k = 0; k < 200; k++) {
      const s = k * (alpha + beta);
      q += f * (1 / Math.sinh(theta + s) - 1 / Math.sinh(alpha + beta + s));
    }
    return q;
  });
}

test('pair capture agrees with a bispherical solution and an isolated grain', () => {
  assert.deepEqual(flux([3], [1.25]), [1.25]);
  let error = 0,
    cases = 0;
  for (const a of [0.5, 1, 2, 4])
    for (const b of [0.6, 1, 2.4])
      for (const s of [1.18, 1.6, 2, 4, 100]) {
        const d = (a + b) * s,
          exact = pair(a, b, d);
        const measured = flux([0, d], [a, b], 40);
        error = Math.max(error, maxDiff(measured, exact) / Math.max(a, b));
        cases++;
      }
  console.log({pairCases: cases, scaledError: error});
  assert.ok(error < 2e-12);
});

test('three-body harmonic field has the stated values on the actual boundaries', () => {
  const x = [-6.6, 0, 7.5],
    r = [2.7, 2.2, 2.95];
  const {q, coeff} = flux(x, r, 36, true);
  let defect = 0;
  for (let i = 0; i < x.length; i++)
    for (let j = 0; j <= 512; j++) {
      const t = (Math.PI * j) / 512;
      const u = potential(x, r, coeff, x[i] + r[i] * Math.cos(t), r[i] * Math.sin(t));
      defect = Math.max(defect, Math.abs(1 - u));
    }
  const reflected = flux(
    x.map((z) => 7 - z),
    r,
    24
  );
  console.log({sampledBoundaryDefect: defect});
  assert.ok(defect < 1e-12);
  assert.ok(maxDiff(q, reflected) < 1e-12);
  assert.ok(q.every((v, i) => v < r[i] && v > 0));
  assert.throws(() => flux([0, 2], [1, 1]), RangeError);
});

test('screening can reverse both nontrivial top sums, or erase the initial size advantage', () => {
  const sim = {x: [-6, 0, 6], r: [1, 1, 1], dose: 30};
  const compare = (w, n = 64, k = 14) => grow(sim, w, [0.5, 0.5], {degree: k, steps: n}).final;
  const ab = compare('AB'),
    ba = compare('BA');
  for (const end of [ab, ba]) assert.ok(Math.abs(mass(end) - 33) < 1e-11);
  const diff = topShares(ba).map((v, i) => v - topShares(ab)[i]);
  const refined = maxDiff(ab, compare('AB', 128, 22)) + maxDiff(ba, compare('BA', 128, 22));
  console.log({AB: topShares(ab), BA: topShares(ba), refined});
  assert.ok(diff[0] > 0.0025 && diff[1] > 0.005 && refined < 1e-6);
  sim.r = [1, 1.13, 1];
  const first = compare('AB'),
    second = compare('BA');
  assert.ok(first[1] > first[0] && second[1] < second[0]);
  assert.throws(() => grow({x: [0, 3], r: [1, 1], dose: 30}, 'A', [1]), RangeError);
});

test('outer gap ratio tends to the first-order prediction', () => {
  const ratio = (d) => {
    const sim = {x: [-d, 0, d], r: [1, 1, 1], dose: 30};
    const gap = (word) => {
      const y = grow(sim, word, [0.5, 0.5], {degree: 12, steps: 64}).final;
      return y[0] - y[1];
    };
    return gap('BA') / gap('AB');
  };
  const predicted = Math.cbrt(11 / 6),
    actual = ratio(50_000);
  assert.ok(Math.abs(predicted - actual) < 1.2e-5);
  assert.ok(Math.abs(predicted - actual) < Math.abs(predicted - ratio(5000)) / 9);
});
