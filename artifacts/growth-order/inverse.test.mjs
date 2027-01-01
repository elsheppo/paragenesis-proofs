import assert from 'node:assert/strict';
import test from 'node:test';
import {recoverFour} from './recover.mjs';
import './model.js';

const {pulse} = GrowthOrder;
const p = (r, k) => r.reduce((sum, x) => sum + x ** k, 0);
function readings(r, dose = p(r, 3)) {
  return {p1: p(r, 1), p2: p(r, 2), p3: p(r, 3), dose, finalArea: p(pulse(r, dose, 0), 2)};
}
const left = [1, 4, 5, 8];
const right = [2, 2, 7, 7];

test('coating twins have the same mass curve and first diffusion slope', () => {
  for (const t of [0, 0.125, 1, 8, 20]) {
    const coated = r => r.map(x => x + t);
    for (const k of [1, 2, 3]) assert.equal(p(coated(left), k), p(coated(right), k));
  }
  assert.equal(1.5 * p(left, 1), 27);
  assert.ok(Math.abs(p(left, -1) / p(right, -1) - 49 / 40) < 1e-14);
  assert.ok(Math.abs(readings(left).finalArea - 188.01221629271106) < 1e-11);
  assert.ok(Math.abs(readings(right).finalArea - 188.26741313368558) < 1e-11);
});

test('reconstruct from aggregate readings, including ties and changes of units', () => {
  let maxError = 0;
  let cases = 0;
  for (let i = 1; i <= 10; i++) for (let j = i; j <= 10; j++)
    for (let k = j; k <= 10; k++) for (let l = k; l <= 10; l++) {
      const truth = [i, j, k, l];
      const estimated = recoverFour(readings(truth));
      estimated.forEach((x, n) => { maxError = Math.max(maxError, Math.abs(x - truth[n])); });
      cases++;
    }
  console.log({cases, maxError});
  assert.equal(cases, 715);
  assert.ok(maxError < 1e-7);
  for (const factor of [0.001, 1, 1000]) {
    const unknown = [0.6, 2.15, Math.PI, 6.37].map(r => r * factor);
    const estimated = recoverFour(readings(unknown, 91 * factor ** 3));
    estimated.forEach((x, i) => assert.ok(Math.abs(x - unknown[i]) < 1e-8 * factor));
  }
});

test('rounding can split equal grains or leave no feasible roots', () => {
  const full = readings(right);
  const rounded = decimals => ({...full, finalArea: Number(full.finalArea.toFixed(decimals))});
  const r = recoverFour(rounded(3));
  assert.ok(r[1] - r[0] > 0.09);
  assert.throws(() => recoverFour(rounded(2)), RangeError);
  assert.deepEqual(rounded(0), {...readings(left), finalArea: Math.round(readings(left).finalArea)});
});
