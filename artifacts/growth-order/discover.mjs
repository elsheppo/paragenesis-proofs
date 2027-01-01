// Find the programs from geometry and the number of observations alone.
// Write a fixture on stdout. No use of the frozen answer or its switches.
import {shoot, example, norm, twins, path, disagreement} from './complements.mjs';
import assert from 'node:assert/strict';

function find(diameters) {
  let cuts;
  for (const [degree, steps] of [
    [5, 6],
    [10, 20],
    [15, 48],
    [19, 112],
  ]) {
    const t = shoot(example, cuts, {degree, steps, diameters, tolerance: 3e-15});
    console.error({diameters, degree, steps, largestResidual: norm(t.all)});
    cuts = t.cuts;
  }
  return cuts;
}
const six = find(false),
  cuts = find(true);
const validation = {degree: 24, steps: 224};
const t = twins(example, cuts, validation);
const {first, second} = t;
assert.ok(norm(t.all) < 1e-10);
for (let i = 0; i < 3; i++) assert.ok(Math.abs(path(first, i) - path(second, i)) < 1e-11);
console.error('swapped volume', disagreement(t));
const data = {...example, six, cuts, validation, first: first.layers, second: second.layers};
console.log(JSON.stringify(data, null, 2));
