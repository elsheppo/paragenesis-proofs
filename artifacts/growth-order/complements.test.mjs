import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {shoot, example, twins, norm, disagreement, path, partitions} from './complements.mjs';
const f = JSON.parse(
  readFileSync(new URL('./rust-complements/complementary_growth.json', import.meta.url))
);
const sum = (a) => a.reduce((s, x) => s + x, 0);
const gap = (a, b) => norm(a.map((z, i) => z - b[i]));
const rayGap = (t, p) => Math.abs(path(t.first, 2, p) - path(t.second, 2, p));

test('all allocations of the total dose exclude contact, even with the common cap', () => {
  assert.deepEqual(example, {x: f.x, r: f.r, dose: f.dose});
  for (let i = 0; i < 3; i++)
    for (let j = 0; j < i; j++) {
      const maxSum = 2 * Math.cbrt((f.dose + f.r[i] ** 3 + f.r[j] ** 3) / 2);
      assert.ok(Math.abs(f.x[i] - f.x[j]) > maxSum + 0.24);
    }
});

test('rediscover both complementary controls from untuned switch times', () => {
  for (const diameters of [false, true]) {
    const result = shoot(example, undefined, {diameters, steps: 6, degree: 5, tolerance: 1e-13});
    assert.ok(norm(result.all) < 1e-10);
    assert.ok(gap(result.cuts, diameters ? f.cuts : f.six) < 0.0001);
    assert.ok(Math.min(...partitions(result.cuts)) > 0.02);
  }
});

test('a seventh pulse also hides the difference along every diameter', () => {
  const six = twins(f, f.six, {degree: 18, steps: 120});
  assert.ok(norm(six.all) < 1e-10);
  assert.ok(rayGap(six, 0) > 7e-6);
  const t = twins(f, f.cuts, f.validation);
  assert.ok(norm(t.all) < 1e-10);
  for (const key of ['first', 'second']) {
    const p = t[key];
    assert.ok(Math.abs(sum(p.A) - 22.5) < 1e-10);
    assert.ok(Math.abs(sum(p.B) - 22.5) < 1e-10);
    assert.ok(gap(p.layers.flat(), f[key].flat()) < 1e-11);
    for (let j = 0; j < p.word.length; j++) {
      const previous = p.layers[j],
        next = p.layers[j + 1];
      assert.ok(next.every((r, i) => r > previous[i]));
      const captured = GrowthOrder.mass(next) - GrowthOrder.mass(previous);
      assert.ok(Math.abs(captured - f.dose * t.portions[j]) < 1e-10);
      assert.notEqual(t.first.word[j], t.second.word[j]);
    }
  }
  let central = 0;
  for (const phase of ['A', 'B'])
    for (let i = 0; i < 3; i++)
      central = Math.max(central, Math.abs(path(t.first, i, 0, phase) - path(t.second, i, 0, phase)));
  assert.ok(central < 1e-11);
  assert.ok(rayGap(t, 2.56) > 1.73);
  const swapped = sum(disagreement(t));
  const ceiling = 2 * sum(t.first.A.map((v, i) => Math.min(v, t.first.B[i])));
  assert.ok(Math.abs(swapped / 45 - 0.943160676307) < 1e-9);
  assert.ok(swapped <= ceiling && swapped / ceiling > 0.9994);
  console.log({
    inventory: norm(t.all),
    radii: gap(t.first.final, t.second.final),
    central,
    offAxis: [path(t.first, 2, 2.56), path(t.second, 2, 2.56)],
    swapped,
    ceiling,
  });
});

test('controls distinguish equal budgets from the solved timing', () => {
  const moved = f.cuts.slice();
  moved[0] += 0.003;
  moved[1] += 0.003; // preserves both total amounts exactly
  const t = twins(f, moved, {degree: 12, steps: 48});
  assert.ok(Math.abs(sum(t.first.A) - sum(t.second.A)) < 1e-10);
  assert.ok(norm(t.all) > 1e-4);
  assert.ok(rayGap(t, 0) > 1e-5);
  assert.deepEqual(disagreement({first: t.first, second: t.first}), [0, 0, 0]);
  assert.throws(() => twins(f, [0.8, 0.3]), RangeError);
  console.log({shiftedInventory: norm(t.all), shiftedCentral: rayGap(t, 0)});
});
