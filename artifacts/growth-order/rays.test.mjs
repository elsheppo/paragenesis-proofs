import test from 'node:test';
import assert from 'node:assert/strict';
import {readFileSync} from 'node:fs';
import {decode, peel, seven} from './rays.mjs';
import {path, example, twins, norm, initial, findSwitches} from './complements.mjs';
const f = JSON.parse(
  readFileSync(new URL('./rust-complements/complementary_growth.json', import.meta.url))
);
const gap = (a, b) => Math.max(0, ...a.map((x, j) => Math.abs(x - b[j])));
const tol = 2e-7;

test('one numbered grain alone suffices for either schedule at full precision', () => {
  let worst = 0,
    worstRounded = 0,
    failures = 0;
  for (let i = 0; i < 3; i++)
    for (const word of ['ABABABA', 'BABABAB']) {
      const h = {word, layers: f[word[0] === 'A' ? 'first' : 'second'], final: f.first[7]};
      const ps = seven.map((x) => x * f.r[i]),
        ys = ps.map((p) => path(h, i, p));
      const t = decode(example, i, ps, ys);
      assert.equal(t.word, word);
      assert.equal(t.cuts.length, 6);
      worst = Math.max(worst, gap(t.cuts, f.cuts));
      // Eight-decimal input often cannot be reconciled with exact ray data.
      try {
        const rounded = decode(
          example,
          i,
          ps,
          ys.map((y) => Number(y.toFixed(8)))
        );
        worstRounded = Math.max(worstRounded, gap(rounded.cuts, f.cuts));
      } catch (e) {
        if (!e.message.includes('No resolved program')) throw e;
        failures++;
      }
    }
  console.log({
    sevenRayWorstSwitchError: worst,
    eightDecimalFailures: failures,
    worstRounded: failures === 6 ? null : worstRounded,
  });
  assert.ok(worst < tol);
  assert.ok(failures > 0 || worstRounded > 1e-5);
});

test('two different schedules hide from six chosen rays and separate on the seventh', () => {
  const i = 2;
  const ps = seven.map((p) => p * example.r[i]);
  // Frozen switch vector from ray-collision.mjs. The seventh offset was
  // excluded both from finding and from selecting this root.
  const cuts = [
    0.0048100189239193136, 0.025030232130954295, 0.07913953749190938, 0.2045014338887705,
    0.45475594988570456, 0.8074137147282272,
  ];
  const t = twins(example, cuts, {degree: 24, steps: 224});
  const diff = ps.map((p) => path(t.first, i, p) - path(t.second, i, p));
  console.log({sixMax: norm(diff.slice(0, 6)), seventh: diff[6]});
  assert.ok(norm(diff.slice(0, 6)) < 1e-11 && diff[6] > 0.129);
  for (const h of [t.first, t.second]) {
    const reconstructed = decode(
      example,
      i,
      ps,
      ps.map((p) => path(h, i, p))
    );
    assert.equal(reconstructed.word, h.word);
    assert.ok(gap(reconstructed.cuts, cuts) < tol);
  }
  const low = findSwitches(
    initial(3, true).map((x) => x ** 1.6),
    (candidate) => {
      const pair = twins(example, candidate, {degree: 4, steps: 4});
      return ps.slice(0, 6).map((p) => path(pair.first, i, p) - path(pair.second, i, p));
    },
    {tolerance: 1e-12}
  );
  assert.ok(gap(cuts, low) < 1e-6);
});

test('48 rounded measurements from outside the core recover all six one-grain cases', () => {
  let worst = 0;
  for (const i of [0, 1, 2])
    for (const word of ['ABABABA', 'BABABAB']) {
      const h = {word, layers: f[word[0] === 'A' ? 'first' : 'second'], final: f.first[7]};
      const core = f.r[i],
        max = Math.cbrt(f.dose + core ** 3);
      const ps = Array.from({length: 48}, (_, j) => core + ((max - core) * (47 - j)) / 48);
      const ys = ps.map((b) => Number(path(h, i, b).toFixed(3)));
      const t = peel(example, i, ps, ys, 0.000500001);
      assert.equal(t.word, word);
      assert.equal(t.cuts.length, 6);
      worst = Math.max(worst, gap(t.cuts, f.cuts));
      assert.ok(t.bounds.every(([l, u], j) => l <= h.layers[j + 1][i] && h.layers[j + 1][i] <= u));
    }
  console.log({rounded48Worst: worst});
  assert.ok(worst < 0.00008);
});

test('invalid ray locations and unresolved noise', () => {
  assert.throws(() => decode(example, 0, [1, 2], [0, 1]), RangeError);
  assert.throws(() => decode(example, 0, [0, 0], [0, 1]), RangeError);
  assert.throws(() => peel(example, 0, [1, 2], [0, 1], 1e-3), RangeError);
  assert.deepEqual(decode(example, 0, [0], [0]).word, 'B');
});
