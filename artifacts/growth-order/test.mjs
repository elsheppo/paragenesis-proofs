import assert from 'node:assert/strict';
import test from 'node:test';
import './model.js';

const {mass, pulse, run, topShares} = GrowthOrder;
const A = {dose: 9, length: Infinity};
const B = {dose: 9, length: 0};

function close(x, y, tol = 2e-13) {
  assert.ok(Math.abs(x - y) <= tol * Math.max(1, Math.abs(y)), `${x} vs ${y}`);
}

// Independent check in mass coordinates. No common-shift inverse or root search.
function integrate(radii, {dose, length}, n = 2048) {
  const h = dose / n;
  const slope = v => {
    const weights = v.map(x => {
      const r = Math.cbrt(x);
      return length === Infinity ? r * r : r * r / (r + length);
    });
    const total = weights.reduce((a, b) => a + b);
    return weights.map(w => w / total);
  };
  let v = radii.map(r => r ** 3);
  for (let j = 0; j < n; j++) {
    const a = slope(v);
    const b = slope(v.map((x, i) => x + h * a[i] / 2));
    const c = slope(v.map((x, i) => x + h * b[i] / 2));
    const d = slope(v.map((x, i) => x + h * c[i]));
    v = v.map((x, i) => x + h * (a[i] + 2 * b[i] + 2 * c[i] + d[i]) / 6);
  }
  return v.map(Math.cbrt);
}

test('one sphere or equal radii erase the order effect', () => {
  for (const start of [[1], [2, 2, 2]]) {
    for (const order of [[A, B], [B, A]]) {
      const end = run(start, order);
      for (const r of end) close(r, Math.cbrt((mass(start) + 18) / start.length));
    }
  }
});

test('fixed-mass pair, including the initial material in the shares', () => {
  const ab = run([1, 2], [A, B]);
  const ba = run([1, 2], [B, A]);
  close(mass(ab), 27);
  close(mass(ba), 27);
  close(topShares(ab)[0], 0.7538639046641445);
  close(topShares(ba)[0], 0.7252339932136367);
  assert.ok(ab[1] - ab[0] > ba[1] - ba[0]);
});

test('invariants, same-law splitting, and independence of input order', () => {
  const initial = [3, 1, 1.2, 2];
  for (const length of [0, 0.02, 1, 200, Infinity]) {
    const once = pulse(initial, 25, length);
    const twice = pulse(pulse(initial, 4, length), 21, length);
    const reversed = pulse(initial.slice().reverse(), 25, length).reverse();
    const clock = r => length === Infinity ? r : r ** 2 + 2 * length * r;
    for (let i = 0; i < initial.length; i++) {
      close(once[i], twice[i]);
      close(once[i], reversed[i]);
      close(clock(once[i]) - clock(initial[i]), clock(once[0]) - clock(initial[0]));
    }
    close(mass(once), mass(initial) + 25);
  }
});

test('independent continuous allocation agrees, including finite reaction lengths', () => {
  let exact = [1, 2, 4, 1.5, 0.8];
  let numerical = exact;
  let worst = 0;
  for (const step of [A, B, {length: 0.2, dose: 23}, {length: 10, dose: 79}, B, A]) {
    exact = pulse(exact, step.dose, step.length);
    numerical = integrate(numerical, step);
    for (let i = 0; i < exact.length; i++) {
      worst = Math.max(worst, Math.abs(exact[i] - numerical[i]));
      close(exact[i], numerical[i], 1e-10);
    }
  }
  console.log('Max absolute radius discrepancy against RK4', worst);
});

test('zero dose, conservation under change of scale, and invalid inputs', () => {
  const start = [1, 0.25, 6];
  assert.deepEqual(pulse(start, 0, 3), start);
  const result = pulse(start, 25, 3);
  for (const scale of [0.001, 1000]) {
    const scaled = pulse(start.map(r => r * scale), 25 * scale ** 3, 3 * scale);
    scaled.forEach((r, i) => close(r / scale, result[i]));
  }
  for (const args of [[[], 1, 0], [[0], 1, 0], [start, -1, 0], [start, 1, -1], [start, 1, NaN]])
    assert.throws(() => pulse(...args), RangeError);
});
