// Search on a single alternating sign pattern. Existence by topology is
// independent of convergence of this local numerical method.
import {grow} from './shield.mjs';

export const example = {x: [-6.6, 0, 7.5], r: [1, 1.5, 1.9], dose: 45};
export const norm = (a) => Math.max(...a.map(Math.abs));
// With straight rays and uniform per-material coefficients, the two
// geometric path lengths determine the unscattered optical depth.
export function path(history, grain, offset = 0, phase = 'A') {
  if (
    !(Number.isFinite(offset) && offset >= 0) ||
    !['A', 'B'].includes(phase) ||
    !Number.isInteger(grain) ||
    grain < 0 ||
    grain >= history.final.length
  )
    throw new RangeError('Invalid ray');
  const reach = (r) => Math.sqrt(Math.max(0, (r - offset) * (r + offset)));
  let distance = 0;
  for (let j = 0; j < history.word.length; j++)
    if (history.word[j] === phase)
      distance += 2 * (reach(history.layers[j + 1][grain]) - reach(history.layers[j][grain]));
  return distance;
}
export function partitions(cuts) {
  const p = [0, ...cuts, 1];
  return cuts.concat(1).map((x, i) => x - p[i]);
}
export function twins(sim, cuts, opts = {}) {
  const portions = partitions(cuts);
  const word = portions.map((_, i) => (i % 2 === 0 ? 'A' : 'B')).join('');
  const reverse = portions.map((_, i) => (i % 2 === 0 ? 'B' : 'A')).join('');
  const f = grow(sim, word, portions, opts),
    g = grow(sim, reverse, portions, opts);
  const all = ['A', 'B'].flatMap((key) => f[key].map((v, i) => v - g[key][i]));
  return {first: f, second: g, portions, cuts, all};
}

// Partial pivoting. Singular differentials can occur at symmetric geometries.
export function solve(a, b) {
  const n = b.length;
  for (let j = 0; j < n; j++) {
    let pivot = j;
    for (let k = j + 1; k < n; k++) if (Math.abs(a[k][j]) > Math.abs(a[pivot][j])) pivot = k;
    if (Math.abs(a[pivot][j]) < 1e-15) throw new Error('Rank deficient shooting matrix');
    [a[j], a[pivot]] = [a[pivot], a[j]];
    [b[j], b[pivot]] = [b[pivot], b[j]];
    for (let k = j + 1; k < n; k++) {
      const w = a[k][j] / a[j][j];
      for (let i = j; i < n; i++) a[k][i] -= w * a[j][i];
      b[k] -= w * b[j];
    }
  }
  for (let j = n - 1; j >= 0; j--) {
    for (let k = j + 1; k < n; k++) b[j] -= a[j][k] * b[k];
    b[j] /= a[j][j];
  }
  return b;
}

// Chebyshev switch times exactly cancel low-degree polynomial observables
// for a fixed signal. They serve only as initialization in this nonlinear case.
export function initial(n, diameters = false) {
  const count = 2 * n + Number(diameters);
  return Array.from({length: count - 1}, (_, i) => Math.sin((Math.PI * (i + 1)) / (2 * count)) ** 2);
}
export function shoot(sim, guess, opts = {}) {
  const {diameters = false} = opts;
  guess ??= initial(sim.x.length, diameters);
  const n = guess.length;
  if (n !== sim.x.length * 2 - 1 + Number(diameters)) throw new Error('Wrong number of switches');
  const measure = (c) => {
    const {first, second, all} = twins(sim, c, opts);
    const v = all.slice(0, -1).map((a) => a / sim.dose);
    if (diameters) v.push((path(first, 0) - path(second, 0)) / (2 * Math.cbrt(sim.dose)));
    return v;
  };
  return twins(sim, findSwitches(guess, measure, opts), opts);
}
export function findSwitches(guess, measure, {tolerance = 1e-11, limit = 24, trace = () => {}} = {}) {
  const n = guess.length;
  let c = guess.slice(),
    residual = measure(c);
  for (let j = 0; j <= limit; j++) {
    const error = norm(residual);
    trace({j, error, cuts: c});
    if (error < tolerance) return c;
    if (j === limit) break;
    const jac = Array.from({length: n}, () => Array(n).fill(0));
    const eps = Math.min(0.000003, Math.min(...partitions(c)) / 5);
    if (!(eps > 1e-12)) throw new Error('Cuts collapsed');
    for (let i = 0; i < n; i++) {
      const a = c.slice(),
        b = c.slice();
      a[i] += eps;
      b[i] -= eps;
      const ra = measure(a),
        rb = measure(b);
      for (let k = 0; k < n; k++) jac[k][i] = (ra[k] - rb[k]) / (2 * eps);
    }
    const step = solve(
      jac,
      residual.map((v) => -v)
    );
    let found = false;
    for (let f = 1; f > 1e-7; f /= 2) {
      const trial = c.map((a, i) => a + f * step[i]);
      if (Math.min(...partitions(trial)) <= 0) continue;
      const next = measure(trial);
      if (norm(next) < error) {
        c = trial;
        residual = next;
        found = true;
        break;
      }
    }
    if (!found) break;
  }
  throw new Error('Shooting stalled at ' + norm(residual));
}

// Integrate the volume on which final material labels differ, by exact
// intersection of the two partitions in each grain's radial volume coordinate.
export function disagreement({first, second}) {
  const vol = first.final.map((_, i) => {
    const edges = (f) => f.layers.map((layer) => layer[i] ** 3);
    const a = edges(first),
      b = edges(second);
    let different = 0;
    for (let j = 0; j < first.word.length; j++)
      for (let k = 0; k < second.word.length; k++)
        if (first.word[j] !== second.word[k])
          different += Math.max(0, Math.min(a[j + 1], b[k + 1]) - Math.max(a[j], b[k]));
    return different;
  });
  return vol;
}
