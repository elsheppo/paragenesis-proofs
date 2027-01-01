import {norm, solve} from './complements.mjs';
import {flux} from './shield.mjs';

// Each boundary toggles A/non-A. The last always ends A. The last
// non-A stretch, if there is one, has no visible end in an A scan.
export function chords(core, ends, offsets) {
  return offsets.map((p) => {
    const reach = (r) => Math.sqrt((r - p) * (r + p));
    let y = 0;
    for (let j = ends.length - 1; j >= 0; j -= 2)
      y += 2 * (reach(ends[j]) - reach(j > 0 ? ends[j - 1] : core));
    return y;
  });
}

const diff = (a, b) => a.map((x, i) => x - b[i]);
const valid = (core, r, max) => r.every((x, i) => x > (i ? r[i - 1] : core) && x <= max);
export function fit(core, max, p, y, d, scale = 0.7) {
  const nodes = Array.from({length: d}, (_, j) => Math.round((j * (p.length - 1)) / Math.max(1, d - 1)));
  const offsets = nodes.map((i) => p[i]),
    target = nodes.map((i) => y[i]);
  let r = Array.from(
    {length: d},
    (_, j) => core + (max - core) * scale * Math.sin((Math.PI * (j + 1)) / (2 * d + 1)) ** 2
  );
  const start = chords(core, r, offsets);
  let fraction = 0,
    increment = 1;
  while (fraction < 1) {
    const next = Math.min(1, fraction + increment);
    const goal = target.map((v, i) => (next === 1 ? v : v * next + (1 - next) * start[i]));
    let ok = false;
    const saved = r;
    for (let iter = 0; iter < 40; iter++) {
      const residual = diff(goal, chords(core, r, offsets));
      const err = norm(residual);
      if (err < 4e-15 * max) {
        ok = true;
        break;
      }
      const jac = offsets.map((b) =>
        r.map((x, i) =>
          (d - i) % 2 === 1
            ? (2 * x) / Math.sqrt((x - b) * (x + b))
            : (-2 * x) / Math.sqrt((x - b) * (x + b))
        )
      );
      const step = solve(jac, residual);
      let changed = false;
      for (let f = 1; f >= 1 / 8192; f *= 0.5) {
        const trial = r.map((v, i) => v + f * step[i]);
        if (!valid(core, trial, max)) continue;
        if (norm(diff(goal, chords(core, trial, offsets))) < err) {
          r = trial;
          changed = true;
          break;
        }
      }
      if (!changed) break;
    }
    if (ok) {
      fraction = next;
      increment = Math.min(1, increment * 1.8);
    } else {
      r = saved;
      increment *= 0.25;
      if (increment < 1e-5) throw new Error('Numerical continuation stalled');
    }
  }
  return {r, error: norm(diff(chords(core, r, p), y))};
}

// For the constrained shell problem, the offsets are *chosen in advance*.
// No saved boundaries, terminal radii, switches, amounts per law or initial
// phase enter the inverse.
export const seven = [0, 0.4, 0.7, 0.86, 0.955, 0.99, 0.9999];

function toRadius(sim, r, grain, end, A) {
  if (A) return r.map((v) => v + (end - r[grain]));
  // Use the chosen grain's radius as clock. The total flux cancels.
  const derivative = (a) => {
    const w = flux(sim.x, a, 14).map((v, i) => v / (a[i] * a[i]));
    return w.map((v) => v / w[grain]);
  };
  const steps = 48,
    h = (end - r[grain]) / steps;
  const advance = (k, f) => r.map((v, i) => v + k[i] * h * f);
  for (let step = 0; step < steps; step++) {
    const a = derivative(r),
      b = derivative(advance(a, 0.5)),
      c = derivative(advance(b, 0.5)),
      d = derivative(advance(c, 1));
    r = r.map((v, i) => v + ((a[i] + 2 * b[i] + 2 * c[i] + d[i]) * h) / 6);
  }
  return r;
}

function schedule(sim, grain, ends, tailTolerance = 2e-6) {
  const start = GrowthOrder.mass(sim.r);
  let r = sim.r,
    fraction = 0,
    word = '';
  const cuts = [];
  for (let j = 0; j < ends.length; j++) {
    const A = (ends.length - j) % 2 === 1;
    word += A ? 'A' : 'B';
    r = toRadius(sim, r, grain, ends[j], A);
    fraction = (GrowthOrder.mass(r) - start) / sim.dose;
    if (fraction > 1 + tailTolerance || (fraction >= 1 && j < ends.length - 1)) return null;
    cuts.push(fraction);
  }
  if (fraction < 1 - tailTolerance) word += 'B';
  else cuts.pop();
  return {word, cuts};
}

export function decode(sim, grain, offsets, readings) {
  const core = sim.r[grain],
    max = Math.cbrt(core ** 3 + sim.dose);
  if (
    !offsets.length ||
    offsets.length !== readings.length ||
    !offsets.every((p, i) => p >= 0 && p < core && (!i || p > offsets[i - 1])) ||
    !readings.every((y) => Number.isFinite(y) && y >= 0)
  )
    throw new RangeError('Expected ordered distinct interior offsets and nonnegative readings');
  if (readings.every((y) => y === 0)) return {word: 'B', cuts: [], r: [], error: 0};
  // d unknown A edges give d equations. Check the fit against ALL readings
  // and the known total dose, including the possible terminal B tail.
  for (let d = 1; d <= offsets.length; d++) {
    for (const scale of [0.7, 0.5, 0.9]) {
      let result;
      try {
        result = fit(core, max, offsets, readings, d, scale);
      } catch (e) {
        if (!/continuation stalled|Rank deficient/.test(e.message)) throw e;
        continue;
      }
      if (result.error > 2e-12 * max) continue;
      const prog = schedule(sim, grain, result.r);
      if (prog && prog.word.length <= offsets.length) return {...result, ...prog};
    }
  }
  throw new Error('No resolved program at this precision');
}

// An alternative when the sensor rounds. Scan toward the seed. Each new
// edge adds a signed square root to the chord. Previously estimated edge
// errors can only decrease as offset decreases. See RAYS.md for conditions.
export function peel(sim, grain, offsets, readings, eta, tailTolerance = 0.002) {
  const core = sim.r[grain];
  if (!(
    offsets.length &&
    offsets.length === readings.length &&
    offsets.every((p, i) => Number.isFinite(p) && p >= core && (!i || p < offsets[i - 1])) &&
    readings.every((y) => Number.isFinite(y) && y >= 0) &&
    Number.isFinite(eta) &&
    eta > 0 &&
    tailTolerance > 0 &&
    tailTolerance < 1
  ))
    throw new RangeError('Expected descending exterior offsets and a positive noise bound');
  const found = [],
    bounds = [];
  let guard = eta;
  for (let i = 0; i < readings.length; i++) {
    const p = offsets[i];
    const predicted = found.reduce(
      (sum, r, j) => sum + (j % 2 ? -2 : 2) * Math.sqrt((r - p) * (r + p)),
      0
    );
    const delta = (found.length % 2 ? -1 : 1) * (readings[i] - predicted);
    if (delta < -guard) throw new Error('Residual has the wrong sign');
    if (delta > guard) {
      const r = Math.hypot(p, delta / 2);
      if (found.length && r >= found.at(-1)) throw new Error('Unresolved shell separation');
      found.push(r);
      bounds.push([Math.hypot(p, (delta - guard) / 2), Math.hypot(p, (delta + guard) / 2)]);
      guard *= 2;
    }
  }
  const r = found.reverse();
  const prog = schedule(sim, grain, r, tailTolerance);
  if (!prog) throw new Error('Incompatible dose');
  return {...prog, r, bounds: bounds.reverse()};
}
