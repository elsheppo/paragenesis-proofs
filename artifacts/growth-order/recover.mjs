// Four equal-density spheres. Each argument is an aggregate observation.
// See INVERSE.md for why a single positive probe suffices given p1, p2, p3.
function root(f, lo, hi, tolerance) {
  const left = f(lo);
  const right = f(hi);
  if (Math.abs(left) <= tolerance) return lo;
  if (Math.abs(right) <= tolerance) return hi;
  if (lo > hi || left * right > 0) throw new RangeError("Incompatible aggregate readings");
  for (let i = 0; i < 64; i++) {
    const mid = (lo + hi) / 2;
    if (mid === lo || mid === hi) break;
    if ((f(mid) < 0) === (left < 0)) lo = mid;
    else hi = mid;
  }
  return (lo + hi) / 2;
}

export function recoverFour({p1, p2, p3, dose, finalArea}) {
  if (![p1, p2, p3, dose, finalArea].every(x => Number.isFinite(x) && x > 0) || finalArea <= p2)
    throw new RangeError("Need positive, finite readings and a positive probe");
  // Normalize by mean radius. Units of area and mass omit 4π and 4πρ/3.
  const scale = p1 / 4;
  const b = (finalArea - p2) / (4 * scale ** 2);
  const e1 = 4;
  const e2 = (e1 ** 2 - p2 / scale ** 2) / 2;
  const e3 = (p3 / scale ** 3 - e1 * p2 / scale ** 2 + e1 * e2) / 3;
  const g = x => x * (x * (x * (x - e1) + e2) - e3);
  const dg = x => x * (x * (4 * x - 3 * e1) + 2 * e2) - e3;
  // The cubic derivative is independent of the missing constant e4.
  const variance = (e1 / 4) ** 2 - e2 / 6;
  if (variance < -1e-13) throw new RangeError("Impossible second moment");
  const s = Math.sqrt(Math.max(0, variance));
  const turns = [0, 1 - s, 1 + s, e1];
  const [u, v, w] = turns.slice(1).map((hi, i) => root(dg, turns[i], hi, 1e-13));
  const edges = [0, u, v, w, e1];
  const min = Math.max(0, -g(v));
  const max = Math.min(-g(u), -g(w));
  if (min > max + 1e-13) throw new RangeError("Impossible moments");
  function radii(product) {
    return edges.slice(1).map((hi, i) => root(x => g(x) + product, edges[i], hi, 1e-13));
  }
  const target = (p3 + dose) / scale ** 3;
  const residual = product => radii(product).reduce((v, r) => v + (r * r + b) ** 1.5, 0) - target;
  const e4 = root(residual, min, Math.max(min, max), 5e-13 * target);
  const result = radii(e4).map(r => r * scale);
  if (result[0] <= 0) throw new RangeError("No four positive roots at this precision");
  return result;
}
