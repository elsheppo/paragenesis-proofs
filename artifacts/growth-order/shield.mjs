// Laplace in the 3D exterior of disjoint spheres with collinear, fixed centres.
// Solve for the deficit 1-c, unity on each sphere and zero at infinity.
// Degree l multiplies (ri/rho)^(l+1) P_l(cos(theta)), measured toward +x.
import './model.js';
const {mass, pulse} = GrowthOrder;

export function flux(x, r, degree = 10, details = false) {
  const n = x.length,
    L = degree + 1;
  if (
    !n ||
    n !== r.length ||
    !Number.isInteger(degree) ||
    degree < 0 ||
    degree > 64 ||
    !x.every(Number.isFinite) ||
    !r.every((a) => a > 0 && Number.isFinite(a))
  )
    throw new RangeError('Invalid axis, radii or multipole degree');
  const coeff = new Float64Array(n * L);
  const rows = new Float64Array(n * L * n * L);
  for (let i = 0; i < n; ++i) {
    coeff[i * L] = 1;
    for (let j = 0; j < n; ++j)
      if (j !== i) {
        const d = Math.abs(x[i] - x[j]);
        if (!(d > r[i] + r[j])) throw new RangeError('Touching or overlapping spheres');
        const a = ((x[i] > x[j] ? -1 : 1) * r[i]) / d,
          b = ((x[i] > x[j] ? 1 : -1) * r[j]) / d;
        let first = r[j] / d;
        for (let l = 0; l < L; ++l) {
          let val = first;
          const row = (i * L + l) * n * L + j * L;
          for (let k = 0; k < L; ++k) {
            rows[row + k] = val;
            val *= (b * (l + k + 1)) / (k + 1);
          }
          first *= a;
        }
      }
  }
  for (let sweep = 1; sweep <= 256; sweep++) {
    let change = 0;
    for (let i = 0; i < n * L; i++) {
      let b = i % L === 0 ? 1 : 0;
      const offset = i * n * L;
      for (let j = 0; j < n * L; j++) b -= rows[offset + j] * coeff[j];
      change = Math.max(change, Math.abs(coeff[i] - b));
      coeff[i] = b;
    }
    if (change < 2e-15) {
      const q = r.map((a, i) => a * coeff[i * L]);
      if (!q.every((v) => v > 0)) throw new Error('Nonpositive capture');
      return details ? {q, coeff, sweep} : q;
    }
  }
  throw new Error('Multipole iteration did not converge');
}

export function potential(x, r, coeff, axial, transverse) {
  const L = coeff.length / x.length;
  let total = 0;
  for (let i = 0; i < x.length; i++) {
    const d = Math.hypot(axial - x[i], transverse),
      z = (axial - x[i]) / d;
    let p = 1,
      prev = 0,
      radial = r[i] / d;
    for (let l = 0; l < L; l++) {
      total += coeff[i * L + l] * radial * p;
      const next = ((2 * l + 1) * z * p - l * prev) / (l + 1);
      prev = p;
      p = next;
      radial *= r[i] / d;
    }
  }
  return total;
}

// B step. Integrate dv_i/dm = q_i / sum q_j in reduced volume.
// Equal subdivisions of log(total volume) resolve early growth as well as late.
export function diffuse(x, r, dose, {degree = 10, steps = 32} = {}) {
  if (!Number.isFinite(dose) || dose < 0 || !Number.isInteger(steps) || steps < 1)
    throw new RangeError('Invalid diffusion step');
  if (dose === 0) return r.slice();
  const rate = (v) => {
    const q = flux(x, v.map(Math.cbrt), degree);
    const sum = q.reduce((a, b) => a + b);
    return q.map((v) => v / sum);
  };
  let v = r.map((a) => a * a * a),
    before = 0;
  const initial = mass(r),
    growth = Math.log1p(dose / initial);
  const add = (k, h) => v.map((value, i) => value + k[i] * h);
  for (let j = 1; j <= steps; j++) {
    const after = j === steps ? dose : initial * Math.expm1((growth * j) / steps);
    const h = after - before;
    const a = rate(v),
      b = rate(add(a, h / 2)),
      c = rate(add(b, h / 2)),
      d = rate(add(c, h));
    v = v.map((u, i) => u + (h / 6) * (a[i] + 2 * b[i] + 2 * c[i] + d[i]));
    before = after;
  }
  return v.map(Math.cbrt);
}

export function grow({x, r, dose}, word, portions, options = {}) {
  if (
    word.length !== portions.length ||
    !/^[AB]+$/.test(word) ||
    !portions.every((a) => Number.isFinite(a) && a >= 0) ||
    Math.abs(portions.reduce((a, b) => a + b, 0) - 1) > 2e-13 ||
    !Number.isFinite(dose) ||
    dose <= 0 ||
    !x.length ||
    x.length !== r.length ||
    !x.every(Number.isFinite) ||
    !r.every((a) => a > 0 && Number.isFinite(a))
  )
    throw new RangeError('Bad growth program');
  const check = (rs) => {
    for (let i = 0; i < x.length; i++)
      for (let j = 0; j < i; j++)
        if (!(Math.abs(x[i] - x[j]) > rs[i] + rs[j])) throw new RangeError('Contact outside model');
  };
  check(r);
  const layers = [r.slice()],
    A = r.map(() => 0),
    B = r.map(() => 0);
  for (let j = 0; j < word.length; j++) {
    const old = layers.at(-1),
      amount = dose * portions[j],
      budget = word[j] === 'A' ? A : B;
    const next = word[j] === 'A' ? pulse(old, amount, Infinity) : diffuse(x, old, amount, options);
    check(next);
    next.forEach((u, i) => {
      budget[i] += u ** 3 - old[i] ** 3;
    });
    layers.push(next);
  }
  return {word, layers, A, B, final: layers.at(-1)};
}
