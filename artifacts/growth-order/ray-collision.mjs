import {example, twins, path, initial, findSwitches, norm} from './complements.mjs';
import {seven, decode} from './rays.mjs';
const i = 2,
  ps = seven.map((p) => p * example.r[i]);
let cuts = initial(3, true).map((x) => x ** 1.6);
for (const [degree, steps] of [
  [4, 4],
  [8, 16],
  [13, 44],
  [18, 90],
]) {
  const residual = (c) => {
    const t = twins(example, c, {degree, steps});
    return ps.slice(0, 6).map((p) => path(t.first, i, p) - path(t.second, i, p));
  };
  cuts = findSwitches(cuts, residual, {limit: 26, tolerance: 8e-14});
  console.log(degree, cuts, norm(residual(cuts)));
}
const t = twins(example, cuts, {degree: 24, steps: 224});
const a = ps.map((p) => path(t.first, i, p)),
  b = ps.map((p) => path(t.second, i, p));
console.log({cuts, residuals: a.map((v, i) => v - b[i])});
for (const y of [a, b]) console.log(decode(example, i, ps, y));
