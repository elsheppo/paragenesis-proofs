// One shared implementation for the offline notebook and the Node experiments.
// Mass is measured in units of density × 4π/3. Time is not prescribed.
globalThis.GrowthOrder = (() => {
  function mass(radii) {
    let sum = 0;
    for (const r of radii) sum += r * r * r;
    return sum;
  }

  // Common shift in r (coating) or r² + 2ℓr (finite reaction length ℓ).
  // The rationalized difference avoids subtracting almost equal radii.
  function dr(r, shift, length) {
    if (length === Infinity) return shift;
    const x = r + length;
    return shift / (Math.sqrt(x * x + shift) + x);
  }

  function pulse(radii, dose, length) {
    if (!radii.length || !radii.every(r => r > 0 && Number.isFinite(r)))
      throw new RangeError("Provide positive finite radii");
    if (!Number.isFinite(dose) || dose < 0 || !(length >= 0) || typeof length !== "number")
      throw new RangeError("Invalid dose or reaction length");
    if (dose === 0) return radii.slice();

    // The gain is convex in shift, so its tangent bounds the root from above.
    let slope = 0;
    for (const r of radii) {
      slope += length === Infinity ? 3 * r * r : 1.5 * r * r / (r + length);
    }
    let hi = dose / slope;
    if (!(hi > 0 && Number.isFinite(hi))) throw new RangeError("Rescale the experiment");
    let lo = 0;
    for (let step = 0; step < 64; step++) {
      const mid = lo + (hi - lo) / 2;
      if (mid === lo || mid === hi) break;
      let gain = 0;
      for (const r of radii) {
        const d = dr(r, mid, length);
        gain += d * (3 * r * (r + d) + d * d);
      }
      if (gain < dose) lo = mid;
      else hi = mid;
    }
    return radii.map(r => r + dr(r, hi, length));
  }

  // Doses are absolute amounts, independent of their position in the sequence.
  function run(radii, sequence) {
    return sequence.reduce((state, {dose, length}) => pulse(state, dose, length), radii.slice());
  }

  function topShares(radii) {
    const total = mass(radii);
    let top = 0;
    return radii.slice().sort((a, b) => b - a).map(r => (top += r ** 3) / total);
  }

  return Object.freeze({mass, pulse, run, topShares});
})();
