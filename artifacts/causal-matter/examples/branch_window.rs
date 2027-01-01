//! Discontinuity check. Inspect all nondominated one-site prefix corners
//! through five bits. Pressure is not needed to verify the cost coefficients.
use causal_matter::branching::{Kernel, Model};
use causal_matter::certificate::Range;

fn center() -> f64 {
    let rho = 2. - 3f64.sqrt();
    0.5 / (rho * (3. + 1. / 3f64.sqrt()))
}

fn add(a: Range, b: Range) -> Range {
    Range {
        lo: (a.lo + b.lo).next_down(),
        hi: (a.hi + b.hi).next_up(),
    }
}
fn mul(a: Range, w: f64) -> Range {
    Range {
        lo: (a.lo * w).next_down(),
        hi: (a.hi * w).next_up(),
    }
}
fn point(x: f64) -> Range {
    Range { lo: x, hi: x }
}

// Does a corner force a plug on this row, or is it certain to pass?
fn classify(t: Range, e: f64, reduction: Range, x: f64, min: &mut f64) -> bool {
    let lo = ((t.lo - reduction.hi).next_down() - e).next_down();
    let hi = ((t.hi - reduction.lo).next_up() + e).next_up();
    assert!(hi <= x || lo > x, "unclassified {lo}..{hi} at {x}");
    *min = min.min((lo - x).max(x - hi).next_down());
    hi <= x
}
fn inspect(k: usize, mode: i32) {
    let hot = if mode == 0 {
        1.
    } else {
        center() + mode as f64 * 2. / k as f64
    };
    let a = Kernel::with_loading(k, hot);
    let mut minimum = 1f64;
    let mut table = [[0usize; 4]; 16];
    let mut first = 0.;
    for (i, row) in a.a.iter().enumerate() {
        let t = row.iter().copied().fold(a.bias[i], add);
        let e = a.error[i].hi;
        if i == 0 {
            first = t.lo - 13. / 32.;
        }
        // With high X bit zero and no more than two X digits, the
        // largest possible lower corner is .25 even if all Y are known.
        assert!(a.bias[i].lo - e > 0.25);
        // Without spending a Y digit.
        for d in 3..=5 {
            for digits in 0..(1 << (d - 1)) {
                let x = digits as f64 / (1 << d) as f64;
                let hit = classify(t, e, point(0.), x, &mut minimum);
                assert_eq!(
                    hit,
                    x >= 7. / 16. || (i == 0 && mode >= 0 && x >= 13. / 32.)
                );
            }
        }
        let mut top = [0f64; 2];
        for (j, &v) in row.iter().enumerate() {
            if v.hi > top[0] {
                top[1] = top[0];
                top[0] = v.hi;
            } else if v.hi > top[1] {
                top[1] = v.hi;
            }
            // With at least one Y bit and <7/16, only X=.375
            // can exclude. .3125 and smaller are below even the minimum.
            assert!(a.bias[i].lo - e > 0.3125);
            for dy in 1..=2 {
                for l in 0..1 << dy {
                    let y = l as f64 / (1 << dy) as f64;
                    let hit = classify(t, e, mul(v, y), 0.375, &mut minimum);
                    let threshold = if mode == 0 { 0.5 } else { 0.75 };
                    assert_eq!(
                        hit,
                        i == 0 && j == 0 && y >= threshold,
                        "mode {mode} i {i} j {j}"
                    );
                }
            }
        }
        // Two distinct Y high bits. For the hot control the
        // front Y high bit already works. Exclude that redundant test.
        if i == 0 && mode == 0 {
            let (_, other) = row.split_first().unwrap();
            let off = other.iter().map(|v| v.hi).fold(0., f64::max);
            assert!(!classify(t, e, point(off), 0.375, &mut minimum));
        } else {
            assert!(!classify(
                t,
                e,
                point((0.5 * (top[0] + top[1])).next_up()),
                0.375,
                &mut minimum
            ));
        }
        // Independent fine enumeration on the first site using every
        // split of the five available digits, including nonminimal splits.
        if i == 0 {
            for (x, ys) in table.iter_mut().enumerate() {
                for (y, price) in ys.iter_mut().enumerate() {
                    *price = 6;
                    for dx in 3..=5 {
                        for dy in 0..=5 - dx {
                            let x0 = (x >> (5 - dx)) as f64 / (1 << dx) as f64;
                            let y0 = (y >> (2 - dy)) as f64 / (1 << dy) as f64;
                            if classify(t, e, mul(row[0], y0), x0, &mut minimum) {
                                *price = (*price).min(dx + dy);
                            }
                        }
                    }
                }
            }
        }
    }
    let no4 = table[..14].iter().flatten().filter(|&&v| v > 4).count();
    let no5 = table[..14].iter().flatten().filter(|&&v| v > 5).count();
    assert_eq!(
        (no4, no5),
        match mode {
            -1 => (56, 54),
            0 => (52, 50),
            1 => (56, 51),
            _ => unreachable!(),
        }
    );
    let mut w = Model {
        m: 2,
        k,
        x: vec![0.; 2 * k],
        y: vec![0.; 2 * k],
        z: vec![0.5; 2],
    };
    w.x[0] = 13. / 32.;
    w.x[k] = 1.;
    let mut b = w.loaded(false, hot);
    let mass = b.mass();
    b.tick(&w.x, true);
    assert_eq!(b.paths(), 1);
    b.tick(&w.x, true);
    let pulse = b.pulse()[2 * k + 1];
    assert_eq!(b.paths() == 1, mode < 0);
    assert_eq!(pulse > 0.25, mode < 0);
    assert!((b.mass() / mass - 1.).abs() < 1e-11);
    println!("{k}\t{mode}\t{hot:.14}\t{first:.12}\t{minimum:.12}\t{no4}\t{no5}\t{}\t{}\t{pulse:.10}\t{:.12}",no4+no5,b.paths(),9./8.-w.x[0]-b.deposit[0]);
}
fn main() {
    println!("k\tmode\tloading\tfront_slack\tmin_clearance\tno4_over56\tno5_over56\tcenter_over56\tcorner_paths\tpulse_B\tcorner_slack");
    for k in [512, 768, 1024] {
        for mode in [-1, 0, 1] {
            inspect(k, mode);
        }
    }
}
#[test]
fn all_short_witness_types() {
    for mode in [-1, 0, 1] {
        inspect(512, mode);
    }
}
#[cfg(test)]
fn up_pow(mut x: f64, k: u32) -> f64 {
    assert!(k.is_power_of_two());
    for _ in 0..k.ilog2() {
        x = (x * x).next_up();
    }
    x
}
#[test]
fn finite_4096() {
    let k = 4096u32;
    let den = 0.3828125;
    let ratio = (0.378f64.next_up() / den).next_up();
    let cost_error = (450. * 112. * 112. / 9. * up_pow(ratio, k)).next_up();
    assert!(cost_error < 2e-17);
    let extra = (224. * (k * k) as f64 * up_pow((27f64 / 28.).next_up(), k)).next_up();
    assert!(extra < 8e-56);
    let band = (2.01f64.next_up() / k as f64).next_up();
    assert!(band + 1e-14 < 0.0005);
    assert!(0.36787 - band - 1e-14 > 0.367);
    assert!(0.67033 + band + 1e-14 < 0.672);
}
