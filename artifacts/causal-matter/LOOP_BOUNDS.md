# Checking the trillion-site error budgets with integer arithmetic

These are upper bounds on **the distribution of all answers** for the
specified adaptive budget, conditional on using genuinely independent
private bytes and the prescribed independent contact source. The numerical
examples used deterministic replay keys. They establish what the programs
did with those keys. They cannot establish the entropy assumption.

The scale tables print floating diagnostics. This page provides a separate
check on all six reported bounds. The Rust below has no dependency on
the project or its floating-point arithmetic. It uses the analytic
inequalities, the validated film moment numerator from [the receipt](LOOPS.md#temporal-receipt)
and upward-rounded integer operations. The last column below is an
integer in units of 10^−14. It is an upper bound, including integer
roundoff in this checker.

| Law | d | Epochs | Distinct point histories | Coefficient bytes | TV upper units |
|---|---|---|---|---|---|
| [Pulses](LOOPS.md) | 3 | 6 | 8 | 486,387,016 maximum with header | 76,461,535 |
| [Stochastic rounding](IMPLICIT.md) | 2 | 5 | 4 | 138,816,600 | 478,593,492 |
| Stochastic rounding | 3 | 2 | 4 | 438,083,040 | 169,753,547 |
| [Persistent conductivity](QUENCHED.md) | 2 | 4 | 4 | 77,184,480 | 1,709,135 |
| Persistent conductivity | 3 | 2 | 4 | 1,463,340,000 | 1,376,452,109 |
| [Pressure-controlled duration](JOINED.md) | 2 | 2 | 1 | 271,434,456 | 608,107,073 |

The contact search, outlet history and full time series at the indicated
locations are included as specified by each theorem. The byte column
excludes working memory, any buffer of raw input bytes, and the ledger.
For the first row the width depends on the realized clock. The bound
takes the maximum over every permitted length, and the byte column gives
the largest plan. The other five plans have fixed widths.

## Calculation

For the first row use the binomial clock tail and a radius-seven
self-avoiding path bound at p=5/256. For the last row the radius is
sixteen with p=1/16. Mode 0 uses the original independently rounded
face law. Mode 1 counts persistent conductance intervals starting at E.
Mode 2 starts at up to 2E and pays for one more point window for pressure.
For those two modes the integer l denotes the numerator of the derivative
bound D=l/z². Compute h times the geometric sum by repeated multiplication
and addition. The factor 4.34·10^−19 is 434/10^21. All bit shifts in the
probability calculation divide powers of two exactly. Products are
checked for overflow. The tile counts exceed the requested polynomial
ranks in every configuration.

~~~rust
// All probability numerators use a common denominator S.
const S: u128 = 1 << 112;
fn ceil(a: u128, b: u128) -> u128 {
    a.div_ceil(b)
}
fn films(t: u32) -> u128 {
    let a = t - 1;
    let moment = ceil(197 * S, 2_131_139_233_011_397_477) + 24 * (S >> 62);
    ceil(3u128.pow(a) * moment, 2) + (4 << a) * (S >> 60)
}
fn field(count: u128) -> u128 {
    count * ceil(434 * S, 10u128.pow(21))
}
fn check(tag: &str, bytes: u128, risk: u128, target: u128) {
    // The divisor rounds downward, so this is conservative.
    let top = ceil(risk, S / 10u128.pow(14));
    assert!(top < target);
    println!("{tag} {bytes} {top}");
}
fn pulse() {
    let mut choose = 1;
    let mut clock = 0;
    for i in 0..6 {
        clock += choose * (S >> 42);
        choose = choose * (42 - i) / (i + 1);
    }
    let pressure = 30 * 25u128.pow(6) * (S >> 56);
    let mut upper = 0;
    let mut bytes = 0;
    for h in 6u128..=42 {
        let c = ceil(388 + 3 * h, 180);
        let w = 2 * h.max(7) + 1;
        let words = 3 * c * 11 * w.pow(3);
        let touched = 10 * (2 * h + 1).pow(3);
        let outputs = 3 * c * (touched + 15u128.pow(3));
        bytes = bytes.max(16 + 8 * words);
        upper = upper.max(6 * touched * films(6) + field(words + outputs));
    }
    check("pulse", bytes, clock + pressure + upper, 77_000_000);
}
fn solve(tag: &str, d: u128, t: u32, z: u128, j: u128, mode: u128, target: u128) {
    let delta = 2 * d;
    let epochs = u128::from(t);
    let width = 2 * epochs * j + 1;
    let k = if mode == 2 { 3 } else { 5 };
    let n = k * width.pow(d as u32);
    let words = 3 * n * ceil(12 + 120 * d + 48 * d * epochs, 180);
    let mut total = field(2 * words) + delta * n * films(t);
    let mut tail = if mode == 0 {
        64 + (24 + 4 * d) * epochs
    } else {
        96
    } * S;
    for _ in 0..j {
        tail = ceil(tail * delta, z + delta);
    }
    if mode == 0 {
        let a = ceil(tail + ceil(2 * (S >> 48) * (z + delta), z), z);
        total += d * epochs * n * (2 * a + 2 * (S >> 48));
    } else {
        let l = 96 * (z + 2 * delta);
        let h = ceil(tail + ceil(2 * (S >> 96) * (z + delta), z), z) + ceil(l * (S >> 96), z * z);
        assert!(h < S / 4);
        let mut g = h;
        for _ in 1..t {
            g = h + g + ceil(g * 4 * (z + 2) * l, z.pow(3));
        }
        let b0 = if mode == 2 { 2 } else { 1 };
        total += ceil(g * 24 * (z + 2) * d * 10u128.pow(12) * (b0 * z + 48), z * z);
        if mode == 2 {
            total += 3u128.pow(15) * (S >> 62);
        }
    }
    check(tag, words * 8, total, target);
}
fn main() {
    pulse();
    solve("uniform2", 2, 5, 4, 48, 0, 479_000_000);
    solve("uniform3", 3, 2, 18, 24, 0, 170_000_000);
    solve("fixed2", 2, 4, 12, 50, 1, 1_710_000);
    solve("fixed3", 3, 2, 18, 36, 1, 1_380_000_000);
    solve("joined2", 2, 2, 1, 280, 2, 609_000_000);
}
~~~

Run separately from the two table drivers.

~~~sh
rustdoc +1.95.0 --test --edition 2021 -C overflow-checks=yes LOOP_BOUNDS.md
~~~
