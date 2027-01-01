//! Count every feasible labeled realization in a four-leaf join tree.
//! Conditional on the inventory tables, the reverse kernel predicts
//! the reciprocal of a product of small multinomial coefficients.
use causal_matter::create::Event;
use std::collections::BTreeMap;
fn assignments(
    inputs: &[usize],
    pairs: bool,
    a: usize,
    mut f: impl FnMut(Vec<usize>, Vec<u8>, usize),
) {
    let slots = inputs.len() >> usize::from(pairs);
    for decisions in 0usize..(1 << (2 * slots)) {
        let mut table = Vec::new();
        let mut out = Vec::new();
        let mut used = 0;
        for i in 0..slots {
            let u = (decisions >> (2 * i)) & 3;
            let (l, r) = if pairs {
                (inputs[2 * i], inputs[2 * i + 1])
            } else {
                (inputs[i], 0)
            };
            if l + r == 0 && u != 0 {
                break;
            }
            let fed = u >> 1;
            used += fed;
            if used > a {
                break;
            }
            table.push(((3 * l + r) * 4 + u) as u8);
            out.push(if l + r == 0 || u & 1 == 1 { 0 } else { 1 + fed });
        }
        if out.len() == slots {
            table.sort_unstable();
            f(out, table, a - used);
        }
    }
}
fn factorial(n: usize) -> usize {
    (1..=n).product()
}
fn ways(row: &[u8]) -> usize {
    let mut counts = [0; 36];
    let mut groups = [0; 3];
    for &id in row {
        counts[id as usize] += 1;
        groups[Event::decode(id as usize).output()] += 1;
    }
    groups.into_iter().map(factorial).product::<usize>()
        / counts.into_iter().map(factorial).product::<usize>()
}
#[test]
fn complete_histories_are_uniform_on_their_joint_fiber() {
    // Every grant total up to supply and all active plug choices have
    // positive probability. Take the common branch that precipitates
    // every discharge immediately. Its probability depends only on counts.
    let mut map = BTreeMap::<[u8; 7], usize>::new();
    for init in 0..16 {
        let inlet: [usize; 4] = std::array::from_fn(|j| 1 + ((init >> j) & 1));
        let a = 12 - inlet.iter().sum::<usize>();
        assignments(&inlet, false, a, |x, t0, a| {
            assignments(&x, true, a, |y, t1, a| {
                assignments(&y, true, a, |_, t2, _| {
                    let key = [t0[0], t0[1], t0[2], t0[3], t1[0], t1[1], t2[0]];
                    *map.entry(key).or_default() += 1;
                });
            });
        });
    }
    let mut total = 0;
    let mut max = 0;
    for (k, &count) in &map {
        assert_eq!(count, ways(&k[..4]) * ways(&k[4..6]) * ways(&k[6..]));
        total += count;
        max = max.max(count);
    }
    println!(
        "{} worlds across {} fibers, maximum multiplicity {}",
        total,
        map.len(),
        max
    );
    assert_eq!((total, map.len(), max), (131569, 67827, 24));
}
#[test]
fn shared_receipt_that_names_a_slot_invalidates_the_untyped_inverse() {
    // Two identical slots, exactly one grant. A shared bit reports
    // whether the first one won. Counts are always (one fed, one not).
    let mut full = [0i64; 4];
    let mut naive = [0i64; 4];
    for named in 0..2 {
        full[named * 2 + named] += 2;
        for reconstructed in 0..2 {
            naive[named * 2 + reconstructed] += 1;
        }
    }
    let twice = full
        .iter()
        .zip(naive)
        .map(|(&a, b)| a.abs_diff(b))
        .sum::<u64>();
    assert_eq!(twice, 4); // denominator 2 * 4 gives TV 1/2.
}
