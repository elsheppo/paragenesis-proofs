//! Additional frozen, continuous inputs generated without selecting on the answer.
//! One key per case, 32 independent parameter streams and fresh bridge seeds.
use causal_matter::{
    bridge,
    history::{Accuracy, Engine},
    model::Case,
    oracle::Oracle,
    section::Section,
};
use rayon::prelude::*;
use sha2::{Digest, Sha256};

fn challenge(key: u64) -> [f64; 4] {
    let mut next = 0_u64;
    let mut unit = || {
        let mut hash = Sha256::new();
        hash.update(b"cm2-pressure-1");
        hash.update(key.to_le_bytes());
        hash.update(next.to_le_bytes());
        next += 1;
        let h = hash.finalize();
        (u32::from_le_bytes(h[..4].try_into().unwrap()) as f64 + 0.5) / 4294967296.
    };
    let gap = 10. + 10. * unit();
    let c = Case {
        lengths: [gap + 35. * unit(), gap + 40. * unit()],
        depths: [0.15 + 1.9 * unit(), 0.15 + 2.1 * unit()],
        counts: [(85. * unit()) as usize + 1, (37. * unit()) as usize + 1],
        initial: 2. + 55. * unit(),
        fast: 1. + 7. * unit(),
        slow: 15. + 80. * unit(),
        supply: 0.5 + 8. * unit(),
        sink: 0.25 + 6. * unit(),
        switch: gap * (0.05 + 0.94 * unit()),
        gap,
    };
    let engine = Engine::new(c, Accuracy::default());
    let tape = engine.grow(key);
    let (file, pin) = tape.archive();
    let saved = engine.restore_pinned(&file, pin).unwrap();
    let flags: [Vec<_>; 2] =
        std::array::from_fn(|i| bridge::reveal(key, i, c.counts[i], tape.fast[i]));
    let r = Oracle::new(c, 256, 512).run([&flags[0], &flags[1]], 0.75);
    let mut errors = [0_f64; 4];
    for i in 0..4 {
        if r.seals[i] > 0. {
            errors[0] = errors[0].max((tape.summary.seals[i] / r.seals[i] - 1.).abs());
        } else {
            assert_eq!(tape.summary.seals[i], 0.)
        }
        errors[3] = errors[3].max((tape.summary.bands[i] - r.bands[i]).abs() / r.b);
    }
    errors[1] = (tape.summary.b / r.b - 1.).abs();
    errors[2] = (tape.summary.feed / r.feed - 1.).abs();
    assert!(errors.iter().all(|&x| x < 1e-3), "{key} {errors:?}");
    // Use a fresh boundary numerator and a nonunit physical depth.
    for (f, &n) in c.counts.iter().enumerate() {
        let time = unit() * tape.summary.end;
        let section = Section::new(&engine, &saved, f, time);
        let z = |j: usize| j as f64 / n as f64 * c.depths[f];
        for j in 0..n {
            let point = [1., 0., z(j)];
            let phase = section.matter(point);
            let cover = section.oblique(point, [1., 0., 0.], [0., 1e-9, 0.]);
            assert!((cover[phase] - 1.).abs() < 1e-9, "{key} {j} {cover:?}");
            let y = unit() * 0.4 * gap;
            let pixel = section.pixel(1., [-y, y], [z(j), z(j).next_up()]);
            assert!((pixel.iter().sum::<f64>() - 1.).abs() < 1e-10);
        }
    }
    errors
}
fn main() {
    let rows: Vec<_> = (0..32_u64)
        .into_par_iter()
        .map(|i| challenge(811935221 + i))
        .collect();
    println!("seed\tseal\tB\tfeed\tband");
    let mut worst = [0_f64; 4];
    for (i, e) in rows.into_iter().enumerate() {
        println!(
            "{}\t{:e}\t{:e}\t{:e}\t{:e}",
            811935221 + i,
            e[0],
            e[1],
            e[2],
            e[3]
        );
        for (a, b) in worst.iter_mut().zip(e) {
            *a = a.max(b)
        }
    }
    eprintln!("32 untouched cases [seal, B, feed, band/B] {worst:?}");
}
