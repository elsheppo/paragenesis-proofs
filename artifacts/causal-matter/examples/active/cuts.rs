//! Query aggregate mineral along accepted, uncomputed fine steps.
//! Compiled with read-only accessors by scripts/cuts.py. See CUTS.md.
use mineral::{Cell, Model, Pulse};
use policy::Mode;
use std::io::BufRead;

const B: usize = 8;
const L: usize = B * B * B;
type Coord = [usize; 3];

fn idx([x, y, z]: Coord) -> usize {
    x + B * (y + B * z)
}
fn coord(i: usize, n: usize) -> Coord {
    [i % n, (i / n) % n, i / (n * n)]
}
fn tile(i: usize, n: usize) -> usize {
    idx(coord(i, n).map(|v| v * B / n))
}
fn volume(n: usize, lo: Coord, hi: Coord) -> usize {
    (0..3)
        .map(|j| (hi[j] * n).div_ceil(B) - (lo[j] * n).div_ceil(B))
        .product()
}
struct Table(Box<[f64; L]>, Vec<f64>);
impl Table {
    fn zero() -> Self {
        Self(Box::new([0.; L]), vec![])
    }
    fn prefix(&mut self) {
        if !self.1.is_empty() {
            self.prefixes();
        }
        for d in [1, B, B * B] {
            for i in d..L {
                if !(i / d).is_multiple_of(B) {
                    self.0[i] += self.0[i - d];
                }
            }
        }
    }
    fn sum(&self, lo: Coord, hi: Coord) -> f64 {
        let mut r = 0.;
        for mask in 0usize..8 {
            let corner: Coord =
                std::array::from_fn(|j| if mask & (1 << j) == 0 { hi[j] } else { lo[j] });
            if corner.contains(&0) {
                continue;
            }
            let a = self.0[idx(corner.map(|c| c - 1))];
            r += if mask.count_ones().is_multiple_of(2) {
                a
            } else {
                -a
            };
        }
        r
    }
}
struct Window {
    pulse: usize,
    start: usize,
    end: usize,
    radius: f64,
    gain: f64,
    last: Table,
    bend: Table,
}

struct Tape {
    n: usize,
    first: Table,
    inverse: Table,
    windows: Vec<Window>,
    extra: usize,
}
#[derive(Debug, Clone, Copy, PartialEq)]
struct Answer {
    value: f64,
    error: f64,
}
impl Tape {
    fn new(n: usize) -> Self {
        assert!((B..=256).contains(&n));
        Self {
            n,
            first: Table::zero(),
            inverse: Table::zero(),
            windows: vec![],
            extra: 2 * L,
        }
    }
    fn record(
        &mut self,
        pulse: usize,
        start: usize,
        count: usize,
        radius: f64,
        gain: f64,
        data: impl ExactSizeIterator<Item = (f64, f64, f64, f64)>,
    ) {
        let n = self.n;
        let init = self.windows.is_empty();
        assert!(count > 0 && radius >= 0. && radius < 0.0022 && gain >= 0. && gain.is_finite());
        if let Some(p) = self.windows.last() {
            // Changing a bath leaves the mineral state alone.
            assert!((p.pulse == pulse && p.end == start) || (p.pulse + 1 == pulse && start == 0));
        }
        assert_eq!(data.len(), n.pow(3));
        let sliced = !self.inverse.1.is_empty();
        let (mut last, mut bend) = if sliced {
            (Table::sliced(n), Table::sliced(n))
        } else {
            (Table::zero(), Table::zero())
        };
        if sliced {
            // Each axis is charged separately, even though the loop is fused.
            let d = layers::width(n);
            self.extra += 2 * (3 * (n.pow(3) + 24) + 2 * d);
            if init {
                self.extra += 2 * (3 * (n.pow(3) + 24) + d);
            }
        }
        for (i, (x, y, b, q)) in data.enumerate() {
            let j = tile(i, n);
            if init {
                assert!((0.0005..=0.5).contains(&q));
                self.first.0[j] += 4. * x;
                self.inverse.0[j] += q;
            }
            if sliced {
                let c = coord(i, n);
                if init {
                    self.first.add_layer(n, c, 4. * x);
                    self.inverse.add_layer(n, c, q);
                }
                last.add_layer(n, c, 4. * y);
                bend.add_layer(n, c, 4. * b);
            }
            last.0[j] += 4. * y;
            bend.0[j] += 4. * b;
        }
        if init {
            self.first.prefix();
            self.inverse.prefix();
        }
        last.prefix();
        bend.prefix();
        self.windows.push(Window {
            pulse,
            start,
            end: start + count,
            radius,
            gain,
            last,
            bend,
        });
        // Per table charge a full spatial scan plus zeroing and three
        // prefix passes. The first two tables were zeroed by new().
        self.extra += 2 * (n.pow(3) + 24 + 4 * L) + 256;
        if init {
            self.extra += 2 * (n.pow(3) + 24 + 3 * L);
        }
    }
    fn finish(&mut self, failed: bool) {
        if failed {
            self.windows.clear();
            self.first = Table::zero();
            self.inverse = Table::zero();
            self.extra += 2 * L;
        }
    }
    fn bytes(&self) -> usize {
        // Exact logical payload with u64 dimensions, interval tags and
        // uncompressed f64 coefficients. Excludes Vec/allocator metadata.
        if self.windows.is_empty() {
            return 0;
        }
        8 * (2
            + 2 * (L + self.inverse.1.len())
            + self.windows.len() * (5 + 2 * (L + self.inverse.1.len())))
    }
    fn locate(&self, pulse: usize, t: usize) -> Option<usize> {
        let i = self
            .windows
            .partition_point(|w| (w.pulse, w.end) < (pulse, t));
        let w = self.windows.get(i)?;
        (w.pulse == pulse && w.start < t && t <= w.end).then_some(i)
    }
    fn evaluate(&self, i: usize, t: usize, lo: Coord, hi: Coord) -> Answer {
        let w = &self.windows[i];
        let first = if i == 0 {
            &self.first
        } else {
            &self.windows[i - 1].last
        };
        let c = volume(self.n, lo, hi) as f64;
        let u = (t - w.start) as f64 / (w.end - w.start) as f64;
        let estimate = (1. - u) * first.sum(lo, hi)
            + u * w.last.sum(lo, hi)
            + u * (1. - u) * w.bend.sum(lo, hi);
        let radial = w.radius * ((u - 1.) * w.gain).exp();
        let inverse = self.inverse.sum(lo, hi);
        assert!(inverse > 0.);
        Answer {
            value: estimate / c,
            error: 4. * radial * (self.n.pow(3) as f64 * inverse).sqrt() / c,
        }
    }
    fn ask(&self, pulse: usize, t: usize, lo: Coord, hi: Coord) -> Option<Answer> {
        if (0..3).any(|d| lo[d] >= hi[d] || hi[d] > B) {
            return None;
        }
        Some(self.evaluate(self.locate(pulse, t)?, t, lo, hi))
    }
    fn report(&self) -> (usize, usize, f64) {
        if self.windows.is_empty() {
            return (0, 0, 0.);
        }
        // Maximum over single tiles controls every union. The radius
        // is nondecreasing in each window. Report whole blocks only.
        let component = (0..L)
            .map(|j| {
                let a = coord(j, B);
                let b = a.map(|v| v + 1);
                4. * (self.n.pow(3) as f64 * self.inverse.sum(a, b)).sqrt()
                    / volume(self.n, a, b) as f64
            })
            .fold(0., f64::max);
        let mut times = 0;
        let mut guaranteed = 0;
        let mut worst = 0_f64;
        for w in &self.windows {
            let error = component * w.radius;
            times += w.end - w.start;
            guaranteed += usize::from(error < 0.01) * (w.end - w.start);
            worst = worst.max(error);
        }
        (times, guaranteed, worst)
    }
}

fn verify(tape: &Tape, seed: u64, ps: &[Pulse]) -> (usize, f64, f64) {
    // A separate ordinary solve. Aggregate directly over every tile,
    // never using the prediction's tile() map or prefix algorithm.
    let n = tape.n;
    let model = Model::new(n, seed);
    let mut grid = model.initial();
    let mut count = 0;
    let mut worst = 0_f64;
    let mut peak = 0_f64;
    let edge = |x: usize| (n * x).div_ceil(B);
    for (p, input) in ps.iter().enumerate() {
        model.reference(&mut grid, input, |t, cells: &[Cell]| {
            let Some(i) = tape.locate(p, t) else { return };
            let w = &tape.windows[i];
            count += 1;
            let mut square = 0.;
            for b in 0..L {
                let lo = coord(b, B);
                let hi = lo.map(|v| v + 1);
                let [x, y, z] = lo;
                let mut sum = 0.;
                let mut len = 0;
                for k in edge(z)..edge(z + 1) {
                    for l in edge(y)..edge(y + 1) {
                        let r = n * (l + n * k);
                        for c in &cells[r + edge(x)..r + edge(x + 1)] {
                            sum += 4. * c.m;
                            len += 1;
                        }
                    }
                }
                let prediction = tape.evaluate(i, t, lo, hi);
                assert_eq!(len, volume(n, lo, hi));
                let err = sum / len as f64 - prediction.value;
                assert!(err.abs() <= prediction.error + 1e-10);
                worst = worst.max(err.abs());
                square += (err * len as f64).powi(2) / tape.inverse.sum(lo, hi);
            }
            let u = (t - w.start) as f64 / (w.end - w.start) as f64;
            let budget = w.radius * ((u - 1.) * w.gain).exp();
            let norm = (square / n.pow(3) as f64).sqrt() / 4.;
            assert!(norm <= budget + 1e-10, "{p} {t} {norm} {budget}");
            if budget > 1e-12 {
                peak = peak.max(norm / budget);
            }
        });
    }
    assert_eq!(count, tape.report().0);
    (count * L, worst, peak)
}

fn serve(tape: &Tape) {
    for w in &tape.windows {
        eprintln!("pulse {} steps {}..={}", w.pulse, w.start + 1, w.end);
    }
    for line in std::io::stdin().lock().lines() {
        let line = line.unwrap();
        if let Some(tail) = line.strip_prefix("slab ") {
            let question: Result<Vec<usize>, _> = tail.split_whitespace().map(str::parse).collect();
            if let Some(q) = question.ok().and_then(|v| match v.as_slice() {
                &[p, t, axis, lo, hi] => tape.slab(p, t, axis, lo, hi),
                _ => None,
            }) {
                println!("{:.17e}\t{:.17e}\t{}", q.value, q.error, q.error < 0.01);
            } else {
                println!("unavailable");
            }
            continue;
        }
        let mut words = line.split_whitespace();
        if let Some(kind @ ("fine" | "mask")) = words.next() {
            let supplied: Result<Vec<usize>, _> = words.map(str::parse).collect();
            if let Some((lo, hi)) = supplied.ok().and_then(|v| regions::query(tape, kind, &v)) {
                println!("{lo:.17e}\t{hi:.17e}\t{}", (hi - lo) / 2. < 0.01);
            } else {
                println!("unavailable");
            }
            continue;
        }
        let values: Result<Vec<usize>, _> = line.split_whitespace().map(str::parse).collect();
        if let Ok(values) = values {
            if let &[p, t, x, y, z, a, b, c] = values.as_slice() {
                if let Some(q) = tape.ask(p, t, [x, y, z], [a, b, c]) {
                    println!("{:.17e}\t{:.17e}\t{}", q.value, q.error, q.error < 0.01);
                    continue;
                }
            }
        }
        println!("unavailable");
    }
}
fn main() {
    let mut args = std::env::args().skip(1);
    let mode = args
        .next()
        .expect("expected --predict, --check, --reject or --query");
    if matches!(mode.as_str(), "--record" | "--record-slabs" | "--read") {
        if let Err(error) = cut_file::command(&mode, args.collect()) {
            eprintln!("cuts: {error}");
            std::process::exit(1);
        }
        return;
    }
    let query = mode == "--query";
    let check = mode == "--check";
    let force = mode == "--reject";
    let shapes = mode == "--shapes";
    let layers = mode == "--layers";
    assert!(query || check || force || shapes || layers || mode == "--predict");
    if layers {
        println!("n\tcase\tfull\tbase\textra\tbytes\twidth\tlevels\tcentral\tall_blocks\tall_levels\tqueries\twithin_01\tmax_bound\tmax_error");
    } else if shapes {
        println!("n\tcase\tshape\tcount\tlevels\twithin_01\tobserved_within_01\tvacuous\tmean_radius\tmax_radius\tmean_error\tmax_error");
    } else if !query {
        let extra = if check {
            "\tcomparisons\tmax_error\tmax_norm_ratio"
        } else {
            ""
        };
        println!("n\tcase\tfull\tbase\textra\twindows\ttimes\twithin_01\tworst_bound\tbytes\tfailed{extra}");
    }
    let inputs = args.collect::<Vec<_>>();
    assert!(!inputs.is_empty() && (!query || inputs.len() == 1));
    for key in inputs {
        let (n, i) = key.split_once(':').unwrap();
        let (n, i) = (n.parse::<usize>().unwrap(), i.parse::<usize>().unwrap());
        let (seed, ps) = drives::protocol(i);
        let mut tape = Tape::new(n);
        if layers {
            tape.enable();
        }
        let result = policy::run(
            n,
            seed,
            &ps,
            if force { Mode::Reject } else { Mode::Protected },
            &mut tape,
        );
        tape.finish(result.failed);
        let (times, guaranteed, worst) = tape.report();
        assert_eq!(times, result.skipped);
        if layers {
            layers::audit(
                &tape,
                i,
                seed,
                &ps,
                result.full * n.pow(3),
                result.charge(n),
            );
        } else if shapes {
            regions::audit(&tape, i, seed, &ps);
        } else if query {
            serve(&tape);
        } else {
            // Include the tile-bound scan and per-window bookkeeping for report().
            let price = tape.extra + 10 * L + 256 * (1 + tape.windows.len());
            let mut row = format!(
                "{n}\t{i}\t{}\t{}\t{price}\t{}\t{times}\t{guaranteed}\t{worst:.10e}\t{}\t{}",
                result.full * n.pow(3),
                result.charge(n),
                tape.windows.len(),
                tape.bytes(),
                result.failed
            );
            if check {
                let (count, max, ratio) = verify(&tape, seed, &ps);
                row.push_str(&format!("\t{count}\t{max:.10e}\t{ratio:.10e}"));
            }
            println!("{row}");
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn every_box_and_rewind() {
        let n = 18usize;
        let mut tape = Tape::new(n);
        let a = |j: usize| (j % 37) as f64 / 320.;
        let b = |j: usize| (j % 53) as f64 / 256.;
        let c = |j: usize| (j % 13) as f64 / 512. - 0.012;
        let q = |j: usize| 1. / (2. + (j % 5) as f64);
        tape.record(
            2,
            100,
            24,
            0.0007,
            0.5,
            (0..n.pow(3)).map(|i| (a(i), b(i), c(i), q(i))),
        );
        tape.record(
            3,
            0,
            4,
            0.001,
            0.1,
            (0..n.pow(3)).map(|i| (b(i), a(i), c(i), q(i))),
        );
        let mut bins = [[0.; 3]; L];
        for i in 0..n.pow(3) {
            let xy = coord(i, n);
            let pos = xy.map(|x| (0..B).find(|j| x < ((j + 1) * n).div_ceil(B)).unwrap());
            let v = &mut bins[idx(pos)];
            v[0] += 4. * (0.25 * a(i) + 0.75 * b(i) + 0.1875 * c(i));
            v[1] += q(i);
            v[2] += 1.;
        }
        let again = tape.ask(2, 118, [1, 4, 2], [4, 7, 8]).unwrap();
        let mut count = 0;
        for x in 0..B {
            for y in 0..B {
                for z in 0..B {
                    let lo = [x, y, z];
                    for i in x + 1..=B {
                        for j in y + 1..=B {
                            for k in z + 1..=B {
                                let hi = [i, j, k];
                                let prediction = tape.ask(2, 118, lo, hi).unwrap();
                                let mut total = [0.; 3];
                                for d in z..k {
                                    for h in y..j {
                                        for g in x..i {
                                            for (r, m) in total.iter_mut().zip(bins[idx([g, h, d])])
                                            {
                                                *r += m;
                                            }
                                        }
                                    }
                                }
                                assert!((prediction.value - total[0] / total[2]).abs() < 1e-11);
                                let err = 4.
                                    * 0.0007
                                    * (-0.125_f64).exp()
                                    * (n.pow(3) as f64 * total[1]).sqrt()
                                    / total[2];
                                assert!((prediction.error - err).abs() < 1e-12);
                                count += 1;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(count, 46656);
        assert_eq!(tape.ask(2, 118, [1, 4, 2], [4, 7, 8]), Some(again));
        let middle = tape.ask(3, 1, [0; 3], [8; 3]).unwrap();
        let after_renewal = (0..n.pow(3))
            .map(|i| 4. * (0.75 * b(i) + 0.25 * a(i) + 0.1875 * c(i)))
            .sum::<f64>()
            / n.pow(3) as f64;
        assert!((middle.value - after_renewal).abs() < 1e-12);
        let all = tape.ask(3, 4, [0; 3], [8; 3]).unwrap();
        assert!(
            (all.value - 4. * (0..n.pow(3)).map(a).sum::<f64>() / n.pow(3) as f64).abs() < 1e-12
        );
        for (p, t) in [(2, 100), (2, 125), (3, 0), (1, 118), (4, 1)] {
            assert!(tape.locate(p, t).is_none());
        }
        for (lo, hi) in [([1; 3], [1; 3]), ([3; 3], [2; 3]), ([1; 3], [9; 3])] {
            assert!(tape.ask(2, 118, lo, hi).is_none());
        }
        tape.finish(true);
        assert!(tape.locate(2, 118).is_none() && tape.bytes() == 0 && tape.extra > 0);
    }
}
