//! A restricted reader for full coordinate layers and slabs.
//! No solver or reference trajectory is queried when packing a recorded history.
use super::{cut_file, exposures::Job, Model, Table, Tape};
use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::io::{BufRead, Write};

const TOL: f64 = 0.01;
const MAGIC: &[u8; 8] = b"CM-LIN01";
const HEADER: usize = 8 + 32 + 2 + 4 + 32;
const STEP: usize = 2 + 4 + 8;

#[derive(Clone)]
struct Knot {
    time: usize,
    wide: bool,
    values: Vec<u16>,
}
impl Knot {
    fn quantize(time: usize, wide: bool, ys: &[f64]) -> Self {
        let q = if wide { 65535. } else { 255. };
        Self {
            time,
            wide,
            values: ys
                .iter()
                .map(|&y| (q * y.clamp(0., 1.)).round() as u16)
                .collect(),
        }
    }
    fn get(&self, j: usize) -> f64 {
        self.values[j] as f64 / if self.wide { 65535. } else { 255. }
    }
    fn bytes(&self) -> usize {
        1 + self.values.len() * (1 + usize::from(self.wide))
    }
    fn write(&self, buf: &mut Vec<u8>) {
        buf.push(u8::from(self.wide));
        for x in &self.values {
            buf.extend_from_slice(&x.to_le_bytes()[..1 + usize::from(self.wide)]);
        }
    }
}
struct Edge {
    pulse: usize,
    left: Knot,
    right: Knot,
    radius: f64,
}
impl Edge {
    fn predict(&self, t: usize, j: usize) -> f64 {
        linear(&self.left, &self.right, t, j)
    }
}
fn linear(left: &Knot, right: &Knot, t: usize, j: usize) -> f64 {
    let u = (t - left.time) as f64 / (right.time - left.time) as f64;
    (1. - u) * left.get(j) + u * right.get(j)
}
struct Record {
    n: usize,
    source: [u8; 32],
    edges: Vec<Edge>,
}
struct Block {
    start: usize,
    end: usize,
    left: Vec<f64>,
    right: Vec<f64>,
    bend: Vec<f64>,
    allowance: Vec<f64>,
}

// Exact absolute maximum on [0,1] of a*(1-u) + c*u + b*u*(1-u).
fn peak(a: f64, c: f64, b: f64) -> f64 {
    let mut top = a.abs().max(c.abs());
    if b != 0. {
        let u = (c - a + b) / (2. * b);
        if (0.0..1.0).contains(&u) {
            top = top.max(((1. - u) * a + u * c + u * (1. - u) * b).abs());
        }
    }
    top
}
fn price(left: &Knot, right: &Knot, path: &[Block]) -> Option<f64> {
    let mut bound = 0_f64;
    for w in path {
        for j in 0..w.bend.len() {
            let a = w.left[j] - linear(left, right, w.start, j);
            let c = w.right[j] - linear(left, right, w.end, j);
            let r = peak(a, c, w.bend[j]) + w.allowance[j];
            if !r.is_finite() || r >= TOL {
                return None;
            }
            bound = bound.max(r);
        }
    }
    Some(bound)
}

// The pulse label and knot time are charged once per new edge. A first
// knot has its own time and data. Inadmissible edges are absent.
fn shortest(pulse: usize, blocks: &[Block], widths: &[bool]) -> Result<(usize, Vec<Edge>), String> {
    let len = blocks.len();
    let options = std::iter::once((blocks[0].start, &blocks[0].left))
        .chain(blocks.iter().map(|b| (b.end, &b.right)))
        .map(|(t, y)| {
            widths
                .iter()
                .map(|&w| Knot::quantize(t, w, y))
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut costs = vec![vec![usize::MAX; widths.len()]; len + 1];
    let mut prev = vec![vec![None; widths.len()]; len + 1];
    for (j, p) in options[0].iter().enumerate() {
        costs[0][j] = 4 + p.bytes()
    }
    for i in 1..=len {
        for (j, q) in options[i].iter().enumerate() {
            for k in 0..i {
                for (h, p) in options[k].iter().enumerate() {
                    let cost = costs[k][h].saturating_add(STEP + q.bytes());
                    if cost >= costs[i][j] {
                        continue;
                    }
                    if let Some(r) = price(p, q, &blocks[k..i]) {
                        costs[i][j] = cost;
                        prev[i][j] = Some((k, h, r));
                    }
                }
            }
        }
    }
    let mut i = len;
    let mut j = (0..widths.len()).min_by_key(|&j| costs[len][j]).unwrap();
    let total = costs[i][j];
    let mut edges = vec![];
    while i > 0 {
        let (a, b, radius) = prev[i][j].ok_or("no certified chain for this pulse")?;
        edges.push(Edge {
            pulse,
            left: options[a][b].clone(),
            right: options[i][j].clone(),
            radius,
        });
        (i, j) = (a, b);
    }
    edges.reverse();
    Ok((total, edges))
}
fn pack(t: &Tape, source: [u8; 32], widths: &[bool]) -> Result<Record, String> {
    let n = t.n;
    if !t.windows.is_empty() && t.inverse.1.is_empty() {
        return Err("missing layer data".into());
    }
    let entries = |x: &Table| {
        (0..3 * n)
            .map(|j| x.slab(n, j / n, j % n, j % n + 1) / ((n * n) as f64))
            .collect::<Vec<_>>()
    };
    let mut record = Record {
        n,
        source,
        edges: vec![],
    };
    let mut length = HEADER;
    if !t.windows.is_empty() {
        let factor = entries(&t.inverse)
            .into_iter()
            .map(|v| 4. * (v * n as f64).sqrt())
            .collect::<Vec<_>>();
        let mut left = entries(&t.first);
        for run in t.windows.chunk_by(|a, b| a.pulse == b.pulse) {
            let mut blocks = vec![];
            for w in run {
                let right = entries(&w.last);
                let bend = entries(&w.bend);
                let allowance = factor.iter().map(|z| w.radius * z).collect();
                if left
                    .iter()
                    .chain(&right)
                    .chain(&bend)
                    .any(|x| !x.is_finite() || x.abs() > 10.)
                {
                    return Err("invalid layer coefficient".into());
                }
                blocks.push(Block {
                    start: w.start,
                    end: w.end,
                    left,
                    right: right.clone(),
                    bend,
                    allowance,
                });
                left = right;
            }
            let (cost, path) = shortest(run[0].pulse, &blocks, widths)?;
            length += cost;
            record.edges.extend(path)
        }
    }
    assert_eq!(record.encode().len(), length);
    Ok(record)
}

impl Record {
    fn encode(&self) -> Vec<u8> {
        let mut s = MAGIC.to_vec();
        s.extend_from_slice(&self.source);
        s.extend_from_slice(&(self.n as u16).to_le_bytes());
        s.extend_from_slice(&u32::try_from(self.edges.len()).unwrap().to_le_bytes());
        let mut last = None;
        for e in &self.edges {
            s.extend_from_slice(&(e.pulse as u16).to_le_bytes());
            if last != Some(e.pulse) {
                s.extend_from_slice(&(e.left.time as u32).to_le_bytes());
                e.left.write(&mut s);
            }
            last = Some(e.pulse);
            s.extend_from_slice(&(e.right.time as u32).to_le_bytes());
            s.extend_from_slice(&e.radius.to_le_bytes());
            e.right.write(&mut s);
        }
        let tag = Sha256::digest(&s);
        s.extend_from_slice(&tag);
        s
    }
    fn decode(raw: &[u8]) -> Option<Self> {
        if raw.len() < HEADER || &raw[..8] != MAGIC {
            return None;
        }
        let (body, hash) = raw.split_at(raw.len() - 32);
        if Sha256::digest(body)[..] != *hash {
            return None;
        }
        let mut r = Reader(&body[8..]);
        let source = r.take()?;
        let n = u16::from_le_bytes(r.take()?) as usize;
        let count = u32::from_le_bytes(r.take()?) as usize;
        if !(8..=256).contains(&n) || !n.is_multiple_of(2) || count > r.0.len() / (STEP + 1 + 3 * n)
        {
            return None;
        }
        let mut edges: Vec<Edge> = vec![];
        for _ in 0..count {
            let pulse = u16::from_le_bytes(r.take()?) as usize;
            if pulse >= 1024 {
                return None;
            }
            let left = match edges.last() {
                Some(e) if pulse == e.pulse => e.right.clone(),
                prior => {
                    let knot = r.knot(n)?;
                    if prior.is_some_and(|p| pulse != p.pulse + 1 || knot.time != 0) {
                        return None;
                    }
                    knot
                }
            };
            let end = u32::from_le_bytes(r.take()?) as usize;
            let radius = f64::from_le_bytes(r.take()?);
            if end <= left.time || end > 10 * n * n + 256 || !(0.0..TOL).contains(&radius) {
                return None;
            }
            let right = r.values(n, end)?;
            edges.push(Edge {
                pulse,
                left,
                right,
                radius,
            });
        }
        r.0.is_empty().then_some(Self { n, source, edges })
    }
    fn find(&self, p: usize, t: usize) -> Option<&Edge> {
        let j = self
            .edges
            .partition_point(|e| (e.pulse, e.right.time) < (p, t));
        self.edges
            .get(j)
            .filter(|e| e.pulse == p && e.left.time < t)
    }
    fn ask(&self, p: usize, t: usize, axis: usize, l: usize, h: usize) -> Option<(f64, f64)> {
        if axis >= 3 || l >= h || h > self.n {
            return None;
        }
        let e = self.find(p, t)?;
        let value = (l..h).map(|j| e.predict(t, axis * self.n + j)).sum::<f64>() / (h - l) as f64;
        Some((value, e.radius))
    }
}
struct Reader<'a>(&'a [u8]);
impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Option<[u8; N]> {
        let (head, tail) = self.0.split_at_checked(N)?;
        self.0 = tail;
        head.try_into().ok()
    }
    fn knot(&mut self, n: usize) -> Option<Knot> {
        let time = u32::from_le_bytes(self.take()?) as usize;
        self.values(n, time)
    }
    fn values(&mut self, n: usize, time: usize) -> Option<Knot> {
        let wide = match self.take::<1>()?[0] {
            0 => false,
            1 => true,
            _ => return None,
        };
        let values = (0..3 * n)
            .map(|_| {
                if wide {
                    self.take().map(u16::from_le_bytes)
                } else {
                    self.take::<1>().map(|[v]| v as u16)
                }
            })
            .collect::<Option<Vec<_>>>()?;
        Some(Knot { time, wide, values })
    }
}

fn read(path: &str) -> Result<Record, String> {
    let raw = fs::read(path).map_err(|e| e.to_string())?;
    Record::decode(&raw).ok_or_else(|| "invalid compact archive".to_string())
}
fn open_native(path: &str) -> Result<(Tape, [u8; 32]), String> {
    let raw = fs::read(path).map_err(|e| e.to_string())?;
    let tape = cut_file::decode(&raw)?;
    Ok((tape, raw[8..40].try_into().unwrap()))
}

fn audit(program: &str, native: &str, stored: &str) -> Result<(), String> {
    let raw = fs::read(program).map_err(|e| e.to_string())?;
    let job: Job = serde_json::from_slice(&raw).map_err(|e| e.to_string())?;
    let (original, id) = open_native(native)?;
    if !original.windows.is_empty() && original.inverse.1.is_empty() {
        return Err("missing layer data".into());
    }
    let record = read(stored)?;
    let n = record.n;
    if id != record.source || id[..] != Sha256::digest(&raw)[..] || job.side != n || original.n != n
    {
        return Err("program or side mismatch".into());
    }
    if original
        .windows
        .iter()
        .map(|w| w.end - w.start)
        .sum::<usize>()
        != record
            .edges
            .iter()
            .map(|e| e.right.time - e.left.time)
            .sum::<usize>()
    {
        return Err("coverage differs".into());
    }
    let mut checks = 0;
    let mut direct = 0_f64;
    let mut envelope = 0_f64;
    let mut max_budget = 0_f64;
    let model = Model::new(n, job.seed);
    let mut cells = model.initial();
    for (p, pulse) in job.program()?.iter().enumerate() {
        model.reference(&mut cells, pulse, |t, state| {
            assert_eq!(original.locate(p, t).is_some(), record.find(p, t).is_some());
            if record.find(p, t).is_none() {
                return;
            }
            let mut sums = vec![0_f64; 3 * n];
            for (i, c) in state.iter().enumerate() {
                sums[i % n] += 4. * c.m;
                sums[n + i / n % n] += 4. * c.m;
                sums[2 * n + i / (n * n)] += 4. * c.m;
            }
            for (j, sum) in sums.into_iter().enumerate() {
                let (axis, x) = (j / n, j % n);
                let (v, r) = record.ask(p, t, axis, x, x + 1).unwrap();
                let orig = original.slab(p, t, axis, x, x + 1).unwrap();
                let exact = sum / (n * n) as f64;
                assert!((exact - orig.value).abs() <= orig.error + 1e-10);
                let err = (v - exact).abs();
                let inherited = (v - orig.value).abs() + orig.error;
                assert!(err <= r + 1e-10 && inherited <= r + 1e-10 && r < TOL);
                direct = direct.max(err);
                envelope = envelope.max(inherited);
                max_budget = max_budget.max(r);
                checks += 1;
            }
        });
    }
    assert_eq!(checks, original.report().0 * 3 * n);
    println!("{checks}\t{direct:.10e}\t{envelope:.10e}\t{max_budget:.10e}");
    Ok(())
}
fn compress(native: &str, dest: &str) -> Result<(), String> {
    let (tape, src) = open_native(native)?;
    let rec = pack(&tape, src, &[false, true])?;
    let raw = rec.encode();
    let copy = Record::decode(&raw).ok_or("self-read failed")?;
    assert_eq!(copy.encode(), raw);
    let mut out = File::create_new(dest).map_err(|e| e.to_string())?;
    out.write_all(&raw).map_err(|e| e.to_string())?;
    let mut narrow = 0;
    let mut wide = 0;
    let mut last = None;
    for e in &rec.edges {
        let mut visit = |k: &Knot| if k.wide { wide += 1 } else { narrow += 1 };
        if last != Some(e.pulse) {
            visit(&e.left)
        }
        last = Some(e.pulse);
        visit(&e.right);
    }
    let costs = [false, true].map(|w| pack(&tape, src, &[w]).map_or(0, |r| r.encode().len()));
    let layers = HEADER
        + if tape.windows.is_empty() {
            0
        } else {
            24 * tape.n + tape.windows.len() * (48 * tape.n + 18)
        };
    println!(
        "{}\t{}\t{}\t{}\t{narrow}\t{wide}\t{}\t{}\t{}",
        fs::metadata(native).unwrap().len(),
        layers,
        tape.windows.len(),
        rec.edges.len(),
        costs[0],
        costs[1],
        raw.len()
    );
    Ok(())
}
pub fn command() -> Result<(), String> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    match args
        .iter()
        .map(String::as_str)
        .collect::<Vec<_>>()
        .as_slice()
    {
        ["pack", native, dest] => compress(native, dest),
        ["constant", native] => constant(native),
        ["audit", job, native, dest] => audit(job, native, dest),
        ["read", file] => {
            let r = read(file)?;
            for edge in &r.edges {
                eprintln!(
                    "pulse {} steps {}..={}",
                    edge.pulse,
                    edge.left.time + 1,
                    edge.right.time
                )
            }
            for line in std::io::stdin().lock().lines() {
                let line = line.map_err(|e| e.to_string())?;
                let result = line.strip_prefix("slab ").and_then(|q| {
                    let parts = q
                        .split_whitespace()
                        .map(str::parse)
                        .collect::<Result<Vec<usize>, _>>()
                        .ok()?;
                    let &[p, t, a, x, y] = parts.as_slice() else {
                        return None;
                    };
                    r.ask(p, t, a, x, y)
                });
                if let Some((v, bound)) = result {
                    // Match the numerical check allowance used by the independent audit.
                    let reported = bound + 1e-10;
                    println!("{v:.17e}\t{reported:.17e}\t{}", reported < TOL)
                } else {
                    println!("unavailable")
                }
            }
            Ok(())
        }
        _ => Err(
            "use pack native.bin new.bin | read file.bin | audit job.json native.bin compact.bin | constant native.bin"
                .into(),
        ),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toy(y: &[f64], b: f64, a: f64) -> Vec<Block> {
        y.windows(2)
            .enumerate()
            .map(|(i, z)| Block {
                start: 10 * i,
                end: 10 * (i + 1),
                left: vec![z[0]; 24],
                right: vec![z[1]; 24],
                bend: vec![b; 24],
                allowance: vec![a; 24],
            })
            .collect()
    }

    #[test]
    fn endpoints_are_not_enough() {
        let arcs = toy(&[0., 0.], 0.04, 0.);
        assert_eq!(peak(0., 0., 0.04), 0.01);
        assert!(shortest(1, &arcs, &[false, true]).is_err());
        assert!(shortest(1, &toy(&[0.5, 0.5], 0., 0.009), &[false]).is_err());
        assert!(shortest(1, &toy(&[0.5, 0.5], 0., 0.009), &[false, true]).is_ok());
        assert_eq!(Knot::quantize(0, false, &[0.5]).values, [128]);
        assert!(shortest(1, &toy(&[0., 0.], -0.044, 0.), &[false, true]).is_err());
        let mut state = 33_u32;
        let mut number = || {
            state = state.wrapping_mul(1664525).wrapping_add(1013904223);
            state as f64 / (u32::MAX as f64) - 0.5
        };
        for _ in 0..2048 {
            let (a, c, b) = (number(), number(), number());
            let high = peak(a, c, b);
            let mut grid = 0_f64;
            for i in 0..=512 {
                let u = i as f64 / 512.;
                grid = grid.max((a * (1. - u) + c * u + b * u * (1. - u)).abs());
            }
            assert!(high + 1e-14 >= grid && high - grid <= b.abs() / (4. * 512. * 512.) + 1e-14)
        }
    }

    // Enumerate every optional internal knot (absent, narrow, wide) and
    // both endpoint widths. Compare to the actual length of the serializer.
    fn brute(path: &[Block]) -> Option<usize> {
        let n = path.len();
        let mut costs = vec![];
        for mut word in 0..4 * 3_usize.pow((n - 1) as u32) {
            let mut knot = Knot::quantize(path[0].start, word % 2 == 1, &path[0].left);
            let wide_last = (word / 2) % 2 == 1;
            word /= 4;
            let mut prev = 0;
            let mut edges = vec![];
            for i in 1..=n {
                let width = if i == n {
                    1 + usize::from(wide_last)
                } else {
                    word % 3
                };
                word /= 3;
                if width == 0 {
                    continue;
                }
                let target = Knot::quantize(path[i - 1].end, width == 2, &path[i - 1].right);
                let Some(r) = price(&knot, &target, &path[prev..i]) else {
                    break;
                };
                edges.push(Edge {
                    pulse: 0,
                    left: knot.clone(),
                    right: target.clone(),
                    radius: r,
                });
                knot = target;
                prev = i;
            }
            if prev == n {
                costs.push(
                    Record {
                        n: 8,
                        source: [0; 32],
                        edges,
                    }
                    .encode()
                    .len()
                        - HEADER,
                )
            }
        }
        costs.into_iter().min()
    }
    #[test]
    fn bytes_match_exhaustive_search() {
        for k in 0..48 {
            let path = (0..7)
                .map(|i| 0.2 + 0.01 * i as f64 + ((i * k * 3 + 7) % 11) as f64 * 0.0016)
                .collect::<Vec<_>>();
            let b = toy(&path, (k % 5) as f64 * 0.003, (k % 8) as f64 * 0.0013);
            assert_eq!(
                brute(&b),
                shortest(0, &b, &[false, true]).ok().map(|(c, _)| c)
            )
        }
    }

    #[test]
    fn boundary_ownership_and_damaged_records() {
        let mut edges = shortest(1, &toy(&[0., 0.4, 0.], 0., 0.), &[false, true])
            .unwrap()
            .1;
        assert_eq!(edges.len(), 2);
        edges.extend(
            shortest(2, &toy(&[0., 0.3], 0., 0.), &[false, true])
                .unwrap()
                .1,
        );
        let src = Record {
            n: 8,
            source: [2; 32],
            edges,
        }
        .encode();
        let r = Record::decode(&src).unwrap();
        assert_eq!(r.encode(), src);
        assert_eq!(r.find(1, 10).unwrap().right.time, 10);
        assert_eq!(r.find(1, 11).unwrap().left.time, 10);
        assert_eq!(r.find(2, 1).unwrap().left.time, 0);
        for (p, t) in [(0, 10), (1, 0), (1, 21), (2, 0), (2, 11), (3, 1)] {
            assert!(r.find(p, t).is_none())
        }
        for (a, l, h) in [(3, 1, 3), (0, 2, 2), (2, 1, 9)] {
            assert!(r.ask(1, 5, a, l, h).is_none())
        }
        let empty = Record {
            n: 8,
            source: [2; 32],
            edges: vec![],
        }
        .encode();
        assert_eq!(empty.len(), HEADER);
        assert!(Record::decode(&empty).unwrap().find(0, 0).is_none());
        for i in 0..src.len() {
            assert!(Record::decode(&src[..i]).is_none())
        }
        // Correct checksum cannot rescue bad sizes, width tag or radius.
        for (i, bytes) in [
            (40, 7u16.to_le_bytes().to_vec()),
            (42, u32::MAX.to_le_bytes().to_vec()),
            (52, vec![3u8]),
            (81, f64::NAN.to_le_bytes().to_vec()),
            (81, 0.01_f64.to_le_bytes().to_vec()),
        ] {
            let mut b = src[..src.len() - 32].to_vec();
            b[i..i + bytes.len()].copy_from_slice(&bytes);
            let h = Sha256::digest(&b);
            b.extend_from_slice(&h);
            assert!(Record::decode(&b).is_none());
        }
    }
}

// Diagnostic only. A shared vector can serve a set of times if all of
// their per-layer intervals intersect. Take the longest feasible prefix.
#[derive(Default)]
struct Holds {
    count: usize,
    overlap: Vec<(f64, f64)>,
}
fn intersects(a: &[(f64, f64)], b: &[(f64, f64)]) -> bool {
    a.iter().zip(b).all(|(&(x, y), &(s, t))| x <= t && s <= y)
}
impl Holds {
    fn receive(&mut self, row: &[(f64, f64)]) {
        if self.overlap.is_empty() || !intersects(&self.overlap, row) {
            self.count += 1;
            self.overlap = row.to_vec();
        } else {
            for (o, x) in self.overlap.iter_mut().zip(row) {
                *o = (o.0.max(x.0), o.1.min(x.1))
            }
        }
    }
}
fn constant(native: &str) -> Result<(), String> {
    let (t, _) = open_native(native)?;
    if !t.windows.is_empty() && t.inverse.1.is_empty() {
        return Err("missing layers".into());
    }
    let mut seen: Vec<Vec<(f64, f64)>> = vec![];
    let mut count = 0;
    let mut lower = 0;
    let mut upper = 0;
    let mut times = 0;
    let mut margin = f64::INFINITY;
    let mut removed = 0_f64;
    for pulse in t.windows.chunk_by(|a, b| a.pulse == b.pulse) {
        let mut loose = Holds::default();
        let mut strict = Holds::default();
        let mut minhigh = vec![f64::INFINITY; 3 * t.n];
        let mut maxlow = vec![f64::NEG_INFINITY; 3 * t.n];
        for w in pulse {
            for k in w.start + 1..=w.end {
                let mut possible = Vec::with_capacity(3 * t.n);
                let mut sure = Vec::with_capacity(3 * t.n);
                for j in 0..3 * t.n {
                    let a = t.slab(w.pulse, k, j / t.n, j % t.n, j % t.n + 1).unwrap();
                    let err = a.error + 1e-10;
                    if err >= TOL {
                        return Err("insufficient pointwise slack".into());
                    }
                    let (lo, hi) = (a.value - err, a.value + err);
                    minhigh[j] = minhigh[j].min(hi);
                    maxlow[j] = maxlow[j].max(lo);
                    possible.push((lo - TOL, hi + TOL));
                    sure.push((hi - TOL, lo + TOL));
                }
                if seen.iter().all(|b| !intersects(b, &possible)) {
                    for other in &seen {
                        let gap = other
                            .iter()
                            .zip(&possible)
                            .map(|(&(l, h), &(x, y))| (l - y).max(x - h))
                            .fold(0., f64::max);
                        assert!(gap > 0.);
                        margin = margin.min(gap);
                    }
                    seen.push(possible.clone())
                }
                times += 1;
                loose.receive(&possible);
                strict.receive(&sure);
            }
        }
        count += 1;
        lower += loose.count;
        upper += strict.count;
        for (a, b) in maxlow.iter().zip(minhigh) {
            removed = removed.max((a - b) * 0.5)
        }
    }
    assert!(seen.len() <= lower && lower <= upper);
    if !margin.is_finite() {
        margin = 0.
    }
    println!(
        "{count}\t{times}\t{}\t{lower}\t{upper}\t{removed:.10e}\t{margin:.10e}",
        seen.len()
    );
    Ok(())
}

#[cfg(test)]
mod control {
    use super::*;
    #[test]
    fn longest_prefix_is_optimal() {
        for mut code in 0..4usize.pow(6) {
            let data: Vec<_> = (0..6)
                .map(|_| {
                    let i = code % 4;
                    code /= 4;
                    [
                        (i as f64, i as f64 + 1.),
                        ((i / 2) as f64, (i / 2) as f64 + 0.75),
                    ]
                })
                .collect();
            let mut g = Holds::default();
            for row in &data {
                g.receive(row)
            }
            let mut best = 6;
            for mask in 0..32_u32 {
                let mut first = 0;
                let mut valid = true;
                for i in 0..6 {
                    if (first..i).any(|j| !intersects(&data[j], &data[i])) {
                        valid = false;
                        break;
                    }
                    if mask & (1 << i) != 0 {
                        first = i + 1
                    }
                }
                if valid {
                    best = best.min(1 + mask.count_ones() as usize)
                }
            }
            assert_eq!(best, g.count);
        }
    }
}
