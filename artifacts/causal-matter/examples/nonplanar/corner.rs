//! Refine the trace on a fixed polygon, preserving the original probe location.
use super::{bridge, grow, nodes, traces, LANES, REACTION};

struct Shape {
    x: Vec<f64>,
    h: Vec<f64>,
    ca: f64,
    cb: f64,
}

impl Shape {
    // All new vertices are interpolated on original edges. An odd number
    // of equal subpanels leaves one collocation center at the old midpoint.
    fn refine(&self, first: usize, extent: usize, spread: usize) -> (Vec<f64>, Vec<f64>) {
        assert!(first % 2 == 1 && extent > 0);
        let mut x = vec![self.x[0]];
        let mut h = vec![self.h[0]];
        for i in 0..self.x.len() - 1 {
            let mut count = first;
            if i >= extent {
                count = 1;
            } else if i > 0 {
                count = (first / 3usize.pow(i.div_ceil(spread).ilog2() + 1)).max(1);
            }
            for j in 1..count {
                let s = j as f64 / count as f64;
                x.push(self.x[i] + s * (self.x[i + 1] - self.x[i]));
                h.push(self.h[i] + s * (self.h[i + 1] - self.h[i]));
            }
            x.push(self.x[i + 1]);
            h.push(self.h[i + 1]);
        }
        (x, h)
    }

    fn probe(&self, first: usize, extent: usize, ports: usize, spread: usize) -> f64 {
        let (x, h) = self.refine(first, extent, spread);
        let (panels, [a, b]) = traces(&x, &h, REACTION[0], ports);
        let index = first / 2;
        let p = panels[index];
        assert!((p.x - 0.5 * (self.x[0] + self.x[1])).abs() < 1e-14);
        assert!((p.y - 0.5 * (self.h[0] + self.h[1])).abs() < 1e-14);
        let c = self.ca * a[index] + self.cb * b[index];
        println!(
            "{first}\t{extent}\t{spread}\t{ports}\t{}\t{}\t{:.15}\t{:.15}\t{:.12}",
            x.len() - 1,
            panels.len(),
            p.x,
            p.y,
            c
        );
        c
    }
}

pub fn main() {
    // Same t=12 snapshot as nonplanar --profile. Grow only once.
    let share = bridge::birth(0, 0, LANES) as f64 / LANES as f64;
    let v = grow(256, 256, &[(0, share), (1, 1. - share)])
        .pop()
        .unwrap();
    let shape = Shape {
        x: nodes(256, 0.75),
        h: v.profiles[0].clone(),
        ca: v.ca,
        cb: v.cb,
    };
    eprintln!("ca={} cb={}", shape.ca, shape.cb);
    println!("first\textent\tspread\tports\twall\tunknowns\tx\ty\tc");
    let [coarse, _, _, _, medium, fine] =
        [(1, 64), (3, 80), (9, 96), (27, 128), (81, 160), (243, 192)]
            .map(|(q, p)| shape.probe(q, 32, p, 1));
    // Change the port resolution alone on both the original and refined walls.
    let ports_only = shape.probe(1, 32, 320, 1);
    let more_ports = shape.probe(243, 32, 320, 1);
    let compact = shape.probe(243, 4, 192, 1);
    let wider = shape.probe(243, 8, 192, 1);
    let broad = shape.probe(243, 32, 192, 2);
    assert!((wider - fine).abs() < (compact - fine).abs());
    assert!((coarse - fine).abs() > 0.002 && (medium - fine).abs() < 2e-5);
    assert!((ports_only - coarse).abs() < 0.0001);
    assert!((more_ports - fine).abs() < 5e-6 && (broad - fine).abs() < 2e-5);
}

#[cfg(test)]
mod tests {
    use super::super::area;
    use super::*;

    #[test]
    fn preserve_every_vertex_and_the_target_midpoint() {
        let shape = Shape {
            x: vec![0., 0.12, 0.26, 0.55, 1., 2.],
            h: vec![1.25, 1.30, 1.33, 1.4, 1.38, 1.35],
            ca: 1.,
            cb: 0.,
        };
        for q in [1, 3, 9, 27, 81, 243] {
            let (x, h) = shape.refine(q, 4, 1);
            assert!((area(&x, &h) - area(&shape.x, &shape.h)).abs() < 1e-13);
            for (&x0, &h0) in shape.x.iter().zip(&shape.h) {
                let j = x.partition_point(|&v| v < x0);
                assert_eq!((x[j], h[j]), (x0, h0));
            }
            for (&xi, &hi) in x.iter().zip(&h).skip(1) {
                let j = shape.x.partition_point(|&v| v < xi);
                let t = (xi - shape.x[j - 1]) / (shape.x[j] - shape.x[j - 1]);
                let y = (1. - t) * shape.h[j - 1] + t * shape.h[j];
                assert!((hi - y).abs() < 1e-14);
            }
            assert!((x[q / 2] + x[q / 2 + 1] - shape.x[1]).abs() < 1e-14);
        }
    }
}
