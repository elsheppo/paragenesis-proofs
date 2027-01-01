//! Backward-Euler diffusion on an undirected conductance graph. See FLUX.md.
//! Edge conductances do not include the implicit time coefficient. In the
//! usual finite-volume form diag = V/dt + boundary rates and rhs = m/dt + feed.

#[derive(Clone, Copy, Debug)]
pub struct Edge {
    pub i: usize,
    pub j: usize,
    pub g: f64,
}

impl Edge {
    pub fn new(i: usize, j: usize, g: f64) -> Self {
        Self { i, j, g }
    }
}

#[derive(Clone, Copy, Debug)]
struct Link {
    j: usize,
    g: f64,
}

#[derive(Clone, Debug, Default)]
struct Pattern {
    active: Vec<bool>,
    offset: Vec<usize>,
    upper: Vec<Link>,
    components: Vec<usize>,
    nodes: Vec<usize>,
}

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

impl Pattern {
    // Group components without permuting the original indices within one.
    // Thus no physical or iteration scalar is shared across a disconnection.
    fn prepare(&mut self, active: &[bool], edges: &[Edge]) {
        if active == self.active && !self.offset.is_empty() {
            return;
        }
        let n = active.len();
        self.active.clear();
        self.active.extend_from_slice(active);
        self.upper.clear();
        self.offset.clear();
        self.offset.resize(n + 1, 0);
        let mut parent: Vec<_> = (0..n).collect();
        for &Edge { i, j, g } in edges {
            if active[i] && active[j] {
                self.offset[i + 1] += 1;
                self.upper.push(Link { j, g });
                let a = root(&mut parent, i);
                let b = root(&mut parent, j);
                parent[a.max(b)] = a.min(b);
            }
        }
        let mut pos = vec![0; n];
        for (i, &on) in active.iter().enumerate() {
            self.offset[i + 1] += self.offset[i];
            if on {
                let a = root(&mut parent, i);
                pos[a] += 1;
            }
        }
        self.components.clear();
        self.components.push(0);
        let mut used = 0;
        for count in &mut pos {
            if *count > 0 {
                let len = *count;
                *count = used;
                used += len;
                self.components.push(used);
            }
        }
        self.nodes.resize(used, 0);
        for i in 0..n {
            if active[i] {
                let p = &mut pos[parent[i]];
                self.nodes[*p] = i;
                *p += 1;
            }
        }
    }

    #[inline]
    fn row(&self, i: usize) -> &[Link] {
        &self.upper[self.offset[i]..self.offset[i + 1]]
    }

    // Accumulate each equal and opposite pair once. Constant x has exactly
    // zero internal flux, including when local V/dt is very small.
    fn apply(&self, nodes: &[usize], d: &[f64], x: &[f64], a: &mut [f64]) {
        for &i in nodes {
            a[i] = d[i] * x[i];
        }
        for &i in nodes {
            let xi = x[i];
            let mut ai = a[i];
            for &Link { j, g } in self.row(i) {
                let f = g * (xi - x[j]);
                ai += f;
                a[j] -= f;
            }
            a[i] = ai;
        }
    }

    // Row-sum-preserving incomplete factorization M=(D-Uᵀ)D⁻¹(D-U).
    // With U strictly upper conductances, D_i−sum(U_i) = e_i, where
    // e_i=d_i+sum_{j<i} g_ij e_j/D_j > 0. Avoid cancellation in the pivot.
    fn factor(&self, nodes: &[usize], d: &[f64], inv: &mut [f64]) {
        for &i in nodes {
            inv[i] = d[i];
        }
        for &i in nodes {
            let row = self.row(i);
            let up: f64 = row.iter().map(|link| link.g).sum();
            let extra = inv[i];
            inv[i] = 1. / (extra + up);
            let ratio = extra * inv[i];
            for &Link { j, g } in row {
                inv[j] += g * ratio;
            }
        }
    }

    // Apply inverse factors in the natural index order for this component.
    fn precondition(&self, nodes: &[usize], inv: &[f64], r: &[f64], z: &mut [f64]) -> f64 {
        for &i in nodes {
            z[i] = r[i];
        }
        for &i in nodes {
            let f = z[i] * inv[i];
            for &Link { j, g } in self.row(i) {
                z[j] += g * f;
            }
        }
        let mut dot = 0.;
        for &i in nodes.iter().rev() {
            let mut y = z[i];
            for &Link { j, g } in self.row(i) {
                y += g * z[j];
            }
            z[i] = y * inv[i];
            dot += r[i] * z[i];
        }
        dot
    }
}

#[derive(Clone, Debug)]
struct Work {
    inv: Vec<f64>,
    u: Vec<f64>,
    b: Vec<f64>,
    r: Vec<f64>,
    z: Vec<f64>,
    p: Vec<f64>,
    ap: Vec<f64>,
}

struct System<'a> {
    graph: &'a Pattern,
    nodes: &'a [usize],
    d: &'a [f64],
    rhs: &'a [f64],
}

impl Work {
    fn new(n: usize) -> Self {
        Self {
            inv: vec![0.; n],
            u: vec![0.; n],
            b: vec![0.; n],
            r: vec![0.; n],
            z: vec![0.; n],
            p: vec![0.; n],
            ap: vec![0.; n],
        }
    }

    fn solve(&mut self, sys: System<'_>, x: &mut [f64], tol: f64) -> (usize, f64) {
        let System {
            graph,
            nodes,
            d,
            rhs,
        } = sys;
        if let [i] = *nodes {
            x[i] = rhs[i] / d[i];
            assert!(x[i].is_finite());
            return (0, 0.);
        }
        let mut scale = 0_f64;
        let mut min_d = f64::INFINITY;
        let mut positive = true;
        for &i in nodes {
            scale = scale.max(rhs[i].abs());
            min_d = min_d.min(d[i]);
            positive &= rhs[i] >= 0.;
        }
        if scale == 0. {
            for &i in nodes {
                x[i] = 0.;
            }
            return (0, 0.);
        }
        // Normalize per component so even trace species have their own
        // meaningful relative tolerances and squared norms.
        let mut norm = 0.;
        let bound = 1. / min_d;
        for &i in nodes {
            self.b[i] = rhs[i] / scale;
            norm += self.b[i] * self.b[i];
            self.u[i] = (x[i] / scale).clamp(if positive { 0. } else { -bound }, bound);
        }
        let target = tol * tol * norm;
        let mut iter = 0;
        let limit = (nodes.len() * 2 + 16).clamp(128, 10000);
        let mut factored = false;
        loop {
            // Always evaluate the true residual after projection and before
            // accepting. Restart PCG if the recursive residual was optimistic.
            if positive {
                for &i in nodes {
                    self.u[i] = self.u[i].max(0.);
                }
            }
            graph.apply(nodes, d, &self.u, &mut self.ap);
            let mut true2 = 0.;
            for &i in nodes {
                self.r[i] = self.b[i] - self.ap[i];
                true2 += self.r[i] * self.r[i];
            }
            if true2 <= target {
                for &i in nodes {
                    x[i] = self.u[i] * scale;
                    assert!(x[i].is_finite());
                }
                return (iter, (true2 / norm).sqrt());
            }
            if !factored {
                graph.factor(nodes, d, &mut self.inv);
                factored = true;
            }
            let mut rz = graph.precondition(nodes, &self.inv, &self.r, &mut self.z);
            for &i in nodes {
                self.p[i] = self.z[i];
            }
            loop {
                assert!(iter < limit, "diffusion failed to converge after {iter} steps: relative residual {}, requested {tol}", (true2/norm).sqrt());
                graph.apply(nodes, d, &self.p, &mut self.ap);
                let mut energy = 0.;
                for &i in nodes {
                    energy += self.p[i] * self.ap[i];
                }
                assert!(
                    energy > 0. && rz > 0.,
                    "nonpositive or invalid diffusion energy"
                );
                let alpha = rz / energy;
                let mut r2 = 0.;
                for &i in nodes {
                    self.u[i] += alpha * self.p[i];
                    self.r[i] -= alpha * self.ap[i];
                    r2 += self.r[i] * self.r[i];
                }
                iter += 1;
                if r2 <= target {
                    break;
                }
                let next = graph.precondition(nodes, &self.inv, &self.r, &mut self.z);
                let beta = next / rz;
                for &i in nodes {
                    self.p[i] = self.z[i] + beta * self.p[i];
                }
                rz = next;
            }
        }
    }

    // Bound the exact solution of one endpoint system, using the final
    // unscaled floating-point iterate as a trial vector. Form an upper
    // bound on s*(b-Ax) for either s=1 (upper) or s=-1 (lower). Fused
    // multiply-add means one outward step covers the product + sum.
    fn certify(&mut self, sys: System<'_>, x: &mut [f64], upper: bool) {
        let System {
            graph,
            nodes,
            d,
            rhs,
        } = sys;
        if nodes.iter().all(|&i| rhs[i] == 0.) {
            for &i in nodes {
                x[i] = 0.;
            }
            return;
        }
        let s = if upper { 1. } else { -1. };
        for &i in nodes {
            self.r[i] = (-s * d[i]).mul_add(x[i], s * rhs[i]).next_up();
        }
        for &i in nodes {
            let mut ri = self.r[i];
            for &Link { j, g } in graph.row(i) {
                let v = s * (x[j] - x[i]);
                ri = g.mul_add(v.next_up(), ri).next_up();
                self.r[j] = g.mul_add((-v).next_up(), self.r[j]).next_up();
            }
            self.r[i] = ri;
        }
        // A·1=d and A⁻¹ is nonnegative. Thus s*(exact-x) <= shift·1.
        // Intersect with the independent maximum principle bound.
        let mut shift = 0_f64;
        let mut limit = f64::NEG_INFINITY;
        for &i in nodes {
            assert!(!self.r[i].is_nan());
            shift = shift.max((self.r[i] / d[i]).next_up());
            limit = limit.max((s * rhs[i] / d[i]).next_up());
        }
        for &i in nodes {
            let certified = (s * x[i] + shift).next_up().min(limit);
            x[i] = (s * certified).max(0.);
            assert!(x[i].is_finite(), "unrepresentable concentration bound");
        }
    }
}

#[derive(Clone, Debug)]
pub struct Solver {
    n: usize,
    edges: Vec<Edge>,
    graph: Pattern,
    work: Work,
    pub last_relative: f64,
}

impl Solver {
    /// Undirected edges, once per interface. Duplicate entries act in parallel.
    pub fn new(n: usize, mut edges: Vec<Edge>) -> Self {
        for e in &mut edges {
            assert!(e.i < n && e.j < n && e.i != e.j && e.g.is_finite() && e.g >= 0.);
            if e.i > e.j {
                std::mem::swap(&mut e.i, &mut e.j);
            }
        }
        edges.retain(|e| e.g > 0.);
        edges.sort_by_key(|e| (e.i, e.j));
        Self {
            n,
            edges,
            graph: Pattern::default(),
            work: Work::new(n),
            last_relative: 0.,
        }
    }
    pub fn edges(&self) -> &[Edge] {
        &self.edges
    }
    pub fn components(&self) -> usize {
        self.graph.components.len().saturating_sub(1)
    }

    fn check(&self, active: &[bool], diag: &[f64], rhs: &[f64]) {
        assert!(active.len() == self.n && diag.len() == self.n && rhs.len() == self.n);
        for i in 0..self.n {
            if active[i] {
                assert!(diag[i] > 0. && diag[i].is_finite() && rhs[i].is_finite());
            }
        }
    }

    /// Solve diag*x + L(active)*x = rhs, using x as the warm start. The
    /// tolerance bounds the relative Euclidean residual separately in each
    /// component. Returns the maximum iteration count of any component.
    pub fn solve(
        &mut self,
        active: &[bool],
        diag: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        tol: f64,
    ) -> usize {
        self.check(active, diag, rhs);
        assert!(tol > 0. && tol < 1. && x.len() == self.n);
        for i in 0..self.n {
            if active[i] {
                assert!(x[i].is_finite())
            } else {
                x[i] = 0.;
            }
        }
        self.graph.prepare(active, &self.edges);
        self.last_relative = 0.;
        let mut max = 0;
        for c in self.graph.components.windows(2) {
            let sys = System {
                graph: &self.graph,
                nodes: &self.graph.nodes[c[0]..c[1]],
                d: diag,
                rhs,
            };
            let (iters, error) = self.work.solve(sys, x, tol);
            self.last_relative = self.last_relative.max(error);
            max = max.max(iters);
        }
        max
    }

    /// Return one certified side of a single, nonnegative endpoint system.
    /// The caller chooses the supplied diagonal and RHS corner. Set upper
    /// to true for a componentwise upper bound and false for a lower bound.
    pub fn bound(
        &mut self,
        active: &[bool],
        d: &[f64],
        rhs: &[f64],
        x: &mut [f64],
        tol: f64,
        upper: bool,
    ) -> usize {
        assert!(active.iter().zip(rhs).all(|(&on, &b)| !on || b >= 0.));
        let it = self.solve(active, d, rhs, x, tol);
        for c in self.graph.components.windows(2) {
            let sys = System {
                graph: &self.graph,
                nodes: &self.graph.nodes[c[0]..c[1]],
                d,
                rhs,
            };
            self.work.certify(sys, x, upper);
        }
        it
    }

    /// Outward enclosure of A(diag)⁻¹ rhs for fixed conductances. Inputs
    /// are closed [lower, upper] intervals of strictly positive diagonal
    /// and nonnegative RHS values. lo/hi are warm starts and outputs.
    /// Returns the maximum iteration count over components and endpoints.
    /// The correction uses the residual of the actual returned iterates,
    /// independently of the chosen iterative tolerance.
    pub fn enclose(
        &mut self,
        active: &[bool],
        diag: [&[f64]; 2],
        rhs: [&[f64]; 2],
        lo: &mut [f64],
        hi: &mut [f64],
        tol: f64,
    ) -> usize {
        let [dmin, dmax] = diag;
        let [bmin, bmax] = rhs;
        self.check(active, dmin, bmin);
        self.check(active, dmax, bmax);
        for i in 0..self.n {
            if active[i] {
                assert!(dmin[i] <= dmax[i] && 0. <= bmin[i] && bmin[i] <= bmax[i]);
            }
        }
        // Increasing absorption lowers concentration for nonnegative loads.
        let low_it = self.bound(active, dmax, bmin, lo, tol, false);
        let low_relative = self.last_relative;
        let high_it = self.bound(active, dmin, bmax, hi, tol, true);
        self.last_relative = self.last_relative.max(low_relative);
        low_it.max(high_it)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Probe {
    pub mean: f64,
    pub stderr: f64,
    /// Normal approximation, based on the empirical sample variance.
    pub ci95: [f64; 2],
    /// Hoeffding's fixed-sample interval using the reachable payoff range.
    pub bounded95: [f64; 2],
    /// Average number of visited nodes, including the terminal node.
    pub steps: f64,
}

fn mix(mut x: u64) -> u64 {
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    x ^ (x >> 31)
}

impl Solver {
    /// Independent random-walk estimate of one component of A⁻¹rhs.
    /// Rebuilds a bidirectional adjacency from the undirected input, independent
    /// of the active graph cache, preconditioner and current Euler solution.
    pub fn probe(
        &self,
        active: &[bool],
        diag: &[f64],
        rhs: &[f64],
        node: usize,
        walks: usize,
        seed: u64,
    ) -> Probe {
        self.check(active, diag, rhs);
        assert!(node < self.n && active[node] && walks >= 2);
        let mut nbr = vec![Vec::new(); self.n];
        for &Edge { i, j, g } in &self.edges {
            if active[i] && active[j] {
                nbr[i].push((j, g));
                nbr[j].push((i, g));
            }
        }
        // Convert into cumulative weights only on the reachable component.
        let mut total = vec![0.; self.n];
        total[node] = diag[node];
        let mut lo = f64::INFINITY;
        let mut hi = f64::NEG_INFINITY;
        let mut stack = vec![node];
        while let Some(i) = stack.pop() {
            let value = rhs[i] / diag[i];
            assert!(value.is_finite());
            lo = lo.min(value);
            hi = hi.max(value);
            for (j, boundary) in &mut nbr[i] {
                total[i] += *boundary;
                *boundary = total[i];
                if total[*j] == 0. {
                    total[*j] = diag[*j];
                    stack.push(*j);
                }
            }
        }
        let mut mean = 0.;
        let mut s = 0.;
        let mut steps = 0_u64;
        for path in 1..=walks {
            let mut i = node;
            let mut key = mix(seed ^ mix(path as u64));
            let mut visits = 0;
            loop {
                key = key.wrapping_add(0x9e37_79b9_7f4a_7c15);
                let u = ((mix(key) >> 12) as f64 + 0.5) * (1. / 4503599627370496.);
                let draw = u * total[i];
                visits += 1;
                assert!(
                    visits <= 10_000_000,
                    "excessive path length, no truncated estimate"
                );
                if draw < diag[i] || nbr[i].is_empty() {
                    let value = rhs[i] / diag[i];
                    let delta = value - mean;
                    mean += delta / path as f64;
                    s += delta * (value - mean);
                    break;
                }
                let list = &nbr[i];
                // A final multiplication can round up to the last boundary.
                let k = list.partition_point(|&(_, w)| w < draw);
                i = list[k].0;
            }
            steps += visits;
        }
        let n = walks as f64;
        let stderr = (s / (n * (n - 1.))).sqrt();
        let ci = |d: f64| [(mean - d).max(lo), (mean + d).min(hi)];
        Probe {
            mean,
            stderr,
            ci95: ci(1.959963984540054 * stderr),
            bounded95: ci((hi - lo) * (40f64.ln() / (2. * n)).sqrt()),
            steps: steps as f64 / n,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::time::Instant;

    // Full directed nodal balances, solved by dense elimination for the
    // reference. Inactive rows are identities and never receive a flux.
    fn reference(edges: &[Edge], active: &[bool], d: &[f64], b: &[f64]) -> Vec<f64> {
        let n = active.len();
        let mut a = vec![vec![0.; n + 1]; n];
        for (i, row) in a.iter_mut().enumerate() {
            if !active[i] {
                row[i] = 1.;
                continue;
            }
            row[i] = d[i];
            row[n] = b[i];
            for edge in edges {
                let j = if edge.i == i {
                    edge.j
                } else if edge.j == i {
                    edge.i
                } else {
                    continue;
                };
                if active[j] {
                    row[i] += edge.g;
                    row[j] -= edge.g;
                }
            }
        }
        for i in 0..n {
            let (prev, rest) = a.split_at_mut(i + 1);
            let pivot = &prev[i];
            for row in rest {
                let w = row[i] / pivot[i];
                for k in i..=n {
                    row[k] -= w * pivot[k];
                }
            }
        }
        let mut x = vec![0.; n];
        for i in (0..n).rev() {
            x[i] = (a[i][n] - (i + 1..n).map(|j| x[j] * a[i][j]).sum::<f64>()) / a[i][i];
        }
        x
    }

    fn cartesian(nx: usize, ny: usize, nz: usize, g: f64) -> Vec<Edge> {
        let mut edges = vec![];
        for i in 0..nx * ny * nz {
            if i % nx > 0 {
                edges.push(Edge::new(i, i - 1, g))
            }
            if !(i / nx).is_multiple_of(ny) {
                edges.push(Edge::new(i, i - nx, g))
            }
            if i >= nx * ny {
                edges.push(Edge::new(i, i - nx * ny, g))
            }
        }
        edges
    }

    #[test]
    fn irregular_network_against_dense_and_flux_budget() {
        let n = 47;
        let mut edges = vec![];
        for i in 1..n {
            for j in 0..i {
                let q = mix((i * n + j) as u64);
                if q.is_multiple_of(5) || i == j + 1 {
                    edges.push(Edge::new(j, i, 10f64.powf((q % 400) as f64 / 100. - 2.)));
                }
            }
        }
        edges.push(Edge::new(4, 3, 1.));
        edges.push(Edge::new(3, 4, 2.));
        edges.push(Edge::new(1, 17, 0.));
        let mut solver = Solver::new(n, edges.clone());
        let mut x = vec![0.; n];
        let mut peak = 0_f64;
        let mut residual = 0_f64;
        let mut budget = 0_f64;
        for t in 0..50 {
            let active: Vec<_> = (0..n)
                .map(|j| mix((t * n + j) as u64) % 100 >= t as u64)
                .collect();
            let d: Vec<_> = (0..n).map(|i| 0.15 + (i + t) as f64 / 47.).collect();
            let b: Vec<_> = (0..n)
                .map(|i| {
                    if (i + t) % 9 == 0 {
                        2.
                    } else if t % 4 == 0 {
                        -0.1
                    } else {
                        0.
                    }
                })
                .collect();
            let y = reference(&edges, &active, &d, &b);
            solver.solve(&active, &d, &b, &mut x, 1e-11);
            let mut r: Vec<_> = (0..n)
                .map(|i| if active[i] { x[i] * d[i] - b[i] } else { 0. })
                .collect();
            budget = budget.max(r.iter().sum::<f64>().abs());
            for e in &edges {
                if active[e.i] && active[e.j] {
                    let f = e.g * (x[e.i] - x[e.j]);
                    r[e.i] += f;
                    r[e.j] -= f;
                }
            }
            let numerator = r.iter().map(|v| v * v).sum::<f64>();
            let denominator = (0..n)
                .filter(|&i| active[i])
                .map(|i| b[i] * b[i])
                .sum::<f64>();
            if denominator > 0. {
                residual = residual.max((numerator / denominator).sqrt());
            }
            for (&a, &z) in x.iter().zip(&y) {
                peak = peak.max((a - z).abs());
            }
        }
        eprintln!("50 dense graphs max err {peak:e}, max true residual ratio {residual:e}, max balance {budget:e}");
        assert!(peak < 1e-10 && residual < 1.01e-11 && budget < 1e-10);
    }

    #[test]
    fn enclosures_include_every_exact_rational_corner() {
        // Cramer's rule with small integer coefficients. Each assertion
        // compares the exact sign of f64_endpoint * det - numerator by FMA.
        fn det(m: [[i64; 3]; 3]) -> i64 {
            let [[a, b, c], [d, e, f], [g, h, i]] = m;
            a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
        }
        let edges = vec![
            Edge::new(0, 2, 8.),
            Edge::new(0, 1, 3.),
            Edge::new(2, 1, 5.),
        ];
        let mut solver = Solver::new(3, edges);
        let mut count = 0;
        let mut missed_by_uncorrected = 0;
        for seed in 0..48 {
            let pick = |i| (mix(991 * seed + i) % 12) as f64;
            let d0 = std::array::from_fn::<_, 3, _>(|i| 1. + pick(i as u64));
            let d1 = std::array::from_fn::<_, 3, _>(|i| d0[i] + pick(5 + i as u64));
            let b0 = std::array::from_fn::<_, 3, _>(|i| pick(12 + i as u64));
            let b1 = std::array::from_fn::<_, 3, _>(|i| b0[i] + pick(20 + i as u64));
            let mut lo = [0.; 3];
            let mut hi = [1.; 3];
            let tol = if seed % 2 == 0 { 0.22 } else { 1e-12 };
            let mut raw_lo = lo;
            let mut raw_hi = hi;
            solver.solve(&[true; 3], &d1, &b0, &mut raw_lo, tol);
            solver.solve(&[true; 3], &d0, &b1, &mut raw_hi, tol);
            solver.enclose(&[true; 3], [&d0, &d1], [&b0, &b1], &mut lo, &mut hi, tol);
            for corner in 0..64 {
                let mut m = [[11, -3, -8], [-3, 8, -5], [-8, -5, 13]];
                let mut b = [0; 3];
                for i in 0..3 {
                    m[i][i] += [d0, d1][(corner >> i) & 1][i] as i64;
                    b[i] = [b0, b1][(corner >> (i + 3)) & 1][i] as i64;
                }
                let den = det(m) as f64;
                assert!(den > 0.);
                for i in 0..3 {
                    let mut a = m;
                    for k in 0..3 {
                        a[k][i] = b[k];
                    }
                    let num = det(a) as f64;
                    if raw_lo[i].mul_add(den, -num) > 0. || raw_hi[i].mul_add(den, -num) < 0. {
                        missed_by_uncorrected += 1;
                    }
                    assert!(lo[i] >= 0. && lo[i].mul_add(den, -num) <= 0.);
                    assert!(hi[i].mul_add(den, -num) >= 0.);
                    count += 1;
                }
            }
        }
        eprintln!("{count} exact corner checks, uncorrected misses {missed_by_uncorrected}");
        assert!(missed_by_uncorrected > 0);
    }

    #[test]
    fn point_intervals_keep_trace_species_separate() {
        let mut solver = Solver::new(10, cartesian(10, 1, 1, 3.));
        let active = [
            true, true, false, true, true, true, false, true, false, true,
        ];
        let d = [3.; 10];
        let mut b = [1e20, 0., 0., 1e-200, 0., 0., 0., 0., 0., 1.];
        let mut lo = [0.; 10];
        let mut hi = [0.; 10];
        solver.enclose(&active, [&d, &d], [&b, &b], &mut lo, &mut hi, 1e-10);
        for i in [2, 6, 7, 8] {
            assert_eq!((lo[i], hi[i]), (0., 0.));
        }
        assert!(lo[9].mul_add(3., -1.) < 0. && hi[9].mul_add(3., -1.) > 0.);
        let expected = [5., 2., 1.];
        for i in 3..6 {
            // The three active concentrations are (5,2,1) * b[3]/24.
            let value = expected[i - 3] * b[3] / 24.;
            assert!(lo[i] <= value && hi[i] >= value);
            assert!(hi[i] - lo[i] < value * 1e-11);
        }
        b[0] = 0.;
        let mut l = [0.; 10];
        let mut h = [0.; 10];
        solver.enclose(&active, [&d, &d], [&b, &b], &mut l, &mut h, 1e-10);
        assert_eq!((&lo[2..], &hi[2..]), (&l[2..], &h[2..]));
    }

    #[test]
    fn isolation_persists_across_closure_reopening_and_scale() {
        let n = 11 * 3 * 3;
        let mut solver = Solver::new(n, cartesian(11, 3, 3, 13.));
        let mut x = vec![0.; n];
        let mut active = vec![true; n];
        let mut b = vec![0.; n];
        b[0] = 1.;
        let d = vec![1.; n];
        solver.solve(&active, &d, &b, &mut x, 1e-11);
        assert!(x[n - 1] > 0. && solver.components() == 1);
        for (i, flag) in active.iter_mut().enumerate() {
            *flag = i % 11 != 4;
        }
        let initial = x.clone();
        solver.solve(&active, &d, &b, &mut x, 1e-11);
        assert_eq!(solver.components(), 2);
        for (i, &value) in x.iter().enumerate() {
            if i % 11 >= 4 {
                assert_eq!(value, 0.)
            }
        }
        b[n - 1] = 1e-200;
        x.clone_from(&initial);
        solver.solve(&active, &d, &b, &mut x, 1e-11);
        assert!(
            (x.iter()
                .enumerate()
                .filter(|(i, _)| i % 11 > 4)
                .map(|(_, v)| *v / 1e-200)
                .sum::<f64>()
                - 1.)
                .abs()
                < 1e-9
        );
        let sealed = x.clone();
        x.clone_from(&initial);
        b[0] = 1e12;
        active[11] = false;
        solver.solve(&active, &d, &b, &mut x, 1e-11);
        for i in 0..n {
            if i % 11 > 4 {
                assert_eq!(x[i].to_bits(), sealed[i].to_bits());
            }
        }
        active.fill(true);
        solver.solve(&active, &d, &b, &mut x, 1e-11);
        assert!(x[n - 1] > 1e6 && solver.components() == 1);
        assert_eq!(solver.solve(&active, &d, &b, &mut x, 1e-11), 0);
    }

    #[test]
    fn isolated_empty_and_constant_components() {
        let mut solver = Solver::new(3, vec![]);
        let mut x = [0., f64::NAN, 0.];
        solver.solve(
            &[true, false, true],
            &[2., 0., 3.],
            &[1., 0., 6.],
            &mut x,
            1e-13,
        );
        assert_eq!(x, [0.5, 0., 2.]);
        assert_eq!(solver.components(), 2);
        solver.solve(&[false; 3], &[0.; 3], &[0.; 3], &mut x, 1e-10);
        assert_eq!(x, [0.; 3]);
        assert_eq!(solver.components(), 0);
        let mut solver = Solver::new(0, vec![]);
        assert_eq!(solver.solve(&[], &[], &[], &mut [], 1e-10), 0);
        let mut solver = Solver::new(3, cartesian(3, 1, 1, 100.));
        solver.solve(&[true; 3], &[1.; 3], &[2.; 3], &mut x, 1e-12);
        for v in x {
            assert!((v - 2.).abs() < 1e-13);
        }
    }

    #[test]
    fn reflecting_cosine_3d_diffusion_and_implicit_decay() {
        let mut error = vec![];
        for n in [6usize, 12, 24] {
            let h = 1. / n as f64;
            let dt = 0.04;
            let k = 0.3;
            let count = n * n * n;
            let mut solver = Solver::new(count, cartesian(n, n, n, h));
            let mode = |i: usize| (std::f64::consts::PI * (i as f64 + 0.5) * h).cos();
            let phi: Vec<_> = (0..count)
                .map(|i| mode(i % n) * mode(i / n % n) * mode(i / n / n))
                .collect();
            let vol = h * h * h;
            let b: Vec<_> = phi.iter().map(|v| vol / dt * (1. + v)).collect();
            let d = vec![vol * (1. / dt + k); count];
            let mut x = vec![0.; count];
            solver.solve(&vec![true; count], &d, &b, &mut x, 1e-11);
            let pi = std::f64::consts::PI;
            let continuum = 3. * pi * pi;
            let discrete = 12. * (pi * h / 2.).sin().powi(2) / (h * h);
            let err = |lambda: f64| {
                phi.iter()
                    .zip(&x)
                    .map(|(&p, &v)| (v - (1. / (1. + dt * k) + p / (1. + dt * (k + lambda)))).abs())
                    .fold(0., f64::max)
            };
            eprintln!(
                "n={n} discrete={:e} continuum={:e}",
                err(discrete),
                err(continuum)
            );
            assert!(err(discrete) < 1e-9);
            error.push(err(continuum));
        }
        assert!(error[0] / error[1] > 3.5 && error[1] / error[2] > 3.5);
    }

    #[test]
    fn random_walk_diffusion_on_a_cut_slab() {
        let n = 9 * 4 * 4;
        let mut solver = Solver::new(n, cartesian(9, 4, 4, 1.25));
        let mut active = vec![true; n];
        let mut d = vec![1.; n];
        let mut b = vec![0.; n];
        for i in 0..n {
            if i % 9 == 0 {
                b[i] = 3.;
                d[i] += 3.;
            }
            if i % 9 == 8 {
                d[i] += 0.5;
            }
            if i % 9 == 5 && i != 14 {
                active[i] = false;
            }
        }
        let mut x = vec![0.; n];
        solver.solve(&active, &d, &b, &mut x, 1e-12);
        let mut max = 0_f64;
        for i in [0, 11, 14, 15] {
            let p = solver.probe(&active, &d, &b, i, 65536, 104734 + i as u64);
            let z = (x[i] - p.mean).abs() / p.stderr;
            max = max.max(z);
            assert!(p.bounded95[0] <= x[i] && x[i] <= p.bounded95[1] && z < 4.5);
            eprintln!(
                "walk node {i} deterministic {:.6} mean {:.6} SE {:.6} |z| {:.3}",
                x[i], p.mean, p.stderr, z
            );
        }
        eprintln!("walk maximum |z| = {max:.3}");
        active[14] = false;
        let p = solver.probe(&active, &d, &b, 15, 100, 0);
        assert_eq!(p.bounded95, [0., 0.]);
    }

    #[test]
    #[ignore = "release timing of repeated changing masks"]
    fn moving_front_timing() {
        for (nx, ny, nz) in [(20, 16, 12), (50, 32, 30)] {
            let n = nx * ny * nz;
            let mut solver = Solver::new(n, cartesian(nx, ny, nz, 10.));
            let mut active = vec![true; n];
            let d = vec![4.; n];
            let mut b = vec![0.; n];
            let mut x = vec![0.; n];
            let time = Instant::now();
            let mut iters = 0;
            for step in 0..32 {
                for i in (0..n).step_by(nx) {
                    b[i] = 1. + step as f64 / 100.;
                }
                active[(step * 313 + 19) % n] = false;
                iters += solver.solve(&active, &d, &b, &mut x, 1e-10);
            }
            eprintln!(
                "n={n}, mean iterations={}, ms/step={}",
                iters as f64 / 32.,
                time.elapsed().as_secs_f64() * 1000. / 32.
            );
        }
    }

    #[test]
    fn compact_island_survives_upstream_changes_bitwise() {
        let n = 13 * 7 * 5;
        let mut full = Solver::new(n, cartesian(13, 7, 5, 2.5));
        let island: Vec<_> = (0..n).filter(|j| j % 13 >= 6).collect();
        let mut id = vec![None; n];
        for (k, &j) in island.iter().enumerate() {
            id[j] = Some(k);
        }
        let local_edges = full
            .edges()
            .iter()
            .filter_map(|&Edge { i, j, g }| Some(Edge::new(id[i]?, id[j]?, g)))
            .collect();
        let mut compact = Solver::new(island.len(), local_edges);
        let copy = |v: &[f64]| island.iter().map(|&j| v[j]).collect::<Vec<_>>();
        let mut active = vec![true; n];
        let mut x: Vec<_> = (0..n).map(|i| 0.2 + i as f64 / n as f64).collect();
        let mut y = copy(&x);
        for t in 0..50 {
            let mut d = vec![0.; n];
            let mut b = vec![0.; n];
            for i in 0..n {
                // The disconnected upstream half has an independent mask and
                // forcing while both sides of the cut change on each step.
                active[i] &= i % 13 != 5 && !(mix((i + t * n) as u64)).is_multiple_of(220);
                let reaction = 0.3 * ((i + 3 * t) % 5) as f64;
                d[i] = 1. + reaction;
                b[i] = x[i] + if i % 13 == 0 { 1e6 } else { 0. };
            }
            let a: Vec<_> = island.iter().map(|&j| active[j]).collect();
            full.solve(&active, &d, &b, &mut x, 1e-11);
            compact.solve(&a, &copy(&d), &copy(&b), &mut y, 1e-11);
            for (&i, &z) in island.iter().zip(&y) {
                assert_eq!(x[i].to_bits(), z.to_bits());
            }
        }
    }

    #[test]
    fn voronoi_linear_field_three_axes() {
        let dims = [13, 9, 7];
        let field = |p: [f64; 3]| 1. + 0.03 * p[0] + 0.07 * p[1] - 0.09 * p[2];
        for seed in [125, 312, 739] {
            let cells = crate::cells::build(dims, 1., 0.37, seed);
            let n = cells.len();
            let mut edges = vec![];
            let mut d = vec![0.; n];
            let mut b = vec![0.; n];
            let mut x = vec![0.; n];
            for (i, c) in cells.iter().enumerate() {
                d[i] = c.volume;
                b[i] = c.volume * field(c.p);
                for f in &c.faces {
                    if let Some(j) = f.other {
                        if i < j {
                            let dist =
                                c.p.iter()
                                    .zip(cells[j].p)
                                    .map(|(&v, w)| (v - w) * (v - w))
                                    .sum::<f64>()
                                    .sqrt();
                            edges.push(Edge::new(i, j, f.area / dist));
                        }
                    } else {
                        // Evaluate linear boundary data at the normal
                        // projection of each Voronoi generator.
                        let axis = (0..3)
                            .find(|&k| {
                                f.vertices
                                    .iter()
                                    .all(|p| (p[k] - f.vertices[0][k]).abs() < 1e-12)
                            })
                            .unwrap();
                        let mut q = c.p;
                        q[axis] = f.vertices[0][axis];
                        let g = f.area / (q[axis] - c.p[axis]).abs();
                        d[i] += g;
                        b[i] += field(q) * g;
                    }
                }
            }
            let mut solver = Solver::new(n, edges);
            let it = solver.solve(&vec![true; n], &d, &b, &mut x, 1e-12);
            let max = x
                .iter()
                .zip(&cells)
                .map(|(&v, c)| (v - field(c.p)).abs())
                .fold(0., f64::max);
            eprintln!("Voronoi seed={seed} n={n} iterations={it} max error {max:e}");
            assert!(max < 1e-9);
        }
    }
}
