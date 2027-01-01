use causal_matter::transport::slit;
#[test]
fn strong_walls_are_passive() {
    for (ell, m) in [(0.1, 8), (0.01, 64)] {
        let x = slit(30., 15., ell, m);
        let fine = slit(30., 15., ell, 16384);
        assert!(
            x.a > 0. && (x.a / fine.a - 1.).abs() < 1e-6,
            "{x:?} vs {fine:?}"
        );
    }
}
