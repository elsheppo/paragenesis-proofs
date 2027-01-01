// Only runs in the isolated study. One history at a time, even when each numerical
// operation uses Rayon. The mask changes at an episode boundary, never inside a solve.
use std::sync::Mutex;
static PROGRAM: Mutex<Vec<Vec<usize>>> = Mutex::new(Vec::new());
static FRAMES: Mutex<Vec<Vec<f32>>> = Mutex::new(Vec::new());
static COLD: AtomicU32 = AtomicU32::new(0);
fn before_start(phi: &[f32], _: &[bool], d: [usize; 3]) {
    FRAMES.lock().unwrap().clear();
    record(0, phi, d)
}
fn record(t: usize, phi: &[f32], d: [usize; 3]) {
    let mut frames = FRAMES.lock().unwrap();
    assert_eq!(frames.len(), t);
    assert_eq!(phi.len(), d.iter().product::<usize>());
    frames.push(phi.to_vec());
}
fn before_pulse(t: usize, phi: &[f32], feeder: &[bool], dims: [usize; 3], conc: &[AtomicU32]) {
    if t > 0 && COLD.load(Ordering::Relaxed) > 0 {
        for (i, x) in conc.iter().enumerate() {
            let c: f32 = if feeder[i] {
                1.
            } else if phi[i] < 0. {
                0.55
            } else {
                0.
            };
            x.store(c.to_bits(), Ordering::Relaxed);
        }
    }
    let plans = PROGRAM.lock().unwrap();
    let keys = &plans[t];
    let mut mask = vec![false; dims[0] * (dims[1] / W) * (dims[2] / W)];
    for &key in keys {
        assert!(key % 60 >= 2 && key % 60 <= 58 && !mask[key * SCALE]);
        mask[key * SCALE] = true;
    }
    *MASK.lock().unwrap() = mask;
    PATCH.store(
        if keys.is_empty() { 0 } else { u32::MAX },
        Ordering::Relaxed,
    );
}
fn target_vol(phi: &[f32], d: [usize; 3]) -> f64 {
    let subset: Vec<_> = phi
        .iter()
        .enumerate()
        .filter(|(i, _)| roi(*i, d))
        .map(|(_, x)| *x)
        .collect();
    count_solid_volume(&subset, H)
}
fn main() {
    let arg: Vec<String> = std::env::args().collect();
    let seed = arg[1].parse::<u32>().unwrap();
    let target = arg[2].parse::<u32>().unwrap();
    assert!(target < 4);
    QUADRANT.store(target, Ordering::Relaxed);
    let cold = arg[3].parse::<u32>().unwrap();
    COLD.store(cold, Ordering::Relaxed);
    let original: Vec<usize> = arg[4].split(',').map(|s| s.parse().unwrap()).collect();
    assert_eq!(original.len(), 16);
    for code in &arg[5..] {
        let start = std::time::Instant::now();
        let plans: Vec<Vec<usize>> = code
            .chars()
            .map(|t| match t {
                '0' => vec![],
                '1' => original.clone(),
                _ => panic!(),
            })
            .collect();
        *PROGRAM.lock().unwrap() = plans;
        let schedule = vec![
            MorphEpisode {
                reaction_length_mm: LK,
                capillary_length_mm: 0.22,
                deposited_volume_mm3: DOSE,
                steps: 8,
                regime_tag: 0
            };
            code.len()
        ];
        let half = Vec3::new(9., 10.8, 3.6);
        let g = MorphogenesisField::evolve(half, H, seed, &schedule);
        let d = g.dims;
        assert_eq!(d, [60 * SCALE, 72 * SCALE, 24 * SCALE]);
        if code.chars().all(|t| t == '0') && cold == 0 {
            let baseline =
                paragenesis::morphogenesis::MorphogenesisField::evolve(half, H, seed, &schedule);
            assert_eq!(baseline.phi, g.phi, "unedited chain");
        }
        let frames = FRAMES.lock().unwrap();
        assert_eq!(frames.len(), code.len() + 1);
        assert_eq!(&g.phi, frames.last().unwrap());
        // Save only the occupancy for diagnostic cuts. All statistics use the full precision fields.
        if let Some(dir) = std::env::var_os("PORE_FRAMES") {
            let out =
                std::path::PathBuf::from(dir).join(format!("{seed}-{code}-x{SCALE}-c{cold}.u8"));
            let mut occupancy = Vec::with_capacity(frames.len() * g.phi.len());
            for phi in frames.iter() {
                for &v in phi {
                    let r = (v / (1.2 * H)).clamp(-1., 1.) as f64;
                    let p =
                        0.5 * (1. + r + (std::f64::consts::PI * r).sin() / std::f64::consts::PI);
                    occupancy.push((255. * p).round() as u8);
                }
            }
            std::fs::write(out, occupancy).unwrap();
        }
        let mut old = target_vol(&frames[0], d);
        let mut total = count_solid_volume(&frames[0], H);
        let initial = total;
        for (t, phi) in frames.iter().enumerate().skip(1) {
            let region = target_vol(phi, d);
            let new = count_solid_volume(phi, H);
            println!(
                "{seed},{target},{H},{cold},{code},{t},{:.10},{:.10},{:.10}",
                region - old,
                new - total,
                new - initial
            );
            old = region;
            total = new;
        }
        eprintln!(
            "seed {seed} h{H} cold{cold} {code} {}ms",
            start.elapsed().as_millis()
        );
    }
}
