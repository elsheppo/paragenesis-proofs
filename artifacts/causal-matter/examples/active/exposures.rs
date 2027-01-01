use causal_matter::mineral::{Pulse, Water, PATCHES};
use serde::Deserialize;
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Job {
    pub side: usize,
    pub seed: u64,
    pulses: Vec<Feed>,
}
type Contact = [f64; 3];
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Feed {
    duration: f64,
    uniform: Option<Contact>,
    baths: Option<Box<[Option<Contact>; PATCHES]>>,
}
impl Job {
    pub fn program(&self) -> Result<Vec<Pulse>, String> {
        if !(4..=256).contains(&self.side) || !self.side.is_multiple_of(2) {
            return Err("side must be even and in 4..=256".into());
        }
        if !(1..=1024).contains(&self.pulses.len()) {
            return Err("expected 1..=1024 exposures".into());
        }
        self.pulses
            .iter()
            .enumerate()
            .map(|(i, p)| {
                if !(p.duration > 0. && p.duration <= 1.) {
                    return Err(format!("pulse {i} needs a duration in (0,1]"));
                }
                let contacts = match (&p.uniform, &p.baths) {
                    (Some(t), None) => [Some(*t); PATCHES],
                    (None, Some(b)) => **b,
                    _ => return Err(format!("pulse {i} needs either uniform or 24 baths")),
                };
                if !contacts
                    .iter()
                    .flatten()
                    .flatten()
                    .all(|x| (0.0..=1.).contains(x))
                {
                    return Err(format!("pulse {i} has a value outside [0,1]"));
                }
                Ok(Pulse {
                    duration: p.duration,
                    baths: contacts.map(|v| v.map(|[a, b, t]| Water { a, b, t })),
                })
            })
            .collect()
    }
}
