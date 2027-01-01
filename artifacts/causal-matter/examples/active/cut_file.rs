//! Byte-stable, checksummed storage for the optional cut index.
//! The hash detects damage. It does not authenticate the source of the file.
use super::{exposures::Job, policy::Mode, Table, Tape, Window, L};
use sha2::{Digest, Sha256};
use std::fs::{self, File};
use std::io::Write;

const MAGIC: &[u8; 8] = b"CM-CUT01";
const SLABS: &[u8; 8] = b"CM-SLB01";
const DATA: usize = 8 + 32 + 16;
const HASH: usize = 32;
const ENTRY: usize = 8 * (5 + 2 * L);

fn table(out: &mut Vec<u8>, t: &Table) {
    for &x in t.0.iter().chain(&t.1) {
        out.extend_from_slice(&x.to_le_bytes())
    }
}
fn encode(t: &Tape, job: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(if t.inverse.1.is_empty() { MAGIC } else { SLABS });
    out.extend_from_slice(&Sha256::digest(job));
    for x in [t.n, t.windows.len()] {
        out.extend_from_slice(&(x as u64).to_le_bytes());
    }
    if !t.windows.is_empty() {
        table(&mut out, &t.first);
        table(&mut out, &t.inverse);
        for w in &t.windows {
            for x in [w.pulse, w.start, w.end] {
                out.extend_from_slice(&(x as u64).to_le_bytes());
            }
            for x in [w.radius, w.gain] {
                out.extend_from_slice(&x.to_le_bytes());
            }
            table(&mut out, &w.last);
            table(&mut out, &w.bend);
        }
    }
    out.extend_from_slice(&Sha256::digest(&out));
    assert_eq!(out.len(), t.bytes().max(16) + 8 + 2 * HASH);
    out
}
struct Reader<'a>(&'a [u8]);
impl Reader<'_> {
    fn word(&mut self) -> [u8; 8] {
        let (h, t) = self.0.split_at(8);
        self.0 = t;
        h.try_into().unwrap()
    }
    fn size(&mut self) -> usize {
        u64::from_le_bytes(self.word()) as usize
    }
    fn number(&mut self) -> Result<f64, String> {
        let x = f64::from_le_bytes(self.word());
        if x.is_finite() {
            Ok(x)
        } else {
            Err("nonfinite coefficient".into())
        }
    }
    fn table(&mut self, d: usize) -> Result<Table, String> {
        let mut q = Table::zero();
        q.1 = vec![0.; d];
        for x in q.0.iter_mut().chain(&mut q.1) {
            *x = self.number()?;
        }
        Ok(q)
    }
}

fn decode(data: &[u8]) -> Result<Tape, String> {
    if data.len() < DATA + HASH || (&data[..8] != MAGIC && &data[..8] != SLABS) {
        return Err("missing or unrecognized header".into());
    }
    let (body, tag) = data.split_at(data.len() - HASH);
    if &Sha256::digest(body)[..] != tag {
        return Err("checksum mismatch".into());
    }
    let mut reader = Reader(&body[40..]);
    let n = reader.size();
    let windows = reader.size();
    if !(8..=256).contains(&n) || !n.is_multiple_of(2) {
        return Err("mesh out of range".into());
    }
    let mut tape = Tape::new(n);
    let d = if &body[..8] == SLABS {
        super::layers::width(n)
    } else {
        0
    };
    if windows == 0 && reader.0.is_empty() {
        return Ok(tape);
    }
    if windows == 0
        || windows
            .checked_mul(ENTRY + 16 * d)
            .and_then(|x| x.checked_add(16 * (L + d)))
            != Some(reader.0.len())
    {
        return Err("inconsistent record length".into());
    }
    tape.first = reader.table(d)?;
    tape.inverse = reader.table(d)?;
    if d > 0 {
        for a in 0..3 {
            for x in 0..n {
                let q = tape.inverse.slab(n, a, x, x + 1) / (n * n) as f64;
                if !(0.0005 - 1e-10..=0.5 + 1e-10).contains(&q) {
                    return Err("invalid layer weight".into());
                }
            }
        }
    }
    for j in 0..L {
        let lo = super::coord(j, super::B);
        let hi = lo.map(|c| c + 1);
        let q = tape.inverse.sum(lo, hi) / super::volume(n, lo, hi) as f64;
        if !(0.0005 - 1e-10..=0.5 + 1e-10).contains(&q) {
            return Err("invalid inverse weight".into());
        }
    }
    for _ in 0..windows {
        let (pulse, start, end) = (reader.size(), reader.size(), reader.size());
        let (radius, gain) = (reader.number()?, reader.number()?);
        if pulse >= 1024
            || end <= start
            || end > 10 * n * n + 256
            || !(0.0..0.0022).contains(&radius)
            || gain < 0.
        {
            return Err("invalid window".into());
        }
        if let Some(p) = tape.windows.last() {
            if !((pulse == p.pulse && p.end == start) || (pulse == p.pulse + 1 && start == 0)) {
                return Err("invalid sequence".into());
            }
        }
        tape.windows.push(Window {
            pulse,
            start,
            end,
            radius,
            gain,
            last: reader.table(d)?,
            bend: reader.table(d)?,
        });
    }
    Ok(tape)
}

pub(super) fn command(mode: &str, paths: Vec<String>) -> Result<(), String> {
    match (mode, paths.as_slice()) {
        ("--record" | "--record-slabs", [source, target]) => {
            let bytes = fs::read(source).map_err(|e| e.to_string())?;
            let job: Job = serde_json::from_slice(&bytes).map_err(|e| e.to_string())?;
            let ps = job.program()?;
            if job.side < 8 {
                return Err("the cut index requires at least 8 cells per axis".into());
            }
            let mut tape = Tape::new(job.side);
            if mode == "--record-slabs" {
                tape.enable();
            }
            let result = super::policy::run(job.side, job.seed, &ps, Mode::Protected, &mut tape);
            tape.finish(result.failed);
            let mut summary = super::output::report(job.side, &result)?;
            let (times, eligible, worst) = tape.report();
            if result.skipped != times || result.rows.len() != ps.len() {
                return Err("incomplete history".into());
            }
            let index = encode(&tape, &bytes);
            let audit = tape.total_price();
            summary["cuts"] = serde_json::json!({
                "source_sha256":format!("{:x}",Sha256::digest(&bytes)),
                "archive_bytes":index.len(),"payload_bytes":tape.bytes(),
                "index_charge":audit,"charged_with_index":result.charge(job.side)+audit,
                "steps":times,"all_boxes_within_01":eligible,"worst_tile_bound":worst,
                "windows":tape.windows.len()
            });
            if mode == "--record-slabs" {
                let (covered, radius, _) = tape.layers_report();
                summary["cuts"]["all_slabs_within_01"] = covered.into();
                summary["cuts"]["worst_layer_bound"] = radius.into();
            }
            let mut f = File::create_new(target).map_err(|e| e.to_string())?;
            f.write_all(&index).map_err(|e| e.to_string())?;
            println!("{summary}");
            Ok(())
        }
        ("--read", [target]) => {
            let bytes = fs::read(target).map_err(|e| e.to_string())?;
            let tape = decode(&bytes)?;
            eprintln!(
                "Source SHA-256 {}",
                bytes[8..40]
                    .iter()
                    .map(|b| format!("{b:02x}"))
                    .collect::<String>()
            );
            super::serve(&tape);
            Ok(())
        }
        _ => Err("expected --record input.json new.bin or --read file.bin".into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn no_stale_trajectory() {
        let mut t = Tape::new(16);
        let b = encode(&t, b"test");
        assert!(decode(&b).unwrap().windows.is_empty());
        t.record(
            0,
            6,
            20,
            0.00002,
            0.15,
            (0..4096).map(|i| (0., i as f64 / 20000., 0.01, 0.3)),
        );
        let b = encode(&t, b"another");
        let a = decode(&b).unwrap();
        for j in 7..=26 {
            assert_eq!(
                t.ask(0, j, [1, 1, 3], [2, 7, 8]),
                a.ask(0, j, [1, 1, 3], [2, 7, 8])
            );
        }
        for n in [0, 8, 40, 56, b.len() - 1] {
            assert!(decode(&b[..n]).is_err());
        }
        for (i, x) in [
            (40, 2),
            (48, u64::MAX),
            (56 + 16 * L + 8, 10000),
            (56 + 16 * L + 24, f64::NAN.to_bits()),
        ] {
            let mut q = b[..b.len() - 32].to_vec();
            q[i..i + 8].copy_from_slice(&x.to_le_bytes());
            q.extend_from_slice(&Sha256::digest(&q));
            assert!(decode(&q).is_err());
        }
        for i in [0, 9, 50, 80, 1300, b.len() - 1] {
            let mut q = b.clone();
            q[i] ^= 4;
            assert!(decode(&q).is_err());
        }
    }
}
