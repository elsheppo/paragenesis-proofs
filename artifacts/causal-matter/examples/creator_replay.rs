//! Private replay fixtures. The version identifier binds the three
//! complete presets below. Use a new name each time you draw a new rock.
use causal_matter::create::{
    catalyst::Preparation, tape::Tape, Block, Geometry, Sections, Spec, World,
};
use sha2::{Digest, Sha256};
use std::{
    fs::{File, OpenOptions},
    io::{Read, Write},
};
const VERSION: &[u8; 8] = b"CM-ROCK1";
fn plan(tag: u8) -> (Preparation, usize) {
    let p = Preparation {
        spec: Spec {
            sites: if tag == 1 { 1 << 21 } else { 1 << 40 },
            geometry: Geometry::Spatial { axes: 3 },
            pulses: 1,
            after: 6,
        },
        dilution: if tag == 1 { 10 } else { 20 },
        turns: 0,
    };
    let bytes = match tag {
        0 => p.spec.packed_plan(4).bytes(),
        1 => Sections::new(p.spec, 4).bytes(),
        2 => p.spec.packed_plan(4).bytes() + p.mark_plan(4).bytes(),
        _ => panic!("unsupported protocol"),
    };
    (p, bytes)
}
fn store(tag: u8, path: &str) {
    let (p, size) = plan(tag);
    let mut source = File::open("/dev/urandom").unwrap();
    let mut v = VERSION.to_vec();
    v.push(tag);
    let mut k = 0u64;
    if tag == 2 {
        // This harness simulates a half-rate apparatus. The creator is
        // given the observed sum alone, never the numerical probability.
        let n = p.contacts(4, 7);
        let mut input = vec![0u8; n as usize / 8];
        source.read_exact(&mut input).unwrap();
        k = input.iter().map(|b| b.count_ones() as u64).sum();
    }
    v.extend(k.to_le_bytes());
    v.resize(size + 17, 0);
    source.read_exact(&mut v[17..]).unwrap();
    let pin = Sha256::digest(&v);
    let mut opt = OpenOptions::new();
    opt.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        opt.mode(0o600);
    }
    let mut f = opt.open(path).unwrap();
    f.write_all(&v).unwrap();
    f.write_all(&pin).unwrap();
    f.sync_all().unwrap();
    println!("{pin:x}");
}
fn show(w: &World, tag: u8, reverse: bool, label: impl Fn(u64) -> bool) {
    let t = (0..=w.spec().steps())
        .rev()
        .find(|&i| w.history()[i].open > 0)
        .unwrap();
    let mut answer = vec![String::new(); 4];
    let c = w.dimensions().anchor();
    let maximum = w.dimensions().hi.map(|x| x - 1);
    for j in 0..4 {
        let i = if reverse { 3 - j } else { j };
        let tick = [0, t, w.spec().steps(), 1][i];
        let b = w.history()[tick];
        let reading = match (tag, i) {
            (1, 0) => {
                let z = w.slab([3, -5, 1], -3, 4);
                assert!(!z.cost.capped);
                format!("{:?}|{:?}|{:?}", z.initial, z.owned, z.balance(t))
            }
            (1, 1) => {
                let mut h = Sha256::new();
                let stat = w.plane([1, 1, -1], c[1] as i128, |xyz, wet, path| {
                    for x in xyz {
                        h.update(x.to_le_bytes());
                    }
                    h.update([wet as u8]);
                    for (_, e) in path {
                        h.update([e.code() as u8]);
                    }
                });
                assert!(stat.paths > 0 && !stat.capped);
                format!("{:x}", h.finalize())
            }
            (1, 2) => {
                let z = w.cut(Block {
                    lo: [0; 3],
                    hi: c.map(|x| x + 1),
                });
                assert!(!z.cost.capped);
                format!("{:?}|{:?}|{:?}", z.initial, z.owned, z.balance(3))
            }
            _ => {
                let z = match i {
                    0 => w.point(c),
                    1 => w.point([0; 3]),
                    2 => w.point(maximum),
                    _ => w.select(t, w.history()[t].open - 1).unwrap(),
                };
                assert!(!z.cost.capped);
                format!(
                    "{:?}|{}|{:?}|{}",
                    z.xyz,
                    z.initial,
                    z.path,
                    label([0, 55, 174, w.spec().sites - 1][i])
                )
            }
        };
        answer[i] = format!("{i}\t{tick}\t{b:?}\t{reading}");
    }
    assert!(!w.capped);
    println!("{:?}\n{:?}", w.history(), w.global());
    for x in answer {
        println!("{x}");
    }
}
fn load(path: &str, reverse: bool) {
    let mut f = File::open(path).unwrap();
    let mut header = [0; 17];
    f.read_exact(&mut header).unwrap();
    assert_eq!(&header[..8], VERSION);
    let tag = header[8];
    let k = u64::from_le_bytes(header[9..].try_into().unwrap());
    let (p, n) = plan(tag);
    assert_eq!(f.metadata().unwrap().len(), (n + 49) as u64);
    let mut body = vec![0; n];
    f.read_exact(&mut body).unwrap();
    let mut pin = [0; 32];
    f.read_exact(&mut pin).unwrap();
    let want = Sha256::new()
        .chain_update(header)
        .chain_update(&body)
        .finalize();
    assert_eq!(&want[..], pin, "changed seed");
    let mut bytes = &body[..];
    if tag == 2 {
        let m = Tape::read(p.mark_plan(4), &mut bytes)
            .unwrap()
            .with_packing();
        let t = Tape::read(p.spec.packed_plan(4), &mut bytes)
            .unwrap()
            .with_packing();
        let r = p.resume(7, k, m, t);
        show(&r.world, tag, reverse, |i| {
            let (label, capped) = r.mark_checked(i);
            assert!(!capped);
            label
        });
    } else {
        assert_eq!(k, 0);
        let seed = if tag == 1 {
            Sections::new(p.spec, 4).read(&mut bytes).unwrap()
        } else {
            Tape::read(p.spec.packed_plan(4), &mut bytes)
                .unwrap()
                .with_packing()
        };
        let w = World::create(p.spec, seed);
        show(&w, tag, reverse, |_| false);
    }
    assert!(bytes.is_empty());
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    assert_eq!(
        args.len(),
        3,
        "creator_replay [points|sections|contacts|forward|reverse] file"
    );
    let path = &args[2];
    match args[1].as_str() {
        "points" => store(0, path),
        "sections" => store(1, path),
        "contacts" => store(2, path),
        "forward" => load(path, false),
        "reverse" => load(path, true),
        _ => panic!("unsupported command"),
    }
}
