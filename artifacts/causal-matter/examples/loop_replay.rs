//! Independent input bytes, fixed fair contact law, private replay file.
use causal_matter::loops::{Clock, Field, Spec, World};
use sha2::{Digest, Sha256};
use std::{
    fs::{File, OpenOptions},
    io::{Read, Write},
};
fn spec() -> Spec {
    Spec {
        dim: 3,
        n: 10000,
        pulses: 4,
        hops: 32,
        shell: 6,
        reads: 8,
        wide: 4,
        recurring: true,
    }
}
fn main() {
    let args: Vec<_> = std::env::args().collect();
    let s = spec();
    let version = b"LOOPV001";
    let total = (2 * s.shell + 1).pow(3);
    if args[1] == "store" {
        let mut src = File::open("/dev/urandom").unwrap();
        let mut head = [0; 16];
        src.read_exact(&mut head).unwrap();
        let clock = Clock::decode(s, u128::from_le_bytes(head));
        let mut raw = version.to_vec();
        raw.extend(head);
        raw.resize(24 + s.plan(clock.total).bytes() + total, 0);
        src.read_exact(&mut raw[24..]).unwrap();
        let hash = Sha256::digest(&raw);
        let mut opts = OpenOptions::new();
        opts.write(true).create_new(true);
        #[cfg(unix)]
        {
            use std::os::unix::fs::OpenOptionsExt;
            opts.mode(0o600);
        }
        let mut file = opts.open(&args[2]).unwrap();
        file.write_all(&raw).unwrap();
        file.write_all(&hash).unwrap();
        file.sync_all().unwrap();
        println!("{hash:x}");
        return;
    }
    let raw = std::fs::read(&args[2]).unwrap();
    let (payload, hash) = raw.split_at(raw.len() - 32);
    assert_eq!(&Sha256::digest(payload)[..], hash, "changed seed");
    assert_eq!(&payload[..8], version);
    let mut source = &payload[8..];
    let field = Field::read(s, &mut source).unwrap();
    assert_eq!(source.len(), total);
    let mut tags = source.iter();
    let w = World::form(field, || tags.next().unwrap() & 1 == 1);
    let mut a = s.center();
    a[0] -= 1;
    let b = s.center();
    let c = s.neighbor(b, 2).unwrap();
    let d = s.neighbor(a, 2).unwrap();
    let points = [
        a,
        b,
        c,
        d,
        s.ports()[0],
        s.ports()[1],
        [0; 3],
        s.neighbor(d, 4).unwrap(),
    ];
    let mut report = Vec::new();
    for j in 0..8 {
        let i = match args[1].as_str() {
            "forward" => j,
            "reverse" => 7 - j,
            _ => panic!(),
        };
        let x = points[i];
        let y = w.point(x, s.pulses);
        let z = w.point(x, 1);
        assert!(y.balance(w.ledger().supplied(s.pulses)));
        report.push(format!("{i} {x:?} {z:?} {y:?}"));
    }
    report.sort();
    println!("{:?}", w.ledger());
    for v in report {
        println!("{v}");
    }
}
