# Recording an actual shared interface at birth

A box split can commit more than the vent history. Give the pulse engine
one closed plane halfway between columns 63 and 64. This pays for **both**
layers of a 128³ cube. At formation record the two child budgets and
signed net flux for each epoch. Keep the private coefficients and pump
history. Discard the cells. Later let the final net determine where to
inspect the seam. Read both directions, rewind to the first pulse and
reconstruct the whole surface in sixteen smaller rectangles from each
side. Check every gross transfer, every reconstructed net and both budgets.
No outgoing link is blocked by a rectangular partition.

This is a fixed deterministic engineering check. It forces two single-step
pulses and uses a reproducible test stream. The statistical claim in
[LOOPS](LOOPS.md) needs independent input bytes and contacts instead.
The compiled example uses the real plane coefficient array, including the
clock header. This case takes 123,863,056 bytes, versus 150,994,960 for
an independent dense array of the same site columns. Only the interface
account is small. The plane experiment pays a surface cost for randomness.

~~~rust
use causal_matter::create::tape::TestCoins;
use causal_matter::loops::{Field, Patch, Spec, World};
use std::io::{self, Read};

struct Bytes(TestCoins);
impl Read for Bytes {
    fn read(&mut self, dst: &mut [u8]) -> io::Result<usize> {
        assert_eq!(dst.len() % 8, 0);
        for word in dst.chunks_exact_mut(8) {
            word.copy_from_slice(&self.0.word().to_le_bytes());
        }
        Ok(dst.len())
    }
}

fn main() {
    let s = Spec { dim: 3, n: 128, pulses: 2, hops: 28, reads: 1,
                   wide: 2, shell: 4, recurring: true };
    let bytes = io::Cursor::new([0u8; 16]).chain(Bytes(TestCoins(2026)));
    let f = Field::read_planes(s, bytes).unwrap();
    assert_eq!(f.clock().total, 2);
    assert_eq!(s.plane_plan(2).paths, 35);
    assert_eq!(f.bytes(), 123_863_056);
    let mut contacts = TestCoins(701);
    let w = World::form(f, || contacts.word() & 1 != 0);
    let left = Patch { lo: [0; 3], hi: [64, 128, 128] };
    let right = Patch { lo: [64, 0, 0], hi: [128; 3] };
    let root = Patch { lo: [0; 3], hi: [128; 3] };

    let receipts: Vec<_> = (1..=2).map(|t| {
        let a = w.balance(left, t);
        let b = w.balance(right, t);
        let total = w.balance(root, t).retained;
        assert_eq!(a.through[0], -b.through[1]);
        assert_eq!(a.retained + b.retained, total);
        assert_eq!(total + w.ledger().epochs[t-1].stock,
                   w.ledger().initial + s.volume() as u64);
        (a.through[0], a.retained, b.retained)
    }).collect();
    assert_eq!(receipts, [(-76, 3145652, 3145802), (-321, 5242557, 5243197)]);
    let spot = receipts[1].0.unsigned_abs() as usize;
    let x = [63, spot % 128, (spot / 128) % 128];
    let mut y = x;
    y[0] += 1;
    for t in [2, 1] {
        let b = w.point(y, t);
        let a = w.point(x, t);
        assert_eq!((a, b), (w.point(x, t), w.point(y, t)));
        assert_eq!(a.sent[0], b.received[1]);
        assert_eq!(b.sent[1], a.received[0]);
        let (mut east, mut west) = (0u64, 0u64);
        for i in (0..16).rev() {
            let r = (i % 4) * 32;
            let c = (i / 4) * 32;
            let slab = |j| Patch { lo: [j, r, c], hi: [j+1, r+32, c+32] };
            let bs = w.region(slab(64), t);
            let as_ = w.region(slab(63), t);
            assert_eq!((as_.len(), bs.len()), (1024, 1024));
            for (a, b) in as_.iter().zip(bs) {
                assert_eq!(a.sent[0], b.received[1]);
                assert_eq!(b.sent[1], a.received[0]);
                east += a.sent[0];
                west += b.sent[1];
            }
        }
        let (net, l, r) = receipts[t-1];
        assert_eq!((east, west), [(4062, 3986), (9580, 9259)][t-1]);
        assert_eq!(west as i64 - east as i64, net);
        println!("{t} {east} {west} {net} {l} {r}");
    }
}
~~~

## What the ledger hides

These are cumulative quantities. At the end of the second pulse a net of
321 packets to the right concealed 18,839 gross crossings. A fresh draw of
the hidden exchange given only that net could contradict the stored wall
chemistry. Here the original input tape reconstructs the particular exchange
that produced the ledger. The two half-cube inventories include precursor,
solid, trapped mass and occupied films, excluding the stock.

| Pulse | East | West | Net into left | Left inventory | Right inventory |
|---|---|---|---|---|---|
| 1 | 4,062 | 3,986 | −76 | 3,145,652 | 3,145,802 |
| 2 | 9,580 | 9,259 | −321 | 5,242,557 | 5,243,197 |

## Replay

Run from this crate on a 64-bit host. This supplemental worked example
is compiled from the page separately from the table checks.

~~~sh
cargo +1.95.0 build --locked --offline --release --lib
rustdoc +1.95.0 --test --edition 2021 -C opt-level=3 \
  -L dependency=target/release/deps \
  --extern causal_matter=target/release/libcausal_matter.rlib \
  --test-args --nocapture PARTITION.md
~~~
