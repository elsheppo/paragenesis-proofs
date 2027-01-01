# Can we inspect a moment we skipped?

Suppose the solver advanced hundreds of time levels at once. An observer now asks for the average mineral fill in one corner at an old time in the middle of that jump. Computing the entire trajectory first to prepare that answer would defeat the purpose. The [Rust recorder](examples/active/cuts.rs) stores a small spatial index **during** accepted jumps. Neither the box nor the time needs to be specified at formation.

The contract is narrower than arbitrary microscopy. Answers cover the inherited unit cube, fixed incoming schedule and prescribed discrete solver. The spatial grid remains in memory during the solve. Use integer fine times in retained blocks, and rectangular unions of tiles on an 8 × 8 × 8 partition. There are \(36^3=46{,}656\) nonempty axis-aligned boxes. The recorder returns a mean and an error bound, even when the latter is wider than the 0.01 target. It declines uncovered times and invalid cuts. A different exposure program needs its own formation. This is an auxiliary, retrospective test, separate from the two prospective studies.

## A simultaneous guarantee

Let \(N=n^3\), and number the old levels of a block of k steps by \(j=1,\ldots,k\). The start belongs to the preceding block when it exists. Use \(u=j/k\). Let \(m^0,m^1\) denote the two nominal mineral states. The [error test](STRIDE.md) already uses a path

\[
  \widehat m_j=(1-u)m^0+u m^1+u(1-u)b.
\]

Here \(m^1\) is the projected endpoint. Take b after the test has clipped the raw bend separately in **each** cell. Clipping an aggregate can give a different path. Write \(w_i\ge2\) for the fixed weights, E for the accepted joint radius at the end of the block, and g for the log of this block's total growth multiplier. No amplification estimate from a future block is used. The scaled prefix inequality from §4 of the [joint test](STRIDE.md) implies, simultaneously for every j,

\[
 \frac1N\sum_i w_i(m_{j,i}-\widehat m_{j,i})^2
 \le R_j^2,\qquad R_j = E \exp((u-1)g).
\]

All retained blocks inherit the discrepancy of prior blocks. Initial weights are chosen once and remain fixed. Even with repeated feeds, replacing a bath does not change any cell's mineral at that instant. On restoration we discard the entire index and keep its cost.

For a nonempty box S of c cells, the mean of \(4\widehat m_j\) has absolute error at most

\[
 \boxed{ 4 R_j \sqrt{N\sum_{i\in S}1/w_i}\,/c . }
\]

This is weighted Cauchy–Schwarz. It holds for every box on the same run, including boxes chosen after inspecting other answers. There is no accumulation of risk across adaptive questions. It also covers arbitrary unions of disjoint tiles if their sums are combined. No assertion about the probability law of unresolved microstructures follows. In particular an error guarantee for a mean need not preserve the sign of a threshold test near equality.

Every union mean is a convex combination of tile means. The worst single-tile error bound thus suffices for the whole family. Since g is nonnegative, we count an entire block as meeting 0.01 when even its end radius passes this test. Other boxes and earlier times can individually pass. On equal tiles the worst bound using only the weight floor is \(64E\). The original acceptance test permits \(E<0.0022\), so it alone would allow bounds as large as 0.1408. A tight result here requires measuring the radii.

## Reading and paying for the index

Use half-open tile coordinates. Cell coordinate x belongs to tile \(\lfloor8x/n\rfloor\), even when n is not a multiple of eight. Build summed-volume tables for the scaled initial mineral and inverse weights once, and for each scaled terminal mineral and scaled bend as soon as the last check passes. Adjacent windows share endpoints. For W retained windows, logical payload in bytes is \(8[2+2L+W(5+2L)]\), with L=512. It counts two header words, the tables and five 64-bit values per window for pulse, start, end, E and g. This is a representation size, excluding allocator overhead and the solver's working memory. Zero windows need no stored index.

We debit a full pass over \(N+24\) per table plus \(4L\) for clearing and three cumulative passes. Charge 256 units per recorded window for bookkeeping. Pay the initial \(2L\) clearing cost even with no eligible times and again on rollback. The coverage report also pays \(10L+256(1+W)\) units. The extra work for querying is separate. One requested box takes a binary search over W and at most 32 table lookups plus scalar arithmetic. No simulation is required after building the index. The prediction and validation binaries use the identical solver. Only the check mode runs a separate dense trajectory.

## Attack

The [build script](scripts/cuts.py) checks the lock, then generates temporary copies with read-only hooks. The independent reference begins empty and repeats the original fine updates including the original step sizes and exterior replacements. After **every** covered update it directly sums all fine cells of each tile. It never uses the prefix accumulations or the prediction's cell-to-tile map to form these reference means. With \(e_t\) the error of the scaled mean on tile t, \(c_t\) its cell count and \(q_t=\sum_{i\in t}1/w_i\), the stronger test is

\[
 \left(\frac{1}{16N}\sum_t \frac{c_t^2 e_t^2}{q_t}\right)^{1/2} \le R_j .
\]

Apply weighted Cauchy on each disjoint tile before summing. Conversely this single inequality implies the bounds for all unions at that time. The code checks it and each individual bound with an absolute allowance of \(10^{-10}\) for the numerical comparison. The reported peak ratio omits denominators at most \(10^{-12}\). These tests exercise ordinary binary64, including cancellation in prefix differences. The theorem concerns real arithmetic without a claim of directed rounding.

To isolate spatial indexing errors, a unit test also checks all 46,656 boxes against direct sums at an intermediate level on an irregular partition, tests a bath change, inspects a box twice and rejects invalid coordinates and old records after rollback.

## What was measured

The [registered list](climb.tsv) in round 277 comprises 20 sustained medium runs, the first large run of each sustained set, and five controls. These selections were made after seeing earlier performance. They test a new question and carry no blinded timing credit. Charges include the original readings and the in-memory index together. The validation trajectory, optional file I/O and subsequent user queries have separate costs. The index and the [movement experiment](ACTIVITY.md) are separate purchases.

| Rust group | Windows | Queryable levels | Levels guaranteed for all boxes at 0.01 | Net work saving | Maximum tile error measured |
|---|---:|---:|---:|---:|---:|
| 20 sustained at 32³ | 646 | 36,400 | 35,844 | 14.84% | 0.00002614 |
| 64³ cases 400 and 500 | 149 | 14,274 | 13,590 | 22.42% | 0.00000447 |
| Five controls including two declines | 118 | 4,066 | 3,765 | 6.90% | 0.00000908 |

On the medium set, this covers at least **1,672,337,664 distinct case, time and box combinations** at the requested tolerance. The number is a consequence of the simultaneous bound. We did not ask that many questions. Queryable levels include block endpoints, one-step blocks and potentially two-step proposals that already compute intermediate states. Removing even all 646 block ends leaves at least 35,198 guaranteed interior levels. Proposal stages are still charged. Querying every answer would itself require substantial work.

The independent validator compared 28,026,880 individual tile means. The maximum observed ratio in the simultaneous squared-sum check after taking square roots was 0.05913. Four runs had times when the worst tile exceeded the requested allowance, including case 500 at both sizes. A larger box can still qualify. The [per-run table](evidence/cuts.tsv) preserves controls where the solver saved no work or the checks outweighed the gain. A zero worst bound with no windows denotes an empty index. Two [forced rejections](evidence/cuts_reject.tsv) left no queryable history, even in the run that had already recorded an earlier pulse. See the [price reconstruction](scripts/check-cuts.py) and [group totals](evidence/cuts_summary.tsv).

## Ask the solver

From the crate directory, using a new output file name, run

~~~sh
python3 scripts/cuts.py --record inputs/dual-feed.json out/sample.bin
printf '1 2513 1 1 3 3 6 6\n1 2155 0 0 0 8 8 8\n' | out/cuts/cuts --read out/sample.bin
~~~

The eight integers are the zero-based pulse, step **after** the update (one-based within that pulse), three lower corner coordinates and three exclusive upper coordinates. Use coordinates from 0 to 8. Available step ranges go to standard error. Each line of standard output gives mean fill, absolute error allowance, and whether it is below 0.01. An invalid box or missing step returns `unavailable`. The second command works without the input file or any physical solve. It loads and validates the archive once, then answers in arbitrary order. To try a named benchmark directly, pipe the same query format into `out/cuts/cuts --query 32:400` using pulse 0 and steps 3434–5448.

The [example](evidence/cuts_example.json) augments [the ordinary prediction](FORMATION.md). Its 22 blocks cover 1,343 original levels of the second exposure. All boxes meet 0.01 on at least 1,066 of those. At step 2,513 the first box in the command above has predicted mean 0.1357691 with an allowance of 0.001793. In-memory work with indexing is 75,298,848 versus 94,601,216 direct cell steps. Its file is 189,384 bytes. File size adds a format identifier and two SHA-256 digests to the payload, totaling 72 bytes of overhead. An empty history keeps only the two header words and the overhead. The input digest identifies the exact source bytes. The trailing digest protects against accidental corruption. Like any unauthenticated checksum it cannot prove that a malicious writer ran the solver. The [reader](examples/active/cut_file.rs) validates the file and never overwrites an existing path.

Only the [original finite-bath input schema](FORMATION.md) is accepted, with at least eight cells per axis for this spatial partition. The locked solver declines every program below side 32. Prediction never uses the ordinary validation trajectory. Writing, reading and hashing the optional archive take additional time proportional to file size. Archive creation and use were tested for consistency and cost in bytes, with no timing claim. The [assay](scripts/check-cuts.py) also repeats the solve in a new process, compares archive bytes, reverses all 1,343 requests in another fresh process, rejects four corruptions and attempts to overwrite a saved history.
