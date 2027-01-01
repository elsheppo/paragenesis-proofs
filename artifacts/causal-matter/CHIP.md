# Can the image settle whether the reaction chamber is isolated?

I used all 16 public segmented masks in [Lönartz's data deposit](https://doi.org/10.34730/b0a7e1f3d7484d84ace8d5d83f931e94), a quasi-2D celestine system. The [measurement paper, §§2.4 and 3.3](https://doi.org/10.1029/2023WR034722) supplies the independent comparison. Each deposit file's MD5 agreed with its repository record. The [pinned hashes](evidence/CHIP.sha256) cover the masks and original workbook. No raw images are in this checkout's tracked files.

## An independent test of the optical assumption

~~~sh
sh scripts/fetch-chip.sh
cargo +1.95.0 run --release --offline --locked --example chip > out/chip.tsv
cmp out/chip.tsv evidence/chip.tsv
~~~

The [Rust solver](examples/chip.rs) keeps both narrow inlet strips, uses 4-neighbor faces on all 485 by 774 pixels, and fixes concentrations 1 and 0 at the top and bottom exterior edges. White pillars or background reflect. For green below 128, magenta (red at least 128) has diffusivity one and black has the stated relative mineral diffusivity. A connectivity search drops components inaccessible from the inlet and reports exact zero if there is no exit. Each retained interior face gets the harmonic conductivity and boundary faces have half-cell resistance. Incomplete Cholesky preconditioned conjugate gradients solve the steady problem with a true residual check and agreement of top and bottom current within 5e-9. Unit drops give conductance G. Multiplying by the nominal 100/66 length to width ratio gives an apparent relative diffusivity. The pixel mask includes the access strips, so the factor is a reporting convention. The tests include exact series resistance, impermeability, and a single bypass.

**At zero precipitate diffusivity the last mask of both runs is disconnected.** Changing the green cutoff to 32 or 224 leaves both conclusions intact. The next-to-last mask of run two is also disconnected. Real deuterated water subsequently penetrated the nominally clogged samples. The authors report first detections at about 2.93 and 17.3 hours. A permanent, impermeable optical seal predicts neither. The tracer is water. This is no measurement of dissolved silica crossing an agate.

| Mask | G, impermeable | G, mineral at 0.0001 of water | G, mineral at 0.01 of water |
|---|---:|---:|---:|
| Exp1-07 | 0 | 0.000092014 | 0.007443640 |
| Exp2-9 | 0 | 0.000240617 | 0.014142658 |

The [complete table](evidence/chip.tsv) is a sensitivity study. The optical geometry is identical across each row. Neither nonzero diffusivity is fitted. A static conductance cannot be converted directly to detection time. The two runs had different evolving microstructures and the masks alone do not identify the cause of passage. In particular neither the 3D law nor a unique effective diffusivity has been validated by the observations.

**Discrepancy retained.** The data workbook sheet “Effective diffusivity” records six and seven nonzero TauFactor values after the initial state, then one clogged label per run. Run two has nine PNGs and eight such rows. We found six and seven connected images, then one and two disconnected images. No filename-to-time alignment is assumed. For orientation, under a common free diffusivity scale of 1e−9 m²/s our last connected apparent values are 4.38e−11 and 2.01e−11, versus worksheet entries 5.00e−11 and 2.36e−11. These are partial numerical comparisons between models. The worksheet also contains a near collision in reported porosity, 0.31190 versus 0.30974, with different computed diffusivities 7.41e−11 and 5.67e−11. Porosity rounded to whole percent loses that difference. No raw Raman data were processed here.
