# Paragenesis Proofs

[![Verify](https://github.com/elsheppo/paragenesis-proofs/actions/workflows/verify.yml/badge.svg)](https://github.com/elsheppo/paragenesis-proofs/actions/workflows/verify.yml)

Four math and algorithms papers that grew out of building a 3D hydrothermal mineral simulator—backed by 87 machine-checked Lean 4.19 theorems (zero `sorry`, standard axioms only) and standalone Rust, Python, and JavaScript verification code.

**[Read all four illuminated papers in one PDF (23 pages)](paragenesis-proofs-complete-illuminated.pdf)**

## Papers & Verification

| # | Paper | What It Proves | Proofs & Code |
|---|---|---|---|
| **01** | **What Can One Grain Tell Us About a Stone's History?**<br>[Illuminated PDF](papers/01-growth-order/01-growth-order-illuminated.pdf) · [Plain PDF](papers/01-growth-order/01-growth-order.pdf) · [TeX](papers/01-growth-order/main.tex) | Straight-through central scans can be fooled by two opposite growth histories. Proves the exact phase transition in how many off-center rays are needed to separate any two layered histories, shows how measuring the outer rim cuts scan cost dramatically, and characterizes what a single flat saw cut can and cannot reveal. | [lean/growth-order/](lean/growth-order/) (79 Lean theorems)<br>[lean/one-cut/](lean/one-cut/) (8 Lean theorems)<br>[artifacts/growth-order/](artifacts/growth-order/)<br>[artifacts/one-cut/](artifacts/one-cut/) |
| **02** | **Creating a Rock Before Placing Its Details**<br>[Illuminated PDF](papers/02-causal-matter-lazy/02-causal-matter-lazy-illuminated.pdf) · [Plain PDF](papers/02-causal-matter-lazy/02-causal-matter-lazy.pdf) · [TeX](papers/02-causal-matter-lazy/main.tex) | Explains why procedural noise and mean-field shortcuts break on coupled reacting rocks, shows how to lazily generate exact local slices up to trillion-pore scale via a compact forward event ledger, bounds error when fluid loops around clogs, and locates where lazy generation hits a true sampling wall. | [artifacts/causal-matter/](artifacts/causal-matter/) (Rust + exact TV audits) |
| **03** | **How Much Mineral Formation Can We Skip?**<br>[Illuminated PDF](papers/03-causal-matter-skip/03-causal-matter-skip-illuminated.pdf) · [Plain PDF](papers/03-causal-matter-skip/03-causal-matter-skip.pdf) · [TeX](papers/03-causal-matter-skip/main.tex) | Breaks the $\Theta(n^5)$ explicit time-stepping wall for 3D reactive diffusion with a certified $O(n^{4+o(1)})$ step-skipping algorithm that keeps error bounded under self-clogging feedback, and compresses a full 7,915-step layer history into 689 bytes. | [artifacts/causal-matter/](artifacts/causal-matter/) (Rust + CUDA + benchmarks) |
| **04** | **Which Small Passages Steer a Whole Stone?**<br>[Illuminated PDF](papers/04-pore-influence/04-pore-influence-illuminated.pdf) · [Plain PDF](papers/04-pore-influence/04-pore-influence.pdf) · [TeX](papers/04-pore-influence/main.tex) | Uses two static linear solves to rank which microscopic passages steer a growing deposit toward or away from a target pocket, four solves to bound every simultaneous combination of partial clogs at once, and shows one bit per voxel records single-step arrival shifts in a cut slab. | [artifacts/pore-influence/](artifacts/pore-influence/) (Python rational checks + 3D reports) |

Each **Illuminated PDF** (`illuminated.tex`) pairs standard arXiv-style LaTeX with pre-rendered mineral-agate PNG inlays (`papers/*/inlays/`; see [papers/ATTRIBUTION.md](papers/ATTRIBUTION.md)). The plain `main.tex` / `0*.pdf` files are standard unornamented LaTeX.

## Running the Verification Checks

### Lean 4 (`elan` / Lean 4.19.0)
```bash
# Growth Order (34 modules, 79 theorems, --trust=0 axiom audit)
cd lean/growth-order
lake exe cache get
./verify.sh

# One-Cut (8 theorems, --trust=0 axiom audit)
cd lean/one-cut
lake exe cache get
./verify.sh
```

### Code & Numerical Checks
```bash
# Growth Order (Node 20+ and Python 3.10+, zero extra packages)
cd artifacts/growth-order
node --test test.mjs *.test.mjs
python3 resolution.py > /dev/null
python3 aperture.py > /dev/null

# Pore Influence (Python 3.10+ stdlib only)
cd artifacts/pore-influence
python3 checks.py

# Causal Matter (Rust stable)
cd artifacts/causal-matter
cargo test --release --lib
```

## License & Citation
- **Code & Lean 4 proofs** (`lean/`, `artifacts/`): [Apache License 2.0](LICENSE)
- **Manuscripts & prose** (`papers/`): [CC BY 4.0](papers/LICENSE-CC-BY-4.0)
- **Citation metadata:** [CITATION.cff](CITATION.cff)
