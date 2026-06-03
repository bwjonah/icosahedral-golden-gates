# Icosahedral Golden Gates

*A verification & benchmarking toolkit for the icosahedral super-golden-gate set for `PU(2)`.*

**What this is — and what it is not.** This repository **packages established
results** (Parzanchevski–Sarnak 2018; Blackman–Stier 2022) with clean
engineering, a self-contained **Galois-stability verification**, and a
**reproducible benchmark** against Clifford+T. It is a *competence/credibility
artifact and a usable tool* — **not a novelty claim**, and **nothing here is
patented or to be patented**. The mathematics is due to the cited authors; the
optimal synthesis algorithm is theirs and is **not bundled** (see
[Synthesis](#synthesis-installing-the-reference)).

---

## Highlights

- **Galois-stability, verified** (our code): the binary icosahedral group `2I`
  embeds in `SU(2)` over `ℚ(√5)`; all traces lie in `ℤ[φ]`, so every
  characteristic polynomial has degree ≤ 2 with coefficients in `ℚ(√5)` ⇒ the
  faithful action is on `ℂ²` (**≤ 1 qubit per irreducible block**). One command:
  `python -m goldengate.galois`.
- **Word evaluator + verifier** (our code): the `{ρ, σ, τ}` generators as exact
  `SU(2)` matrices, with a bi-invariant metric, so **any factorization can be
  checked** against its target.
- **Synthesis adapter** (our code): a clean API over the Blackman–Stier
  navigator — cited, install-from-authors, **not redistributed**.
- **Benchmark**: measured involution-gate count vs precision, **≈ 5× fewer gates
  than matched Clifford+T**, trending to the published `log₂59 ≈ 5.9×`; every
  factorization independently verified.
- **Tested + CI**: `pytest` suite for the construction, the evaluator, and the
  Galois checks; GitHub Actions runs it on Python 3.9–3.12.

## Repository layout

```
src/goldengate/    icosian.py  gates.py  galois.py  synth.py   (the package)
tests/             unit tests (construction, evaluator, Galois, synthesis*)
benchmarks/        benchmark.py + results.md (reproducible τ-vs-ε vs Clifford+T)
docs/              theory.md (short theory page)
examples/          quickstart.ipynb, quickstart.py
LICENSE  CITATION.cff  pyproject.toml  README.md
* synthesis tests require the reference (below) and skip otherwise.
```

## Install

```bash
pip install -e .            # core toolkit (numpy only)
pip install -e ".[dev]"     # + pytest
python -m goldengate.galois # run the Galois-stability verification
pytest -q                   # run the test suite
```

## Quickstart

```python
import numpy as np
from goldengate import galois, gates

# 1) verify the Galois-stability structure of 2I
r = galois.verify()
print(r["ok"], r["distinct_traces"])          # True, the nine traces in Z[phi]

# 2) the gate set and the word evaluator
print(abs(abs(np.trace(gates.TAU @ gates.TAU)) / 2 - 1) < 1e-9)   # tau^2 ~ I
U = gates.word_to_matrix(r"\rho\sigma\tau\rho")
print(gates.counts(r"\rho\sigma\tau\rho"))     # (tau_count, total) = (1, 4)
```

See `examples/quickstart.ipynb` for more, including synthesis.

## The Galois-stability result (verified)

`goldengate.galois.verify()` constructs `2I` in `SU(2)` and checks: all 120
elements are unitary with `det = 1` and closed under multiplication; their **nine
distinct traces — `−φ, 1−φ, −2, −1, 0, 1, 2, −1+φ, φ` — each lie in
`ℤ[φ] ⊂ ℚ(√5)`** (nine traces = nine conjugacy classes = nine irreducibles). Since
`det = 1`, each characteristic polynomial is `x² − (tr)x + 1` with `tr ∈ ℚ(√5)` →
degree ≤ 2 → the faithful action is on `ℂ²`, one qubit. *Tier: a computational
verification on `2I`, not a new theorem.* Details in [`docs/theory.md`](docs/theory.md).

## Synthesis (installing the reference)

The optimal factorization is **Blackman–Stier's** algorithm. Their code carries
**no license**, so this repository does **not** include or redistribute it.

1. Download `all.zip` from **https://math.berkeley.edu/~zstier/icosahedral/** and unzip it.
2. Point `REFERENCE_DIR` at that folder (it additionally needs `sympy`, `mpmath`).
3. For redistribution or non-personal use, **contact the authors**
   (`zstier (at) berkeley (dot) edu`) regarding terms.

```python
import os
from goldengate.synth import Synthesizer
s = Synthesizer(os.environ["REFERENCE_DIR"])
res = s.synthesize((0.3, 0.5, 0.4, 0.70710678), eps=1e-4)
print(res.tau_count, res.total_gates, res.achieved_d)   # verified against the target
```

## Benchmark

Measured over 8 Haar-random `SU(2)` targets; **every factorization independently
verified** (achieved distance `d` far below `eps`, in fact `d ~ eps²`). Full table
and reproduction in [`benchmarks/results.md`](benchmarks/results.md).

| eps | ico τ (mean±sd) | C+T (matched) | ratio |
|---|---|---|---|
| 1e-03 | 14.2 ± 0.7 | 69.8 | 4.90× |
| 1e-04 | 18.4 ± 0.7 | 93.0 | 5.06× |
| 1e-05 | 22.6 ± 1.0 | 116.3 | 5.14× |
| 1e-06 | 27.0 ± 0.7 | 139.5 | 5.17× |

`τ` = involution-gate count (the Clifford+T `T`-gate analogue). **Two caveats are
kept visible** in the script and the table: (1) this is the *matched-algorithm*
comparison — **optimal** Clifford+T synthesis attains a smaller leading constant,
so the 5.9× is algorithm-matched, not a claim against optimal Clifford+T; (2) the
coarse regime `ε ≳ 1e-2` is **excluded** (at `ε=1e-2` one target failed
verification in our run). Reproduce:
`REFERENCE_DIR=/path/to/blackman_stier python3 benchmarks/benchmark.py`.

## Citations

- O. Parzanchevski, P. Sarnak. *Super-Golden-Gates for PU(2).* Adv. Math. **327**
  (2018) 869–901. arXiv:1704.02106 — **the construction**.
- T. R. Blackman, Z. Stier. *Fast Navigation with Icosahedral Golden Gates.*
  arXiv:2205.03007 — **the synthesis algorithm wrapped here**.
- Z. Stier. *Short paths in PU(2).* arXiv:2012.04695 — the matched Clifford+T algorithm.
- N. J. Ross, P. Selinger. *Optimal ancilla-free Clifford+T approximation of
  z-rotations.* QIC **16** (2016) — exact-synthesis lineage.

Please also cite this toolkit via [`CITATION.cff`](CITATION.cff).

## Licensing

This repository's own code is **MIT** ([`LICENSE`](LICENSE)). The **Blackman–Stier
reference is not included and is unlicensed**; obtain it from the authors and
respect their terms. Do not bundle it into a release without their permission.

## Scope / provenance note

This packages established results as an engineering + benchmark artifact; it is
**not** a novelty claim and is **not** to be patented. (For context only: in the
broader Selection-Cost program the "geodesic" reading of the centre-parity law has
since been subsumed as a special case of a deeper spectral engine — that line is
independent of gate synthesis, which rests entirely on Parzanchevski–Sarnak plus
the Galois-stability fact verified here.)
