# Theory notes

A short, self-contained orientation. Nothing here is new; it collects the
established results this toolkit packages, and states precisely the one
verification the toolkit contributes.

## 1. Single-qubit gate synthesis

A single-qubit gate is an element of `PU(2)` (a `2×2` unitary up to global
phase). A *universal* gate set is a finite set whose words are dense in `PU(2)`;
*synthesis* (or *navigation*) is the problem of writing a target `U` as a word in
the gate set that approximates it to within a distance `ε`. The relevant cost is
the **count of "expensive" gates** — for Clifford+T this is the number of
`T`-gates; for the icosahedral set below it is the number of involution (`τ`)
gates. The Solovay–Kitaev theorem gives word length `O(log^c(1/ε))` with `c > 1`;
the interest in *golden gates* is that they achieve the optimal `c = 1`.

## 2. Golden gates and super-golden-gates

Lubotzky–Phillips–Sarnak and Sarnak constructed gate sets from arithmetic groups
of quaternions with **optimal covering** of `PU(2)`. Parzanchevski–Sarnak (2018)
refined this to **super-golden-gates**: to a finite group `C` that is the
symmetry group of a Platonic solid, one adjoins a carefully chosen **involution**
`τ` so that

```
⟨C, τ⟩ ≅ C ∗ (ℤ/2ℤ)        (a free product)
```

The free-product structure means distinct words give distinct group elements, and
this is exactly what makes an efficient, near-optimal **exact-then-approximate**
navigation algorithm possible (an analogue of Ross–Selinger for Clifford+T).

The **icosahedral** super-golden-gate set takes `C = 2I`, the binary icosahedral
group (`A₅` in `PU(2)`), over the field `ℚ(√5)` with prime `p = 5`. Among the
super-golden-gates it has the **shortest factorization lengths**, and its group
acts *edge-transitively* on the relevant `(p+1)=6`-regular tree.

## 3. The Galois-stability fact (this toolkit's verification)

`2I` embeds in `SU(2)`. With the quaternion-to-matrix map
`q = a + bi + cj + dk ↦ [[a+bi, c+di], [-c+di, a-bi]]`, every element of `2I`
has:

- matrix entries in `ℤ[i, φ]` (Gaussian integers over the golden ratio), and
- **trace in `ℤ[φ] ⊂ ℚ(√5)`**.

`goldengate.galois.verify()` checks this directly and finds the **nine** distinct
traces realized by `2I` — `−φ, 1−φ, −2, −1, 0, 1, 2, −1+φ, φ` — each in `ℤ[φ]`
(nine traces = nine conjugacy classes = nine irreducibles of `2I`). Because every
element has `det = 1`, its characteristic polynomial is exactly

```
x² − (tr) x + 1 ,    tr ∈ ℚ(√5),
```

i.e. **degree ≤ 2 with coefficients in `ℚ(√5)`** ("the spectra are forced into
`ℚ(√5)`"). The faithful action is on `ℂ²` — a **single qubit** — i.e. **≤ 1 qubit
per irreducible block**. This is the structural reason the icosahedral gates live
over `ℚ(√5)` and underlies the `p = 5` arithmetic of the synthesis.

Tier: this is a *computational verification on `2I`*, not a new theorem.

## 4. The benchmark claim

The Blackman–Stier algorithm navigates with involution-gate count
`≤ (7/3)·log₅₉(1/ε³)`. The *same* Ross–Selinger-style algorithm applied to
Clifford+T uses `≈ 7·log₂(1/ε)` `T`-gates (Stier 2020). The ratio of leading
constants is `log₂ 59 ≈ 5.9`, so the icosahedral set uses asymptotically about
**5.9× fewer** expensive gates. `benchmarks/benchmark.py` measures this directly
(see `benchmarks/results.md`) and keeps the two honest caveats visible: it is the
*matched-algorithm* comparison (optimal Clifford+T attains a smaller constant),
and the coarse `ε ≳ 1e-2` regime is excluded.

## References

- O. Parzanchevski, P. Sarnak. *Super-Golden-Gates for PU(2).* Adv. Math. **327**
  (2018) 869–901. arXiv:1704.02106.
- T. R. Blackman, Z. Stier. *Fast Navigation with Icosahedral Golden Gates.*
  arXiv:2205.03007.
- Z. Stier. *Short paths in PU(2).* arXiv:2012.04695.
- N. J. Ross, P. Selinger. *Optimal ancilla-free Clifford+T approximation of
  z-rotations.* Quantum Inf. Comput. **16** (2016).
