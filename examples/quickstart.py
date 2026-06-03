#!/usr/bin/env python3
"""Runnable mirror of quickstart.ipynb. `python examples/quickstart.py`
(after `pip install -e .`). Synthesis runs only if REFERENCE_DIR is set."""
import os
import numpy as np
from goldengate import galois, gates

print("== 1. Galois-stability verification ==")
r = galois.verify()
print("  all checks pass:", r["ok"])
print("  distinct traces (m + n*phi):", r["distinct_traces"])

print("== 2. Gate set / word evaluator ==")
print("  tau^2 ~ I:", abs(abs(np.trace(gates.TAU @ gates.TAU)) / 2 - 1) < 1e-9)
word = r"\rho\sigma\tau\rho"
U = gates.word_to_matrix(word)
q = (U[0, 0].real, U[0, 0].imag, U[0, 1].real, U[0, 1].imag)
print("  word verifies against its own matrix, d =", gates.verify_factorization(word, q))
print("  counts (tau, total):", gates.counts(word))

print("== 3. Synthesis (needs the Blackman-Stier reference) ==")
ref = os.environ.get("REFERENCE_DIR")
if ref:
    from goldengate.synth import Synthesizer
    res = Synthesizer(ref).synthesize((0.3, 0.5, 0.4, 0.70710678), eps=1e-4)
    print(f"  tau={res.tau_count} total={res.total_gates} achieved_d={res.achieved_d:.1e}")
else:
    print("  set REFERENCE_DIR to a Blackman-Stier checkout to run synthesis (see README).")
