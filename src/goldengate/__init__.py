"""Icosahedral golden gates — verification & benchmarking toolkit.

Packages established results (Parzanchevski-Sarnak 2018; Blackman-Stier 2022)
with clean engineering, the Galois-stability verification, and reproducible
benchmarks.  A competence/credibility artifact and a usable tool — not a novelty
claim.  See README.md.
"""
from __future__ import annotations

from . import icosian, gates, galois
from .gates import (
    RHO, SIGMA, TAU, GEN,
    parse_word, word_to_matrix, metric, counts, verify_factorization,
)
from .icosian import PHI, su2, icosians, group_matrices, is_group

__all__ = [
    "icosian", "gates", "galois",
    "RHO", "SIGMA", "TAU", "GEN",
    "parse_word", "word_to_matrix", "metric", "counts", "verify_factorization",
    "PHI", "su2", "icosians", "group_matrices", "is_group",
]

# Synthesizer is optional: it requires the (separately installed, unlicensed)
# Blackman-Stier reference. Import lazily so the core package has no such dep.
try:  # pragma: no cover
    from .synth import Synthesizer, SynthResult  # noqa: F401
    __all__ += ["Synthesizer", "SynthResult"]
except Exception:  # pragma: no cover
    pass

__version__ = "0.1.0"
