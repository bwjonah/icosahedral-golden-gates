"""The icosahedral golden-gate set {rho, sigma, tau} and word evaluation.

Generators (Parzanchevski-Sarnak 2018; explicit quaternions as used in the
Blackman-Stier reference implementation):

    rho   = (0, 1, phi-1, phi)        |rho|^2   = 4
    sigma = (1, 1, 1, 1)              |sigma|^2 = 4
    tau   = (0, 2+phi, 1, 1)          |tau|^2   = 7+5phi = p   (the involution)

<rho, sigma> generate 2I (-> A5 in PU(2)); adjoining the prime-norm involution
tau gives a set dense in PU(2) with optimal covering (P-S).  This module is
clean-room: it provides the SU(2) matrices, a word evaluator, the bi-invariant
metric, and a verifier so any factorization (e.g. from the reference
synthesizer) can be checked against its target.
"""
from __future__ import annotations
import numpy as np
from .icosian import su2

# generator quaternions (exact over Z[phi]) and their SU(2) images
RHO_Q = (0.0, 1.0, (1 + 5 ** 0.5) / 2 - 1, (1 + 5 ** 0.5) / 2)
SIGMA_Q = (1.0, 1.0, 1.0, 1.0)
TAU_Q = (0.0, 2 + (1 + 5 ** 0.5) / 2, 1.0, 1.0)

RHO = su2(*RHO_Q)
SIGMA = su2(*SIGMA_Q)
TAU = su2(*TAU_Q)
GEN = {"rho": RHO, "sigma": SIGMA, "tau": TAU}


def parse_word(word: str):
    """A TeX word over \\rho \\sigma \\tau -> ordered list of generator names."""
    toks = word.replace("\\", " \\").split()
    return [t[1:] for t in toks if t.startswith("\\") and t[1:] in GEN]


def word_to_matrix(word: str, gen=GEN) -> np.ndarray:
    """Evaluate a TeX word as the left-to-right product of generator matrices."""
    U = np.eye(2, dtype=complex)
    for g in parse_word(word):
        U = U @ gen[g]
    return U


def metric(U: np.ndarray, V: np.ndarray) -> float:
    """Bi-invariant PU(2) distance used by the reference: 1 - 0.5|tr(U V^dagger)|.

    ~ (operator angle)^2 / 8 for nearby U, V; invariant under a global phase.
    """
    return float(1 - 0.5 * abs(np.trace(U @ V.conj().T)))


def counts(word: str):
    """(tau_count, total_gate_count) for a factorization word."""
    seq = parse_word(word)
    return seq.count("tau"), len(seq)


def verify_factorization(word: str, target_quaternion) -> float:
    """Achieved metric d between the word's matrix and the target (min over phase)."""
    Ut = su2(*target_quaternion)
    Uw = word_to_matrix(word)
    return min(metric(ph * Uw, Ut) for ph in (1, -1, 1j, -1j))
