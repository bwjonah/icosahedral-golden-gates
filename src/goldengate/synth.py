"""Clean adapter over the icosahedral golden-gate synthesis algorithm of
Blackman & Stier ("Fast Navigation with Icosahedral Golden Gates",
arXiv:2205.03007), which implements Parzanchevski-Sarnak / Ross-Selinger-style
factorization.

The reference algorithm is NOT bundled here.  It carries no license.  Obtain it
from the authors and point `reference_dir` at it:

    https://math.berkeley.edu/~zstier/icosahedral/   (download all.zip)
    contact: zstier (at) berkeley (dot) edu

This adapter contributes only a clean API, output parsing into gate counts, and
independent verification of each factorization (via goldengate.gates).
"""
from __future__ import annotations
import os
import sys
import io
import contextlib
from dataclasses import dataclass

from . import gates as _gates


@dataclass
class SynthResult:
    word: str            # factorization over \rho \sigma \tau
    tau_count: int       # number of involution (tau) gates  [the "T-like" cost]
    total_gates: int     # total \rho + \sigma + \tau symbols
    achieved_d: float    # verified bi-invariant distance to the target (PU(2))
    eps: float           # requested precision


class Synthesizer:
    """Wrap a local checkout of the Blackman-Stier reference.

    Parameters
    ----------
    reference_dir : str
        Path to the unzipped reference (containing ``approx.py``).
    """

    def __init__(self, reference_dir: str):
        reference_dir = os.path.abspath(reference_dir)
        if not os.path.exists(os.path.join(reference_dir, "approx.py")):
            raise FileNotFoundError(
                f"Blackman-Stier reference not found in {reference_dir}. "
                "Download all.zip from https://math.berkeley.edu/~zstier/icosahedral/ "
                "and pass its path. The reference is not bundled (it is unlicensed)."
            )
        sys.path.insert(0, reference_dir)
        # the reference is script-style (a demo may run at import); silence it.
        with contextlib.redirect_stdout(io.StringIO()):
            import approx as _approx
        self._approx = _approx

    def synthesize(self, target_quaternion, eps: float) -> SynthResult:
        """Factor a target SU(2) element (given as canonical quaternion) to
        precision ``eps``, returning the word, gate counts, and the
        independently verified achieved distance."""
        a, b, c, d = target_quaternion
        with contextlib.redirect_stdout(io.StringIO()):
            word = self._approx.approx(a, b, c, d, eps)
        tau, total = _gates.counts(word)
        d_ach = _gates.verify_factorization(word, target_quaternion)
        return SynthResult(word=word, tau_count=tau, total_gates=total,
                           achieved_d=d_ach, eps=float(eps))
