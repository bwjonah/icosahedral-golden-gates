"""End-to-end synthesis verification (goldengate.synth).

These tests require the Blackman-Stier reference synthesizer, which is NOT
bundled (it is unlicensed; see README).  Point the REFERENCE_DIR environment
variable at a local checkout to enable them; otherwise they are skipped (so CI
runs cleanly on the open-source code alone).
"""
import os
import numpy as np
import pytest

REF = os.environ.get("REFERENCE_DIR", "")
_have_ref = bool(REF) and os.path.exists(os.path.join(REF, "approx.py"))
pytestmark = pytest.mark.skipif(
    not _have_ref,
    reason="set REFERENCE_DIR to a Blackman-Stier checkout to run synthesis tests",
)


@pytest.fixture(scope="module")
def synth():
    from goldengate.synth import Synthesizer
    return Synthesizer(REF)


def _haar_quaternions(k, seed=7):
    rng = np.random.default_rng(seed)
    q = rng.normal(size=(k, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return [tuple(map(float, r)) for r in q]


@pytest.mark.parametrize("eps", [1e-3, 1e-4])
def test_every_factorization_verifies(synth, eps):
    for q in _haar_quaternions(3):
        r = synth.synthesize(q, eps)
        assert r.tau_count > 0
        assert r.total_gates >= r.tau_count
        # the returned word actually approximates the target to within eps
        assert r.achieved_d < eps
