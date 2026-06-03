"""Tests for the golden-gate set and word evaluation (goldengate.gates)."""
import numpy as np
from goldengate import gates as g


def test_generators_in_su2():
    I = np.eye(2)
    for U in g.GEN.values():
        assert np.allclose(U.conj().T @ U, I, atol=1e-9)
        assert abs(np.linalg.det(U) - 1) < 1e-9


def test_tau_is_involution_in_pu2():
    # tau^2 is proportional to the identity (order 2 in PU(2))
    assert abs(abs(np.trace(g.TAU @ g.TAU)) / 2 - 1) < 1e-9


def test_parse_word():
    assert g.parse_word(r"\rho\sigma\tau") == ["rho", "sigma", "tau"]
    assert g.parse_word(r"\rho \sigma \rho") == ["rho", "sigma", "rho"]
    assert g.parse_word("") == []


def test_word_to_matrix_left_to_right():
    assert np.allclose(g.word_to_matrix(""), np.eye(2), atol=1e-12)
    assert np.allclose(g.word_to_matrix(r"\rho"), g.RHO, atol=1e-12)
    assert np.allclose(g.word_to_matrix(r"\rho\sigma"), g.RHO @ g.SIGMA, atol=1e-12)
    assert np.allclose(g.word_to_matrix(r"\sigma\rho"), g.SIGMA @ g.RHO, atol=1e-12)


def test_metric_zero_on_equal_and_phase_invariant():
    U = g.RHO @ g.TAU @ g.SIGMA
    assert g.metric(U, U) < 1e-12
    # global phase does not change the bi-invariant distance
    assert abs(g.metric(1j * U, U)) < 1e-12


def test_counts():
    assert g.counts(r"\rho\tau\sigma\tau\rho") == (2, 5)
    assert g.counts("") == (0, 0)


def test_verify_factorization_roundtrip():
    # a word evaluates to some U; recover its quaternion and confirm d ~ 0
    word = r"\rho\sigma\tau\rho"
    U = g.word_to_matrix(word)
    q = (U[0, 0].real, U[0, 0].imag, U[0, 1].real, U[0, 1].imag)
    assert g.verify_factorization(word, q) < 1e-9
