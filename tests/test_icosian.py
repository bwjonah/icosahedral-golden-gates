"""Tests for the binary icosahedral group construction (goldengate.icosian)."""
import numpy as np
import pytest
from goldengate import icosian as ico


def test_exactly_120_icosians():
    assert len(ico.icosians()) == 120


def test_all_in_su2():
    I = np.eye(2)
    for U in ico.group_matrices():
        assert np.allclose(U.conj().T @ U, I, atol=1e-8)
        assert abs(np.linalg.det(U) - 1) < 1e-8


def test_closed_under_multiplication():
    # the defining property of a group; full 120x120 check
    assert ico.is_group() is True


def test_su2_identity_quaternion():
    assert np.allclose(ico.su2(1, 0, 0, 0), np.eye(2), atol=1e-12)


def test_su2_rejects_zero_quaternion():
    with pytest.raises(ValueError):
        ico.su2(0, 0, 0, 0)


def test_su2_trace_is_twice_real_part():
    # trace of su2(a,b,c,d) (unit) is 2a
    a, b, c, d = 0.3, 0.5, 0.4, 0.70710678
    U = ico.su2(a, b, c, d)
    n = (a * a + b * b + c * c + d * d) ** 0.5
    assert abs(np.trace(U) - 2 * a / n) < 1e-12


def test_in_Zphi_basic():
    assert ico.in_Zphi(ico.PHI) == (0, 1)
    assert ico.in_Zphi(2.0) == (2, 0)
    assert ico.in_Zphi(ico.PHI - 1) == (-1, 1)
    assert ico.in_Zphi(0.123456789) is None
