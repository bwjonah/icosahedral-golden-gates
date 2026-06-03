"""Tests for the Galois-stability verification (goldengate.galois)."""
from goldengate import galois


def test_all_checks_pass():
    r = galois.verify()
    assert r["ok"] is True


def test_individual_checks():
    r = galois.verify()
    assert r["n_elements"] == 120
    assert r["unitary"]
    assert r["det_one"]
    assert r["traces_real"]
    assert r["traces_in_Zphi"]
    assert r["charpoly_degree2"]
    assert r["closed_under_mult"]


def test_distinct_traces_are_the_nine_expected_values():
    # the 9 conjugacy-class traces of 2I, each in Z[phi]:
    # -2, -1, 0, 1, 2, phi, -phi, 1-phi, -1+phi  (as (m, n) for m + n*phi)
    expected = {(-2, 0), (-1, 0), (0, 0), (1, 0), (2, 0),
                (0, 1), (0, -1), (1, -1), (-1, 1)}
    r = galois.verify()
    assert set(r["distinct_traces"]) == expected
    assert len(r["distinct_traces"]) == 9
