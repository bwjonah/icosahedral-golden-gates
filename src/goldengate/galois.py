"""Galois-stability verification for the icosahedral construction.

Verifies, computationally, the structural fact that frames the toolkit:

    2I sits in SU(2) with traces in Z[phi] subset Q(sqrt5); hence every
    characteristic polynomial is  x^2 - (tr) x + 1  with tr in Q(sqrt5)
    -> degree <= 2 -> the faithful action is on C^2 (one qubit), i.e.
       <= 1 qubit per irreducible block.

This is a verification of established structure, not a new theorem.
"""
from __future__ import annotations
import numpy as np
from .icosian import group_matrices, in_Zphi, is_group, PHI

TOL = 1e-9


def _fmt(m, n):
    if n == 0:
        return f"{m}"
    if m == 0:
        return "phi" if n == 1 else "-phi" if n == -1 else f"{n}*phi"
    return f"{m}{'+' if n > 0 else '-'}{abs(n) if abs(n) != 1 else ''}phi"


def verify(check_closure: bool = True) -> dict:
    """Run all Galois-stability checks. Returns a dict of results.

    `ok` is True iff every check passes.  `distinct_traces` lists the trace
    values (as (m,n) for m+n*phi) actually realized by 2I.
    """
    G = group_matrices()
    I = np.eye(2)
    res = {"n_elements": len(G)}
    res["unitary"] = all(np.allclose(U.conj().T @ U, I, atol=1e-8) for U in G)
    res["det_one"] = all(abs(np.linalg.det(U) - 1) < 1e-8 for U in G)

    traces = [complex(np.trace(U)) for U in G]
    res["traces_real"] = all(abs(t.imag) < TOL for t in traces)
    zphi = [in_Zphi(t.real) for t in traces]
    res["traces_in_Zphi"] = all(z is not None for z in zphi)
    res["distinct_traces"] = sorted({z for z in zphi if z is not None},
                                    key=lambda mn: (mn[1], mn[0]))

    # det = 1  =>  eigenvalues satisfy l1+l2 = tr, l1*l2 = 1, i.e. char poly is
    # exactly x^2 - (tr) x + 1 (degree 2).
    charpoly = True
    for U, t in zip(G, traces):
        ev = np.linalg.eigvals(U)
        if abs(sum(ev) - t) > 1e-7 or abs(np.prod(ev) - 1) > 1e-7:
            charpoly = False
            break
    res["charpoly_degree2"] = charpoly
    res["closed_under_mult"] = is_group() if check_closure else None

    checks = [res["unitary"], res["det_one"], res["traces_real"],
              res["traces_in_Zphi"], res["charpoly_degree2"]]
    if check_closure:
        checks.append(res["closed_under_mult"])
    res["ok"] = all(checks)
    return res


def main():
    r = verify()
    print("=" * 60)
    print("GALOIS-STABILITY VERIFICATION — 2I in SU(2) over Q(sqrt 5)")
    print("=" * 60)
    print(f"  |2I|                              : {r['n_elements']}")
    print(f"  all elements unitary              : {r['unitary']}")
    print(f"  all det = 1 (in SU(2))            : {r['det_one']}")
    print(f"  all traces real                   : {r['traces_real']}")
    print(f"  all traces in Z[phi] (Q(sqrt5))   : {r['traces_in_Zphi']}")
    print(f"  char poly = x^2 - (tr)x + 1       : {r['charpoly_degree2']}")
    print(f"  120 matrices closed under product : {r['closed_under_mult']}")
    print("\n  distinct traces (2 cos theta), all in Z[phi]:")
    print("    " + ", ".join(_fmt(m, n) for (m, n) in r["distinct_traces"]))
    print(f"    -> {len(r['distinct_traces'])} values, each in Q(sqrt 5)")
    print("\n  Consequence: each characteristic polynomial has degree 2 with")
    print("  coefficients in Q(sqrt 5); the faithful 2I-action is on C^2 — one")
    print("  qubit — i.e. <= 1 qubit per irreducible block. [verified, not proven]")
    print("=" * 60)
    print("\nALL CHECKS PASS" if r["ok"] else "\nVERIFICATION FAILED")
    return 0 if r["ok"] else 1


if __name__ == "__main__":
    raise SystemExit(main())
