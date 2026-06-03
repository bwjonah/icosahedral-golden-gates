"""Binary icosahedral group 2I as exact-over-Q(sqrt5) elements of SU(2).

The 120 unit icosians are built combinatorially; `su2` maps a unit quaternion to
its SU(2) matrix.  These are the building blocks for the icosahedral golden-gate
set (gates.py) and for the Galois-stability verification (galois.py).
"""
from __future__ import annotations
from itertools import permutations, product
import numpy as np

PHI = (1 + 5 ** 0.5) / 2  # golden ratio


def su2(a: float, b: float, c: float, d: float) -> np.ndarray:
    """Unit-normalize quaternion (a,b,c,d) and map it to SU(2).

    Convention: q = a + bi + cj + dk  ->  [[a+bi, c+di], [-c+di, a-bi]],
    which has det = a^2+b^2+c^2+d^2 = 1 for a unit quaternion and trace 2a.
    """
    n = (a * a + b * b + c * c + d * d) ** 0.5
    if n == 0:
        raise ValueError("the zero quaternion has no SU(2) image")
    a, b, c, d = a / n, b / n, c / n, d / n
    return np.array([[a + 1j * b, c + 1j * d],
                     [-c + 1j * d, a - 1j * b]], dtype=complex)


def _even_permutations():
    out = []
    for p in permutations(range(4)):
        seen = [False] * 4
        parity = 0
        for i in range(4):
            if not seen[i]:
                j, length = i, 0
                while not seen[j]:
                    seen[j] = True
                    j = p[j]
                    length += 1
                parity += length - 1
        if parity % 2 == 0:
            out.append(p)
    return out


def icosians(round_digits: int = 9):
    """Return the 120 unit icosians (the group 2I) as quaternion 4-tuples.

    8  axis units (+/-1, 0, 0, 0) and permutations,
    16 (+/-1/2, +/-1/2, +/-1/2, +/-1/2),
    96 even permutations of (0, +/-1/2, +/-phi/2, +/-(phi-1)/2).
    """
    def rnd(t):
        return tuple(round(float(x), round_digits) for x in t)

    pts = set()
    for i in range(4):
        for s in (1.0, -1.0):
            v = [0.0] * 4
            v[i] = s
            pts.add(rnd(v))
    for s in product([0.5, -0.5], repeat=4):
        pts.add(rnd(s))
    for p in _even_permutations():
        for sg in product([1, -1], repeat=3):
            sv = [0.0, 0.5 * sg[0], (PHI / 2) * sg[1], ((PHI - 1) / 2) * sg[2]]
            coord = [0.0] * 4
            for k in range(4):
                coord[p[k]] = sv[k]
            pts.add(rnd(coord))
    pts = sorted(pts)
    assert len(pts) == 120, f"expected 120 icosians, got {len(pts)}"
    return [np.array(p) for p in pts]


def group_matrices():
    """The 120 SU(2) matrices of 2I."""
    return [su2(*q) for q in icosians()]


def quaternion_mul(p, q):
    """Hamilton product of two quaternions given as 4-tuples/arrays."""
    a1, b1, c1, d1 = p
    a2, b2, c2, d2 = q
    return np.array([
        a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2,
        a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2,
        a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2,
        a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2,
    ])


def is_group(round_digits: int = 6) -> bool:
    """Verify the 120 icosians are closed under multiplication (i.e. form a group)."""
    G = icosians()
    keys = {tuple(np.round(q, round_digits)) for q in G}
    for p in G:
        for q in G:
            if tuple(np.round(quaternion_mul(p, q), round_digits)) not in keys:
                return False
    return True


def in_Zphi(x: float, tol: float = 1e-9):
    """If x ~= m + n*phi for small integers m,n, return (m,n); else None."""
    for n in range(-4, 5):
        m = round(x - n * PHI)
        if abs(x - (m + n * PHI)) < tol:
            return (m, n)
    return None
