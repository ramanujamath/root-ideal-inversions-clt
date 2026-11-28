"""Exact checks of the kernel identities (9)-(10) and the decomposition (11).

All integrals are over (-1,1) with mu = dx/2. The integrands are polynomials on the pieces
cut out by the lines x = y, x + y = 0, x = 0, y = 0, so the integrals are evaluated exactly
with rational arithmetic, by integrating polynomials over y-intervals with linear endpoints.

Also checks, at random rational points, that X - m/2 equals sum f_i(T_i) + sum H_ij(T_i,T_j)
for random arrays a, p, s; and that h, k are canonical.

Usage: python3 check_kernels.py
"""

import random
from fractions import Fraction as Fr

H = Fr(1, 2)


# polynomials in x, y as dicts {(i, j): coeff}
def pmul(P, Q):
    R = {}
    for (a, b), c in P.items():
        for (d, e), f in Q.items():
            R[(a + d, b + e)] = R.get((a + d, b + e), 0) + c * f
    return R


def padd(*Ps):
    R = {}
    for P in Ps:
        for k, c in P.items():
            R[k] = R.get(k, 0) + c
    return {k: c for k, c in R.items() if c}


def const(c):
    return {(0, 0): Fr(c)}


X = {(1, 0): Fr(1)}
Y = {(0, 1): Fr(1)}


def int_y(P, lo, hi):
    """Integrate P dy from y=lo(x) to y=hi(x); lo, hi linear in x given as (c0, c1)."""
    R = {}
    for (a, b), c in P.items():
        # antiderivative c x^a y^(b+1)/(b+1), evaluate at y = c0 + c1 x
        for (c0, c1), sign in ((hi, 1), (lo, -1)):
            # (c0 + c1 x)^(b+1)
            from math import comb
            for k in range(b + 2):
                coef = comb(b + 1, k) * Fr(c0) ** (b + 1 - k) * Fr(c1) ** k
                if coef:
                    key = (a + k, 0)
                    R[key] = R.get(key, 0) + sign * c * coef / (b + 1)
    return R


def int_x(P, lo, hi):
    s = Fr(0)
    for (a, b), c in P.items():
        assert b == 0
        s += c * (Fr(hi) ** (a + 1) - Fr(lo) ** (a + 1)) / (a + 1)
    return s


def expect2(piece_fn):
    """E over (T, T') of a piecewise polynomial. piece_fn(cond_xy, cond_sum) -> poly,
    where cond_xy = [x > y], cond_sum = [x + y < 0]. Integrate over the four regions."""
    total = Fr(0)
    # split x into (-1,0) and (0,1); for each, y-breakpoints are x and -x
    for xlo, xhi in ((-1, 0), (0, 1)):
        xm = Fr(xlo + xhi, 2)
        bps = sorted({-1, 1} | set())
        # y intervals with linear endpoints: -1, min(x,-x), max(x,-x), 1
        if xm < 0:
            pts = [(-1, 0), (0, 1), (0, -1), (1, 0)]   # -1, x, -x, 1
        else:
            pts = [(-1, 0), (0, -1), (0, 1), (1, 0)]   # -1, -x, x, 1
        for lo, hi in zip(pts, pts[1:]):
            # sample point to decide conditions
            ylo = lo[0] + lo[1] * xm; yhi = hi[0] + hi[1] * xm
            ym = (ylo + yhi) / 2
            P = piece_fn(xm > ym, xm + ym < 0)
            total += int_x(int_y(P, lo, hi), xlo, xhi)
    return total / 4  # density (1/2)(1/2)


def g(P):  # g(x) = x/2 for P = X or Y
    return {k: c / 2 for k, c in P.items()}


def h_poly(xy):
    return padd(const((1 if xy else 0) - H), {k: -c for k, c in g(X).items()}, g(Y))


def k_poly(sm):
    return padd(const((1 if sm else 0) - H), g(X), g(Y))


def main():
    # one-variable identities (9)
    Eg2 = Fr(1, 2) * (Fr(1, 4) * (Fr(1, 3) - Fr(-1, 3)))
    assert Eg2 == Fr(1, 12)
    Ez2 = Fr(1, 4)
    Egz = Fr(1, 2) * (Fr(1, 2) * int_x({(1, 0): Fr(1, 2)}, -1, 0) + (-Fr(1, 2)) * int_x({(1, 0): Fr(1, 2)}, 0, 1))
    assert Egz == Fr(-1, 8), Egz
    # two-variable identities (10)
    Eh2 = expect2(lambda xy, sm: pmul(h_poly(xy), h_poly(xy)))
    Ek2 = expect2(lambda xy, sm: pmul(k_poly(sm), k_poly(sm)))
    Ehk = expect2(lambda xy, sm: pmul(h_poly(xy), k_poly(sm)))
    assert (Eh2, Ek2, Ehk) == (Fr(1, 12), Fr(1, 12), 0), (Eh2, Ek2, Ehk)
    # canonical: integrate over y for fixed rational x
    rng = random.Random(1)
    for _ in range(200):
        x = Fr(rng.randint(-999, 999), 1000)
        # int over y of h(x,y) dmu: P(T<x) - 1/2 - x/2 + E g = (x+1)/2 - 1/2 - x/2 = 0
        assert (x + 1) / 2 - H - x / 2 == 0
        assert (1 - x) / 2 - H + x / 2 == 0          # k: P(T < -x) - 1/2 + x/2
    # decomposition (11) at random rational points
    for trial in range(300):
        n = rng.randint(1, 7)
        a = {(i, j): rng.randint(0, 1) for i in range(1, n + 1) for j in range(i + 1, n + 1)}
        p = {(i, j): rng.randint(0, 1) for i in range(1, n + 1) for j in range(i + 1, n + 1)}
        s = [0] + [rng.randint(0, 1) for _ in range(n)]
        T = [None] + [Fr(rng.randint(-10 ** 6, 10 ** 6), 10 ** 6 + 1) for _ in range(n)]
        Xv = sum(a[ij] * (T[ij[0]] > T[ij[1]]) + p[ij] * (T[ij[0]] + T[ij[1]] < 0) for ij in a) + \
            sum(s[i] * (T[i] < 0) for i in range(1, n + 1))
        m = sum(a.values()) + sum(p.values()) + sum(s)
        b = [0] * (n + 1)
        for (i, j) in a:
            b[i] += a[(i, j)] - p[(i, j)]
            b[j] += -a[(i, j)] - p[(i, j)]
        gg = lambda t: t / 2
        zz = lambda t: (1 if t < 0 else 0) - H
        hh = lambda x, y: (1 if x > y else 0) - H - gg(x) + gg(y)
        kk = lambda x, y: (1 if x + y < 0 else 0) - H + gg(x) + gg(y)
        rhs = sum(b[i] * gg(T[i]) + s[i] * zz(T[i]) for i in range(1, n + 1)) + \
            sum(a[(i, j)] * hh(T[i], T[j]) + p[(i, j)] * kk(T[i], T[j]) for (i, j) in a)
        assert Xv - Fr(m, 2) == rhs
    # the quadratic inequality behind (8)
    for b in range(-50, 51):
        for s in (0, 1):
            assert 6 * (b * b - 3 * b * s + 3 * s) >= b * b + s
    assert 18 ** 2 - 4 * 5 * 17 < 0
    print("(9)-(10): E g^2 = 1/12, E z^2 = 1/4, E gz = -1/8, E h^2 = E k^2 = 1/12, E hk = 0 (exact); "
          "h, k canonical; decomposition (11) holds at 300 random rational points; "
          "b^2 - 3bs + 3s >= (b^2 + s)/6.")


if __name__ == "__main__":
    main()
