"""Helpers shared by the checks: the comparison statistic (4) and the quantities (5)-(6)."""

from fractions import Fraction

import roots


def classical_data(t, n):
    pos, simple = roots.classical(t, n)
    labels = sorted(pos, key=lambda L: (sum(roots.coords(pos[L], simple)), L))
    co = [roots.coords(pos[L], simple) for L in labels]
    assert all(all(c >= 0 for c in x) for x in co), "a listed positive root is not a nonnegative combination"
    return pos, simple, labels, co


def comparison_indicators(labels, vals):
    """Indicators of (4) for 'signed values' vals[1..n] (vals[0] unused)."""
    out = []
    for L in labels:
        if L[0] == "d":
            _, i, j = L
            out.append(1 if vals[i] > vals[j] else 0)
        elif L[0] == "s":
            _, i, j = L
            out.append(1 if vals[i] + vals[j] < 0 else 0)
        else:
            out.append(1 if vals[L[1]] < 0 else 0)
    return tuple(out)


def arrays(labels, mask, n):
    a = {}; p = {}; s = [0] * (n + 1)
    for k, L in enumerate(labels):
        if not (mask >> k) & 1:
            continue
        if L[0] == "d":
            a[(L[1], L[2])] = 1
        elif L[0] == "s":
            p[(L[1], L[2])] = 1
        else:
            s[L[1]] = 1
    return a, p, s


def quantities(labels, mask, n):
    """m2, l, m, b_i, B, delta_i, delta and the variance formula (7)."""
    a, p, s = arrays(labels, mask, n)
    m2 = len(a) + len(p)
    l = sum(s)
    b = [0] * (n + 1)
    deg = [0] * (n + 1)
    for (i, j) in a:
        b[i] += 1; b[j] -= 1; deg[i] += 1; deg[j] += 1
    for (i, j) in p:
        b[i] -= 1; b[j] -= 1; deg[i] += 1; deg[j] += 1
    B = sum(x * x for x in b)
    v = Fraction(m2 + sum(b[i] ** 2 - 3 * b[i] * s[i] + 3 * s[i] for i in range(1, n + 1)), 12)
    return dict(a=a, p=p, s=s, m2=m2, l=l, m=m2 + l, b=b, B=B, deg=deg, delta=max(deg), v=v)
