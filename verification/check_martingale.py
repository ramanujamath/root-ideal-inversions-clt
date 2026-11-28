"""Section 3 (Proposition 3.1): Monte Carlo sanity check of the martingale bounds.

For a selection of lower ideals in types A, B, C, D, sample T uniformly in (-1,1)^n and
compute exactly (given T) the martingale differences D_i and the predictable quadratic
variation Q = sum_i E(D_i^2 | T_1..T_{i-1}); the conditional expectation is an integral
of a piecewise quadratic function of one variable, computed exactly by Simpson's rule on
each piece. We check:
  * |D_i| <= delta + 1 always, and sum_i D_i = X - m/2 always;
  * the sample mean of Q agrees with v (EQ = v) within sampling error;
  * the sample variance of Q and the sample value of sum_i E D_i^4 respect the explicit
    constants of the proof: Var Q <= (24 delta + 32 delta^2) v and sum E D_i^4 <= (delta+1)^2 v.
This is a numerical illustration, not a proof.

Usage: python3 check_martingale.py
"""

import random
import statistics

import roots
from common import arrays, classical_data, quantities


def fpart(b, s, y):
    return b * y / 2 + s * ((1 if y < 0 else 0) - 0.5)


def Hval(a, p, x, y):
    out = 0.0
    if a:
        out += (1 if x > y else 0) - 0.5 - x / 2 + y / 2
    if p:
        out += (1 if x + y < 0 else 0) - 0.5 + x / 2 + y / 2
    return out


def D_and_Q(n, a, p, s, b, T):
    Ds = []
    Q = 0.0
    for i in range(1, n + 1):
        prev = [(j, a.get((j, i), 0), p.get((j, i), 0)) for j in range(1, i) if a.get((j, i)) or p.get((j, i))]

        def integrand(y):
            val = fpart(b[i], s[i], y) + sum(Hval(aj, pj, T[j], y) for j, aj, pj in prev)
            return val * val
        bps = sorted({-1.0, 1.0, 0.0} | {T[j] for j, _, _ in prev} | {-T[j] for j, _, _ in prev})
        tot = 0.0
        for lo, hi in zip(bps, bps[1:]):
            if hi <= lo:
                continue
            eps = (hi - lo) * 1e-12
            l2, h2 = lo + eps, hi - eps
            mid = (l2 + h2) / 2
            tot += (h2 - l2) / 6 * (integrand(l2) + 4 * integrand(mid) + integrand(h2))
        Q += tot / 2
        Ds.append(fpart(b[i], s[i], T[i]) + sum(Hval(aj, pj, T[j], T[i]) for j, aj, pj in prev))
    return Ds, Q


def main():
    rng = random.Random(3)
    picks = []
    for t, n in [("A", 9), ("B", 6), ("C", 6), ("D", 6)]:
        pos, simple, labels, co = classical_data(t, n)
        ids = [m for m in roots.ideals(co) if m]
        full = max(ids, key=lambda m: bin(m).count("1"))
        picks += [(t, n, labels, full)] + [(t, n, labels, rng.choice(ids)) for _ in range(3)]
    for t, n, labels, mask in picks:
        q = quantities(labels, mask, n)
        a, p, s = q["a"], q["p"], q["s"]
        b, v, d = q["b"], float(q["v"]), q["delta"]
        Qs = []
        D4 = 0.0
        K = 3000
        for _ in range(K):
            T = [None] + [rng.uniform(-1, 1) for _ in range(n)]
            Ds, Q = D_and_Q(n, a, p, s, b, T)
            assert all(abs(x) <= d + 1 + 1e-9 for x in Ds)
            Xv = sum((T[i] > T[j]) for (i, j) in a) + sum((T[i] + T[j] < 0) for (i, j) in p) + \
                sum(s[i] * (T[i] < 0) for i in range(1, n + 1))
            assert abs(sum(Ds) - (Xv - q["m"] / 2)) < 1e-9
            Qs.append(Q)
            D4 += sum(x ** 4 for x in Ds)
        mQ = statistics.fmean(Qs)
        vQ = statistics.pvariance(Qs)
        se = (vQ / K) ** 0.5
        assert abs(mQ - v) < 5 * se + 1e-9, (t, n, mQ, v)
        assert vQ <= (24 * d + 32 * d * d) * v
        assert D4 / K <= (d + 1) ** 2 * v
        print(f"{t}{n} ideal of size {q['m']:2d}: v = {v:7.3f}, mean Q = {mQ:7.3f}, Var Q = {vQ:7.3f} "
              f"(bound {(24 * d + 32 * d * d) * v:8.1f}), sum E D^4 = {D4 / K:7.2f} (bound {(d + 1) ** 2 * v:8.1f})")


if __name__ == "__main__":
    main()
