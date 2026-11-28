"""Section 4: the cut inequality and the degree bound for classical ideals.

  * Lemma 4.1, M^3 <= (9/2) S B, for every ordered simple graph on <= 7 vertices
    (2^21 graphs) and for random larger graphs; also F_k - F_{k-1} = beta_k and S = sum of spans;
  * for every nonempty lower ideal of A_{n-1} (n <= 11), B_n, C_n (n <= 8), D_n (4 <= n <= 8):
    the graph Gamma_J is simple and satisfies (22) [M = 2 m2, B_Gamma = 2B, max degree = delta];
    every edge has the stated span; M >= r^2/32 (Lemma 4.2), r^5 <= 18 * 32^3 * m2 * B (23),
    delta <= 2r; and the ratio (delta+1)^2 / v^(4/5) is reported (Proposition 4.3 says it is bounded).

Usage: python3 check_graph.py
"""

import random
from fractions import Fraction

import roots
from common import classical_data, quantities


def cut_data(N, edges):
    F = [0] * (N + 1)
    beta = [0] * (N + 1)
    for (i, j) in edges:
        beta[i] += 1; beta[j] -= 1
        for k in range(i, j):
            F[k] += 1
    # F_k for k = 0..N with F_0 = 0: here F[k] counts edges with i <= k < j (1-based vertices)
    Fk = [0] + [F[k] for k in range(1, N + 1)]
    for k in range(1, N + 1):
        assert Fk[k] - Fk[k - 1] == beta[k]
    S = sum(Fk)
    assert S == sum(j - i for i, j in edges)
    return max(Fk), S, sum(x * x for x in beta[1:])


def lemma41():
    count = 0
    for N in range(2, 8):
        pairs = [(i, j) for i in range(1, N + 1) for j in range(i + 1, N + 1)]
        for mask in range(1, 1 << len(pairs)):
            edges = [pairs[k] for k in range(len(pairs)) if (mask >> k) & 1]
            M, S, B = cut_data(N, edges)
            assert 2 * M ** 3 <= 9 * S * B, (N, edges)
            count += 1
    rng = random.Random(7)
    for _ in range(3000):
        N = rng.randint(8, 60)
        dens = rng.random()
        edges = [(i, j) for i in range(1, N + 1) for j in range(i + 1, N + 1) if rng.random() < dens]
        if edges:
            M, S, B = cut_data(N, edges)
            assert 2 * M ** 3 <= 9 * S * B
            count += 1
    print(f"Lemma 4.1: M^3 <= (9/2) S B for {count} ordered graphs (all on <= 7 vertices, plus random).")


def gamma(labels, mask, n):
    """Edges of Gamma_J in positions 1..2n (vertex -i at n-i+1, vertex i at n+i)."""
    pos = lambda u: n + u if u > 0 else n + u + 1
    edges = []
    for k, L in enumerate(labels):
        if not (mask >> k) & 1:
            continue
        if L[0] == "d":
            _, i, j = L
            new = [(pos(i), pos(j)), (pos(-j), pos(-i))]
            assert all(b - a == j - i for a, b in new)
        elif L[0] == "s":
            _, i, j = L
            new = [(pos(-j), pos(i)), (pos(-i), pos(j))]
            assert all(b - a == i + j - 1 for a, b in new)
        else:
            continue
        edges += new
    assert len(set(edges)) == len(edges), "not simple"
    return edges


def lemma42():
    worst_cut = None
    worst_r5 = Fraction(0)
    worst_prop = 0.0
    total = 0
    cases = [("A", n) for n in range(2, 12)] + [(t, n) for t in "BC" for n in range(1, 9)] + \
            [("D", n) for n in range(4, 9)]
    for t, n in cases:
        pos, simple, labels, co = classical_data(t, n)
        for mask in roots.ideals(co):
            if not mask:
                continue
            q = quantities(labels, mask, n)
            total += 1
            edges = gamma(labels, mask, n)
            if q["m2"] == 0:
                assert q["delta"] == 0
            else:
                N = 2 * n
                M, S, BG = cut_data(N, edges)
                deg = [0] * (N + 1)
                for a, b in edges:
                    deg[a] += 1; deg[b] += 1
                assert len(edges) == 2 * q["m2"] and BG == 2 * q["B"] and max(deg) == q["delta"]
                r = max(b - a for a, b in edges)
                assert 32 * M >= r * r, (t, n, mask)
                ratio = Fraction(M, r * r)
                worst_cut = ratio if worst_cut is None or ratio < worst_cut else worst_cut
                assert r ** 5 <= 18 * 32 ** 3 * q["m2"] * q["B"]
                worst_r5 = max(worst_r5, Fraction(r ** 5, q["m2"] * q["B"]))
                assert q["delta"] <= 2 * r
            worst_prop = max(worst_prop, (q["delta"] + 1) ** 2 / float(q["v"]) ** 0.8)
    print(f"Lemma 4.2 / Proposition 4.3 on {total} classical ideals: (22) holds, Gamma_J is simple, "
          f"spans as stated; min M/r^2 = {float(worst_cut):.3f} (>= 1/32); "
          f"max r^5/(m2 B) = {float(worst_r5):.2f} (<= 18*32^3); delta <= 2r; "
          f"max (delta+1)^2/v^(4/5) = {worst_prop:.2f}.")


if __name__ == "__main__":
    lemma41()
    lemma42()
