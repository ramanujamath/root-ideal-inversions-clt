"""Lemmas 2.1 and 2.2: the comparison model and the mean/variance formulas.

For A_{n-1} (n <= 6), B_n and C_n (n <= 4) and D_n (n = 4, 5):
  * the listed positive roots are nonnegative integer combinations of the listed simple
    roots, and the number of lower ideals is the known Catalan number of the type;
  * Lemma 2.1: the joint law of ALL positive-root inversion indicators under the Weyl
    group (computed by letting signed permutations act on the root vectors) equals the
    joint law of the comparison indicators (4) under a uniform (signed) permutation;
    for type D the comparison model uses all signed permutations;
  * Lemma 2.2: for every lower ideal, E X = m/2 and Var X equals (7) exactly
    (Fractions), and the inequalities (8) hold. Also for every subset when the type is small.
Also Remark 3.2: selecting e_j - e_1 (2 <= j <= n) in type A gives a uniform variable.

Usage: python3 check_model.py
"""

from collections import Counter
from fractions import Fraction
from math import comb, factorial
from itertools import permutations, product

import roots
from common import classical_data, comparison_indicators, quantities


def catalan_ideals(t, n):
    if t == "A":
        return comb(2 * n, n) // (n + 1)          # A_{n-1}: Catalan(n)
    if t in "BC":
        return comb(2 * n, n)
    return comb(2 * n, n) - comb(2 * n - 2, n - 1)  # D_n


def weyl_indicator_law(t, n, pos, labels):
    neg = {tuple(-x for x in v) for v in pos.values()}
    law = Counter()
    for pi in roots.classical_weyl(t, n):
        law[tuple(1 if roots.act(pi, pos[L]) in neg else 0 for L in labels)] += 1
    return law


def model_law(t, n, labels):
    law = Counter()
    for perm in permutations(range(1, n + 1)):
        signs_iter = [(1,) * n] if t == "A" else product((1, -1), repeat=n)
        for signs in signs_iter:
            vals = [0] + [s * p for s, p in zip(signs, perm)]
            law[comparison_indicators(labels, vals)] += 1
    return law


def moments(law, mask):
    tot = sum(law.values())
    E = Fraction(0); E2 = Fraction(0)
    for vec, c in law.items():
        x = sum(vec[k] for k in range(len(vec)) if (mask >> k) & 1)
        E += c * x; E2 += c * x * x
    E /= tot; E2 /= tot
    return E, E2 - E * E


def main():
    cases = [("A", n) for n in range(2, 7)] + [("B", n) for n in range(1, 5)] + \
            [("C", n) for n in range(1, 5)] + [("D", 4), ("D", 5)]
    for t, n in cases:
        pos, simple, labels, co = classical_data(t, n)
        ids = roots.ideals(co)
        assert len(ids) == catalan_ideals(t, n), (t, n, len(ids))
        W = weyl_indicator_law(t, n, pos, labels)
        M = model_law(t, n, labels)
        if t == "D":
            assert M == Counter({k: 2 * c for k, c in W.items()}), (t, n)
        else:
            assert M == W, (t, n)
        nsub = 0
        masks = ids[1:] if len(labels) > 12 else range(1, 1 << len(labels))
        for mask in masks:
            E, V = moments(W, mask)
            q = quantities(labels, mask, n)
            assert E == Fraction(q["m"], 2), (t, n, mask)
            assert V == q["v"], (t, n, mask, V, q["v"])
            assert q["v"] >= Fraction(q["m2"] + q["B"] + q["l"], 72) >= Fraction(q["m"], 72)
            assert q["m2"] <= 12 * q["v"]
            nsub += 1
        what = "ideals" if len(labels) > 12 else "subsets"
        print(f"{t}{n if t != 'A' else n - 1}: |W| = {sum(W.values())}, {len(ids)} ideals; "
              f"Lemma 2.1 law identity holds; (7)-(8) hold for all {nsub} nonempty {what}.")
    # Remark 3.2
    for n in range(2, 8):
        law = Counter()
        for perm in permutations(range(1, n + 1)):
            law[sum(1 for j in range(2, n + 1) if perm[0] > perm[j - 1])] += 1
        assert set(law.values()) == {factorial(n) // n} and set(law) == set(range(n))
    print("Remark 3.2: selecting e_j - e_1 (2 <= j <= n) gives X uniform on {0,...,n-1} (n <= 7).")


if __name__ == "__main__":
    main()
