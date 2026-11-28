# Gaussian limits for inversions indexed by root-poset ideals


Let J be a nonempty lower ideal in the positive root poset of a finite reduced crystallographic
root system, and let X_J count the roots of J that a uniformly random Weyl group element sends to
negative roots. When J is the set of simple roots, X_J counts descents. When J is the set of all
positive roots, it counts inversions. The paper proves

  d_K( (X_J − |J|/2) / sqrt(Var X_J), N(0,1) ) ≤ C |J|^(−1/25)

with an absolute constant C. So these counts are asymptotically normal if and only if |J| → ∞.
This answers the question of Meier and Stump (EJP 2023, end of §2.2) about order ideals.

The proof has four steps:
- Write X_J in the classical types as a function of independent uniform variables.
- Bound the distance to normal by a martingale CLT in terms of the largest coordinate degree δ.
- Use the ideal property and a cut inequality for ordered graphs to show that (δ+1)² ≤ C v^{4/5}.
- Extend to exceptional types and to direct products.

## Contents

| Path | What it is |
|---|---|
| `manuscript/root_ideal_inversions.tex` / `.pdf` | Revised paper (10 pages) |
| `verification/` | Python checks (standard library only) |
| `verification/run_all_output.txt` | Output of the latest full run |
| `AUDIT.md` | Audit notes |

## Verification

```bash
cd verification
python3 run_all.py        # about one minute
```

| Script | What it checks |
|---|---|
| `check_model.py` | Lemma 2.1: in A₁–A₅, B₁–B₄, C₁–C₄, D₄, D₅, the joint law of all inversion indicators (Weyl group acting on root vectors) equals the law of the comparison model. Ideal counts match the Catalan numbers of each type. Lemma 2.2: E X = m/2 and the exact variance formula (2.5) for every ideal, and for every subset in small types, plus inequality (2.6). Remark 3.2 |
| `check_kernels.py` | Exact rational integrals (2.7)–(2.8); the decomposition (2.9) at random rational points |
| `check_graph.py` | Lemma 4.1 for all ordered graphs on ≤ 7 vertices (about 2.1 million) and random larger graphs. For all 130,469 classical ideals (A up to rank 10, B/C up to rank 8, D up to rank 8): the identities (4.2), M ≥ r²/32, r⁵ ≤ 18·32³ m₂Λ, and δ ≤ 2r |
| `check_martingale.py` | Monte Carlo illustration of Proposition 3.1 (E Q = v, Var Q and Σ E D⁴ within the proof's explicit constants) |
| `check_exceptional.py` | G₂, F₄, E₆: every ideal; E X = m/2, symmetric law, Var ≥ m²/(2\|W\|). Also checks that the Section 2 coordinates agree with root posets built from Cartan matrices |

## Building the PDF

```bash
cd manuscript && latexmk -pdf root_ideal_inversions.tex
```
