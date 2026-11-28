# Audit notes

This audit compares the revised manuscript with the draft `Root_Ideal_Inversions.pdf` (12 pages).

## Verdict

**I found no mathematical error.** I checked every step by hand:
- Lemma 2.1: the sign criteria and the type-D parity flip.
- Lemma 2.2: the Hoeffding-type decomposition, the moments, and the inequality 5b² − 18b + 17 ≥ 0.
- Proposition 3.1: the martingale, the expansion of Q, and the bounds on R_j, U_j and C_jk via ‖A‖_op ≤ δ.
- Lemmas 4.1 and 4.2: the cut inequality, the graph Γ_J and its spans and signed degrees, and both cases of the cut bound, including the B/C/D root expansions.
- Proposition 4.3.
- The product argument in Section 5.

Every finite or algebraic claim was also tested numerically; see `verification/` and README.md. All checks pass.

The references were checked against their sources:
- Meier–Stump: Theorem 2.6 is the CLT for antichains, Theorem 2.9 is for d-inversions, and Theorem 3.1 is the covariance formula. The open question ("Do sequences of order ideals of increasing cardinality always have a central limit?") is at the end of their Section 2.2.

## Points corrected or clarified in the revision

1. **Classification citation.** The draft cites "[6, Section 2.1]" (Meier–Stump) for the classification of irreducible root systems. That section does not state the classification; it works through types A and B only. The revision cites Humphreys, *Reflection Groups and Coxeter Groups*, §2.10.
2. **Lemma 2.1.** The draft asserts the sign criteria for w(e_j − e_i), w(e_i + e_j) and w(e_i) without proof. The revision adds a one-line justification: the functional λ(e_k) = k is positive exactly on the positive roots, and λ(w(e_i)) = π_i.
3. **Location of the Meier–Stump question.** It is at the end of their Section 2.2, not "Section 2".
4. **Remark 3.2.** The revision adds why the bound fails for this selection: δ = n − 1 is comparable to √v.
5. **Overloaded symbols.**
   - B meant both type B and Σ b_i²; the sum is now Λ.
   - M meant the maximum cut, the edge count M_Γ and M₀; these are now 𝓜, e_Γ and N_A.
   - `\ht` is renamed (it clashed with a TeX primitive).
6. **Definitions.** Root systems, simple systems, irreducibility, signed permutations, canonical kernels, filtrations and martingale differences, operator and Frobenius norms, and cut profiles are now defined before they are used. The classical realizations are collected in one table.
7. **Small corrections.** The address now reads "Phase II" instead of "Phi II", and the AI-use statements are merged and updated.

## Not checked

- The martingale CLT (Heyde–Brown–Haeusler, fourth-moment form) is used as cited.
- The Fan–Su and Dörr references could not be checked in detail.
- E₇ and E₈ are not enumerated by the scripts. The proof only uses that the exceptional types form a finite list.
