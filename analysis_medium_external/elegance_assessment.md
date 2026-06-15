# Elegance assessment

Answers grounded in `../analysis_hardcoding_audit/` (invariance/ablation/threshold
CSVs) and this directory's medium-scale results.

1. **Free of molecule-specific hardcoding?** **Yes.** The prediction path
   (`blind_recovery.predict`) contains no molecule names, formulas, or
   identity branches (enforced by a source-scanning test). The only constants are
   universal (covalent radii, valence table) or empirical bands (Mayer edges).

2. **Invariant to atom ordering?** **Yes — 30/30** molecules give identical
   canonical SMILES under random atom permutations (3 seeds each).

3. **Invariant to filenames?** **Yes — 30/30** identical when the file is copied
   to a random UUID name; `predict()` never receives a path.

4. **References used only for validation?** **Yes.** References (Rzepa `opt.cml`,
   unambiguous names) are loaded only after predictions are written. `M5_full_hybrid`
   and `M6_hybrid_blind` are byte-identical in result (ref-match 1.00 both).

5. **Well-defined constrained graph problem?** **Yes.** Feasibility = {valence,
   charge, multiplicity, RDKit sanitization}; objective = agreement with Mayer +
   soft IBond prior + parsimony. See `../analysis_hardcoding_audit/mathematical_formulation.md`.

6. **Constraints chemically/mathematically justified?** **Mostly.** Valence,
   charge, multiplicity, and formula conservation are exact chemical constraints;
   Mayer is a genuine electronic observable. The valence table and RDKit organic
   model are conventions (they correctly exclude carbenes/hypervalent S).

7. **Which constants are empirically tuned?** Mayer band edges
   `{0.15, 0.70, 1.30, 2.30}` and geometry scale `1.30`. They were **not tuned on
   the test set**: ref-match is flat (1.00) for candidate threshold `τ∈[0.05,0.50]`,
   so the result is not a hidden single threshold.

8. **Exposes non-uniqueness?** **Yes.** Tied top candidates → PARTIAL; the full
   ranked candidate list is retained (`n_candidates`). No forced unique answers.

9. **Degrades gracefully without IBond/RBond?** **Yes — no degradation.**
   `M7_hybrid_no_ibond` ref-match = **1.00** (= full hybrid). IBond is a
   convenience prior, not load-bearing.

10. **Degrades gracefully without Mayer?** **Runs, but loses accuracy.**
    `M8_hybrid_no_mayer` ref-match drops to **0.80**; the audit ablation shows
    valid-rate falling from 1.0 to 0.8 (stretched/weak bonds lost). Mayer is the
    load-bearing electronic signal.

11. **What drives success — IBond/RBond, Mayer, geometry, or valence?**
    Ranked by ablation impact: **(1) the valence/charge/multiplicity constraints**
    (they convert evidence into a unique formal graph and reject impossible
    cases), **(2) Mayer** (the electronic observable that supplies correct
    candidate edges and orders, incl. double/aromatic and stretched bonds),
    then geometry (helps when present), then IBond/RBond (dispensable).

12. **Publishable as a general method or only a pipeline?** It is a **general,
    identity-free, physically-grounded constrained-optimisation method** for the
    organic main-group regime — defensible as a method, with honest, well-characterised
    failure classes (carbenes, charged/hypervalent S, metals). It is **not** a
    closed-form theorem, and its formal-order layer relies on standard
    cheminformatics conventions. Best framed as: *"Mayer-evidence-driven,
    valence-constrained molecular graph recovery from wavefunction checkpoints,"*
    with a clearly stated applicability domain.
