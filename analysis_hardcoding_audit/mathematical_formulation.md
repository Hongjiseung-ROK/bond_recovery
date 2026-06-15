# Mathematical formulation of the FChk → SMILES recovery method

## Problem

Given, from a Gaussian FChk (file **contents** only):

- atoms `Z = (Z_1,…,Z_n)` and coordinates `R_i ∈ ℝ³`,
- total charge `Q ∈ ℤ`, spin multiplicity `M ∈ ℕ`,
- the SCF density `P` and (open-shell) spin density `Pˢ`,
- a reconstructed AO overlap `S` (from MO coefficients, `CᵀSC = I`),
- the AO→atom map,

derive the electronic evidence

- **Mayer bond order** for each atom pair `(i,j)`:
  `W_ij = Σ_{μ∈i, ν∈j} (PS)_{μν}(PS)_{νμ} + (PˢS)_{μν}(PˢS)_{νμ}`
  (the standard total+spin convention; for closed shells the second term is 0),
- **geometry score** `D_ij = ‖R_i − R_j‖ / (r_cov(Z_i)+r_cov(Z_j))`,
- the optional FChk connection table `G_F = {(i,j) ↦ b^F_ij}` (IBond/RBond).

**Output:** a molecular graph `G=(V,E)`, formal bond orders `b_ij ∈ {1,2,3}`
(aromaticity perceived afterwards), radical electrons `r_i`, and a canonical
SMILES `S`. No filename, molecule name, or reference is in scope.

## Decision variables and constraints

Candidate edge set `E_c = {(i,j) : W_ij > τ} ∪ {(i,j): D_ij ≤ s} ∪ dom(G_F)`
with `τ = 0.15`, `s = 1.30`. For each `e ∈ E_c` a bond order
`b_e ∈ A(e) ⊆ {0,1,2,3}` where the **allowed set is pruned by electronic
evidence**:

```
A(e) ⊇ {1}            if W_e > 0.15            (a bond may be present)
A(e) ⊇ {2}            if W_e > 1.30            (multiple-bond candidate)
A(e) ⊇ {3}            if W_e > 2.30
A(e) ⊇ {0}            if W_e < 0.70            (edge may be absent)
A(e) = {0,1,2,3}      if W_e is unavailable    (let valence decide)
```

A candidate assignment `b` is **feasible** iff:

1. **Valence:** `Σ_{j} b_ij ≤ V(Z_i)` for all `i` (V from a fixed main-group table).
2. **Charge:** the sanitized molecule's total formal charge equals `Q`.
3. **Multiplicity / radicals:** the number of unpaired electrons implied by the
   valence deficit equals `M − 1`; an unbonded H contributes a stray radical.
4. **Sanitization:** RDKit `SanitizeMol` succeeds (valence model, kekulization,
   aromatic perception).
5. **Formula** is preserved by construction (atoms are fixed; only edges vary).

## Objective and ranking

Among feasible assignments, minimise disagreement with the evidence:

```
cost(b) = Σ_{e: b_e>0} |b_e − t(W_e)|                 (electronic agreement)
        + ½ Σ_{e∈dom(G_F): b^F_e∉{1.5}} |b_e − round(b^F_e)|   (soft IBond prior)
        + 0.001·|{e: b_e>0}|                          (parsimony tie-break)
```
where `t(W)=3 if W>2.30, 2 if W>1.30, else 1`. The IBond term is a **soft prior**,
never a hard constraint (it is wrong for e.g. ethene). Feasible assignments are
deduplicated by canonical SMILES; the lowest-cost SMILES is returned, with the
full ranked list retained.

## Search

If `∏_e |A(e)| ≤ 2·10⁵`, the feasible set is enumerated exactly (small/medium
molecules). Otherwise a greedy descent assigns the highest allowed order
respecting remaining valence, ordered by `W_e` (large molecules); this is flagged
`greedy_capped` and its result is only trusted when validated.

## Aromaticity, charges, radicals, ties

- **Aromaticity** is never assigned directly; the search builds an integer-order
  (Kekulé) graph and RDKit perceives aromaticity on sanitization. Equivalent
  Kekulé forms collapse to one canonical SMILES.
- **Radicals** are placed on heavy atoms by descending valence deficit, capped at
  `M−1` (a labeled assumption ⇒ never PASS_FULL on its own).
- **Formal charges** are not introduced heuristically; an assignment is feasible
  only if the sanitized total charge already equals `Q` (so genuinely charged
  species such as S8²⁻ fail rather than being forced — see medium results).
- **Non-uniqueness** is detected: if the top two distinct SMILES tie in cost the
  result is labeled PARTIAL rather than forcing a single answer.

## Why this is (and is not) mathematically elegant

**Elegant / general:**
- It is a single **constrained combinatorial optimisation** — feasibility =
  {valence, charge, multiplicity, sanitization}; objective = agreement with a
  physical observable (Mayer) — with **no molecule-specific logic**.
- All inputs are **permutation-covariant** (functions of `Z,R,P,S` only), so the
  output is invariant to atom reordering — verified 30/30.
- It uses **references only for validation**, never for construction — verified by
  filename-blinding (30/30 identical) and by `M5 ≡ M6`.
- It **degrades gracefully**: removing IBond keeps full accuracy (Mayer carries
  the order); removing Mayer drops accuracy (geometry alone loses stretched/weak
  bonds). So success is attributable to a physical quantity, not to a lookup.
- It **detects non-uniqueness** and **refuses to hallucinate** charged/carbene
  cases its valence model cannot represent.

**Heuristic / empirical:**
- The Mayer band edges `{0.15, 0.70, 1.30, 2.30}` and the covalent-radius scale
  `1.30` are empirical constants. They are *not* a final decision threshold — the
  constraints make the decision — which is why accuracy is flat across
  `τ ∈ [0.05, 0.50]` (threshold-sensitivity test). They affect only candidate
  generation/pruning and search size.
- The **valence table** `V(Z)` and RDKit's organic valence model are
  cheminformatics conventions; they are exactly what excludes hypervalent/charged
  S and divalent-carbon (carbene) species.
- Radical placement by valence deficit is a heuristic (hence PASS_ASSUMPTION).

**Verdict:** the *core* (constrained graph search over Mayer evidence) is a
well-posed, general, identity-free optimisation — publishable as a method. The
*formal-order/charge/radical layer* is standard cheminformatics with a few
empirical constants, robust but not first-principles. The method is best
described as a **physically-grounded constrained-optimisation pipeline**, not a
closed-form theorem.
