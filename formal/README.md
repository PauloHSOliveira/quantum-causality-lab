# F1 — Lean 4 foundation

Status: implementation awaiting the first local build. This project does not
change the Python certificate or claim machine-checked switch exclusion.

Lean is pinned to v4.34.0. Mathlib v4.34.0 resolves to commit
5ed2965256430c3649e86755f9576b54eca72435; its lean-toolchain agrees.
Lake must generate the transitive lockfile on the first local setup.
Archive that generated lake-manifest.json; do not regenerate it casually.

Install elan (https://lean-lang.org/install/), then from repository root:

```bash
cd formal
lake update
lake exe cache get
python3 verify_f1.py --output ../evidence/f1-lean-foundation
```

The first dependency resolution and cache download need network access.
Do not use a fresh Mathlib master checkout. The audit records Lean and Lake
versions, the dependency revisions and actual checkout state, source and
log hashes, and the axiom list for each of the twenty exported theorems.
Use a fresh output directory for every retry; preserve any failed logs.
The audit requires tracked proof edits to be committed first and allows
the generated, initially untracked manifest.

Expected: F1_LEAN_FOUNDATION_PASS, 20 theorems, no unexpected axioms.
Submit lake-manifest.json and the generated evidence directory after
successful local execution. The audit uses kernel-checked proofs (no
native evaluation shortcut for these claims).

## Proof obligations

Arithmetic.lean: exact archived separation margin identity and strict
lower bound; positive archived spectral slack as a scalar; general scalar
perturbation budget; adjusted slack algebra; fixed-shift example; closed
noise radius and lower-bound arithmetic; terminal trace given its recursion.

History.lean: independent recursive labelled/type history enumeration,
level counts, terminal orders, node and edge counts, zero-edge arithmetic,
and exhaustive finite projection/canonical lift checks. The count of
canonical edges is the count of type edges; the finite lift check supports
the interpretation. No general instrument semantics or fibre aggregation
theorem is proved at this stage.

Audit.lean: explicitly prints axioms for every exported theorem. The local
runner accepts only the ordinary foundational Mathlib axiom names
propext, Classical.choice and Quot.sound (or no axioms). The source guard
is supplementary, not a substitute for kernel checking and axiom inspection.

The archive constants are copied from the pinned S8.4b, S8.6b and S8.2
reports at main e42fd66e8399775694940a234e1a1e82ae14b94a. F1 checks their
arithmetic, not the matrix or quantum premises establishing them.
See ../docs/LEAN4-FORMALIZATION-ROADMAP.md for F2 onward.
