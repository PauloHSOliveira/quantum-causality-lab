# Lean 4 formalization roadmap

Status: planned. No Lean theorem or build is yet checked.
The existing computer-assisted v0.3 result does not depend on Lean.
This work is a separate Phase 9; external specialist review (S8.7)
remains open and may proceed independently.

## Architecture

Keep the current Python certificate generators, numerical proposals,
exact arithmetic and archived evidence unchanged. Introduce a separate
formal/ Lean 4 + Mathlib project using Lake. Python can produce exact
certificate data; it must not be trusted to declare the Lean theorem
true. Lean must check the mathematical statements and the data-to-theorem
connection. A numerical optimizer is only a producer of candidates.

Use the official installation instructions
https://lean-lang.org/install/manual/ and Mathlib project guide
https://leanprover-community.github.io/install/project.html .
Select a mutually compatible stable Lean/Mathlib release at the first
implementation gate; pin the exact toolchain and resolved dependency
commit in lean-toolchain and lake-manifest.json. Do not silently track
master. Mathlib's Matrix.PosDef module provides matrix positivity
infrastructure; actual lemma names and imports must be confirmed against
the pinned version. No package is assumed installed now.

## Milestones

| ID | Target | Acceptance |
|---|---|---|
| F1 | Bootstrap formal/; rational margin, exact perturbation budget, trace arithmetic and finite history inventory | Clean Lake build; explicit theorem statements and checked proofs; record versions and dependency pins |
| F2 | General finite-dimensional dual-separation theorem | Prove infeasibility from weighted trace, affine equalities, positive blocks and strict scalar separation; no strong duality assumption |
| F3 | Exact PSD gate soundness | Prove Hermitian congruence, invertibility from strict positivity, row/column norm bound, dyadic enclosure perturbation and spectral slack; handle Gaussian integers with exact arithmetic |
| F4 | Algebraic promise lemmas | Prove affine-segment exclusion, quaternion quadratic rank/relations and constant-sum-of-squares polynomial rigidity; separate mathematical polynomial lemma from physical finite-query premise |
| F5 | Certificate checker and data bridge | Exact export of all 36 sectors, witness and RHS; prove checker soundness; verify data integrity and all acceptance inequalities using a scalable strategy |
| F6 | Model and coefficient correspondence | Formalize CP maps, Choi/links, positive-flow necessity, twirling, SU(2) basis, trace weights and exact coefficient construction; connect physical model to checker input |
| F7 | Operational corollaries | Diamond inequality, adaptive hybrid, target contraction and constructive upper bound; connect to the main theorem |

Start F1 with small rational theorems. For example, prove the actual
perturbation inequality

    64 * max(0, alpha - mu) + b < Delta
    implies Delta - 64 * max(0, alpha - mu) - b > 0,

then prove the exact archived margin and closed noise-radius inequalities.
These are limited arithmetic results, not a formalization of Result 1.
A finite enumeration of 65 labelled nodes is a further manageable goal.

F2/F3 are higher value than merely proving the reported scalar arithmetic:
the acceptance gate must be derived from the matrix predicates themselves,
not defined to be true whenever a report says "positive_verified".
A proof for the finite SDP that assumes the model reduction is a valid
conditional theorem and should be labelled as such. F6 is a separate,
substantial quantum-information formalization project, not a small
extension of scalar arithmetic.

## Trust boundary and evidence policy

- Use typed explicit hypotheses for unformalized results. Keep a registry
  identifying each assumption and its mathematical/source dependency.
  Never introduce a custom axiom asserting the desired exclusion.
- No sorry, admit or sorryAx in accepted proof targets. Check
  #print axioms on exported theorems; audit unexpected axioms.
  Ordinary Mathlib foundations (e.g. propext, Classical.choice,
  Quot.sound) are distinct from project-specific assumptions.
- Prefer kernel-checked proof terms and reflected computation with a
  proved checker. Avoid relying on native_decide/compiler trust for
  critical acceptance unless explicitly documented and justified.
- Pin Lean, Mathlib and dependencies. Archive build logs, source hashes,
  theorem names and the axiom audit. CI/local checks must fail if proof
  obligations are incomplete. A successful compilation alone is not
  sufficient if sorry or hidden axioms are present.
- Do not conflate proving a checker sound with checking the actual
  witness or proving the mapping from the witness to physical semantics.
  Hashes bind data provenance; they do not prove mathematical correctness.
- Large matrix arithmetic may require a verified efficient checker or
  chunked certificates rather than direct reduction of huge expressions
  inside Lean. Benchmark first; do not promise full 360-dimensional
  certificate verification until feasibility is measured.
- Report proof coverage by named obligations, not by line counts or an
  invented percentage of the physical theorem.

## Proposed source layout (not yet created)

    formal/
      lean-toolchain
      lakefile.toml
      lake-manifest.json
      QuantumCausality.lean
      QuantumCausality/
        Arithmetic.lean
        History.lean
        DualSeparation.lean
        Congruence.lean
        Promise.lean
        Certificate/
        Model/

Initial F1 deliverable: compile the pinned project with no placeholders,
prove a small set of exact rational and finite combinatorial statements,
record #print axioms output and run the build locally. Only after this
gate may we describe those particular lemmas as machine-checked.

No claim of complete formalization, external review or novelty follows
from the roadmap or a future successful F1 build.
