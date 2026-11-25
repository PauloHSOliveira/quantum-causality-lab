# Response to the first adversarial review — manuscript v0.2

25 November 2026 — draft for human author approval

This is a response to the project's internal adversarial review of v0.1,
not a response to a journal-appointed referee or evidence of peer review.
We appreciate the specific criticisms and revise the claims, mathematical
exposition and computational evidence accordingly. The oracle model and
archived witness are unchanged. No priority or independent external
validation is claimed.

## Major comments

### 2.1 — Reproducibility

**Response: internal reproduction and final-suite gate completed; external reproduction remains open.**

S8.1 provides a fresh environment record, version-pinned requirements,
numeric library configuration, package inventory, pip checks, full test
XML, worker logs, provenance and manifest. The original historical
environment could not be retrospectively recovered; the new environment
is documented rather than represented as identical to it. The recovered
run preserves the old manifest, the single recorded worker-log difference,
and the stages reused or rerun. Three fresh certificate runs (96-bit and
160-bit original, 96-bit reference) verified 108/108 sectors and reproduced
the archived rational separation endpoints. No optimizer ran.

The 939-test suite (936 passes, three pre-existing optional-backend skips)
ran at the S8.1 execution commit. The recovery tests ran separately, as
did the subsequent S8.2–S8.4b tests. The final consolidated suite on execution commit `5a8a4ba14f69bd7f173ce92235fd3d539731441e` collected 1,007 tests, with 1,004 passes, three historical optional-backend skips, zero failures/errors and three recorded CVXPY warnings (164.05 s). S805_FINAL_SUITE_AUDIT_PASS confirms all required test identities and unchanged proof/test sources. The complete test evidence and hash inventory are archived in `evidence/s805-final-suite/`. The updated timing table uses the fresh logged runs,
not the unavailable original worker logs.

The verify-only command checks package integrity and recorded endpoint
conditions; the fresh reproduction commands reconstruct the certificate.
Different preconditioner proposals are permissible; the exact acceptance
inequalities, not identical floating outputs, are required. The sampled
RSS watchdog is explicitly not a hard memory cap. S8.4b provides an
internal arithmetic path without FLINT. It is not a tool or reviewer
outside the project, so the requested external replication remains open.

**Changes:** manuscript Sections 6.1–6.2; supplement Sections 1–3, 7, 9–11.

### 2.2 — Independence of implementations

**Response: arithmetic dependency reduced, external independence not established.**

We agree that the original two paths share FLINT/Arb, the witness,
rotation inventory, mathematical model and basis phase convention.
We retain the original phase-alignment failure and retry. Reproducing
a certificate for the same witness is the intended experiment; a different
witness is not necessary for verification but would be an additional
scientific result.

S8.4a verifies positivity of the same shifted matrices by integer
congruence, conditional on FLINT-generated enclosures. S8.4b reconstructs
the rotation-channel, spin, causal, link and RHS arithmetic on an 80-bit
integer grid and applies the same integer positivity gate, explicitly
blocking FLINT imports. Its full run passed 36/36 sectors, took 888.676 s
and used 274.719 MiB peak sampled worker RSS. The exact positive margin is
1208925819614404382455/1208925819614629174706176, slightly smaller than
the original margin. Both yield the same displayed operational lower
bound to ordinary floating precision.

This addresses the common FLINT dependency, not all common assumptions.
The mathematical reduction, source of exact rotations, witness, code
provenance and language/library integer semantics remain in the trust
base. We do not describe this as an independent research group,
a formal Lean/Coq verification, or a new theorem.

**Changes:** abstract, introduction, Sections 6.1–6.2, 10–11; supplement Section 9.

### 2.3 — Pair selection and sensitivity

**Response: deterministic provenance established; minimality not established.**

Section 4.7 specifies lexicographic representatives of the 77 exact
simultaneous-conjugation orbits and the integer linspace selection rule.
The original indices are 0,10,21,32,43,54,65,76. They are not chosen by
dual optimization, so changing its seed cannot change the selection.
Three pairs have equal channels; four commute as channels; only (59,59)
contains the identity rotation. The table also gives orders and orbit
sizes. The number eight was a resource decision.

The S8.3 experiment reconstructs the 4/6/8/10-count selection rule and
tests the archived fixed multipliers on all eight leave-one-out subsets,
one four-pair and one six-pair subset. The baseline passed 36/36 sectors;
each of the ten reduced configurations was inconclusive at the first
tested block. This does not establish feasibility, minimality, necessity
of each pair, or failure of another optimized witness. The prescribed
linspace sets are not generally nested, and raw dual margins are not
comparable without a normalization. Reoptimizing each count is deferred
as a separate research problem; it is not claimed to have been done.

**Changes:** Section 4.7; supplement Section 8; archived S8.3 results.

### 2.4 — Continuity

**Response: strengthened and expanded.**

The exact half-diamond distance between a qubit unitary channel and
complete depolarization is 3/4. The Pauli average proves an upper bound
and the normalized Bell input attains it. For a padded QC-CC tree,
group all intervening operations into CPTP stages around the first
and second occurrence of A with B held fixed. The two uses of A
can be replaced one at a time; classical histories and quantum
memory are retained. Repeat for B. This gives a type-count hybrid
bound rather than a union bound on identical outcomes.

Fixing B in the switch admits a one-slot realization using a known
controlled dilation before/after A with a common environment, giving
diamond contractivity. Therefore the total continuity loss is
9/4 times the sum of the two absolute noise deviations, improving
the previous 6r bound to 9r/2 in the max norm. We explicitly freeze
the perturbed strategy's internal operations when evaluating it at
the central point.

The strictly positive open region is the L1 diamond
a+b < 4B/9, with largest centered open square guaranteed by this
inequality of radius 2B/9. A closed square of radius 1/20000
has positive lower bound approximately 7.64256e-5. This remains
a small neighborhood and is called local stability, not practical
noise tolerance.

**Changes:** Corollary 3 and Sections 8.1–8.2; S8.2 rational audit.

### 2.5 — Operational meaning and tightness

**Response: constructive upper bound added; optimum remains open.**

Measure the control in its computational basis, route the two calls
in the recorded order and return the control. This one-call-per-type
QC-CC strategy implements the switch with dephased control.
Section 8.3 proves its exact worst-case half-diamond error
(1 - 3 eta lambda / 4)/2, attained for identity unitary components
and plus-control input. At the central promise this is 13/32.
The lower bound is approximately 3.0142562e-4, leaving a wide
interval for the optimum. No claim of tightness or experimentally
observable advantage follows.

Section 7 now states invariance of the exact dual ratio under common
positive scaling of z, all Y_i and t; raw margin size is not a
scale-invariant assessment of the result. The operational bound
is small and its significance is theoretical strict exclusion,
not a practical noise threshold. An optimized dual ratio or
improved simulator is future work.

**Changes:** Proposition 4, Sections 7, 8.3 and 10.

### 2.6 — Comparison with prior work

**Response: scope clarified; indirect reduction and novelty remain open.**

We checked the publication metadata of the cited works and the
relevant general-channel identity-mixture arguments in Cheng
(arXiv:2611.10615v1, Theorem S2.7 and its reduction) and Li
(arXiv:2611.16229v1, Section 3.1/Lemma 6). These results concern
unrestricted channel inputs; the equality on mixtures needed in
those arguments is not supplied by our fixed promise.
The updated text supplies the explicit counterexample T=I/2,
which becomes (1+s)I/2 under mixing with the identity channel
at weight s>0. Its Gram matrix is not I/4.

The degree-two polynomial vanishing on the promise explains why
a linear-span or convex-hull argument alone does not establish
universal equality beyond the promise. This is not a proof that
every indirect reduction is impossible. The model does not grant
environmental or controlled-dilation oracle access. For the
orientation-preserving scaled-rotation subfamily T=sqrt(c)R,
the noise parameter is 1-sqrt(c) and the strengthened local
bound applies near c=1/4. No obstruction over the whole noise range
follows, and a Gram constraint alone does not specify orientation.

Li's asymptotic approximate bound and noise discrimination problem
and Goldin's asymptotic query lower bound have different domains
or scaling claims. The comparison is targeted, not exhaustive.
The new November 2026 works remain labelled preprints.
Bibliographic verification is not a novelty proof.

**Changes:** Section 9 and references.

## Minor comments

| Review item | Response |
|---|---|
| 3.1 | Choi dimensions now explicitly 4-by-4 and 16-by-16. Section 5.3 defines the chronological link and Section 4.6 its equality constraints. |
| 3.2 | The full terminal dimension is written as 4 times 1024, separating controls and ten spins. |
| 3.3 | Section 4.5 uses equivariance, trace preservation and common path-independent CG amplitudes to derive the ratio; Appendix A describes the coupling construction and overlap coefficients. |
| 3.4 | Substitution into the recurrence and induction establish equivalence of (19) and (20). |
| 3.5 | The external index example and full magnetic sum are explicit; Section 7 retains the normalized Choi input argument for the factor 8. |
| 3.6 | The timing table now uses fresh monitored runs with logs. Positive definiteness follows from the congruence; the reported congruence gap is not claimed as an original-coordinate eigenvalue bound. |
| 3.7 | Historical full-suite counts, targeted tests and fresh full-suite count are distinguished. Incompatible-parent overlaps remain sampled; no exhaustive ten-spin Gram audit is claimed. |
| 3.8 | The 96 quaternions are even permutations of four coordinates with independent signs on the three nonzero entries; deduplication identifies q and -q by exact rotation matrices. |
| 3.9 | Appendix B identifies the empty-history root and witness SHA-256. Full human-readable expansion of the large NPZ is deferred; exact dyadic decoding is specified and executable. |
| 3.10 | AI assistance remains disclosed, including mathematical exploration, implementation, tests and writing. Final tool-use details and all human authorship/affiliation/funding/conflict declarations require author confirmation. |

## Specific questions Q1–Q7

**Q1.** The root trace is four. Each subsequent depth doubles
the sum of prefix traces, and the final external trace introduces
the fourth factor two. Thus the terminal physical trace is
4 times 2^4 = 64. Reduced coordinates contribute the irrep weight
2j+1; this is unrelated to eight switch traces.

**Q2.** The shift is a dual floor parameter and may be negative.
The relevant condition is the strict inequality 64t > beta,
not t > 0. There is no physical interpretation of its sign.

**Q3.** Sum all physical magnetic weights m=-j,...,j at spin j,
or doubled weights -2j,-2j+2,...,2j. There is no averaging by
irrep dimension.

**Q4.** Control pair c encodes (C_in,C_out); target pair p
encodes (T_in,T_out). The bit interleaving is (C_in,T_in,C_out,T_out),
giving index 8 floor(c/2)+4 floor(p/2)+2(c mod 2)+(p mod 2).
For c=2,p=1 the bitstring 1001 has index 9.

**Q5.** Scaling z, Y_i and t together by a positive scalar scales
both the exact separation margin and the norm denominator.
The ratio is invariant, except for slack introduced by rounded
bounds. Scaling Y alone with z held fixed does not imply invariance.

**Q6.** The earlier closed radius was a simple rational inside
the old proven region. The new hybrid bound yields open
max-norm radius 2B/9, and we use the rational closed radius
1/20000 strictly inside it. This is not a maximum physical
stability radius.

**Q7.** We use Result 1 and Result 2 in the revised draft to
emphasize the conditional computer-assisted nature of the claims.
The labels do not alter the proof or its scope.

## Remaining gates before dissemination

- Completed internally: record and audit the complete revised-baseline test suite, exact test identities and package inventory. External execution remains open.
- Conduct the second adversarial review, including the new integer
  arithmetic invariant, adaptive hybrid and approximation bound.
- Seek independent human review/replication and assess indirect
  prior-art reductions. No external reviewer acceptance is asserted.
- Confirm author identity, affiliation, contact, ORCID if applicable,
  declarations and target journal's AI policy. A full text witness export,
  formal machine-checked proof, optimized pair-count study and stronger
  operational bounds are not completed.

We believe these revisions make the internal evidence materially more
auditable while preserving the restricted scope of the original result.
They do not establish that the review's external-replication condition
has been met or that a journal should accept the manuscript.
