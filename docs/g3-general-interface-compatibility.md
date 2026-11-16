# G3: General Interface Compatibility Operators

## General form

Let patch i have a finite-dimensional local representation space V_i and
coefficient vector a_i. A scalar linear compatibility equation is

    sum_{i in I_alpha} C_{alpha,i} a_i = b_alpha,

where each C_{alpha,i} is a linear functional on V_i, expressed in the
coefficient basis selected for that patch. An equation may couple two or
more patches, and the local coefficient dimensions need not agree.

A system of such equations is assembled into

    A a = b,

where a concatenates patch-local coefficient vectors in the declared patch
and basis order. The implementation uses exact rational arithmetic and the
G1 affine-solution machinery. It reports a particular solution and a basis
for the nullspace, preserving all admissible coefficient freedom.

## Relationship to G2

G2 transforms complete differential jets under affine coordinate maps.
For geometric interface conditions, the caller first expresses the relevant
traces or derivative functionals in a common physical coordinate convention.
Those functional actions on each local basis become the rows C_{alpha,i}.
G3 then assembles and solves the resulting coupled system.

This separation is intentional: the abstract assembly layer does not assume
that every interface is a vertical edge, that every patch is bicubic, or that
local coefficient vectors can be compared directly.

## API

- PatchBlock associates a patch identifier with a FiniteDimensionalSpace.
- CompatibilityEquation stores one scalar equation as patch/operator-row
  pairs and a right-hand side.
- PatchCompatibilitySystem.assemble() returns the global space, linear
  functionals and right-hand side in deterministic block order.
- solve() returns an exact AffineSolution.
- split_coefficients() maps a global coefficient vector back to patch blocks.
- evaluate_equation() evaluates a compatibility residual from local blocks.

## Scope and limitations

- This stage implements linear scalar equations. Vector-valued interface
  conditions are represented by multiple scalar rows.
- Operators are supplied as their exact actions on each patch basis; G3 does
  not automatically derive geometric trace operators from arbitrary basis
  functions.
- The current system is finite and static. Nonlinear compatibility,
  inequalities, changing topology, and adaptive interface discovery are
  future stages.
- A consistent algebraic system is not by itself proof of geometric,
  physical, engineering, legal or application-specific validity.
- Rank and nullity are computed from the actual assembled matrix; no generic
  rank formula is asserted for arbitrary patch networks.

## Reproducibility

Run pytest. Tests cover two-patch and heterogeneous three-patch assembly,
exact affine solution spaces, residual evaluation, inconsistent systems,
unknown patch references, dimension validation and unique equation labels.
