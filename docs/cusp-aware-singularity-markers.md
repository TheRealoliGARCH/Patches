# Cusp-aware singularity markers

## Purpose

A geometric cusp is not automatically a defect. In a piecewise representation,
the system must distinguish an explicitly declared intrinsic singularity from
an unintended mismatch between neighbouring patches.

This module introduces exact metadata for that distinction. A
`SingularityMarker` records an identifier, singularity kind, exact physical
coordinates, reference geometry, and a preservation flag. The astroid helper
constructs named markers for its four cusps and verifies their local
implicit-derivative signatures.

## Astroid cusp diagnostic

`astroid_cusp_marker(a, cusp)` accepts a positive exact scale and one of
`right`, `top`, `left`, or `bottom`. It returns a preservation marker.

`diagnose_astroid_cusp(a, cusp)` reports, exactly:

- the implicit polynomial value and gradient;
- the Hessian and its determinant and rank;
- the axis whose first nonzero pure derivative is third order;
- the third derivative on that degenerate axis;
- the nonzero second derivative in the transverse direction.

For every astroid cusp, the implicit value and gradient vanish, the Hessian
has rank one, and the third-order/second-order derivative pair is nonzero.
This is the local semicubical cusp signature. Signs of the third derivative
depend on which of the four cusps is being diagnosed.

## Patch-network policy

A marker declares that the geometric singularity is expected and must be
preserved. It does **not** waive continuity requirements on incident patch
fields, nor does it mark an entire edge as singular. Regular edge interiors
remain subject to the existing edge-wide trace diagnostics. Other vertices
remain subject to the corner diagnostics.

The intended workflow is:

1. Declare known intrinsic singularities with exact markers.
2. Verify each marker against its reference geometry.
3. Apply ordinary edge and corner compatibility checks on regular interfaces.
4. Report undeclared mismatches separately; do not silently smooth or absorb
   them into the singularity metadata.

The marker is currently descriptive metadata and an exact astroid benchmark;
it is not yet wired into an automatic patch-network assembler or a global
singularity-aware solver.

## Economic interpretation boundary

A cusp can be used as a geometric candidate for a localized contrarian
departure in a market-capitalization profile. The marker itself establishes
only a geometric classification. Identifying a contrarian market participant,
group, or episode requires a separate operational definition and empirical
evidence.
