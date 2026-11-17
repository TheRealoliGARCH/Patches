# Exact corner-irregularity diagnostics

The `g9prsf.corner_diagnostics` module compares patch derivative jets at a
shared corner and reports the first derivative order at which they disagree.

## Coordinate convention

Every supplied derivative must already be expressed in the same physical
coordinate system. If patches use different local coordinates, transform
their jets first using the appropriate coordinate-jet machinery. This module
does not infer or perform those transformations.

## Input and output

A jet is a mapping from a partial-derivative multi-index `(dx, dy)` to an
exact integer or `fractions.Fraction` value. Each incident patch must supply
the same complete triangular jet through order `k`: all pairs of
nonnegative integers satisfying `dx + dy <= k`.

```python
from fractions import Fraction as F
from g9prsf.corner_diagnostics import diagnose_corner

report = diagnose_corner(
    {
        "northwest": {(0, 0): F(1), (1, 0): F(2), (0, 1): F(3)},
        "northeast": {(0, 0): F(1), (1, 0): F(2), (0, 1): F(4)},
    },
    corner_id="J",
)
assert report.first_failed_order == 1
assert report.highest_compatible_order == 0
```

The report retains each mismatching derivative, its total order, the value
from every patch, and exact residuals relative to the first patch in the input
mapping. For example:

- A mismatch at order 0 is a C0 (value) incompatibility.
- If order 0 agrees but order 1 fails, the data are C0-compatible but not
  C1-compatible.
- If orders 0 and 1 agree but order 2 fails, the data are C1-compatible but
  not C2-compatible.

If no mismatch occurs, compatibility is established only through the highest
order supplied. It does not establish smoothness at untested orders or along
the entire shared edge.

## Interpretation limits

A nonzero residual identifies a compatibility failure in the supplied jets;
it does not identify its physical cause. Potential causes include inconsistent
data, an incorrect coordinate transformation, or a genuine geometric
mismatch. This diagnostic is local to one shared corner. Edge-wide and
multi-corner compatibility require separate checks.
