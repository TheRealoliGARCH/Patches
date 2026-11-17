# Exact edge-wide compatibility diagnostics

The `g9prsf.edge_diagnostics` module compares polynomial derivative traces
from two or more patches along a shared edge. It detects incompatibility over
the entire edge, rather than checking only corner values or sampled points.

## Coordinate and parameter convention

Every patch must express its derivatives in the same physical `(x, y)`
coordinate convention. Every trace must use the same edge parameter `t`,
including its orientation and scale. Transform patch-local derivatives and
reparameterize reversed edges before calling this module.

A derivative is indexed by `(dx, dy)`. Its trace is a univariate polynomial
`c_0 + c_1*t + ... + c_n*t^n`, represented by the coefficient sequence
`(c_0, c_1, ..., c_n)`. Coefficients may be integers or
`fractions.Fraction`; floating-point inputs are rejected. Trailing zero
coefficients are removed before comparison.

## Input and output

Each patch must provide the same complete triangular derivative jet through
order `k`: all `(dx, dy)` with `dx + dy <= k`.

```python
from fractions import Fraction as F
from g9prsf.edge_diagnostics import diagnose_edge

report = diagnose_edge(
    {
        "left": {(0, 0): (F(1), F(2), F(3))},
        "right": {(0, 0): (F(1), F(2), F(4))},
    },
    edge_id="E0",
)
assert report.first_failed_order == 0
assert report.mismatches[0].residuals[1][1] == (F(0), F(0), F(1))
```

The diagnostic reports each mismatching derivative multi-index, its total
order, the canonical trace polynomial from each patch, and exact residual
polynomials relative to the first patch in the input mapping.

- A mismatch at order 0 is a C0 trace incompatibility.
- If order 0 agrees but order 1 fails, the traces are C0-compatible but not
  C1-compatible.
- If orders 0 and 1 agree but order 2 fails, the traces are C1-compatible but
  not C2-compatible.

Coefficient equality is exact polynomial equality, so it certifies agreement
for every value of the common parameter, not merely a finite set of samples.
In particular, the tests include a nonzero residual polynomial that vanishes
at both endpoints but differs in the edge interior.

## Interpretation limits

This module compares supplied polynomial traces. It does not derive those
traces from patch coefficient vectors, transform coordinates, infer the cause
of a mismatch, or establish compatibility away from the represented edge.
For non-polynomial trace spaces, a suitable exact basis representation and
coefficient comparison must be added separately.
