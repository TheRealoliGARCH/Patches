from fractions import Fraction as F

import pytest

from g9prsf.edge_diagnostics import diagnose_edge


def test_identical_polynomial_traces_are_compatible_through_c2():
    jet = {
        (0, 0): (F(1), F(2), F(3)),
        (1, 0): (F(2), F(1)),
        (0, 1): (F(-1), F(4)),
        (2, 0): (F(3),),
        (1, 1): (F(5, 2), F(1)),
        (0, 2): (F(7),),
    }
    report = diagnose_edge({"left": jet, "right": jet, "upper": jet}, edge_id="E0")
    assert report.edge_id == "E0"
    assert report.max_order == 2
    assert report.mismatches == ()
    assert report.first_failed_order is None
    assert report.highest_compatible_order == 2
    assert all(report.is_compatible_through_order(order) for order in range(3))


def test_constant_and_trailing_zero_coefficients_are_canonicalized():
    report = diagnose_edge({
        "A": {(0, 0): (F(2), F(3), F(0), F(0))},
        "B": {(0, 0): (F(2), F(3))},
    })
    assert report.mismatches == ()
    assert report.highest_compatible_order == 0


def test_interior_edge_mismatch_is_detected_even_if_endpoints_match():
    # Residual t(1-t) vanishes at t=0 and t=1 but is nonzero in the interior.
    report = diagnose_edge({
        "left": {(0, 0): (F(0), F(0), F(0))},
        "right": {(0, 0): (F(0), F(1), F(-1))},
    })
    assert report.first_failed_order == 0
    mismatch = report.mismatches[0]
    assert mismatch.residuals == (
        ("left", (F(0),)),
        ("right", (F(0), F(1), F(-1))),
    )


def test_first_gradient_trace_mismatch_is_reported_exactly():
    left = {
        (0, 0): (F(1), F(2)),
        (1, 0): (F(3), F(4)),
        (0, 1): (F(5),),
    }
    right = {
        (0, 0): (F(1), F(2)),
        (1, 0): (F(3), F(5)),
        (0, 1): (F(5),),
    }
    report = diagnose_edge({"left": left, "right": right})
    assert report.first_failed_order == 1
    assert report.highest_compatible_order == 0
    assert report.is_compatible_through_order(0)
    assert not report.is_compatible_through_order(1)
    mismatch = report.mismatches[0]
    assert mismatch.derivative == (1, 0)
    assert mismatch.residuals == (
        ("left", (F(0),)),
        ("right", (F(0), F(1))),
    )


def test_three_patch_edge_report_retains_each_polynomial_residual():
    report = diagnose_edge({
        "A": {(0, 0): (F(1),)},
        "B": {(0, 0): (F(2), F(3))},
        "C": {(0, 0): (F(1), F(1))},
    })
    assert report.mismatches[0].residuals == (
        ("A", (F(0),)),
        ("B", (F(1), F(3))),
        ("C", (F(0), F(1))),
    )


def test_incomplete_or_unequal_trace_jets_are_rejected():
    with pytest.raises(ValueError, match="complete triangular"):
        diagnose_edge({
            "A": {(0, 0): (F(1),), (1, 0): (F(2),)},
            "B": {(0, 0): (F(1),), (1, 0): (F(2),)},
        })
    with pytest.raises(ValueError, match="same derivative indices"):
        diagnose_edge({
            "A": {(0, 0): (F(1),)},
            "B": {(0, 0): (F(1),), (1, 0): (F(2),)},
        })


def test_invalid_inputs_and_floating_point_coefficients_are_rejected():
    with pytest.raises(ValueError, match="at least two"):
        diagnose_edge({"A": {(0, 0): (F(1),)}})
    with pytest.raises(ValueError, match="nonnegative integer pairs"):
        diagnose_edge({
            "A": {(0, -1): (F(1),)},
            "B": {(0, -1): (F(1),)},
        })
    with pytest.raises(ValueError, match="nonempty coefficient"):
        diagnose_edge({
            "A": {(0, 0): ()},
            "B": {(0, 0): ()},
        })
    with pytest.raises(TypeError, match="Fraction"):
        diagnose_edge({
            "A": {(0, 0): (1.0,)},
            "B": {(0, 0): (F(1),)},
        })


def test_order_query_is_validated():
    report = diagnose_edge({
        "A": {(0, 0): (F(1),)},
        "B": {(0, 0): (F(1),)},
    })
    with pytest.raises(ValueError, match="between 0 and 0"):
        report.is_compatible_through_order(1)
    with pytest.raises(TypeError, match="integer"):
        report.is_compatible_through_order(F(0))
