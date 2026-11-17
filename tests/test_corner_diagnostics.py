from fractions import Fraction as F

import pytest

from g9prsf.corner_diagnostics import diagnose_corner


def test_matching_three_patch_jets_are_compatible_through_c2():
    jet = {
        (0, 0): F(3, 2),
        (1, 0): F(2),
        (0, 1): F(-1),
        (2, 0): F(4),
        (1, 1): F(5, 3),
        (0, 2): F(7),
    }
    report = diagnose_corner({"northwest": jet, "northeast": jet, "south": jet},
                             corner_id="J")
    assert report.corner_id == "J"
    assert report.max_order == 2
    assert report.mismatches == ()
    assert report.first_failed_order is None
    assert report.highest_compatible_order == 2
    assert report.is_compatible_through_order(0)
    assert report.is_compatible_through_order(1)
    assert report.is_compatible_through_order(2)


def test_first_gradient_mismatch_is_reported_exactly():
    base = {(0, 0): F(1), (1, 0): F(2), (0, 1): F(3)}
    changed = {(0, 0): F(1), (1, 0): F(5, 2), (0, 1): F(3)}
    report = diagnose_corner({"left": base, "right": changed})
    assert report.first_failed_order == 1
    assert report.highest_compatible_order == 0
    assert report.is_compatible_through_order(0)
    assert not report.is_compatible_through_order(1)
    mismatch = report.mismatches[0]
    assert mismatch.derivative == (1, 0)
    assert mismatch.reference_value == F(2)
    assert mismatch.residuals == (("left", F(0)), ("right", F(1, 2)))


def test_value_mismatch_is_classified_as_c0_failure():
    left = {(0, 0): F(4)}
    right = {(0, 0): F(5)}
    report = diagnose_corner({"A": left, "B": right})
    assert report.first_failed_order == 0
    assert report.highest_compatible_order == -1
    assert not report.is_compatible_through_order(0)


def test_three_patch_report_retains_each_patch_residual():
    jets = {
        "A": {(0, 0): F(1)},
        "B": {(0, 0): F(3)},
        "C": {(0, 0): F(2)},
    }
    report = diagnose_corner(jets)
    assert report.mismatches[0].values == (
        ("A", F(1)), ("B", F(3)), ("C", F(2))
    )
    assert report.mismatches[0].residuals == (
        ("A", F(0)), ("B", F(2)), ("C", F(1))
    )


def test_incomplete_or_unequal_jets_are_rejected():
    with pytest.raises(ValueError, match="complete triangular"):
        diagnose_corner({
            "A": {(0, 0): F(1), (1, 0): F(2)},
            "B": {(0, 0): F(1), (1, 0): F(2)},
        })
    with pytest.raises(ValueError, match="same derivative indices"):
        diagnose_corner({
            "A": {(0, 0): F(1)},
            "B": {(0, 0): F(1), (1, 0): F(2)},
        })


def test_invalid_patch_count_indices_and_inexact_floats_are_rejected():
    with pytest.raises(ValueError, match="at least two"):
        diagnose_corner({"A": {(0, 0): F(1)}})
    with pytest.raises(ValueError, match="nonnegative integer pairs"):
        diagnose_corner({
            "A": {(0, -1): F(1)},
            "B": {(0, -1): F(1)},
        })
    with pytest.raises(TypeError, match="Fraction"):
        diagnose_corner({
            "A": {(0, 0): 1.0},
            "B": {(0, 0): F(1)},
        })


def test_order_query_is_validated():
    report = diagnose_corner({
        "A": {(0, 0): F(1)},
        "B": {(0, 0): F(1)},
    })
    with pytest.raises(ValueError, match="between 0 and 0"):
        report.is_compatible_through_order(1)
    with pytest.raises(TypeError, match="integer"):
        report.is_compatible_through_order(F(0))
