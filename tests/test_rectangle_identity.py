from fractions import Fraction

import pytest

from g9prsf.rectangle_identity import (
    identity_holds,
    identity_residual,
    ratios_from_2x2,
    rectangle_ratios,
    table_determinant,
    table_identity_residual,
    verify_market_cap_table,
    verify_rectangle,
)


def test_rectangle_example_is_exact():
    ratios = rectangle_ratios(4, 3, 1, 1)
    assert ratios == (Fraction(1, 3), Fraction(1, 2), Fraction(1, 11))
    assert identity_residual(*ratios) == 0
    assert verify_rectangle(4, 3, 1, 1)


def test_rectangle_identity_is_scale_invariant():
    assert rectangle_ratios(4, 3, 1, 1) == rectangle_ratios(40, 30, 10, 10)


def test_rectangle_grid():
    for width in range(2, 8):
        for height in range(2, 8):
            for x in range(1, width):
                for y in range(1, height):
                    assert verify_rectangle(width, height, x, y)


def test_positive_rank_one_table_satisfies_identity():
    # ad = bc = 6
    ratios = ratios_from_2x2(1, 2, 3, 6)
    assert identity_holds(*ratios)
    assert verify_market_cap_table(1, 2, 3, 6)
    assert table_determinant(1, 2, 3, 6) == 0


def test_nonseparable_table_fails_identity():
    assert table_determinant(1, 2, 3, 4) == -2
    assert not verify_market_cap_table(1, 2, 3, 4)
    assert table_identity_residual(1, 2, 3, 4) != 0


def test_table_residual_is_scaled_determinant():
    a, b, c, d = map(Fraction, (2, 3, 5, 11))
    expected = (
        (a * d - b * c) * (a + b + c + d)
        / ((b + d) * (c + d) * (b + c + d))
    )
    assert table_identity_residual(a, b, c, d) == expected


@pytest.mark.parametrize(
    "args",
    [
        (0, 2, 1, 1),
        (2, 2, 0, 1),
        (2, 2, 2, 1),
        (2, 2, 1, 2),
    ],
)
def test_invalid_rectangle_rejected(args):
    with pytest.raises(ValueError):
        rectangle_ratios(*args)


def test_nonpositive_table_cells_rejected():
    with pytest.raises(ValueError):
        ratios_from_2x2(1, 0, 2, 3)


def test_float_inputs_rejected():
    with pytest.raises(TypeError):
        rectangle_ratios(4.0, 3, 1, 1)
    with pytest.raises(TypeError):
        ratios_from_2x2(1, 2.0, 3, 6)
