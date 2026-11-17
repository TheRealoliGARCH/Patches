from fractions import Fraction as F

import pytest

from g9prsf.astroid_error_bounds import certify_astroid_c2_error
from g9prsf.astroid_g9hb16_c2 import astroid_g9hb16_c2_approximations


def test_global_bernstein_certificate_encloses_all_exact_dyadic_samples():
    patches = astroid_g9hb16_c2_approximations(1)
    certificate = certify_astroid_c2_error(patches, subdivision_depth=3)

    assert len(certificate.segments) == 16
    assert all(
        item.x_lower_bound <= item.x_upper_bound
        and item.y_lower_bound <= item.y_upper_bound
        for item in certificate.segments
    )
    assert certificate.lower_bound <= certificate.upper_bound
    assert all(
        isinstance(value, F)
        for value in (
            certificate.x_lower_bound,
            certificate.x_upper_bound,
            certificate.y_lower_bound,
            certificate.y_upper_bound,
        )
    )

    for patch, item in zip(patches, certificate.segments):
        samples = tuple(F(index, 16) for index in range(17))
        observed_x = max(abs(patch.coordinate_error(u)[0]) for u in samples)
        observed_y = max(abs(patch.coordinate_error(u)[1]) for u in samples)
        assert item.x_lower_bound >= observed_x
        assert item.y_lower_bound >= observed_y


def test_bernstein_enclosure_tightens_under_subdivision():
    patches = astroid_g9hb16_c2_approximations(1)
    coarse = certify_astroid_c2_error(patches, subdivision_depth=1)
    fine = certify_astroid_c2_error(patches, subdivision_depth=4)

    assert fine.lower_bound >= coarse.lower_bound
    assert fine.upper_bound <= coarse.upper_bound
    assert fine.upper_bound - fine.lower_bound <= coarse.upper_bound - coarse.lower_bound


def test_certificate_scales_linearly_with_astroid():
    unit = certify_astroid_c2_error(
        astroid_g9hb16_c2_approximations(1), subdivision_depth=2
    )
    scaled = certify_astroid_c2_error(
        astroid_g9hb16_c2_approximations(F(7, 3)), subdivision_depth=2
    )

    for name in ("x_lower_bound", "x_upper_bound", "y_lower_bound", "y_upper_bound"):
        assert getattr(scaled, name) == F(7, 3) * getattr(unit, name)


def test_certificate_rejects_invalid_depth_and_patch_order():
    patches = astroid_g9hb16_c2_approximations(1)
    with pytest.raises(ValueError, match="between 0 and 20"):
        certify_astroid_c2_error(patches, subdivision_depth=21)
    with pytest.raises(TypeError, match="integer"):
        certify_astroid_c2_error(patches, subdivision_depth=True)
    with pytest.raises(ValueError, match="ordered"):
        certify_astroid_c2_error((patches[1], patches[0], *patches[2:]))
