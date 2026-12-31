from importlib.resources import as_file, files

import numpy as np
import pytest

import elliptical.trace as trace_module
from elliptical.ellipse import Ellipse, SOEllipse, inside_ellipse
from elliptical.deproject import Deproject, st_from_xy
from elliptical.measure import measureEllipse
from elliptical.trace import (
    follow_contour,
    make_ellipse_conic,
    make_ellipse_parametric,
    map_ellipses,
    map_ellipses_image,
)


@pytest.fixture(scope="module")
def galaxy_image():
    resource = files("elliptical").joinpath("data", "galaxy2.dat")
    with as_file(resource) as path:
        dimensions = np.genfromtxt(path, max_rows=1).astype(int)
        model = np.genfromtxt(path, skip_header=1)

    shape = tuple(dimensions)
    return tuple(model[:, column].reshape(shape) for column in range(3))


@pytest.fixture(scope="module")
def ellipse_map(galaxy_image):
    x, y, density = galaxy_image
    return map_ellipses(x, y, density, -6.5, -4.0, numZ=64)


@pytest.fixture
def measurement_ellipse_map():
    # In insertion order these have increasing semi-major axes. measureEllipse
    # reverses the profiles, giving the values listed below from outer to inner.
    sma = np.arange(4.0, 11.0)
    eccentricity = np.array([0.30, 0.20, 0.65, 0.75, 0.55, 0.20, 0.05])
    position_angle = np.deg2rad([20.0, 15.0, 5.0, 0.0, 0.0, 0.0, 0.0])
    return {
        index: {"a": radius, "e": ecc, "p": pa}
        for index, (radius, ecc, pa) in enumerate(
            zip(sma, eccentricity, position_angle)
        )
    }


def _measurement_map_from_outer_profiles(eccentricity, position_angle):
    radii = np.arange(4.0, 4.0 + len(eccentricity))
    return {
        index: {"a": radius, "e": ecc, "p": pa}
        for index, (radius, ecc, pa) in enumerate(
            zip(radii, eccentricity[::-1], position_angle[::-1])
        )
    }


def test_galaxy_image_is_loaded_from_package_data(galaxy_image):
    x, y, density = galaxy_image

    assert x.shape == y.shape == density.shape == (256, 256)
    assert np.all(np.isfinite(x))
    assert np.all(np.isfinite(y))
    assert np.all(np.isfinite(density))


def test_map_ellipses_fits_valid_contours(ellipse_map):
    assert len(ellipse_map) > 0

    for ellipse in ellipse_map.values():
        assert ellipse.keys() >= {"x", "y", "a", "b", "e", "p", "l", "xc", "yc"}
        assert ellipse["x"].shape == ellipse["y"].shape
        assert np.all(np.isfinite(ellipse["x"]))
        assert np.all(np.isfinite(ellipse["y"]))
        assert ellipse["a"] >= ellipse["b"] > 0
        assert ellipse["e"] == pytest.approx(1.0 - ellipse["b"] / ellipse["a"])


def test_map_ellipses_infers_contour_levels(galaxy_image):
    x, y, density = galaxy_image
    ellipse_map = map_ellipses(x, y, density)
    levels = np.array([ellipse["l"] for ellipse in ellipse_map.values()])

    assert len(ellipse_map) > 0
    assert levels.min() >= np.percentile(density, 50.)
    assert levels.max() <= np.percentile(density, 99.5)


def test_map_ellipses_allows_one_inferred_bound(galaxy_image):
    x, y, density = galaxy_image
    ellipse_map = map_ellipses(x, y, density, maxZ=-4.0)

    assert len(ellipse_map) > 0
    assert max(ellipse["l"] for ellipse in ellipse_map.values()) <= -4.0


def test_map_ellipses_image_builds_centered_pixel_coordinates(galaxy_image):
    _, _, density = galaxy_image
    ellipse_map = map_ellipses_image(density)

    assert len(ellipse_map) > 0
    assert all(abs(ellipse["xc"]) < 0.05 * density.shape[1]
               for ellipse in ellipse_map.values())
    assert all(abs(ellipse["yc"]) < 0.05 * density.shape[0]
               for ellipse in ellipse_map.values())


@pytest.mark.parametrize("shape", [(8,), (1, 8), (8, 1)])
def test_map_ellipses_image_requires_a_two_dimensional_image(shape):
    with pytest.raises(ValueError, match="Z must"):
        map_ellipses_image(np.ones(shape))


@pytest.mark.parametrize(
    "density, options, match",
    [
        (np.full((2, 2), np.nan), {}, "at least one finite value"),
        (np.ones((2, 2)), {}, "minZ must be less than maxZ"),
        (
            np.arange(4.0).reshape(2, 2),
            {"minZ": np.nan, "maxZ": 2.0},
            "minZ and maxZ must be finite",
        ),
        (
            np.arange(4.0).reshape(2, 2),
            {"minZ": 0.0, "maxZ": np.inf},
            "minZ and maxZ must be finite",
        ),
    ],
)
def test_map_ellipses_rejects_images_without_a_contour_range(
    density, options, match
):
    coordinates = np.indices(density.shape)

    with pytest.raises(ValueError, match=match):
        map_ellipses(coordinates[0], coordinates[1], density, **options)


def test_follow_contour_returns_empty_arrays_when_no_contour_exists(capsys):
    x, y = np.indices((8, 8), dtype=float)

    y_contour, x_contour = trace_module.follow_contour(
        x, y, np.zeros((8, 8)), level=1.0, verbose=2
    )

    assert y_contour.size == x_contour.size == 0
    assert "No contour found at 1.0" in capsys.readouterr().out


def test_map_ellipses_skips_singular_contour_fits(monkeypatch, capsys):
    x, y = np.indices((8, 8), dtype=float)
    density = x + y

    def fail_fit(*args):
        raise np.linalg.LinAlgError("singular contour")

    monkeypatch.setattr(trace_module, "make_ellipse_conic", fail_fit)
    ellipses = trace_module.map_ellipses(
        x, y, density, minZ=1.0, maxZ=10.0, numZ=3, verbose=2
    )

    assert ellipses == {}
    assert "skipped level" in capsys.readouterr().out


def test_measure_ellipse_selects_a_fitted_ellipse(ellipse_map):
    measurement = measureEllipse(ellipse_map)

    assert len(measurement.sma) == len(ellipse_map)
    assert np.all(np.isfinite(measurement.sma))
    assert measurement.maxellip in measurement.sma
    assert any(measurement.bestellipse is ellipse for ellipse in ellipse_map.values())


def test_measure_ellipse_methods_and_diagnostics(measurement_ellipse_map, capsys):
    measurement = measureEllipse(measurement_ellipse_map)

    assert measurement.ellipdrop == pytest.approx(6.0)
    assert measurement.maxellip == pytest.approx(7.0)
    assert measurement.localellipmin == pytest.approx(6.0)
    assert measurement.ellipdroplimit == pytest.approx(6.0)
    assert measurement.maxellipdrop == pytest.approx(6.0)
    assert measurement.ellipchange == pytest.approx(6.0)
    assert measurement.pachange == pytest.approx(6.0)
    assert measurement.params == {
        "ellipdrop": 0.4,
        "ell_threshold": 0.4,
        "el_change": 0.1,
        "pa_change": 10.0,
    }

    measurement.print_diagnostics()
    output = capsys.readouterr().out
    assert "maximum ellipticity" in output
    assert "position angle change" in output
    assert "ellipticity drop below threshold" in output
    assert "maximum ellipticity drop" in output
    assert "specified ellipticity change" in output
    assert "local ellipse minimum" in output
    assert output.count("6.0000") == 5
    assert "7.0000 | maximum ellipticity" in output


@pytest.mark.parametrize(
    "method, expected_radius",
    [
        ("pachange", 6.0),
        ("localellipmin", 6.0),
        ("ellipchange", 6.0),
        ("maxellip", 7.0),
        ("unknown", 7.0),
    ],
)
def test_measure_ellipse_method_selects_expected_fit(
    measurement_ellipse_map, method, expected_radius
):
    measurement = measureEllipse(measurement_ellipse_map, method=method)

    assert measurement.bestellipse["a"] == pytest.approx(expected_radius)


@pytest.mark.parametrize("ellipse_map", [{}, {0: {}}, {0: {}, 1: {}}])
def test_measure_ellipse_rejects_too_few_fits(ellipse_map):
    with pytest.raises(ValueError, match="at least three ellipses"):
        measureEllipse(ellipse_map)


def test_measure_ellipse_rejects_all_nan_ellipticity():
    ellipse_map = {
        index: {"a": float(10 - index), "e": np.nan, "p": 0.0}
        for index in range(3)
    }

    with pytest.raises(ValueError, match="at least one finite ellipticity"):
        measureEllipse(ellipse_map)


def test_measure_ellipse_falls_back_when_ellipticity_never_drops(capsys):
    eccentricity = np.array([0.05, 0.10, 0.25, 0.30, 0.28, 0.27, 0.26])
    position_angle = np.deg2rad([0.0, 0.0, 0.0, 0.0, 5.0, 15.0, 20.0])
    measurement = measureEllipse(
        _measurement_map_from_outer_profiles(eccentricity, position_angle)
    )

    assert measurement.ellipdrop == pytest.approx(10.0)
    assert measurement.ellipdroplimit == pytest.approx(9.0)
    assert measurement.ellipchange == pytest.approx(4.0)
    assert "Ellipticity change method failed." in capsys.readouterr().out


def test_measure_ellipse_falls_back_when_position_angle_does_not_change(capsys):
    eccentricity = np.array([0.05, 0.20, 0.55, 0.75, 0.65, 0.20, 0.30])
    position_angle = np.zeros(7)
    measurement = measureEllipse(
        _measurement_map_from_outer_profiles(eccentricity, position_angle)
    )

    assert measurement.pachange == pytest.approx(4.0)
    assert "PA change method failed." in capsys.readouterr().out


def test_ellip_drop_below_handles_threshold_only_in_first_bin():
    eccentricity = np.array([0.70, 0.20, 0.10, 0.15, 0.25, 0.30, 0.32])
    position_angle = np.deg2rad([0.0, 15.0, 15.0, 15.0, 15.0, 15.0, 15.0])
    measurement = measureEllipse(
        _measurement_map_from_outer_profiles(eccentricity, position_angle)
    )

    assert measurement.ecc[0] >= 0.4
    assert np.all(measurement.ecc[1:] < 0.4)
    assert measurement.ellipdroplimit == pytest.approx(9.0)


def test_optimal_map_returns_the_best_fitted_ellipse(galaxy_image):
    x, y, density = galaxy_image
    best = map_ellipses(
        x, y, density, -6.5, -4.0, numZ=64, optimal=True, method="pachange"
    )

    assert best["a"] >= best["b"] > 0
    assert best["e"] == pytest.approx(1.0 - best["b"] / best["a"])
    assert np.all(np.isfinite(best["x"]))
    assert np.all(np.isfinite(best["y"]))


def test_inside_ellipse_returns_a_binary_mask(galaxy_image, ellipse_map):
    x, y, _ = galaxy_image
    best = measureEllipse(ellipse_map).bestellipse

    mask = inside_ellipse(
        best["a"],
        best["b"],
        best["p"],
        best["xc"],
        best["yc"],
        x.copy(),
        y.copy(),
    )

    assert mask.shape == x.shape
    assert set(np.unique(mask)) == {0.0, 1.0}
    assert 0 < np.count_nonzero(mask) < mask.size


@pytest.mark.parametrize("phi", [0.0, np.pi / 4.0])
def test_inside_ellipse_classifies_center_boundary_inside_and_outside(phi):
    xcentre, ycentre = 3.0, -2.0
    # Coordinates in the ellipse's frame: (u, v), with semi-axes 2 and 1.
    # Keep rotated samples just outside the boundary to avoid roundoff making
    # an exact boundary point appear infinitesimally inside.
    major = 2.0 if phi == 0.0 else 2.01
    minor = 1.0 if phi == 0.0 else 1.01
    u = np.array([0.0, major, 0.0, 1.0, 0.0, 2.0])
    v = np.array([0.0, 0.0, minor, 0.0, 0.5, 1.0])
    x = xcentre + u * np.cos(phi) - v * np.sin(phi)
    y = ycentre + u * np.sin(phi) + v * np.cos(phi)
    original_x, original_y = x.copy(), y.copy()

    mask = inside_ellipse(2.0, 1.0, phi, xcentre, ycentre, x, y)

    # For phi=0 the second and third points are exactly on the boundary.
    assert np.array_equal(mask, np.array([1.0, 0.0, 0.0, 1.0, 1.0, 0.0]))
    assert np.array_equal(x, original_x)
    assert np.array_equal(y, original_y)


def test_ellipse_class_inside_mask_supports_rotated_superellipses():
    phi = np.pi / 4.0
    u = np.array([0.0, 2.0, 0.0, 1.5, 1.5])
    v = np.array([0.0, 0.0, 1.0, 0.9, 1.0])
    x = u * np.cos(phi) - v * np.sin(phi)
    y = u * np.sin(phi) + v * np.cos(phi)

    mask = Ellipse.inside_ellipse(x, y, 2.0, 1.0, 4.0, rot=phi)

    assert np.array_equal(mask, np.array([1.0, 0.0, 0.0, 1.0, 0.0]))


def test_fixed_ellipse_returns_expected_radial_boundary():
    theta = np.linspace(0.0, 2.0 * np.pi, 25)
    a, b = 3.2, 1.4
    expected = 1.0 / np.sqrt(
        np.cos(theta) ** 2 / a**2 + np.sin(theta) ** 2 / b**2
    )

    radius = Ellipse.fixed_ellipse(theta, a, b)

    assert radius.shape == theta.shape
    assert np.allclose(radius, expected)
    assert radius[0] == pytest.approx(a)
    assert radius[6] == pytest.approx(b)


@pytest.mark.parametrize("power", [2.0, 4.0])
def test_free_ellipse_returns_expected_superellipse_boundary(power):
    theta = np.linspace(0.0, 2.0 * np.pi, 25)
    a, b = 3.2, 1.4
    expected = (
        (np.abs(np.cos(theta)) ** power / a**power)
        + (np.abs(np.sin(theta)) ** power / b**power)
    ) ** (-1.0 / power)

    radius = Ellipse.free_ellipse(theta, a, b, power)

    assert radius.shape == theta.shape
    assert np.allclose(radius, expected)
    assert radius[0] == pytest.approx(a)
    assert radius[6] == pytest.approx(b)
    if power == 2.0:
        assert np.allclose(radius, Ellipse.fixed_ellipse(theta, a, b))


def test_soellipse_inside_mask_uses_fitted_axes_and_center():
    a, b, phi = 3.0, 1.0, np.pi / 6.0
    xcentre, ycentre = 3.0, -2.0
    cos_phi, sin_phi = np.cos(phi), np.sin(phi)
    qx = cos_phi**2 / a**2 + sin_phi**2 / b**2
    qxy = cos_phi * sin_phi * (1.0 / a**2 - 1.0 / b**2)
    qy = sin_phi**2 / a**2 + cos_phi**2 / b**2
    dx = -2.0 * (qx * xcentre + qxy * ycentre)
    dy = -2.0 * (qxy * xcentre + qy * ycentre)
    constant = qx * xcentre**2 + 2.0 * qxy * xcentre * ycentre
    constant += qy * ycentre**2 - 1.0
    conic = np.array([qx, 2.0 * qxy, qy, dx, dy, constant])

    u = np.array([0.0, a * 1.01, 0.0, 1.5, 0.0])
    v = np.array([0.0, 0.0, b * 1.01, 0.0, 0.5])
    x = xcentre + u * cos_phi - v * sin_phi
    y = ycentre + u * sin_phi + v * cos_phi
    original_x, original_y = x.copy(), y.copy()

    mask = SOEllipse.inside_ellipse(conic, x, y)

    assert np.array_equal(mask, np.array([1.0, 0.0, 0.0, 1.0, 1.0]))
    assert np.array_equal(x, original_x)
    assert np.array_equal(y, original_y)


def test_soellipse_inside_mask_offsets_when_second_axis_is_longer():
    # x^2 + y^2 / 4 = 1 has its major axis along y. The conic angle helper
    # returns the x direction, so inside_ellipse must apply the pi/2 offset.
    conic = np.array([1.0, 0.0, 0.25, 0.0, 0.0, -1.0])
    axes = SOEllipse.ellipse_axis_length(conic)
    x = np.array([0.0, 1.1, 0.0, 0.0])
    y = np.array([0.0, 0.0, 2.1, 1.5])

    assert axes[1] > axes[0]
    mask = SOEllipse.inside_ellipse(conic, x, y)

    assert np.array_equal(mask, np.array([1.0, 0.0, 0.0, 1.0]))


def test_contour_helpers_recover_a_bundled_galaxy_isophote(galaxy_image):
    """Trace a real package-data isophote and fit its sampled contour."""
    x, y, log_density = galaxy_image
    density = 10.0 ** log_density
    level = float(np.percentile(density, 85.0))

    y_contour, x_contour = follow_contour(x, y, density, level)
    assert len(x_contour) > 20
    assert x_contour.shape == y_contour.shape

    conic = make_ellipse_conic(x_contour, y_contour)
    parametric = make_ellipse_parametric(x_contour, y_contour)
    assert conic[0] >= conic[1] > 0
    assert parametric[0] >= parametric[1] > 0
    assert np.all(np.isfinite(conic))
    assert np.all(np.isfinite(parametric))


@pytest.mark.parametrize("inclination", [0.0, np.deg2rad(35.0)])
def test_deprojected_ellipse_has_ordered_finite_axes(inclination):
    result = Deproject(a=4.0, b=2.0, alpha=np.deg2rad(25.0), i=inclination)

    assert np.isfinite(result.sma)
    assert np.isfinite(result.smb)
    assert np.isfinite(result.phi)
    assert result.sma >= result.smb > 0
    assert result.ecc == pytest.approx(1.0 - result.smb / result.sma)


@pytest.mark.parametrize("alpha", [0.0, np.pi / 4.0, np.pi / 2.0])
def test_face_on_deprojection_preserves_axes_at_singular_angles(alpha):
    result = Deproject(a=4.0, b=2.0, alpha=alpha, i=0.0)

    assert result.sma == pytest.approx(4.0)
    assert result.smb == pytest.approx(2.0)
    angle_difference = result.phi - alpha
    assert abs(np.arctan2(np.sin(2.0 * angle_difference),
                          np.cos(2.0 * angle_difference))) / 2.0 < 1e-12


def test_analytic_deprojection_recovers_intrinsic_ellipse():
    a, b = 4.0, 2.0
    alpha = np.deg2rad(32.0)
    inclination = np.deg2rad(41.0)
    cos_alpha, sin_alpha = np.cos(alpha), np.sin(alpha)
    face_on = np.array([
        [cos_alpha**2 / a**2 + sin_alpha**2 / b**2,
         cos_alpha * sin_alpha * (1.0 / a**2 - 1.0 / b**2)],
        [cos_alpha * sin_alpha * (1.0 / a**2 - 1.0 / b**2),
         sin_alpha**2 / a**2 + cos_alpha**2 / b**2],
    ])
    inverse_projection = np.diag([1.0, 1.0 / np.cos(inclination)])
    projected = inverse_projection @ face_on @ inverse_projection

    eigenvalues, eigenvectors = np.linalg.eigh(projected)
    observed_a, observed_b = 1.0 / np.sqrt(eigenvalues)
    observed_alpha = np.arctan2(eigenvectors[1, 0], eigenvectors[0, 0])
    result = Deproject(observed_a, observed_b, observed_alpha, inclination)

    assert result.sma == pytest.approx(a)
    assert result.smb == pytest.approx(b)
    angle_difference = result.phi - alpha
    assert abs(np.arctan2(np.sin(2.0 * angle_difference),
                          np.cos(2.0 * angle_difference))) / 2.0 < 1e-12


def test_deprojected_axis_equations_match_quadratic_eigenvalues():
    result = Deproject(4.0, 2.0, np.deg2rad(25.0), np.deg2rad(35.0))
    A, B, C = result._Aprime(), result._Bprime(), result._Cprime()
    D, F, G = result._Dprime(), result._Fprime(), result._Gprime()
    formula_axes = sorted([
        Deproject._s1(A, B, C, D, F, G),
        Deproject._s2(A, B, C, D, F, G),
    ], reverse=True)

    assert formula_axes[0] == pytest.approx(result.sma)
    assert formula_axes[1] == pytest.approx(result.smb)


@pytest.mark.parametrize(
    "a, b, alpha, inclination, message",
    [
        (0.0, 1.0, 0.0, 0.0, "a and b must be finite and positive"),
        (np.inf, 1.0, 0.0, 0.0, "a and b must be finite and positive"),
        (1.0, 0.0, 0.0, 0.0, "a and b must be finite and positive"),
        (1.0, 2.0, 0.0, 0.0, "a must be greater than or equal to b"),
        (2.0, 1.0, np.nan, 0.0, "alpha must be finite"),
        (2.0, 1.0, 0.0, np.inf, "i must be finite"),
        (2.0, 1.0, 0.0, np.pi / 2.0, "i must be finite"),
    ],
)
def test_deproject_rejects_invalid_parameters(a, b, alpha, inclination, message):
    with pytest.raises(ValueError, match=message):
        Deproject(a, b, alpha, inclination)


def test_deproject_rejects_non_positive_quadratic_form(monkeypatch):
    monkeypatch.setattr(Deproject, "_Aprime", lambda self: -1.0)
    monkeypatch.setattr(Deproject, "_Bprime", lambda self: 0.0)
    monkeypatch.setattr(Deproject, "_Cprime", lambda self: 1.0)

    with pytest.raises(ValueError, match="deprojected ellipse must have positive axes"):
        Deproject(2.0, 1.0, 0.0, 0.0)


def test_deproject_simple_axis_equations_match_full_equations():
    result = Deproject(4.0, 2.0, np.deg2rad(25.0), np.deg2rad(35.0))
    A, B, C = result._Aprime(), result._Bprime(), result._Cprime()

    assert Deproject._s1_simple(A, B, C) == pytest.approx(
        Deproject._s1(A, B, C)
    )
    assert Deproject._s2_simple(A, B, C) == pytest.approx(
        Deproject._s2(A, B, C)
    )


def test_deproject_center_terms_are_zero():
    result = Deproject(4.0, 2.0, np.deg2rad(25.0), np.deg2rad(35.0))

    assert result._D() == 0.0
    assert result._F() == 0.0
    assert result._Dprime() == 0.0
    assert result._Fprime() == 0.0


def test_deproject_coordinate_rotation_round_trips():
    alpha = np.deg2rad(31.0)
    x, y = np.array([1.0, -2.0]), np.array([3.0, 0.5])
    s, t = st_from_xy(None, None, x, y, alpha)

    assert np.allclose(s * np.cos(alpha) - t * np.sin(alpha), x)
    assert np.allclose(s * np.sin(alpha) + t * np.cos(alpha), y)
