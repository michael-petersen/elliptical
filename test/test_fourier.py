from importlib.resources import as_file, files

import numpy as np
import pytest

from elliptical.fourier import (
    _find_outer_crossing,
    guo_bar_length,
    map_fourier,
    map_fourier_image,
    measureFourier,
)


def _load_galaxy(name):
    resource = files("elliptical").joinpath("data", name)
    with as_file(resource) as path:
        dimensions = np.genfromtxt(path, max_rows=1).astype(int)
        model = np.genfromtxt(path, skip_header=1)

    shape = tuple(dimensions)
    return tuple(model[:, column].reshape(shape) for column in range(3))


def _make_synthetic_bar(shape=(256, 256), extent=6.0, r_peak=1.5, sigma=0.7,
                        a2_amp=0.5, a4_amp=0.15, bar_pa=0.0,
                        inclination=0.0, disc_pa=0.0):
    """Build a synthetic barred galaxy with exact known azimuthal Fourier modes."""
    axis = np.linspace(-extent, extent, shape[0])
    X, Y = np.meshgrid(axis, axis)

    # Apply the same face-on deprojection mapping to evaluate the analytic model
    cos_pa = np.cos(disc_pa)
    sin_pa = np.sin(disc_pa)
    x_face = X * cos_pa + Y * sin_pa
    y_face = (-X * sin_pa + Y * cos_pa) / np.cos(inclination)

    r = np.hypot(x_face, y_face)
    phi = np.arctan2(y_face, x_face)

    env = np.exp(-0.5 * ((r - r_peak) / sigma) ** 2)
    a2 = a2_amp * env
    a4 = a4_amp * env
    Z = 1.0 + a2 * np.cos(2.0 * (phi - bar_pa)) + a4 * np.cos(4.0 * (phi - bar_pa))
    return X, Y, Z


def test_map_fourier_recovers_analytic_modes_and_bar_length():
    r_peak = 1.5
    sigma = 0.7
    a2_amp = 0.5
    a4_amp = 0.15
    bar_pa = np.deg2rad(37.0)

    X, Y, Z = _make_synthetic_bar(
        r_peak=r_peak, sigma=sigma, a2_amp=a2_amp, a4_amp=a4_amp, bar_pa=bar_pa
    )
    fmap = map_fourier(X, Y, Z, rmin=0.2, rmax=5.0, numR=48, numPhi=120, max_m=6)

    r = fmap["r"]
    env = np.exp(-0.5 * ((r - r_peak) / sigma) ** 2)
    expected_a2 = a2_amp * env
    expected_a4 = a4_amp * env

    assert np.allclose(fmap["I"][0], 1.0, atol=1e-2)
    assert np.allclose(fmap["A"][2], expected_a2, atol=2e-2)
    assert np.allclose(fmap["A"][4], expected_a4, atol=2e-2)
    # Odd harmonics should vanish for a bisymmetric bar
    assert np.nanmax(fmap["A"][1]) < 1e-2
    assert np.nanmax(fmap["A"][3]) < 1e-2
    assert np.nanmax(fmap["A"][5]) < 1e-2

    # Analytic Guo et al. (2019) contrast and bar length
    c_analytic = (1.0 + expected_a2 + expected_a4) / (1.0 - expected_a2 + expected_a4)
    c_max = (1.0 + a2_amp + a4_amp) / (1.0 - a2_amp + a4_amp)
    c_min = float(np.min(c_analytic))
    c_thresh = 0.5 * (c_max - c_min) + c_min
    # Solve (1 + (a2+a4)*env) / (1 + (a4-a2)*env) = c_thresh for env
    env_thresh = (c_thresh - 1.0) / ((a2_amp + a4_amp) - c_thresh * (a4_amp - a2_amp))
    expected_bar_length = r_peak + sigma * np.sqrt(-2.0 * np.log(env_thresh))

    measurement = measureFourier(fmap)
    assert measurement.A2 == pytest.approx(a2_amp, abs=2e-2)
    assert measurement.bar_length == pytest.approx(expected_bar_length, rel=0.05)
    assert guo_bar_length(fmap) == pytest.approx(measurement.bar_length)

    # Bar phase angle should match bar_pa modulo pi
    pa_diff = np.abs(np.arctan2(np.sin(2.0 * (measurement.bar_pa - bar_pa)),
                                np.cos(2.0 * (measurement.bar_pa - bar_pa)))) / 2.0
    assert pa_diff < np.deg2rad(2.0)


def test_map_fourier_deprojection_recovers_face_on_bar_length():
    inclination = np.deg2rad(45.0)
    disc_pa = np.deg2rad(30.0)
    bar_pa = np.deg2rad(20.0)

    X_face, Y_face, Z_face = _make_synthetic_bar(bar_pa=bar_pa)
    X_inc, Y_inc, Z_inc = _make_synthetic_bar(
        bar_pa=bar_pa, inclination=inclination, disc_pa=disc_pa
    )

    f_face = map_fourier(X_face, Y_face, Z_face, rmin=0.2, rmax=5.0, numR=40)
    f_inc = map_fourier(
        X_inc, Y_inc, Z_inc, rmin=0.2, rmax=5.0, numR=40,
        inclination=inclination, disc_pa=disc_pa,
    )

    m_face = measureFourier(f_face)
    m_inc = measureFourier(f_inc)

    assert m_inc.A2 == pytest.approx(m_face.A2, rel=0.05)
    assert m_inc.bar_length == pytest.approx(m_face.bar_length, rel=0.05)


def test_axisymmetric_disc_has_no_bar_length():
    axis = np.linspace(-5.0, 5.0, 128)
    X, Y = np.meshgrid(axis, axis)
    Z = np.exp(-np.hypot(X, Y) / 2.0)

    fmap = map_fourier(X, Y, Z, numR=24, numPhi=90)
    measurement = measureFourier(fmap)

    assert measurement.A2 < 1e-2
    assert measurement.contrast_max == pytest.approx(1.0, abs=2e-2)
    assert np.isnan(measurement.ohta_bar_length)

    flat_map = map_fourier_image(np.ones((64, 64)), numR=12, numPhi=60)
    flat_measurement = measureFourier(flat_map)
    assert np.isnan(flat_measurement.bar_length)
    assert np.isnan(flat_measurement.ohta_bar_length)


@pytest.mark.parametrize(
    "r, values, peak_idx, threshold",
    [
        ([1.0, 2.0], [4.0, 2.0], 0, np.nan),
        ([1.0, 2.0], [2.0, 1.0], 0, 2.0),
        ([1.0, 2.0, 3.0], [1.0, 2.0, 3.0], 0, 0.5),
    ],
)
def test_find_outer_crossing_returns_nan_for_unavailable_crossings(
    r, values, peak_idx, threshold
):
    assert np.isnan(
        _find_outer_crossing(
            np.array(r), np.array(values), peak_idx, threshold
        )
    )


def test_find_outer_crossing_interpolates_downward_crossing():
    result = _find_outer_crossing(
        np.array([1.0, 2.0, 3.0]),
        np.array([4.0, 2.0, 1.0]),
        peak_idx=0,
        threshold=3.0,
    )

    assert result == pytest.approx(1.5)


def test_find_outer_crossing_returns_start_of_flat_threshold_segment():
    result = _find_outer_crossing(
        np.array([1.0, 2.0, 3.0, 4.0]),
        np.array([4.0, 3.0, 3.0, 1.0]),
        peak_idx=0,
        threshold=3.0,
    )

    assert result == pytest.approx(2.0)


def test_find_outer_crossing_returns_last_radius_at_threshold():
    result = _find_outer_crossing(
        np.array([1.0, 2.0]),
        np.array([4.0, 3.0]),
        peak_idx=0,
        threshold=3.0,
    )

    assert result == pytest.approx(2.0)


def test_zero_intensity_contrast_division_is_suppressed():
    with np.errstate(divide="raise", invalid="raise"):
        fmap = map_fourier_image(np.zeros((64, 64)), numR=8, numPhi=30)

    assert np.all(np.isnan(fmap["contrast"]))
    assert np.all(fmap["Iib"] == 0.0)


def test_measure_fourier_returns_nan_when_a2_profile_is_invalid():
    fmap = {
        "r": np.array([1.0, 2.0, 3.0]),
        "contrast": np.array([1.0, 3.0, 1.0]),
        "I": {2: np.ones(3)},
        "A": {2: np.full(3, np.nan)},
        "phase": {2: np.full(3, np.nan)},
    }

    measurement = measureFourier(fmap)

    assert np.isnan(measurement.A2)
    assert np.isnan(measurement.r_A2_max)
    assert np.isnan(measurement.bar_pa)


def test_measure_fourier_radial_bounds_and_diagnostics(capsys):
    x, y, log_density = _load_galaxy("galaxy2.dat")
    fmap = map_fourier(x, y, 10.0 ** log_density, numR=40, numPhi=120)
    measurement = measureFourier(fmap, rmin=0.3, rmax=3.5)

    assert np.all(measurement.r >= 0.3)
    assert np.all(measurement.r <= 3.5)
    assert np.isfinite(measurement.bar_length)

    measurement.print_diagnostics()
    captured = capsys.readouterr().out
    assert "Guo et al. (2019)" in captured
    assert "bar strength A2" in captured


@pytest.mark.parametrize("filename", ["galaxy1.dat", "galaxy2.dat", "galaxy3.dat"])
def test_fourier_bar_length_on_bundled_galaxy_data(filename):
    x, y, log_density = _load_galaxy(filename)
    linear_density = 10.0 ** log_density

    fmap = map_fourier(x, y, linear_density, numR=40, numPhi=120)
    measurement = measureFourier(fmap)

    assert np.isfinite(measurement.bar_length)
    assert 0.5 < measurement.bar_length < 3.0
    assert measurement.bar_length > measurement.r_peak
    assert np.isfinite(measurement.ohta_bar_length)
    assert measurement.A2 > 0.4


def test_map_fourier_image_infers_centered_pixel_coordinates():
    _, _, log_density = _load_galaxy("galaxy2.dat")
    linear_density = 10.0 ** log_density

    fmap = map_fourier_image(linear_density, numR=40, numPhi=120)
    measurement = measureFourier(fmap)

    # 256 pixels span [-6, 6], so pixel scale is 255 / 12 = 21.25 px per unit
    assert np.isfinite(measurement.bar_length)
    assert 15.0 < measurement.bar_length < 40.0


def test_map_fourier_image_matches_explicit_centered_coordinates():
    _, _, log_density = _load_galaxy("galaxy2.dat")
    density = 10.0 ** log_density
    y, x = np.indices(density.shape, dtype=float)
    x -= (density.shape[1] - 1.0) / 2.0
    y -= (density.shape[0] - 1.0) / 2.0
    options = dict(numR=32, numPhi=90, inclination=np.deg2rad(28.0),
                   disc_pa=np.deg2rad(17.0))

    from_image = map_fourier_image(density, **options)
    from_coordinates = map_fourier(x, y, density, **options)

    assert np.allclose(from_image["r"], from_coordinates["r"])
    assert np.allclose(from_image["I_grid"], from_coordinates["I_grid"], equal_nan=True)
    for mode in from_image["A"]:
        assert np.allclose(from_image["A"][mode], from_coordinates["A"][mode], equal_nan=True)


@pytest.mark.parametrize(
    "options, match",
    [
        ({"numR": 1}, "numR must be at least 2"),
        ({"max_m": -1}, "max_m must be non-negative"),
        ({"max_m": 5, "numPhi": 10}, "numPhi must be at least"),
        ({"rmin": -0.1}, "rmin must be non-negative"),
        ({"rmin": np.nan}, "rmin and rmax must be finite"),
        ({"rmax": np.nan}, "rmin and rmax must be finite"),
        ({"inclination": np.nan}, "inclination must be finite"),
        ({"disc_pa": np.inf}, "disc_pa must be finite"),
    ],
)
def test_map_fourier_rejects_invalid_sampling_and_bounds(options, match):
    X, Y = np.indices((32, 32), dtype=float)
    X -= 15.5
    Y -= 15.5
    Z = np.ones((32, 32))

    with pytest.raises(ValueError, match=match):
        map_fourier(X, Y, Z, **options)


def test_map_fourier_rejects_radial_bins_with_too_few_azimuths():
    X, Y = np.indices((8, 8), dtype=float)
    X -= 3.5
    Y -= 3.5

    with pytest.raises(ValueError, match="No annulus has enough populated"):
        map_fourier(X, Y, np.ones((8, 8)), rmax=5.0, numR=40, numPhi=60)


def test_map_fourier_rejects_non_two_dimensional_coordinates_or_image():
    X, Y = np.indices((16, 16), dtype=float)

    with pytest.raises(ValueError, match="must be 2D arrays"):
        map_fourier(X.ravel(), Y.ravel(), np.ones((256,)))


def test_measure_fourier_rejects_radial_bounds_without_valid_bins():
    _, _, log_density = _load_galaxy("galaxy2.dat")
    fmap = map_fourier_image(10.0 ** log_density, numR=32, numPhi=90)

    with pytest.raises(ValueError, match="no valid positive contrast values"):
        measureFourier(fmap, rmin=float(fmap["r"][-1] + 1.0))


@pytest.mark.parametrize(
    "fmap",
    [
        {"I": {2: np.ones(2)}},
        {"contrast": np.ones(2)},
        {"contrast": np.ones(2), "I": {}},
    ],
)
def test_measure_fourier_requires_contrast_and_mode_two(fmap):
    with pytest.raises(ValueError, match="must include contrast and modes up to m=6"):
        measureFourier(fmap)


@pytest.mark.parametrize("shape", [(8,), (1, 8), (8, 1)])
def test_map_fourier_image_requires_a_two_dimensional_image(shape):
    with pytest.raises(ValueError, match="Z must"):
        map_fourier_image(np.ones(shape))


def test_map_fourier_and_measure_validate_inputs():
    X, Y = np.indices((16, 16), dtype=float)

    with pytest.raises(ValueError, match="same shape"):
        map_fourier(X, Y, np.ones((8, 8)))

    with pytest.raises(ValueError, match="at least one finite value"):
        map_fourier(X, Y, np.full((16, 16), np.nan))

    with pytest.raises(ValueError, match="inclination"):
        map_fourier(X, Y, np.ones((16, 16)), inclination=np.pi / 2.0)

    with pytest.raises(ValueError, match="rmin must be less than rmax"):
        map_fourier(X, Y, np.ones((16, 16)), rmin=2.0, rmax=1.0)

    # Low max_m cannot compute Ib/Iib contrast
    fmap_low = map_fourier(X - 7.5, Y - 7.5, np.ones((16, 16)), max_m=2, numR=4, numPhi=16)
    with pytest.raises(ValueError, match="max_m >= 6"):
        measureFourier(fmap_low)

    # Negative log-density input should raise a clear error in measureFourier
    fmap_neg = map_fourier(X - 7.5, Y - 7.5, np.full((16, 16), -5.0), numR=4, numPhi=16)
    with pytest.raises(ValueError, match="linear intensity"):
        measureFourier(fmap_neg)
