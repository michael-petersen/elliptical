"""
fourier

Azimuthal Fourier mapping of 2D galaxy images and bar length estimation
following Guo et al. (2019).

References
----------
Guo et al. (2019), MNRAS, 482, 1733
    https://ui.adsabs.harvard.edu/abs/2019MNRAS.482.1733G/abstract
Aguerri et al. (2000), A&A, 361, 841
Ohta, Hamabe & Wakamatsu (1990), ApJ, 357, 71
"""

import numpy as np


def _deproject_coordinates(X, Y, xc=0.0, yc=0.0, inclination=0.0, disc_pa=0.0):
    """Transform sky coordinates into a face-on disc frame.

    Parameters
    ----------
    X, Y : 2D ndarray
        Image coordinates.
    xc, yc : float
        Centre coordinates of the galaxy.
    inclination : float
        Disc inclination angle in radians, with ``|inclination| < pi / 2``.
    disc_pa : float
        Position angle of the disc major axis (line of nodes) in radians,
        measured counter-clockwise from the ``+x`` axis.
    """
    if not np.isfinite(inclination) or abs(inclination) >= np.pi / 2.0:
        raise ValueError("inclination must be finite with |inclination| < pi / 2")
    if not np.isfinite(disc_pa):
        raise ValueError("disc_pa must be finite")

    dx = X - xc
    dy = Y - yc

    if inclination == 0.0 and disc_pa == 0.0:
        return dx, dy

    cos_pa = np.cos(disc_pa)
    sin_pa = np.sin(disc_pa)
    x_maj = dx * cos_pa + dy * sin_pa
    y_min = -dx * sin_pa + dy * cos_pa
    y_deproj = y_min / np.cos(inclination)
    return x_maj, y_deproj


def map_fourier_image(Z, rmin=None, rmax=None, numR=32, numPhi=120, max_m=6,
                      xc=0.0, yc=0.0, inclination=0.0, disc_pa=0.0):
    """Map azimuthal Fourier modes using centered pixel coordinates for a 2D image.

    The generated x coordinates increase across columns and y coordinates
    increase across rows, with both axes centered on zero (matching
    :func:`elliptical.trace.map_ellipses_image`).

    All radial, azimuthal, and deprojection arguments are passed through to
    :func:`map_fourier`.
    """
    Z = np.asarray(Z, dtype=float)
    if Z.ndim != 2:
        raise ValueError("Z must be a 2D image")
    if min(Z.shape) < 2:
        raise ValueError("Z must have at least two pixels along each axis")

    y, x = np.indices(Z.shape, dtype=float)
    x -= (Z.shape[1] - 1.0) / 2.0
    y -= (Z.shape[0] - 1.0) / 2.0

    return map_fourier(
        x, y, Z,
        rmin=rmin, rmax=rmax, numR=numR, numPhi=numPhi, max_m=max_m,
        xc=xc, yc=yc, inclination=inclination, disc_pa=disc_pa,
    )


def map_fourier(X, Y, Z, rmin=None, rmax=None, numR=32, numPhi=120, max_m=6,
                xc=0.0, yc=0.0, inclination=0.0, disc_pa=0.0):
    """Compute radial azimuthal Fourier decomposition of a 2D image.

    Pixels are optionally deprojected to face-on coordinates and binned onto a
    polar ``(r, phi)`` grid, following Section 4.2 of Guo et al. (2019). For
    each radial annulus, the azimuthal surface-brightness profile is decomposed
    into Fourier modes ``m = 0, 1, ..., max_m``:

    .. math::

        I(r, \\phi) = I_0(r) + \\sum_{m=1}^{m_{\\max}}
            \\left[a_m(r) \\cos(m\\phi) + b_m(r) \\sin(m\\phi)\\right]

    with Fourier amplitudes ``I_0 = a_0`` and ``I_m = sqrt(a_m^2 + b_m^2)``
    for ``m >= 1``, relative amplitudes ``A_m = I_m / I_0``, and phase angles
    ``phi_m = atan2(b_m, a_m) / m``.

    When ``max_m >= 6``, the bar and inter-bar intensities from Ohta et al.
    (1990), Aguerri et al. (2000), and Guo et al. (2019) are also computed:

    .. math::

        I_b = I_0 + I_2 + I_4 + I_6, \\qquad
        I_{ib} = I_0 - I_2 + I_4 - I_6

    Parameters
    ----------
    X, Y : 2D ndarray
        Coordinate arrays for the image (same shape as ``Z``).
    Z : 2D ndarray
        Linear surface brightness or surface density values at ``(X, Y)``.
    rmin : float, optional
        Inner radial bound. Defaults to ``0.0``.
    rmax : float, optional
        Outer radial bound. Defaults to the inscribed radius
        ``min(max(|X - xc|), max(|Y - yc|))`` so every annulus lies inside the
        image footprint.
    numR : int, optional
        Number of radial bins. Default is ``32``.
    numPhi : int, optional
        Number of azimuthal bins spanning ``[0, 2*pi)``. Default is ``120``
        (3 degree bins, matching Guo et al. 2019).
    max_m : int, optional
        Maximum Fourier harmonic order to compute. Default is ``6``.
    xc, yc : float, optional
        Galaxy centre coordinates. Default is ``(0.0, 0.0)``.
    inclination : float, optional
        Disc inclination in radians for face-on deprojection. Default is ``0.0``.
    disc_pa : float, optional
        Disc major-axis position angle in radians. Default is ``0.0``.

    Returns
    -------
    F : dict
        Dictionary containing radial bin centres ``'r'``, bin edges ``'redges'``,
        azimuthal bin centres ``'phi'``, polar intensity map ``'I_grid'``,
        Fourier mode amplitudes ``'I'``, cosine/sine coefficients ``'a'`` and
        ``'b'``, relative amplitudes ``'A'``, phase angles ``'phase'``, and
        (when ``max_m >= 6``) ``'Ib'``, ``'Iib'``, and ``'contrast'``
        (``Ib / Iib``).
    """
    X = np.asarray(X, dtype=float)
    Y = np.asarray(Y, dtype=float)
    Z = np.asarray(Z, dtype=float)

    if X.ndim != 2 or Y.ndim != 2 or Z.ndim != 2:
        raise ValueError("X, Y, and Z must be 2D arrays")
    if X.shape != Z.shape or Y.shape != Z.shape:
        raise ValueError("X, Y, and Z must have the same shape")
    if not np.any(np.isfinite(Z)):
        raise ValueError("Z must contain at least one finite value")
    if int(numR) < 2:
        raise ValueError("numR must be at least 2")
    if int(max_m) < 0:
        raise ValueError("max_m must be non-negative")
    if int(numPhi) < max(8, 2 * int(max_m) + 1):
        raise ValueError("numPhi must be at least max(8, 2 * max_m + 1)")

    numR = int(numR)
    numPhi = int(numPhi)
    max_m = int(max_m)

    x_deproj, y_deproj = _deproject_coordinates(
        X, Y, xc=xc, yc=yc, inclination=inclination, disc_pa=disc_pa
    )
    r = np.hypot(x_deproj, y_deproj)
    phi = np.mod(np.arctan2(y_deproj, x_deproj), 2.0 * np.pi)

    if rmin is None:
        rmin = 0.0
    if rmax is None:
        rmax = float(min(
            xc - np.nanmin(X), np.nanmax(X) - xc,
            yc - np.nanmin(Y), np.nanmax(Y) - yc,
        ))

    rmin = float(rmin)
    rmax = float(rmax)
    if not np.isfinite(rmin) or not np.isfinite(rmax):
        raise ValueError("rmin and rmax must be finite")
    if rmin < 0.0:
        raise ValueError("rmin must be non-negative")
    if rmin >= rmax:
        raise ValueError("rmin must be less than rmax")

    redges = np.linspace(rmin, rmax, numR + 1)
    rcenters = 0.5 * (redges[:-1] + redges[1:])
    pedges = np.linspace(0.0, 2.0 * np.pi, numPhi + 1)
    pcenters = 0.5 * (pedges[:-1] + pedges[1:])
    dphi = 2.0 * np.pi / numPhi

    r_idx = np.searchsorted(redges, r, side="right") - 1
    p_idx = np.searchsorted(pedges, phi, side="right") - 1
    p_idx = np.clip(p_idx, 0, numPhi - 1)
    valid = (r_idx >= 0) & (r_idx < numR) & np.isfinite(Z)

    sums = np.zeros((numR, numPhi), dtype=float)
    counts = np.zeros((numR, numPhi), dtype=int)
    np.add.at(sums, (r_idx[valid], p_idx[valid]), Z[valid])
    np.add.at(counts, (r_idx[valid], p_idx[valid]), 1)

    I_grid = np.full((numR, numPhi), np.nan, dtype=float)
    populated = counts > 0
    I_grid[populated] = sums[populated] / counts[populated]

    amps = {m: np.full(numR, np.nan, dtype=float) for m in range(max_m + 1)}
    a_coeffs = {m: np.full(numR, np.nan, dtype=float) for m in range(max_m + 1)}
    b_coeffs = {m: np.full(numR, np.nan, dtype=float) for m in range(1, max_m + 1)}
    rel_amps = {m: np.full(numR, np.nan, dtype=float) for m in range(1, max_m + 1)}
    phases = {m: np.full(numR, np.nan, dtype=float) for m in range(1, max_m + 1)}

    min_phi_samples = max(8, 2 * max_m + 1)
    cos_table = {m: np.cos(m * pcenters) for m in range(1, max_m + 1)}
    sin_table = {m: np.sin(m * pcenters) for m in range(1, max_m + 1)}

    if not np.any(np.count_nonzero(populated, axis=1) >= min_phi_samples):
        raise ValueError(
            "No annulus has enough populated azimuthal bins; "
            "reduce numR or adjust the radial range to include more pixels"
        )

    for ir in range(numR):
        row = I_grid[ir]
        ok = np.isfinite(row)
        if np.count_nonzero(ok) < min_phi_samples:
            continue

        if np.all(ok):
            profile = row
        else:
            # Periodic linear interpolation across sparse azimuthal bins
            xp = pcenters[ok]
            yp = row[ok]
            xp_ext = np.concatenate((xp - 2.0 * np.pi, xp, xp + 2.0 * np.pi))
            yp_ext = np.concatenate((yp, yp, yp))
            profile = np.interp(pcenters, xp_ext, yp_ext)

        a0 = float(np.sum(profile) * dphi / (2.0 * np.pi))
        a_coeffs[0][ir] = a0
        amps[0][ir] = a0

        for m in range(1, max_m + 1):
            am = float(np.sum(profile * cos_table[m]) * dphi / np.pi)
            bm = float(np.sum(profile * sin_table[m]) * dphi / np.pi)
            amp_m = float(np.hypot(am, bm))
            a_coeffs[m][ir] = am
            b_coeffs[m][ir] = bm
            amps[m][ir] = amp_m
            phases[m][ir] = float(np.arctan2(bm, am) / m)
            if a0 > 0.0:
                rel_amps[m][ir] = amp_m / a0

    result = {
        "r": rcenters,
        "redges": redges,
        "phi": pcenters,
        "I_grid": I_grid,
        "I": amps,
        "a": a_coeffs,
        "b": b_coeffs,
        "A": rel_amps,
        "phase": phases,
    }

    if max_m >= 6:
        I0 = amps[0]
        I2 = amps[2]
        I4 = amps[4]
        I6 = amps[6]
        Ib = I0 + I2 + I4 + I6
        Iib = I0 - I2 + I4 - I6
        with np.errstate(divide="ignore", invalid="ignore"):
            contrast = np.where((I0 > 0.0) & (Iib > 0.0), Ib / Iib, np.nan)
        result["Ib"] = Ib
        result["Iib"] = Iib
        result["contrast"] = contrast

    return result


def _find_outer_crossing(r, values, peak_idx, threshold):
    """Find the first downward crossing of ``threshold`` outward from ``peak_idx``."""
    if not np.isfinite(threshold):
        return np.nan
    if values[peak_idx] <= threshold:
        return np.nan

    for idx in range(peak_idx, len(r) - 1):
        v0 = values[idx]
        v1 = values[idx + 1]
        if v0 == v1:
            if v0 == threshold:
                return float(r[idx])
            continue
        if v0 >= threshold and v1 < threshold:
            frac = (v0 - threshold) / (v0 - v1)
            return float(r[idx] + frac * (r[idx + 1] - r[idx]))

    if values[-1] == threshold:
        return float(r[-1])

    return np.nan


class measureFourier(object):
    """Measure Fourier bar length and bar strength following Guo et al. (2019).

    Implements the Fourier bar length criterion from Guo et al. (2019, Section
    4.2; originally Aguerri et al. 2000):

    .. math::

        \\left(\\frac{I_b}{I_{ib}}\\right)_{\\mathrm{thresh}} =
            \\frac{1}{2}\\left[
                \\left(\\frac{I_b}{I_{ib}}\\right)_{\\max}
                - \\left(\\frac{I_b}{I_{ib}}\\right)_{\\min}
            \\right]
            + \\left(\\frac{I_b}{I_{ib}}\\right)_{\\min}

    where ``I_b = I_0 + I_2 + I_4 + I_6`` and ``I_ib = I_0 - I_2 + I_4 - I_6``.
    The bar length ``bar_length`` (``a_{b,f}``) is the outer radius past the
    contrast peak where ``I_b / I_ib`` falls to ``threshold``.

    Also computes the Ohta et al. (1990) fixed-threshold bar length
    (``I_b / I_ib = 2``) and the Guo et al. (2019, Section 4.3) bar strength
    ``A2 = max(I_2 / I_0)``.

    Parameters
    ----------
    F : dict
        Output dictionary from :func:`map_fourier` or :func:`map_fourier_image`
        computed with ``max_m >= 6``.
    rmin : float, optional
        Minimum radius to include in the measurement.
    rmax : float, optional
        Maximum radius to include in the measurement.
    """

    def __init__(self, F, rmin=None, rmax=None):
        if "contrast" not in F or "I" not in F or 2 not in F["I"]:
            raise ValueError(
                "Fourier map must include contrast and modes up to m=6 (use max_m >= 6)"
            )

        r = np.asarray(F["r"], dtype=float)
        contrast = np.asarray(F["contrast"], dtype=float)
        A2_profile = np.asarray(F["A"][2], dtype=float)
        phi2_profile = np.asarray(F["phase"][2], dtype=float)

        mask = np.ones(len(r), dtype=bool)
        if rmin is not None:
            mask &= r >= float(rmin)
        if rmax is not None:
            mask &= r <= float(rmax)

        self.r = r[mask]
        self.contrast = contrast[mask]
        self.A2_profile = A2_profile[mask]
        self.phi2_profile = phi2_profile[mask]

        valid_c = np.isfinite(self.r) & np.isfinite(self.contrast)
        if not np.any(valid_c):
            raise ValueError(
                "Fourier map contains no valid positive contrast values "
                "(ensure input image is linear intensity, not log density)"
            )

        r_c = self.r[valid_c]
        c_v = self.contrast[valid_c]

        peak_idx = int(np.argmax(c_v))
        self.contrast_max = float(c_v[peak_idx])
        self.contrast_min = float(np.min(c_v))
        self.r_peak = float(r_c[peak_idx])
        self.threshold = 0.5 * (self.contrast_max - self.contrast_min) + self.contrast_min

        peak_row = int(np.flatnonzero(valid_c)[peak_idx])
        stop_row = peak_row + 1
        while stop_row < len(self.r) and valid_c[stop_row]:
            stop_row += 1
        crossing_r = self.r[peak_row:stop_row]
        crossing_c = self.contrast[peak_row:stop_row]

        if np.isclose(self.contrast_max, self.contrast_min):
            self.bar_length = np.nan
        else:
            self.bar_length = _find_outer_crossing(
                crossing_r, crossing_c, 0, self.threshold
            )

        self.ohta_bar_length = _find_outer_crossing(
            crossing_r, crossing_c, 0, 2.0
        )

        valid_a2 = np.isfinite(self.r) & np.isfinite(self.A2_profile)
        if np.any(valid_a2):
            r_a2 = self.r[valid_a2]
            a2_v = self.A2_profile[valid_a2]
            phi2_v = self.phi2_profile[valid_a2]
            a2_idx = int(np.argmax(a2_v))
            self.A2 = float(a2_v[a2_idx])
            self.r_A2_max = float(r_a2[a2_idx])
            self.bar_pa = float(phi2_v[a2_idx])
        else:
            self.A2 = np.nan
            self.r_A2_max = np.nan
            self.bar_pa = np.nan

    def print_diagnostics(self):
        """Print summary Fourier bar measurements."""
        print("{0:5.4f} | Guo et al. (2019) Fourier bar length (threshold={1:5.4f})".format(
            self.bar_length, self.threshold
        ))
        print("{0:5.4f} | Ohta et al. (1990) Fourier bar length (Ib/Iib=2)".format(
            self.ohta_bar_length
        ))
        print("{0:5.4f} | bar strength A2 = max(I2/I0) (at r={1:5.4f})".format(
            self.A2, self.r_A2_max
        ))


def guo_bar_length(F, rmin=None, rmax=None):
    """Return the Guo et al. (2019) Fourier bar length ``a_{b,f}`` for a Fourier map."""
    return measureFourier(F, rmin=rmin, rmax=rmax).bar_length
