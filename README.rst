========
elliptical
========

.. image:: https://coveralls.io/repos/github/michael-petersen/elliptical/badge.svg?branch=main
    :target: https://coveralls.io/github/michael-petersen/elliptical?branch=main

``elliptical`` maps isophotal ellipses on two-dimensional images and provides
measurements used to estimate barred-galaxy properties.

Install
-------

Install from a source checkout with::

    pip install .

The package requires NumPy, Matplotlib, and scikit-image.

Versioning
----------

Package versions are derived from Git tags with ``setuptools-scm``. Tag a
release commit as ``vX.Y.Z`` (for example, ``v0.3.0``); builds from that tag
use the release version, while commits after it receive a development version.
This uses the Git tag attached to a GitHub Release and does not query GitHub's
API. Untagged source checkouts use ``0.3.0`` as a fallback until the first
version tag is available.

Example: fit ellipses to ``galaxy2.dat``
---------------------------------------

The image below shows the fitted isophotal ellipses for the bundled
``galaxy2.dat`` example -- if you don't like the selected ellipse, that's okay! This is an example of the pitfalls of accepting default bar length measurements. The white curve marks the ellipse selected by the
position-angle-change measurement. The data file contains a shape header,
followed by columns for x, y, and *log* density.

.. image:: galaxy2_ellipses.svg
   :alt: Log-density image from galaxy2.dat with fitted isophotal ellipses
   :align: center
   :width: 75%

This code loads the same data and creates the ellipse map and plot. It uses
centered pixel coordinates; use ``map_ellipses`` instead when you have
physical x and y coordinate arrays.

.. code-block:: python

    from importlib.resources import as_file, files

    import matplotlib.pyplot as plt
    import numpy as np

    from elliptical.measure import measureEllipse
    from elliptical.trace import map_ellipses_image

    resource = files("elliptical").joinpath("data", "galaxy2.dat")
    with as_file(resource) as path:
        shape = tuple(np.genfromtxt(path, max_rows=1).astype(int))
        table = np.genfromtxt(path, skip_header=1)

    log_density = table[:, 2].reshape(shape)
    ellipses = map_ellipses_image(log_density, numZ=64)
    selected = measureEllipse(ellipses).bestellipse

    fig, ax = plt.subplots()
    ax.imshow(
        log_density,
        origin="lower",
        extent=(-127.5, 127.5, -127.5, 127.5),
        cmap="magma",
    )
    for ellipse in ellipses.values():
        ax.plot(ellipse["x"], ellipse["y"], color="#74d7ff", lw=0.65)
    ax.plot(selected["x"], selected["y"], color="white", lw=1.8)
    ax.set(xlabel="x (pixels, centered)", ylabel="y (pixels, centered)")
    ax.set_aspect("equal")
    plt.show()

For a two-dimensional NumPy image without explicit coordinates, use
``map_ellipses_image(image)``. To estimate a bar length with the Fourier
method, pass a *linear intensity* image to ``map_fourier_image`` and measure
the result with ``measureFourier``::

    from elliptical.fourier import map_fourier_image, measureFourier

    fourier_map = map_fourier_image(linear_image)
    bar_length = measureFourier(fourier_map).bar_length

License
-------

This project is Copyright (c) Michael Petersen and licensed under the terms
of the two-clause BSD license. See the ``licenses`` folder for more
information.
