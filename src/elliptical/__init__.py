# Licensed under a 3-clause BSD style license - see LICENSE.rst

"""
elliptical: a package for computing the ellipses on images.
"""

try:
    from ._version import version as __version__
except ImportError:
    # Direct source imports before a package build have no generated version file.
    __version__ = "0+unknown"
__author__ = 'michael-petersen'
