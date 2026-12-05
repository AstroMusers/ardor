"""Filename rules for TESS light-curve products."""


def is_fast_tess_lightcurve(filename):
    """Return whether a filename has the TESS fast-cadence suffix."""
    return filename.endswith('a_fast-lc.fits')