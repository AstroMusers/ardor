'''
Hold the analytic flare model

Could also put other simple flare models in here, e.g. polynomial from Balona (2015)
'''

import numpy as np

from tdpy.exoplanet import davenport_flare_area, evaluate_davenport_flare


def aflare(t, p):
    """
    This is the Analytic Flare Model from the flare-morphology paper.
    Reference Davenport et al. (2014) http://arxiv.org/abs/1411.3723

    Note: this model assumes the flux before the flare is zero centered

    Parameters
    ----------
    t : 1-d array
        The time array to evaluate the flare over
    p : 1-d array
        p == [tpeak, fwhm (units of time), amplitude (units of flux)] x N

    Returns
    -------
    flare : 1-d array
        The flux of the flare model evaluated at each time
    """
    Nflare = int(np.floor(len(p) / 3.0))
    flare = np.zeros_like(t, dtype=float)
    for i in range(Nflare):
        flare = flare + evaluate_davenport_flare(t, p[i * 3], p[i * 3 + 1], p[i * 3 + 2])
    return flare


def aflare1(t, tpeak, fwhm, ampl):
    '''
    The Analytic Flare Model evaluated for a single-peak (classical).
    Reference Davenport et al. (2014) http://arxiv.org/abs/1411.3723

    Parameters
    ----------
    t : 1-d array
        The time array to evaluate the flare over
    tpeak : float
        The time of the flare peak
    fwhm : float
        The "Full Width at Half Maximum", timescale of the flare
    ampl : float
        The amplitude of the flare

    Returns
    -------
    flare : 1-d array
        The flux of the flare model evaluated at each time
    '''
    return evaluate_davenport_flare(t, tpeak, fwhm, ampl)


def flare_total_area(fwhm, ampl):
    """Analytical integrated area for Davenport et al. (2014) flare model."""
    return davenport_flare_area(fwhm, ampl)


def exp_decay(x, a, b, c):
    """Exponential decay function for flare fitting: a * exp(-b * x) + c."""
    return a * np.exp(-b * x) + c
