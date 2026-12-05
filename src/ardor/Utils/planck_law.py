# -*- coding: utf-8 -*-
"""
Created on Fri Nov  3 13:59:11 2023

@author: Nathan
"""
import numpy as np
from scipy.integrate import simpson

from tdpy.astro import nominal_solar_radius_m as _nominal_solar_radius_m
from tdpy.astro import rounded_boltzmann_constant_j_per_k
from tdpy.stellar import stefan_boltzmann_constant_si

from tdpy.astro import seconds_per_day as _seconds_per_day


_SOLAR_RADIUS_M = _nominal_solar_radius_m()  # [m / R_sun]


def nominal_flare_temperature_k():
    """Return the flare-energy model's adopted blackbody temperature [K]."""
    return 9000


def flare_day_seconds():
    """Return the historical integer conversion from days to seconds [s / day]."""
    return int(_seconds_per_day())


def flare_energy_from_integral(flare_temperature, integral, stellar_radius, color_factor, seconds_per_unit):
    """Return the retained flare-energy scaling [erg] for temperature [K] and radius [R_sun]."""
    return (stefan_boltzmann_constant_si(convention='rounded') * flare_temperature**4 * integral * np.pi
            * (stellar_radius * _SOLAR_RADIUS_M * stellar_radius * _SOLAR_RADIUS_M)
            * color_factor * 1e7 * seconds_per_unit)


def planck_law(lambda0, T):
    '''
    Returns the spectral flux density at a specified wavelength
    and blackbody temperature.

    Parameters
    ----------
    lambda0 : float or array-like
        Wavelength (cm)
    T : float
        Blackbody temperature (K)

    Returns
    -------
    array
        Returns the spectral density at a specified blackbody temperature, T,
        at a specified wavelength, lambda0

    '''
    h = 6.626e-27
    k = rounded_boltzmann_constant_j_per_k() * 1e7  # [erg / K]
    c = 2.997e10
    lambda0 = np.asarray(lambda0, dtype=float)
    return ((h * c**2) / (lambda0**5)) / np.expm1((h * c) / (lambda0 * k * T))


def planck_integrator(lambda_min, lambda_max, Teff, num=50):
    """Integrate Planck spectral flux density over a wavelength range."""
    lambda_range = np.linspace(lambda_min, lambda_max, num=num)
    spectral_density = planck_law(lambda_range, Teff)
    return simpson(spectral_density, x=lambda_range)
