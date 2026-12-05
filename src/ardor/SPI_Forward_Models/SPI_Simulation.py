# -*- coding: utf-8 -*-
"""
Created on Tue Mar 19 20:58:28 2024

@author: Nate Whitsett
"""

import ardor.Flares.Flare as Flare
import ardor.Flares.aflare as aflare
from ardor.Flares.flare_rates import nonflaring_probability_per_two_minute_cadence, spi_flaring_probability_per_two_minute_cadence
import ardor.Utils.Utils as U
from tdpy.dynamics import pericenter_distance
from tdpy.numerics import find_nearest
import ardor.SPI_Forward_Models.Orbit_Model_Library as OML
import numpy as np
from scipy.integrate import simpson
import warnings
from scipy.interpolate import interp1d
from scipy.stats import vonmises
import ardor.Utils.Utils as UT
warnings.filterwarnings("ignore", category=DeprecationWarning)
warnings.filterwarnings("ignore", category=UserWarning)

font = {'family': 'serif',
        'color':  'black',
        'weight': 'normal',
        'size': 14,
        }
#### FORWARD MODEL PDFS ####
def SPI_kappa(kappa,loc, num):
    phase = np.linspace(0,1,num=num)
    base = vonmises.pdf(UT.range_shift(phase, 0, 1, -np.pi, np.pi), kappa = kappa, loc = UT.range_shift(loc, 0, 1, -np.pi, np.pi))*2*np.pi
    return base, phase

def SPI_Geo(period, e, a, Rst, arg_peri, los_factor):
    Rst = Rst*0.00465047
    lower,upper = OML.secondary_eclipse_true_anomaly_range_exact(a, e, 90, 180 + arg_peri, Rst, period)
    lower = U.range_shift(lower, 0, 2*np.pi, 0, 360)
    upper = U.range_shift(upper, 0, 2*np.pi, 0, 360)
    phase, dist, rot = OML.orbit_pos_v_time(period, e, a, phase = True, arg_periastron= 180, orbit_length=500)
    norm_orbit = (dist)**-3
    for idx, values in enumerate(phase):
        a = U.boundary_conditions(U.range_shift(lower - los_factor, 0, 360, 0, 1), 0, 1)

        b = U.boundary_conditions(U.range_shift(upper + los_factor, 0, 360, 0, 1), 0, 1)

        if a < b:
            if values > a and values < b:
                norm_orbit[idx] = 0
        elif b < a:
            if values < b or values > a:
                norm_orbit[idx] = 0
    normalized = norm_orbit/simpson(norm_orbit, x=phase)
    return normalized, phase

def SPI_Geo_flare_injection(light_curve, period, a, e, Rst, arg_periastron, los_factor, sp_type='G',
                              flare_type = 'Flaring', fast = False):
    location_list = []
    ## Approximate flare rate per 2 minute cadence of flaring M/F stars (~0.5 flares/day)
    flaring_rate = spi_flaring_probability_per_two_minute_cadence(sp_type)
    if flaring_rate is not None:
        rate = flaring_rate
    ## Poor statistics on this, but G type stars flare ~2e-5 per 2 minute cadence
    if not (sp_type == 'K') and flare_type == 'Not Flaring':
        rate = nonflaring_probability_per_two_minute_cadence()
    ## Adjust times for 20s cadence
    if fast == True:
        rate /= 6
    lc = Flare.TESS_data_extract(light_curve)
    length = len(lc.time)
    model, b = SPI_Geo(period, e, a, Rst, arg_periastron, los_factor)
    ## Assume phase is random to begin each light curve. Periastron at 0.5
    random_time = lc.time[int(len(lc.time)/2)]
    phase_array = Flare.phase_folder(lc.time, period, random_time)
    ## Iterate over the time scale of the light curve
    flares = 0
    for interval in range(length - 200):
        phase = phase_array[interval]
        flare_check = np.random.random()
        flare_rate = model[find_nearest(b, phase)]*rate
        if flare_rate >= flare_check:
            location = _redraw_nearby_flare_location(
                interval, location_list, length, lambda low, high: np.random.randint(low, high))
            _inject_flare_profile(lambda: lc.time, lambda: lc.flux, location)
            location_list.append(location)
            flares += 1
    return lc, random_time

def SPI_Cubic(ratio, loc, e, a, period, length = 200):
    probability_density = []
    # bool_list = []
    time, position, rot_time = OML.orbit_pos_v_time(period, e, a, orbit_length = length,  arg_periastron=loc)
    for distance in position:
    #     if distance > star.Alfven:
    #         bool_list.append(0)
    #     if distance <= star.Alfven:
    #         bool_list.append(1)
        probability = ((distance)/(pericenter_distance(a, e)))**-3
        probability_density.append(probability)
    phase = (time/period)
    rot_phase = rot_time/period
    uni = np.ones(len(probability_density))
    normalized_dist = probability_density/simpson(probability_density, x = phase, dx = 0.01)
    probability_density = np.array((np.array(normalized_dist)*ratio + np.array(uni))/simpson(np.array(normalized_dist)*ratio + np.array(uni),x=phase, dx=0.01))
    print(simpson(probability_density, x=phase, dx=0.01))
    return rot_phase, probability_density


##### FLARE INJECTION IMPLEMENTATIONS #######
def amp_log_normal(n):
    value = np.random.lognormal(mean = 0.020744, sigma = 4.33924339, size = n)
    return value

def FWHM_uniform(n):
    return np.random.uniform(0.001388888, 0.041)


def _redraw_nearby_flare_location(location, previous_locations, length, draw):
    """Redraw in previous-location order with one shared attempt limit."""
    counter = 0
    for previous in previous_locations:
        while location > previous - 100 and location < previous + 100 and counter < 10000:
            location = draw(50, length-50)
            counter += 1
    return location


def _inject_flare_profile(time_getter, flux_getter, location, sampler_args=()):
    sample_baseline = flux_getter()[location-300:location+300]
    normalized_sample = U.normalize_by_median(sample_baseline)
    FWHM = FWHM_uniform(*sampler_args)
    amp = amp_log_normal(*sampler_args)
    flare_inject = aflare.aflare1(time_getter()[location-300:location+300], time_getter()[location], FWHM, amp)
    normalized_sample_inject = normalized_sample + flare_inject
    flux_getter()[location-300:location+300] = np.median(sample_baseline)*normalized_sample_inject


def SPI_kappa_flare_injection(light_curve, kappa, loc, pl_period, sp_type = 'M', flare_type='Flaring', fast=False, theta_param = 0, phi_param = 0):
    rng = np.random.default_rng()
    location_list = []
    ## Approximate flare rate per 2 minute cadence of flaring M/F stars (~0.5 flares/day)
    flaring_rate = spi_flaring_probability_per_two_minute_cadence(sp_type)
    if flaring_rate is not None:
        rate = flaring_rate
    ## Poor statistics on this, but G type stars flare ~2e-5 per 2 minute cadence
    if not (sp_type == 'K') and flare_type == 'Not Flaring':
        rate = nonflaring_probability_per_two_minute_cadence()
    ## Adjust times for 20s cadence
    if fast == True:
        rate /= 6
    lc = Flare.TESS_data_extract(light_curve)
    time = np.asarray(getattr(lc.time, 'value', lc.time))
    length = len(time)
    model, a = SPI_kappa(kappa, loc, length)
    ## Assume phase is random to begin each light curve. Periastron at 0.5
    random_time = lc.time[0] + rng.random()*pl_period
    phase_array = U.phase_from_epoch(time, pl_period, getattr(random_time, 'value', random_time), shift_epoch_first=True)
    ## Iterate over the time scale of the light curve
    flares = 0
    for interval in range(length - 200):
        phase = phase_array[interval]
        flare_check = rng.random()
        flare_rate = model[find_nearest(a, phase)]*rate
        if flare_rate >= flare_check:
            location = _redraw_nearby_flare_location(
                interval, location_list, length, lambda low, high: rng.integers(low, high))
            _inject_flare_profile(lambda: time, lambda: lc.flux, location, (rng,))
            location_list.append(location)
            flares += 1
    return lc, random_time


def SPI_cubic_flare_injection(light_curve, star, planet, sp_type = 'M', fast=False, theta_param = 0, phi_param = 0, prior_model = True,model = None, phases = np.linspace(0, 1, num=100)):
    location_list = []
    ## Approximate flare rate per 2 minute cadence of flaring M/F stars (~0.5 flares/day)
    flaring_rate = spi_flaring_probability_per_two_minute_cadence(sp_type)
    if flaring_rate is not None:
        rate = flaring_rate
    ## Adjust times for 20s cadence
    if fast == True:
        rate /= 6
    lc = Flare.tier0(light_curve)
    length = len(lc.time)
    if prior_model == False:
        model, x = OML.probability_density(star, planet, periastron_index = 1)

    ## Assume phase is random to begin each light curve. Periastron at 0.5
    random_time = np.random.random()*(planet.period)
    phase_array = U.phase_from_epoch(lc.time, planet.period, random_time, shift_epoch_first=True)
    ## Iterate over the time scale of the light curve
    flares = 0
    for interval in range(length - 200):
        phase = phase_array[interval]
        flare_check = np.random.random()
        flare_rate = model[find_nearest(phases, phase)]*rate
        if flare_rate >= flare_check:
            location = interval
            _inject_flare_profile(lambda: lc.time, lambda: lc.flux, location)
            location_list.append(location)
            flares += 1
    return lc, random_time


def SPI_kappa_flare_injection_arrays(time, flux, kappa, loc, pl_period, sp_type='M', flare_type='Flaring'):
    rng = np.random.default_rng()
    location_list = []
    ## Approximate flare rate per 2 minute cadence of flaring M/F stars (~0.5 flares/day)
    flaring_rate = spi_flaring_probability_per_two_minute_cadence(sp_type)
    if flaring_rate is not None:
        rate = flaring_rate
    ## Poor statistics on this, but G type stars flare ~2e-5 per 2 minute cadence
    if not (sp_type == 'K') and flare_type == 'Not Flaring':
        rate = nonflaring_probability_per_two_minute_cadence()
    ## Convert from 2 minute cadence to 12 minute cadence
    rate *= 6

    time = np.asarray(time)
    flux = np.asarray(flux).copy()
    length = len(time)
    model, a = SPI_kappa(kappa, loc, length)
    ## Assume phase is random to begin each light curve. Periastron at 0.5
    random_time = time[0] + rng.random()*pl_period
    phase_array = U.phase_from_epoch(time, pl_period, random_time, shift_epoch_first=True)
    ## Iterate over the time scale of the light curve
    flares = 0
    for interval in range(length - 200):
        phase = phase_array[interval]
        flare_check = rng.random()
        flare_rate = model[find_nearest(a, phase)]*rate
        if flare_rate >= flare_check:
            location = _redraw_nearby_flare_location(
                interval, location_list, length, lambda low, high: rng.integers(low, high))
            _inject_flare_profile(lambda: time, lambda: flux, location, (rng,))
            location_list.append(location)
            flares += 1
    return location_list, flux, random_time
