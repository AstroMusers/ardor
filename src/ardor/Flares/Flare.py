# -*- coding: utf-8 -*-
"""
Created on Wed May 31 12:20:10 2023

@author: Nate Whitsett
"""
from astropy.io import fits
from astropy.time import Time, TimeDelta
from astropy.timeseries import LombScargle as LS
from scipy.optimize import curve_fit
from scipy.integrate import quad
from scipy.stats import linregress
import numpy as np
import pandas as pd
import os
import operator
import traceback
from ardor.Flares import aflare
import ardor.SPI_Forward_Models.SPI_Simulation as SPI
import copy
from ardor.Flares import allesfitter_priors
from ardor.Utils.Utils import gap_segment_boundaries, is_fast_tess_lightcurve, normalize_by_median, normalize_flux_and_error, phase_from_epoch, tess_bjd_reference
from ardor.Utils.planck_law import flare_day_seconds, flare_energy_from_integral, nominal_flare_temperature_k
from tdpy.numerics import find_nearest_index, quadrature_pair
from tdpy.plotting import plot_file_path
from tdpy.statistics import finite_values_mask, median_spacing, standardize_by_sample, sum_squared_normalized_residuals
from tdpy.time_series import gap_break_indices
from tdpy.time_units import days_to_minutes, minutes_per_day, seconds_per_minute

from ardor.Data_Query.Data_Query import Query_Transit_Solution, Query_Host_Params, Query_Transit_Solution_TOI, Query_Host_Params_TOI
try:
    import lightkurve as lk
except ImportError:
    lk = None
import collections as c
from matplotlib import pyplot as plt
import re

def _extract_flare_number(filename):
    match = re.search(r'Flare_(\d+)', filename)
    return int(match.group(1)) if match else None

def _extract_sector(filename):
    match = re.search(r'^S(\d+)', filename)
    return int(match.group(1)) if match else None
## Mathematical Functions and Computation
def linear(x, a, b):
    '''
    A linear fit function for exponential decay fitting.

    Parameters
    ----------
    x : numpy array
        Time axis data
    a : float
        multiplicative parameter of the exponential decay function
    b : float
        time constant parameter of the exponential decay function

    Returns
    -------
    numpy array
        Gives exponential decay model output with the given parameters

    '''
    return a - b*x


from ardor.Flares.aflare import exp_decay

def split_by_gap(time, flux, gap_threshold=1.0):
    """Split time and flux arrays at gaps larger than gap_threshold days."""
    boundaries = gap_segment_boundaries(time, gap_threshold)
    time_segments = []
    flux_segments = []
    for start_idx, end_idx in zip(boundaries[:-2], boundaries[1:-1]):
        time_segments.append(time[start_idx:end_idx])
        flux_segments.append(flux[start_idx:end_idx])
    time_segments.append(time[boundaries[-2]:])
    flux_segments.append(flux[boundaries[-2]:])

    return time_segments, flux_segments

def detrend_segment(time, flux, error=None, poly_order=2, sigma_clip=3, max_iter=5):
    """
    Detrend a single segment using iterative sigma-clipping to preserve outliers.

    This function fits a polynomial trend to the data while iteratively removing
    outliers from the fit (but keeping them in the output). This ensures that
    positive outliers (like flares) don't bias the trend fit.

    Parameters
    ----------
    time : array-like
        Time values for the segment
    flux : array-like
        Flux values for the segment
    error : array-like, optional
        Flux uncertainties (not currently used but kept for future enhancements)
    poly_order : int, optional
        Polynomial order for the trend fit (default: 2 for quadratic)
    sigma_clip : float, optional
        Sigma threshold for clipping outliers during fitting (default: 3)
    max_iter : int, optional
        Maximum number of sigma-clipping iterations (default: 5)

    Returns
    -------
    dict
        Dictionary containing:
        - 'time': original time array
        - 'flux': original flux array
        - 'detrended_flux': flux with trend removed
        - 'trend': the fitted trend
        - 'error': original error array (if provided)

    Raises
    ------
    ValueError
        If the polynomial fit cannot be computed for the supplied data or order.
    """
    time = np.array(time)
    flux = np.array(flux)

    # Normalize time to avoid numerical issues in polynomial fitting
    time_norm = standardize_by_sample(time, time)

    # Iterative sigma clipping to find the trend without being affected by outliers
    mask = np.ones(len(flux), dtype=bool)

    for iteration in range(max_iter):
        # Fit polynomial to non-clipped points
        coeffs = np.polyfit(time_norm[mask], flux[mask], poly_order)
        trend_fit = np.polyval(coeffs, time_norm)

        # Calculate residuals
        residuals = flux - trend_fit

        # Sigma clip: remove points that are too far from the trend
        # Only clip negative outliers OR points far in both directions
        # This preserves positive outliers (flares) better
        std_residuals = np.std(residuals[mask])
        if std_residuals == 0:
            break
        new_mask = np.abs(residuals) < sigma_clip * std_residuals

        # Check for convergence
        if np.array_equal(mask, new_mask):
            break

        mask = new_mask

    # Final fit with the clipped data
    coeffs = np.polyfit(time_norm[mask], flux[mask], poly_order)
    trend = np.polyval(coeffs, time_norm)
    detrended_flux = flux - trend + np.median(flux)
    result = {
        'time': time,
        'flux': flux,
        'detrended_flux': detrended_flux,
        'trend': trend,
    }

    if error is not None:
        result['error'] = np.array(error)

    return result


def detrend_segments(segments, poly_order=2, sigma_clip=3, max_iter=5):
    """
    Detrend multiple segments, preserving outliers in each.

    Parameters
    ----------
    segments : list
        List of segment dictionaries from extract_segments()
    poly_order : int, optional
        Polynomial order for the trend fit (default: 2)
    sigma_clip : float, optional
        Sigma threshold for clipping outliers during fitting (default: 3)
    max_iter : int, optional
        Maximum number of sigma-clipping iterations (default: 5)

    Returns
    -------
    list
        List of detrended segment dictionaries
    """
    detrended_segments = []

    for segment in segments:
        if 'time' in segment and 'flux' in segment:
            detrended = detrend_segment(
                segment['time'],
                segment['flux'],
                segment.get('error', None),
                poly_order=poly_order,
                sigma_clip=sigma_clip,
                max_iter=max_iter
            )
            detrended_segments.append(detrended)
        else:
            # If it's not a flux segment, just pass it through
            detrended_segments.append(segment)

    return detrended_segments


def reconstruct_lightcurve(original_lc, mask, detrended_transit_segments, flatten_non_transits=True,
                          window_length=401, analyze_periodic_trend=False):
    """
    Reconstruct a full light curve by combining detrended non-transit data with detrended transit segments.

    Parameters
    ----------
    original_lc : lightkurve.LightCurve
        The original, full light curve
    mask : array-like (boolean)
        Boolean mask where True indicates transit points (same as used in lc.create_transit_mask)
    detrended_transit_segments : list
        List of detrended transit segment dictionaries from detrend_segments()
    flatten_non_transits : bool, optional
        Whether to flatten/detrend the non-transit portions (default: True)
    window_length : int, optional
        Window length for flattening non-transit data (default: 401)
    analyze_periodic_trend : bool, optional
        Periodic trend analysis is not implemented and raises if requested.

    Returns
    -------
    lightkurve.LightCurve
        Reconstructed light curve with detrended transits and non-transits.
    trend : lightkurve.LightCurve or None
        Trend model returned by lightkurve flatten when flatten_non_transits=True.
        Otherwise None.
    None
        Placeholder for the unavailable periodic trend analysis.

    Raises
    ------
    ValueError
        If a detrended segment time is nearest to a non-transit point, or
        multiple segment samples map to the same light-curve cadence.
    """
    if analyze_periodic_trend:
        raise NotImplementedError('Periodic trend analysis is not implemented')

    # Start with the original light curve arrays - ensure regular numpy arrays
    reconstructed_flux = np.asarray(original_lc.flux).copy()
    reconstructed_time = np.asarray(original_lc.time.value)
    reconstructed_error = np.asarray(original_lc.flux_err) if hasattr(original_lc, 'flux_err') else None

    # Get the non-transit light curve and optionally flatten it
    lc_no_transits = original_lc[~mask]
    trend = None
    if flatten_non_transits:
        lc_no_transits, trend = lc_no_transits.flatten(window_length=window_length, return_trend=True)


    # Calculate the median of the non-transit flux (this is our reference level)
    non_transit_median = np.median(np.asarray(lc_no_transits.flux))

    # Replace non-transit points with the flattened version
    reconstructed_flux[~mask] = np.asarray(lc_no_transits.flux)

    # Now insert the detrended transit segments
    # We need to match each segment back to its position in the original light curve
    transit_lc = original_lc[mask]
    matched_indices = set()

    # For each detrended segment, find where it belongs in the original light curve
    for segment in detrended_transit_segments:
        seg_times = segment['time']
        seg_detrended_flux = segment['detrended_flux']

        # Find indices in the original light curve that match these times
        for i, t in enumerate(seg_times):
            # Find the index in the original light curve
            idx = find_nearest_index(reconstructed_time, t)
            if not mask[idx]:
                raise ValueError('Transit segment time maps outside the transit mask')
            if idx in matched_indices:
                raise ValueError('Multiple transit segment samples map to the same cadence')
            matched_indices.add(idx)

            # Adjust the detrended flux to be centered around the non-transit median
            # The detrended segment is already centered around its own median
            # We want to shift it to match the non-transit median
            segment_median = np.median(segment['flux'])
            adjusted_flux = seg_detrended_flux[i] - np.median(seg_detrended_flux) + non_transit_median

            reconstructed_flux[idx] = adjusted_flux
    # Create the reconstructed light curve - ensure all inputs are regular numpy arrays
    reconstructed_lc = lk.LightCurve(
        time=reconstructed_time,
        flux=reconstructed_flux,
        flux_err=reconstructed_error
    )
    return reconstructed_lc, trend, None


def plot_transit_detrending(original_lc, mask, transit_segments, detrended_segments,
                            host_name=None, sector=None, save_path=None, *, typefileplot=None):
    """
    Create diagnostic plots showing how transit segments are being detrended.

    This function generates a multi-panel figure showing:
    1. The full light curve with transit regions highlighted
    2. Reconstructed light curve with detrended transits integrated
    3. Individual transit segments (original vs detrended)

    Parameters
    ----------
    original_lc : lightkurve.LightCurve
        The original light curve
    mask : array-like (boolean)
        Boolean mask where True indicates transit points
    transit_segments : list
        List of original transit segment dictionaries from extract_segments()
    detrended_segments : list
        List of detrended segment dictionaries from detrend_segments()
    host_name : string, optional
        Name of the host star for plot title (default: None)
    sector : int, optional
        TESS sector number for plot title (default: None)
    save_path : string, optional
        Path to save the figure. If None, displays the figure (default: None)
    typefileplot : {'png', 'pdf'}, optional
        Output format. If omitted, the supplied save_path determines the format.

    Returns
    -------
    None
        Displays or saves the plot
    """
    from tdpy.verbosity import print

    if typefileplot is not None:
        plot_file_path('transit_detrending', typefileplot)
        if save_path is not None:
            save_path = plot_file_path(save_path, typefileplot)
    n_segments = len(transit_segments)

    # Determine figure layout
    if n_segments == 0:
        print("No transit segments to plot.")
        return

    # Create grid layout for transit segments (3 columns)
    n_cols = 3
    n_segment_rows = int(np.ceil(n_segments / n_cols))

    # Total rows: 2 for overview plots + rows for transit segments
    total_rows = 2 + n_segment_rows
    fig = plt.figure(figsize=(14, 6 + 3 * n_segment_rows), layout='constrained')

    # Use GridSpec for more flexible layout
    gs = fig.add_gridspec(total_rows, n_cols, hspace=0.4, wspace=0.3)

    # Plot 1: Full light curve with transits highlighted (spans all columns)
    ax1 = fig.add_subplot(gs[0, :])
    ax1.plot(original_lc.time.value - tess_bjd_reference(), original_lc.flux, 'k.', markersize=2, alpha=0.5, label='Original Light Curve')

    # Highlight transit regions
    transit_lc = original_lc[mask]
    ax1.plot(transit_lc.time.value - tess_bjd_reference(), transit_lc.flux, 'r.', markersize=3, alpha=0.7, label='Transit Regions')

    ax1.set_xlabel('Time (BJD - 2457000) [days]', fontsize=12)
    ax1.set_ylabel('Normalized Flux', fontsize=12)
    ax1.grid(False, which='both')

    title_parts = []
    if host_name:
        title_parts.append(f'{host_name}')
    if sector:
        title_parts.append(f'Sector {sector}')
    title_parts.append('Transit Detrending Overview')
    ax1.set_title(' - '.join(title_parts), fontsize=14, fontweight='bold')
    ax1.legend(loc='upper left', bbox_to_anchor=(1.01, 1), borderaxespad=0, fontsize=10, fancybox=True, framealpha=1.0)

    # Plot 2: Reconstructed light curve with detrended transits (spans all columns)
    ax2 = fig.add_subplot(gs[1, :])
    reconstructed_lc, trend, LS_results = reconstruct_lightcurve(original_lc, mask, detrended_segments)

    # Plot non-transit data
    non_transit_lc = reconstructed_lc[~mask]
    ax2.plot(non_transit_lc.time.value - tess_bjd_reference(), non_transit_lc.flux, 'k.', markersize=2, alpha=0.5, label='Detrended Non-Transit Data')

    # Plot reconstructed transit regions
    reconstructed_transits = reconstructed_lc[mask]
    ax2.plot(reconstructed_transits.time.value - tess_bjd_reference(), reconstructed_transits.flux, 'g.', markersize=3, alpha=0.7, label='Detrended Transit Regions')

    ax2.set_xlabel('Time (BJD - 2457000) [days]', fontsize=12)
    ax2.set_ylabel('Normalized Flux', fontsize=12)
    ax2.grid(False, which='both')
    ax2.set_title('Reconstructed Light Curve (Detrended Transits Integrated)', fontsize=12, fontweight='bold')
    ax2.legend(loc='upper left', bbox_to_anchor=(1.01, 1), borderaxespad=0, fontsize=10, fancybox=True, framealpha=1.0)

    # Plot each transit segment in a grid
    for i, (orig_seg, detrend_seg) in enumerate(zip(transit_segments, detrended_segments)):
        row = 2 + i // n_cols
        col = i % n_cols
        ax = fig.add_subplot(gs[row, col])

        # Extract data
        time_orig = orig_seg['time'] - tess_bjd_reference()
        flux_orig = orig_seg['flux']
        time_detrend = detrend_seg['time'] - tess_bjd_reference()
        flux_detrend = detrend_seg['detrended_flux']
        trend = detrend_seg['trend']

        # Plot original data and trend
        ax.errorbar(time_orig, flux_orig, yerr=detrend_seg.get('error'), fmt='b.', markersize=4, alpha=0.6, label='Original')
        ax.plot(time_orig, trend, 'r-', linewidth=2, alpha=0.8, label='Fitted Trend')

        # Plot detrended data (offset for clarity)
        offset = np.median(flux_orig) - np.median(flux_detrend) + 0.01
        ax.errorbar(time_detrend, flux_detrend + offset, yerr=detrend_seg.get('error'), fmt='g.', markersize=4, alpha=0.6, label='Detrended (offset)')

        ax.set_xlabel('Time (BJD - 2457000) [days]', fontsize=6)
        ax.set_ylabel('Normalized Flux', fontsize=7)
        ax.grid(False, which='both')
        ax.set_title(f'Transit Segment {i+1}', fontsize=10, fontweight='bold')
        ax.legend(loc='upper left', bbox_to_anchor=(1.01, 1), borderaxespad=0, fontsize=8, fancybox=True, framealpha=1.0)
        ax.tick_params(labelsize=8)

    if save_path:
        print(f"Writing to {save_path}...")
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    else:
        plt.show()


def extract_segments(masked_data, gap_threshold=20):
    """
    Extract contiguous segments from a masked array or masked LightCurve based on time gaps.

    Parameters
    ----------
    masked_data : numpy.ma.MaskedArray or lightkurve.LightCurve
        The masked data containing segments to extract.
    gap_threshold : int, optional
        Minimum number of data points gap to define separate segments (default: 20)

    Returns
    -------
    list
        A list where each element is a dictionary containing the segment data.
        For LightCurve objects: {'time': array, 'flux': array, 'error': array}
        For masked arrays: {'data': array}
    """
    # Check if it's a LightCurve object
    is_lightcurve = hasattr(masked_data, 'time') and hasattr(masked_data, 'flux')

    if is_lightcurve:
        # Get the time array
        times = masked_data.time.value

        # Find breaks where consecutive time points have large gaps
        # Calculate the median time difference to determine what's "normal"
        time_diffs, median_diff = median_spacing(times, return_differences=True)

        # Find where gaps are much larger than typical (gap_threshold times the median)
        segment_breaks = gap_break_indices(time_diffs, gap_threshold * median_diff)

        # Split into segments
        if len(segment_breaks) > 0:
            segment_indices = np.split(np.arange(len(times)), segment_breaks)
        else:
            segment_indices = [np.arange(len(times))]

        segments = []
        for seg_idx in segment_indices:
            if len(seg_idx) > 0:
                segment = {
                    'time': np.array(times[seg_idx]),
                    'flux': np.array(masked_data.flux[seg_idx]),
                    'error': np.array(masked_data.flux_err[seg_idx]) if hasattr(masked_data, 'flux_err') else None
                }
                segments.append(segment)
    else:
        # Handle numpy masked array
        if hasattr(masked_data, 'mask'):
            indices = np.where(~np.ma.getmaskarray(masked_data))[0]
        else:
            # If not masked, treat entire array as one segment
            return [{'data': np.array(masked_data)}]

        # Find contiguous segments based on index gaps
        if len(indices) == 0:
            return []

        segment_breaks = gap_break_indices(np.diff(indices), gap_threshold, inclusive=True)
        segment_indices = np.split(indices, segment_breaks)

        segments = []
        for seg_idx in segment_indices:
            if len(seg_idx) > 0:
                segment = {'data': np.array(masked_data[seg_idx])}
                segments.append(segment)

    return segments


def split_lc(target_name, light_curve):
    period, epoch, duration = Query_Transit_Solution(target_name, table='ps')
    mask = light_curve.create_transit_mask(period, epoch, duration/24)
    lc_no_transits = light_curve[~mask]
    transits = light_curve[mask]
    return lc_no_transits, transits


def bolo_flare_energy(parameters, R_stellar, planck_ratio, t_unit='days', function=exp_decay):
    """Computes the bolometric energy of a flare given flare parameters.

    Args:
        parameters (list of floats): _parameters of the flare model.
        R_stellar (float): Radius of the host star in solar radii.
        planck_ratio (float): The percentage of the host star's flux density in the TESS bandpass compared to its total integrated flux density.
        t_unit (str, optional): The unit the parameters are in. Options are 'minutes' or 'days'. Defaults to 'days'.
        function (function, optional): exp_decay or aflare.aflare1. Defaults to exp_decay.

    Returns:
        float: Total bolometric energy of the flare in ergs.

    Raises:
        ValueError: If the time unit or flare model is unsupported.
    """
    a, b, c = parameters
    if t_unit == 'days':
        multiplier = flare_day_seconds()  # [s / day]
        length_cap = 0.08333  # [day]
    if t_unit == 'minutes':
        multiplier = int(seconds_per_minute())  # [s / min]
        length_cap = 120  # [min]
    if t_unit not in ('days', 'minutes'):
        raise ValueError("t_unit must be 'days' or 'minutes'")
    if function == exp_decay:
        integral, err = quad(function, 0, length_cap, args=(a, b, (c-1)))
    elif function == aflare.aflare1:
        integral, err =quad(function, -length_cap, length_cap, args=(a, b, c))
    else:
        raise ValueError('function must be exp_decay or aflare.aflare1')
    energy = flare_energy_from_integral(nominal_flare_temperature_k(), integral, R_stellar, planck_ratio, multiplier)
    return energy
##.fits handling
def TESS_FITS_csv(input_file, csv_directory, csv_name=None):
    '''
    Takes a TESS light curve .fits file and outputs the time, SAP_FLUX, and PDCSAP_FLUX
    to a .csv file for easier reading.
    Parameters
    ----------
    input_file : string
        Directory to the TESS light curve fits (...lc.fits) file
    csv_directory : string
        Directory for output file.
    csv_name : string, optional
        Name for output csv file

    Returns
    -------
    .cvs
        Outputs the SAP_FLUX, PDCSAP_FLUX, and time parameters from the .fits file
        to an easily readable .csv file

    '''
    from tdpy.verbosity import print

    file = os.path.splitext(os.path.basename(input_file))[0]
    directory = os.path.join(csv_directory, f'{file if csv_name is None else csv_name}.csv')
    print(f'Reading from {input_file}...')
    with fits.open(input_file) as hdul:
        time = hdul[1].data['TIME']
        data = hdul[1].data['PDCSAP_FLUX']
        error = hdul[1].data['PDCSAP_FLUX_ERR']
        time, data, error = delete_nans(time, data, error)
    data, error = normalize_flux_and_error(data, error)
    edata, trend = lk_detrend(data, time, return_trend=True)

    grand_list = pd.DataFrame({'time': time, 'Normalized_Flux': data, 'error': error, 'trend': trend.flux})
    print(f'Writing to {directory}...')
    grand_list.to_csv(directory, index=False)

def TESS_data_extract(fits_lc_file, PDCSAP_ERR=True, inst = 'TESS'):
    '''
    Extracts the time and PDCSAP_FLUX from a TESS light curve .fits file.
    Parameters
    ----------
    fits_lc_file : string
        Directory of the TESS light curve fits file
    PDCSAP_ERR : bool, optional
        True will return PDCSAP_FLUX error. The default is False.

    Returns
    -------
    lc : named tuple
        Returns named tuple that has attributes flux, time, and error. TESS
        rows with nonfinite time, flux, or uncertainty are excluded together.

    '''
    from tdpy.verbosity import print

    if inst == 'TESS':
        print(f'Reading from {fits_lc_file}...')
        lc = lk.read(fits_lc_file, flux_column='pdcsap_flux').remove_nans()
        lc = lc[lc.quality == 0]
        finite = np.ma.filled(finite_values_mask(lc.time.value, lc.flux, lc.flux_err), False)
        lc = lc[finite]
        flux, error = normalize_flux_and_error(lc.flux, lc.flux_err)
        if PDCSAP_ERR == False:
            LightCurve = c.namedtuple('LightCurve', ['time', 'flux'])
            lc = LightCurve(lc.time + tess_bjd_reference(), flux)
            return lc
        if  PDCSAP_ERR == True:
            LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'error'])
            lc = LightCurve(lc.time + tess_bjd_reference(), flux, error)
            return lc
    if inst == 'CHEOPS':
        print(f'Reading from {fits_lc_file}...')
        with fits.open(fits_lc_file) as hdul:
            data = {}
            # Extract primary header information
            primary_header = hdul[0].header
            data['observation_date'] = primary_header.get('DATE-OBS')
            data['target_name'] = primary_header.get('TARGET')

            # Extract data from the first extension
            ext1_data = hdul[1].data
            time = ext1_data['MJD_TIME']
            flux = ext1_data['FLUX']
            error = ext1_data['FLUXERR']
            LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'error'])
            lc = LightCurve(time, flux, error)
            return lc




##Light Curve helper functions

def phase_folder(time, period, epoch):
    '''
    Takes a time array and phase folds it to the given period and epoch.

    Parameters
    ----------
    time : numpy array
        The time array to be phase folded
    period : float
        The period of the planet, in the same units as the time array
    epoch : float
        The time of the first transit (i.e. transit epoch), same unit as time

    Returns
    -------
    phase : numpy array
        Numpy array of the same dimension as the input time array, but phase
        folded to the period of the planet. Transit centered at phase 0.5.


    '''
    return phase_from_epoch(time, period, epoch, shift_epoch_first=True)

def _mask_window_outliers(data, sigma, window_size, *, absolute=False, masked_statistics=True):
    mask_data = np.ma.masked_array(copy.deepcopy(data), mask=np.zeros(len(data)))
    statistics = np.ma if masked_statistics else np
    begin = 0
    end = window_size
    shift = 0
    for index, values in enumerate(mask_data):
        if index < window_size:
            sigma2 = statistics.std(mask_data[0:window_size])
            median = statistics.median(mask_data[0:window_size])
        if index > (len(mask_data) - window_size):
            sigma2 = statistics.std(mask_data[len(mask_data)-window_size:])
            median = statistics.median(mask_data[len(mask_data)-window_size:])
        elif shift == window_size:
            sigma2 = statistics.std(mask_data[begin:end])
            median = statistics.median(mask_data[begin:end])
            shift = 0
            begin += window_size
            end += window_size
        value = np.abs(mask_data[index]) if absolute else mask_data[index]
        if value > (sigma*sigma2 + median):
            mask_data.mask[index] = True
        shift += 1
    return mask_data

def _record_flare(data, peak_index, flare_length, flare_indices, flare_length_list, delay, *, fast):
    peak_correction = np.argmax(data[peak_index:peak_index+flare_length])
    if len(flare_indices) > 0:
        previous_boundary = flare_indices[-1] if fast else flare_indices[-1] + flare_length_list[-1]
        previous_boundary = previous_boundary + delay
        if previous_boundary > peak_index:
            return False
        elif previous_boundary <= peak_index:
            flare_indices.append(peak_index+peak_correction)
            flare_length_list.append(flare_length)
    if len(flare_indices) == 0:
        flare_indices.append(peak_index+peak_correction)
        flare_length_list.append(flare_length)
    return True


def flare_ID(data, sigma, fast = False, injection = False, old = False, required_length=3, window_size=100):
    '''
    Identifies potential flares in the given data using a rolling standard deviation.

    Parameters
    ----------
    data : numpy array
        Flux data for potential flares to be identified
    sigma : float
        The detection sensitivity for flares, in standard deviations.
        For example, a sigma value of 1.0 will count any data one standard
        deviation away from the mean as a potential flare

    Returns
    -------
    flare_indices : numpy array
        Outputs a list of potential flares as lists of indices in the provided
        data. Events that have not ended before the final cadence are not
        returned because there is no following sample to establish their end.

    '''
    mask_data = _mask_window_outliers(data, sigma, window_size)
    flare_indices = []
    flare_length = 0
    flare_length_list = []
    flare = False
    begin = 0
    end = window_size
    shift = 0
    peak_index = 0
    sig = sigma*mask_data[begin:end].std()
    mu = np.ma.mean(mask_data[begin:end])
    if injection == True:
        delay = 10
    else:
        delay = 0
    if fast == False or fast == True:
        for index, flux in enumerate(data[:-1]):
            if shift == window_size:
                begin += window_size
                end += window_size
                sig = sigma*mask_data[begin:end].std()
                mu = np.ma.mean(mask_data[begin:end])
                shift = 0
            if fast == False:
                if old == False:
                    legacy_threshold = False
                elif old == True:
                    legacy_threshold = True
                else:
                    shift += 1
                    continue
            else:
                legacy_threshold = False
            if flux > (mu + sig) and flare == False:
                flare = True
                flare_length += 1
                peak_index = index
            if flare == True:
                end_threshold = mu + sig if legacy_threshold else mu + sig/3
                if data[index+1] > end_threshold:
                    flare_length += 1
                elif data[index+1] <= end_threshold and flare_length < required_length:
                    flare = False
                    flare_length = 0
                elif data[index+1] <= end_threshold and flare_length >= required_length:
                    flare = False
                    _record_flare(data, peak_index, flare_length, flare_indices, flare_length_list, delay, fast=fast)
                    flare_length = 0
            shift += 1

    return flare_indices, flare_length_list

def delete_nans(time, data, error):
    '''
    Deletes NAN values from both the time and data arrays, ensuring both arrays
    remain 1-to-1 after the NANs are removed.

    Parameters
    ----------
    time : numpy array
        The time array to be cleared of NANs. Must be the same dimensionality
        and 1-to-1 with the data array.
    data : numpy array
        The data array to be cleared of NANs. Must be the same dimensionality
        and 1-to-1 with the time array

    Returns
    -------
    time1 : numpy array
        Returns the original time array, but with any NANs in the data or
        time array removed for both arrays, at the same indices, such that
        both arrays are still 1-to-1.
    data1 : numpy array
        Returns the original data array, but with any NANs in the data or
        time array removed for both arrays, at the same indices, such that
        both arrays are still 1-to-1

    '''
    time = time.tolist()
    data = data.tolist()
    error = error.tolist()
    nan_set = set()
    count_data = 0
    count_time = 0
    count_error = 0
    for indices in data:
        if np.isnan(indices) == True:
            nan_set.add(count_data)
        count_data += 1
    for indices in time:
        if np.isnan(indices) == True:
            nan_set.add(count_time)
        count_time += 1
    for indices in error:
        if np.isnan(indices) == True:
            nan_set.add(count_error)
        count_error += 1
    time1 = [i for j, i in enumerate(time) if j not in nan_set]
    data1 = [i for j, i in enumerate(data) if j not in nan_set]
    error1 = [i for j, i in enumerate(error) if j not in nan_set]
    time1 = np.array(time1)
    data1 = np.array(data1)
    error1 = np.array(error1)
    return time1, data1, error1

def SMA_detrend(time, data, error, LS_Iterations=3, time_scale=100, model=False):
    '''
    This applies a windowed, Single Moving Average to detrend potentially
    periodic data.

    Parameters
    ----------
    data : numpy array
        The flux data to be detrended
    LS_Iterations : int
        Maximum number of significant periodic components to fit and subtract.
    time_scale : int
        Number of samples in the moving window, no larger than the cleaned data.

    Returns
    -------
    numpy array
        Returns the detrended data array. When model is True, also returns
        the moving-average trend.

    Notes
    -----
    The initial samples use cumulative means until a full window is available.
    The existing full-window means are rounded to two decimal places, and the
    moving average uses underlying flux values even when outliers are masked.

    Raises
    ------
    ValueError
        If the window is nonpositive or longer than the data after NaN removal.
    '''

    time, data, error = delete_nans(time, data, error)
    if time_scale < 1 or time_scale > len(data):
        raise ValueError('time_scale must be between 1 and the number of valid samples')
    count = 0
    while count < LS_Iterations:
        ls = LS(time,data,error)
        frequency,power = ls.autopower(minimum_frequency=0.1, maximum_frequency=100)
        cutoff = ls.false_alarm_probability(power.max())
        if not cutoff < 0.3:
            break
        ls = LS(time,data,error, nterms = 3)
        frequency, power = ls.autopower(minimum_frequency=0.1, maximum_frequency=100)
        best_frequency = frequency[np.argmax(power)]
        theta = ls.model_parameters(best_frequency)
        design_matrix = ls.design_matrix(best_frequency, time)
        data = data - (design_matrix.dot(theta))
        count += 1
    mask_data = _mask_window_outliers(data, 3, 200, absolute=True, masked_statistics=False)
    mov_average = []
    i = 0
    for a in range(time_scale - 1):
        window = mask_data.data[:a + 1]
        mov_average.append(sum(window)/(a + 1))
    while i < len(data) - time_scale + 1:
        window = mask_data.data[i : i + time_scale]
        window_average = np.ma.round(np.ma.sum(window) / time_scale, 2)
        mov_average.append(window_average)
        i += 1
    SMA = mask_data.data - np.array(mov_average)
    if model == False:
        return SMA + 1
    elif model == True:
        return SMA + 1, mov_average

def lk_detrend(data, time, scale=401, return_trend = False):
    """Wraps lightkurve's flatten function for detrending.

    Args:
        data (array-like): The flux values.
        time (array-like): The time values.
        scale (int, optional): The width of the filter. Must be odd. Defaults to 401.
        return_trend (bool, optional): The detrending model used. Defaults to False.

    Returns:
        detrended flux (array-like): The detrended flux values.
        trend (array-like, optional): The trend model if return_trend is True.
    """
    if return_trend == False:
        lc = lk.LightCurve(flux = data, time = time).flatten(scale, sigma=3, return_trend=return_trend)
        return lc.flux
    elif return_trend == True:
        lc, trend = lk.LightCurve(flux = data, time = time).flatten(scale, sigma=3, return_trend=return_trend)
        return lc.flux, trend


## Ardor Tiers
def _reconstruct_detrended_transits(lc, mask, graphics_tier0, host_name, sector, scale, LS_periodogram, *, typefileplot='png'):
    transit_segments = extract_segments(lc[mask])
    detrended_segments = detrend_segments(transit_segments, poly_order=4, sigma_clip=3)
    if graphics_tier0:
        plot_transit_detrending(lc, mask, transit_segments, detrended_segments, host_name, sector,
                               save_path=os.path.join(os.getcwd(), f"{host_name}_sector{sector}_transit_detrending.png"),
                               typefileplot=typefileplot)
    return reconstruct_lightcurve(lc, mask, detrended_segments, window_length=scale,
                                  analyze_periodic_trend=LS_periodogram)


def tier0(TESS_fits_file, scale = 401, injection = False, deep_transit = False,
          host_name=None, manual_transit_solution = None, TOI_Bool = False, inst = 'TESS',
          detrend = True, graphics_tier0 = False, LS_periodogram= False, *, typefileplot='png'):
    """
    Tier 0 of ardor. This function accepts a TESS '...lc.fits' file, and returns
    a named tuple which contains a NAN free, detrended and normalized
    light curve. Additionally returns the observation time, as well as a boolean
    denoting if it is 2 minute or 20 second cadence data, as well as the
    derived trend in the detrending process.

    Parameters
    ----------
    TESS_fits_file : string
        The TESS light curve you wish to detrend and clean up.
    scale : int, optional
        Window length for flattening (default: 401).
    injection : bool, optional
        Whether to inject synthetic flares (default: False).
    deep_transit : bool, optional
        Whether to use specialized detrending for deep transits (default: False).
    host_name : string, optional
        Name of the host star, required when deep_transit=True (default: None).
    graphics_tier0 : bool, optional
        Whether to generate diagnostic plots showing transit detrending process (default: False).
    typefileplot : {'png', 'pdf'}, optional
        Output format for transit detrending plots (default: 'png').

    Returns
    -------
    LightCurve : named tuple
        A named tuple which has keys:
            - time: time, BJD. (array)
            - flux: normalized flux. (array)
            - detrended_flux: Detrended, normalized flux. (array)
            - error: Normalized error. (array)
            - fast_bool: Boolean denoting if the TESS data is 2 minute or 20
            second cadence. fast == True means 20 second cadence. (bool)
            - obs_time: The total observation time reflected by the data, in
            minutes. This only counts data present in the file, excludes gaps
            or NAN values. (float)
            - trend: The trend removed in the detrending step. (array)
    """
    # Extract sector number from filename
    if inst == 'TESS':
        sector_match = re.search(r'-s0*(\d+)-', TESS_fits_file)
        if sector_match:
            sector = int(sector_match.group(1))
        else:
            sector = None

        if deep_transit == False:
            fast = is_fast_tess_lightcurve(TESS_fits_file)
            cadence = (1/3) if fast else 2  # [min]
            if injection == False:
                time, pdcsap_flux, pdcsap_error = TESS_data_extract(TESS_fits_file)
                lc = lk.LightCurve(time=time.value, flux=pdcsap_flux, flux_err=pdcsap_error).remove_nans()
                if detrend == True:
                    detrend_flux, trend = lk_detrend(lc.flux, lc.time.value, scale=scale, return_trend= True)
                else:
                    detrend_flux = lc.flux
                    trend = np.zeros(len(lc.flux))
                observation_time = cadence*len(lc.time.value)
                LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'fast_bool', 'obs_time', 'trend', 'sector'])
                lc = LightCurve(lc.time.value, pdcsap_flux, detrend_flux, lc.flux_err, fast, observation_time, trend.flux if detrend else trend, sector)
            elif injection == True:
                lc, num = SPI.SPI_kappa_flare_injection(TESS_fits_file, 0, 0.5, 2)
                if detrend == True:
                    detrend_flux, trend = lk_detrend(lc.flux, lc.time.value, scale=scale, return_trend= True)
                else:
                    detrend_flux = lc.flux
                    trend = np.zeros(len(lc.flux))
                observation_time = cadence*len(lc.time)
                LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'fast_bool', 'obs_time', 'trend', 'sector'])
                lc = LightCurve(lc.time.value, lc.flux, detrend_flux, lc.error, fast, observation_time, trend.flux if detrend else trend, sector)
        elif deep_transit == True:
            if host_name is None:
                raise ValueError("host_name must be provided when deep_transit is True.")
            fast = is_fast_tess_lightcurve(TESS_fits_file)
            cadence = (1/3) if fast else 2  # [min]
            if injection == False:
                time, pdcsap_flux, pdcsap_error = TESS_data_extract(TESS_fits_file)
                lc = lk.LightCurve(time=time.value, flux=pdcsap_flux, flux_err=pdcsap_error).remove_nans()
                raw_flux = lc.flux
                observation_time = cadence*len(time)
                if manual_transit_solution is None and host_name is not None and TOI_Bool == False:
                    transit_dict = Query_Transit_Solution(host_name, table='pscomppars')
                    period = transit_dict['periods']
                    epoch = transit_dict['transit_mids']
                    duration = transit_dict['durations']
                elif TOI_Bool == True:
                    period, epoch, duration = Query_Transit_Solution_TOI(int(host_name))
                elif manual_transit_solution is not None:
                    period = []
                    epoch = []
                    duration = []
                    for idx, a in enumerate(manual_transit_solution[0]):
                        period.append(manual_transit_solution[0][idx])
                        epoch.append(manual_transit_solution[1][idx])
                        duration.append(manual_transit_solution[2][idx])
                mask = lc.create_transit_mask(np.array(period), np.array(epoch), 1.01*np.array(duration)/24)
                reconstructed_lc, trend, LS_results = _reconstruct_detrended_transits(
                    lc, mask, graphics_tier0, host_name, sector, scale, LS_periodogram, typefileplot=typefileplot)
                LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'fast_bool', 'obs_time', 'trend', 'sector', 'LS_results'])
                lc = LightCurve(reconstructed_lc.time.value, pdcsap_flux, reconstructed_lc.flux, reconstructed_lc.flux_err.value, fast, observation_time, trend.flux, sector, LS_results)
            elif injection == True:
                injected, num = SPI.SPI_kappa_flare_injection(TESS_fits_file, 0, 0.5, 2)
                lc = lk.LightCurve(time=injected.time.value, flux=injected.flux, flux_err=injected.error).remove_nans()
                raw_flux = lc.flux.copy()
                observation_time = cadence*len(lc.time)
                if manual_transit_solution is None and TOI_Bool == False:
                    transit_dict = Query_Transit_Solution(host_name, table='pscomppars')
                    period = transit_dict['periods']
                    epoch = transit_dict['transit_mids']
                    duration = transit_dict['durations']
                elif TOI_Bool == True:
                    period, epoch, duration = Query_Transit_Solution_TOI(int(host_name))
                else:
                    period, epoch, duration = manual_transit_solution
                mask = lc.create_transit_mask(np.array(period), np.array(epoch), np.array(duration)/24)
                reconstructed_lc, trend, LS_results = _reconstruct_detrended_transits(
                    lc, mask, graphics_tier0, host_name, sector, scale, LS_periodogram, typefileplot=typefileplot)
                LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'fast_bool', 'obs_time', 'trend', 'sector', 'LS_results'])
                lc = LightCurve(reconstructed_lc.time.value, raw_flux, reconstructed_lc.flux, reconstructed_lc.flux_err.value, fast, observation_time, trend.flux, sector, LS_results)
        return lc

def tier0_CHEOPS(time, flux, error, scale = 401, detrend = True, graphics_tier0 = False, *, time_system=None):
    """Prepare CHEOPS data without changing its time values or time scale.

    Set ``time_system='BJD'`` only when the supplied times are verified
    barycentric Julian dates. Unspecified times cannot be passed to tier2,
    whose output epochs are labeled BJD.
    """
    if time_system not in (None, 'BJD'):
        raise ValueError("time_system must be 'BJD' or None")
    if detrend == True:
        detrend_flux, trend = lk_detrend(flux, time, scale=scale, return_trend= True)
    elif detrend == False:
        detrend_flux = flux
        trend = np.zeros(len(flux))
    LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'fast_bool', 'obs_time', 'trend', 'sector'])
    LightCurve.time_system = 'unspecified CHEOPS time' if time_system is None else time_system
    lc = LightCurve(time, flux, detrend_flux, error, False, len(time), trend, 0)
    return lc


def tier1(time, detrended_flux, sigma, fast=False, injection = False, required_length=3, window_size=100):
    '''
    Tier 1 of ardor. This function accepts a detrended light curve flux array,
    and a sigma value for flare detection, and returns a named tuple containing
    the indices of the flares found, as well as their approximate lengths in
    indices. Used as an input to tier 2.

    Parameters
    ----------
    detrend_flux : numpy array
        The median centered, detrended pdcsap flux data of the TESS light curve file, in units of electrons/second.
        Intended to be from the second output of the tier 0 function
    sigma : float
        The sensitivity cutoff in which you wish to search for flares. Typically, this is 3 sigma, though some pipelines
        go as low as 2.5. Will NOT work well below 2 sigma.
    Returns
    -------
    named tuple, the the following keys:
        flares : numpy array
            Returns an array of the **indices** of the flares in the time array passed. To get the BJD time of a given flare,
            pass 'time[flares[0]]', etc. Used in tier 2.
        lengths : numpy array
            A 1:1 numpy array with flares, giving the approximate duration of the flare in units of **indices** of the time
            axis. This will either be two minutes/index or 20 seconds an index, depending on what type of light curve is used.
            Used in tier 2.

    '''
    times, fluxes = split_by_gap(time, detrended_flux, gap_threshold=20)
    flare_list = []
    length_list = []
    offset = 0
    for detrend_flux in fluxes:
        flares, lengths = flare_ID(detrend_flux, sigma, fast=fast, injection = injection, required_length=required_length, window_size=window_size)
        flare_list.extend(offset + index for index in flares)
        length_list.extend(lengths)
        offset += len(detrend_flux)
    Flare = c.namedtuple('Flares', ['index', 'length'])
    flare = Flare(flare_list, length_list)
    return flare

def tier2(lc, flares, lengths, chi_square_cutoff = 1,
          output_dir = os.getcwd(), host_name = 'My_Host', csv = True, Sim = False, const = 0,
          extract_window = 50, catalog_name = 'All_Flare_Parameters.csv', header = False, cum_obs_time = 0,
          graphics_tier2 = False, plot_rejected = False, *, typefileplot='png'):
    '''
    Tier 2 of ardor. This function accepts the 'lc' variable output from tier 0,
    as well as the flare indices and lengths from tier 1, and fits exponential decay models to each flare.
    It then outputs snippets of each flare to individual csv files, as well as a catalog of all flare parameters.
    Parameters
    ----------
    lc : named tuple
        The light curve from tier 0. Its time values must be barycentric Julian
        dates [days]. The returned peak_time values subtract 2457000 days;
        peak_time_BJD values retain the input BJD.
    detrend_flux : numpy array
        The median centered, detrended pdcsap flux data of the TESS light curve file, in units of electrons/second.
        Intended to be from the second output of the tier 0 function
    pdcsap_error : numpy array
        The uncertainty in the detrended flux. Intended to be from the third output of the tier 0 function.
    flares : numpy array
        Returns an array of the **indices** of the flares in the time array passed. To get the BJD time of a given flare,
        pass 'time[flares[0]]', etc. Intended as the first output from tier 1.
    lengths : numpy array
        A 1:1 numpy array with flares, giving the approximate duration of the flare in units of **indices** of the time
        axis. This will either be two minutes/index or 20 seconds an index, depending on what type of light curve is used.
        Intended as the second output from tier 1. Durations must be positive integers and may exceed the available
        light curve when the fit segment is truncated.
    output_dir : string
        The directory in which you wish to save the flare csv files to.
    extract_window : int, optional
        Positive number of cadences to include on each side of the peak,
        subject to the light-curve and gap boundaries (default: 50).
    header : bool, optional
        Whether to write a catalog header. When no flares are accepted, a
        header-only catalog is created if needed (default: False).
    graphics_tier2 : bool, optional
        Whether to generate plots for each flare cutout (default: False).
    plot_rejected : bool, optional
        Whether to plot flares that failed quality cuts when graphics_tier2 is True (default: False).
    typefileplot : {'png', 'pdf'}, optional
        Output format for flare cutouts. PNG uses 300 dpi by default.

    Returns
    -------
    Snippets of the flares found from tier 1.

    Notes
    -----
    Candidates with complex or nonfinite flux, or masked, complex, nonfinite,
    or nonpositive uncertainties in their cutout, are skipped. Candidates whose
    decay fit raises ValueError or RuntimeError are also skipped.
    Other fitting errors propagate to the caller.

    Raises
    ------
    ValueError
        If flares and lengths do not align, indices are invalid, lengths are
        not positive integers, extract_window is not a positive integer,
        the light-curve arrays are not aligned
        one-dimensional arrays, time is nonfinite, complex, masked or not
        strictly increasing, or detrended flux contains masked samples.

    '''
    from tdpy.verbosity import print

    plot_file_path('flare', typefileplot)
    if np.ma.is_masked(extract_window) or isinstance(extract_window, (bool, np.bool_)):
        raise ValueError('extract_window must be a positive integer')
    try:
        extract_window = operator.index(extract_window)
    except TypeError as error:
        raise ValueError('extract_window must be a positive integer') from error
    if extract_window < 1:
        raise ValueError('extract_window must be a positive integer')
    if len(flares) != len(lengths):
        raise ValueError('flares and lengths must contain the same number of entries')
    time_system = getattr(lc, 'time_system', None)
    if time_system is not None and time_system != 'BJD':
        raise ValueError(f'Light curve times are {time_system}; tier2 requires BJD')
    time = lc.time
    shapes = [np.shape(values) for values in (time, lc.detrended_flux, lc.error)]
    if any(len(shape) != 1 for shape in shapes) or len(set(shapes)) != 1:
        raise ValueError('time, detrended flux, and error must be one-dimensional and have the same length')
    if np.ma.is_masked(time):
        raise ValueError('time must not contain masked samples')
    if np.iscomplexobj(time) or not np.all(np.isfinite(time)):
        raise ValueError('time must contain only finite real values')
    time_values = np.asarray(time)
    if np.any(time_values[1:] <= time_values[:-1]):
        raise ValueError('time must be strictly increasing')
    for flare_event in flares:
        if np.ma.is_masked(flare_event) or isinstance(flare_event, (bool, np.bool_)):
            raise ValueError('flare indices must be integers within the light curve')
        try:
            flare_index = operator.index(flare_event)
        except TypeError as error:
            raise ValueError('flare indices must be integers within the light curve') from error
        if flare_index < 0 or flare_index >= len(time):
            raise ValueError('flare indices must be integers within the light curve')
    for flare_length in lengths:
        if np.ma.is_masked(flare_length) or isinstance(flare_length, (bool, np.bool_)):
            raise ValueError('flare lengths must be positive integers')
        try:
            length = operator.index(flare_length)
        except TypeError as error:
            raise ValueError('flare lengths must be positive integers') from error
        if length < 1:
            raise ValueError('flare lengths must be positive integers')
    if np.ma.is_masked(lc.detrended_flux):
        raise ValueError('detrended flux must not contain masked samples')
    flux = np.array(lc.detrended_flux)
    pdcsap_error = lc.error
    # Initialize result containers
    results = {
        'Host_ID': [], 'flare_number': [], 'peak_time': [], 'peak_time_BJD': [],
        'amplitude': [], 'time_scale': [], 'flare_amplitude': [], 'flare_time_scale': [],
        'chi_square': [], 'event_index': []
    }

    flare_count = 0
    if csv or graphics_tier2:
        print(f"Saving flare data to {os.path.join(output_dir, str(host_name))}...")
        os.makedirs(os.path.join(output_dir, str(host_name)), exist_ok=True)

    # Calculate median cadence for gap detection
    time_diffs, median_cadence = median_spacing(time, return_differences=True)
    gap_threshold = 20 * median_cadence

    for index, flare_event in enumerate(flares):
        # Extract flare segment with gap-aware boundaries
        start_idx, end_idx, event_offset = _extract_flare_segment(
            flare_event, len(flux), extract_window, time_diffs, gap_threshold
        )


        new_time = time[start_idx:end_idx]
        new_data = flux[start_idx:end_idx]
        new_error = pdcsap_error[start_idx:end_idx]

        # Normalize time to flare peak
        norm_time = time[flare_event]
        BJD = norm_time
        new_time = days_to_minutes(new_time - norm_time)  # Convert to minutes

        # Fit exponential decay and validate
        try:
            if np.iscomplexobj(new_data) or not np.all(np.isfinite(new_data)):
                raise ValueError('Flare cutout requires finite real flux')
            if (np.ma.is_masked(new_error) or np.iscomplexobj(new_error)
                    or not np.all(np.isfinite(new_error)) or np.any(new_error <= 0)):
                raise ValueError('Flare cutout requires finite positive uncertainties')
            chi_squared, popt, r_sq, flux_min = _fit_flare_decay(
                new_time, new_data, new_error, event_offset, lengths[index]
            )
        except (RuntimeError, ValueError):
            print('Flare ID Error')
            continue

        # Accept flare if it meets quality criteria
        decay_time_scale = np.inf
        if np.isfinite(popt[1]) and popt[1] > 0:
            with np.errstate(over='ignore', under='ignore'):
                decay_time_scale = 0.693 / popt[1]
        is_accepted = (np.isfinite(decay_time_scale) and decay_time_scale > 0 and
                   ((chi_squared < chi_square_cutoff and popt[0] < 0) or r_sq > 0.8))

        if is_accepted:
            flare_count += 1
            total_flare_count = flare_count + const
            # Store results
            results['Host_ID'].append(host_name)
            results['flare_number'].append(total_flare_count)
            results['peak_time'].append(norm_time - tess_bjd_reference())
            results['peak_time_BJD'].append(BJD)
            results['amplitude'].append(popt[0])
            results['time_scale'].append(decay_time_scale)
            results['chi_square'].append(chi_squared)
            results['event_index'].append(flare_event)

            if Sim:
                results.setdefault('param', []).append(1)

            # Save individual flare CSV
            if csv:
                flare_data = np.column_stack((new_time / int(minutes_per_day()), new_data, new_error))
                if lc.fast_bool == False:
                    csv_path = os.path.join(output_dir, str(host_name), f'S{lc.sector}-Flare_{total_flare_count}.csv')
                elif lc.fast_bool == True:
                    csv_path = os.path.join(output_dir, str(host_name), f'S{lc.sector}_fast-Flare_{total_flare_count}.csv')
                print(f'Writing to {csv_path}...')
                np.savetxt(csv_path, flare_data, delimiter=',', header=f'{BJD}')

            # Plot accepted flare
            if graphics_tier2:
                _plot_flare_cutout(new_time, new_data, new_error, popt, event_offset,
                                  lengths[index], chi_squared, r_sq, host_name,
                                  total_flare_count, lc.sector, lc.fast_bool,
                                  output_dir, flux_min, typefileplot=typefileplot)
        elif plot_rejected and graphics_tier2:
            _plot_flare_cutout(new_time, new_data, new_error, popt, event_offset,
                            lengths[index], chi_squared, r_sq, host_name,
                            index + 1, lc.sector, lc.fast_bool,
                            output_dir, flux_min, accepted=False, typefileplot=typefileplot)

    # Save catalog of all flares
    if output_dir and (results['Host_ID'] or header):
        # Check if catalog already exists with headers
        catalog_path = os.path.join(output_dir, catalog_name)
        write_header = header
        if os.path.exists(catalog_path) and header:
            # Read first line to check if it contains headers
            try:
                print(f'Reading from {catalog_path}...')
                with open(catalog_path, 'r') as f:
                    first_line = f.readline().strip()
                    # Check if first line contains expected header columns
                    if 'Host_ID' in first_line and 'Sector' in first_line and 'Flare_#' in first_line:
                        write_header = False  # Headers already exist, don't write again
            except:
                pass  # If there's any error reading, just use the original header setting

        _save_flare_catalog(output_dir, catalog_name, results, lc.sector, write_header, cum_obs_time=cum_obs_time)

    return flare_count, results


def _extract_flare_segment(flare_idx, flux_len, window, time_diffs, gap_threshold):
    """Extract segment around flare, avoiding data gaps."""
    flare_idx = operator.index(flare_idx)
    start_idx = max(0, flare_idx - window)
    end_idx = min(flux_len, flare_idx + window)

    # Check for gaps in backward direction
    if flare_idx > 0:
        backward_diffs = time_diffs[start_idx:flare_idx]
        backward_gaps = gap_break_indices(backward_diffs, gap_threshold)
        if len(backward_gaps) > 0:
            start_idx = flare_idx - len(backward_diffs) + backward_gaps[-1]

    # Check for gaps in forward direction
    if flare_idx < flux_len - 1:
        forward_diffs = time_diffs[flare_idx:end_idx - 1]
        forward_gaps = gap_break_indices(forward_diffs, gap_threshold)
        if len(forward_gaps) > 0:
            end_idx = flare_idx + forward_gaps[0]

    event_offset = flare_idx - start_idx
    return start_idx, end_idx, event_offset


def _fit_flare_decay(time, flux, error, event_idx, flare_length):
    """Fit exponential decay to flare and return chi-squared and parameters."""
    # Determine fit length based on flare duration
    fit_lengths = {range(6, 15): 10, (5,): 5, (4,): 4, (3,): 3}
    fit_len = 15 if flare_length >= 15 else next((length for r, length in fit_lengths.items() if flare_length in r), 3)

    # Extract fit segment
    fit_time = time[event_idx:event_idx + fit_len]
    fit_flux = flux[event_idx:event_idx + fit_len]
    fit_error = error[event_idx:event_idx + fit_len]
    fit_len = len(fit_time)
    if fit_len < 3:
        raise ValueError('Flare decay fitting requires at least three samples')
    if (np.ma.is_masked(fit_error) or np.iscomplexobj(fit_error)
            or not np.all(np.isfinite(fit_error)) or np.any(fit_error <= 0)):
        raise ValueError('Flare decay fitting requires finite positive uncertainties')

    # Log transform for linear fit
    flux_min = np.min(fit_flux) * 0.998
    log_flux = np.log(fit_flux - flux_min)
    # Handle both pandas Series and numpy arrays
    if hasattr(fit_error, 'iloc'):
        last_error = fit_error.iloc[-1]
    else:
        last_error = fit_error[-1]
    log_error = quadrature_pair(fit_error, last_error) / (fit_flux - flux_min * 0.999)

    # Fit linear model to log-transformed data
    popt, _ = curve_fit(linear, fit_time, log_flux, maxfev=5000,
                        sigma=log_error, absolute_sigma=True)

    # Calculate chi-squared
    residuals = log_flux - linear(fit_time, *popt)
    chi_squared = sum_squared_normalized_residuals(residuals, log_error) / max(1, fit_len - 2)

    # Calculate R-squared for additional validation
    r_sq = 0
    if fit_len >= 10:
        regression = linregress(fit_time[:10], log_flux[:10])
        r_sq = regression.rvalue**2

    return chi_squared, popt, r_sq, flux_min


def _plot_flare_cutout(time, flux, error, popt, event_idx, flare_length,
                       chi_squared, r_sq, host_name, flare_num, sector,
                       fast_bool, output_dir, flux_min, accepted=True, *, typefileplot='png'):
    """Create a diagnostic plot for a flare cutout with fitted model.

    Parameters
    ----------
    time : array-like
        Time array in minutes (normalized to flare peak)
    flux : array-like
        Flux array
    error : array-like
        Error array
    popt : tuple
        Fitted parameters (a, b) from linear fit to log-transformed data
    event_idx : int
        Index of flare peak in the cutout
    flare_length : int
        Length of flare in data points
    chi_squared : float
        Chi-squared value of fit
    r_sq : float
        R-squared value of fit
    host_name : str
        Name of host star
    flare_num : int
        Flare number
    sector : int
        TESS sector number
    fast_bool : bool
        Whether data is fast cadence
    output_dir : str
        Directory to save plot
    flux_min : float
        The flux offset used in the fit (from _fit_flare_decay)
    accepted : bool
        Whether flare was accepted (affects plot styling and filename)
    typefileplot : {'png', 'pdf'}
        Output format for the cutout.
    """
    flare_length = operator.index(flare_length)
    prefix = 'rejected_' if not accepted else ''
    suffix = '_fast' if fast_bool else ''
    plot_filename = f'{prefix}S{sector}{suffix}-Flare_{flare_num}_plot'
    plot_path = plot_file_path(os.path.join(output_dir, str(host_name), plot_filename), typefileplot)
    fig, ax = plt.subplots(figsize=(10, 6))
    ax.grid(False, which='both')

    # Plot data with error bars
    ax.errorbar(time, flux, yerr=error, fmt='o', markersize=4,
                alpha=0.7, label='Data', color='black', ecolor='gray')

    # Plot the peak point
    ax.plot(time[event_idx], flux[event_idx], 'r*', markersize=15,
            label='Flare Peak', zorder=5)

    # Generate and plot fitted model using the same flux_min from the fit
    fit_time = np.linspace(time[event_idx], time[event_idx] + time[min(event_idx + flare_length, len(time)-1)] - time[event_idx], 100)
    model_flux = flux_min + np.exp(linear(fit_time, *popt))

    color = 'blue' if accepted else 'orange'
    label = 'Exponential Fit' if accepted else 'Fit (Rejected)'
    ax.plot(fit_time, model_flux, '-', linewidth=2, color=color, label=label)

    # Add horizontal line at median
    ax.axhline(y=1.0, color='gray', linestyle='--', alpha=0.5, linewidth=1)

    # Labels and title
    ax.set_xlabel('Time from peak [minutes]', fontsize=12)
    ax.set_ylabel('Normalized Flux', fontsize=12)

    status = 'Accepted' if accepted else 'Rejected'
    title = f'{host_name} - Sector {sector} - Flare {flare_num} ({status})'
    ax.set_title(title, fontsize=14, fontweight='bold')

    # Add fit statistics as text
    textstr = f'$\\chi^2_r$ = {chi_squared:.3f}\n$R^2$ = {r_sq:.3f}'
    props = dict(boxstyle='round', facecolor='wheat' if accepted else 'lightcoral', alpha=0.8)
    ax.text(0.02, 0.98, textstr, transform=ax.transAxes, fontsize=11,
            verticalalignment='top', bbox=props)

    ax.legend(loc='best', fontsize=10, frameon=True, fancybox=True, framealpha=1.0)

    plt.tight_layout()

    # Save plot
    from tdpy.verbosity import print
    print(f'Writing to {plot_path}...')
    plt.savefig(plot_path, dpi=300, bbox_inches='tight')
    plt.close(fig)


def _save_flare_catalog(output_dir, catalog_name, results, sector, header, cum_obs_time = 0):
    """Save catalog of all detected flares."""
    from tdpy.verbosity import print

    os.makedirs(output_dir, exist_ok=True)

    # Handle case when no flares are found
    if len(results['Host_ID']) == 0:
        # If no flares and header requested, still write header
        if header:
            catalog_path = os.path.join(output_dir, catalog_name)
            print(f'Writing to {catalog_path}...')
            with open(catalog_path, "a") as f:
                header_row = [['Host_ID', 'Sector', 'Flare_#', 'Flare_Epoch',
                              'Flare_Epoch_BJD', 'Amplitude', 'FWHM', 'Chi_Sq.', 'Obs. Time']]
                np.savetxt(f, header_row, delimiter=",", fmt='%s')
        return  # Exit early if no flares

    # Validate that all required keys have the same length
    n_flares = len(results['Host_ID'])
    required_keys = ['Host_ID', 'flare_number', 'peak_time', 'peak_time_BJD',
                     'amplitude', 'time_scale', 'chi_square']
    for key in required_keys:
        if key not in results:
            raise KeyError(f"Missing required key '{key}' in results dictionary")
        if len(results[key]) != n_flares:
            raise ValueError(f"Length mismatch: results['{key}'] has {len(results[key])} elements, "
                           f"but results['Host_ID'] has {n_flares} elements")

    # Convert all lists to 1D numpy arrays to ensure consistent dimensions
    # Debug: print shapes to understand what's happening
    arrays_to_stack = []
    for i, (name, data) in enumerate([
        ('Host_ID', results['Host_ID']),
        ('sector', [sector] * n_flares),
        ('flare_number', results['flare_number']),
        ('peak_time', results['peak_time']),
        ('peak_time_BJD', results['peak_time_BJD']),
        ('amplitude', results['amplitude']),
        ('time_scale', results['time_scale']),
        ('chi_square', results['chi_square']),
        ('cum_obs_time', [cum_obs_time] * n_flares)
    ]):
        arr = np.array(data).flatten()
        arrays_to_stack.append(arr)

    catalog_data = np.column_stack(arrays_to_stack)

    catalog_path = os.path.join(output_dir, catalog_name)
    print(f'Writing to {catalog_path}...')
    with open(catalog_path, "a") as f:
        if header:
            header_row = [['Host_ID', 'Sector', 'Flare_#', 'Flare_Epoch',
                          'Flare_Epoch_BJD', 'Amplitude', 'FWHM', 'Chi_Sq.', 'Obs. Time']]
            np.savetxt(f, header_row, delimiter=",", fmt='%s')
        np.savetxt(f, catalog_data, delimiter=",", fmt='%s')

def tier3(tier_2_output_dir, tier_3_working_dir, tier_3_output_dir, templates_dir, catalog_dir = os.getcwd(),
          host_name = 'My_Host', NS_CPUS = 10, baseline = 'hybrid_spline', N_Flare_to_Model = 1, cum_obs_time = 0, fast = False, sector=1, TOI_Bool = False):

    """Process tier 3 flare analysis using allesfitter model comparison.
        This function performs model comparison on flare candidates from tier 2 analysis,
        runs nested sampling fits, and saves the best-fit parameters and outputs.
        Parameters
        ----------
        tier_2_output_dir : str
            Directory containing tier 2 flare CSV files to be processed.
        tier_3_working_dir : str
            Directory containing working directories for allesfitter model fitting.
        tier_3_output_dir : str
            Directory where tier 3 output files (plots, logs) will be saved.
        templates_dir : str
            Directory containing allesfitter template params.csv, settings.csv files.
        catalog_dir : str, optional
            Directory where the parameter catalog CSV will be saved. Default is current working directory.
        host_name : str, optional
            Name of the host star or object being analyzed. Default is 'My_Host'.
        NS_CPUS : int, optional
            Number of CPUs to use for nested sampling. Default is 10.
        baseline : str, optional
            Type of baseline model to use. Default is 'hybrid_spline'.
        N_Flare_to_Model : int, optional
            Number of flare models to compare. Default is 1.
        Returns
        -------
        None
            This function saves outputs to disk and does not return a value.
        Notes
        -----
        - For each flare CSV in tier_2_output_dir, performs model comparison
        - Saves best-fit parameters to a catalog CSV file
        - Copies output files (corner plot, fit results, log) to the output directory
        - Renames corner plots with flare-specific naming convention
        - Clears working directories after processing each flare
        - Creates output directory if it doesnt exists"""

    if type(host_name) == str:
        query_name = host_name.replace(' ', '_')
    elif type(host_name) == int:
        query_name = host_name
    working_dirs = os.listdir(tier_3_working_dir)
    tier_3_working_dirs = []
    dir_name = str(host_name)
    for dirs in working_dirs:
        tier_3_working_dirs.append(os.path.join(tier_3_working_dir, dirs))
    flare_csvs = sorted([f for f in os.listdir(tier_2_output_dir) if f.endswith('.csv')],
                        key=lambda f: (_extract_flare_number(f) is None, _extract_flare_number(f) or 10**12, f))
    os.makedirs(os.path.join(tier_3_output_dir, dir_name), exist_ok=True)
    output = os.path.join(tier_3_output_dir, dir_name)

    completed_files = set(os.listdir(output))
    flare_csvs = [flare_file for flare_file in flare_csvs
                  if f'{flare_file.replace(".csv", "")}_ns_corner.png' not in completed_files]
    for flares in flare_csvs:
        try:
            if N_Flare_to_Model == 1 or N_Flare_to_Model > 1:
                params, dlogZ, model = allesfitter_priors.model_compare(os.path.join(tier_2_output_dir, flares), tier_3_working_dirs, templates_dir,
                                                                        baseline= baseline, NS_CPUS= NS_CPUS, N_models=N_Flare_to_Model)
            if TOI_Bool == False:
                star = Query_Host_Params(query_name, table = 'pscomppars')
            elif TOI_Bool == True:
                star = Query_Host_Params_TOI(int(query_name))
            flare_params = []
            upper_uncertainty = []
            lower_uncertainty = []
            if params is not None:
                for field in ('Teff', 'Radius'):
                    measurement = getattr(star, field)
                    if (np.ma.is_masked(measurement) or any(np.ma.is_masked(value) for value in measurement)
                            or np.iscomplexobj(measurement)):
                        raise ValueError(f'Invalid host {field} measurement')
                    values = np.asarray(measurement, dtype=float)
                    if values.shape != (3,) or not np.isfinite(values).all() or values[0] <= 0:
                        raise ValueError(f'Invalid host {field} measurement')
                N = len(params)
                flare_number = int(flares.split('Flare_')[1].split('.csv')[0])
                for param in params:
                    flare_params.append(param['epoch'][0])
                    flare_params.append(param['fwhm'][0])
                    flare_params.append(param['amplitude'][0])
                    lower_uncertainty.append(param['fwhm'][1])
                    upper_uncertainty.append(param['fwhm'][2])
                    lower_uncertainty.append(param['amplitude'][1])
                    upper_uncertainty.append(param['amplitude'][2])
                energy, energy_l, energy_u = allesfitter_priors.flare_energy(np.array(flare_params), star.Teff[0], star.Radius[0], uncertainty = True,
                                                        param_lower=np.array(lower_uncertainty), param_upper=np.array(upper_uncertainty), Teff_unc=[star.Teff[1], star.Teff[2]],
                                                        R_unc=[star.Radius[1], star.Radius[2]], N=N)
                cutout = re.fullmatch(r'S(\d+)(_fast)?-Flare_\d+\.csv', flares)
                cutout_sector = int(cutout.group(1)) if cutout else sector
                cutout_fast = bool(cutout.group(2)) if cutout else fast
                allesfitter_priors.save_params_to_csv(host_name, flare_number, params, energy=[energy, energy_l, energy_u], dlogZ=dlogZ, output_dir=catalog_dir, cum_obs_time=cum_obs_time, fast=cutout_fast, sector=cutout_sector)
                allesfitter_priors.copy_output(tier_3_working_dirs[model], ['ns_corner', 'ns_fit', 'logfile'], output)
                os.rename(os.path.join(output, 'ns_corner.png', ), os.path.join(output, f'{flares.replace(".csv", "")}_ns_corner.png'))
            for dirs in os.listdir(tier_3_working_dir):
                allesfitter_priors.clear_workingdir(os.path.join(tier_3_working_dir, dirs))
        except Exception as e:
            print(f'Error with {flares}, moving to next flare.')
            traceback.print_exc()
            for dirs in os.listdir(tier_3_working_dir):
                allesfitter_priors.clear_workingdir(os.path.join(tier_3_working_dir, dirs))
            continue


##EVE Related Functions (Solar)
def EVE_detrend(data, time, return_trend = True):
    time = np.asarray(time)
    if time.ndim != 1 or np.unique(time).size < 3 or not np.all(np.isfinite(time)):
        raise ValueError('EVE quadratic detrending requires at least three distinct finite times')
    relative_time = time - time[0]
    p = np.polyfit(relative_time, data, 2)
    trend = np.polyval(p,relative_time)
    flux = data - trend
    if return_trend == True:
        return flux, trend
    else:
        return flux
def EVE_data_extract(fits_lc_file, line_bool = True, diode_bool = False, line = 'HI', band = 'GOES-14 EUV-A'):
    '''

    Parameters
    ----------
    fits_lc_file : string
        Path to an EVE Level 2 lines FITS file.

    Returns
    -------
    lc : named tuple
        Flux, uncertainty, and Julian Date on the TAI scale. The times are not
        corrected to the solar-system barycenter. Rows with nonfinite time,
        irradiance, or uncertainty are excluded together.

    '''
    from tdpy.verbosity import print

    if line_bool == True and diode_bool == True:
        raise ValueError('Select either a line or a diode, not both')
    if (line_bool == True or diode_bool == True) and line != 'HI':
        raise ValueError("Only the 'HI' line is supported")
    if line_bool == False and diode_bool == False and band not in (
            'GOES-14 EUV-A', 'GOES-14 EUV-B', 'MEGS-A1', 'MEGS-A2',
            'MEGS-B short', 'MEGS-B both', 'MEGS-B long'):
        raise ValueError('Unsupported EVE band')

    if diode_bool == True and line_bool == False:
        prefix = 'DIODE'
        if line == 'HI':
            index = 5
            min_wave = 121
            max_wave = 122
    if line_bool == True and diode_bool == False:
        prefix = 'LINE'
        if line == 'HI':
            index = 34
    elif line_bool == False and diode_bool == False:
        prefix = 'BAND'
        if band == 'GOES-14 EUV-A':
            index = 7
        if band == 'GOES-14 EUV-B':
            index = 8
        if band == 'MEGS-A1':
            index = 15
        if band == 'MEGS-A2':
            index = 16
        if band == 'MEGS-B short':
            index = 17
        if band == 'MEGS-B both':
            index = 18
        if band == 'MEGS-B long':
            index = 19
    print(f'Reading from {fits_lc_file}...')
    with fits.open(fits_lc_file) as hdul:
        irradiance = np.array(hdul[6].data[f'{prefix}_IRRADIANCE'])
        error = np.array(hdul[6].data[f'{prefix}_ACCURACY'])
        flags = np.array(hdul[6].data['FLAGS'])
        time = np.array(hdul[6].data['TAI'])
        if prefix == 'LINE':
            channel_meta = hdul['LinesMeta'].data[index]
            min_wave = float(channel_meta['WAVE_MIN'])
            max_wave = float(channel_meta['WAVE_MAX'])
        elif prefix == 'BAND':
            channel_meta = hdul['BandsMeta'].data[index]
            min_wave = float(channel_meta['LOW_WAVELENGTH_NM'])
            max_wave = float(channel_meta['HIGH_WAVELENGTH_NM'])

    irradiance = irradiance[:,index]
    irradiance_indices = np.where(irradiance == -1)
    irradiance = np.delete(irradiance, irradiance_indices)

    flags = np.delete(flags, irradiance_indices)

    error = error[:,index]
    error = np.delete(error, irradiance_indices)

    time = np.delete(time, irradiance_indices)

    flag_indicies = np.where(flags != 0)

    irradiance = np.delete(irradiance, flag_indicies)
    time = np.delete(time, flag_indicies)
    error = np.delete(error, flag_indicies)

    finite = finite_values_mask(time, irradiance, error)
    time, irradiance, error = time[finite], irradiance[finite], error[finite]
    flux = normalize_by_median(irradiance) if irradiance.size else irradiance
    time = (Time('1958-01-01T00:00:00', scale='tai') + TimeDelta(time, format='sec')).tai.jd
    error= normalize_by_median(error, irradiance) if irradiance.size else error
    LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'error'])
    BandMeta = c.namedtuple('Metadata', ['band', 'wave_min', 'wave_max'])
    meta = BandMeta(line if prefix in ('LINE', 'DIODE') else band, min_wave,max_wave)
    lc = LightCurve(time, flux, error)
    return lc, meta

def EVE_tier0(EVE_fits_file, diode_bool = False, line_bool = True, cadence=1, band='GOES-14 EUV-A', line='HI'):
    '''
    Tier 0 of ardor. This function accepts a TESS '...lc.fits' file, and returns
    a named tuple which contains a NAN free, detrended and normalized
    light curve. Additionally returns the observation time, as well as a boolean
    denoting if it is 2 minute or 20 second cadence data, as well as the
    derived trend in the detrending process.

    Parameters
    ----------
    TESS_fits_file : string
        The TESS light curve you wish to detrend and clean up.
    Returns
    -------
    LightCurve : named tuple
        A named tuple which has keys:
            - time: Julian Date on the TAI scale, without a barycentric correction. (array)
            - flux: normalized flux. (array)
            - detrended_flux: Detrended, normalized flux. (array)
            - error: Normalized error. (array)
            - fast_bool: Boolean denoting if the TESS data is 2 minute or 20
            second cadence. fast == True means 20 second cadence. (bool)
            - obs_time: The total observation time reflected by the data, in
            minutes. This only counts data present in the file, excludes gaps
            or NAN values. (float)
            - trend: The trend removed in the detrending step. (array)
    '''
    lc,meta = EVE_data_extract(EVE_fits_file, line_bool=line_bool, diode_bool=diode_bool, band = band, line = line)
    detrend_flux, trend = EVE_detrend(lc.flux, lc.time)
    observation_time = cadence*len(lc.time)
    LightCurve = c.namedtuple('LightCurve', ['time', 'flux', 'detrended_flux', 'error', 'obs_time', 'trend'])
    LightCurve.time_system = 'JD(TAI)'
    lc = LightCurve(lc.time, lc.flux, detrend_flux, lc.error, observation_time, trend)

    return lc,meta
