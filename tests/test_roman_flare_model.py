import numpy as np
import pytest

from ardor.Roman.flare_model import (
    baseline_model,
    ensure_ratio_param_specs,
    infer_ratio_grid_bounds,
    load_flare_data_csv,
    load_ratio_data_csv,
    load_ratio_grid,
    load_sampler_settings_csv,
    log_likelihood,
    model_flux,
    normalize_ratio_filter,
    parameter_names,
    resolve_ratio_grid_path,
    split_theta,
    truth_vector_from_names,
)


@pytest.mark.parametrize('cadence', [12, 12., np.float32(12.3), np.float64(12.3)])
def test_synthetic_light_curve_reuses_minutes_per_day(cadence, monkeypatch):
    from unittest.mock import Mock
    from ardor.Roman import flare_color
    from tdpy.time_units import minutes_per_day

    assert flare_color.minutes_per_day is minutes_per_day
    shared = Mock(wraps=minutes_per_day)
    monkeypatch.setattr(flare_color, 'minutes_per_day', shared)
    time, flux, errors = flare_color.create_syn_lc([], [], cadence=cadence, duration=.1)
    expected = np.arange(0, .1, cadence / (60 * 24))
    np.testing.assert_array_equal(time, expected)
    assert time.dtype == expected.dtype
    assert flux == errors == []
    shared.assert_called_once_with()


@pytest.mark.parametrize('normalize', [False, True])
def test_synthetic_light_curve_reuses_median_normalization(normalize, monkeypatch):
    from unittest.mock import Mock
    from ardor.Roman import flare_color
    from ardor.Utils.Utils import normalize_flux_and_error

    time = np.arange(0, .1, 12 / (60 * 24))  # [day]
    previous_state = np.random.get_state()
    try:
        np.random.seed(42)
        flux = [np.random.normal(loc=level, scale=error, size=len(time))
                for level, error in ((100., 1.), (200., 2.))]
        errors = [value * np.ones_like(curve) for value, curve in zip((1., 2.), flux)]
        if normalize:
            expected_flux = [curve / np.median(curve) for curve in flux]
            expected_errors = [error / np.median(curve) for curve, error in zip(flux, errors)]
        else:
            expected_flux, expected_errors = flux, errors
        expected_state = np.random.get_state()
        assert flare_color.normalize_flux_and_error is normalize_flux_and_error
        shared = Mock(wraps=normalize_flux_and_error)
        monkeypatch.setattr(flare_color, 'normalize_flux_and_error', shared)
        np.random.seed(42)
        actual_time, actual_flux, actual_errors = flare_color.create_syn_lc(
            [100., 200.], [1., 2.], cadence=12, duration=.1, normalize=normalize)
        actual_state = np.random.get_state()
    finally:
        np.random.set_state(previous_state)
    np.testing.assert_array_equal(actual_time, time)
    for actual, expected in zip(actual_flux, expected_flux):
        np.testing.assert_array_equal(actual, expected)
    for actual, expected in zip(actual_errors, expected_errors):
        np.testing.assert_array_equal(actual, expected)
    np.testing.assert_array_equal(actual_state[1], expected_state[1])
    assert actual_state[0] == expected_state[0] and actual_state[2:] == expected_state[2:]
    assert shared.call_count == (2 if normalize else 0)


@pytest.mark.parametrize('random_parameters', [False, True])
@pytest.mark.parametrize('normalize', [False, True])
def test_synthetic_spot_signal_preserves_original_units_and_draw_order(random_parameters, normalize, monkeypatch):
    from unittest.mock import Mock
    from ardor.Roman import flare_color
    from tdpy.exoplanet import unwrapped_orbital_angle

    options = dict(cadence=12, duration=.1, spot_amplitude=.03, normalize=normalize,
                   spot_period_days=None if random_parameters else 2.5,
                   spot_phase=None if random_parameters else .4)
    assert flare_color.unwrapped_orbital_angle is unwrapped_orbital_angle
    previous_state = np.random.get_state()
    try:
        monkeypatch.setattr(flare_color, 'unwrapped_orbital_angle', lambda time, period: 2.0 * np.pi * time / period)
        np.random.seed(42)
        expected = flare_color.create_syn_lc([100., 200.], [1., 2.], **options)
        expected_state = np.random.get_state()
        shared = Mock(wraps=unwrapped_orbital_angle)
        monkeypatch.setattr(flare_color, 'unwrapped_orbital_angle', shared)
        np.random.seed(42)
        actual = flare_color.create_syn_lc([100., 200.], [1., 2.], **options)
        actual_state = np.random.get_state()
    finally:
        np.random.set_state(previous_state)
    np.testing.assert_array_equal(actual[0], expected[0])
    for actual_group, expected_group in zip(actual[1:], expected[1:]):
        for observed, reference in zip(actual_group, expected_group):
            np.testing.assert_array_equal(observed, reference)
    assert actual_state[0] == expected_state[0]
    np.testing.assert_array_equal(actual_state[1], expected_state[1])
    assert actual_state[2:] == expected_state[2:]
    assert shared.call_count == 2
    for call in shared.call_args_list:
        np.testing.assert_array_equal(call.args[0], actual[0])
        if not random_parameters:
            assert call.args[1] == 2.5
        else:
            assert 1.0 <= call.args[1] < 30.0


@pytest.mark.parametrize('normalize', [False, True])
@pytest.mark.parametrize('phase', [0.0, 0.4])
def test_synthetic_spot_period_uses_days(normalize, phase):
    from ardor.Roman import flare_color

    time, fluxes, errors = flare_color.create_syn_lc(
        [100., 200.], [0., 0.], cadence=360, duration=2.,
        spot_amplitude=0.1, spot_period_days=1., spot_phase=phase, normalize=normalize,
    )
    np.testing.assert_array_equal(time, np.arange(0., 2., 0.25))
    for baseline, flux, error in zip((100., 200.), fluxes, errors):
        expected = baseline * (1. + 0.1 * np.sin(2. * np.pi * time + phase))
        if normalize:
            expected /= np.median(expected)
        np.testing.assert_allclose(flux, expected, rtol=1e-14, atol=1e-14)
        np.testing.assert_array_equal(error, np.zeros_like(time))


def test_synthetic_spot_signal_uses_tdpy():
    import subprocess
    import sys

    code = '''
import numpy as np
import tdpy.exoplanet
import tdpy.util
assert callable(tdpy.exoplanet.unwrapped_orbital_angle)
from ardor.Roman import flare_color
time = np.array([-.1, 0., .1], dtype=np.float32)
actual = flare_color.unwrapped_orbital_angle(time, 1440.)
expected = 2.0 * np.pi * time / 1440.
np.testing.assert_array_equal(actual, expected)
assert actual.dtype == expected.dtype
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('temperature,reddening', [(5500.0, 0.1), (5900.0, 0.16)])
def test_flare_color_uses_shared_nearest_indices_and_preserves_injections(
        tmp_path, monkeypatch, capsys, temperature, reddening):
    from unittest.mock import Mock
    import pandas as pd
    from tdpy.numerics import find_nearest_index
    from ardor.Roman import flare_color

    for band, factor in [('F087', 1.0), ('F213', 2.0)]:
        path = tmp_path / f'{band}.csv'
        print(f'Writing to {path}...')
        pd.DataFrame([[factor, factor * 1.5], [factor * 2, factor * 3]],
                     index=[5000.0, 6000.0], columns=[0.0, 0.2]).to_csv(path)
    monkeypatch.setattr(flare_color, 'get_data_file', lambda name: tmp_path / name)
    time = np.linspace(0.0, 1.0, 101)  # [day]
    flux = [np.full(time.size, level) for level in (2000.0, 200.0, 200.0)]
    options = dict(ratio_params={'Teff': temperature, 'EBV': reddening}, behavior='set',
                   t_peaks_days=[0.5], fwhms_days=[0.1], amplitudes_frac=[0.02])
    original = lambda values, target: np.abs(values - target).argmin()
    monkeypatch.setattr(flare_color, 'find_nearest_index', original)
    expected = flare_color.inject_random_flares(time, flux, **options)
    shared = Mock(wraps=find_nearest_index)
    monkeypatch.setattr(flare_color, 'find_nearest_index', shared)
    actual = flare_color.inject_random_flares(time, flux, **options)

    assert shared.call_count == 4
    assert actual[1] == expected[1]
    for actual_group, expected_group in zip((actual[0], actual[2], actual[4]),
                                             (expected[0], expected[2], expected[4])):
        for actual_array, expected_array in zip(actual_group, expected_group):
            np.testing.assert_array_equal(actual_array, expected_array)
    np.testing.assert_array_equal(actual[3], expected[3])
    output = capsys.readouterr().out
    for band in ('F087', 'F213'):
        assert f'Reading from {tmp_path / f"{band}.csv"}...' in output


@pytest.mark.parametrize('baseline_scales', [(1.0, 1.0, 1.0), (0.1, 0.1, 0.1), (2.0, 0.5, 1.5)])
@pytest.mark.parametrize('header_style', ['numeric', 'exported'])
def test_multiband_flare_injection_scales_each_event_independently(tmp_path, monkeypatch, baseline_scales, header_style):
    import pandas as pd
    from ardor.Flares.aflare import aflare1
    from ardor.Roman import flare_color

    for band, ratio in [('F087', 2.0), ('F213', 0.5)]:
        columns = [0.0, 0.2] if header_style == 'numeric' else ['EBV_0.0', 'EBV_0.2']
        table = pd.DataFrame([[ratio * 3, ratio * 4], [ratio * 5, ratio]],
                             index=[5000.0, 9000.0], columns=columns)
        table.index.name = 'Teff_K' if header_style == 'exported' else None
        table.to_csv(tmp_path / f'{band}.csv')
    monkeypatch.setattr(flare_color, 'get_data_file', lambda name: tmp_path / name)
    time = np.linspace(0.0, 1.0, 1001)
    base_fluxes = [2000.0, 200.0, 400.0]
    fluxes = [np.full(time.size, scale * value) for scale, value in zip(baseline_scales, base_fluxes)]
    original = [flux.copy() for flux in fluxes]
    peaks = [0.25, 0.75]
    widths = [0.02, 0.02]
    fractions = [0.02, 0.05]
    injected, events, models, smooth_time, smooth_models = flare_color.inject_random_flares(
        time, fluxes, behavior='set', t_peaks_days=peaks, fwhms_days=widths,
        amplitudes_frac=fractions, base_fluxes=base_fluxes, ratio_params={'Teff': 8900, 'EBV': 0.16},
    )
    for channel, ratio in enumerate((1.0, 2.0, 0.5)):
        amplitudes = np.asarray(fractions) * base_fluxes[0] * ratio * baseline_scales[channel]
        expected = sum(aflare1(time, peak, width, amplitude)
                       for peak, width, amplitude in zip(peaks, widths, amplitudes))
        expected_smooth = sum(aflare1(smooth_time, peak, width, amplitude)
                              for peak, width, amplitude in zip(peaks, widths, amplitudes))
        np.testing.assert_allclose(models[channel], expected, rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(smooth_models[channel], expected_smooth, rtol=1e-14, atol=1e-14)
        np.testing.assert_allclose(injected[channel], original[channel] + expected)
        np.testing.assert_array_equal(fluxes[channel], original[channel])
    assert [event['amplitude_frac'] for event in events] == fractions


def test_multiband_flare_injection_rejects_unsupported_channel_count(monkeypatch):
    from ardor.Roman import flare_color

    monkeypatch.setattr(flare_color, 'get_data_file', lambda name: pytest.fail('Unexpected ratio lookup'))
    with pytest.raises(ValueError, match='At most three channels'):
        flare_color.inject_random_flares(np.linspace(0, 1, 10), [np.ones(10)] * 4)


def test_observe_spectrum_uses_shared_collecting_area(monkeypatch, tmp_path):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy import units as u
    from ardor.Roman import flare_color
    from tdpy.astro import circular_aperture_area

    class Spectrum:
        def normalize(self, *args, **kwargs):
            return self

    class Observation:
        def __init__(self, spectrum, band):
            pass

        def countrate(self, area):
            assert area == np.pi * (6. * u.m / 2)**2
            return 42. * u.ct / u.s

    monkeypatch.setattr(flare_color, 'stsyn', SimpleNamespace(band=lambda name: object()))
    monkeypatch.setattr(flare_color, 'syn', SimpleNamespace(
        SourceSpectrum=SimpleNamespace(from_file=lambda name: object()), Observation=Observation))
    monkeypatch.setattr(flare_color, 'ROMAN_FILTERS', {'F146': object()})
    assert flare_color.circular_aperture_area is circular_aperture_area
    shared = Mock(wraps=circular_aperture_area)
    monkeypatch.setattr(flare_color, 'circular_aperture_area', shared)
    flux, errors = flare_color.observe_spectrum_flux(
        Spectrum(), filter_names=['F146'], telescope_diameter=6. * u.m, vega_path=tmp_path / 'vega.fits')
    assert flux['F146'] == 42. * u.ct / u.s
    assert errors['F146'] == np.sqrt(42. * 66.) / 66. * u.ct / u.s
    shared.assert_called_once_with(6. * u.m)


@pytest.mark.parametrize('extinct_step', [10, 0.01])
@pytest.mark.parametrize('temp_min,temp_max,temp_step', [(9000, 9000, 10), (9000.5, 9001.0, 0.5)])
def test_exported_ratio_grids_are_usable_for_multiband_injection(
    tmp_path, monkeypatch, extinct_step, temp_min, temp_max, temp_step):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from astropy import units as u
    from ardor.Flares.aflare import aflare1
    from ardor.Roman import flare_color
    from tdpy.astro import circular_aperture_area

    assert flare_color.circular_aperture_area is circular_aperture_area
    shared_area = Mock(wraps=circular_aperture_area)
    monkeypatch.setattr(flare_color, 'circular_aperture_area', shared_area)

    class Band:
        def __init__(self, name, ebv=0.0):
            self.name = name
            self.ebv = ebv

        def __mul__(self, other):
            return Band(self.name, other)

    class Spectrum:
        def normalize(self, *args, **kwargs):
            return self

    class Observation:
        def __init__(self, spectrum, band, **kwargs):
            self.band = band

        def countrate(self, area):
            assert area == np.pi * (2.4 * u.m / 2)**2
            rate = {'F146': 1.0, 'F087': 2.0, 'F213': 0.5}[self.band.name]
            if self.band.name != 'F146':
                rate *= 1.0 + self.band.ebv
            return rate * u.ct / u.s

    reddening = SimpleNamespace(extinction_curve=lambda ebv: ebv)
    monkeypatch.setattr(flare_color, 'stsyn', SimpleNamespace(band=lambda name: Band('F146')))
    monkeypatch.setattr(flare_color, 'syn', SimpleNamespace(
        ReddeningLaw=SimpleNamespace(from_extinction_model=lambda name: reddening), Observation=Observation
    ))
    monkeypatch.setattr(flare_color, 'build_blackbody_spectrum', lambda temperature: Spectrum())
    monkeypatch.setattr(flare_color, 'ROMAN_FILTERS', {band: Band(band) for band in ('F146', 'F087', 'F213')})
    monkeypatch.setattr(flare_color, 'get_data_file', lambda name: tmp_path / name)
    for band in ('F087', 'F213'):
        flare_color.export_blackbody_ratio_grid_csv(tmp_path / f'{band}.csv', temp_min=temp_min,
                                                   temp_max=temp_max, temp_step=temp_step,
                                                   extinct_step=extinct_step, band=band)
        grid = load_ratio_grid(tmp_path / f'{band}.csv')
        np.testing.assert_array_equal(grid['ebv_values'], np.arange(0, 10 + extinct_step, extinct_step))
        np.testing.assert_array_equal(grid['teff_values'], np.arange(temp_min, temp_max + temp_step, temp_step))
    assert shared_area.call_count == 2
    time = np.linspace(0.0, 1.0, 101)
    fluxes = [np.full(time.size, value) for value in (2000.0, 200.0, 400.0)]
    _, _, models, _, _ = flare_color.inject_random_flares(
        time, fluxes, behavior='set', t_peaks_days=[0.5], fwhms_days=[0.1],
        amplitudes_frac=[0.02], base_fluxes=[2000.0, 200.0, 400.0],
        ratio_params={'Teff': 9000, 'EBV': 0.096},
    )
    selected_ebv = 0.0 if extinct_step == 10 else 0.1
    for model, amplitude in zip(models, (40.0, 80.0 * (1 + selected_ebv), 20.0 * (1 + selected_ebv))):
        np.testing.assert_allclose(model, aflare1(time, 0.5, 0.1, amplitude))


def test_superflare_required_import_error_is_not_hidden(monkeypatch):
    import builtins
    import importlib
    import sys

    original_import = builtins.__import__

    def blocked_import(name, globals=None, locals=None, fromlist=(), level=0):
        if name == 'ardor.Roman.flare_color' and level == 0:
            raise ImportError('required flare color import failed')
        return original_import(name, globals, locals, fromlist, level)

    monkeypatch.delitem(sys.modules, 'ardor.Roman.Super_Flare_Freq', raising=False)
    monkeypatch.setattr(builtins, '__import__', blocked_import)
    with pytest.raises(ImportError, match='required flare color import failed'):
        importlib.import_module('ardor.Roman.Super_Flare_Freq')


def test_superflare_catalog_filter_preserves_seeded_sampling(tmp_path, monkeypatch):
    from unittest.mock import Mock
    import pandas as pd
    from tdpy.statistics import finite_pair_mask
    from ardor.Roman import Super_Flare_Freq as frequency

    catalog = tmp_path / 'catalog.csv'
    pd.DataFrame({
        'Flux': [100.0, np.nan, 100.0, np.inf, -10.0, 200.0, 300.0, 400.0, 500.0],
        'Flux_err': [1.0, 1.0, np.nan, 1.0, 1.0, 2.0, 3.0, np.inf, 0.0],
        'teff_gspphot': [3500, 3500, 3500, 3500, 3500, 4000, 5000, 3500, 3500],
    }).to_csv(catalog, index=False)
    original = catalog.read_bytes()
    original_sample = pd.DataFrame.sample
    samples = []

    def record_sample(frame, *args, **kwargs):
        selected = original_sample(frame, *args, **kwargs)
        samples.append((frame.copy(), selected.copy(), kwargs.copy()))
        return selected

    monkeypatch.setattr(pd.DataFrame, 'sample', record_sample)
    monkeypatch.setattr(frequency, 'finite_pair_mask',
                        lambda first, second: np.isfinite(first) & np.isfinite(second))
    frequency.Injection_Recovery(tmp_path / 'original', catalog, n_iterations=0,
                                 n_stars=2, seed=41, teff_range=(3000, 4500))
    shared = Mock(wraps=finite_pair_mask)
    monkeypatch.setattr(frequency, 'finite_pair_mask', shared)
    frequency.Injection_Recovery(tmp_path / 'shared', catalog, n_iterations=0,
                                 n_stars=2, seed=41, teff_range=(3000, 4500))

    shared.assert_called_once()
    assert samples[1][0]['Flux'].tolist() == [100.0, 200.0, 500.0]
    pd.testing.assert_frame_equal(samples[0][0], samples[1][0])
    pd.testing.assert_frame_equal(samples[0][1], samples[1][1])
    assert samples[0][2] == samples[1][2] == {'n': 2, 'random_state': 41}
    assert catalog.read_bytes() == original


def test_superflare_recovery_uses_shared_nearest_indices(tmp_path, monkeypatch, capsys):
    from unittest.mock import Mock
    import pandas as pd
    from tdpy.numerics import find_nearest_index
    from ardor.Roman import Super_Flare_Freq as frequency

    catalog = tmp_path / 'catalog.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Flux': [100.0], 'Flux_err': [1.0]}).to_csv(catalog, index=False)
    time = np.arange(240.0) / (24 * 60)  # [day]
    baseline = 100.0 + np.sin(time)  # [count/s]
    events = [dict(t_peak_day=peak / (24 * 60), fwhm_day=2.0 / (24 * 60), amplitude_frac=amplitude)
              for peak, amplitude in ((0.5, 0.1), (120.5, 0.2), (239.8, 0.3))]
    monkeypatch.setattr(frequency, 'create_syn_lc', lambda *args, **kwargs: (time.copy(), [baseline.copy()], None))
    monkeypatch.setattr(frequency, 'inject_random_flares',
                        lambda time, flux, **kwargs: (flux, events, None, None, None))
    monkeypatch.setattr(frequency.Flare, 'flare_ID', lambda *args, **kwargs: ([0, 120, 239], [1, 1, 1]))
    tier2 = Mock(return_value=(None, {'event_index': [120]}))
    monkeypatch.setattr(frequency.Flare, 'tier2', tier2)
    original = lambda values, target: int(np.argmin(np.abs(values - target)))
    monkeypatch.setattr(frequency, 'find_nearest_index', original)
    expected = frequency.Injection_Recovery(tmp_path / 'original', catalog, n_iterations=1)
    shared = Mock(wraps=find_nearest_index)
    monkeypatch.setattr(frequency, 'find_nearest_index', shared)
    reference = Mock(wraps=frequency.tess_bjd_reference)
    monkeypatch.setattr(frequency, 'tess_bjd_reference', reference)
    actual = frequency.Injection_Recovery(tmp_path / 'shared', catalog, n_iterations=1)

    assert shared.call_count == len(events)
    reference.assert_called_once()
    np.testing.assert_array_equal(tier2.call_args.args[0].time, 2457000 + time)
    assert [find_nearest_index(*call.args) for call in shared.call_args_list] == [0, 120, 239]
    assert actual['n_lightcurves'] == expected['n_lightcurves'] == 1
    assert actual['n_t1_injections'] == expected['n_t1_injections'] == 3
    assert actual['n_t2_survivors'] == expected['n_t2_survivors'] == 3
    for key in ('t1_file', 't2_file'):
        print(f'Reading from {expected[key]}...')
        expected_rows = pd.read_csv(expected[key])
        print(f'Reading from {actual[key]}...')
        actual_rows = pd.read_csv(actual[key])
        pd.testing.assert_frame_equal(actual_rows, expected_rows)
        if key == 't2_file':
            assert actual_rows['Accepted?'].tolist() == [False, True, False]
    output = capsys.readouterr().out
    assert f'Reading from {catalog}...' in output
    for key in ('t1_file', 't2_file', 'timing_file'):
        assert f'Writing to {actual[key]}...' in output


def test_superflare_recovery_uses_real_seeded_day_based_generators(tmp_path, monkeypatch):
    import pandas as pd
    from ardor.Roman import flare_color
    from ardor.Roman import Super_Flare_Freq as frequency
    from ardor.Flares.aflare import aflare1

    catalog = tmp_path / 'catalog.csv'
    pd.DataFrame({'Flux': [100.0], 'Flux_err': [1.0]}).to_csv(catalog, index=False)
    monkeypatch.setattr(flare_color, 'get_data_file', lambda name: pytest.fail('Single-band simulation requested ratio data'))
    detected_flux = []
    received_curves = []
    monkeypatch.setattr(frequency.Flare, 'flare_ID',
                        lambda flux, *args, **kwargs: (detected_flux.append(np.asarray(flux).copy()) or [], []))
    monkeypatch.setattr(frequency.Flare, 'tier2',
                        lambda curve, *args, **kwargs: (received_curves.append(curve) or None, {'event_index': []}))
    seed = 41
    rng = np.random.default_rng(seed)
    time, baselines, _ = flare_color.create_syn_lc([100.0], [1.0], cadence=12, duration=2, rng=rng)
    baseline = baselines[0] / np.median(baselines[0])
    injected, events, _, _, _ = flare_color.inject_random_flares(time, [baseline], n_flares=3, rng=rng)
    indices = [int(np.argmin(np.abs(time - event['t_peak_day']))) for event in events]
    assert len(set(indices)) == len(events)

    result = frequency.Injection_Recovery(tmp_path / 'real', catalog, n_iterations=1,
                                          n_flares=3, cadence_min=12, duration_days=2, seed=seed)
    assert result['n_lightcurves'] == 1 and result['n_t1_injections'] == 3
    np.testing.assert_array_equal(detected_flux[0], injected[0])
    np.testing.assert_array_equal(received_curves[0].time, 2457000 + time)
    rows = pd.read_csv(result['t1_file'])
    np.testing.assert_allclose(rows['FWHM'], [event['fwhm_day'] for event in events])
    expected_integrals = [np.trapezoid(aflare1(time, event['t_peak_day'], event['fwhm_day'],
                                                np.median(baseline) * event['amplitude_frac']), x=time)
                          for event in events]
    np.testing.assert_allclose(rows['Integral'], expected_integrals, rtol=1e-12, atol=1e-15)


def test_superflare_recovery_runs_native_single_band(tmp_path):
    import pandas as pd
    from ardor.Roman.Super_Flare_Freq import Injection_Recovery

    catalog = tmp_path / 'catalog.csv'
    pd.DataFrame({'Flux': [10000.0], 'Flux_err': [20.0]}).to_csv(catalog, index=False)
    original = catalog.read_bytes()
    result = Injection_Recovery(tmp_path / 'native', catalog, n_iterations=1, n_flares=3,
                                cadence_min=12, duration_days=2, seed=41)
    tier1 = pd.read_csv(result['t1_file'])
    tier2 = pd.read_csv(result['t2_file'])
    timing = pd.read_csv(result['timing_file'])
    assert result['n_lightcurves'] == 1 and result['n_t1_injections'] == len(tier1) == 3
    assert result['n_t2_survivors'] == len(tier2) == int(tier1['Accepted?'].sum())
    assert np.isfinite(tier1[['Amplitude', 'FWHM', 'Error', 'Integral']].to_numpy()).all()
    assert np.isfinite(timing.to_numpy()).all() and (timing.to_numpy() >= 0).all()
    assert catalog.read_bytes() == original


@pytest.mark.parametrize('explicit_paths', [False, True])
@pytest.mark.parametrize('verbosity', ['0', '1'])
def test_flare_area_analysis_reads_configured_inputs_without_mutating_them(tmp_path, monkeypatch, capsys, explicit_paths, verbosity):
    import pandas as pd
    from unittest.mock import Mock
    from ardor.Roman import flare_area
    from ardor.Utils.planck_law import nominal_flare_temperature_k

    assert flare_area.nominal_flare_temperature_k is nominal_flare_temperature_k
    data = tmp_path / 'data'
    data.mkdir()
    catalog_directory = data / 'Flare_Catalogs'
    catalog_directory.mkdir()
    radius_file = data / 'teff_binned_smoothed_radius.csv'
    flare_file = catalog_directory / 'All_Exoplanet_MCMC_Flares.csv'
    pd.DataFrame({'radius_bin_center': [0.2, 0.4, 0.6, 0.8],
                  'teff_3500_3600_K': [1.0, 2.0, 2.0, 1.0]}).to_csv(radius_file, index=False)
    widths = np.array([0.03, 0.01])  # [day]
    pd.DataFrame({'FWHM': widths, 'Host_ID': ['wide_flare', 'narrow_flare'],
                  '#': [1, 2]}).to_csv(flare_file, index=False)
    original_radius = radius_file.read_bytes()
    original_flares = flare_file.read_bytes()
    monkeypatch.setenv('ARDOR_PATH', str(tmp_path))
    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    reader = pd.read_csv
    read_paths = []

    def read_csv(path, *args, **kwargs):
        read_paths.append(path)
        return reader(path, *args, **kwargs)

    monkeypatch.setattr(flare_area.pd, 'read_csv', read_csv)
    temperature = Mock(wraps=flare_area.nominal_flare_temperature_k)
    monkeypatch.setattr(flare_area, 'nominal_flare_temperature_k', temperature)
    options = {'radius_file': radius_file, 'flare_file': flare_file} if explicit_paths else {}
    random_state = np.random.get_state()
    try:
        np.random.seed(42)
        result = flare_area.run_flare_area_analysis(**options)
    finally:
        np.random.set_state(random_state)

    assert result is None
    temperature.assert_called_once_with()
    assert read_paths == [radius_file, flare_file]
    output = capsys.readouterr().out
    if verbosity == '0':
        assert output == ''
    else:
        assert output.startswith(f'Reading from {radius_file}...\nReading from {flare_file}...\n')
        assert 'wide_flare' in output
        assert 'narrow_flare' not in output
    assert radius_file.read_bytes() == original_radius
    assert flare_file.read_bytes() == original_flares


def test_flare_area_analysis_handles_absent_default_input(tmp_path, monkeypatch, capsys):
    from ardor.Roman.flare_area import run_flare_area_analysis

    monkeypatch.setenv('ARDOR_PATH', str(tmp_path))
    monkeypatch.setenv('TDPY_VERBOSITY', '0')
    assert run_flare_area_analysis() is None
    assert capsys.readouterr().out == ''
    assert not list(tmp_path.iterdir())


@pytest.mark.parametrize("sampler_name, dependency", [("mcmc", "emcee"), ("ns", "dynesty")])
@pytest.mark.parametrize("boolean, expected", [("", False), ("True", True), (" Y ", True), ("yes", True), ("1", True), ("0", False), ("false", False), ("no", False), ("2", True), ("other", False)])
def test_shared_settings_csv_preserves_boolean_and_sampler_defaults(
    tmp_path, capsys, monkeypatch, sampler_name, dependency, boolean, expected
):
    from importlib import import_module

    pytest.importorskip(dependency)
    sampler = import_module(f"ardor.Roman.{sampler_name}")
    assert sampler._load_sampler_settings_csv is load_sampler_settings_csv
    filepath = tmp_path / "settings.csv"
    print(f"Writing to {filepath}...")
    filepath.write_text(f"baseline_model,use_ratio_model\nnone,{boolean}\n", encoding="utf-8")
    capsys.readouterr()
    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    quiet_settings = sampler.load_settings_csv(filepath)
    assert capsys.readouterr().out == ""
    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    settings = sampler.load_settings_csv(filepath)
    assert capsys.readouterr().out == f"Reading from {filepath}...\n"
    assert quiet_settings == settings
    expected_settings = {
        "baseline_model": "none", "n_spline_knots": 5, "n_cores": 1,
        "flare_data_csv": None, "use_ratio_model": expected, "ratio_filter": "F087",
        "ratio_grid_csv": None, "ratio_data_csv": None,
        "aux_quiescent_flux": None, "flare_quiescent_flux": None,
    }
    if sampler_name == "mcmc":
        expected_settings.update(nwalkers=64, nsteps=2000, nburn=500)
    else:
        expected_settings.update(nlive=200, dlogz=0.5, maxiter=None)
    assert settings == expected_settings


@pytest.mark.parametrize("sampler_name", ["mcmc", "ns"])
def test_shared_settings_csv_preserves_overrides_and_missing_values(tmp_path, sampler_name):
    filepath = tmp_path / "settings.csv"
    print(f"Writing to {filepath}...")
    filepath.write_text(
        "baseline_model,n_spline_knots,nlive,maxiter,dlogz,n_cores,ratio_filter,aux_quiescent_flux,flare_quiescent_flux,ratio_data_csv\n"
        "spline,7,80,900,0.2,0, f213 ,12,34,ratio.csv\n", encoding="utf-8",
    )
    settings = load_sampler_settings_csv(filepath, sampler=sampler_name)
    assert settings["baseline_model"] == "spline"
    assert settings["n_spline_knots"] == 7
    assert settings["n_cores"] == 1
    assert settings["ratio_filter"] == "F213"
    assert settings["ratio_data_csv"] == "ratio.csv"
    assert settings["aux_quiescent_flux"] == 12.0
    assert settings["flare_quiescent_flux"] == 34.0
    if sampler_name == "mcmc":
        assert (settings["nwalkers"], settings["nsteps"], settings["nburn"]) == (80, 900, 500)
    else:
        assert (settings["nlive"], settings["maxiter"], settings["dlogz"]) == (80, 900, 0.2)
    print(f"Writing to {filepath}...")
    filepath.write_text("baseline_model,nwalkers,nsteps,nburn,n_cores,ratio_filter\nnone,,,,,\n", encoding="utf-8")
    settings = load_sampler_settings_csv(filepath, sampler=sampler_name)
    assert settings["n_cores"] == 1 and settings["ratio_filter"] == "F087"
    if sampler_name == "mcmc":
        assert (settings["nwalkers"], settings["nsteps"], settings["nburn"]) == (64, 2000, 500)


@pytest.mark.parametrize("sampler_name", ["mcmc", "ns"])
@pytest.mark.parametrize("contents, count", [("baseline_model\n", 0), ("baseline_model\nnone\nspline\n", 2)])
def test_shared_settings_csv_rejects_wrong_row_count(tmp_path, sampler_name, contents, count):
    filepath = tmp_path / "settings.csv"
    print(f"Writing to {filepath}...")
    filepath.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=f"exactly 1 row, got {count}"):
        load_sampler_settings_csv(filepath, sampler=sampler_name)


def test_shared_settings_csv_rejects_unknown_sampler(tmp_path):
    with pytest.raises(ValueError, match="Unknown Roman sampler"):
        load_sampler_settings_csv(tmp_path / "settings.csv", sampler="unknown")


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('kind', ['settings', 'params'])
@pytest.mark.parametrize('verbosity', ['0', '1'])
def test_sampler_csv_writers_share_original_schema(tmp_path, monkeypatch, capsys, sampler_name, dependency, kind, verbosity):
    from copy import deepcopy
    from importlib import import_module
    import pandas as pd
    from ardor.Roman import flare_model

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    settings = {'baseline_model': 'spline', 'n_cores': 2, 'use_ratio_model': True}
    specs = [dict(name='amp', prior_type='uniform', low=0.1, high=2.0),
             dict(name='teff', prior_type='custom', bandwidth=0.2, grid_size=512, custom_kind='kde')]
    original = deepcopy((settings, specs))
    path = tmp_path / f'{kind}.csv'
    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    if kind == 'settings':
        assert sampler._save_sampler_settings_csv is flare_model.save_sampler_settings_csv
        expected = pd.DataFrame([settings]).to_csv(index=False)
        assert sampler.save_settings_csv(path, settings) is None
    else:
        assert sampler._save_sampler_params_csv is flare_model.save_sampler_params_csv
        keys = ('name', 'prior_type', 'low', 'high', 'mean', 'std', 'fixed_value', 'bandwidth', 'grid_size', 'custom_kind')
        expected = pd.DataFrame([{key: spec.get(key, '') for key in keys} for spec in specs]).to_csv(index=False)
        assert sampler.save_params_csv(path, specs) is None
    assert capsys.readouterr().out == (f'Writing to {path}...\n' if verbosity == '1' else '')
    print(f'Reading from {path}...')
    assert path.read_text() == expected
    assert (settings, specs) == original


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('verbosity', ['0', '1'])
def test_sampler_parameter_reader_preserves_prior_types_and_fallbacks(tmp_path, monkeypatch, capsys, sampler_name, dependency, verbosity):
    from importlib import import_module
    from ardor.Roman import flare_model

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    assert sampler._load_sampler_params_csv is flare_model.load_sampler_params_csv
    path = tmp_path / 'params.csv'
    contents = ('name,prior_type,low,high,mean,std,fixed_value,bandwidth,grid_size,custom_kind,prior_kind\n'
                'uniform, Uniform ,1,3,,,,,,,\n'
                'gaussian,Gaussian,,,4,0.5,,,,,\n'
                'explicit,fixed,,,5,,6,,,,\n'
                'mean,fixed,,,5,,,,,,\n'
                'low,fixed,2,,,,,,,,\n'
                'high,fixed,,3,,,,,,,\n'
                'custom,custom,1,8,,,,0.2,512, HIST ,other\n'
                'fallback,custom,,,,,,,,, Samples \n'
                'default,custom,,,,,,,,,\n'
                'plain,none,,,,,,,,,\n')
    print(f'Writing to {path}...')
    path.write_text(contents)
    capsys.readouterr()
    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    result = sampler.load_params_csv(path)
    assert capsys.readouterr().out == (f'Reading from {path}...\n' if verbosity == '1' else '')
    assert result == [
        dict(name='uniform', prior_type='uniform', low=1.0, high=3.0),
        dict(name='gaussian', prior_type='gaussian', mean=4.0, std=0.5),
        dict(name='explicit', prior_type='fixed', fixed_value=6.0),
        dict(name='mean', prior_type='fixed', fixed_value=5.0),
        dict(name='low', prior_type='fixed', fixed_value=2.0),
        dict(name='high', prior_type='fixed', fixed_value=3.0),
        dict(name='custom', prior_type='custom', custom_kind='hist', bandwidth=0.2, grid_size=512, low=1.0, high=8.0),
        dict(name='fallback', prior_type='custom', custom_kind='samples'),
        dict(name='default', prior_type='custom', custom_kind='kde'),
        dict(name='plain', prior_type='none'),
    ]
    print(f'Reading from {path}...')
    assert path.read_text() == contents


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('prior_type,message', [('bogus', 'Unknown prior_type'), ('fixed', 'Fixed prior requires')])
def test_sampler_parameter_reader_preserves_errors(tmp_path, sampler_name, dependency, prior_type, message):
    from importlib import import_module

    pytest.importorskip(dependency)
    path = tmp_path / 'params.csv'
    print(f'Writing to {path}...')
    path.write_text(f'name,prior_type\ntarget,{prior_type}\n')
    with pytest.raises(ValueError, match=message):
        import_module(f'ardor.Roman.{sampler_name}').load_params_csv(path)


@pytest.mark.parametrize('mode', ['absolute', 'relative'])
def test_posterior_ratio_predictions_match_real_model(mode):
    from scipy.interpolate import RegularGridInterpolator
    from ardor.Roman.flare_model import posterior_ratio_predictions, ratio_model_value

    grid = {'interpolator': RegularGridInterpolator(
        ([5000.0, 6000.0], [0.0, 0.2]), [[1.0, 2.0], [3.0, 4.0]],
        bounds_error=False, fill_value=np.nan)}
    samples = np.array([[0.5, 0.1, 0.1, 0.02, 5000.0, 0.1],
                        [0.5, 0.2, 0.2, 0.03, 6000.0, 0.2],
                        [0.5, 0.3, 0.3, 0.04, 7000.0, 0.3]])
    original = samples.copy()
    indices = [1, 2, 0, 1]
    best = samples[0].copy()
    data = {'time': 0.5, 'input_mode': mode}  # [day]
    kwargs = dict(baseline_type='none', n_spline_knots=5,
                  flare_quiescent_flux=10.0 if mode == 'absolute' else None)
    expected = [ratio_model_value(samples[index], data['time'], grid, **kwargs) for index in indices]
    expected_best = ratio_model_value(best, data['time'], grid, **kwargs)
    actual = posterior_ratio_predictions(samples, indices, best, data, grid,
        baseline_type='none', n_spline_knots=5, flare_quiescent_flux=10.0, model=ratio_model_value)
    expected_auxiliary, expected_ratio = np.asarray(expected).T
    np.testing.assert_array_equal(actual[0], expected_auxiliary[np.isfinite(expected_auxiliary)])
    np.testing.assert_array_equal(actual[1], expected_ratio[np.isfinite(expected_ratio)])
    assert actual[2:] == expected_best
    np.testing.assert_array_equal(samples, original)


def test_posterior_model_fluxes_preserve_order_and_lazy_evaluation():
    from unittest.mock import Mock
    from ardor.Roman.flare_model import model_flux, posterior_model_fluxes

    samples = np.array([[0.5, 0.1, 0.1, 0.02], [0.4, 0.2, 0.2, 0.03]])
    original = samples.copy()
    time = np.linspace(0.0, 1.0, 20)  # [day]
    indices = [1, 0, 1]
    model = Mock(wraps=model_flux)
    curves = posterior_model_fluxes(samples, indices, time, baseline_type='none', spline_knots=None,
                                   n_spline_knots=5, use_ratio_model=False, model=model)
    assert model.call_count == 0
    for index, curve in zip(indices, curves):
        np.testing.assert_array_equal(curve, model_flux(samples[index], time))
    assert model.call_count == len(indices)
    np.testing.assert_array_equal(samples, original)


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('weights', [None, np.array([0.2, 0.3, 0.5])])
def test_sampler_corner_plots_share_renderer(sampler_name, dependency, weights, monkeypatch, tmp_path, capsys):
    from importlib import import_module
    from types import ModuleType
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    import sys
    from ardor.Roman import flare_model

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    assert sampler._make_corner_plot is flare_model.make_corner_plot
    shared = Mock(wraps=flare_model.make_corner_plot)
    monkeypatch.setattr(sampler, '_make_corner_plot', shared)
    figure = Mock()
    corner = ModuleType('corner')
    corner.corner = Mock(return_value=figure)
    monkeypatch.setitem(sys.modules, 'corner', corner)
    closed = Mock()
    monkeypatch.setattr(plt, 'close', closed)
    samples = np.array([[1., 2.], [3., 4.], [5., 6.]])
    original = samples.copy()
    path = tmp_path / 'corner.png'
    names, truths = ['first', 'second'], [2., 3.]
    if sampler_name == 'ns':
        result = sampler.make_corner_plot(samples, weights, names, truths=truths, output_path=path)
    else:
        result = sampler.make_corner_plot(samples, names, truths=truths, output_path=path)
    assert result is None
    options = dict(labels=names, truths=truths, quantiles=[0.16, 0.50, 0.84],
                   show_titles=True, title_fmt='.3f', smooth=1.0)
    if sampler_name == 'ns':
        options['weights'] = weights
    corner.corner.assert_called_once()
    np.testing.assert_array_equal(corner.corner.call_args.args[0], samples)
    assert corner.corner.call_args.kwargs.keys() == options.keys()
    for key, value in options.items():
        np.testing.assert_equal(corner.corner.call_args.kwargs[key], value)
    figure.savefig.assert_called_once_with(path, dpi=180, bbox_inches='tight')
    closed.assert_called_once_with(figure)
    assert capsys.readouterr().out.splitlines() == [f'Writing to {path}...', f'Corner plot saved to: {path}']
    np.testing.assert_array_equal(samples, original)


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
def test_sampler_corner_plots_match_original_rendering(sampler_name, dependency, monkeypatch, tmp_path):
    from importlib import import_module
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    pytest.importorskip(dependency)
    corner = pytest.importorskip('corner')
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    samples = np.random.default_rng(42).normal(size=(120, 2))
    weights = np.linspace(1., 2., len(samples))
    options = dict(labels=['first', 'second'], truths=[0., 0.], quantiles=[0.16, 0.50, 0.84],
                   show_titles=True, title_fmt='.3f', smooth=1.0)
    if sampler_name == 'ns':
        options['weights'] = weights
    figure = corner.corner(samples, **options)
    canvas = FigureCanvasAgg(figure)
    canvas.draw()
    expected = np.asarray(canvas.buffer_rgba()).copy()
    plt.close(figure)
    rendered = []
    def capture(figure, path, **kwargs):
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        rendered.append(np.asarray(canvas.buffer_rgba()).copy())
    monkeypatch.setattr(plt.Figure, 'savefig', capture)
    args = (samples, weights, options['labels']) if sampler_name == 'ns' else (samples, options['labels'])
    sampler.make_corner_plot(*args, truths=options['truths'], output_path=tmp_path / 'corner.png')
    assert len(rendered) == 1
    np.testing.assert_array_equal(rendered[0], expected)


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
def test_sampler_corner_plots_keep_optional_dependency_error(sampler_name, dependency, monkeypatch, capsys):
    import builtins
    from importlib import import_module

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    original_import = builtins.__import__
    def import_without_corner(name, *args, **kwargs):
        if name == 'corner':
            raise ImportError('corner unavailable')
        return original_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, '__import__', import_without_corner)
    args = (np.ones((2, 1)), np.ones(2), ['parameter']) if sampler_name == 'ns' else (np.ones((2, 1)), ['parameter'])
    assert sampler.make_corner_plot(*args) is None
    assert capsys.readouterr().out == '\nCorner plot not created: install plotting deps with `pip install corner matplotlib`.\n'


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_mcmc_summary_reuses_quantile_triplet(dtype, monkeypatch, capsys):
    from importlib import import_module
    from unittest.mock import Mock
    from tdpy.statistics import quantile_triplet

    pytest.importorskip('emcee')
    sampler = import_module('ardor.Roman.mcmc')
    samples = np.array([[0.1, 2.], [0.3, 5.], [0.8, 1.]], dtype=dtype)
    original = samples.copy()
    assert sampler.quantile_triplet is quantile_triplet
    monkeypatch.setattr(sampler, 'quantile_triplet',
                        lambda values, *, axis: np.quantile(values, [0.16, 0.50, 0.84], axis=axis))
    sampler.summarize_posterior(samples, ['first', 'second'])
    expected = capsys.readouterr().out
    shared = Mock(wraps=quantile_triplet)
    monkeypatch.setattr(sampler, 'quantile_triplet', shared)
    sampler.summarize_posterior(samples, ['first', 'second'])
    assert capsys.readouterr().out == expected
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], samples)
    assert shared.call_args.kwargs == {'axis': 0}
    np.testing.assert_array_equal(samples, original)


@pytest.mark.parametrize('mode,quiescent', [('absolute', 10.), ('absolute', None), ('relative', 10.)])
@pytest.mark.parametrize('flare_value', [0., -2., 2., np.nan, np.inf])
@pytest.mark.parametrize('observed,error', [(0.4, 0.1), (np.nan, 0.1), (0.4, np.inf)])
def test_observed_implied_ratio_preserves_original_calculation(mode, quiescent, flare_value, observed, error):
    from unittest.mock import Mock
    from ardor.Roman.flare_model import observed_implied_ratio

    data = {'time': 0.5, 'value': observed, 'err': error, 'input_mode': mode}
    parameters = (0.4, 0.1, 0.2)
    model = Mock(return_value=np.array([flare_value]))
    value = float(flare_value)
    if mode == 'absolute' and quiescent is not None:
        value *= float(quiescent)
    expected = None
    if np.isfinite(value) and abs(value) > 0.0:
        ratio = observed / value
        uncertainty = error / abs(value)
        if np.isfinite(ratio) and np.isfinite(uncertainty):
            expected = (ratio, uncertainty)
    assert observed_implied_ratio(data, parameters, quiescent, model=model) == expected
    model.assert_called_once()
    np.testing.assert_array_equal(model.call_args.args[0], [data['time']])
    assert model.call_args.args[1:] == parameters


@pytest.mark.parametrize('with_data', [False, True])
@pytest.mark.parametrize('with_grid', [False, True])
def test_data_model_axes_preserve_layout(with_data, with_grid):
    from unittest.mock import Mock
    from ardor.Roman.flare_model import create_data_model_axes

    plotting = Mock()
    figure, axis, auxiliary, ratio = object(), object(), object(), object()
    plotting.subplots.return_value = (figure, [axis, auxiliary, ratio] if with_data and with_grid else axis)
    actual = create_data_model_axes(plotting, {} if with_data else None, object() if with_grid else None)
    if with_data and with_grid:
        assert actual == (figure, axis, auxiliary, ratio)
        plotting.subplots.assert_called_once_with(1, 3, figsize=(12.6, 5.0),
                                                  gridspec_kw={'width_ratios': [3.3, 1.7, 1.4]})
    else:
        assert actual == (figure, axis, None, None)
        plotting.subplots.assert_called_once_with(figsize=(7.5, 5.0))


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('with_data', [False, True])
def test_single_panel_sampler_layout_matches_original(sampler_name, dependency, with_data, monkeypatch, tmp_path):
    from importlib import import_module
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Roman import flare_model

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    samples = np.array([[0.4, 0.1, 0.1, 0.02], [0.5, 0.2, 0.2, 0.03], [0.6, 0.3, 0.3, 0.04]])
    time, flux, error = np.linspace(0., 1., 20), np.ones(20), np.full(20, 0.01)
    monkeypatch.setattr(sampler, 'model_flux', lambda theta, values, **kwargs: np.ones_like(values))
    rendered = []
    def capture(figure, path, **kwargs):
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        rendered.append(np.asarray(canvas.buffer_rgba()).copy())
    monkeypatch.setattr(plt.Figure, 'savefig', capture)
    assert sampler.create_data_model_axes is flare_model.create_data_model_axes
    def original_axes(plotting, data, grid):
        figure, axis = plotting.subplots(figsize=(7.5, 5.0))
        return figure, axis, None, None
    monkeypatch.setattr(sampler, 'create_data_model_axes', original_axes)
    args = [time, flux, error, samples]
    if sampler_name == 'ns':
        args.append(np.array([0.2, 0.3, 0.5]))
    data = {'time': 0.5} if with_data else None
    kwargs = dict(output_path=tmp_path / 'plot.png', n_draws=3, seed=3, ratio_data=data, ratio_grid=None)
    sampler.make_data_model_plot(*args, **kwargs)
    shared = Mock(wraps=flare_model.create_data_model_axes)
    monkeypatch.setattr(sampler, 'create_data_model_axes', shared)
    sampler.make_data_model_plot(*args, **kwargs)
    shared.assert_called_once_with(plt, data, None)
    assert len(rendered) == 2
    np.testing.assert_array_equal(rendered[0], rendered[1])


@pytest.mark.parametrize('mode', ['absolute', 'relative'])
@pytest.mark.parametrize('best_value', [0.2, np.nan, np.inf])
def test_plot_auxiliary_observation_preserves_values_and_labels(mode, best_value):
    from unittest.mock import Mock, call
    from ardor.Roman.flare_model import plot_auxiliary_observation

    axis = Mock()
    data = {'value': 0.4, 'err': 0.1, 'input_mode': mode}
    plot_auxiliary_observation(axis, data, best_value)
    axis.axvspan.assert_called_once_with(data['value'] - data['err'], data['value'] + data['err'],
                                       color='tab:red', alpha=0.15)
    expected_lines = [call(data['value'], color='tab:red', lw=2.0, label='Observed point')]
    if np.isfinite(best_value):
        expected_lines.append(call(best_value, color='black', lw=1.8, ls='-.', label='Best-fit prediction'))
    assert axis.axvline.call_args_list == expected_lines
    axis.set_ylim.assert_called_once_with(-0.2, 0.2)
    axis.set_yticks.assert_called_once_with([])
    axis.set_xlabel.assert_called_once_with('Auxiliary Flux (absolute)' if mode == 'absolute' else 'Auxiliary Value')
    axis.set_title.assert_called_once_with('Auxiliary Posterior')
    axis.legend.assert_called_once_with(loc='best', fontsize=8)


@pytest.mark.parametrize('best_value', [0.2, np.nan, np.inf])
@pytest.mark.parametrize('implied', [None, (0.4, 0.1)])
def test_plot_ratio_observation_preserves_values_and_labels(best_value, implied):
    from unittest.mock import Mock, call
    from ardor.Roman.flare_model import plot_ratio_observation

    axis, model = Mock(), Mock()
    ratio_function = Mock(return_value=implied)
    data = {'value': 0.4, 'err': 0.1, 'input_mode': 'relative'}
    parameters = (0.4, 0.1, 0.2)
    plot_ratio_observation(axis, data, best_value, parameters, 10., model=model, implied_ratio=ratio_function)
    ratio_function.assert_called_once_with(data, parameters, 10., model=model)
    expected_lines = []
    if np.isfinite(best_value):
        expected_lines.append(call(best_value, color='black', lw=1.8, ls='-.', label='Best-fit'))
    if implied is not None:
        axis.axvspan.assert_called_once_with(implied[0] - implied[1], implied[0] + implied[1],
                                           color='tab:red', alpha=0.12)
        expected_lines.append(call(implied[0], color='tab:red', lw=2.0, label='Observed-implied'))
    else:
        axis.axvspan.assert_not_called()
    assert axis.axvline.call_args_list == expected_lines
    axis.set_ylim.assert_called_once_with(-0.2, 0.2)
    axis.set_yticks.assert_called_once_with([])
    axis.set_xlabel.assert_called_once_with('Ratio')
    axis.set_title.assert_called_once_with('Ratio Posterior')
    axis.legend.assert_called_once_with(loc='best', fontsize=8)


@pytest.mark.parametrize('size', [0, 1, 4])
@pytest.mark.parametrize('color,alpha', [('tab:blue', 0.25), ('tab:purple', 0.28)])
def test_posterior_quantile_drawing_preserves_rng_and_empty_behavior(size, color, alpha):
    from unittest.mock import Mock
    from ardor.Roman.flare_model import plot_posterior_quantiles

    values = np.linspace(1., 3., size)
    original = values.copy()
    axis = Mock()
    quantiles = Mock(return_value=(1., 2., 3.))
    rng, reference = np.random.default_rng(42), np.random.default_rng(42)
    plot_posterior_quantiles(axis, values, rng, color=color, alpha=alpha, quantiles=quantiles)
    if size:
        expected = reference.uniform(-0.12, 0.12, size=size)
        axis.scatter.assert_called_once()
        np.testing.assert_array_equal(axis.scatter.call_args.args[0], values)
        np.testing.assert_array_equal(axis.scatter.call_args.args[1], expected)
        assert axis.scatter.call_args.kwargs == {'s': 18, 'color': color, 'alpha': alpha,
                                                'edgecolors': 'none', 'label': 'Posterior samples'}
        quantiles.assert_called_once()
        axis.axvspan.assert_called_once_with(1., 3., color=color, alpha=0.10)
        axis.axvline.assert_called_once_with(2., color=color, lw=1.5, ls='--', label='Sample median')
    else:
        quantiles.assert_not_called()
        axis.scatter.assert_not_called()
        axis.axvspan.assert_not_called()
        axis.axvline.assert_not_called()
    assert rng.random() == reference.random()
    np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize('sampler_name,dependency', [('mcmc', 'emcee'), ('ns', 'dynesty')])
@pytest.mark.parametrize('mode', ['absolute', 'relative'])
def test_sampler_plots_share_auxiliary_predictions_without_changing_output(
        tmp_path, monkeypatch, sampler_name, dependency, mode):
    from importlib import import_module
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Roman import flare_model

    pytest.importorskip(dependency)
    sampler = import_module(f'ardor.Roman.{sampler_name}')
    samples = np.array([[0.4, 0.1, 0.1, 0.02, 5000.0, 0.1],
                        [0.5, 0.2, 0.2, 0.03, 6000.0, 0.2],
                        [0.6, 0.3, 0.3, 0.04, 7000.0, 0.3]])
    time = np.linspace(0.0, 1.0, 20)  # [day]
    flux = np.ones(time.size)
    error = np.full(time.size, 0.01)
    ratio_data = {'time': 0.5, 'value': 0.4, 'err': 0.1, 'input_mode': mode}
    ratio_grid = object()
    monkeypatch.setattr(sampler, 'model_flux', lambda theta, values, **kwargs: np.ones_like(values))

    def ratio_model(theta, ratio_time, grid, **kwargs):
        assert ratio_time == ratio_data['time'] and grid is ratio_grid
        assert kwargs['flare_quiescent_flux'] == (10.0 if mode == 'absolute' else None)
        return (np.nan if theta[4] == 6000 else theta[2], np.inf if theta[4] == 7000 else theta[5])

    monkeypatch.setattr(sampler, 'ratio_model_value', ratio_model)
    rendered = []
    def capture(figure, path, **kwargs):
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        rendered.append(np.asarray(canvas.buffer_rgba()).copy())
    monkeypatch.setattr(plt.Figure, 'savefig', capture)

    def original_predictions(samples, indices, best, data, grid, *, baseline_type,
                             n_spline_knots, flare_quiescent_flux, model):
        kwargs = dict(baseline_type=baseline_type, n_spline_knots=n_spline_knots,
                      flare_quiescent_flux=flare_quiescent_flux if data.get('input_mode') == 'absolute' else None)
        values, ratios = [], []
        for index in indices:
            value, ratio = model(samples[index], data['time'], grid, **kwargs)
            values.append(value)
            ratios.append(ratio)
        values = np.asarray(values, dtype=float)
        ratios = np.asarray(ratios, dtype=float)
        best_value, best_ratio = model(best, data['time'], grid, **kwargs)
        return values[np.isfinite(values)], ratios[np.isfinite(ratios)], best_value, best_ratio

    args = [time, flux, error, samples]
    if sampler_name == 'ns':
        args.append(np.array([0.2, 0.3, 0.5]))
        monkeypatch.setattr(sampler, 'normalize_by_sum', lambda values: values / np.sum(values))
    kwargs = dict(output_path=tmp_path / 'plot.png', n_draws=3, seed=3,
                  ratio_data=ratio_data, ratio_grid=ratio_grid, flare_quiescent_flux=10.0)
    def original_curves(samples, indices, time, *, baseline_type, spline_knots,
                        n_spline_knots, use_ratio_model, model):
        for index in indices:
            yield model(samples[index], time, baseline_type=baseline_type, spline_knots=spline_knots,
                        n_spline_knots=n_spline_knots, use_ratio_model=use_ratio_model)

    monkeypatch.setattr(sampler, 'posterior_ratio_predictions', original_predictions)
    monkeypatch.setattr(sampler, 'posterior_model_fluxes', original_curves)
    assert sampler.create_data_model_axes is flare_model.create_data_model_axes
    def original_axes(plotting, data, grid):
        figure, axes = plotting.subplots(1, 3, figsize=(12.6, 5.0), gridspec_kw={'width_ratios': [3.3, 1.7, 1.4]})
        return figure, axes[0], axes[1], axes[2]
    monkeypatch.setattr(sampler, 'create_data_model_axes', original_axes)
    assert sampler.plot_auxiliary_observation is flare_model.plot_auxiliary_observation
    def original_auxiliary(axis, data, best_value):
        axis.axvspan(data['value'] - data['err'], data['value'] + data['err'], color='tab:red', alpha=0.15)
        axis.axvline(data['value'], color='tab:red', lw=2.0, label='Observed point')
        if np.isfinite(best_value):
            axis.axvline(best_value, color='black', lw=1.8, ls='-.', label='Best-fit prediction')
        axis.set_ylim(-0.2, 0.2)
        axis.set_yticks([])
        axis.set_xlabel('Auxiliary Flux (absolute)' if data.get('input_mode') == 'absolute' else 'Auxiliary Value')
        axis.set_title('Auxiliary Posterior')
        axis.legend(loc='best', fontsize=8)
    monkeypatch.setattr(sampler, 'plot_auxiliary_observation', original_auxiliary)
    assert sampler.plot_ratio_observation is flare_model.plot_ratio_observation
    def original_ratio(axis, data, best_value, parameters, quiescent, *, model, implied_ratio):
        if np.isfinite(best_value):
            axis.axvline(best_value, color='black', lw=1.8, ls='-.', label='Best-fit')
        result = implied_ratio(data, parameters, quiescent, model=model)
        if result is not None:
            ratio, error = result
            axis.axvspan(ratio - error, ratio + error, color='tab:red', alpha=0.12)
            axis.axvline(ratio, color='tab:red', lw=2.0, label='Observed-implied')
        axis.set_ylim(-0.2, 0.2)
        axis.set_yticks([])
        axis.set_xlabel('Ratio')
        axis.set_title('Ratio Posterior')
        axis.legend(loc='best', fontsize=8)
    monkeypatch.setattr(sampler, 'plot_ratio_observation', original_ratio)
    assert sampler.plot_posterior_quantiles is flare_model.plot_posterior_quantiles
    def original_scatter(axis, values, rng, *, color, alpha, quantiles):
        jitter = rng.uniform(-0.12, 0.12, size=values.size) if values.size > 0 else np.array([])
        if values.size > 0:
            axis.scatter(values, jitter, s=18, color=color, alpha=alpha, edgecolors='none', label='Posterior samples')
            lower, median, upper = quantiles(values)
            axis.axvspan(lower, upper, color=color, alpha=0.10)
            axis.axvline(median, color=color, lw=1.5, ls='--', label='Sample median')
    monkeypatch.setattr(sampler, 'plot_posterior_quantiles', original_scatter)
    assert sampler.observed_implied_ratio is flare_model.observed_implied_ratio
    def original_implied(data, parameters, quiescent, *, model):
        value = float(model(np.array([data['time']]), *parameters)[0])
        if data.get('input_mode') == 'absolute' and quiescent is not None:
            value *= float(quiescent)
        if np.isfinite(value) and abs(value) > 0.0:
            ratio, uncertainty = data['value'] / value, data['err'] / abs(value)
            if np.isfinite(ratio) and np.isfinite(uncertainty):
                return ratio, uncertainty
        return None
    monkeypatch.setattr(sampler, 'observed_implied_ratio', original_implied)
    if sampler_name == 'mcmc':
        from tdpy.statistics import quantile_triplet
        assert sampler.quantile_triplet is quantile_triplet
        monkeypatch.setattr(sampler, 'quantile_triplet',
                            lambda values: np.quantile(values, [0.16, 0.50, 0.84]))
    sampler.make_data_model_plot(*args, **kwargs)
    shared = Mock(wraps=flare_model.posterior_ratio_predictions)
    shared_curves = Mock(wraps=flare_model.posterior_model_fluxes)
    monkeypatch.setattr(sampler, 'posterior_ratio_predictions', shared)
    monkeypatch.setattr(sampler, 'posterior_model_fluxes', shared_curves)
    layout = Mock(wraps=flare_model.create_data_model_axes)
    monkeypatch.setattr(sampler, 'create_data_model_axes', layout)
    auxiliary = Mock(wraps=flare_model.plot_auxiliary_observation)
    monkeypatch.setattr(sampler, 'plot_auxiliary_observation', auxiliary)
    ratio_panel = Mock(wraps=flare_model.plot_ratio_observation)
    monkeypatch.setattr(sampler, 'plot_ratio_observation', ratio_panel)
    scatter = Mock(wraps=flare_model.plot_posterior_quantiles)
    monkeypatch.setattr(sampler, 'plot_posterior_quantiles', scatter)
    implied = Mock(wraps=flare_model.observed_implied_ratio)
    monkeypatch.setattr(sampler, 'observed_implied_ratio', implied)
    if sampler_name == 'mcmc':
        quantiles = Mock(wraps=quantile_triplet)
        monkeypatch.setattr(sampler, 'quantile_triplet', quantiles)
    if sampler_name == 'ns':
        from tdpy.statistics import normalize_by_sum
        normalization = Mock(wraps=normalize_by_sum)
        monkeypatch.setattr(sampler, 'normalize_by_sum', normalization)
    sampler.make_data_model_plot(*args, **kwargs)

    shared.assert_called_once()
    shared_curves.assert_called_once()
    layout.assert_called_once_with(plt, ratio_data, ratio_grid)
    auxiliary.assert_called_once()
    ratio_panel.assert_called_once()
    assert scatter.call_count == 2
    implied.assert_called_once()
    if sampler_name == 'mcmc':
        assert quantiles.call_count == 2
    if sampler_name == 'ns':
        normalization.assert_called_once_with(args[4])
        expected_indices = np.random.default_rng(3).choice(3, size=3, replace=True, p=args[4] / np.sum(args[4]))
        np.testing.assert_array_equal(shared_curves.call_args.args[1], expected_indices)
    assert len(rendered) == 2
    np.testing.assert_array_equal(rendered[0], rendered[1])


@pytest.mark.parametrize("auxiliary_error", [None, 0.2, -0.2])
def test_roman_likelihood_preserves_variance_and_auxiliary_normalization(monkeypatch, auxiliary_error):
    from unittest.mock import Mock
    from ardor.Roman import flare_model

    time = np.array([0.0, 0.1])  # [day]
    observed = np.array([1.0, 2.0])
    model = np.array([0.9, 1.8])
    uncertainty = np.array([0.1, 0.4])
    theta = np.array([0.0, 0.2, 0.3, 0.05])
    monkeypatch.setattr(flare_model, "model_flux", Mock(return_value=model))
    auxiliary = Mock(return_value=(2.0, 3.0))
    monkeypatch.setattr(flare_model, "ratio_model_value", auxiliary)
    variance = uncertainty**2 + theta[3]**2
    expected = -0.5 * np.sum((observed - model)**2 / variance + np.log(2.0 * np.pi * variance))
    ratio_data = None
    ratio_grid = None
    if auxiliary_error is not None:
        ratio_data = {"time": 0.1, "value": 3.0, "err": auxiliary_error}
        ratio_grid = {}
        expected -= 0.5 * (1.0 / auxiliary_error**2 + np.log(2.0 * np.pi * auxiliary_error**2))
    actual = log_likelihood(theta, time, observed, uncertainty, ratio_data=ratio_data, ratio_grid=ratio_grid)
    assert actual == pytest.approx(expected, rel=1e-14)
    if auxiliary_error is None:
        auxiliary.assert_not_called()
    else:
        auxiliary.assert_called_once()
        auxiliary.return_value = (np.nan, 3.0)
        assert log_likelihood(theta, time, observed, uncertainty, ratio_data=ratio_data, ratio_grid=ratio_grid) == -np.inf


def test_shared_flare_csv_loader(tmp_path, capsys, monkeypatch):
    filepath = tmp_path / "flare.csv"
    filepath.write_text("flux,yerr,time,extra\n1.0,0.01,0.0,a\n1.2,0.02,0.5,b\n", encoding="utf-8")
    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    time, flux, uncertainty = load_flare_data_csv(filepath)
    np.testing.assert_array_equal(time, [0.0, 0.5])
    np.testing.assert_array_equal(flux, [1.0, 1.2])
    np.testing.assert_array_equal(uncertainty, [0.01, 0.02])
    assert capsys.readouterr().out == ""
    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    load_flare_data_csv(filepath)
    assert capsys.readouterr().out == f"Reading from {filepath}...\n"


@pytest.mark.parametrize("contents, message", [
    ("time,flux\n0,1\n1,1\n", "missing required columns: yerr"),
    ("time,flux,yerr\n0,1,0.01\n", "at least 2 rows"),
])
def test_shared_flare_csv_loader_rejects_invalid_input(tmp_path, contents, message):
    filepath = tmp_path / "flare.csv"
    filepath.write_text(contents, encoding="utf-8")
    with pytest.raises(ValueError, match=message):
        load_flare_data_csv(filepath)


@pytest.mark.parametrize("sampler_name, dependency", [("mcmc", "emcee"), ("ns", "dynesty")])
def test_roman_samplers_reuse_upstream_kde_and_shared_csv(sampler_name, dependency):
    from importlib import import_module
    from ardor.Flares.aflare import aflare1
    from tdpy.numerics import build_kde_prior_from_samples

    pytest.importorskip(dependency)
    sampler = import_module(f"ardor.Roman.{sampler_name}")
    assert sampler.aflare1 is aflare1
    assert sampler.load_flare_data_csv is load_flare_data_csv
    samples = np.array([-0.5, -0.1, 0.2, 1.0, np.nan])
    normalization = "trapezoid" if sampler_name == "mcmc" else "rectangle"
    expected = build_kde_prior_from_samples(
        samples, low=-1.0, high=2.0, grid_size=256, normalization=normalization,
    )
    if sampler_name == "mcmc":
        expected.pop("n_samples")
    else:
        expected["x_grid"] = expected.pop("cdf_x_grid")
        expected.pop("pdf_grid")
    actual = sampler.build_kde_prior_from_samples(samples, low=-1.0, high=2.0, grid_size=256)
    assert actual.keys() == expected.keys()
    for key in actual:
        if isinstance(expected[key], np.ndarray):
            np.testing.assert_array_equal(actual[key], expected[key])
        else:
            assert actual[key] == expected[key]

    specs = [{"name": "ampl", "prior_type": "custom", "low": -1.0, "high": 2.0}]
    prepared = sampler.prepare_param_specs(specs, custom_prior_samples={"ampl": samples})
    assert "x_grid" in prepared[0]
    assert "x_grid" not in specs[0]


@pytest.mark.parametrize("sampler_name, dependency", [("mcmc", "emcee"), ("ns", "dynesty")])
def test_roman_prior_overrides_preserve_sampler_specific_metadata(sampler_name, dependency):
    from importlib import import_module

    pytest.importorskip(dependency)
    sampler = import_module(f"ardor.Roman.{sampler_name}")
    specs = [{"name": "tpeak", "prior_type": "uniform", "low": 0.0, "high": 1.0},
             {"name": "ampl", "prior_type": " CUSTOM ", "prior_kind": "KDE",
              "low": -1.0, "high": 2.0, "bandwidth": 0.2, "grid_size": 512}]
    original = [dict(spec) for spec in specs]
    samples = np.array([-0.5, 0.0, 0.5, 1.0, np.nan])
    overrides = {"samples": samples, "low": -0.8, "high": 1.5, "bandwidth": 0.4, "grid_size": 256}
    prepared = sampler.prepare_param_specs(specs, custom_prior_samples={"ampl": overrides})
    expected = sampler.build_kde_prior_from_samples(samples, low=-0.8, high=1.5, bandwidth=0.4, grid_size=256)
    fields = {"bandwidth", "grid_size", "low", "high", "x_grid", "cdf_grid"}
    if sampler_name == "mcmc":
        fields.update({"pdf_grid", "cdf_x_grid"})
    assert prepared[1].keys() == specs[1].keys() | fields | {"custom_kind"}
    for name in fields:
        np.testing.assert_array_equal(prepared[1][name], expected[name])
    assert specs == original
    assert prepared[0] == specs[0] and prepared[0] is not specs[0]
    assert np.isnan(samples[-1])
    pipeline_name = "mcmc_pipeline" if sampler_name == "mcmc" else "nested_sampling_pipeline"
    with pytest.raises(ValueError, match=pipeline_name):
        sampler.prepare_custom_prior_spec({"name": "missing"})


def test_roman_posterior_summaries_use_shared_weighted_statistics(capsys):
    from importlib import import_module
    from tdpy.numerics import weighted_median, weighted_quantile

    pytest.importorskip("dynesty")
    sampler = import_module("ardor.Roman.ns")
    assert sampler._weighted_quantile is weighted_quantile
    assert sampler.weighted_quantile is weighted_quantile
    assert sampler._weighted_median is weighted_median
    samples = np.array([[10.0, 1.0], [0.0, 4.0], [20.0, 2.0], [30.0, 8.0]])
    weights = np.array([1.0, 4.0, 2.0, 3.0])
    np.testing.assert_allclose(sampler.weighted_median_params(samples, weights), [10.0, 3.0])
    np.testing.assert_allclose(
        sampler.weighted_quantile(samples[:, 0], [0.16, 0.5, 0.84], sample_weight=weights),
        [0.0, 10.0, 20.0 + 10.0 * 0.14 / 0.3],
    )
    sampler.summarize_posterior(samples, weights, ["first", "second"])
    output = capsys.readouterr().out
    assert "10.0000" in output and "3.0000" in output


def test_mcmc_gaussian_prior_uses_shared_normal_log_density():
    from importlib import import_module
    from tdpy.numerics import logpdf_gaus

    pytest.importorskip("emcee")
    sampler = import_module("ardor.Roman.mcmc")
    specification = {"name": "fwhm", "prior_type": "gaussian", "mean": 2.0, "std": 0.5}

    assert sampler.log_prior([1.5], [specification]) == pytest.approx(
        logpdf_gaus(1.5, 2.0, 0.5)
    )
    specification["std"] = 0.0
    with pytest.raises(ValueError, match="std must be > 0"):
        sampler.log_prior([1.5], [specification])


def test_roman_posterior_summaries_preserve_weight_validation():
    from importlib import import_module

    pytest.importorskip("dynesty")
    sampler = import_module("ardor.Roman.ns")
    with pytest.raises(ValueError, match="positive sum"):
        sampler.weighted_quantile([1.0, 2.0], [0.5], [0.0, 0.0])
    with pytest.raises(ValueError, match="non-negative"):
        sampler.weighted_median_params(np.array([[1.0], [2.0]]), np.array([1.0, -1.0]))


@pytest.mark.parametrize("sampler_name, dependency", [("mcmc", "emcee"), ("ns", "dynesty")])
@pytest.mark.parametrize("entry_point", ["module", "script"])
def test_roman_sampler_cli_without_import_path_mutation(tmp_path, sampler_name, dependency, entry_point):
    from importlib import import_module
    import subprocess
    import sys

    pytest.importorskip(dependency)
    module_name = f"ardor.Roman.{sampler_name}"
    sampler = import_module(module_name)
    arguments = ["-m", module_name] if entry_point == "module" else [sampler.__file__]
    result = subprocess.run(
        [sys.executable, *arguments, "--help"], cwd=tmp_path,
        capture_output=True, text=True, check=True,
    )
    if sampler_name == "ns":
        assert "usage:" in result.stdout
        assert "--help" in result.stdout
    else:
        assert result.stdout == ""


@pytest.mark.parametrize("sampler_name, dependency", [("mcmc", "emcee"), ("ns", "dynesty")])
def test_roman_sampler_argument_parser(tmp_path, sampler_name, dependency):
    import subprocess
    import sys

    pytest.importorskip(dependency)
    result = subprocess.run(
        [sys.executable, "-c", f"from ardor.Roman.{sampler_name} import parse_args; parse_args()", "--help"],
        cwd=tmp_path, capture_output=True, text=True, check=True,
    )
    assert "usage:" in result.stdout
    assert "--help" in result.stdout


def test_baseline_models_and_parameter_split():
    time = np.linspace(-1.0, 1.0, 11)
    np.testing.assert_array_equal(baseline_model(time), np.zeros_like(time))
    np.testing.assert_allclose(
        baseline_model(time, "sine", [0.1, 0.02, 1.0, 0.0]),
        0.1 + 0.02 * np.sin(2.0 * np.pi * time),
    )
    assert np.isfinite(baseline_model(time, "spline", [0.0, 0.1, 0.0])).all()

    parts = split_theta(
        [0.0, 0.1, 0.2, 0.01, 0.3, 0.02, 1.0, 0.0, 5000.0, 0.1],
        "sine",
        use_ratio_model=True,
    )
    np.testing.assert_array_equal(parts["baseline_params"], [0.3, 0.02, 1.0, 0.0])
    assert parts["teff"] == 5000.0
    assert parts["ebv"] == 0.1


def test_shared_flare_model_and_likelihood_reject_invalid_scatter():
    time = np.linspace(-0.05, 0.05, 51)
    theta = np.array([0.0, 0.02, 0.1, 0.003])
    model = model_flux(theta, time)

    assert model.shape == time.shape
    assert np.isfinite(model).all()
    assert np.isfinite(log_likelihood(theta, time, model, np.full(time.size, 0.005)))
    assert log_likelihood(theta * np.array([1.0, 1.0, 1.0, 0.0]), time, model, np.full(time.size, 0.005)) == -np.inf


def test_ratio_grid_loader_accepts_legacy_and_matrix_csv(tmp_path):
    legacy_path = tmp_path / "legacy.csv"
    legacy_path.write_text(
        "Teff_K,EBV_0.0,EBV_0.1\n5000,1.0,2.0\n6000,3.0,4.0\n",
        encoding="utf-8",
    )
    matrix_path = tmp_path / "matrix.csv"
    matrix_path.write_text(
        ",0.0,0.1\n5000,1.0,2.0\n6000,3.0,4.0\n",
        encoding="utf-8",
    )

    legacy = load_ratio_grid(legacy_path)
    matrix = load_ratio_grid(matrix_path)

    np.testing.assert_array_equal(legacy["ratio_values"], matrix["ratio_values"])
    assert legacy["interpolator"]((5500.0, 0.05)) == 2.5
    assert matrix["interpolator"]((5500.0, 0.05)) == 2.5
    assert infer_ratio_grid_bounds(legacy) == {
        "teff_min": 5000.0, "teff_max": 6000.0, "ebv_min": 0.0, "ebv_max": 0.1
    }


def test_ratio_grid_filter_resolution():
    assert normalize_ratio_filter(None) == "F087"
    assert normalize_ratio_filter(" f213 ") == "F213"
    assert resolve_ratio_grid_path("F087", "custom.csv").as_posix() == "custom.csv"


def test_shared_ratio_sampler_helpers(tmp_path):
    relative_path = tmp_path / "relative.csv"
    relative_path.write_text("time,value,err\n0.5,0.2,0.03\n", encoding="utf-8")
    relative = load_ratio_data_csv(relative_path)
    assert relative == {"time": 0.5, "value": 0.2, "err": 0.03, "input_mode": "relative"}

    absolute_path = tmp_path / "absolute.csv"
    absolute_path.write_text("time,flux_abs,err_abs\n0.5,1.2,0.03\n", encoding="utf-8")
    absolute = load_ratio_data_csv(absolute_path, aux_quiescent_flux=1.0, flare_quiescent_flux=2.0)
    assert np.isclose(absolute["value"], 0.2)
    assert absolute["input_mode"] == "absolute"

    ratio_grid = {
        "teff_values": np.array([5000.0, 6000.0]),  # [K]
        "ebv_values": np.array([0.0, 0.2]),  # [mag]
    }
    specs = ensure_ratio_param_specs([], ratio_grid)
    assert [spec["name"] for spec in specs] == ["teff", "ebv"]
    partial_specs = [{"name": "Teff", "prior_type": "fixed", "fixed_value": 5500.0}]
    completed_specs = ensure_ratio_param_specs(partial_specs, ratio_grid)
    assert [spec["name"].lower() for spec in completed_specs] == ["teff", "ebv"]
    assert len(partial_specs) == 1
    assert parameter_names("spline", 2, use_ratio_model=True) == [
        "tpeak", "fwhm", "ampl", "sigma", "spline_c0", "spline_c1", "teff", "ebv"
    ]
    truths = truth_vector_from_names(["spline_c1", "ebv"], {"spline_coeffs": [0.1, 0.2]})
    assert truths[0] == 0.2
    assert np.isnan(truths[1])