import ast
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest

from ardor.Utils.Utils import normalize_flux_and_error, transfer_columns_between_files


@pytest.mark.parametrize('model_count', [1, 2, 1.5, True, 0, -1, np.nan])
@pytest.mark.parametrize('model_fails', [False, True])
def test_tier3_model_count_preserves_dispatch_and_cleanup(model_count, model_fails, tmp_path, monkeypatch):
    from unittest.mock import call
    from ardor.Flares import Flare

    source = tmp_path / 'tier2'
    work = tmp_path / 'work'
    output = tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    for name in ('S3-Flare_10.csv', 'S3-Flare_2.csv'):
        (source / name).touch()
    compare = Mock(side_effect=RuntimeError('test failure') if model_fails else None,
                   return_value=(None, 0., 0))
    clear = Mock()
    query = Mock(return_value=object())
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', compare)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)
    monkeypatch.setattr(Flare, 'Query_Host_Params', query)

    Flare.tier3(str(source), str(work), str(output), 'templates', host_name='Test Host',
                NS_CPUS=3, baseline='custom', N_Flare_to_Model=model_count)

    selected = model_count == 1 or model_count > 1
    expected_names = ('S3-Flare_2.csv', 'S3-Flare_10.csv') if selected else ()
    assert compare.call_args_list == [
        call(str(source / name), [str(work / 'model')], 'templates',
             baseline='custom', NS_CPUS=3, N_models=model_count)
        for name in expected_names
    ]
    assert clear.call_args_list == [call(str(work / 'model'))] * 2
    assert query.call_count == (0 if selected and model_fails else 2)


@pytest.mark.parametrize(('inputs', 'completed', 'expected'), [
    (['S3-Flare_1.csv', 'S3-Flare_2.csv', 'S3-Flare_3.csv'],
     ['S3-Flare_2_ns_corner.png'], ['S3-Flare_1.csv', 'S3-Flare_3.csv']),
    (['S3-Flare_1.csv', 'S3-Flare_2.csv', 'S3-Flare_4.csv'],
     ['S3-Flare_2_ns_corner.png'], ['S3-Flare_1.csv', 'S3-Flare_4.csv']),
    (['S3-Flare_2.csv', 'S4-Flare_2.csv', 'S3_fast-Flare_2.csv'],
     ['S3-Flare_2_ns_corner.png'], ['S3_fast-Flare_2.csv', 'S4-Flare_2.csv']),
    (['S3-Flare_2.csv'], ['S3-Flare_2_ns_corner.png'], []),
    (['S3.csv-Flare_2.csv'], ['S3-Flare_2_ns_corner.png'], []),
    (['S3-Flare_3.csv', 'S3-Flare_1.csv', 'S3-Flare_2.csv'], [],
     ['S3-Flare_1.csv', 'S3-Flare_2.csv', 'S3-Flare_3.csv']),
])
def test_tier3_resumes_each_unfinished_cutout(inputs, completed, expected, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    target = output / 'Test Host'
    target.mkdir(parents=True)
    for name in inputs:
        (source / name).write_bytes(b'input')
    for name in completed:
        (target / name).write_bytes(b'prior result')
    compare = Mock(return_value=(None, 0., 0))
    clear = Mock()
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', compare)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)
    monkeypatch.setattr(Flare, 'Query_Host_Params', Mock(return_value=object()))

    Flare.tier3(str(source), str(work), str(output), 'templates', host_name='Test Host')

    assert [Path(call.args[0]).name for call in compare.call_args_list] == expected
    assert clear.call_count == len(expected)
    assert all((source / name).read_bytes() == b'input' for name in inputs)
    assert all((target / name).read_bytes() == b'prior result' for name in completed)


def test_tier3_retries_failed_cutout_without_reprocessing_success(tmp_path, monkeypatch):
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    for number in (1, 2):
        (source / f'S3-Flare_{number}.csv').write_bytes(b'input')
    parameters = [{'epoch': [0.2], 'fwhm': [0.3, 0.02, 0.04], 'amplitude': [0.5, 0.06, 0.08]}]
    compare = Mock(side_effect=[RuntimeError('first fit failed'), (parameters, 4.5, 0), (parameters, 4.5, 0)])
    catalog, clear = Mock(), Mock()
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', compare)
    monkeypatch.setattr(Flare.allesfitter_priors, 'flare_energy', Mock(return_value=(10., -2., 3.)))
    monkeypatch.setattr(Flare.allesfitter_priors, 'save_params_to_csv', catalog)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)
    monkeypatch.setattr(Flare, 'Query_Host_Params', Mock(return_value=SimpleNamespace(
        Teff=(4000., 100., -100.), Radius=(1., .1, -.1))))

    def copy_output(working_directory, filenames, destination):
        (Path(destination) / 'ns_corner.png').write_bytes(b'corner')

    monkeypatch.setattr(Flare.allesfitter_priors, 'copy_output', copy_output)
    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir=tmp_path, host_name='Test Host')
    saved = output / 'Test Host' / 'S3-Flare_2_ns_corner.png'
    assert saved.read_bytes() == b'corner'
    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir=tmp_path, host_name='Test Host')

    assert [Path(call.args[0]).name for call in compare.call_args_list] == [
        'S3-Flare_1.csv', 'S3-Flare_2.csv', 'S3-Flare_1.csv',
    ]
    assert [call.args[1] for call in catalog.call_args_list] == [2, 1]
    assert saved.read_bytes() == b'corner'
    assert (output / 'Test Host' / 'S3-Flare_1_ns_corner.png').read_bytes() == b'corner'
    assert clear.call_count == 3


def test_tier3_catalog_uses_each_cutout_sector_and_cadence(tmp_path, monkeypatch):
    import csv
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    names = ['S3-Flare_1.csv', 'S4_fast-Flare_2.csv', 'custom-Flare_3.csv']
    for name in names:
        (source / name).write_bytes(b'input')
    parameters = [{'epoch': [0.2], 'epoch_BJD': [2457000.2, -.01, .01],
                   'fwhm': [.3, .02, .04], 'amplitude': [.5, .06, .08]}]
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', Mock(return_value=(parameters, 4.5, 0)))
    monkeypatch.setattr(Flare.allesfitter_priors, 'flare_energy', Mock(return_value=(10., -2., 3.)))
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', Mock())
    monkeypatch.setattr(Flare, 'Query_Host_Params', Mock(return_value=SimpleNamespace(
        Teff=(4000., 100., -100.), Radius=(1., .1, -.1))))

    def copy_output(working_directory, filenames, destination):
        (Path(destination) / 'ns_corner.png').write_bytes(b'corner')

    monkeypatch.setattr(Flare.allesfitter_priors, 'copy_output', copy_output)
    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir=str(tmp_path),
                host_name='Test Host', sector=99, fast=True)

    with (tmp_path / 'Tier_3_Flare_Params.csv').open(newline='') as stream:
        rows = list(csv.DictReader(stream))[1:]
    assert [(row['Sector'], row['Flare_#'], row['Cadence']) for row in rows] == [
        ('3', '1', '2-min'), ('4', '2', '20-sec'), ('99', '3', '20-sec'),
    ]
    assert all((source / name).read_bytes() == b'input' for name in names)


@pytest.mark.parametrize('model_count', [1, 2])
def test_tier3_retains_accepted_fit_outputs(model_count, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    (source / 'S3-Flare_2.csv').touch()
    parameters = [{'epoch': [0.2], 'fwhm': [0.3, 0.02, 0.04], 'amplitude': [0.5, 0.06, 0.08]}]
    compare = Mock(return_value=(parameters, 4.5, 0))
    energy = Mock(return_value=(10., 2., 3.))
    catalog = Mock()
    clear = Mock()

    def copy_output(working_directory, filenames, destination):
        path = Path(destination) / 'ns_corner.png'
        print(f'Writing to {path}...')
        path.write_bytes(b'corner')

    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', compare)
    monkeypatch.setattr(Flare.allesfitter_priors, 'flare_energy', energy)
    monkeypatch.setattr(Flare.allesfitter_priors, 'save_params_to_csv', catalog)
    monkeypatch.setattr(Flare.allesfitter_priors, 'copy_output', copy_output)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)
    monkeypatch.setattr(Flare, 'Query_Host_Params', Mock(return_value=SimpleNamespace(
        Teff=(4000., 100., -100.), Radius=(1., 0.1, -0.1))))

    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir='catalog',
                host_name='Test Host', N_Flare_to_Model=model_count, sector=3)

    compare.assert_called_once()
    energy.assert_called_once()
    np.testing.assert_array_equal(energy.call_args.args[0], [0.2, 0.3, 0.5])
    np.testing.assert_array_equal(energy.call_args.kwargs['param_lower'], [0.02, 0.06])
    np.testing.assert_array_equal(energy.call_args.kwargs['param_upper'], [0.04, 0.08])
    assert catalog.call_args.args == ('Test Host', 2, parameters)
    assert catalog.call_args.kwargs['energy'] == [10., 2., 3.]
    assert catalog.call_args.kwargs['sector'] == 3
    result = output / 'Test Host' / 'S3-Flare_2_ns_corner.png'
    print(f'Reading from {result}...')
    assert result.read_bytes() == b'corner'
    clear.assert_called_once_with(str(work / 'model'))


@pytest.mark.parametrize('toi', [False, True])
@pytest.mark.parametrize('field', ['Teff', 'Radius'])
@pytest.mark.parametrize('invalid', ['zero', 'negative', 'nan', 'infinite', 'upper_nan', 'lower_nan', 'masked'])
def test_tier3_rejects_missing_host_measurements(toi, field, invalid, tmp_path, monkeypatch, capsys):
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    (source / 'S3-Flare_2.csv').touch()
    parameters = [{'epoch': [0.2], 'fwhm': [0.3, 0.02, 0.04], 'amplitude': [0.5, 0.06, 0.08]}]
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', Mock(return_value=(parameters, 4.5, 0)))
    star = SimpleNamespace(Teff=(4000., 100., -100.), Radius=(1., .1, -.1))
    values = list(getattr(star, field))
    position, value = {
        'zero': (0, 0.), 'negative': (0, -1.), 'nan': (0, np.nan),
        'infinite': (0, np.inf), 'upper_nan': (1, np.nan),
        'lower_nan': (2, np.nan), 'masked': (0, np.ma.masked),
    }[invalid]
    values[position] = value
    setattr(star, field, tuple(values))
    query = Mock(return_value=star)
    monkeypatch.setattr(Flare, 'Query_Host_Params_TOI' if toi else 'Query_Host_Params', query)
    energy, catalog, copy_output, clear = Mock(return_value=(10., 2., 3.)), Mock(), Mock(), Mock()
    monkeypatch.setattr(Flare.allesfitter_priors, 'flare_energy', energy)
    monkeypatch.setattr(Flare.allesfitter_priors, 'save_params_to_csv', catalog)
    monkeypatch.setattr(Flare.allesfitter_priors, 'copy_output', copy_output)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)

    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir=tmp_path,
                host_name='1234', TOI_Bool=toi)

    query.assert_called_once()
    energy.assert_not_called()
    catalog.assert_not_called()
    copy_output.assert_not_called()
    clear.assert_called_once_with(str(work / 'model'))
    assert f'Invalid host {field} measurement' in capsys.readouterr().err


def test_tier3_does_not_save_energy_when_host_query_fails(tmp_path, monkeypatch, capsys):
    from ardor.Flares import Flare

    source, work, output = tmp_path / 'tier2', tmp_path / 'work', tmp_path / 'tier3'
    source.mkdir()
    work.mkdir()
    (work / 'model').mkdir()
    (source / 'S3-Flare_2.csv').touch()
    parameters = [{'epoch': [0.2], 'fwhm': [0.3, 0.02, 0.04], 'amplitude': [0.5, 0.06, 0.08]}]
    monkeypatch.setattr(Flare.allesfitter_priors, 'model_compare', Mock(return_value=(parameters, 4.5, 0)))
    monkeypatch.setattr(Flare, 'Query_Host_Params', Mock(side_effect=RuntimeError('host query unavailable')))
    energy, catalog, copy_output, clear = Mock(return_value=(10., 2., 3.)), Mock(), Mock(), Mock()
    monkeypatch.setattr(Flare.allesfitter_priors, 'flare_energy', energy)
    monkeypatch.setattr(Flare.allesfitter_priors, 'save_params_to_csv', catalog)
    monkeypatch.setattr(Flare.allesfitter_priors, 'copy_output', copy_output)
    monkeypatch.setattr(Flare.allesfitter_priors, 'clear_workingdir', clear)

    Flare.tier3(str(source), str(work), str(output), 'templates', catalog_dir=tmp_path,
                host_name='Test Host')

    energy.assert_not_called()
    catalog.assert_not_called()
    copy_output.assert_not_called()
    clear.assert_called_once_with(str(work / 'model'))
    assert 'host query unavailable' in capsys.readouterr().err


@pytest.mark.parametrize('max_iter', [0, 5])
def test_detrend_segment_does_not_hide_polynomial_fit_errors(max_iter, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(4.)
    flux = np.array([1., 1.1, 1.2, 1.3])
    with pytest.raises(ValueError, match='deg'):
        Flare.detrend_segment(time, flux, poly_order=-1, max_iter=max_iter)
    np.testing.assert_array_equal(time, np.arange(4.))
    np.testing.assert_array_equal(flux, [1., 1.1, 1.2, 1.3])

    def failed_fit(*args, **kwargs):
        raise RuntimeError('polynomial fit failed')

    monkeypatch.setattr(Flare.np, 'polyfit', failed_fit)
    with pytest.raises(RuntimeError, match='polynomial fit failed'):
        Flare.detrend_segment(time, flux, max_iter=max_iter)


def test_detrend_segment_preserves_valid_polynomial_result(monkeypatch):
    from ardor.Flares import Flare
    from tdpy.statistics import standardize_by_sample

    time = np.linspace(0., 4., 9)  # [day]
    flux = 1. + .01 * time + .002 * time**2
    error = np.full(time.shape, .01)
    normalized_time = (time - np.mean(time)) / np.std(time)
    expected_trend = np.polyval(np.polyfit(normalized_time, flux, 2), normalized_time)

    assert Flare.standardize_by_sample is standardize_by_sample
    shared = Mock(wraps=standardize_by_sample)
    monkeypatch.setattr(Flare, 'standardize_by_sample', shared)
    result = Flare.detrend_segment(time, flux, error=error, poly_order=2, sigma_clip=100)

    shared.assert_called_once()
    assert shared.call_args.args[0] is shared.call_args.args[1]
    np.testing.assert_array_equal(result['trend'], expected_trend)
    np.testing.assert_array_equal(result['detrended_flux'], flux - expected_trend + np.median(flux))
    np.testing.assert_array_equal(result['error'], error)


@pytest.mark.parametrize('level', [1., 8.])
def test_detrend_segment_retains_constant_baseline(level):
    from ardor.Flares import Flare

    time = np.arange(5.)
    flux = np.full(time.shape, level)
    result = Flare.detrend_segment(time, flux, poly_order=0)

    np.testing.assert_allclose(result['trend'], flux, rtol=1e-14, atol=0.)
    np.testing.assert_allclose(result['detrended_flux'], flux, rtol=1e-14, atol=0.)


def _original_window_mask(data, sigma, window_size, *, absolute=False, masked_statistics=True):
    import copy

    mask_data = np.ma.masked_array(copy.deepcopy(data), mask=np.zeros(len(data)))
    statistics = np.ma if masked_statistics else np
    begin, end, shift = 0, window_size, 0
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


@pytest.mark.parametrize(('window_size', 'absolute', 'masked_statistics'), [(10, False, True), (200, True, False)])
@pytest.mark.parametrize('length', [1, 9, 10, 11, 19, 20, 21, 199, 200, 201, 399, 400, 401, 550])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_window_mask_preserves_original_calculation(window_size, absolute, masked_statistics, length, dtype):
    from ardor.Flares import Flare

    data = np.random.default_rng(length).normal(1, .05, length).astype(dtype)
    data[length // 3] = 2
    data[2 * length // 3] = -.5
    original = data.copy()
    options = dict(absolute=absolute, masked_statistics=masked_statistics)
    expected = _original_window_mask(data, 3, window_size, **options)
    actual = Flare._mask_window_outliers(data, 3, window_size, **options)
    np.testing.assert_array_equal(actual.data, expected.data)
    np.testing.assert_array_equal(actual.mask, expected.mask)
    np.testing.assert_array_equal(data, original)
    assert actual.dtype == expected.dtype


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_flare_catalog_plot_reuses_median_cadence(tmp_path, monkeypatch, dtype):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Plotting import LC_Plotter
    from tdpy.statistics import median_spacing

    catalog = tmp_path / 'flares.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Host_ID': ['target'], 'Epoch_BJD': [2457001.], 'FWHM': [.01],
                  'Amplitude': [.05], 'dlogZ': [10.]}).to_csv(catalog, index=False)
    path = tmp_path / 'target-s_lc.fits'
    print(f'Writing to {path}...')
    path.touch()
    time = np.linspace(.9, 1.1, 101, dtype=dtype)[::-1]
    flux = 1. + .05 * np.exp(-.5 * ((time - 1.) / .01)**2)
    error = np.full(time.size, .001, dtype=dtype)
    originals = [values.copy() for values in (time, flux, error)]
    monkeypatch.setattr(LC_Plotter, 'TESS_data_extract_local',
                        lambda *args, **kwargs: SimpleNamespace(time=time, flux=flux, error=error))
    monkeypatch.setattr(LC_Plotter, 'median_spacing', lambda values: np.median(np.diff(values)))
    expected_figures, _ = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path)
    shared = Mock(wraps=median_spacing)
    monkeypatch.setattr(LC_Plotter, 'median_spacing', shared)
    figures, _ = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path)
    try:
        shared.assert_called_once()
        np.testing.assert_array_equal(shared.call_args.args[0], np.sort(time))
        assert shared.call_args.args[0].dtype == dtype
        assert len(figures) == len(expected_figures)
        for actual, expected in zip(figures, expected_figures):
            actual_canvas, expected_canvas = FigureCanvasAgg(actual), FigureCanvasAgg(expected)
            actual_canvas.draw()
            expected_canvas.draw()
            np.testing.assert_array_equal(np.asarray(actual_canvas.buffer_rgba()), np.asarray(expected_canvas.buffer_rgba()))
        for values, original in zip((time, flux, error), originals):
            np.testing.assert_array_equal(values, original)
    finally:
        for figure in expected_figures + figures:
            plt.close(figure)


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('injection', [False, True])
@pytest.mark.parametrize('old', [False, True])
def test_flare_identification_ends_at_equal_threshold(fast, injection, old):
    from ardor.Flares import Flare

    data = np.zeros(200)
    data[10:13] = [1., 2., 1.]
    data[50:52] = [1., 2.]
    data[70:73] = [1., 2., 1.]
    original = data.copy()
    indices, lengths = Flare.flare_ID(data, 3, fast=fast, injection=injection,
                                      old=old, window_size=200)
    assert indices == [11, 71]
    assert lengths == [3, 3]
    np.testing.assert_array_equal(data, original)


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('old', [False, True])
def test_flare_identification_separates_events_at_equal_threshold(fast, old, monkeypatch):
    from ardor.Flares import Flare

    data = np.zeros(200)
    data[10:13] = [5., 6., 5.]
    data[13] = 3. if old and not fast else 1.
    data[14:17] = [5., 6., 5.]
    baseline = np.ma.array(np.tile([-1., 1.], 100))
    monkeypatch.setattr(Flare, '_mask_window_outliers', lambda *args: baseline)
    assert Flare.flare_ID(data, 3, fast=fast, old=old, window_size=200) == ([11, 15], [3, 3])


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('injection', [False, True])
@pytest.mark.parametrize('old', [False, True])
def test_flare_identification_preserves_close_event_baseline(fast, injection, old):
    from ardor.Flares import Flare

    data = np.random.default_rng(42).normal(1, .02, 250)
    data[48:52] += [.2, .4, .3, .1]
    data[54:58] += [.2, .4, .3, .1]
    data[197:201] += [.3, .5, .3, .1]
    indices = [49, 198] if injection else [49, 55, 198]
    final_length = 4 if old and not fast else 5
    lengths = [4, final_length] if injection else [4, 4, final_length]
    assert Flare.flare_ID(data, 3, fast=fast, injection=injection, old=old, window_size=50) == (indices, lengths)


def test_flare_identification_matches_seeded_mode_baseline():
    import hashlib
    import json
    from ardor.Flares import Flare

    results = []
    for dtype in (np.float32, np.float64):
        for seed in range(8):
            data = np.random.default_rng(seed).normal(1, .02, 180).astype(dtype)
            for start in (12, 17, 48, 53, 95, 139, 174):
                data[start:start+3] += [.2, .4, .1]
            before = data.copy()
            for fast in (False, True):
                for injection in (False, True):
                    for old in (False, True):
                        indices, lengths = Flare.flare_ID(data, 3, fast=fast, injection=injection,
                                                         old=old, window_size=30)
                        results.append(([int(value) for value in indices], [int(value) for value in lengths]))
            np.testing.assert_array_equal(data, before)
    assert len(results) == 128
    assert hashlib.sha256(json.dumps(results, separators=(',', ':')).encode()).hexdigest() == (
        'ec0632c9e5bf8b338496b2d25d7d0a8709302f2c0913447caa969429fd2f1caf')


@pytest.mark.parametrize('fast, old, expected', [(2, False, ([], [])), (False, 2, ([], [])),
                                                (True, 2, ([49], [4]))])
def test_flare_identification_retains_unsupported_mode_behavior(fast, old, expected):
    from ardor.Flares import Flare

    data = np.random.default_rng(42).normal(1, .02, 250)
    data[48:52] += [.2, .4, .3, .1]
    assert Flare.flare_ID(data, 3, fast=fast, old=old, window_size=50) == expected


@pytest.mark.parametrize('fast, expected', [(False, False), (True, True)])
def test_flare_recording_preserves_mode_specific_overlap(fast, expected):
    from ardor.Flares import Flare

    indices, lengths = [5], [4]
    data = np.array([0., 0., 0., 0., 0., 0., 0., 1., 3., 2.])
    recorded = Flare._record_flare(data, 7, 3, indices, lengths, 0, fast=fast)
    assert recorded is expected
    assert indices == ([5, 8] if fast else [5])
    assert lengths == ([4, 3] if fast else [4])


@pytest.mark.parametrize('fast', [False, True])
def test_rejected_close_flare_does_not_extend_next_event(fast, monkeypatch):
    from ardor.Flares import Flare

    data = np.zeros(30)
    for start in (5, 10, 20):
        data[start:start + 3] = [2., 3., 2.]
    baseline = np.ma.array(np.tile([-.1, .1], 15))
    monkeypatch.setattr(Flare, '_mask_window_outliers', lambda *args: baseline)

    assert Flare.flare_ID(data, 3, fast=fast, injection=True, window_size=50) == ([6, 21], [3, 3])


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('injection', [False, True])
@pytest.mark.parametrize('old', [False, True])
def test_flare_identification_reuses_window_mask(fast, injection, old, monkeypatch, capsys):
    from ardor.Flares import Flare

    data = np.random.default_rng(42).normal(1, .02, 250)
    data[48:52] += [0.2, 0.4, 0.3, 0.1]
    data[197:201] += [0.3, 0.5, 0.3, 0.1]
    original = data.copy()
    options = dict(fast=fast, injection=injection, old=old, window_size=50)
    helper = Flare._mask_window_outliers
    monkeypatch.setattr(Flare, '_mask_window_outliers', _original_window_mask)
    expected = Flare.flare_ID(data, 3, **options)
    expected_output = capsys.readouterr().out
    shared = Mock(wraps=helper)
    monkeypatch.setattr(Flare, '_mask_window_outliers', shared)
    actual = Flare.flare_ID(data, 3, **options)
    assert actual == expected
    assert capsys.readouterr().out == expected_output
    shared.assert_called_once_with(data, 3, 50)
    np.testing.assert_array_equal(data, original)


@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('old', [False, True])
def test_flare_identification_handles_final_cadence(fast, old, capsys):
    from ardor.Flares import Flare

    data = np.random.default_rng(42).normal(1, .02, 250)
    data[48:52] += [0.2, 0.4, 0.3, 0.1]
    data[-1] = 2.
    indices, lengths = Flare.flare_ID(data, 3, fast=fast, old=old, window_size=50)
    assert indices == [49]
    assert lengths == [4]
    assert capsys.readouterr().out == ''


@pytest.mark.parametrize('model', [False, True])
def test_moving_average_reuses_window_mask(model, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(421, dtype=float)
    data = np.random.default_rng(7).normal(1, .02, time.size)
    data[199:202] += [0.3, 0.5, 0.2]
    error = np.full(time.size, .01)
    time[3] = np.nan
    original = data.copy()
    periodogram = SimpleNamespace(autopower=lambda **kwargs: (np.array([1.]), np.array([1.])),
                                  false_alarm_probability=lambda power: 1.)
    monkeypatch.setattr(Flare, 'LS', lambda *args: periodogram)
    helper = Flare._mask_window_outliers
    monkeypatch.setattr(Flare, '_mask_window_outliers', _original_window_mask)
    expected = Flare.SMA_detrend(time, data, error, time_scale=5, model=model)
    shared = Mock(wraps=helper)
    monkeypatch.setattr(Flare, '_mask_window_outliers', shared)
    actual = Flare.SMA_detrend(time, data, error, time_scale=5, model=model)
    if model:
        np.testing.assert_array_equal(actual[0], expected[0])
        np.testing.assert_array_equal(actual[1], expected[1])
    else:
        np.testing.assert_array_equal(actual, expected)
    assert shared.call_count == 1
    args, kwargs = shared.call_args
    np.testing.assert_array_equal(args[0], np.delete(data, 3))
    assert args[1:] == (3, 200)
    assert kwargs == dict(absolute=True, masked_statistics=False)
    np.testing.assert_array_equal(data, original)


def test_moving_average_default_returns_same_detrended_flux_as_model_mode():
    from ardor.Flares import Flare

    cadence = 0.01  # [day]
    flux_slope = 0.1  # [day^-1]
    time = np.arange(20, dtype=float) * cadence
    flux = 1.0 + flux_slope * time
    error = np.full(time.size, 0.01)
    originals = [values.copy() for values in (time, flux, error)]

    detrended = Flare.SMA_detrend(time, flux, error, LS_Iterations=0, time_scale=5)
    with_model, trend = Flare.SMA_detrend(time, flux, error, LS_Iterations=0, time_scale=5, model=True)

    np.testing.assert_array_equal(detrended, with_model)
    np.testing.assert_allclose(detrended, flux - np.asarray(trend) + 1.0)
    assert not np.array_equal(detrended, flux)
    for values, original in zip((time, flux, error), originals):
        np.testing.assert_array_equal(values, original)


def test_moving_average_repeats_significant_periodic_fits(monkeypatch):
    from ardor.Flares import Flare

    rng = np.random.default_rng(42)
    time = np.sort(rng.uniform(0., 10., 800))
    flux = (1. + .2 * np.sin(2. * np.pi * 1.1 * time)
            + .1 * np.sin(2. * np.pi * 2.7 * time) + rng.normal(0., .01, time.size))
    error = np.full(time.size, .01)
    original = flux.copy()
    periodogram = Mock(wraps=Flare.LS)
    monkeypatch.setattr(Flare, 'LS', periodogram)

    first = Flare.SMA_detrend(time, flux, error, LS_Iterations=1, time_scale=20)
    assert periodogram.call_count == 2
    periodogram.reset_mock()
    second = Flare.SMA_detrend(time, flux, error, LS_Iterations=2, time_scale=20)
    assert periodogram.call_count == 4
    assert not np.array_equal(first, second)
    np.testing.assert_array_equal(flux, original)


@pytest.mark.parametrize('iterations, probability, expected_calls', [(0, 0., 0), (3, .3, 1), (3, np.nan, 1)])
def test_moving_average_periodic_fit_stops(iterations, probability, expected_calls, monkeypatch):
    from ardor.Flares import Flare

    periodogram = SimpleNamespace(autopower=lambda **kwargs: (np.array([1.]), np.array([.5])),
                                  false_alarm_probability=lambda power: probability)
    constructor = Mock(return_value=periodogram)
    monkeypatch.setattr(Flare, 'LS', constructor)
    time = np.arange(20.)
    flux = np.linspace(1., 1.1, 20)
    Flare.SMA_detrend(time, flux, np.full(20, .01), LS_Iterations=iterations, time_scale=5)
    assert constructor.call_count == expected_calls


def test_moving_average_uses_cumulative_prefix_before_full_window():
    from ardor.Flares import Flare

    cadence = 0.01  # [day]
    time = np.arange(6, dtype=float) * cadence
    flux = np.array([1.0, 1.1, 1.2, 1.3, 1.4, 1.5])
    error = np.full(time.size, 0.01)

    detrended, trend = Flare.SMA_detrend(time, flux, error, LS_Iterations=0, time_scale=4, model=True)

    np.testing.assert_allclose(trend, [1.0, 1.05, 1.1, 1.15, 1.25, 1.35])
    np.testing.assert_allclose(detrended, flux - np.asarray(trend) + 1.0)


def test_moving_average_full_length_window_preserves_constant_flux():
    from ardor.Flares import Flare

    time = np.arange(20, dtype=float) * 0.01  # [day]
    flux = np.ones(time.size)
    error = np.full(time.size, 0.01)

    detrended, trend = Flare.SMA_detrend(time, flux, error, LS_Iterations=0, time_scale=len(flux), model=True)

    np.testing.assert_array_equal(trend, flux)
    np.testing.assert_array_equal(detrended, flux)


@pytest.mark.parametrize('model', [False, True])
@pytest.mark.parametrize('missing', [False, True])
def test_moving_average_rejects_window_longer_than_cleaned_data(model, missing, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(20, dtype=float) * 0.01  # [day]
    flux = np.ones(time.size)
    error = np.full(time.size, 0.01)
    if missing:
        flux[0] = np.nan
    originals = [values.copy() for values in (time, flux, error)]
    periodogram = Mock()
    monkeypatch.setattr(Flare, 'LS', periodogram)

    with pytest.raises(ValueError, match='time_scale must be between'):
        Flare.SMA_detrend(time, flux, error, time_scale=20 if missing else 21, model=model)

    periodogram.assert_not_called()
    for values, original in zip((time, flux, error), originals):
        np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize('time_scale', [0, -1])
def test_moving_average_rejects_nonpositive_window(time_scale, monkeypatch):
    from ardor.Flares import Flare

    periodogram = Mock()
    monkeypatch.setattr(Flare, 'LS', periodogram)
    with pytest.raises(ValueError, match='time_scale must be between'):
        Flare.SMA_detrend(np.arange(20.), np.ones(20), np.ones(20), time_scale=time_scale)
    periodogram.assert_not_called()


def test_delete_nans_removes_aligned_rows_from_all_inputs():
    from ardor.Flares import Flare

    time = np.array([0., 1., 2., 3., 4., np.nan, 6.])
    flux = np.array([10., 11., 12., 13., np.nan, 15., 16.])
    error = np.array([.1, np.nan, .3, np.nan, .5, .6, .7])
    originals = [values.copy() for values in (time, flux, error)]

    cleaned = Flare.delete_nans(time, flux, error)

    for actual, original in zip(cleaned, originals):
        np.testing.assert_array_equal(actual, original[[0, 2, 6]])
    for actual, original in zip((time, flux, error), originals):
        np.testing.assert_array_equal(actual, original)


@pytest.mark.parametrize(('filename', 'expected'), [
    ('target-a_fast-lc.fits', True), ('a_fast-lc.fits', True), ('target-s_lc.fits', False),
    ('target-fast-lc.fits', False), ('target-a_fast-lc.fits.gz', False), ('target-A_FAST-LC.FITS', False),
])
def test_fast_tess_lightcurve_classification_preserves_suffix(filename, expected):
    from ardor.Utils.Utils import is_fast_tess_lightcurve
    from ardor.Utils.tess_files import is_fast_tess_lightcurve as shared_classifier

    assert is_fast_tess_lightcurve is shared_classifier
    assert is_fast_tess_lightcurve(filename) is expected
    assert is_fast_tess_lightcurve(filename) == filename.endswith('a_fast-lc.fits')


def test_recovery_cadence_branches_reuse_classifier():
    from importlib import import_module
    from ardor.Utils.tess_files import is_fast_tess_lightcurve

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    source = Path(recovery.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text())
    branches = [node for node in ast.walk(tree) if isinstance(node, ast.If)
                and isinstance(node.test, ast.Compare) and isinstance(node.test.left, ast.Call)
                and getattr(node.test.left.func, 'id', None) == 'is_fast_tess_lightcurve'
                and isinstance(node.test.comparators[0], ast.Constant) and node.test.comparators[0].value is True]
    assert len(branches) == 3 and recovery.is_fast_tess_lightcurve is is_fast_tess_lightcurve
    filenames = ['target-a_fast-lc.fits', 'target-s_lc.fits', 'target-a_fast-lc.fits.gz']
    for branch in branches:
        variable = branch.test.left.args[0].id
        body = ast.parse('fast = None').body + [branch] + ast.parse(f'observed.append(({variable}, fast))').body
        loop = ast.For(target=ast.Name(id=variable, ctx=ast.Store()), iter=ast.Name(id='filenames', ctx=ast.Load()),
                       body=body, orelse=[])
        shared = Mock(wraps=is_fast_tess_lightcurve)
        namespace = {'filenames': filenames, 'observed': [], 'is_fast_tess_lightcurve': shared}
        exec(compile(ast.fix_missing_locations(ast.Module(body=[loop], type_ignores=[])), str(source), 'exec'), namespace)
        expected = [(name, name.endswith('a_fast-lc.fits')) for name in filenames]
        if variable == 'folders':
            expected = [(name, False) for name, fast in expected if not fast]
        assert namespace['observed'] == expected
        assert shared.call_count == 5


@pytest.mark.parametrize('deep_transit', [False, True])
@pytest.mark.parametrize(('suffix', 'fast', 'cadence'), [('a_fast-lc.fits', True, 1 / 3), ('s_lc.fits', False, 2)])
def test_tier0_uses_shared_fast_cadence(suffix, fast, cadence, deep_transit, monkeypatch):
    from ardor.Flares import Flare
    from ardor.Utils.Utils import is_fast_tess_lightcurve

    class TimeValues:
        value = np.array([1., 2., 3.])

        def __len__(self):
            return len(self.value)

    class LightCurve:
        time = TimeValues()
        flux = np.array([1., .9, 1.])
        flux_err = SimpleNamespace(value=np.full(3, .01))

        def remove_nans(self):
            return self

        def create_transit_mask(self, *args):
            return np.array([False, True, False])

    curve = LightCurve()
    trend = SimpleNamespace(flux=np.ones(3))
    monkeypatch.setattr(Flare, 'lk', SimpleNamespace(LightCurve=lambda **kwargs: curve))
    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: (curve.time, curve.flux, curve.flux_err))
    monkeypatch.setattr(Flare, 'lk_detrend', lambda *args, **kwargs: (curve.flux, trend))
    monkeypatch.setattr(Flare, '_reconstruct_detrended_transits', lambda *args, typefileplot: (curve, trend, None))
    shared = Mock(wraps=is_fast_tess_lightcurve)
    monkeypatch.setattr(Flare, 'is_fast_tess_lightcurve', shared)
    filename = f'target-s0007-{suffix}'
    result = Flare.tier0(filename, deep_transit=deep_transit, host_name='target',
                         manual_transit_solution=([2.], [3.], [4.]))
    assert result.fast_bool is fast
    assert result.obs_time == cadence * 3 and type(result.obs_time) is type(cadence * 3)
    shared.assert_called_once_with(filename)


@pytest.mark.parametrize(('suffix', 'fast', 'cadence'), [('a_fast-lc.fits', True, 1 / 3), ('s_lc.fits', False, 2)])
def test_tier0_returns_injected_flux(suffix, fast, cadence, monkeypatch):
    from ardor.Flares import Flare

    class TimeValues:
        value = np.array([1., 2., 3.])

        def __len__(self):
            return len(self.value)

    time = TimeValues()
    injected_flux = np.array([1., 1.2, 1.])
    error = np.full(3, .01)
    curve = SimpleNamespace(time=time, flux=injected_flux, error=error)
    detrended_flux = np.array([1., 1.1, 1.])
    trend = SimpleNamespace(flux=np.array([1., 1.1, 1.]))
    injection = Mock(return_value=(curve, 2.))
    detrend = Mock(return_value=(detrended_flux, trend))
    monkeypatch.setattr(Flare.SPI, 'SPI_kappa_flare_injection', injection)
    monkeypatch.setattr(Flare, 'lk_detrend', detrend)
    filename = f'target-s0007-{suffix}'
    result = Flare.tier0(filename, injection=True, scale=101)
    assert result.flux is injected_flux and result.error is error
    assert result.detrended_flux is detrended_flux and result.trend is trend.flux
    assert result.fast_bool is fast and result.obs_time == cadence * 3 and result.sector == 7
    injection.assert_called_once_with(filename, 0, 0.5, 2)
    detrend.assert_called_once_with(injected_flux, time.value, scale=101, return_trend=True)


def test_tier0_injects_flare_with_astropy_time(monkeypatch):
    from astropy.time import Time
    from ardor.Flares import Flare

    time = Time(2459000. + np.arange(801) / 720., format='jd')
    flux = np.ones(801)
    error = np.full(801, .01)
    curve = SimpleNamespace(time=time, flux=flux, error=error)
    random = Mock(side_effect=[0.25] + [1.] * 300 + [0.] + [1.] * 300)
    generator = SimpleNamespace(random=random)
    trend = SimpleNamespace(flux=np.ones(801))
    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: curve)
    monkeypatch.setattr(Flare.SPI.np.random, 'default_rng', lambda: generator)
    monkeypatch.setattr(Flare.SPI, 'FWHM_uniform', lambda rng: .01)
    monkeypatch.setattr(Flare.SPI, 'amp_log_normal', lambda rng: .1)
    monkeypatch.setattr(Flare, 'lk_detrend', lambda values, *args, **kwargs: (values, trend))
    result = Flare.tier0('target-s0007-s_lc.fits', injection=True)
    assert result.flux is flux and result.error is error
    assert result.flux[300] == pytest.approx(1.1)
    assert np.count_nonzero(result.flux > 1.) > 1
    np.testing.assert_array_equal(result.time, time.value)
    assert result.obs_time == 1602 and result.sector == 7
    assert random.call_count == 602


@pytest.mark.parametrize('astropy_time', [False, True])
def test_injection_retains_epoch_type(astropy_time, monkeypatch):
    from astropy.time import Time
    from ardor.Flares import Flare

    values = np.array([2459000., 2459000.01, 2459000.02])
    time = Time(values, format='jd') if astropy_time else values
    curve = SimpleNamespace(time=time, flux=np.ones(3), error=np.full(3, .01))
    random = Mock(return_value=.25)
    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: curve)
    monkeypatch.setattr(Flare.SPI.np.random, 'default_rng', lambda: SimpleNamespace(random=random))
    injected, epoch = Flare.SPI.SPI_kappa_flare_injection('target.fits', 0, .5, 2.)
    assert injected is curve
    assert isinstance(epoch, Time) is astropy_time
    assert (epoch.value if astropy_time else epoch) == pytest.approx(values[0] + .5)
    random.assert_called_once_with()


@pytest.mark.parametrize('injection', [False, True])
def test_tier0_without_detrending_returns_zero_trend(injection, monkeypatch):
    from collections import namedtuple
    from ardor.Flares import Flare

    class TimeValues:
        value = np.array([1., 2., 3.])

        def __len__(self):
            return len(self.value)

    time = TimeValues()
    flux = np.array([1., 1.2, 1.])
    error = np.full(3, .01)
    extracted = namedtuple('ExtractedCurve', ['time', 'flux', 'error'])(time, flux, error)
    curve = SimpleNamespace(time=time, flux=flux, flux_err=error, remove_nans=lambda: None)
    curve.remove_nans = lambda: curve
    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: extracted)
    monkeypatch.setattr(Flare, 'lk', SimpleNamespace(LightCurve=lambda **kwargs: curve))
    monkeypatch.setattr(Flare.SPI, 'SPI_kappa_flare_injection', lambda *args: (extracted, 1.))
    result = Flare.tier0('target-s0007-s_lc.fits', injection=injection, detrend=False)
    assert result.flux is flux and result.detrended_flux is flux and result.error is error
    np.testing.assert_array_equal(result.trend, np.zeros(3))


@pytest.mark.parametrize('time', [[], [0.], [0., 1., 3., 4., 7.], [3., 2., np.nan, 8.]])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_gap_boundaries_preserve_flare_and_plot_slices(time, dtype):
    from ardor.Flares import Flare
    from ardor.Plotting import LC_Plotter
    from ardor.Utils.Utils import gap_segment_boundaries
    from tdpy.time_series import gap_segment_boundaries as upstream_gap_segment_boundaries

    time = np.asarray(time, dtype=dtype)
    flux = np.arange(len(time), dtype=dtype)
    original_time, original_flux = time.copy(), flux.copy()
    expected = [0] + list(np.where(np.diff(time) > 1.)[0] + 1) + [len(time)]
    assert gap_segment_boundaries(time, 1.) == expected
    assert gap_segment_boundaries is upstream_gap_segment_boundaries
    assert Flare.gap_segment_boundaries is gap_segment_boundaries
    assert LC_Plotter.gap_segment_boundaries is gap_segment_boundaries
    time_segments, flux_segments = Flare.split_by_gap(time, flux)
    for segment, (start, end) in zip(time_segments, zip(expected[:-1], expected[1:])):
        np.testing.assert_array_equal(segment, time[start:end])
    for segment, (start, end) in zip(flux_segments, zip(expected[:-1], expected[1:])):
        np.testing.assert_array_equal(segment, flux[start:end])
    assert len(time_segments) == len(flux_segments) == len(expected) - 1
    np.testing.assert_array_equal(time, original_time)
    np.testing.assert_array_equal(flux, original_flux)


def test_gap_boundaries_preserve_final_unaligned_flux_slice():
    from ardor.Flares.Flare import split_by_gap

    assert split_by_gap([0., 2.], [10, 20, 30]) == ([[0.], [2.]], [[10], [20, 30]])
    assert split_by_gap([], [10]) == ([[]], [[10]])


def test_tier1_returns_full_light_curve_indices_across_gaps(monkeypatch):
    from ardor.Flares import Flare

    time = np.array([0., 1., 2., 30., 31., 32., 33.])
    flux = np.arange(time.size, dtype=float)
    identify = Mock(side_effect=[([1], [3]), ([2], [4])])
    monkeypatch.setattr(Flare, 'flare_ID', identify)

    result = Flare.tier1(time, flux, 3, fast=True, injection=True, window_size=50)

    assert result.index == [1, 5]
    assert result.length == [3, 4]
    np.testing.assert_array_equal(identify.call_args_list[0].args[0], flux[:3])
    np.testing.assert_array_equal(identify.call_args_list[1].args[0], flux[3:])
    assert all(call.kwargs == dict(fast=True, injection=True, required_length=3, window_size=50)
               for call in identify.call_args_list)


def test_tier1_detects_synthetic_flares_in_both_segments():
    from ardor.Flares import Flare

    flux = np.random.default_rng(42).normal(1, .02, 500)
    flux[48:52] += [.2, .4, .3, .1]
    flux[397:401] += [.3, .5, .3, .1]
    time = np.r_[np.arange(250) / 720, 30 + np.arange(250) / 720]

    result = Flare.tier1(time, flux, 3, window_size=50)

    assert result.index == [49, 398]
    assert result.length == [4, 4]


def test_tier2_precision_recall_uses_current_tier_interfaces(tmp_path, monkeypatch):
    from importlib import import_module
    from ardor.Flares import Flare

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    input_dir = tmp_path / 'input'
    input_dir.mkdir()
    (input_dir / 'target-a_fast-lc.fits').touch()
    time = 2457000. + np.arange(200) / 720.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(200), error=np.full(200, .01),
                                  sector=1, fast_bool=True)
    identify = Mock(return_value=([20, 80], [3, 3]))
    monkeypatch.setattr(Flare, 'tier0', lambda filename: light_curve)
    monkeypatch.setattr(Flare, 'flare_ID', identify)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (.2, [-1., .1], 0., 1.))
    output = tmp_path / 'precision_recall.csv'

    recovery.Tier2_PR_Test(str(input_dir), str(output), [1.], [time[20], time[50]])

    np.testing.assert_allclose(np.loadtxt(output, delimiter=','), [.5, .5])
    assert identify.call_args.kwargs['fast'] is True


@pytest.mark.parametrize(('detected', 'injected', 'expected'), [
    ([], [20], [np.nan, 0.]),
    ([80], [], [0., np.nan]),
    ([], [], [np.nan, np.nan]),
])
def test_tier2_precision_recall_undefined_denominators(tmp_path, monkeypatch, detected, injected, expected):
    from importlib import import_module
    from ardor.Flares import Flare

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    input_dir = tmp_path / 'input'
    input_dir.mkdir()
    (input_dir / 'target-lc.fits').touch()
    time = 2457000. + np.arange(200) / 720.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(200), error=np.full(200, .01),
                                  sector=1, fast_bool=False)
    monkeypatch.setattr(Flare, 'tier0', lambda filename: light_curve)
    monkeypatch.setattr(Flare, 'flare_ID', lambda *args, **kwargs: (detected, [3] * len(detected)))
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (.2, [-1., .1], 0., 1.))
    output = tmp_path / 'precision_recall.csv'

    recovery.Tier2_PR_Test(str(input_dir), str(output), [1.], [time[index] for index in injected])

    np.testing.assert_allclose(np.loadtxt(output, delimiter=','), expected, equal_nan=True)


@pytest.mark.parametrize(('detected', 'injected', 'expected'), [
    ([20, 21], [20], [.5, 1.]),
    ([22], [20, 26], [1., .5]),
    ([22, 15], [20, 26], [1., 1.]),
])
def test_tier2_precision_recall_matches_each_event_once(tmp_path, monkeypatch, detected, injected, expected):
    from importlib import import_module
    from ardor.Flares import Flare

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    input_dir = tmp_path / 'input'
    input_dir.mkdir()
    (input_dir / 'target-lc.fits').touch()
    time = 2457000. + np.arange(200) / 720.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(200), error=np.full(200, .01),
                                  sector=1, fast_bool=False)
    monkeypatch.setattr(Flare, 'tier0', lambda filename: light_curve)
    monkeypatch.setattr(Flare, 'flare_ID', lambda *args, **kwargs: (detected, [3] * len(detected)))
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (.2, [-1., .1], 0., 1.))
    output = tmp_path / 'precision_recall.csv'

    recovery.Tier2_PR_Test(str(input_dir), str(output), [1.], [time[index] for index in injected])

    np.testing.assert_allclose(np.loadtxt(output, delimiter=','), expected)


@pytest.mark.parametrize('mask', [[False, True, False, True, True, False], [True] * 6, [False] * 6])
@pytest.mark.parametrize('threshold', [0, 1, 2, 3, 4])
def test_masked_segments_use_inclusive_gap_breaks(mask, threshold, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.time_series import gap_break_indices

    values = np.ma.array(np.arange(6), mask=mask)
    original = values.copy()
    indices = np.where(~values.mask)[0]
    breaks = np.where(np.diff(indices) >= threshold)[0] + 1
    expected = [np.array(values[segment]) for segment in np.split(indices, breaks) if len(segment)]
    shared = Mock(wraps=gap_break_indices)
    monkeypatch.setattr(Flare, 'gap_break_indices', shared)
    actual = Flare.extract_segments(values, gap_threshold=threshold)
    assert len(actual) == len(expected)
    for segment, reference in zip(actual, expected):
        np.testing.assert_array_equal(segment['data'], reference)
    if len(indices):
        shared.assert_called_once()
        np.testing.assert_array_equal(shared.call_args.args[0], np.diff(indices))
        assert shared.call_args.args[1] == threshold
        assert shared.call_args.kwargs == {'inclusive': True}
    else:
        shared.assert_not_called()
    np.testing.assert_equal(values, original)


@pytest.mark.parametrize('values', [[1, 2, 3], []])
def test_extract_segments_accepts_scalar_nomask(values):
    from ardor.Flares import Flare

    data = np.ma.array(values)
    assert data.mask is np.ma.nomask
    segments = Flare.extract_segments(data)
    if values:
        assert len(segments) == 1
        np.testing.assert_array_equal(segments[0]['data'], values)
    else:
        assert segments == []


@pytest.mark.parametrize('verbosity', [None, '0', '1'])
@pytest.mark.parametrize('empty', [False, True])
def test_tier2_catalog_write_narration(tmp_path, capsys, monkeypatch, verbosity, empty):
    from ardor.Flares import Flare

    if verbosity is None:
        monkeypatch.delenv('TDPY_VERBOSITY', raising=False)
    else:
        monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    row = [] if empty else [1]
    results = {key: row for key in ('Host_ID', 'flare_number', 'peak_time', 'peak_time_BJD',
                                     'amplitude', 'time_scale', 'chi_square')}
    catalog = tmp_path / 'catalog.csv'
    Flare._save_flare_catalog(tmp_path, catalog.name, results, sector=2, header=True)
    assert capsys.readouterr().out == (f'Writing to {catalog}...\n' if verbosity == '1' else '')
    lines = catalog.read_text().splitlines()
    assert lines[0] == 'Host_ID,Sector,Flare_#,Flare_Epoch,Flare_Epoch_BJD,Amplitude,FWHM,Chi_Sq.,Obs. Time'
    assert lines[1:] == ([] if empty else ['1,2,1,1,1,1,1,1,0'])


def test_empty_tier2_catalog_without_header_does_not_write(tmp_path, capsys, monkeypatch):
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    Flare._save_flare_catalog(tmp_path, 'catalog.csv', {'Host_ID': []}, sector=2, header=False)
    assert not (tmp_path / 'catalog.csv').exists()
    assert capsys.readouterr().out == ''


@pytest.mark.parametrize('candidates', [[], [30]])
@pytest.mark.parametrize('existing', [False, True])
@pytest.mark.parametrize('header', [False, True])
def test_tier2_empty_catalog_header(candidates, existing, header, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    catalog = tmp_path / 'All_Flare_Parameters.csv'
    header_line = 'Host_ID,Sector,Flare_#,Flare_Epoch,Flare_Epoch_BJD,Amplitude,FWHM,Chi_Sq.,Obs. Time'
    if existing:
        catalog.write_text(header_line + '\n')
    time = 2457000. + np.arange(60) / 720.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(60),
                                  error=np.full(60, .01), sector=7, fast_bool=False)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (2., np.array([-1., .1]), 0., 0.))

    count, results = Flare.tier2(light_curve, candidates, [5] * len(candidates),
                                 output_dir=tmp_path, csv=False, header=header)

    assert count == 0 and results['event_index'] == []
    assert catalog.exists() == (existing or header)
    if existing or header:
        assert catalog.read_text().splitlines() == [header_line]


@pytest.mark.parametrize('verbosity', ['0', '1'])
@pytest.mark.parametrize('existing', [False, True])
@pytest.mark.parametrize('header', [False, True])
def test_tier2_catalog_header_read_narration(tmp_path, capsys, monkeypatch, verbosity, existing, header):
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    catalog = tmp_path / 'All_Flare_Parameters.csv'
    header_line = 'Host_ID,Sector,Flare_#,Flare_Epoch,Flare_Epoch_BJD,Amplitude,FWHM,Chi_Sq.,Obs. Time'
    if existing:
        catalog.write_text(header_line + '\n')
    time = 2457000. + np.arange(60) / 720.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.linspace(1., 1.1, 60),
                                  error=np.full(60, .01), sector=7, fast_bool=False)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (.1, np.array([-1., .1]), 0., 0.))

    count, results = Flare.tier2(light_curve, [30], [5], output_dir=tmp_path, csv=False, header=header)

    expected = (f'Reading from {catalog}...\n' if existing and header else '') + f'Writing to {catalog}...\n'
    assert capsys.readouterr().out == (expected if verbosity == '1' else '')
    assert count == 1 and results['event_index'] == [30]
    lines = catalog.read_text().splitlines()
    assert lines.count(header_line) == int(existing or header)
    assert len(lines) == 1 + int(existing or header)


@pytest.mark.parametrize('verbosity', [None, '0', '1'])
@pytest.mark.parametrize('fast', [False, True])
def test_tier2_cutout_write_narration(tmp_path, capsys, monkeypatch, verbosity, fast):
    from ardor.Flares import Flare

    if verbosity is None:
        monkeypatch.delenv('TDPY_VERBOSITY', raising=False)
    else:
        monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    time = 2457000. + np.arange(60) / 720.  # [BJD day]
    flux = np.linspace(1., 1.1, 60)
    error = np.full(60, .01)
    light_curve = SimpleNamespace(time=time, detrended_flux=flux, error=error,
                                  sector=7, fast_bool=fast)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (.1, np.array([-1., .1]), 0., 0.))

    count, results = Flare.tier2(light_curve, [30], [5], output_dir=tmp_path, host_name='target')

    cutout = tmp_path / 'target' / f'S7{"_fast" if fast else ""}-Flare_1.csv'
    catalog = tmp_path / 'All_Flare_Parameters.csv'
    expected_output = (f'Saving flare data to {tmp_path / "target"}...\n'
                       f'Writing to {cutout}...\nWriting to {catalog}...\n')
    assert capsys.readouterr().out == (expected_output if verbosity == '1' else '')
    assert count == 1 and results['event_index'] == [30]
    np.testing.assert_allclose(np.loadtxt(cutout, delimiter=','),
                               np.column_stack((time - time[30], flux, error)))
    assert cutout.read_text().splitlines()[0] == f'# {time[30]}'
    assert catalog.is_file()


@pytest.mark.parametrize('time', [[0., 1., 2., 4.], [0., 1., 3., 5., 15.], [0., 1., np.nan, 8.]])
@pytest.mark.parametrize('include_error', [False, True])
def test_extract_segments_reuses_gap_break_indices(time, include_error, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.statistics import median_spacing
    from tdpy.time_series import gap_break_indices

    time = np.array(time)
    flux = np.arange(len(time), dtype=float)
    error = np.full(len(time), .1)
    light_curve = SimpleNamespace(time=SimpleNamespace(value=time), flux=flux)
    if include_error:
        light_curve.flux_err = error
    originals = [values.copy() for values in (time, flux, error)]
    monkeypatch.setattr(Flare, 'gap_break_indices', lambda differences, threshold:
                        np.where(differences > threshold)[0] + 1)
    monkeypatch.setattr(Flare, 'median_spacing', lambda values, *, return_differences:
                        (np.diff(values), np.median(np.diff(values))))
    expected = Flare.extract_segments(light_curve, gap_threshold=2)
    shared = Mock(wraps=gap_break_indices)
    shared_spacing = Mock(wraps=median_spacing)
    monkeypatch.setattr(Flare, 'gap_break_indices', shared)
    monkeypatch.setattr(Flare, 'median_spacing', shared_spacing)
    actual = Flare.extract_segments(light_curve, gap_threshold=2)
    assert len(actual) == len(expected)
    for segment, reference in zip(actual, expected):
        assert segment.keys() == reference.keys()
        for key in segment:
            np.testing.assert_equal(segment[key], reference[key])
    np.testing.assert_equal(shared.call_args.args[0], np.diff(time))
    np.testing.assert_equal(shared.call_args.args[1], 2 * np.median(np.diff(time)))
    assert shared.call_count == 1
    shared_spacing.assert_called_once_with(time, return_differences=True)
    for values, original in zip((time, flux, error), originals):
        np.testing.assert_equal(values, original)


@pytest.mark.parametrize('flare_index', [0, 1, 3, 5])
@pytest.mark.parametrize('window', [0, 1, 3, 8])
def test_flare_cutout_reuses_gap_break_indices(flare_index, window, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.time_series import gap_break_indices

    differences = np.array([1., 3., 1., 5., 2.])
    original = differences.copy()
    start = max(0, flare_index - window)
    end = min(6, flare_index + window)
    if flare_index > 0:
        backward = differences[start:flare_index]
        gaps = np.where(backward > 2.)[0]
        if len(gaps):
            start = flare_index - len(backward) + gaps[-1] + 1
    if flare_index < 5:
        forward = differences[flare_index:end - 1]
        gaps = np.where(forward > 2.)[0]
        if len(gaps):
            end = flare_index + gaps[0] + 1
    expected = start, end, flare_index - start
    shared = Mock(wraps=gap_break_indices)
    monkeypatch.setattr(Flare, 'gap_break_indices', shared)
    assert Flare._extract_flare_segment(flare_index, 6, window, differences, 2.) == expected
    assert shared.call_count == int(flare_index > 0) + int(flare_index < 5)
    np.testing.assert_array_equal(differences, original)


@pytest.mark.parametrize('index_type', [int, np.int64, np.uint64])
def test_tier2_integer_index_near_start_keeps_cutout(index_type, tmp_path):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    flux = 1. + .2 * np.exp(-np.maximum(elapsed - 3., 0.) / 4.)
    light_curve = SimpleNamespace(time=2457000. + elapsed / 1440., detrended_flux=flux,
                                  error=np.full(40, .02), sector=1, fast_bool=False)
    count, results = Flare.tier2(light_curve, [index_type(3)], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10)
    assert count == 1 and results['event_index'] == [3]
    cutout = np.loadtxt(tmp_path / 'target' / 'S1-Flare_1.csv', delimiter=',')
    np.testing.assert_allclose(cutout[:, 1], flux[:13])
    np.testing.assert_allclose(cutout[:, 0], light_curve.time[:13] - light_curve.time[3])


@pytest.mark.parametrize('mode', ['regular', 'fast', 'both', 'per_regular', 'per_fast'])
def test_flare_catalog_plot_reuses_fast_file_classification(tmp_path, monkeypatch, mode):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Plotting import LC_Plotter
    from ardor.Utils.Utils import is_fast_tess_lightcurve

    catalog = tmp_path / 'flares.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Host_ID': ['target'], 'Epoch_BJD': [2457001.], 'FWHM': [.01],
                  'Amplitude': [.05], 'dlogZ': [10.]}).to_csv(catalog, index=False)
    regular, rapid = tmp_path / 'target-s_lc.fits', tmp_path / 'target-a_fast-lc.fits'
    for path in (regular, rapid):
        print(f'Writing to {path}...')
        path.touch()
    time = np.linspace(.9, 1.1, 101)

    def load(filename, **kwargs):
        shift = .0001 if filename.endswith('a_fast-lc.fits') else 0.
        return SimpleNamespace(time=time + shift, flux=1. + .05 * np.exp(-.5 * ((time - 1.) / .01)**2),
                               error=np.full(time.size, .001))

    read = Mock(side_effect=load)
    monkeypatch.setattr(LC_Plotter, 'TESS_data_extract_local', read)
    options = {'fast': mode == 'fast', 'plot_both_cadences': mode == 'both'}
    if mode.startswith('per_'):
        options['cadence_list'] = ['r' if mode == 'per_regular' else 'f']
    monkeypatch.setattr(LC_Plotter, 'is_fast_tess_lightcurve', lambda filename: filename.endswith('a_fast-lc.fits'))
    expected_figures, _ = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path, flare_lengths=[3], **options)
    expected_read = read.call_args_list
    read.reset_mock()
    shared = Mock(wraps=is_fast_tess_lightcurve)
    monkeypatch.setattr(LC_Plotter, 'is_fast_tess_lightcurve', shared)
    figures, _ = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path, flare_lengths=[3], **options)
    try:
        assert read.call_args_list == expected_read
        assert shared.call_count >= 1
        for actual, expected in zip(figures, expected_figures):
            actual_canvas, expected_canvas = FigureCanvasAgg(actual), FigureCanvasAgg(expected)
            actual_canvas.draw()
            expected_canvas.draw()
            np.testing.assert_array_equal(np.asarray(actual_canvas.buffer_rgba()), np.asarray(expected_canvas.buffer_rgba()))
    finally:
        for figure in expected_figures + figures:
            plt.close(figure)


@pytest.mark.parametrize('fast', [False, True])
def test_long_timeseries_plot_reuses_fast_file_classification(tmp_path, monkeypatch, fast):
    import matplotlib.pyplot as plt
    from ardor.Plotting import LC_Plotter
    from ardor.Utils.Utils import is_fast_tess_lightcurve

    catalog = tmp_path / 'flares.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Host_ID': ['target']}).to_csv(catalog, index=False)
    regular, rapid = tmp_path / 'target-s_lc.fits', tmp_path / 'target-a_fast-lc.fits'
    for path in (regular, rapid):
        print(f'Writing to {path}...')
        path.touch()
    curve = SimpleNamespace(time=np.array([0., .1, .2]), flux=np.array([1., .9, 1.]),
                            error=np.full(3, .01))
    read = Mock(return_value=curve)
    monkeypatch.setattr(LC_Plotter, 'TESS_data_extract_local', read)
    monkeypatch.setattr(LC_Plotter, 'is_fast_tess_lightcurve', lambda filename: filename.endswith('a_fast-lc.fits'))
    expected_figures, expected_axes = LC_Plotter.plot_long_timeseries_with_gaps(
        catalog, 'target', tmp_path, fast=fast, highlight_flares=False)
    expected_read = read.call_args_list
    read.reset_mock()
    shared = Mock(wraps=is_fast_tess_lightcurve)
    monkeypatch.setattr(LC_Plotter, 'is_fast_tess_lightcurve', shared)
    figures, axes = LC_Plotter.plot_long_timeseries_with_gaps(
        catalog, 'target', tmp_path, fast=fast, highlight_flares=False)
    try:
        assert read.call_args_list == expected_read
        assert read.call_args.args[0] == str(rapid if fast else regular)
        assert shared.call_count >= 1
        np.testing.assert_array_equal(axes[0][0].lines[0].get_xdata(), expected_axes[0][0].lines[0].get_xdata())
        np.testing.assert_array_equal(axes[0][0].lines[0].get_ydata(), expected_axes[0][0].lines[0].get_ydata())
    finally:
        for figure in expected_figures + figures:
            plt.close(figure)


def test_long_timeseries_plot_reuses_gap_boundaries(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    from ardor.Plotting import LC_Plotter
    from ardor.Utils.Utils import gap_segment_boundaries

    catalog = tmp_path / 'flares.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Host_ID': ['target']}).to_csv(catalog, index=False)
    (tmp_path / 'synthetic_lc.fits').touch()
    time = np.array([12., 1., 10., 4., 0., 11., 3., 2.])
    light_curve = SimpleNamespace(time=time, flux=time + 1, error=np.full(time.size, .1))
    monkeypatch.setattr(LC_Plotter, 'TESS_data_extract_local', lambda *args, **kwargs: light_curve)
    shared = Mock(wraps=gap_segment_boundaries)
    monkeypatch.setattr(LC_Plotter, 'gap_segment_boundaries', shared)
    figures, axes = LC_Plotter.plot_long_timeseries_with_gaps(
        catalog, 'target', tmp_path, max_lines_per_page=2, max_points_per_line=3,
        highlight_flares=False,
    )
    try:
        assert [len(page) for page in axes] == [2, 1]
        for axis, expected in zip([axis for page in axes for axis in page],
                                  [[0., 1., 2.], [3., 4.], [10., 11., 12.]]):
            np.testing.assert_array_equal(axis.lines[0].get_xdata(), expected)
            np.testing.assert_array_equal(axis.lines[0].get_ydata(), np.array(expected) + 1)
        np.testing.assert_array_equal(shared.call_args.args[0], np.sort(time))
        assert shared.call_args.args[1] == 1.
        assert shared.call_count == 1
    finally:
        for figure in figures:
            plt.close(figure)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_tier2_cutout_reuses_minutes_per_day(dtype, tmp_path, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.statistics import median_spacing
    from tdpy.time_units import days_to_minutes, minutes_per_day

    time = np.arange(60, dtype=dtype) / dtype(720.)  # [day]
    flux = np.linspace(1., 1.1, 60, dtype=dtype)
    error = np.full(60, 0.01, dtype=dtype)
    originals = [values.copy() for values in (time, flux, error)]
    light_curve = SimpleNamespace(time=time, detrended_flux=flux, error=error, sector=7, fast_bool=False)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (0.1, np.array([-1., 0.1]), 0.9, 0.))
    monkeypatch.setattr(Flare, '_save_flare_catalog', lambda *args, **kwargs: None)
    monkeypatch.setattr(Flare, 'minutes_per_day', lambda: float(24 * 60))
    monkeypatch.setattr(Flare, 'days_to_minutes', lambda values: values * 24 * 60)
    monkeypatch.setattr(Flare, 'median_spacing', lambda values, *, return_differences:
                        (np.diff(values), np.median(np.diff(values))))
    expected = Flare.tier2(light_curve, [30], [5], output_dir=tmp_path / 'old',
                           host_name='target', extract_window=10)
    old_file = tmp_path / 'old' / 'target' / 'S7-Flare_1.csv'
    shared = Mock(wraps=minutes_per_day)
    conversion = Mock(wraps=days_to_minutes)
    shared_spacing = Mock(wraps=median_spacing)
    monkeypatch.setattr(Flare, 'minutes_per_day', shared)
    monkeypatch.setattr(Flare, 'days_to_minutes', conversion)
    monkeypatch.setattr(Flare, 'median_spacing', shared_spacing)
    actual = Flare.tier2(light_curve, [30], [5], output_dir=tmp_path / 'new',
                         host_name='target', extract_window=10)
    new_file = tmp_path / 'new' / 'target' / 'S7-Flare_1.csv'

    assert actual == expected
    assert new_file.read_bytes() == old_file.read_bytes()
    cutout = np.loadtxt(new_file, delimiter=',')
    np.testing.assert_array_equal(cutout[:, 0], ((time[20:40] - time[30]) * 24 * 60) / (24 * 60))
    for values, original in zip((time, flux, error), originals):
        np.testing.assert_array_equal(values, original)
    shared.assert_called_once_with()
    shared_spacing.assert_called_once_with(time, return_differences=True)
    conversion.assert_called_once()
    np.testing.assert_array_equal(conversion.call_args.args[0], time[20:40] - time[30])


def test_tier2_cutouts_do_not_cross_observing_gap(monkeypatch):
    from ardor.Flares import Flare

    time = np.concatenate((np.arange(10) / 720., 1. + np.arange(10) / 720.))
    flux = 1. + np.arange(20) / 1000.
    error = np.full(20, .01)
    light_curve = SimpleNamespace(time=time, detrended_flux=flux, error=error,
                                  sector=7, fast_bool=False)
    fits = []

    def record_fit(fit_time, fit_flux, fit_error, event_index, flare_length):
        fits.append((fit_time.copy(), fit_flux.copy(), fit_error.copy(), event_index))
        return .1, np.array([-1., .1]), 0., 0.

    monkeypatch.setattr(Flare, '_fit_flare_decay', record_fit)
    count, results = Flare.tier2(light_curve, [8, 11], [3, 3], output_dir=None,
                                 csv=False, extract_window=10)

    assert count == 2
    assert results['event_index'] == [8, 11]
    for (fit_time, fit_flux, fit_error, event_index), start, stop, peak in zip(
            fits, [0, 10], [10, 20], [8, 11]):
        np.testing.assert_allclose(fit_time, (time[start:stop] - time[peak]) * 1440.)
        np.testing.assert_array_equal(fit_flux, flux[start:stop])
        np.testing.assert_array_equal(fit_error, error[start:stop])
        assert event_index == peak - start


@pytest.mark.parametrize('accepted', [False, True])
@pytest.mark.parametrize('plot_rejected', [False, True])
@pytest.mark.parametrize('graphics', [False, True])
@pytest.mark.parametrize('plot_format', [None, 'png', 'pdf'])
def test_tier2_plots_rejected_candidates_only_when_requested(accepted, plot_rejected, graphics, plot_format, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(60) / 720.
    flux = np.linspace(1., 1.1, 60)
    light_curve = SimpleNamespace(time=time, detrended_flux=flux, error=np.full(60, .01),
                                  sector=7, fast_bool=False)
    fit = (0.1, np.array([-1., .1]), 0., 0.) if accepted else (2., np.array([1., .1]), 0., 0.)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: fit)

    format_options = {} if plot_format is None else {'typefileplot': plot_format}
    count, results = Flare.tier2(light_curve, [30], [5], output_dir=tmp_path,
                                 host_name='target', csv=False, graphics_tier2=graphics,
                                 plot_rejected=plot_rejected, **format_options)

    assert count == int(accepted)
    assert results['event_index'] == ([30] if accepted else [])
    directory = tmp_path / 'target'
    extension = plot_format or 'png'
    assert (directory / f'S7-Flare_1_plot.{extension}').exists() == (accepted and graphics)
    assert (directory / f'rejected_S7-Flare_1_plot.{extension}').exists() == (not accepted and plot_rejected and graphics)
    if graphics and (accepted or plot_rejected):
        prefix = '' if accepted else 'rejected_'
        output = directory / f'{prefix}S7-Flare_1_plot.{extension}'
        assert not (directory / f'{prefix}S7-Flare_1_plot.{"pdf" if extension == "png" else "png"}').exists()
        if extension == 'png':
            from PIL import Image
            with Image.open(output) as image:
                assert image.info['dpi'][0] == pytest.approx(300, abs=.1)
        else:
            assert output.read_bytes().startswith(b'%PDF-')


def test_tier2_rejects_invalid_plot_format_before_creating_output(tmp_path):
    from ardor.Flares import Flare

    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='typefileplot'):
        Flare.tier2(None, [], [], output_dir=output, typefileplot='svg')
    assert not output.exists()


def test_tier2_rejects_rising_exponential_fit():
    from ardor.Flares import Flare

    elapsed_minutes = np.arange(15.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed_minutes / 1440.,
        detrended_flux=1. + .2 * (np.exp(elapsed_minutes / 20.) - 1.),
        error=np.full(15, .02), sector=7, fast_bool=False,
    )
    fit = Flare._fit_flare_decay(elapsed_minutes, light_curve.detrended_flux, light_curve.error, 0, 15)
    assert fit[1][1] < 0 and fit[2] > .8

    count, results = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)

    assert count == 0
    assert results['time_scale'] == []


@pytest.mark.parametrize('rate', [-.1, 0., np.nan, np.inf, np.nextafter(0., 1.)])
@pytest.mark.parametrize('chi_squared,r_squared', [(.1, 0.), (2., .9)])
def test_tier2_rejects_invalid_decay_time_scales(rate, chi_squared, r_squared, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(15.) / 1440.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(15), error=np.full(15, .02),
                                  sector=7, fast_bool=False)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (chi_squared, np.array([-1., rate]), r_squared, 0.))

    count, results = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)

    assert count == 0
    assert results['time_scale'] == []


@pytest.mark.parametrize('chi_squared,r_squared', [(.1, 0.), (2., .9)])
def test_tier2_retains_positive_decay_rates(chi_squared, r_squared, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(15.) / 1440.
    light_curve = SimpleNamespace(time=time, detrended_flux=np.ones(15), error=np.full(15, .02),
                                  sector=7, fast_bool=False)
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (chi_squared, np.array([-1., .1]), r_squared, 0.))

    count, results = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)

    assert count == 1
    assert results['time_scale'] == pytest.approx([6.93])


def test_flare_plot_reuses_minutes_per_day(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    from ardor.Plotting import LC_Plotter
    from tdpy.time_units import minutes_per_day

    catalog = tmp_path / 'flares.csv'
    print(f'Writing to {catalog}...')
    pd.DataFrame({'Host_ID': ['target'], 'Epoch_BJD': [2457001.], 'FWHM': [0.0123],
                  'Amplitude': [0.05], 'dlogZ': [10.]}).to_csv(catalog, index=False)
    fits_file = tmp_path / 'synthetic_lc.fits'
    fits_file.touch()
    time = np.linspace(0.9, 1.1, 101)  # [day]
    flux = 1. + 0.05 * np.exp(-0.5 * ((time - 1.) / 0.01)**2)
    light_curve = SimpleNamespace(time=time, flux=flux, error=np.full(time.size, 0.001))
    monkeypatch.setattr(LC_Plotter, 'TESS_data_extract_local', lambda *args, **kwargs: light_curve)
    monkeypatch.setattr(LC_Plotter, 'minutes_per_day', lambda: float(24 * 60))
    expected_figures, expected_axes = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path)
    shared = Mock(wraps=minutes_per_day)
    monkeypatch.setattr(LC_Plotter, 'minutes_per_day', shared)
    figures, axes = LC_Plotter.plot_flares_from_catalog(catalog, 'target', tmp_path)
    try:
        reference, actual = expected_axes[0][0], axes[0][0]
        assert [item.get_text() for item in actual.texts] == [item.get_text() for item in reference.texts]
        assert any('17.712' in item.get_text() for item in actual.texts)
        assert len(actual.lines) == len(reference.lines)
        for line, old_line in zip(actual.lines, reference.lines):
            np.testing.assert_array_equal(line.get_xdata(), old_line.get_xdata())
            np.testing.assert_array_equal(line.get_ydata(), old_line.get_ydata())
        shared.assert_called_once_with()
    finally:
        for figure in expected_figures + figures:
            plt.close(figure)


def test_inverse_cubic_runner_reuses_observation_time(monkeypatch):
    import ardor.SPI_Forward_Models.SPI_Simulations_Run as runner
    from tdpy.time_units import days_to_minutes

    light_curve = SimpleNamespace(time=np.array([0., 1.]), flux=np.ones(2), error=np.ones(2))
    fit = Mock()
    flare = SimpleNamespace(tier0=Mock(return_value=light_curve),
                            tier1=Mock(return_value=([], [])), tier2=fit)
    simulation = SimpleNamespace(SPI_Cubic=Mock(return_value=(object(), object())),
                                 SPI_cubic_flare_injection=Mock(return_value=(light_curve, 123.)))
    orbit = SimpleNamespace(Star=Mock(return_value=object()), Planet=Mock(return_value=object()))
    assert runner.days_to_minutes is days_to_minutes
    conversion = Mock(wraps=days_to_minutes)
    monkeypatch.setattr(runner, 'days_to_minutes', conversion)
    monkeypatch.setattr(runner, 'Flare', flare)
    monkeypatch.setattr(runner, 'SPI', simulation)
    monkeypatch.setattr(runner, 'OML', orbit)
    monkeypatch.setattr(runner, 'range', lambda count: range(1), raising=False)
    monkeypatch.setattr(runner, 'print', lambda *args: None, raising=False)

    runner.Run_Inverse_Cubic_Sim()

    conversion.assert_called_once_with(25)
    assert fit.call_count == 19
    for call in fit.call_args_list:
        assert call.kwargs['obs_time'] == 25 * 24 * 60 * 27
        assert type(call.kwargs['obs_time']) is int
        assert call.kwargs['planet_epoch'] == 123.
    assert len({call.kwargs['catalog_name'] for call in fit.call_args_list}) == 19


def test_duplicate_removal_reuses_minutes_per_day(tmp_path):
    from ardor.Utils import Utils
    from tdpy.time_units import minutes_per_day

    threshold = 10 / (24 * 60)  # [day]
    assert Utils.minutes_per_day is minutes_per_day
    assert Utils.remove_duplicates.__defaults__[-1] == threshold
    assert type(Utils.remove_duplicates.__defaults__[-1]) is float
    frame = pd.DataFrame({
        'Host_ID': ['near', 'near', 'far', 'far', 'exact', 'exact', 'above', 'above'],
        'Epoch_BJD': [0., threshold / 2, 0., threshold * 2, 0., threshold, 0., threshold * (1 + 1e-8)],
        'value': [1, 2, 3, 4, 5, 6, 7, 8],
    })
    old_path, new_path = tmp_path / 'old.csv', tmp_path / 'new.csv'
    for path in (old_path, new_path):
        print(f'Writing to {path}...')
        frame.to_csv(path, index=False)
    originals = [path.read_bytes() for path in (old_path, new_path)]
    expected = Utils.remove_duplicates(old_path, time_threshold_days=threshold)
    actual = Utils.remove_duplicates(new_path)
    pd.testing.assert_frame_equal(actual, expected)
    assert actual['value'].tolist() == [1, 3, 4, 5, 7, 8]
    assert [path.read_bytes() for path in (old_path, new_path)] == originals
    assert (tmp_path / 'old_v2.csv').read_bytes() == (tmp_path / 'new_v2.csv').read_bytes()


def test_duplicate_threshold_initializes_from_shared_minutes():
    import subprocess
    import sys

    code = '''
from unittest.mock import Mock
import tdpy.time_units as time_units
shared = Mock(wraps=time_units.minutes_per_day)
time_units.minutes_per_day = shared
from ardor.Utils import Utils
assert Utils.remove_duplicates.__defaults__[-1] == 10 / (24 * 60)
shared.assert_called_once_with()
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('value', [0, -0.0, 1.2345, -12.345, 1e20, np.float32(.12345)])
@pytest.mark.parametrize('digits', [1, 2, 5])
def test_significant_figure_helpers_reuse_shared_rounding(value, digits, monkeypatch):
    import math
    from ardor.Plotting import FFD_Generator as generator
    from ardor.Utils import Utils
    from tdpy.formatting import round_to_significant_figures

    shared = Mock(wraps=round_to_significant_figures)
    monkeypatch.setattr(Utils, 'round_to_significant_figures', shared)
    monkeypatch.setattr(generator, 'round_to_significant_figures', shared)
    if value == 0:
        scaled_expected, direct_expected = 0.0, 0
    else:
        magnitude = int(math.floor(math.log10(abs(value))))
        factor = 10**(digits - 1 - magnitude)
        scaled_expected = round(value * factor) / factor
        direct_expected = round(value, -magnitude + (digits - 1))
    scaled_actual = Utils.round_to_sig_figs(value, digits)
    direct_actual = generator.round_to_sig_figs(value, digits)
    assert scaled_actual == scaled_expected and type(scaled_actual) is type(scaled_expected)
    assert direct_actual == direct_expected and type(direct_actual) is type(direct_expected)
    assert shared.call_count == 2
    assert shared.call_args_list[0].args == (value, digits)
    assert shared.call_args_list[0].kwargs == {'scaled': True}
    assert shared.call_args_list[1].args == (value, digits)
    assert shared.call_args_list[1].kwargs == {}


@pytest.mark.parametrize('value', [0, -0.0, 1.2345, -12.345, 1e20, np.float32(-.12345)])
@pytest.mark.parametrize('digits', [1, 2, 5])
def test_mle_significant_figures_reuse_shared_rounding(value, digits, monkeypatch):
    import math
    from ardor.Statistical_Tests import MLE
    from tdpy.formatting import round_to_significant_figures

    shared = Mock(wraps=round_to_significant_figures)
    monkeypatch.setattr(MLE, 'round_to_significant_figures', shared)
    if value == 0:
        expected = 0.0
    else:
        sign = 1 if value > 0 else -1
        magnitude = abs(value)
        expected = round(magnitude, digits - int(math.floor(math.log10(magnitude))) - 1) * sign
    actual = MLE.round_to_sf(value, digits)
    assert actual == expected and type(actual) is type(expected)
    assert np.signbit(actual) == np.signbit(expected)
    shared.assert_called_once_with(value, digits, separate_sign=True)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_von_mises_likelihood_uses_real_pdf_and_shared_reduction(dtype, monkeypatch):
    from scipy.stats import vonmises
    from ardor.Statistical_Tests import MLE
    from tdpy.statistics import negative_log_likelihood_from_density

    data = np.array([-.5, 0., .5], dtype=dtype)
    original = data.copy()
    density = vonmises.pdf(data, kappa=2., loc=.1)
    expected = -np.sum(np.log(density))
    shared = Mock(wraps=negative_log_likelihood_from_density)
    monkeypatch.setattr(MLE, 'negative_log_likelihood_from_density', shared)
    actual = MLE.VM_likelihood((.1, 2.), data)
    assert actual == expected and type(actual) is type(expected)
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], density)
    np.testing.assert_array_equal(data, original)


@pytest.mark.parametrize('kind', ['von_mises', 'cubic', 'uniform'])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('values', [[.25, .5, 1.], [0., .5, 1.], []])
def test_mle_reuses_negative_log_density_reduction(kind, dtype, values, monkeypatch):
    from ardor.Statistical_Tests import MLE
    from tdpy.statistics import negative_log_likelihood_from_density

    data = np.array([.1, .2], dtype=dtype)
    density = np.array(values, dtype=dtype)
    original = density.copy()
    shared = Mock(wraps=negative_log_likelihood_from_density)
    monkeypatch.setattr(MLE, 'negative_log_likelihood_from_density', shared)
    pdf = Mock(return_value=density)
    if kind == 'von_mises':
        monkeypatch.setattr(MLE, 'VM_pdf', pdf)
        arguments = (data, .2, 1.5)
        evaluate = lambda: MLE.VM_likelihood((.2, 1.5), data)
    elif kind == 'cubic':
        monkeypatch.setattr(MLE, 'cubic_pdf', pdf)
        arguments = (data, 3., .2, .1, 2., 4.)
        evaluate = lambda: MLE.cubic_likelihood((.2, 3.), data, .1, 2., 4.)
    else:
        monkeypatch.setattr(MLE.uniform, 'pdf', pdf)
        arguments = (data,)
        evaluate = lambda: MLE.null_likelihood(data)
    with np.errstate(divide='ignore', invalid='ignore'):
        expected = -np.sum(np.log(density))
        actual = evaluate()
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.signbit(actual) == np.signbit(expected)
    shared.assert_called_once_with(density)
    assert pdf.call_count == 1
    assert pdf.call_args.args[0] is arguments[0]
    assert pdf.call_args.args[1:] == arguments[1:]
    if kind == 'uniform':
        assert pdf.call_args.kwargs == {'loc': -np.pi, 'scale': 2*np.pi}
    else:
        assert not pdf.call_args.kwargs
    np.testing.assert_array_equal(density, original)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('values', [[.1, .2, .5], [-np.pi, 0., np.pi, 2*np.pi], [], [np.nan, .1]])
@pytest.mark.parametrize('masked', [False, True])
def test_uniform_null_likelihoods_share_interval_calculation(dtype, values, masked, monkeypatch):
    from scipy.stats import uniform
    from ardor.Statistical_Tests import MLE

    data = np.asarray(values, dtype=dtype)
    if masked:
        data = np.ma.array(data, mask=np.arange(data.size) == 1)
    original = data.copy()
    with np.errstate(divide='ignore', invalid='ignore'):
        expected = [-np.sum(np.log(uniform.pdf(data, loc=loc, scale=2*np.pi)))
                    for loc in (-np.pi, 0)]
    shared = Mock(wraps=MLE._uniform_null_likelihood)
    monkeypatch.setattr(MLE, '_uniform_null_likelihood', shared)
    with np.errstate(divide='ignore', invalid='ignore'):
        actual = [MLE.null_likelihood(data), MLE.null_likelihood_cubic(data)]
    for result, reference in zip(actual, expected):
        np.testing.assert_equal(result, reference)
        assert type(result) is type(reference)
        assert np.signbit(result) == np.signbit(reference)
    np.testing.assert_equal(data, original)
    assert shared.call_count == 2
    assert all(call.args[0] is data for call in shared.call_args_list)
    assert [call.args[1] for call in shared.call_args_list] == [-np.pi, 0]


@pytest.mark.parametrize(('function_name', 'origin'), [('null_likelihood', -np.pi), ('null_likelihood_cubic', 0)])
def test_uniform_null_likelihood_uses_current_scipy_binding(function_name, origin, monkeypatch):
    from ardor.Statistical_Tests import MLE

    data = np.array([.1, .2])
    density = np.array([.5, .25])
    pdf = Mock(return_value=density)
    monkeypatch.setattr(MLE.uniform, 'pdf', pdf)
    actual = getattr(MLE, function_name)(data)
    assert actual == -np.sum(np.log(density))
    pdf.assert_called_once()
    assert pdf.call_args.args[0] is data
    assert pdf.call_args.kwargs == {'loc': origin, 'scale': 2*np.pi}


@pytest.mark.parametrize('rad', [False, True])
def test_mle_likelihood_uses_shared_rounding(rad, monkeypatch):
    from ardor.Statistical_Tests import MLE
    from tdpy.formatting import round_to_significant_figures

    shared = Mock(wraps=round_to_significant_figures)
    monkeypatch.setattr(MLE, 'round_to_significant_figures', shared)
    monkeypatch.setattr(MLE, 'minimize', Mock(return_value=SimpleNamespace(x=np.array([.123456, 2.34567]), fun=1.)))
    monkeypatch.setattr(MLE, 'null_likelihood', Mock(return_value=3.))
    location, kappa, significance = MLE.VM_Unbinned_likelihood(np.array([.1, .2, .3]), rad=rad)
    raw_location = .123456 if rad else MLE.U.range_shift(.123456, -np.pi, np.pi, 0, 1)
    assert location == round_to_significant_figures(raw_location, 3, separate_sign=True)
    assert kappa == round_to_significant_figures(2.34567, 3, separate_sign=True)
    assert significance == 2.
    assert shared.call_count == 2


def test_flare_frequency_reuses_minutes_per_day(tmp_path, monkeypatch):
    from ardor.Plotting import FFD_Generator as generator
    from tdpy.time_units import minutes_per_day

    frame = pd.DataFrame({
        'Host_ID': ['target'] * 12,
        'Obs_Time': [2880] * 12,
        'Energy': np.geomspace(1e30, 1e32, 12),
        'dlogZ': [10.] * 12,
    })
    path = tmp_path / 'flares.csv'
    print(f'Writing to {path}...')
    frame.to_csv(path, index=False)
    original = path.read_bytes()
    monkeypatch.setattr(generator, 'minutes_per_day', lambda: float(24 * 60))
    expected = generator.FFD_Generator(path)
    shared = Mock(wraps=minutes_per_day)
    monkeypatch.setattr(generator, 'minutes_per_day', shared)
    actual = generator.FFD_Generator(path)

    for values, reference in zip(actual[:-1], expected[:-1]):
        np.testing.assert_array_equal(values, reference)
    pd.testing.assert_frame_equal(actual[-1], expected[-1])
    assert actual[-1]['N_flares'].tolist() == [12]
    assert path.read_bytes() == original
    shared.assert_called_once_with()


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('eccentricity', [0., .2, .7])
def test_spi_cubic_reuses_pericenter_preserving_probability(dtype, eccentricity, monkeypatch, capsys):
    from scipy.integrate import simpson
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation
    from tdpy.dynamics import pericenter_distance

    axis, eccentricity = dtype(1.7), dtype(eccentricity)
    period, location, ratio = dtype(2.), dtype(.3), dtype(.4)
    time = np.linspace(0., 2., 7, dtype=dtype)
    rotation_time = time + dtype(.25)
    distance = np.linspace(.7, 2.4, 7, dtype=dtype)
    originals = [values.copy() for values in (time, rotation_time, distance)]
    orbit = Mock(return_value=(time, distance, rotation_time))
    monkeypatch.setattr(simulation.OML, 'orbit_pos_v_time', orbit)
    assert simulation.pericenter_distance is pericenter_distance
    shared = Mock(wraps=pericenter_distance)
    monkeypatch.setattr(simulation, 'pericenter_distance', shared)
    original_probability = [(value / (axis * (1 - eccentricity)))**-3 for value in distance]
    phase = time / period
    normalized = original_probability / simpson(original_probability, x=phase, dx=.01)
    mixed = np.array(normalized) * ratio + np.ones(len(original_probability))
    expected = np.array(mixed / simpson(mixed, x=phase, dx=.01))

    actual_phase, actual_probability = simulation.SPI_Cubic(ratio, location, eccentricity, axis, period, length=7)

    np.testing.assert_array_equal(actual_phase, rotation_time / period)
    np.testing.assert_array_equal(actual_probability, expected)
    assert actual_probability.dtype == expected.dtype
    assert shared.call_count == len(distance)
    for call in shared.call_args_list:
        assert call.args[0] is axis and call.args[1] is eccentricity
    orbit.assert_called_once_with(period, eccentricity, axis, orbit_length=7, arg_periastron=location)
    assert capsys.readouterr().out == f'{simpson(expected, x=phase, dx=.01)}\n'
    for values, original in zip((time, rotation_time, distance), originals):
        np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize('fast', [False, True])
def test_flare_parameter_catalog_preserves_tess_epoch(tmp_path, monkeypatch, capsys, fast):
    import csv
    from ardor.Flares import allesfitter_priors as priors

    posterior = SimpleNamespace(
        posterior_params_median={'flare_tpeak_1': 1.25, 'flare_fwhm_1': .02, 'flare_ampl_1': .1},
        posterior_params_ll={'flare_tpeak_1': -.01, 'flare_fwhm_1': -.002, 'flare_ampl_1': -.01},
        posterior_params_ul={'flare_tpeak_1': .01, 'flare_fwhm_1': .002, 'flare_ampl_1': .01},
    )
    params = priors.param_unpacker(posterior)
    assert params[0]['epoch_BJD'] == [2457001.25, -.01, .01]
    assert priors.param_unpacker(posterior, time_const=100.)[0]['epoch_BJD'] == [101.25, -.01, .01]
    shared = Mock(wraps=priors.tess_bjd_reference)
    monkeypatch.setattr(priors, 'tess_bjd_reference', shared)
    output = str(tmp_path)
    path = tmp_path / 'Tier_3_Flare_Params.csv'

    priors.save_params_to_csv('Test', 7, params, 3., output, energy=[1., 2., 3.], fast=fast, sector=2)
    priors.save_params_to_csv('Test', 8, params, 4., output, energy=[1., 2., 3.], fast=fast, sector=2)

    assert shared.call_count == 2
    assert capsys.readouterr().out.splitlines() == [
        f'Reading from {path}...', f'Writing to {path}...', f'Writing to {path}...',
        f'Reading from {path}...', f'Writing to {path}...',
    ]
    print(f'Reading from {path}...')
    with path.open(newline='') as stream:
        rows = list(csv.reader(stream))
    assert len(rows) == 4
    assert len(rows[0]) == len(rows[1]) == 20
    assert rows[1] == ['--', '--', '--', '[d]', '[BJD]', '[d]', '[d]',
                       '[rel. flux]', '[rel. flux]', '[rel. flux]', '[d]', '[d]', '[d]',
                       '[erg]', '[erg]', '[erg]', '--', '--', '[min]', '--']
    for row, flare_number in zip(rows[2:], (7, 8), strict=True):
        assert row[:5] == ['Test', '2', str(flare_number), '1.25', '2457001.25']
        assert [float(value) for value in row[5:19]] == [
            -.01, .01, .1, -.01, .01, .02, -.002, .002, 1., 2., 3., 0.,
            3. if flare_number == 7 else 4., 0.,
        ]
        assert row[-1] == ('20-sec' if fast else '2-min')


def test_tess_bjd_reference_uses_tdpy():
    import subprocess
    import sys

    code = '''
import tdpy.astro
assert callable(tdpy.astro.tess_bjd_reference)
from ardor.Utils.Utils import tess_bjd_reference
assert tess_bjd_reference() == 2457000
assert isinstance(tess_bjd_reference(), int)
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('graphics', [False, True])
@pytest.mark.parametrize('periodogram', [False, True])
@pytest.mark.parametrize('plot_format', ['png', 'pdf'])
def test_transit_reconstruction_shares_existing_sequence(graphics, periodogram, plot_format, monkeypatch):
    from ardor.Flares import Flare

    mask = np.array([False, True, True])
    transits = object()
    curve = Mock()
    curve.__getitem__ = Mock(return_value=transits)
    original_segments = [{'time': np.array([1., 2.])}]
    detrended_segments = [{'detrended_flux': np.array([.9, 1.])}]
    result = (object(), object(), object())
    extract = Mock(return_value=original_segments)
    detrend = Mock(return_value=detrended_segments)
    plot = Mock()
    reconstruct = Mock(return_value=result)
    monkeypatch.setattr(Flare, 'extract_segments', extract)
    monkeypatch.setattr(Flare, 'detrend_segments', detrend)
    monkeypatch.setattr(Flare, 'plot_transit_detrending', plot)
    monkeypatch.setattr(Flare, 'reconstruct_lightcurve', reconstruct)
    actual = Flare._reconstruct_detrended_transits(curve, mask, graphics, 'target', 7, 101, periodogram,
                                                   typefileplot=plot_format)
    assert actual is result
    curve.__getitem__.assert_called_once_with(mask)
    extract.assert_called_once_with(transits)
    detrend.assert_called_once_with(original_segments, poly_order=4, sigma_clip=3)
    reconstruct.assert_called_once_with(curve, mask, detrended_segments, window_length=101,
                                        analyze_periodic_trend=periodogram)
    if graphics:
        plot.assert_called_once_with(curve, mask, original_segments, detrended_segments, 'target', 7,
                                     save_path=str(Path.cwd() / 'target_sector7_transit_detrending.png'),
                                     typefileplot=plot_format)
    else:
        plot.assert_not_called()


def test_reconstruct_lightcurve_preserves_input_and_returns_result():
    import lightkurve
    from ardor.Flares import Flare

    time = np.array([2459000., 2459001., 2459002., 2459003.])
    flux = np.array([1., .8, .9, 1.1])
    error = np.full(4, .01)
    curve = lightkurve.LightCurve(time=time, flux=flux.copy(), flux_err=error)
    mask = np.array([False, True, True, False])
    segments = [{'time': time[mask], 'flux': flux[mask], 'detrended_flux': np.array([.85, .95])}]
    reconstructed, trend, periodogram = Flare.reconstruct_lightcurve(
        curve, mask, segments, flatten_non_transits=False)
    np.testing.assert_array_equal(curve.flux.value, flux)
    np.testing.assert_allclose(reconstructed.flux.value, [1., 1., 1.1, 1.1])
    np.testing.assert_array_equal(reconstructed.flux_err.value, error)
    assert trend is None and periodogram is None


def test_reconstruct_lightcurve_rejects_segment_matching_non_transit():
    import lightkurve
    from ardor.Flares import Flare

    time = np.array([2459000., 2459001., 2459002., 2459003.])  # [BJD day]
    flux = np.array([1., .8, .9, 1.1])
    curve = lightkurve.LightCurve(time=time, flux=flux.copy(), flux_err=np.full(4, .01))
    mask = np.array([False, True, True, False])
    segment = {'time': np.array([time[1], time[3]]), 'flux': np.array([.8, 1.1]),
               'detrended_flux': np.array([.85, .95])}

    with pytest.raises(ValueError, match='outside the transit mask'):
        Flare.reconstruct_lightcurve(curve, mask, [segment], flatten_non_transits=False)

    np.testing.assert_array_equal(curve.time.value, time)
    np.testing.assert_array_equal(curve.flux.value, flux)


@pytest.mark.parametrize('separate_segments', [False, True])
def test_reconstruct_lightcurve_rejects_duplicate_nearest_cadence(separate_segments):
    import lightkurve
    from ardor.Flares import Flare

    time = np.array([2459000., 2459001., 2459002., 2459003.])
    flux = np.array([1., .8, .9, 1.1])
    error = np.full(4, .01)
    curve = lightkurve.LightCurve(time=time, flux=flux.copy(), flux_err=error)
    mask = np.array([False, True, True, False])
    segment = {'time': np.array([time[1] + .1, time[1] + .2]),
               'flux': np.array([.8, .9]), 'detrended_flux': np.array([.85, .95])}
    if separate_segments:
        segments = [{key: value[index:index + 1] for key, value in segment.items()} for index in range(2)]
    else:
        segments = [segment]

    with pytest.raises(ValueError, match='same cadence'):
        Flare.reconstruct_lightcurve(curve, mask, segments, flatten_non_transits=False)

    np.testing.assert_array_equal(curve.time.value, time)
    np.testing.assert_array_equal(curve.flux.value, flux)
    np.testing.assert_array_equal(curve.flux_err.value, error)


def test_reconstruct_lightcurve_rejects_unimplemented_periodogram_before_mutation():
    import lightkurve
    from ardor.Flares import Flare

    curve = lightkurve.LightCurve(time=[2459000., 2459001.], flux=[1., .9])
    with pytest.raises(NotImplementedError, match='Periodic trend analysis'):
        Flare.reconstruct_lightcurve(curve, np.array([False, True]), [], analyze_periodic_trend=True)
    np.testing.assert_array_equal(curve.flux.value, [1., .9])


@pytest.mark.parametrize('injection_enabled', [False, True])
def test_tier0_deep_transit_uses_real_reconstruction(injection_enabled, monkeypatch):
    from collections import namedtuple
    from astropy.time import Time
    from ardor.Flares import Flare

    time = Time(2459000. + np.arange(801) / 720., format='jd')
    period = .4
    epoch = time.value[100]
    phase = (time.value - epoch + period / 2) % period - period / 2
    flux = 1. + .002 * np.sin(np.arange(801) / 80.) - .05 * (np.abs(phase) < .025)
    error = np.full(801, .01)
    curve = namedtuple('ExtractedCurve', ['time', 'flux', 'error'])(time, flux, error)
    original_flux = flux.copy()
    generator = SimpleNamespace(random=Mock(side_effect=[.25] + [1.] * 300 + [0.] + [1.] * 300))
    injection = Flare.SPI.SPI_kappa_flare_injection
    injected_flux = []

    def capture_injection(*args):
        result = injection(*args)
        injected_flux.append(result[0].flux.copy())
        return result

    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: curve)
    monkeypatch.setattr(Flare.SPI.np.random, 'default_rng', lambda: generator)
    monkeypatch.setattr(Flare.SPI, 'FWHM_uniform', lambda rng: .01)
    monkeypatch.setattr(Flare.SPI, 'amp_log_normal', lambda rng: .1)
    monkeypatch.setattr(Flare.SPI, 'SPI_kappa_flare_injection', capture_injection)
    result = Flare.tier0('target-s0007-s_lc.fits', injection=injection_enabled, deep_transit=True,
                         host_name='target', manual_transit_solution=([period], [epoch], [1.2]), scale=101)
    expected_flux = injected_flux[0] if injection_enabled else original_flux
    np.testing.assert_array_equal(result.time, time.value)
    np.testing.assert_array_equal(np.asarray(result.flux), expected_flux)
    np.testing.assert_array_equal(curve.flux, expected_flux)
    np.testing.assert_array_equal(result.error, error)
    if injection_enabled:
        assert result.flux.value[300] > 1.05
    assert np.isfinite(result.detrended_flux).all()
    assert result.obs_time == 1602 and result.sector == 7 and result.LS_results is None


@pytest.mark.parametrize('mode', ['manual', 'catalog', 'toi'])
def test_tier0_injected_transit_uses_requested_ephemeris(mode, monkeypatch):
    from astropy.time import Time
    from ardor.Flares import Flare

    time = Time([2459000., 2459001., 2459002.], format='jd')
    flux = np.array([1., .9, 1.])
    error = np.full(3, .01)
    injected = SimpleNamespace(time=time, flux=flux, error=error)
    mask = np.array([False, True, False])
    curve = SimpleNamespace(time=time, flux=flux, flux_err=SimpleNamespace(value=error))
    curve.remove_nans = lambda: curve
    curve.create_transit_mask = Mock(return_value=mask)
    trend = SimpleNamespace(flux=np.ones(3))
    catalog = Mock(return_value={'periods': [2.], 'transit_mids': [2459001.], 'durations': [4.]})
    toi = Mock(return_value=([2.], [2459001.], [4.]))
    monkeypatch.setattr(Flare, 'lk', SimpleNamespace(LightCurve=lambda **kwargs: curve))
    monkeypatch.setattr(Flare.SPI, 'SPI_kappa_flare_injection', lambda *args: (injected, 1.))
    monkeypatch.setattr(Flare, 'Query_Transit_Solution', catalog)
    monkeypatch.setattr(Flare, 'Query_Transit_Solution_TOI', toi)
    monkeypatch.setattr(Flare, '_reconstruct_detrended_transits', lambda *args, typefileplot: (curve, trend, None))
    manual = ([2.], [2459001.], [4.]) if mode == 'manual' else None
    result = Flare.tier0('target-s0007-s_lc.fits', injection=True, deep_transit=True,
                         host_name='123', manual_transit_solution=manual, TOI_Bool=(mode == 'toi'))
    for actual, expected in zip(curve.create_transit_mask.call_args.args,
                                (np.array([2.]), np.array([2459001.]), np.array([4.]) / 24)):
        np.testing.assert_array_equal(actual, expected)
    assert catalog.call_count == int(mode == 'catalog')
    assert toi.call_count == int(mode == 'toi')
    np.testing.assert_array_equal(result.flux, flux)


@pytest.mark.parametrize('injection', [False, True])
@pytest.mark.parametrize('graphics', [False, True])
@pytest.mark.parametrize('plot_format', ['png', 'pdf'])
def test_tier0_routes_both_transit_branches_through_shared_sequence(injection, graphics, plot_format, monkeypatch):
    from ardor.Flares import Flare

    class TimeValues:
        def __init__(self, values):
            self.value = values

        def __len__(self):
            return len(self.value)

    class LightCurve:
        def __init__(self):
            self.time = TimeValues(np.array([1., 2., 3.]))
            self.flux = np.array([1., .9, 1.])
            self.flux_err = SimpleNamespace(value=np.full(3, .01))
            self.create_transit_mask = Mock(return_value=mask)

        def remove_nans(self):
            return self

        def __getitem__(self, selection):
            np.testing.assert_array_equal(selection, mask)
            return transit_data

    mask = np.array([False, True, False])
    transit_data = object()
    curve = LightCurve()
    trend = SimpleNamespace(flux=np.ones(3))
    periodogram = object()
    original_segments = [object()]
    detrended_segments = [object()]
    extract = Mock(return_value=original_segments)
    detrend = Mock(return_value=detrended_segments)
    plot = Mock()
    reconstruct = Mock(return_value=(curve, trend, periodogram))
    monkeypatch.setattr(Flare, 'lk', SimpleNamespace(LightCurve=lambda **kwargs: curve))
    monkeypatch.setattr(Flare, 'TESS_data_extract', lambda filename: (curve.time, curve.flux, curve.flux_err))
    injected = SimpleNamespace(time=curve.time, flux=curve.flux, error=curve.flux_err)
    monkeypatch.setattr(Flare.SPI, 'SPI_kappa_flare_injection', lambda *args: (injected, 1))
    monkeypatch.setattr(Flare, 'lk_detrend', lambda *args, **kwargs: (curve.flux, trend))
    monkeypatch.setattr(Flare, 'Query_Transit_Solution', lambda *args, **kwargs:
                        (np.array([2.]), np.array([3.]), np.array([4.])))
    monkeypatch.setattr(Flare, 'extract_segments', extract)
    monkeypatch.setattr(Flare, 'detrend_segments', detrend)
    monkeypatch.setattr(Flare, 'plot_transit_detrending', plot)
    monkeypatch.setattr(Flare, 'reconstruct_lightcurve', reconstruct)
    shared = Mock(wraps=Flare._reconstruct_detrended_transits)
    monkeypatch.setattr(Flare, '_reconstruct_detrended_transits', shared)
    arguments = dict(injection=injection, deep_transit=True, host_name='target',
                     manual_transit_solution=([2.], [3.], [4.]), graphics_tier0=graphics,
                     scale=101, LS_periodogram=True, typefileplot=plot_format)
    result = Flare.tier0('test-s0007-lc.fits', **arguments)
    assert result.LS_results is periodogram
    np.testing.assert_array_equal(result.flux, curve.flux)
    np.testing.assert_array_equal(result.detrended_flux, curve.flux)
    expected_duration = np.array([4.]) / 24 * (1. if injection else 1.01)
    for actual, expected in zip(curve.create_transit_mask.call_args.args,
                                (np.array([2.]), np.array([3.]), expected_duration)):
        np.testing.assert_array_equal(actual, expected)
    shared.assert_called_once_with(curve, mask, graphics, 'target', 7, 101, True, typefileplot=plot_format)
    extract.assert_called_once_with(transit_data)
    detrend.assert_called_once_with(original_segments, poly_order=4, sigma_clip=3)
    reconstruct.assert_called_once_with(curve, mask, detrended_segments, window_length=101,
                                        analyze_periodic_trend=True)
    assert plot.call_count == int(graphics)


@pytest.mark.parametrize('accepted', [False, True])
def test_flare_cutout_disables_gridlines(accepted, monkeypatch, tmp_path):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Flares import Flare

    time = np.array([-1., 0., 1., 2., 3.])  # [min]
    flux = np.array([1., 1.2, 1.1, 1.05, 1.])
    error = np.full(time.size, .01)
    captured = []

    def inspect_figure(*args, **kwargs):
        figure = plt.gcf()
        FigureCanvasAgg(figure).draw()
        axis = figure.axes[0]
        assert axis.get_xlabel() == 'Time from peak [minutes]'
        assert all(not tick.gridline.get_visible() for coord in (axis.xaxis, axis.yaxis)
                   for tick in (*coord.get_major_ticks(), *coord.get_minor_ticks()))
        np.testing.assert_array_equal(axis.lines[0].get_xdata(), time)
        np.testing.assert_array_equal(axis.lines[0].get_ydata(), flux)
        legend = axis.get_legend()
        assert legend.get_frame_on() and legend.get_frame().get_alpha() == 1.0
        assert type(legend.get_frame().get_boxstyle()).__name__ == 'Round'
        assert {text.get_text() for text in legend.get_texts()} == {
            'Data', 'Flare Peak', 'Exponential Fit' if accepted else 'Fit (Rejected)',
        }
        captured.append(args[0])

    monkeypatch.setitem(plt.rcParams, 'axes.grid', True)
    monkeypatch.setitem(plt.rcParams, 'axes.grid.which', 'both')
    monkeypatch.setitem(plt.rcParams, 'legend.frameon', False)
    monkeypatch.setitem(plt.rcParams, 'legend.fancybox', False)
    monkeypatch.setitem(plt.rcParams, 'legend.framealpha', .1)
    monkeypatch.setattr(plt, 'savefig', inspect_figure)
    Flare._plot_flare_cutout(time, flux, error, (-2., .1), 1, 3, .5, .9,
                             'target', 1, 7, False, tmp_path, 1., accepted=accepted)
    prefix = '' if accepted else 'rejected_'
    assert captured == [str(tmp_path / 'target' / f'{prefix}S7-Flare_1_plot.png')]


@pytest.mark.parametrize('accepted', [False, True])
@pytest.mark.parametrize('length_type', [int, np.uint64])
def test_flare_cutout_large_length_reaches_last_cadence(accepted, length_type, monkeypatch, tmp_path):
    import matplotlib.pyplot as plt
    from ardor.Flares import Flare

    time = np.array([-1., 0., 1., 2., 3.])
    flux = np.array([1., 1.2, 1.1, 1.05, 1.])
    captured = []

    def inspect_figure(*args, **kwargs):
        handles, labels = plt.gca().get_legend_handles_labels()
        label = 'Exponential Fit' if accepted else 'Fit (Rejected)'
        model = handles[labels.index(label)]
        captured.append(model.get_xdata())

    monkeypatch.setattr(plt, 'savefig', inspect_figure)
    length = length_type(np.iinfo(np.uint64).max)
    Flare._plot_flare_cutout(time, flux, np.full(time.size, .01), (-2., .1), 1, length,
                             .5, .9, 'target', 1, 7, False, tmp_path, 1., accepted=accepted)
    assert len(captured) == 1
    np.testing.assert_allclose(captured[0], np.linspace(time[1], time[-1], 100))


def test_tier2_plots_large_unsigned_flare_length(tmp_path, monkeypatch):
    import matplotlib.pyplot as plt
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed / 1440.,
        detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    endpoints = []

    def inspect_figure(*args, **kwargs):
        handles, labels = plt.gca().get_legend_handles_labels()
        endpoints.append(handles[labels.index('Exponential Fit')].get_xdata()[-1])

    monkeypatch.setattr(plt, 'savefig', inspect_figure)
    count, results = Flare.tier2(light_curve, [10], [np.uint64(np.iinfo(np.uint64).max)],
                                 output_dir=tmp_path, host_name='target', csv=False,
                                 extract_window=10, graphics_tier2=True)
    assert count == 1 and results['event_index'] == [10]
    assert len(endpoints) == 1
    assert endpoints[0] == pytest.approx((light_curve.time[19] - light_curve.time[10]) * 1440.)


@pytest.mark.parametrize('verbosity', ['0', '1'])
def test_flare_cutout_save_narration(verbosity, monkeypatch, tmp_path, capsys):
    from PIL import Image
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', verbosity)
    destination = tmp_path / 'target'
    destination.mkdir()
    time = np.array([-1., 0., 1., 2., 3.])  # [min]
    flux = np.array([1., 1.2, 1.1, 1.05, 1.])
    Flare._plot_flare_cutout(time, flux, np.full(time.size, .01), (-2., .1), 1, 3,
                             .5, .9, 'target', 1, 7, False, tmp_path, 1.)
    output = destination / 'S7-Flare_1_plot.png'
    assert capsys.readouterr().out == (f'Writing to {output}...\n' if verbosity == '1' else '')
    with Image.open(output) as image:
        assert image.format == 'PNG' and image.width > 0 and image.height > 0


@pytest.mark.parametrize('segment_count', [1, 3, 5])
@pytest.mark.parametrize('has_error', [False, True])
def test_transit_detrending_plot_preserves_tess_time_coordinates(segment_count, has_error, monkeypatch, tmp_path, capsys):
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    class LightCurve:
        def __init__(self, time, flux):
            self.time = SimpleNamespace(value=time)
            self.flux = flux

        def __getitem__(self, selection):
            return LightCurve(self.time.value[selection], self.flux[selection])

    time = np.array([2457000., 2457001., 2457002., 2457003.])  # [BJD day]
    flux = np.array([1., .9, .8, 1.])
    mask = np.array([False, True, True, False])
    curve = LightCurve(time, flux)
    segment = {'time': time[mask], 'flux': flux[mask]}
    if has_error:
        segment['error'] = np.full(mask.sum(), .01)
    detrended = Flare.detrend_segments([segment], poly_order=0)[0]
    shared = Mock(wraps=Flare.tess_bjd_reference)
    monkeypatch.setattr(Flare, 'tess_bjd_reference', shared)
    monkeypatch.setattr(Flare, 'reconstruct_lightcurve', lambda *args: (curve, None, None))
    monkeypatch.setattr(plt, 'show', lambda: None)
    monkeypatch.setitem(plt.rcParams, 'axes.grid', True)
    monkeypatch.setitem(plt.rcParams, 'axes.grid.which', 'both')
    figure = None
    try:
        output = tmp_path / 'transit.png' if segment_count == 1 else None
        Flare.plot_transit_detrending(curve, mask, [segment] * segment_count, [detrended] * segment_count,
                                      save_path=output)
        if output is not None:
            from PIL import Image
            assert capsys.readouterr().out == f'Writing to {output}...\n'
            with Image.open(output) as image:
                assert image.format == 'PNG' and image.width > 0 and image.height > 0
        figure = plt.gcf()
        np.testing.assert_array_equal(figure.axes[0].lines[0].get_xdata(), time - 2457000)
        np.testing.assert_array_equal(figure.axes[0].lines[1].get_xdata(), time[mask] - 2457000)
        np.testing.assert_array_equal(figure.axes[1].lines[0].get_xdata(), time[~mask] - 2457000)
        np.testing.assert_array_equal(figure.axes[1].lines[1].get_xdata(), time[mask] - 2457000)
        for line in figure.axes[2].lines:
            np.testing.assert_array_equal(line.get_xdata(), time[mask] - 2457000)
        assert len(figure.axes[2].containers) == 2
        assert all(container.has_yerr == has_error for container in figure.axes[2].containers)
        assert shared.call_count == 4 + 2 * segment_count
        canvas = FigureCanvasAgg(figure)
        canvas.draw()
        renderer = canvas.get_renderer()
        bounds = [axis.get_tightbbox(renderer) for axis in figure.axes]
        for axis in figure.axes:
            assert axis.get_xlabel() == 'Time (BJD - 2457000) [days]'
            assert all(not tick.gridline.get_visible() for coord in (axis.xaxis, axis.yaxis)
                       for tick in (*coord.get_major_ticks(), *coord.get_minor_ticks()))
            assert axis.get_legend().get_window_extent(renderer).x0 >= axis.bbox.x1
            assert axis.get_legend().get_frame().get_alpha() == 1.0
            assert type(axis.get_legend().get_frame().get_boxstyle()).__name__ == 'Round'
        for index, box in enumerate(bounds):
            assert box.x0 >= 0 and box.y0 >= 0
            assert box.x1 <= figure.bbox.width and box.y1 <= figure.bbox.height
            assert all(not box.overlaps(other) for other in bounds[index + 1:])
    finally:
        if figure is not None:
            plt.close(figure)


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.int64, np.uint64])
def test_flare_times_use_shared_integer_tess_reference(dtype):
    from ardor.Flares import Flare
    from tdpy.astro import tess_bjd_reference
    from tdpy.verbosity import print

    source = Path(Flare.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text(), filename=str(source))
    subtractions = [node for node in ast.walk(tree) if isinstance(node, ast.BinOp)
                    and isinstance(node.op, ast.Sub) and isinstance(node.right, ast.Call)
                    and isinstance(node.right.func, ast.Name) and node.right.func.id == 'tess_bjd_reference']
    assert len(subtractions) == 7
    time = np.array([2457000, 2457001, 2**53 + 1], dtype=dtype)  # [BJD day]
    original = time.copy()
    curve = SimpleNamespace(time=SimpleNamespace(value=time))
    assert Flare.tess_bjd_reference is tess_bjd_reference
    shared = Mock(wraps=tess_bjd_reference)
    namespace = {'original_lc': curve, 'transit_lc': curve, 'non_transit_lc': curve,
                 'reconstructed_transits': curve, 'orig_seg': {'time': time},
                 'detrend_seg': {'time': time}, 'norm_time': time, 'tess_bjd_reference': shared}
    for subtraction in subtractions:
        actual = eval(compile(ast.Expression(subtraction), str(source), 'eval'), namespace)
        np.testing.assert_array_equal(actual, time - 2457000)
        assert actual.dtype == (time - 2457000).dtype
    np.testing.assert_array_equal(time, original)
    assert shared.call_count == 7


@pytest.mark.parametrize('dtype', [np.float32, np.float64, np.int64, np.uint64])
def test_flare_plot_epoch_offsets_preserve_original_types(dtype):
    from ardor.Plotting import LC_Plotter

    source = Path(LC_Plotter.__file__)
    print(f'Reading from {source}...')
    tree = ast.parse(source.read_text())
    assignments = sorted((node for node in ast.walk(tree) if isinstance(node, ast.Assign)
                          and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
                  and node.targets[0].id == 'flare_epochs'
                  and any(isinstance(child, ast.Name) and child.id == 'tess_bjd_reference'
                      for child in ast.walk(node.value))), key=lambda node: node.lineno)
    assert len(assignments) == 2
    epochs = np.array([2457000, 2457001, 2**53 + 1], dtype=dtype)  # [BJD day]
    frame = pd.DataFrame({'Epoch_BJD': epochs})
    shared = Mock(wraps=LC_Plotter.tess_bjd_reference)
    namespace = {'host_flares': frame, 'tess_bjd_reference': shared}
    for assignment, offset in zip(assignments, (2457000, 2457000.0), strict=True):
        expected = frame['Epoch_BJD'].values - offset
        exec(compile(ast.Module(body=[assignment], type_ignores=[]), str(source), 'exec'), namespace)
        np.testing.assert_array_equal(namespace['flare_epochs'], expected)
        assert namespace['flare_epochs'].dtype == expected.dtype
    assert shared.call_count == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('period', [.1, 1., -1.])
def test_flare_phase_folder_preserves_epoch_first_arithmetic(dtype, period, monkeypatch):
    from ardor.Flares import Flare
    from ardor.Utils import Utils
    from tdpy.time_series import phase_from_epoch

    epoch = dtype(2459000.)  # [day]
    time = np.array([epoch - .5, epoch, epoch + .5], dtype=dtype)  # [day]
    expected = ((time - (epoch + period / 2)) % period) / period
    assert Flare.phase_from_epoch is Utils.phase_from_epoch is phase_from_epoch
    shared = Mock(wraps=Flare.phase_from_epoch)
    monkeypatch.setattr(Flare, 'phase_from_epoch', shared)
    actual = Flare.phase_folder(time, period, epoch)
    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
    shared.assert_called_once_with(time, period, epoch, shift_epoch_first=True)


@pytest.mark.parametrize('toi', [False, True])
def test_catalog_phases_share_fold_without_changing_boundaries(tmp_path, monkeypatch, capsys, toi):
    import ardor.Utils.Utils as utils

    catalog = tmp_path / 'flares.csv'
    epoch = 2459000.  # [day]
    times = [epoch - .5, np.nextafter(epoch - .5, -np.inf), epoch, epoch + .5]
    rows = ['Host_ID,Epoch_BJD,Energy', 'ignored metadata']
    rows.extend(f'TestStar,{float(time)!r},1e35' for time in times)
    rows.extend([f'TestStar,{epoch},1e34', f'OtherStar,{epoch},1e35'])
    print(f'Writing to {catalog}...')
    catalog.write_text('\n'.join(rows) + '\n')
    capsys.readouterr()
    parameters = {
        'included': {'period': 1., 'transit_epoch': epoch, 'peri_epoch': epoch + .25,
                     'comp_peri_epoch': epoch - .25, 'e': .5, 'a': .2},
        'excluded': {'period': 2., 'transit_epoch': epoch, 'peri_epoch': epoch,
                     'comp_peri_epoch': epoch, 'e': .1, 'a': .2},
    }
    query = Mock(return_value=parameters)
    phase = Mock(wraps=utils.phase_from_epoch)
    monkeypatch.setattr(utils, 'Query_Transit_Solution' if toi else 'Query_Planet_Parameters', query)
    monkeypatch.setattr(utils, 'phase_from_epoch', phase)
    monkeypatch.setenv('TDPY_VERBOSITY', '1')

    result = utils.return_phases(catalog, 'Test Star', TOI=toi)

    if toi:
        query.assert_called_once_with('Test Star', table='toi')
    else:
        query.assert_called_once_with('Test Star', compute_epoch=True, table='pscomppars')
    assert capsys.readouterr().out == f'Reading from {catalog}...\n'
    assert list(result) == ['included']
    selected = np.array(result['included']['epochs_BJD'])
    assert selected.size == len(times)
    for key, reference in [('transit_phases', epoch), ('periastron_phases', epoch + .25),
                           ('computed_periastron_phases', epoch - .25)]:
        expected = (((selected - reference + .5) % 1.) / 1.).tolist()
        assert isinstance(result['included'][key], list)
        np.testing.assert_array_equal(result['included'][key], expected)
    assert phase.call_count == 6


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('kind', ['kappa_curve', 'kappa_arrays', 'cubic'])
def test_spi_injection_reuses_epoch_first_phases(kind, dtype, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation
    from ardor.Utils.Utils import phase_from_epoch

    time = np.linspace(1000., 1010., 204, dtype=dtype)  # [day]
    flux = np.ones(time.size, dtype=dtype)
    original_time, original_flux = time.copy(), flux.copy()
    light_curve = SimpleNamespace(time=time, flux=flux)
    period = 0.75  # [day]
    phase_grid = np.linspace(0., 1., 11)
    random = Mock(side_effect=[.25] + [1.] * 4)
    phase = Mock(wraps=phase_from_epoch)
    nearest = Mock(wraps=simulation.find_nearest)
    assert simulation.U.phase_from_epoch is phase_from_epoch
    monkeypatch.setattr(simulation.U, 'phase_from_epoch', phase)
    monkeypatch.setattr(simulation, 'find_nearest', nearest)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=random))
    monkeypatch.setattr(simulation.np.random, 'random', random)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: light_curve)
    monkeypatch.setattr(simulation.Flare, 'tier0', lambda path: light_curve)
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones_like(phase_grid), phase_grid))

    if kind == 'kappa_curve':
        result, epoch = simulation.SPI_kappa_flare_injection('unused', 1., .5, period)
        assert result is light_curve
    elif kind == 'kappa_arrays':
        locations, result, epoch = simulation.SPI_kappa_flare_injection_arrays(time, flux, 1., .5, period)
        assert locations == [] and result is not flux
        np.testing.assert_array_equal(result, original_flux)
    else:
        result, epoch = simulation.SPI_cubic_flare_injection(
            'unused', None, SimpleNamespace(period=period), model=np.ones_like(phase_grid), phases=phase_grid)
        assert result is light_curve
    expected_epoch = .25 * period if kind == 'cubic' else time[0] + .25 * period
    assert epoch == expected_epoch
    expected = ((time - (expected_epoch + period / 2)) % period) / period
    np.testing.assert_array_equal([call.args[1] for call in nearest.call_args_list], expected[:4])
    phase.assert_called_once()
    assert phase.call_args.args[0] is time
    assert phase.call_args.args[1:] == (period, expected_epoch)
    assert phase.call_args.kwargs == {'shift_epoch_first': True}
    assert random.call_count == 5
    np.testing.assert_array_equal(time, original_time)
    np.testing.assert_array_equal(flux, original_flux)


@pytest.mark.parametrize(('location', 'previous', 'redraws'), [
    (300, [], []), (300, [200], []), (300, [400], []),
    (300, [300], [350, 600]), (300, [300, 600], [600, 300]),
    (300, [300, 1000], [300] * 10000),
])
def test_spi_redraw_helper_preserves_original_boundaries(location, previous, redraws):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    def original(start, prior, length, draw):
        counter = 0
        for earlier in prior:
            while start > earlier - 100 and start < earlier + 100 and counter < 10000:
                start = draw(50, length-50)
                counter += 1
        return start

    prior = list(previous)
    reference_draw = Mock(side_effect=redraws)
    shared_draw = Mock(side_effect=redraws)
    expected = original(location, prior, 1000, reference_draw)
    actual = simulation._redraw_nearby_flare_location(location, prior, 1000, shared_draw)

    assert actual == expected and type(actual) is type(expected)
    assert shared_draw.call_args_list == reference_draw.call_args_list
    assert prior == previous


@pytest.mark.parametrize('kind', ['geo', 'kappa_curve', 'kappa_arrays'])
def test_spi_nearby_flares_preserve_redraws_and_profiles(kind, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.linspace(0., 10., 1000)  # [day]
    flux = np.full(time.size, 2.)
    original = flux.copy()
    curve = SimpleNamespace(time=time, flux=flux)
    phase_grid = np.linspace(0., 1., 11)
    draws = ([] if kind == 'geo' else [.25]) + [1.] * 300 + [0.] + [1.] * 49 + [0.] + [1.] * 449
    random = Mock(side_effect=draws)
    redraw = Mock(side_effect=[300, 600])
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: curve)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=random, integers=redraw))
    monkeypatch.setattr(simulation.np.random, 'random', random)
    monkeypatch.setattr(simulation.np.random, 'randint', redraw)
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'FWHM_uniform', lambda *args: .05)
    monkeypatch.setattr(simulation, 'amp_log_normal', lambda *args: .1)

    if kind == 'geo':
        result, _ = simulation.SPI_Geo_flare_injection('unused', .75, .1, .2, 1., 0., 0.)
        actual = result.flux
    elif kind == 'kappa_curve':
        result, _ = simulation.SPI_kappa_flare_injection('unused', 1., .5, .75)
        actual = result.flux
    else:
        locations, actual, _ = simulation.SPI_kappa_flare_injection_arrays(time, flux, 1., .5, .75)
        assert locations == [300, 600]
        np.testing.assert_array_equal(flux, original)
    expected = original.copy()
    for location in (300, 600):
        baseline = expected[location-300:location+300].copy()
        normalized = baseline / np.median(baseline)
        flare = simulation.aflare.aflare1(time[location-300:location+300], time[location], .05, .1)
        expected[location-300:location+300] = np.median(baseline) * (normalized + flare)
    np.testing.assert_array_equal(actual, expected)
    assert random.call_count == len(draws)
    assert redraw.call_count == 2
    assert all(call.args == (50, 950) for call in redraw.call_args_list)


@pytest.mark.parametrize('kind', ['kappa_curve', 'kappa_arrays', 'cubic'])
def test_spi_injection_phase_reuse_preserves_real_flare(kind, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation
    from ardor.Utils.Utils import phase_from_epoch

    time = np.linspace(0., 10., 1000)  # [day]
    phase_grid = np.linspace(0., 1., 11)
    period = 0.75  # [day]
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'FWHM_uniform', lambda *args: .05)
    monkeypatch.setattr(simulation, 'amp_log_normal', lambda *args: .1)

    def run(phase_function):
        random = Mock(side_effect=[.25] + [1.] * 300 + [0.] + [1.] * 499)
        light_curve = SimpleNamespace(time=time.copy(), flux=np.full(time.size, 2.))
        monkeypatch.setattr(simulation.U, 'phase_from_epoch', phase_function)
        monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=random))
        monkeypatch.setattr(simulation.np.random, 'random', random)
        monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: light_curve)
        monkeypatch.setattr(simulation.Flare, 'tier0', lambda path: light_curve)
        if kind == 'kappa_curve':
            curve, epoch = simulation.SPI_kappa_flare_injection('unused', 1., .5, period)
            result = curve.flux
        elif kind == 'kappa_arrays':
            locations, result, epoch = simulation.SPI_kappa_flare_injection_arrays(
                light_curve.time, light_curve.flux, 1., .5, period)
            assert locations == [300]
            np.testing.assert_array_equal(light_curve.flux, np.full(time.size, 2.))
        else:
            curve, epoch = simulation.SPI_cubic_flare_injection(
                'unused', None, SimpleNamespace(period=period), model=np.ones_like(phase_grid), phases=phase_grid)
            result = curve.flux
        assert random.call_count == 801
        return result.copy(), epoch

    expected, expected_epoch = run(
        lambda values, period_value, epoch, *, shift_epoch_first:
        ((values - (epoch + period_value / 2)) % period_value) / period_value)
    shared = Mock(wraps=phase_from_epoch)
    actual, epoch = run(shared)

    np.testing.assert_array_equal(actual, expected)
    assert epoch == expected_epoch and np.count_nonzero(actual > 2.) > 1
    shared.assert_called_once()
    assert shared.call_args.kwargs == {'shift_epoch_first': True}


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_geo_flare_injection_reuses_phase_folder(dtype, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.linspace(1000., 1010., 204, dtype=dtype)  # [day]
    light_curve = SimpleNamespace(time=time, flux=np.ones(time.size))
    period = 0.75  # [day]
    epoch = time[len(time) // 2]
    expected = ((time - (epoch + period / 2)) % period) / period
    phase_grid = np.linspace(0., 1., 11)
    phase_folder = Mock(wraps=simulation.Flare.phase_folder)
    nearest = Mock(wraps=simulation.find_nearest)
    monkeypatch.setattr(simulation.Flare, 'phase_folder', phase_folder)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: light_curve)
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'find_nearest', nearest)
    monkeypatch.setattr(simulation.np.random, 'random', lambda: 1.)

    actual, actual_epoch = simulation.SPI_Geo_flare_injection('unused', period, .1, .2, 1., 0., 0.)

    assert actual is light_curve and actual_epoch == epoch
    phase_folder.assert_called_once()
    assert phase_folder.call_args.args[0] is time
    assert phase_folder.call_args.args[1:] == (period, epoch)
    np.testing.assert_array_equal([call.args[1] for call in nearest.call_args_list], expected[:4])
    np.testing.assert_array_equal(light_curve.flux, np.ones(time.size))


def test_geo_flare_injection_preserves_real_flare_profile(monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.linspace(0., 10., 1000)  # [day]
    light_curve = SimpleNamespace(time=time, flux=np.full(time.size, 2.))
    period = 0.75  # [day]
    width = 0.05  # [day]
    amplitude = 0.1
    expected_flux = light_curve.flux.copy()
    expected_flux[:600] = 2 * (1 + simulation.aflare.aflare1(time[:600], time[300], width, amplitude))
    random = Mock(side_effect=[1.] * 300 + [0.] + [1.] * 499)
    phase_folder = Mock(wraps=simulation.Flare.phase_folder)
    original_normalization = simulation.U.normalize_by_median
    baselines = []
    def capture_normalization(values):
        baselines.append(values.copy())
        return original_normalization(values)
    normalization = Mock(side_effect=capture_normalization)
    monkeypatch.setattr(simulation.Flare, 'phase_folder', phase_folder)
    monkeypatch.setattr(simulation.U, 'normalize_by_median', normalization)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: light_curve)
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones(11), np.linspace(0., 1., 11)))
    monkeypatch.setattr(simulation.np.random, 'random', random)
    monkeypatch.setattr(simulation, 'FWHM_uniform', lambda: width)
    monkeypatch.setattr(simulation, 'amp_log_normal', lambda: amplitude)

    actual, epoch = simulation.SPI_Geo_flare_injection('unused', period, .1, .2, 1., 0., 0.)

    assert actual is light_curve and epoch == time[500]
    assert random.call_count == 800
    normalization.assert_called_once()
    np.testing.assert_array_equal(baselines[0], np.full(600, 2.))
    phase_folder.assert_called_once()
    np.testing.assert_array_equal(actual.flux, expected_flux)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('eccentricity', [0., 0.3, 0.9])
def test_flare_polar_orbit_uses_shared_separation_with_phase_shift(dtype, eccentricity, monkeypatch):
    from ardor.Plotting import Orbital_Flare_Hist

    shared = Mock(wraps=Orbital_Flare_Hist.r_orbit)
    monkeypatch.setattr(Orbital_Flare_Hist, 'r_orbit', shared)
    theta = np.array([0., np.pi / 2, np.pi, 2 * np.pi], dtype=dtype)  # [rad]
    semi_major_axis = 0.065  # [AU]
    expected = semi_major_axis * (1 - eccentricity**2) / (1 + eccentricity * np.cos(theta + np.pi))
    actual = Orbital_Flare_Hist.orbit_pos(eccentricity, semi_major_axis, theta)

    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
    shared.assert_called_once()
    assert shared.call_args.args[:2] == (semi_major_axis, eccentricity)
    np.testing.assert_array_equal(shared.call_args.args[2], theta + np.pi)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_flare_period_to_axis_preserves_rounded_constants(dtype, scalar, monkeypatch):
    from ardor.Plotting import Orbital_Flare_Hist
    from tdpy.astro import days_to_seconds

    radius = np.array([0.6, 1.0, 1.5], dtype=dtype)  # [R_sun]
    period = np.array([2.0, 5.0, 20.0], dtype=dtype)  # [day]
    if scalar:
        radius, period = radius[0], period[0]
    mass = Mock(wraps=Orbital_Flare_Hist.rounded_solar_mass_kg)
    axis = Mock(wraps=Orbital_Flare_Hist.rounded_astronomical_unit_m)
    gravity = Mock(wraps=Orbital_Flare_Hist.rounded_gravitational_constant_si)
    assert Orbital_Flare_Hist.days_to_seconds is days_to_seconds
    conversion = Mock(wraps=days_to_seconds)
    shared = Mock(wraps=Orbital_Flare_Hist.semimajor_axis_from_gravitational_parameter)
    monkeypatch.setattr(Orbital_Flare_Hist, 'rounded_solar_mass_kg', mass)
    monkeypatch.setattr(Orbital_Flare_Hist, 'rounded_astronomical_unit_m', axis)
    monkeypatch.setattr(Orbital_Flare_Hist, 'rounded_gravitational_constant_si', gravity)
    monkeypatch.setattr(Orbital_Flare_Hist, 'days_to_seconds', conversion)
    monkeypatch.setattr(Orbital_Flare_Hist, 'semimajor_axis_from_gravitational_parameter', shared)
    expected = (((period * 24 * 60 * 60)**2 * 6.67e-11 * 1.989e30 * radius**(5 / 4))
                / (4 * np.pi**2))**(1 / 3) / 1.496e11

    actual = Orbital_Flare_Hist.a_from_period(radius, period)

    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    mass.assert_called_once_with()
    axis.assert_called_once_with()
    gravity.assert_called_once_with()
    conversion.assert_called_once_with(period, via_minutes=True)
    assert shared.call_count == 1
    assert shared.call_args.args[0] == 6.67e-11
    np.testing.assert_array_equal(shared.call_args.args[1], period * 24 * 60 * 60)
    assert shared.call_args.kwargs['period_squared_first'] is True
    assert shared.call_args.kwargs['parameter_factors'][0] == 1.989e30
    np.testing.assert_array_equal(shared.call_args.kwargs['parameter_factors'][1], radius**(5 / 4))


@pytest.mark.parametrize('use_series', [False, True])
@pytest.mark.parametrize('flare_length', [3, 5, 15])
def test_flare_decay_fit_reuses_normalized_residual_sum(use_series, flare_length, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.statistics import sum_squared_normalized_residuals

    time = np.linspace(0., 4., 25)  # [day]
    flux = 1. + 2. * np.exp(-time)
    error = np.linspace(.01, .02, time.size)
    if use_series:
        flux = pd.Series(flux, index=np.arange(100, 125))
        error = pd.Series(error, index=np.arange(100, 125))
    assert Flare.sum_squared_normalized_residuals is sum_squared_normalized_residuals
    original = lambda residual, uncertainty: np.sum((residual / uncertainty)**2)
    monkeypatch.setattr(Flare, 'sum_squared_normalized_residuals', original)
    expected = Flare._fit_flare_decay(time, flux, error, 2, flare_length)
    shared = Mock(wraps=sum_squared_normalized_residuals)
    monkeypatch.setattr(Flare, 'sum_squared_normalized_residuals', shared)
    actual = Flare._fit_flare_decay(time, flux, error, 2, flare_length)
    for observed, reference in zip(actual, expected):
        np.testing.assert_array_equal(observed, reference)
        assert type(observed) is type(reference)
    shared.assert_called_once()


@pytest.mark.parametrize('flare_length, expected_samples', [
    (3, 3), (4, 4), (5, 5), (6, 10), (14, 10),
    (15, 15), (999, 15), (1000, 15), (1001, 15),
])
def test_flare_decay_fit_sample_count_by_length(flare_length, expected_samples, monkeypatch):
    from ardor.Flares import Flare

    time = np.arange(20., dtype=float)
    flux = 1. + np.exp(-time / 4.)
    error = np.full(time.size, .02)
    fit = Mock(wraps=Flare.curve_fit)
    monkeypatch.setattr(Flare, 'curve_fit', fit)
    Flare._fit_flare_decay(time, flux, error, 0, flare_length)
    assert len(fit.call_args.args[1]) == expected_samples


@pytest.mark.parametrize('flare_length', [15, 1000])
@pytest.mark.parametrize('sample_count', [6, 10, 15])
def test_flare_decay_fit_uses_available_samples_for_statistics(sample_count, flare_length):
    from scipy.stats import linregress
    from ardor.Flares import Flare

    time = np.arange(sample_count, dtype=float)
    flux = 1. + np.exp(-time / 4.) + .005 * np.sin(time)
    error = np.full(sample_count, .02)
    chi_squared, parameters, r_squared, flux_min = Flare._fit_flare_decay(
        time, flux, error, 0, flare_length,
    )
    log_flux = np.log(flux - flux_min)
    log_error = np.hypot(error, error[-1]) / (flux - flux_min * .999)
    expected = np.sum(((log_flux - Flare.linear(time, *parameters)) / log_error)**2) / (sample_count - 2)
    assert chi_squared == pytest.approx(expected)
    expected_r_squared = linregress(time[:10], log_flux[:10]).rvalue**2 if sample_count >= 10 else 0.
    assert r_squared == pytest.approx(expected_r_squared)


def test_flare_decay_fit_rejects_too_few_samples():
    from ardor.Flares import Flare

    with pytest.raises(ValueError, match='at least three'):
        Flare._fit_flare_decay(np.arange(2.), np.array([2., 1.]), np.full(2, .02), 0, 15)


@pytest.mark.parametrize('bad_error', [0., -.02, np.nan, np.inf, np.ma.masked])
@pytest.mark.parametrize('bad_index', [0, 14])
def test_flare_decay_fit_and_tier2_reject_invalid_uncertainties(bad_error, bad_index):
    from ardor.Flares import Flare

    elapsed_minutes = np.arange(15.)
    flux = 1. + .2 * np.exp(-elapsed_minutes / 4.)
    error = np.ma.array(np.full(15, .02))
    error[bad_index] = bad_error
    light_curve = SimpleNamespace(
        time=2457000. + elapsed_minutes / 1440., detrended_flux=flux,
        error=error, sector=1, fast_bool=False,
    )

    with pytest.raises(ValueError, match='finite positive uncertainties'):
        Flare._fit_flare_decay(elapsed_minutes, flux, error, 0, 15)
    count, results = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)
    assert count == 0
    assert results['chi_square'] == []


def test_flare_decay_fit_rejects_complex_uncertainties():
    from ardor.Flares import Flare

    time = np.arange(15.)
    flux = 1. + .2 * np.exp(-time / 4.)
    error = np.full(15, .02 + 0.j)
    with pytest.raises(ValueError, match='finite positive uncertainties'):
        Flare._fit_flare_decay(time, flux, error, 0, 15)


def test_flare_decay_fit_preserves_unmasked_uncertainties():
    from ardor.Flares import Flare

    time = np.arange(15.)
    flux = 1. + .2 * np.exp(-time / 4.)
    error = np.full(15, .02)
    masked_error = np.ma.array(error.copy(), mask=np.zeros(15, dtype=bool))
    expected = Flare._fit_flare_decay(time, flux, error, 0, 15)
    actual = Flare._fit_flare_decay(time, flux, masked_error, 0, 15)
    for observed, reference in zip(actual, expected):
        np.testing.assert_array_equal(observed, reference)
    np.testing.assert_array_equal(masked_error.data, error)
    assert not np.any(masked_error.mask)


@pytest.mark.parametrize('bad_index,expected_count', [(0, 0), (12, 0), (39, 1)])
def test_tier2_does_not_save_masked_cutout_uncertainties(bad_index, expected_count, tmp_path):
    from ardor.Flares import Flare

    time = np.arange(40.)
    flux = 1. + .2 * np.exp(-np.maximum(time - 10., 0.) / 4.)
    mask = np.zeros(40, dtype=bool)
    mask[bad_index] = True
    error = np.ma.array(np.full(40, .02), mask=mask.copy())
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=error, sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10)
    assert count == expected_count
    assert len(results['event_index']) == expected_count
    cutout = tmp_path / 'target' / 'S1-Flare_1.csv'
    assert cutout.exists() == bool(expected_count)
    if expected_count:
        np.testing.assert_array_equal(np.loadtxt(cutout, delimiter=',')[:, 2], np.full(20, .02))
    np.testing.assert_array_equal(error.data, np.full(40, .02))
    np.testing.assert_array_equal(error.mask, mask)


@pytest.mark.parametrize('bad_error', [0., -.02, np.nan, np.inf])
@pytest.mark.parametrize('bad_index,expected_count', [(0, 0), (12, 0), (39, 1)])
@pytest.mark.parametrize('graphics', [False, True])
def test_tier2_does_not_save_invalid_cutout_uncertainties(bad_error, bad_index, expected_count, graphics, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    plot = Mock()
    monkeypatch.setattr(Flare, '_plot_flare_cutout', plot)
    time = np.arange(40.)
    flux = 1. + .2 * np.exp(-np.maximum(time - 10., 0.) / 4.)
    error = np.full(40, .02)
    error[bad_index] = bad_error
    original_error = error.copy()
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=error, sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10, graphics_tier2=graphics)
    assert count == expected_count
    assert len(results['event_index']) == expected_count
    cutout = tmp_path / 'target' / 'S1-Flare_1.csv'
    assert cutout.exists() == bool(expected_count)
    if expected_count:
        np.testing.assert_array_equal(np.loadtxt(cutout, delimiter=',')[:, 2], np.full(20, .02))
    assert plot.call_count == expected_count * graphics
    np.testing.assert_array_equal(error, original_error)


def test_tier2_does_not_save_complex_cutout_uncertainties(tmp_path):
    from ardor.Flares import Flare

    time = np.arange(40.)
    flux = 1. + .2 * np.exp(-np.maximum(time - 10., 0.) / 4.)
    error = np.full(40, .02 + 0.j)
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=error, sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10)
    assert count == 0
    assert results['event_index'] == []
    assert not (tmp_path / 'target' / 'S1-Flare_1.csv').exists()


@pytest.mark.parametrize('bad_flux', [np.nan, np.inf, -np.inf])
@pytest.mark.parametrize('bad_index,expected_count', [(0, 0), (12, 0), (39, 1)])
def test_tier2_does_not_save_nonfinite_cutout_flux(bad_flux, bad_index, expected_count, tmp_path):
    from ardor.Flares import Flare

    time = np.arange(40.)
    flux = 1. + .2 * np.exp(-np.maximum(time - 10., 0.) / 4.)
    flux[bad_index] = bad_flux
    original = flux.copy()
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10)
    assert count == expected_count
    assert len(results['event_index']) == expected_count
    cutout = tmp_path / 'target' / 'S1-Flare_1.csv'
    assert cutout.exists() == bool(expected_count)
    if expected_count:
        assert np.isfinite(np.loadtxt(cutout, delimiter=',')).all()
    np.testing.assert_array_equal(flux, original)


@pytest.mark.parametrize('imaginary', [0., 0.1])
def test_tier2_does_not_save_complex_cutout_flux(imaginary, tmp_path):
    from ardor.Flares import Flare

    time = np.arange(40.)
    flux = (1. + .2 * np.exp(-np.maximum(time - 10., 0.) / 4.)).astype(complex)
    flux[0] += imaginary * 1j
    original = flux.copy()
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=tmp_path,
                                 host_name='target', extract_window=10)
    assert count == 0 and results['event_index'] == []
    assert not (tmp_path / 'target' / 'S1-Flare_1.csv').exists()
    np.testing.assert_array_equal(flux, original)


@pytest.mark.parametrize('window', [0, -1, 1.5, np.nan, True, np.bool_(False), np.ma.masked, '10'])
def test_tier2_rejects_invalid_extract_window_before_output(window, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed / 1440.,
        detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    fit = Mock()
    monkeypatch.setattr(Flare, '_fit_flare_decay', fit)
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='extract_window must be a positive integer'):
        Flare.tier2(light_curve, [10], [5], output_dir=output, extract_window=window)
    fit.assert_not_called()
    assert not output.exists()


@pytest.mark.parametrize('window', [10, np.int64(10), np.uint64(10)])
def test_tier2_accepts_integer_extract_window(window):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed / 1440.,
        detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    count, results = Flare.tier2(light_curve, [10], [5], output_dir=None, csv=False,
                                 extract_window=window)
    assert count == 1 and results['event_index'] == [10]


@pytest.mark.parametrize('bad_index', [4, 10, 39])
def test_tier2_rejects_masked_time_before_output(bad_index, tmp_path):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    values = 2457000. + elapsed / 1440.
    mask = np.zeros(40, dtype=bool)
    mask[bad_index] = True
    time = np.ma.array(values.copy(), mask=mask.copy())
    light_curve = SimpleNamespace(
        time=time, detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='time must not contain masked samples'):
        Flare.tier2(light_curve, [10], [5], output_dir=output, extract_window=10)
    assert not output.exists()
    np.testing.assert_array_equal(time.data, values)
    np.testing.assert_array_equal(time.mask, mask)


@pytest.mark.parametrize('bad_value', [np.nan, np.inf, -np.inf, 1. + 0.j])
@pytest.mark.parametrize('bad_index', [4, 10, 39])
def test_tier2_rejects_nonreal_or_nonfinite_time_before_output(bad_value, bad_index, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    time = (2457000. + elapsed / 1440.).astype(complex if np.iscomplexobj(bad_value) else float)
    time[bad_index] = bad_value
    original = time.copy()
    light_curve = SimpleNamespace(
        time=time, detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    monkeypatch.setattr(Flare, '_fit_flare_decay', lambda *args: (0., (-1., 1.), 1., 1.))
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='time must contain only finite real values'):
        Flare.tier2(light_curve, [10], [5], output_dir=output, extract_window=10)
    assert not output.exists()
    np.testing.assert_array_equal(time, original)


@pytest.mark.parametrize('bad_index', [4, 10, 39])
@pytest.mark.parametrize('offset', [0., -1.])
def test_tier2_rejects_nonincreasing_time_before_output(bad_index, offset, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    time = 2457000. + elapsed / 1440.
    time[bad_index] = time[bad_index - 1] + offset / 1440.
    original = time.copy()
    light_curve = SimpleNamespace(
        time=time, detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    fit = Mock(return_value=(0., (-1., 1.), 1., 1.))
    monkeypatch.setattr(Flare, '_fit_flare_decay', fit)
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='time must be strictly increasing'):
        Flare.tier2(light_curve, [10], [5], output_dir=output, extract_window=10)
    fit.assert_not_called()
    assert not output.exists()
    np.testing.assert_array_equal(time, original)


def test_tier2_accepts_unmasked_time_container():
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    values = 2457000. + elapsed / 1440.
    flux = 1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.)
    error = np.full(40, .02)
    light_curve = SimpleNamespace(time=values, detrended_flux=flux, error=error,
                                  sector=1, fast_bool=False)
    expected = Flare.tier2(light_curve, [10], [5], output_dir=None, csv=False, extract_window=10)
    masked_time = np.ma.array(values.copy(), mask=np.zeros(40, dtype=bool))
    light_curve.time = masked_time
    actual = Flare.tier2(light_curve, [10], [5], output_dir=None, csv=False, extract_window=10)
    assert expected[0] == 1
    assert actual == expected
    np.testing.assert_array_equal(masked_time.data, values)
    assert not np.any(masked_time.mask)


@pytest.mark.parametrize('field', ['time', 'detrended_flux', 'error'])
@pytest.mark.parametrize('shape', [(39,), (41,), (40, 1)])
def test_tier2_rejects_misaligned_light_curve_before_output(field, shape, tmp_path, monkeypatch):
    from ardor.Flares import Flare

    elapsed = np.arange(40.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed / 1440.,
        detrended_flux=1. + .2 * np.exp(-np.maximum(elapsed - 10., 0.) / 4.),
        error=np.full(40, .02), sector=1, fast_bool=False,
    )
    setattr(light_curve, field, np.ones(shape))
    original = getattr(light_curve, field).copy()
    fit = Mock(return_value=(0., (-1., 1.), 1., 1.))
    monkeypatch.setattr(Flare, '_fit_flare_decay', fit)
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='one-dimensional.*same length'):
        Flare.tier2(light_curve, [10], [5], output_dir=output)
    fit.assert_not_called()
    assert not output.exists()
    np.testing.assert_array_equal(getattr(light_curve, field), original)


@pytest.mark.parametrize('bad_index', [4, 19])
def test_tier2_rejects_masked_flux_before_output(bad_index, tmp_path):
    from ardor.Flares import Flare

    time = np.arange(20.)
    data = 1. + .2 * np.exp(-time / 4.)
    mask = np.zeros(20, dtype=bool)
    mask[bad_index] = True
    flux = np.ma.array(data.copy(), mask=mask.copy())
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=flux,
        error=np.full(20, .02), sector=1, fast_bool=False,
    )
    output = tmp_path / 'output'
    with pytest.raises(ValueError, match='detrended flux must not contain masked samples'):
        Flare.tier2(light_curve, [0], [15], output_dir=output)
    assert not output.exists()
    np.testing.assert_array_equal(flux.data, data)
    np.testing.assert_array_equal(flux.mask, mask)


def test_tier2_preserves_unmasked_flux_container():
    from ardor.Flares import Flare

    time = np.arange(15.)
    data = 1. + .2 * np.exp(-time / 4.)
    light_curve = SimpleNamespace(
        time=2457000. + time / 1440., detrended_flux=data,
        error=np.full(15, .02), sector=1, fast_bool=False,
    )
    expected = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)
    light_curve.detrended_flux = np.ma.array(data.copy(), mask=np.zeros(15, dtype=bool))
    actual = Flare.tier2(light_curve, [0], [15], output_dir=None, csv=False)
    assert actual == expected
    np.testing.assert_array_equal(light_curve.detrended_flux.data, data)
    assert not np.any(light_curve.detrended_flux.mask)


@pytest.mark.parametrize('flare_length', [15, 1000])
@pytest.mark.parametrize('cutoff,expected_count', [(.5, 0), (2., 1)])
def test_tier2_uses_truncated_fit_statistics_for_acceptance(cutoff, expected_count, flare_length):
    from ardor.Flares import Flare

    elapsed_minutes = np.arange(6.)
    light_curve = SimpleNamespace(
        time=2457000. + elapsed_minutes / 1440.,
        detrended_flux=1. + np.exp(-elapsed_minutes / 4.) + .005 * np.sin(elapsed_minutes),
        error=np.full(6, .02), fast_bool=False, sector=1,
    )
    count, results = Flare.tier2(
        light_curve, [0], [flare_length], chi_square_cutoff=cutoff, output_dir=None, csv=False,
    )

    assert count == expected_count
    assert len(results['chi_square']) == expected_count
    if expected_count:
        assert results['chi_square'][0] == pytest.approx(.9258239074, rel=1.e-6)


@pytest.mark.parametrize('use_series', [False, True])
@pytest.mark.parametrize('flare_length', [5, 15])
def test_flare_decay_fit_reuses_pairwise_quadrature(use_series, flare_length, monkeypatch):
    from ardor.Flares import Flare
    from tdpy.numerics import quadrature_pair

    time = np.linspace(0., 4., 25)  # [day]
    flux = 1. + 2. * np.exp(-time)
    error = np.linspace(.01, .02, time.size)
    if use_series:
        flux = pd.Series(flux, index=np.arange(100, 125))
        error = pd.Series(error, index=np.arange(100, 125))
    assert Flare.quadrature_pair is quadrature_pair
    original = lambda first, second: np.sqrt(first**2 + second**2)
    monkeypatch.setattr(Flare, 'quadrature_pair', original)
    expected = Flare._fit_flare_decay(time, flux, error, 2, flare_length)
    shared = Mock(wraps=quadrature_pair)
    monkeypatch.setattr(Flare, 'quadrature_pair', shared)
    actual = Flare._fit_flare_decay(time, flux, error, 2, flare_length)
    for observed, reference in zip(actual, expected):
        np.testing.assert_array_equal(observed, reference)
    shared.assert_called_once()
    fit_error, last_error = shared.call_args.args
    assert last_error == (fit_error.iloc[-1] if use_series else fit_error[-1])


@pytest.mark.parametrize('flatten', [False, True])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_reconstructed_transits_use_shared_nearest_times(flatten, dtype, monkeypatch):
    from ardor.Flares import Flare

    class LightCurve:
        def __init__(self, time, flux, error):
            self.time = SimpleNamespace(value=time)
            self.flux = flux
            self.flux_err = error

        def __getitem__(self, selection):
            return LightCurve(self.time.value[selection], self.flux[selection], self.flux_err[selection])

        def flatten(self, window_length, return_trend):
            assert window_length == 5 and return_trend
            return LightCurve(self.time.value, self.flux * 2, self.flux_err), 'trend'

    time = np.array([0., 1., 2., 3.], dtype=dtype)  # [day]
    flux = np.array([10., 5., 6., 30.], dtype=dtype)
    error = np.full(4, .1, dtype=dtype)
    mask = np.array([False, True, True, False])
    segment = {'time': np.array([1.5, 2.], dtype=dtype),
               'flux': np.array([5., 6.], dtype=dtype),
               'detrended_flux': np.array([.5, 1.5], dtype=dtype)}
    constructor = Mock()
    nearest = Mock(wraps=Flare.find_nearest_index)
    monkeypatch.setattr(Flare, 'lk', SimpleNamespace(LightCurve=constructor))
    monkeypatch.setattr(Flare, 'find_nearest_index', nearest)

    Flare.reconstruct_lightcurve(LightCurve(time, flux, error), mask, [segment],
                                 flatten_non_transits=flatten, window_length=5)

    assert nearest.call_count == len(segment['time'])
    assert [int(np.argmin(np.abs(time - value))) for value in segment['time']] == [1, 2]
    actual = constructor.call_args.kwargs
    expected = [20., 39.5, 40.5, 60.] if flatten else [10., 19.5, 20.5, 30.]
    np.testing.assert_array_equal(actual['time'], time)
    np.testing.assert_array_equal(actual['flux'], np.array(expected, dtype=dtype))
    np.testing.assert_array_equal(actual['flux_err'], error)


@pytest.mark.parametrize('epoch', [-1.0, 0.5, 2.0, 4.5, 10.0])
def test_flare_plot_reuses_nearest_epoch_for_peak_window(epoch):
    from tdpy.numerics import find_nearest

    path = Path(__file__).parents[1] / 'src/ardor/Plotting/LC_Plotter.py'
    print(f'Reading from {path}...')
    tree = ast.parse(path.read_text())
    plot = next(node for node in tree.body
                if isinstance(node, ast.FunctionDef) and node.name == 'plot_flares_from_catalog')
    assignments = {'center_idx', 'center_flux_idx', 'range_start', 'range_end', 'search_indices', 'center_flux'}
    nodes = [node for node in ast.walk(plot) if isinstance(node, ast.Assign)
             and len(node.targets) == 1 and isinstance(node.targets[0], ast.Name)
             and node.targets[0].id in assignments]
    peak_branch = next(node for node in ast.walk(plot) if isinstance(node, ast.If)
                       and 'len(search_indices)' in ast.unparse(node.test))
    nodes.append(peak_branch)
    nodes.sort(key=lambda node: node.lineno)
    time = np.array([0.0, 1.0, 2.0, 3.0, 4.0, 5.0])  # [day]
    flux = np.array([3.0, 2.0, 6.0, 5.0, 1.0, 4.0])
    nearest = Mock(wraps=find_nearest)
    namespace = {'np': np, 'filtered_time': time, 'filtered_flux': flux,
                 'epoch': epoch, 'find_nearest': nearest}
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), 'exec'), namespace)

    old_center = np.argmin(np.abs(time - epoch))
    indices = range(max(0, old_center - 2), min(len(flux), old_center + 3))
    expected_peak = list(indices)[np.argmax([flux[index] for index in indices])]
    nearest.assert_called_once()
    assert namespace['center_idx'] == namespace['center_flux_idx'] == old_center
    assert namespace['peak_idx'] == expected_peak
    assert namespace['center_flux'] == flux[expected_peak]


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('quantity', [False, True])
def test_shared_flux_normalization_preserves_values_and_units(dtype, quantity, monkeypatch):
    from astropy import units
    import ardor.Utils.Utils as utilities
    from tdpy.numerics import normalize_by_median

    assert utilities.normalize_by_median is normalize_by_median
    flux = np.array([4.0, 2.0, 8.0, 6.0], dtype=dtype)
    error = np.array([0.2, 0.1, 0.4, 0.3], dtype=dtype)
    if quantity:
        flux, error = flux * units.electron / units.s, error * units.electron / units.s
    original_flux, original_error = flux.copy(), error.copy()
    shared = Mock(wraps=utilities.normalize_by_median)
    monkeypatch.setattr(utilities, 'normalize_by_median', shared)
    actual_flux, actual_error = normalize_flux_and_error(flux, error)
    np.testing.assert_array_equal(actual_flux, flux / np.median(flux))
    np.testing.assert_array_equal(actual_error, error / np.median(flux))
    np.testing.assert_array_equal(flux, original_flux)
    np.testing.assert_array_equal(error, original_error)
    assert actual_flux.dtype == (flux / np.median(flux)).dtype
    assert actual_error.dtype == (error / np.median(flux)).dtype
    assert shared.call_count == 2
    assert shared.call_args_list[0].args[0] is flux
    assert shared.call_args_list[1].args == (error, flux)


def test_median_normalization_uses_tdpy():
    import subprocess
    import sys

    code = '''
import numpy as np
import tdpy.util
import tdpy.numerics
assert callable(tdpy.numerics.normalize_by_median)
from ardor.Utils.Utils import normalize_by_median, normalize_flux_and_error
values = np.array([1., 2., 4.])
errors = np.array([.1, .2, .4])
np.testing.assert_array_equal(normalize_by_median(values), values / np.median(values))
flux, error = normalize_flux_and_error(values, errors)
np.testing.assert_array_equal(flux, values / np.median(values))
np.testing.assert_array_equal(error, errors / np.median(values))
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('sp_type', ['M', 'G', 'K'])
@pytest.mark.parametrize('fast', [False, True])
@pytest.mark.parametrize('inject', [False, True])
def test_nonflaring_injection_probability_reuses_shared_assumption(sp_type, fast, inject, monkeypatch):
    from importlib import import_module
    from ardor.Flares.flare_rates import nonflaring_probability_per_two_minute_cadence

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    assert recovery.nonflaring_probability_per_two_minute_cadence is nonflaring_probability_per_two_minute_cadence
    assert nonflaring_probability_per_two_minute_cadence() == 2.78e-8
    time = np.linspace(0., 20., 8001)  # [day]
    flux = np.full(time.size, 2.)
    error = np.full(time.size, .01)
    expected = flux.copy()
    if inject:
        expected[:600] += recovery.af.aflare1(time[:600], time[300], .05, .1)
    rate = 2.78e-8 / 6 if fast else 2.78e-8
    trigger = rate if inject else np.nextafter(rate, np.inf)
    random = Mock(side_effect=[1.] * 300 + [trigger] + [1.] * (len(time) - 200 - 301))
    shared = Mock(wraps=nonflaring_probability_per_two_minute_cadence)
    monkeypatch.setattr(recovery, 'nonflaring_probability_per_two_minute_cadence', shared)
    monkeypatch.setattr(recovery.Flare, 'TESS_data_extract', lambda path: (time, flux, error))
    monkeypatch.setattr(recovery.np.random, 'choice', lambda values, size: np.full(size, 300))
    monkeypatch.setattr(recovery.np.random, 'random', random)
    monkeypatch.setattr(recovery, 'FWHM_uniform', lambda: .05)
    monkeypatch.setattr(recovery, 'amp_log_normal', lambda: .1)

    curve, first, second = recovery.Flare_Injection('unused', sp_type=sp_type, flare_type='Not Flaring',
                                                     fast=fast, detrend=False)

    np.testing.assert_array_equal(curve.flux, expected)
    assert list(first) == list(second) == ([300] if inject else [])
    if inject:
        assert first[300] == second[300]
    assert random.call_count == len(time) - 200
    shared.assert_called_once_with()


@pytest.mark.parametrize('sample_count', [1000, 7700, 7701])
@pytest.mark.parametrize('inject', [False, True])
def test_rate_based_flare_injection_accepts_short_lightcurve(sample_count, inject, monkeypatch):
    from importlib import import_module

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    time = np.arange(sample_count) / 720.
    flux = np.ones(time.size)
    error = np.full(time.size, .01)
    expected = flux.copy()
    if inject:
        expected[:600] += recovery.af.aflare1(time[:600], time[300], .05, .1)
    choice = Mock(return_value=np.full(15, 300))
    random = Mock(side_effect=[1.] * 300 + [0. if inject else 1.] + [1.] * (sample_count - 501))
    monkeypatch.setattr(recovery.Flare, 'TESS_data_extract', lambda path: (time, flux, error))
    monkeypatch.setattr(recovery.np.random, 'choice', choice)
    monkeypatch.setattr(recovery.np.random, 'random', random)
    monkeypatch.setattr(recovery, 'FWHM_uniform', lambda: .05)
    monkeypatch.setattr(recovery, 'amp_log_normal', lambda: .1)

    curve, first, second = recovery.Flare_Injection('unused', detrend=False, rates=True)

    np.testing.assert_array_equal(curve.time, time)
    np.testing.assert_array_equal(curve.flux, expected)
    np.testing.assert_array_equal(curve.error, error)
    assert first == second
    assert list(first) == ([300] if inject else [])
    assert choice.call_count == int(sample_count > 7700)
    assert random.call_count == sample_count - 200


@pytest.mark.parametrize(('sample_count', 'location'), [
    (400, 0), (400, 99), (400, 199),
    (1000, 0), (1000, 1), (1000, 299), (1000, 300), (1000, 799),
])
def test_rate_based_flare_injection_at_lightcurve_boundaries(sample_count, location, monkeypatch):
    from importlib import import_module

    recovery = import_module('ardor.Pipeline_Completeness.Injection_Recovery')
    time = np.arange(sample_count) / 720.
    flux = np.ones(time.size)
    error = np.full(time.size, .01)
    start = max(0, location - 300)
    end = min(time.size, location + 300)
    expected = flux.copy()
    expected[start:end] += recovery.af.aflare1(time[start:end], time[location], .05, .1)
    random_values = [1.] * (sample_count - 200)
    random_values[location] = 0.
    monkeypatch.setattr(recovery.Flare, 'TESS_data_extract', lambda path: (time, flux, error))
    monkeypatch.setattr(recovery.np.random, 'random', Mock(side_effect=random_values))
    monkeypatch.setattr(recovery, 'FWHM_uniform', lambda: .05)
    monkeypatch.setattr(recovery, 'amp_log_normal', lambda: .1)

    curve, first, second = recovery.Flare_Injection('unused', detrend=False, rates=True)

    np.testing.assert_array_equal(curve.flux, expected)
    assert list(first) == list(second) == [location]
    assert first[location] == second[location]


@pytest.mark.parametrize(('kind', 'fast'), [
    ('geo', False), ('geo', True), ('kappa_curve', False), ('kappa_curve', True),
    ('kappa_arrays', False), ('cubic', False), ('cubic', True),
])
@pytest.mark.parametrize(('sp_type', 'base_rate'), [('M', 1.4e-4), ('F', 1e-4), ('G', 5e-5), ('K', 5e-5)])
@pytest.mark.parametrize('inject', [False, True])
def test_spi_flaring_rate_preserves_stellar_type_and_cadence(kind, fast, sp_type, base_rate, inject, monkeypatch):
    from ardor.Flares.flare_rates import spi_flaring_probability_per_two_minute_cadence
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.linspace(0., 10., 1000)  # [day]
    flux = np.full(time.size, 2.)
    original = flux.copy()
    curve = SimpleNamespace(time=time, flux=flux)
    period = .75  # [day]
    phase_grid = np.linspace(0., 1., 11)
    rate = base_rate * 6 if kind == 'kappa_arrays' else base_rate / 6 if fast else base_rate
    trigger = rate if inject else np.nextafter(rate, np.inf)
    draws = ([] if kind == 'geo' else [.25]) + [1.] * 300 + [trigger] + [1.] * 499
    random = Mock(side_effect=draws)
    assert simulation.spi_flaring_probability_per_two_minute_cadence is spi_flaring_probability_per_two_minute_cadence
    shared = Mock(wraps=spi_flaring_probability_per_two_minute_cadence)
    monkeypatch.setattr(simulation, 'spi_flaring_probability_per_two_minute_cadence', shared)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: curve)
    monkeypatch.setattr(simulation.Flare, 'tier0', lambda path: curve)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=random))
    monkeypatch.setattr(simulation.np.random, 'random', random)
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'FWHM_uniform', lambda *args: .05)
    monkeypatch.setattr(simulation, 'amp_log_normal', lambda *args: .1)

    if kind == 'geo':
        result, _ = simulation.SPI_Geo_flare_injection('unused', period, .1, .2, 1., 0., 0.,
                                                        sp_type=sp_type, fast=fast)
        actual = result.flux
    elif kind == 'kappa_curve':
        result, _ = simulation.SPI_kappa_flare_injection('unused', 1., .5, period,
                                                          sp_type=sp_type, fast=fast)
        actual = result.flux
    elif kind == 'kappa_arrays':
        locations, actual, _ = simulation.SPI_kappa_flare_injection_arrays(time, flux, 1., .5, period,
                                                                            sp_type=sp_type)
        assert locations == ([300] if inject else [])
        np.testing.assert_array_equal(flux, original)
    else:
        result, _ = simulation.SPI_cubic_flare_injection('unused', None, SimpleNamespace(period=period),
                                                          sp_type=sp_type, fast=fast,
                                                          model=np.ones_like(phase_grid), phases=phase_grid)
        actual = result.flux
    expected = original.copy()
    if inject:
        expected[:600] = 2 * (1 + simulation.aflare.aflare1(time[:600], time[300], .05, .1))
    np.testing.assert_array_equal(actual, expected)
    assert random.call_count == len(draws)
    shared.assert_called_once_with(sp_type)


@pytest.mark.parametrize('kind', ['geo', 'kappa_curve', 'cubic'])
def test_spi_unknown_stellar_type_without_iterations_preserves_behavior(kind, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.arange(3.)  # [day]
    curve = SimpleNamespace(time=time, flux=np.ones(time.size))
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: curve)
    monkeypatch.setattr(simulation.Flare, 'tier0', lambda path: curve)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=lambda: .25))
    monkeypatch.setattr(simulation.np.random, 'random', lambda: .25)
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones(3), np.linspace(0., 1., 3)))
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones(3), np.linspace(0., 1., 3)))
    if kind == 'geo':
        result, _ = simulation.SPI_Geo_flare_injection('unused', 1., .1, .2, 1., 0., 0., sp_type='unknown')
    elif kind == 'kappa_curve':
        result, _ = simulation.SPI_kappa_flare_injection('unused', 1., .5, 1., sp_type='unknown')
    else:
        result, _ = simulation.SPI_cubic_flare_injection(
            'unused', None, SimpleNamespace(period=1.), sp_type='unknown', model=np.ones(3))
    assert result is curve


@pytest.mark.parametrize('kind', ['geo', 'kappa_curve', 'kappa_arrays', 'cubic'])
def test_spi_unknown_stellar_type_preserves_rate_error(kind, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.arange(3.)  # [day]
    curve = SimpleNamespace(time=time, flux=np.ones(time.size))
    extracted = Mock(return_value=curve)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', extracted)
    monkeypatch.setattr(simulation.Flare, 'tier0', extracted)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=lambda: .25))
    with pytest.raises(UnboundLocalError, match='rate'):
        if kind == 'geo':
            simulation.SPI_Geo_flare_injection('unused', 1., .1, .2, 1., 0., 0., sp_type='unknown', fast=True)
        elif kind == 'kappa_curve':
            simulation.SPI_kappa_flare_injection('unused', 1., .5, 1., sp_type='unknown', fast=True)
        elif kind == 'kappa_arrays':
            simulation.SPI_kappa_flare_injection_arrays(time, curve.flux, 1., .5, 1., sp_type='unknown')
        else:
            simulation.SPI_cubic_flare_injection('unused', None, SimpleNamespace(period=1.),
                                                  sp_type='unknown', fast=True, model=np.ones(3))
    extracted.assert_not_called()


@pytest.mark.parametrize(('kind', 'fast'), [
    ('geo', False), ('geo', True), ('kappa_curve', False), ('kappa_curve', True), ('kappa_arrays', False),
])
@pytest.mark.parametrize('sp_type', ['M', 'F', 'G', 'K', 'unknown'])
@pytest.mark.parametrize('inject', [False, True])
def test_spi_nonflaring_probability_preserves_branch_and_cadence(kind, fast, sp_type, inject, monkeypatch):
    from ardor.Flares.flare_rates import nonflaring_probability_per_two_minute_cadence, spi_flaring_probability_per_two_minute_cadence
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation

    time = np.linspace(0., 10., 1000)  # [day]
    flux = np.full(time.size, 2.)
    original = flux.copy()
    curve = SimpleNamespace(time=time, flux=flux)
    period = .75  # [day]
    phase_grid = np.linspace(0., 1., 11)
    rate = 5e-5 if sp_type == 'K' else 2.78e-8
    rate = rate * 6 if kind == 'kappa_arrays' else rate / 6 if fast else rate
    trigger = rate if inject else np.nextafter(rate, np.inf)
    draws = ([] if kind == 'geo' else [.25]) + [1.] * 300 + [trigger] + [1.] * 499
    random = Mock(side_effect=draws)
    shared = Mock(wraps=nonflaring_probability_per_two_minute_cadence)
    flaring_rate = Mock(wraps=spi_flaring_probability_per_two_minute_cadence)
    assert simulation.nonflaring_probability_per_two_minute_cadence is nonflaring_probability_per_two_minute_cadence
    monkeypatch.setattr(simulation, 'nonflaring_probability_per_two_minute_cadence', shared)
    monkeypatch.setattr(simulation, 'spi_flaring_probability_per_two_minute_cadence', flaring_rate)
    monkeypatch.setattr(simulation.Flare, 'TESS_data_extract', lambda path: curve)
    monkeypatch.setattr(simulation.np.random, 'default_rng', lambda: SimpleNamespace(random=random))
    monkeypatch.setattr(simulation.np.random, 'random', random)
    monkeypatch.setattr(simulation, 'SPI_kappa', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'SPI_Geo', lambda *args: (np.ones_like(phase_grid), phase_grid))
    monkeypatch.setattr(simulation, 'FWHM_uniform', lambda *args: .05)
    monkeypatch.setattr(simulation, 'amp_log_normal', lambda *args: .1)

    if kind == 'geo':
        result, _ = simulation.SPI_Geo_flare_injection('unused', period, .1, .2, 1., 0., 0.,
                                                        sp_type=sp_type, flare_type='Not Flaring', fast=fast)
        actual = result.flux
    elif kind == 'kappa_curve':
        result, _ = simulation.SPI_kappa_flare_injection('unused', 1., .5, period,
                                                          sp_type=sp_type, flare_type='Not Flaring', fast=fast)
        actual = result.flux
    else:
        locations, actual, _ = simulation.SPI_kappa_flare_injection_arrays(
            time, flux, 1., .5, period, sp_type=sp_type, flare_type='Not Flaring')
        assert locations == ([300] if inject else [])
        np.testing.assert_array_equal(flux, original)
    expected = original.copy()
    if inject:
        expected[:600] = 2 * (1 + simulation.aflare.aflare1(time[:600], time[300], .05, .1))
    np.testing.assert_array_equal(actual, expected)
    assert random.call_count == len(draws)
    assert shared.call_count == (0 if sp_type == 'K' else 1)
    flaring_rate.assert_called_once_with(sp_type)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('location', [300, 450])
@pytest.mark.parametrize('sampler_args', [(), ('rng-token',)])
def test_spi_injection_shared_profile_preserves_normalization(dtype, location, sampler_args, monkeypatch):
    from ardor.SPI_Forward_Models import SPI_Simulation as simulation
    from ardor.Utils.Utils import normalize_by_median

    time = np.linspace(0., 10., 600, dtype=dtype)  # [day]
    flux = np.tile(np.array([4., 2., 8., 6.], dtype=dtype), 150)
    original_time, original_flux = time.copy(), flux.copy()
    baseline = original_flux[location-300:location+300]
    flare = simulation.aflare.aflare1(time[location-300:location+300], time[location], .05, .1)
    expected = original_flux.copy()
    expected[location-300:location+300] = np.median(baseline) * (baseline / np.median(baseline) + flare)
    events = []
    def track(name, function):
        def call(*args, **kwargs):
            events.append(name)
            return function(*args, **kwargs)
        return Mock(side_effect=call)
    get_time = track('time', lambda: time)
    get_flux = track('flux', lambda: flux)
    normalizer = track('normalize', normalize_by_median)
    width = track('width', lambda *args: .05)
    amplitude = track('amplitude', lambda *args: .1)
    profile = track('profile', simulation.aflare.aflare1)
    monkeypatch.setattr(simulation.U, 'normalize_by_median', normalizer)
    monkeypatch.setattr(simulation, 'FWHM_uniform', width)
    monkeypatch.setattr(simulation, 'amp_log_normal', amplitude)
    monkeypatch.setattr(simulation.aflare, 'aflare1', profile)

    assert simulation._inject_flare_profile(get_time, get_flux, location, sampler_args) is None

    np.testing.assert_array_equal(flux, expected)
    np.testing.assert_array_equal(time, original_time)
    assert flux.dtype == original_flux.dtype
    assert events == ['flux', 'normalize', 'width', 'amplitude', 'time', 'time', 'profile', 'flux']
    width.assert_called_once_with(*sampler_args)
    amplitude.assert_called_once_with(*sampler_args)
    normalizer.assert_called_once()
    profile.assert_called_once()


@pytest.mark.parametrize('flux', [np.array([0.0, 0.0]), np.array([1.0, np.nan]), np.array([-3.0, -1.0])])
def test_shared_flux_normalization_preserves_nonfinite_and_nonpositive_cases(flux):
    error = np.array([0.1, 0.2])
    with np.errstate(divide='ignore', invalid='ignore'):
        expected = flux / np.median(flux), error / np.median(flux)
        actual = normalize_flux_and_error(flux, error)
    for actual_value, expected_value in zip(actual, expected):
        np.testing.assert_array_equal(actual_value, expected_value)


@pytest.mark.parametrize(('line_bool', 'diode_bool', 'channel', 'band'), [
    (False, False, 7, 'GOES-14 EUV-A'), (False, False, 8, 'GOES-14 EUV-B'),
    (False, False, 15, 'MEGS-A1'), (False, False, 16, 'MEGS-A2'),
    (False, False, 17, 'MEGS-B short'), (False, False, 18, 'MEGS-B both'),
    (False, False, 19, 'MEGS-B long'), (True, False, 34, 'GOES-14 EUV-A'),
    (False, True, 5, 'GOES-14 EUV-A')])
@pytest.mark.parametrize('dtype,format_code', [(np.float32, 'E'), (np.float64, 'D')])
def test_eve_fits_reader_preserves_median_normalization(tmp_path, monkeypatch, capsys, line_bool, diode_bool, channel,
                                                      band, dtype, format_code):
    from astropy.io import fits
    from ardor.Flares import Flare
    from ardor.Utils.Utils import normalize_by_median
    from tdpy.verbosity import print

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    irradiance = np.tile(np.array([1., 2., -1., 4., 8.], dtype=dtype)[:, None], (1, 35))
    error = np.tile(np.array([.1, .2, .3, .4, .8], dtype=dtype)[:, None], (1, 35))
    time = np.array([0., 1., 2., 3., 4.], dtype=dtype)
    flags = np.array([0, 0, 0, 1, 0], dtype=np.int16)
    columns = []
    for prefix in ('BAND', 'LINE', 'DIODE'):
        columns.extend([fits.Column(name=f'{prefix}_IRRADIANCE', format=f'35{format_code}', array=irradiance),
                        fits.Column(name=f'{prefix}_ACCURACY', format=f'35{format_code}', array=error)])
    columns.extend([fits.Column(name='TAI', format=format_code, array=time),
                    fits.Column(name='FLAGS', format='I', array=flags)])
    line_min = np.zeros(35)
    line_max = np.zeros(35)
    line_min[34], line_max[34] = 94.91, 95.07
    band_min = np.arange(35, dtype=float) + 0.01
    band_max = np.arange(35, dtype=float) + 0.99
    line_meta = fits.BinTableHDU.from_columns([
        fits.Column(name='WAVE_MIN', format='D', array=line_min),
        fits.Column(name='WAVE_MAX', format='D', array=line_max)], name='LinesMeta')
    band_meta = fits.BinTableHDU.from_columns([
        fits.Column(name='LOW_WAVELENGTH_NM', format='D', array=band_min),
        fits.Column(name='HIGH_WAVELENGTH_NM', format='D', array=band_max)], name='BandsMeta')
    filename = tmp_path / 'eve.fits'
    print(f'Writing to {filename}...')
    fits.HDUList([fits.PrimaryHDU(), line_meta, band_meta, *[fits.ImageHDU() for _ in range(3)],
                  fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    original_bytes = filename.read_bytes()
    original_open = Flare.fits.open
    opened = []
    def open_fits(*args, **kwargs):
        result = original_open(*args, **kwargs)
        opened.append(result)
        return result
    shared = Mock(wraps=normalize_by_median)
    monkeypatch.setattr(Flare.fits, 'open', open_fits)
    monkeypatch.setattr(Flare, 'normalize_by_median', shared)
    capsys.readouterr()
    try:
        curve, metadata = Flare.EVE_data_extract(filename, line_bool=line_bool, diode_bool=diode_bool, band=band)
        assert capsys.readouterr().out == f'Reading from {filename}...\n'
        assert opened[0]._file.closed
        keep = (irradiance[:, channel] != -1) & (flags == 0)
        expected_flux = irradiance[keep, channel] / np.median(irradiance[keep, channel])
        expected_error = error[keep, channel] / np.median(irradiance[keep, channel])
        expected_time = 2436204.5 + time[keep].astype(float) / 86400.
        np.testing.assert_array_equal(curve.flux, expected_flux)
        np.testing.assert_array_equal(curve.error, expected_error)
        np.testing.assert_array_equal(curve.time, expected_time)
        assert curve.flux.dtype == expected_flux.dtype
        assert curve.error.dtype == expected_error.dtype
        expected_name = 'HI' if line_bool or diode_bool else band
        expected_bounds = ((121, 122) if diode_bool else
                   (94.91, 95.07) if line_bool else (band_min[channel], band_max[channel]))
        assert metadata.band == expected_name
        assert (metadata.wave_min, metadata.wave_max) == expected_bounds
        assert shared.call_count == 2
        np.testing.assert_array_equal(shared.call_args_list[0].args[0], irradiance[keep, channel])
        np.testing.assert_array_equal(shared.call_args_list[1].args[0], error[keep, channel])
        np.testing.assert_array_equal(shared.call_args_list[1].args[1], irradiance[keep, channel])
        assert filename.read_bytes() == original_bytes
    finally:
        for hdus in opened:
            hdus.close()


@pytest.mark.parametrize('options', [
    {'line_bool': True, 'diode_bool': True},
    {'line_bool': True, 'line': 'unsupported'},
    {'line_bool': False, 'diode_bool': True, 'line': 'unsupported'},
    {'line_bool': False, 'band': 'unsupported'},
])
def test_eve_fits_reader_rejects_unsupported_channels_before_open(monkeypatch, options):
    from ardor.Flares import Flare

    open_fits = Mock(side_effect=AssertionError('Unsupported channels must not open the file'))
    monkeypatch.setattr(Flare.fits, 'open', open_fits)
    with pytest.raises(ValueError):
        Flare.EVE_data_extract('unused.fits', **options)
    open_fits.assert_not_called()


@pytest.mark.parametrize('field', ['time', 'irradiance', 'error'])
@pytest.mark.parametrize('invalid', [np.nan, np.inf, -np.inf])
def test_eve_fits_reader_filters_nonfinite_rows_together(tmp_path, field, invalid, monkeypatch):
    from astropy.io import fits
    from ardor.Flares import Flare
    from tdpy.statistics import finite_values_mask

    assert Flare.finite_values_mask is finite_values_mask
    shared = Mock(wraps=finite_values_mask)
    monkeypatch.setattr(Flare, 'finite_values_mask', shared)

    time = np.array([0., 1., 2., 3.])
    irradiance = np.tile(np.array([1., 2., 4., 8.])[:, None], (1, 35))
    error = np.tile(np.array([.1, .2, .4, .8])[:, None], (1, 35))
    if field == 'time':
        time[1] = invalid
    elif field == 'irradiance':
        irradiance[1, 5] = invalid
    else:
        error[1, 5] = invalid
    columns = [fits.Column(name='TAI', format='D', array=time),
               fits.Column(name='FLAGS', format='I', array=np.zeros(4, dtype=np.int16)),
               fits.Column(name='DIODE_IRRADIANCE', format='35D', array=irradiance),
               fits.Column(name='DIODE_ACCURACY', format='35D', array=error)]
    filename = tmp_path / 'eve_nonfinite.fits'
    fits.HDUList([fits.PrimaryHDU(), *[fits.ImageHDU() for _ in range(5)],
                  fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    original = filename.read_bytes()

    curve, _ = Flare.EVE_data_extract(filename, line_bool=False, diode_bool=True)

    assert shared.call_count == 1
    np.testing.assert_equal(shared.call_args.args[0], time)
    np.testing.assert_equal(shared.call_args.args[1], irradiance[:, 5])
    np.testing.assert_equal(shared.call_args.args[2], error[:, 5])
    np.testing.assert_array_equal(curve.time, 2436204.5 + np.array([0., 2., 3.]) / 86400.)
    np.testing.assert_array_equal(curve.flux, np.array([1., 4., 8.]) / 4.)
    np.testing.assert_array_equal(curve.error, np.array([.1, .4, .8]) / 4.)
    assert filename.read_bytes() == original


def test_cheops_fits_reader_reports_path(tmp_path, capsys, monkeypatch):
    from astropy.io import fits
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    time = np.array([59000., 59001., 59002.])
    flux = np.array([1., 0.9, 1.1])
    error = np.array([0.01, 0.02, 0.03])
    columns = [fits.Column(name='MJD_TIME', format='D', array=time),
               fits.Column(name='FLUX', format='D', array=flux),
               fits.Column(name='FLUXERR', format='D', array=error)]
    filename = tmp_path / 'cheops.fits'
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    curve = Flare.TESS_data_extract(filename, inst='CHEOPS')
    assert capsys.readouterr().out == f'Reading from {filename}...\n'
    np.testing.assert_array_equal(curve.time, time)
    np.testing.assert_array_equal(curve.flux, flux)
    np.testing.assert_array_equal(curve.error, error)


def test_cheops_tier2_requires_explicit_bjd(tmp_path, monkeypatch):
    from astropy.io import fits
    from ardor.Flares import Flare

    time = np.array([59000., 59000.001, 59000.002, 59000.003])
    columns = [fits.Column(name='MJD_TIME', format='D', array=time),
               fits.Column(name='FLUX', format='D', array=[1., 1.1, 1.05, 1.]),
               fits.Column(name='FLUXERR', format='D', array=np.full(4, .01))]
    filename = tmp_path / 'cheops.fits'
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    extracted = Flare.TESS_data_extract(filename, inst='CHEOPS')
    curve = Flare.tier0_CHEOPS(*extracted, detrend=False)
    np.testing.assert_array_equal(curve.time, time)
    assert curve.time_system == 'unspecified CHEOPS time'
    fit = Mock(return_value=(0.1, np.array([-1., 0.1]), 0., 0.))
    monkeypatch.setattr(Flare, '_fit_flare_decay', fit)
    output_dir = tmp_path / 'must_not_exist'
    with pytest.raises(ValueError, match='unspecified CHEOPS time.*BJD'):
        Flare.tier2(curve, [1], [3], output_dir=output_dir)
    fit.assert_not_called()
    assert not output_dir.exists()

    bjd = np.array([2459000., 2459000.001, 2459000.002, 2459000.003])
    curve = Flare.tier0_CHEOPS(bjd, extracted.flux, extracted.error, detrend=False, time_system='BJD')
    count, results = Flare.tier2(curve, [1], [3], csv=False, output_dir=None)
    assert count == 1
    assert results['peak_time_BJD'] == [bjd[1]]
    assert results['peak_time'] == [bjd[1] - 2457000]
    assert 'time values must be barycentric Julian' in Flare.tier2.__doc__
    assert 'subtract 2457000 days' in Flare.tier2.__doc__
    with pytest.raises(ValueError, match='time_system'):
        Flare.tier0_CHEOPS(time, extracted.flux, extracted.error, detrend=False, time_system='MJD')


@pytest.mark.parametrize('return_trend', [False, True])
def test_eve_detrend_recovers_quadratic_at_julian_dates(return_trend):
    from ardor.Flares import Flare

    time = 2456658.5 + np.arange(6.) * 10. / 86400.
    original_time = time.copy()
    seconds = (time - time[0]) * 86400.
    flux = 1. + 0.01 * seconds + 0.001 * seconds ** 2
    original_flux = flux.copy()
    result = Flare.EVE_detrend(flux, time, return_trend=return_trend)
    detrended = result[0] if return_trend else result
    np.testing.assert_allclose(detrended, 0., rtol=0, atol=1e-12)
    if return_trend:
        np.testing.assert_allclose(result[1], flux, rtol=0, atol=1e-12)
    np.testing.assert_array_equal(time, original_time)
    np.testing.assert_array_equal(flux, original_flux)


@pytest.mark.parametrize('time', [[], [2456658.5], [2456658.5, 2456658.6],
                                 [2456658.5, 2456658.5, 2456658.6],
                                 [2456658.5, 2456658.6, np.nan],
                                 [2456658.5, 2456658.6, np.inf]])
def test_eve_detrend_requires_three_distinct_times(time):
    from ardor.Flares import Flare

    with pytest.raises(ValueError, match='at least three distinct'):
        Flare.EVE_detrend(np.ones(len(time)), np.asarray(time))


@pytest.mark.parametrize('valid_count', [0, 1, 2])
def test_eve_tier0_rejects_insufficient_retained_cadences(tmp_path, valid_count):
    import warnings
    from astropy.io import fits
    from ardor.Flares import Flare

    irradiance = np.tile(np.array([1., 2., 3., 4.])[:, None], (1, 6))
    columns = [fits.Column(name='DIODE_IRRADIANCE', format='6D', array=irradiance),
               fits.Column(name='DIODE_ACCURACY', format='6D', array=np.full((4, 6), .1)),
               fits.Column(name='TAI', format='D', array=1767225637.5229335 + np.arange(4.) * 10),
               fits.Column(name='FLAGS', format='I', array=np.arange(4) >= valid_count)]
    filename = tmp_path / 'eve_short.fits'
    fits.HDUList([fits.PrimaryHDU(), *[fits.ImageHDU() for _ in range(5)],
                  fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    with warnings.catch_warnings():
        warnings.simplefilter('error', RuntimeWarning)
        curve, _ = Flare.EVE_data_extract(filename, line_bool=False, diode_bool=True)
        assert len(curve.time) == valid_count
        with pytest.raises(ValueError, match='at least three distinct'):
            Flare.EVE_tier0(filename, line_bool=False, diode_bool=True)


def test_eve_tier0_reads_diode_channel(tmp_path, monkeypatch):
    from astropy.io import fits
    from astropy.time import Time
    from ardor.Flares import Flare

    irradiance = np.tile(np.array([1., 2., 3., 4.])[:, None], (1, 6))
    error = np.full((4, 6), .1)
    columns = [fits.Column(name='DIODE_IRRADIANCE', format='6D', array=irradiance),
               fits.Column(name='DIODE_ACCURACY', format='6D', array=error),
               fits.Column(name='TAI', format='D', array=1767225637.5229335 + np.arange(4.) * 10),
               fits.Column(name='FLAGS', format='I', array=np.zeros(4, dtype=np.int16))]
    filename = tmp_path / 'eve_diode.fits'
    fits.HDUList([fits.PrimaryHDU(), *[fits.ImageHDU() for _ in range(5)],
                  fits.BinTableHDU.from_columns(columns)]).writeto(filename)
    original_open = Flare.fits.open
    opened = []

    def open_fits(*args, **kwargs):
        result = original_open(*args, **kwargs)
        opened.append(result)
        return result

    monkeypatch.setattr(Flare.fits, 'open', open_fits)
    try:
        curve, metadata = Flare.EVE_tier0(filename, line_bool=False, diode_bool=True)
        expected_first = Time('2014-01-01T00:00:02.5229335', scale='utc').tai.jd
        assert curve.time[0] == pytest.approx(expected_first, abs=1e-9)
        np.testing.assert_allclose(np.diff(curve.time) * 86400, 10., rtol=0, atol=5e-5)
        np.testing.assert_allclose(curve.flux, [0.4, 0.8, 1.2, 1.6])
        np.testing.assert_allclose(curve.error, np.full(4, 0.04))
        assert (metadata.wave_min, metadata.wave_max) == (121, 122)
        assert curve.time_system == 'JD(TAI)'
        assert curve._fields == ('time', 'flux', 'detrended_flux', 'error', 'obs_time', 'trend')
        fit = Mock(return_value=(0.1, np.array([-1., 0.1]), 0.9, 0.))
        monkeypatch.setattr(Flare, '_fit_flare_decay', fit)
        with pytest.raises(ValueError, match=r'JD\(TAI\).*BJD'):
            Flare.tier2(curve, [1], [3], csv=False, output_dir=None)
        output_dir = tmp_path / 'should_not_exist'
        with pytest.raises(ValueError, match=r'JD\(TAI\).*BJD'):
            Flare.tier2(curve, [1], [3], output_dir=output_dir)
        assert not output_dir.exists()
        fit.assert_not_called()
        with pytest.raises(KeyError, match='BAND_IRRADIANCE'):
            Flare.EVE_data_extract(filename, line_bool=False)
        assert opened[-1]._file.closed
    finally:
        for hdus in opened:
            hdus.close()


@pytest.mark.parametrize('reader', ['flare', 'flare_no_errors', 'plot_pdcsap', 'plot_sap', 'plot_unfiltered'])
def test_tess_readers_share_normalization_but_keep_quality_and_time(reader, monkeypatch, capsys):
    from astropy import units
    from ardor.Flares import Flare
    from ardor.Plotting import LC_Plotter

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    class TimeValues(np.ndarray):
        @property
        def value(self):
            return np.asarray(self)

    class LightCurve:
        def __init__(self, selection=slice(None)):
            self.time = np.array([1.0, 2.0, 3.0, 4.0]).view(TimeValues)[selection]
            self.flux = (np.array([4.0, 2.0, 8.0, 6.0]) * units.electron / units.s)[selection]
            self.flux_err = (np.array([0.2, 0.1, 0.4, 0.3]) * units.electron / units.s)[selection]
            self.quality = np.array([0, 1, 0, 0])[selection]

        def remove_nans(self):
            return self

        def __len__(self):
            return len(self.time)

        def __getitem__(self, selection):
            result = object.__new__(type(self))
            for name in ('time', 'flux', 'flux_err', 'quality'):
                setattr(result, name, getattr(self, name)[selection])
            return result

    module = Flare if reader.startswith('flare') else LC_Plotter
    shared = Mock(wraps=normalize_flux_and_error)
    monkeypatch.setattr(module, 'normalize_flux_and_error', shared)
    reference = Mock(wraps=module.tess_bjd_reference)
    monkeypatch.setattr(module, 'tess_bjd_reference', reference)
    light_curve_reader = Mock(return_value=LightCurve())
    monkeypatch.setattr(module.lk, 'read', light_curve_reader)
    if reader.startswith('flare'):
        result = module.TESS_data_extract('synthetic.fits', PDCSAP_ERR=reader != 'flare_no_errors')
    else:
        result = module.TESS_data_extract_local('synthetic.fits',
            flux_type='sap' if reader == 'plot_sap' else 'pdcsap',
            apply_quality_filter=reader != 'plot_unfiltered')
    light_curve_reader.assert_called_once_with('synthetic.fits',
        flux_column='sap_flux' if reader == 'plot_sap' else 'pdcsap_flux')
    shared.assert_called_once()
    selection = slice(None) if reader == 'plot_unfiltered' else np.array([True, False, True, True])
    flux = np.array([4.0, 2.0, 8.0, 6.0])[selection]
    error = np.array([0.2, 0.1, 0.4, 0.3])[selection]
    time = np.array([1.0, 2.0, 3.0, 4.0])[selection]
    np.testing.assert_array_equal(np.asarray(result.flux), flux / np.median(flux))
    if reader == 'flare_no_errors':
        assert not hasattr(result, 'error')
    else:
        np.testing.assert_array_equal(np.asarray(result.error), error / np.median(flux))
    np.testing.assert_array_equal(np.asarray(result.time), time + (2457000 if reader.startswith('flare') else 0))
    assert reference.call_count == int(reader.startswith('flare'))
    assert 'Reading from synthetic.fits...' in capsys.readouterr().out


@pytest.mark.parametrize('include_error', [False, True])
def test_tess_extraction_filters_nonfinite_flux_and_uncertainty(include_error, monkeypatch):
    import lightkurve
    from astropy.time import Time
    from ardor.Flares import Flare
    from tdpy.statistics import finite_values_mask

    assert Flare.finite_values_mask is finite_values_mask
    shared = Mock(wraps=finite_values_mask)
    monkeypatch.setattr(Flare, 'finite_values_mask', shared)

    curve = lightkurve.LightCurve(
        time=Time(np.ma.array(np.arange(6, dtype=float), mask=[False, False, False, False, False, True]), format='jd', scale='tdb'),
        flux=[4., np.nan, np.inf, 8., 6., 7.],
        flux_err=[.4, .2, .3, np.nan, .6, .7],
        quality=np.zeros(6, dtype=int),
    )
    monkeypatch.setattr(Flare.lk, 'read', lambda *args, **kwargs: curve)
    result = Flare.TESS_data_extract('synthetic.fits', PDCSAP_ERR=include_error)
    assert shared.call_count == 1
    np.testing.assert_array_equal(result.time.value, [2457000., 2457004.])
    np.testing.assert_allclose(result.flux, [.8, 1.2])
    if include_error:
        np.testing.assert_allclose(result.error, [.08, .12])
    else:
        assert not hasattr(result, 'error')


def test_tess_extraction_filters_nonfinite_values_from_fits(tmp_path):
    import lightkurve
    from ardor.Flares import Flare

    filename = tmp_path / 'synthetic_lc.fits'
    curve = lightkurve.LightCurve(time=np.arange(4, dtype=float), flux=[4., np.inf, 8., 6.],
                                 flux_err=[.4, .2, np.nan, .6])
    curve.to_fits(filename, flux_column_name='PDCSAP_FLUX', TELESCOP='TESS', MISSION='TESS',
                  QUALITY=np.zeros(4, dtype=np.int32))
    original = filename.read_bytes()
    result = Flare.TESS_data_extract(str(filename))
    np.testing.assert_array_equal(result.time.value, [2457000., 2457003.])
    np.testing.assert_allclose(result.flux, [.8, 1.2])
    np.testing.assert_allclose(result.error, [.08, .12])
    assert filename.read_bytes() == original


@pytest.mark.parametrize('csv_name', [None, 'renamed'])
def test_tess_fits_csv_reuses_normalization_and_preserves_output(tmp_path, monkeypatch, capsys, csv_name):
    from astropy.io import fits
    from types import SimpleNamespace
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    path = tmp_path / 'synthetic.fits'
    columns = [fits.Column(name='TIME', format='D', array=[1.0, 2.0, 3.0, np.nan]),
               fits.Column(name='PDCSAP_FLUX', format='D', array=[4.0, 2.0, 8.0, 6.0]),
               fits.Column(name='PDCSAP_FLUX_ERR', format='D', array=[0.2, 0.1, 0.4, 0.3])]
    print(f'Writing to {path}...')
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(path)
    original_open = fits.open
    opened = []

    def open_fits(*args, **kwargs):
        result = original_open(*args, **kwargs)
        opened.append(result)
        return result

    monkeypatch.setattr(Flare.fits, 'open', open_fits)
    shared = Mock(wraps=normalize_flux_and_error)
    monkeypatch.setattr(Flare, 'normalize_flux_and_error', shared)
    trend = np.array([1.0, 1.1, 1.2])
    detrend = Mock(return_value=(np.zeros(3), SimpleNamespace(flux=trend)))
    monkeypatch.setattr(Flare, 'lk_detrend', detrend)
    capsys.readouterr()

    assert Flare.TESS_FITS_csv(str(path), str(tmp_path), csv_name=csv_name) is None
    assert opened[0]._file.closed

    output = tmp_path / f'{csv_name or "synthetic"}.csv'
    assert capsys.readouterr().out == f'Reading from {path}...\nWriting to {output}...\n'
    shared.assert_called_once()
    detrend.assert_called_once()
    flux = np.array([4.0, 2.0, 8.0])
    error = np.array([0.2, 0.1, 0.4])
    expected = pd.DataFrame({'time': [1.0, 2.0, 3.0], 'Normalized_Flux': flux / np.median(flux),
                             'error': error / np.median(flux), 'trend': trend})
    print(f'Reading from {output}...')
    pd.testing.assert_frame_equal(pd.read_csv(output), expected)
    assert output.read_text() == expected.to_csv(index=False)


def test_tess_fits_csv_closes_file_on_missing_column(tmp_path, monkeypatch):
    from astropy.io import fits
    from ardor.Flares import Flare

    path = tmp_path / 'missing_error.fits'
    columns = [fits.Column(name='TIME', format='D', array=[1.]),
               fits.Column(name='PDCSAP_FLUX', format='D', array=[2.])]
    print(f'Writing to {path}...')
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(path)
    original_open = fits.open
    opened = []

    def open_fits(*args, **kwargs):
        result = original_open(*args, **kwargs)
        opened.append(result)
        return result

    monkeypatch.setattr(Flare.fits, 'open', open_fits)
    with pytest.raises(KeyError, match='PDCSAP_FLUX_ERR'):
        Flare.TESS_FITS_csv(str(path), str(tmp_path))
    assert opened[0]._file.closed


@pytest.mark.parametrize('path_mode', ['relative', 'pathlib'])
def test_tess_fits_csv_accepts_relative_and_path_objects(tmp_path, monkeypatch, capsys, path_mode):
    from astropy.io import fits
    from ardor.Flares import Flare

    monkeypatch.setenv('TDPY_VERBOSITY', '1')
    path = tmp_path / 'synthetic.fits'
    columns = [fits.Column(name='TIME', format='D', array=[1., 2., 3.]),
               fits.Column(name='PDCSAP_FLUX', format='D', array=[4., 2., 8.]),
               fits.Column(name='PDCSAP_FLUX_ERR', format='D', array=[.2, .1, .4])]
    print(f'Writing to {path}...')
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(path)
    output_dir = tmp_path / 'output'
    output_dir.mkdir()
    monkeypatch.setattr(Flare, 'lk_detrend',
                        lambda data, time, return_trend: (data, SimpleNamespace(flux=np.ones(len(time)))))
    monkeypatch.chdir(tmp_path)
    input_path = 'synthetic.fits' if path_mode == 'relative' else path
    directory = 'output' if path_mode == 'relative' else output_dir
    capsys.readouterr()
    Flare.TESS_FITS_csv(input_path, directory)
    output = output_dir / 'synthetic.csv'
    assert output.exists()
    assert capsys.readouterr().out == f'Reading from {input_path}...\nWriting to {directory}/synthetic.csv...\n'


def test_tess_fits_csv_removes_rows_with_nan_uncertainties(tmp_path, monkeypatch):
    from astropy.io import fits
    from ardor.Flares import Flare

    fits_path = tmp_path / 'nan_error.fits'
    columns = [fits.Column(name='TIME', format='D', array=[1., 2., 3., 4.]),
               fits.Column(name='PDCSAP_FLUX', format='D', array=[4., 8., 6., 12.]),
               fits.Column(name='PDCSAP_FLUX_ERR', format='D', array=[.2, np.nan, .3, .6])]
    print(f'Writing to {fits_path}...')
    fits.HDUList([fits.PrimaryHDU(), fits.BinTableHDU.from_columns(columns)]).writeto(fits_path)
    monkeypatch.setattr(Flare, 'lk_detrend',
                        lambda data, time, return_trend: (data, SimpleNamespace(flux=np.ones(len(time)))))

    Flare.TESS_FITS_csv(str(fits_path), str(tmp_path))

    csv_path = tmp_path / 'nan_error.csv'
    print(f'Reading from {csv_path}...')
    result = pd.read_csv(csv_path)
    np.testing.assert_array_equal(result['time'], [1., 3., 4.])
    np.testing.assert_allclose(result['Normalized_Flux'], np.array([4., 6., 12.]) / 6.)
    np.testing.assert_allclose(result['error'], np.array([.2, .3, .6]) / 6.)


def test_transfer_columns_respects_tdpy_verbosity(tmp_path, capsys, monkeypatch):
    source_path = tmp_path / "source.csv"
    destination_path = tmp_path / "destination.csv"
    output_path = tmp_path / "output.csv"
    pd.DataFrame({"target": ["A", "B"], "radius": [1.1, 2.2]}).to_csv(source_path, index=False)
    pd.DataFrame({"target": ["A", "B"]}).to_csv(destination_path, index=False)

    monkeypatch.setenv("TDPY_VERBOSITY", "0")
    quiet_result = transfer_columns_between_files(
        source_path, destination_path, "target", ["radius"], output_path
    )
    assert capsys.readouterr().out == ""
    pd.testing.assert_series_equal(quiet_result["radius"], pd.Series([1.1, 2.2], name="radius"))

    monkeypatch.setenv("TDPY_VERBOSITY", "1")
    transfer_columns_between_files(
        source_path, destination_path, "target", ["radius"], output_path
    )
    assert capsys.readouterr().out == f"\u2705 Data transferred. Saved to {output_path}\n"
