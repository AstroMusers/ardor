import json
import importlib
from pathlib import Path
import sys
from types import SimpleNamespace

import numpy as np
import pytest
from astropy.io import fits

from ardor.Flares import pcat_flares


def test_variable_flare_notebook_uses_pcat_pipeline_and_keeps_paths_private():
    path = Path(__file__).parents[1] / "examples" / "pcat_variable_flares.ipynb"
    print("Reading from examples/pcat_variable_flares.ipynb...")
    notebook = json.loads(path.read_text(encoding="utf-8"))
    code = "\n".join(
        "".join(cell["source"])
        for cell in notebook["cells"]
        if cell["cell_type"] == "code"
    )
    document = json.dumps(notebook)

    assert "tier3_pcat(" in code
    assert "save_fit_bokeh_figures(" in code
    assert "simulate_light_curve(" in code
    assert "save_fit_figures(" in code
    assert "does not test convergence" in document
    assert "/" + "Users/" not in document


@pytest.mark.parametrize('smoke', [False, True])
def test_variable_flare_main_reuses_local_timestamp(tmp_path, monkeypatch, smoke):
    from unittest.mock import Mock
    from tdpy.paths import local_second_timestamp

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / 'examples'))
    import pcat_variable_flares as example

    assert example.local_second_timestamp is local_second_timestamp
    timestamp = Mock(return_value='20261128_123456')
    monkeypatch.setattr(example, 'local_second_timestamp', timestamp)
    monkeypatch.setattr(example, 'EXAMPLE_PATH', tmp_path)
    monkeypatch.setattr(sys, 'argv', ['pcat_variable_flares', '--seed', '7'] + (['--smoke'] if smoke else []))
    fit = SimpleNamespace(posterior=SimpleNamespace(listpostnumbelem=np.array([1, 2])))
    sampler = Mock(return_value=[fit])
    figure = Mock()
    interactive = Mock()
    monkeypatch.setattr(example, 'tier3_pcat', sampler)
    monkeypatch.setattr(example, 'save_fit_figures', figure)
    monkeypatch.setattr(example, 'save_fit_bokeh_figures', interactive)

    example.main()

    timestamp.assert_called_once_with()
    run_name = 'pcat_flares_20261128_123456'
    input_directory = tmp_path / 'data' / 'inpt' / run_name
    assert (input_directory / 'Flare_1.csv').is_file()
    assert sampler.call_args.args == (input_directory, tmp_path / 'data' / 'outp' / run_name)
    assert sampler.call_args.kwargs['numbswep'] == (1200 if smoke else 20_000)
    assert sampler.call_args.kwargs['numbproc'] == (1 if smoke else 4)
    assert figure.call_args.args[0] is fit and figure.call_args.args[2] == run_name
    assert interactive.call_args.args[0] is fit and interactive.call_args.args[2] == run_name


@pytest.mark.parametrize('seed', [0, 42])
def test_flare_simulation_reuses_minutes_per_day(seed, monkeypatch):
    from unittest.mock import Mock
    from tdpy.time_units import minutes_per_day

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / 'examples'))
    import pcat_variable_flares as example

    monkeypatch.setattr(example, 'minutes_per_day', lambda: 24.0 * 60.0)
    expected = example.simulate_light_curve(seed)
    shared = Mock(wraps=minutes_per_day)
    monkeypatch.setattr(example, 'minutes_per_day', shared)
    actual = example.simulate_light_curve(seed)
    for value, reference in zip(actual, expected):
        np.testing.assert_array_equal(value, reference)
        assert value.dtype == reference.dtype
    assert shared.call_count == 3


def test_bokeh_flare_figures_use_the_same_pcat_posterior(tmp_path, monkeypatch):
    pytest.importorskip("bokeh")
    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / "examples"))
    from pcat_variable_flares import save_fit_bokeh_figures

    monkeypatch.setattr(
        sys.modules["pcat_variable_flares"], "EXAMPLE_PATH", tmp_path
    )
    time_days = np.linspace(0.0, 0.3, 40)  # [day]
    flux = 1.0 + 0.02 * np.exp(-0.5 * ((time_days - 0.1) / 0.01) ** 2)
    posterior_flux = np.stack([flux, flux * 1.001, flux * 0.999])[:, :, None, None]
    fit = SimpleNamespace(
        posterior=SimpleNamespace(
            listpostcntpmodl=posterior_flux,
            listpostnumbelem=np.array([1, 2, 2, 3, 3]),
        ),
        time_days=time_days,
        flux=flux,
        uncertainty=np.full(time_days.size, 0.003),
        count_scale=np.ones(time_days.size),
    )

    paths = save_fit_bokeh_figures(fit, np.array([0.1, 0.2]), "test_run")

    assert [path.name for path in paths] == [
        "pcat_variable_flare_fit_test_run.html",
        "pcat_variable_flare_count_test_run.html",
    ]
    fit_html, count_html = [path.read_text(encoding="utf-8") for path in paths]
    assert "PCAT flare fit and posterior interval" in fit_html
    assert "PCAT flare-count posterior" in count_html
    assert "/" + "Users/" not in fit_html + count_html


def test_flare_count_views_share_normalization(tmp_path, monkeypatch):
    pytest.importorskip('bokeh')
    from unittest.mock import Mock
    import matplotlib.pyplot as plt
    import tdpy.plotting
    from tdpy.statistics import normalize_by_sum

    monkeypatch.syspath_prepend(str(Path(__file__).parents[1] / 'examples'))
    import pcat_variable_flares as example

    monkeypatch.setattr(example, 'EXAMPLE_PATH', tmp_path)
    time_days = np.linspace(0., 0.3, 10)  # [day]
    flux = np.ones(time_days.size)
    counts = np.array([0, 2, 2, 4, 4, 4])
    fit = SimpleNamespace(
        posterior=SimpleNamespace(listpostcntpmodl=np.ones((3, 10, 1, 1)), listpostnumbelem=counts),
        time_days=time_days, flux=flux, uncertainty=np.full(10, 0.003), count_scale=np.ones(10),
    )
    original = counts.copy()
    values, frequencies = np.unique(counts, return_counts=True)
    expected = frequencies / frequencies.sum()
    shared = Mock(wraps=normalize_by_sum)
    monkeypatch.setattr(example, 'normalize_by_sum', shared)
    bars, bokeh_sources = [], []

    def capture_figure(figure, path, **kwargs):
        if Path(path).name.startswith('pcat_variable_flare_count_'):
            bars.extend(patch.get_height() for patch in figure.axes[0].patches)

    def capture_bokeh(plot, path, **kwargs):
        if Path(path).name.startswith('pcat_variable_flare_count_'):
            bokeh_sources.append(plot.renderers[0].data_source.data)

    monkeypatch.setattr(plt.Figure, 'savefig', capture_figure)
    monkeypatch.setattr(tdpy.plotting, 'save_bokeh_html', capture_bokeh)
    example.save_fit_figures(fit, np.array([0.1, 0.2]), 'synthetic')
    example.save_fit_bokeh_figures(fit, np.array([0.1, 0.2]), 'synthetic')

    np.testing.assert_array_equal(bars, expected)
    assert len(bokeh_sources) == 1
    np.testing.assert_array_equal(bokeh_sources[0]['flare_count'], values)
    np.testing.assert_array_equal(bokeh_sources[0]['probability'], expected)
    np.testing.assert_array_equal(counts, original)
    assert shared.call_count == 2
    for call in shared.call_args_list:
        np.testing.assert_array_equal(call.args[0], frequencies)
        assert not call.kwargs


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('missing', [False, True])
def test_posterior_flux_quantiles_reuses_batched_percentiles(dtype, missing, monkeypatch):
    from unittest.mock import Mock
    from tdpy.statistics import percentile_triplet

    models = np.array([[10., 20., 30.], [15., 22., 31.], [18., 23., 28.],
                       [12., 25., 35.]], dtype=dtype)[:, :, None, None]
    if missing:
        models[1, 1, 0, 0] = np.nan
    scale = np.array([10., 20., 25.], dtype=dtype)
    originals = models.copy(), scale.copy()
    fit = SimpleNamespace(posterior=SimpleNamespace(listpostcntpmodl=models), count_scale=scale)
    normalized = np.asarray(models, dtype=float)[:, :, 0, 0] / scale[None, :]
    expected = np.percentile(normalized, [16., 50., 84.], axis=0)
    shared = Mock(wraps=percentile_triplet)
    monkeypatch.setattr(pcat_flares, 'percentile_triplet', shared)
    actual = pcat_flares.posterior_flux_quantiles(fit)

    np.testing.assert_array_equal(actual, expected)
    assert actual.dtype == expected.dtype
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], normalized)
    assert shared.call_args.kwargs == {'axis': 0}
    np.testing.assert_equal(models, originals[0])
    np.testing.assert_equal(scale, originals[1])


@pytest.mark.parametrize('time_days', [[0., 1., 3., 4.], [0., 1., 1., 4.],
                                       [0., 2., 1., 4.], [0., 1., np.nan, 4.]])
def test_flare_bin_edges_reuse_nonpositive_step_check(time_days, monkeypatch):
    from unittest.mock import Mock
    from tdpy.statistics import has_nonpositive_adjacent_difference

    samples = np.asarray(time_days)
    original = samples.copy()
    assert pcat_flares.has_nonpositive_adjacent_difference is has_nonpositive_adjacent_difference
    monkeypatch.setattr(pcat_flares, 'has_nonpositive_adjacent_difference',
                        lambda values: np.any(np.diff(values) <= 0.0))
    try:
        expected = pcat_flares._time_bin_edges(samples)
        expected_error = None
    except ValueError as error:
        expected_error = str(error)
    shared = Mock(wraps=has_nonpositive_adjacent_difference)
    monkeypatch.setattr(pcat_flares, 'has_nonpositive_adjacent_difference', shared)
    if expected_error is None:
        actual = pcat_flares._time_bin_edges(samples)
        for result, reference in zip(actual, expected):
            np.testing.assert_equal(result, reference)
            assert type(result) is type(reference)
    else:
        with pytest.raises(ValueError) as actual_error:
            pcat_flares._time_bin_edges(samples)
        assert str(actual_error.value) == expected_error
    shared.assert_called_once_with(samples)
    np.testing.assert_equal(samples, original)


def test_flare_bin_edges_reuse_upstream_midpoints_and_preserve_positive_axis(monkeypatch):
    from unittest.mock import Mock
    import tdpy.numerics

    shared_edges = Mock(wraps=tdpy.numerics.midpoint_bin_edges)
    monkeypatch.setattr(tdpy.numerics, "midpoint_bin_edges", shared_edges)
    time_days = np.array([-2.0, -1.0, 3.0, 5.0, 8.0])  # [day]
    edges, offset = pcat_flares._time_bin_edges(time_days)
    original_edges = np.array([-2.5, -1.5, 1.0, 4.0, 6.5, 9.5])  # [day]
    assert offset == 3.5
    np.testing.assert_array_equal(edges, original_edges + offset)
    assert edges[0] == 1.0
    np.testing.assert_array_equal(np.diff(edges), np.diff(original_edges))
    shared_edges.assert_called_once()
    np.testing.assert_array_equal(shared_edges.call_args.args[0], time_days)


def test_allesfitter_is_not_required_to_import_pcat_backend(monkeypatch):
    monkeypatch.setitem(sys.modules, "allesfitter", None)

    module = importlib.import_module("ardor.Flares.allesfitter_priors")

    assert callable(module.model_compare)


def test_variable_flare_fit_uses_pcat_transdimensional_model(tmp_path, monkeypatch):
    from unittest.mock import Mock
    from pcat import sampling
    from pcat import main as pcat_main
    from pcat import time_series
    from tdpy.angles import arcseconds_to_radians

    captured = {}
    posterior = object()
    run_directory = tmp_path / "Flare_1"

    def fake_sample(**configuration):
        captured.update(configuration)
        return object()

    monkeypatch.setattr(sampling, "sample", fake_sample)
    monkeypatch.setattr(pcat_main, "readfile", lambda path: posterior)
    proposal = Mock(wraps=time_series.template_birth_proposal_from_counts)
    monkeypatch.setattr(time_series, 'template_birth_proposal_from_counts', proposal)
    angle = Mock(wraps=arcseconds_to_radians)
    monkeypatch.setattr(pcat_flares, 'arcseconds_to_radians', angle)
    time_days = np.linspace(-0.04, 0.04, 41)
    flux = 1.0 + 0.025 * np.exp(-0.5 * (time_days / 0.006) ** 2)
    uncertainty = np.full(time_days.size, 0.003)
    fit = pcat_flares.fit_variable_flares_pcat(
        time_days,
        flux,
        uncertainty,
        run_directory,
        reference_bjd=2460000.0,
        numbswep=100,
        max_flares=7,
        numbproc=1,
    )

    assert fit.posterior is posterior
    assert fit.reference_bjd == 2460000.0
    assert captured["typeexpr"] == "fire"
    assert captured["spectype"] == ["flarfred"]
    assert captured["fittminmnumbelempop0"] == 0
    assert captured["fittmaxmnumbelempop0"] == 7
    assert captured["strgcnfg"] == "Flare_1"
    assert captured['maxmgangdata'] == 100.0 / (3600.0 * 180.0 / np.pi)
    angle.assert_called_once_with(100.0)
    assert captured["binsenerfull"][0] > 0.0
    counts = fits.getdata(run_directory / "data" / "inpt" / "sbrt.fits")
    exposures = fits.getdata(run_directory / "data" / "inpt" / "expo.fits")
    assert counts.shape == (time_days.size, 1, 1, 1)
    assert exposures.shape == (time_days.size, 1, 1)
    assert np.isfinite(exposures).all() and np.all(exposures > 0.0)
    proposal.assert_called_once()
    observed, baseline, templates, lower, upper = proposal.call_args.args
    expected = time_series.retr_dictpropelemtmpl(
        observed - baseline, np.maximum(observed, 1.0), templates, lower, upper, **proposal.call_args.kwargs)
    for key, value in expected.items():
        if callable(value):
            assert captured[key] is value
        else:
            np.testing.assert_equal(captured[key], value)


@pytest.mark.parametrize("masked_input", ["time", "flux", "uncertainty"])
def test_flare_configuration_rejects_masked_observations(masked_input):
    inputs = {
        "time": np.linspace(0.0, 0.1, 10),
        "flux": np.ones(10),
        "uncertainty": np.full(10, 0.01),
    }
    masked = np.ma.array(inputs[masked_input], mask=[False] * 9 + [True])
    masked.data[-1] = 99.0
    inputs[masked_input] = masked
    with pytest.raises(ValueError, match="masked observations"):
        pcat_flares._flare_fit_configuration(
            inputs["time"], inputs["flux"], inputs["uncertainty"]
        )


def test_flare_configuration_accepts_unmasked_masked_array_containers():
    time_days = np.linspace(0.0, 0.1, 10)
    flux = np.ones(10)
    uncertainty = np.full(10, 0.01)
    expected = pcat_flares._flare_fit_configuration(time_days, flux, uncertainty)
    result = pcat_flares._flare_fit_configuration(
        np.ma.array(time_days, mask=False), np.ma.array(flux, mask=False),
        np.ma.array(uncertainty, mask=False),
    )
    for name in ("time_days", "flux", "uncertainty", "bin_edges", "count_scale", "exposure"):
        np.testing.assert_array_equal(result[name], expected[name])


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_flare_configuration_reuses_median_spacing(dtype, monkeypatch):
    from unittest.mock import Mock
    from tdpy.statistics import median_spacing

    time = np.array([0., .01, .025, .04, .08, .1], dtype=dtype)  # [day]
    flux = np.linspace(1., 1.1, time.size, dtype=dtype)
    uncertainty = np.full(time.size, .01, dtype=dtype)
    originals = [values.copy() for values in (time, flux, uncertainty)]
    monkeypatch.setattr(pcat_flares, 'median_spacing', lambda values: np.median(np.diff(values)))
    expected = pcat_flares._flare_fit_configuration(time, flux, uncertainty)
    shared = Mock(wraps=median_spacing)
    monkeypatch.setattr(pcat_flares, 'median_spacing', shared)
    actual = pcat_flares._flare_fit_configuration(time, flux, uncertainty)
    for name in expected:
        np.testing.assert_equal(actual[name], expected[name])
        assert type(actual[name]) is type(expected[name])
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], time)
    for values, original in zip((time, flux, uncertainty), originals):
        np.testing.assert_array_equal(values, original)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_planck_law_reuses_rounded_boltzmann_constant(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    import ardor.Utils.planck_law as planck
    from tdpy.astro import rounded_boltzmann_constant_j_per_k

    wavelengths = dtype(1e-5) if scalar else np.array([1e-5, 2e-5, 1e-4], dtype=dtype)  # [cm]
    original = wavelengths.copy()
    temperature = dtype(5778.)  # [K]
    normalized = np.asarray(wavelengths, dtype=float)
    expected = ((6.626e-27 * 2.997e10**2) / normalized**5) / np.expm1(
        (6.626e-27 * 2.997e10) / (normalized * 1.38e-16 * temperature))
    assert rounded_boltzmann_constant_j_per_k() * 1e7 == 1.38e-16
    shared = Mock(wraps=rounded_boltzmann_constant_j_per_k)
    monkeypatch.setattr(planck, 'rounded_boltzmann_constant_j_per_k', shared)
    actual = planck.planck_law(wavelengths, temperature)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected) and actual.dtype == expected.dtype
    np.testing.assert_array_equal(wavelengths, original)
    shared.assert_called_once_with()


@pytest.mark.parametrize('num', [2, 50, 101])
def test_planck_integrator_preserves_original_rounded_formula(num, monkeypatch):
    from scipy.integrate import simpson
    from unittest.mock import Mock
    import ardor.Utils.planck_law as planck
    from tdpy.astro import rounded_boltzmann_constant_j_per_k

    wavelengths = np.linspace(1e-5, 2e-5, num=num)  # [cm]
    temperature = 5778.  # [K]
    spectrum = ((6.626e-27 * 2.997e10**2) / wavelengths**5) / np.expm1(
        (6.626e-27 * 2.997e10) / (wavelengths * 1.38e-16 * temperature))
    expected = simpson(spectrum, x=wavelengths)
    shared = Mock(wraps=rounded_boltzmann_constant_j_per_k)
    monkeypatch.setattr(planck, 'rounded_boltzmann_constant_j_per_k', shared)
    actual = planck.planck_integrator(1e-5, 2e-5, temperature, num=num)
    assert actual == expected and type(actual) is type(expected)
    shared.assert_called_once_with()


def test_planck_law_and_integrator_yield_positive_flux():
    from ardor.Utils.planck_law import planck_law, planck_integrator

    density = planck_law(np.array([1e-5, 2e-5]), 5778.0)
    assert np.all(density > 0.0)
    assert np.all(np.isfinite(density))

    integral = planck_integrator(1e-5, 2e-5, 5778.0)
    assert integral > 0.0
    assert np.isfinite(integral)


@pytest.mark.parametrize(('flare_temperature', 'seconds_per_unit'), [(9000, 86400), (8500., 60)])
@pytest.mark.parametrize('array', [False, True])
@pytest.mark.parametrize('dtype', [np.float32, np.float64])
def test_flare_energy_scaling_preserves_original_arithmetic(flare_temperature, seconds_per_unit, array, dtype, monkeypatch):
    from unittest.mock import Mock
    from ardor.Utils import planck_law as planck
    from ardor.Utils.planck_law import flare_energy_from_integral
    from tdpy.stellar import stefan_boltzmann_constant_si

    assert planck.stefan_boltzmann_constant_si is stefan_boltzmann_constant_si
    shared = Mock(wraps=stefan_boltzmann_constant_si)
    monkeypatch.setattr(planck, 'stefan_boltzmann_constant_si', shared)
    integral = np.array([0.001, 0.02], dtype=dtype) if array else dtype(0.001)
    stellar_radius = np.array([0.5, 1.2], dtype=dtype) if array else dtype(0.5)  # [R_sun]
    color_factor = 0.3
    expected = ((5.67e-8) * (flare_temperature**4) * integral * np.pi
                * (stellar_radius * 6.957e8 * stellar_radius * 6.957e8)
                * color_factor * (1e7) * seconds_per_unit)
    actual = flare_energy_from_integral(flare_temperature, integral, stellar_radius, color_factor, seconds_per_unit)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected)
    shared.assert_called_once_with(convention='rounded')


def test_flare_solar_radius_matches_astropy_and_original_float():
    from astropy.constants import R_sun
    from ardor.Utils.planck_law import _SOLAR_RADIUS_M, _nominal_solar_radius_m
    from tdpy.astro import nominal_solar_radius_m

    assert _nominal_solar_radius_m is nominal_solar_radius_m
    assert _SOLAR_RADIUS_M == R_sun.si.value == 6.957e8
    assert type(_SOLAR_RADIUS_M) is float


def test_flare_solar_radius_uses_tdpy():
    import subprocess
    import sys

    code = '''
import tdpy.astro
assert callable(tdpy.astro.nominal_solar_radius_m)
from ardor.Utils.planck_law import _SOLAR_RADIUS_M, flare_energy_from_integral
assert _SOLAR_RADIUS_M == 6.957e8 and type(_SOLAR_RADIUS_M) is float
assert flare_energy_from_integral(9000, 0.02, 0.8, 0.5, 86400) > 0
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


def test_nominal_flare_temperature_is_integer_kelvin():
    from ardor.Utils.planck_law import nominal_flare_temperature_k

    assert nominal_flare_temperature_k() == 9000  # [K]
    assert type(nominal_flare_temperature_k()) is int


def test_flare_day_seconds_uses_shared_value(monkeypatch):
    from unittest.mock import Mock
    import ardor.Utils.planck_law as planck
    from tdpy.astro import seconds_per_day

    assert planck._seconds_per_day is seconds_per_day
    shared = Mock(wraps=seconds_per_day)
    monkeypatch.setattr(planck, '_seconds_per_day', shared)
    assert planck.flare_day_seconds() == 86400  # [s / day]
    assert type(planck.flare_day_seconds()) is int
    assert shared.call_count == 2


def test_flare_day_seconds_uses_tdpy():
    import subprocess
    import sys

    code = '''
import tdpy.astro
assert callable(tdpy.astro.seconds_per_day)
from ardor.Utils.planck_law import flare_day_seconds
assert flare_day_seconds() == 86400
assert type(flare_day_seconds()) is int
'''
    result = subprocess.run([sys.executable, '-c', code], capture_output=True, text=True)
    assert result.returncode == 0, result.stderr


@pytest.mark.parametrize('component_count', [1, 2, 3])
@pytest.mark.parametrize('uncertainty', [False, True])
def test_allesfitter_flare_energy_reuses_scaling_and_component_samples(monkeypatch, component_count, uncertainty):
    from scipy.integrate import simpson
    from unittest.mock import Mock, call
    from ardor.Flares import allesfitter_priors as priors
    from ardor.Utils import Utils
    from ardor.Utils.planck_law import nominal_flare_temperature_k
    from tdpy.statistics import asymmetric_sample

    assert priors.nominal_flare_temperature_k is nominal_flare_temperature_k
    assert priors.asymmetric_sample is Utils.asymmetric_sample is asymmetric_sample
    parameters = [0.01, 0.001, 0.2] * component_count
    nominal_curve = np.ones(2000)
    sampled_curve = np.full(2000, 3.0)
    model = Mock(side_effect=[nominal_curve, sampled_curve] if uncertainty else [nominal_curve])
    monkeypatch.setattr(priors.aflare, 'aflare', model)
    monkeypatch.setattr(priors, 'planck_integrator', lambda lower, upper, temperature: temperature)
    sampling = Mock(side_effect=lambda value, lower, upper: value)
    monkeypatch.setattr(priors, 'asymmetric_sample', sampling)
    monkeypatch.setattr(priors.np.random, 'normal', lambda **kwargs: 9100.)
    temperature = Mock(wraps=priors.nominal_flare_temperature_k)
    monkeypatch.setattr(priors, 'nominal_flare_temperature_k', temperature)
    scaler = Mock(wraps=priors.flare_energy_from_integral)
    monkeypatch.setattr(priors, 'flare_energy_from_integral', scaler)
    day_seconds = Mock(wraps=priors.flare_day_seconds)
    monkeypatch.setattr(priors, 'flare_day_seconds', day_seconds)
    nominal_helper = Mock(wraps=priors._nominal_flare_energy)
    monkeypatch.setattr(priors, '_nominal_flare_energy', nominal_helper)
    grid = np.linspace(0, 0.02, num=2000)  # [day]
    nominal_area = simpson(nominal_curve, grid)  # [day]
    sampled_area = simpson(sampled_curve, grid)  # [day]

    def original_energy(temperature, area):
        return (5.67e-8 * temperature**4 * area * np.pi * (0.8 * 6.957e8 * 0.8 * 6.957e8)
                * (5000. / temperature) * 1e7 * 86400)

    nominal = original_energy(9000, nominal_area)  # [erg]
    sampled = original_energy(9100., sampled_area)  # [erg]
    result = priors.flare_energy(parameters, 5000., 0.8, uncertainty=uncertainty,
                                 param_lower=[0.] * 6, param_upper=[0.] * 6,
                                 Teff_unc=[0., 0.], R_unc=[0., 0.], N=component_count, N_samp=1)
    expected = (nominal, -abs(nominal - sampled), abs(nominal - sampled)) if uncertainty else nominal
    np.testing.assert_array_equal(result, expected)
    assert scaler.call_count == (2 if uncertainty else 1)
    assert temperature.call_count == (2 if uncertainty else 1)
    assert day_seconds.call_count == scaler.call_count
    assert model.call_count == (2 if uncertainty else 1)
    nominal_helper.assert_called_once_with(parameters, 5000., 0.8)
    expected_draws = [call(0.8, 0., 0.), call(5000., 0., 0.)]
    expected_draws += [call(parameters[3 * component + offset], 0., 0.)
                       for component in range(component_count) for offset in (1, 2)]
    assert sampling.call_args_list == (expected_draws if uncertainty else [])


def test_unsupported_flare_count_does_not_draw_uncertainties(monkeypatch):
    from unittest.mock import Mock
    from ardor.Flares import allesfitter_priors as priors

    monkeypatch.setattr(priors.aflare, 'aflare', Mock(return_value=np.ones(2000)))
    monkeypatch.setattr(priors, 'planck_integrator', lambda lower, upper, temperature: temperature)
    sampling = Mock()
    monkeypatch.setattr(priors, 'asymmetric_sample', sampling)
    with pytest.raises(IndexError):
        priors.flare_energy([0.01, 0.001, 0.2] * 4, 5000., 0.8, uncertainty=True, N=4, N_samp=1)
    sampling.assert_not_called()


@pytest.mark.parametrize('component_count', [1, 2, 3])
def test_flare_uncertainty_preserves_seeded_draw_order(monkeypatch, component_count):
    from scipy.integrate import simpson
    from unittest.mock import Mock
    from ardor.Flares import allesfitter_priors as priors

    parameters = [0.005, 0.001, 0.2, 0.010, 0.002, 0.3, 0.015, 0.003, 0.4][:3 * component_count]
    lower = [0.001] * 6
    upper = [0.002] * 6
    nominal_curve = np.ones(2000)
    sampled_curve = np.full(2000, 3.0)
    model = Mock(side_effect=[nominal_curve, sampled_curve])
    monkeypatch.setattr(priors.aflare, 'aflare', model)
    monkeypatch.setattr(priors, 'planck_integrator', lambda lower, upper, temperature: temperature)
    reference_rng = np.random.RandomState(712)

    def reference_sample(value, upper_error, lower_error):
        high = reference_rng.random_sample() > 0.5
        change = abs(reference_rng.normal(loc=0, scale=upper_error if high else lower_error))
        return value + change if high else value - change

    radius = reference_sample(0.8, 0.03, 0.04)  # [R_sun]
    temperature = reference_sample(5000., 20., 30.)  # [K]
    parameter_indices = [3 * component + offset for component in range(component_count) for offset in (1, 2)]
    draws = [reference_sample(parameters[index], upper[position], lower[position])
             for position, index in enumerate(parameter_indices)]
    if component_count == 1:
        draws = [abs(value) for value in draws]
    sampled_parameters = [parameters[0], *draws[:2]]
    if component_count >= 2:
        sampled_parameters.extend([parameters[3], *draws[2:4]])
    if component_count == 3:
        sampled_parameters.extend([parameters[6], *draws[4:6]])
    flare_temperature = reference_rng.normal(loc=9000, scale=500)  # [K]
    expected_next = reference_rng.random_sample()
    grid = np.linspace(0, 0.02, num=2000)  # [day]
    nominal_area = simpson(nominal_curve, grid)  # [day]
    sampled_area = simpson(sampled_curve, grid)  # [day]

    def original_energy(flare_temp, area, stellar_radius, stellar_temp):
        return (5.67e-8 * flare_temp**4 * area * np.pi
                * (stellar_radius * 6.957e8 * stellar_radius * 6.957e8)
                * (stellar_temp / flare_temp) * 1e7 * 86400)

    nominal = original_energy(9000, nominal_area, 0.8, 5000.)  # [erg]
    sampled = original_energy(flare_temperature, sampled_area, radius, temperature)  # [erg]
    state = np.random.get_state()
    try:
        np.random.seed(712)
        actual = priors.flare_energy(parameters, 5000., 0.8, uncertainty=True,
                                     param_lower=lower, param_upper=upper, Teff_unc=[20., 30.],
                                     R_unc=[0.03, 0.04], N=component_count, N_samp=1)
        assert np.random.random() == expected_next
    finally:
        np.random.set_state(state)
    np.testing.assert_array_equal(actual, (nominal, -abs(nominal - sampled), abs(nominal - sampled)))
    np.testing.assert_array_equal(model.call_args_list[1].args[1], sampled_parameters)


@pytest.mark.parametrize('component_count', [1, 2, 3])
def test_flare_uncertainty_integrates_each_sample(monkeypatch, component_count):
    from scipy.integrate import simpson
    from unittest.mock import Mock
    from ardor.Flares import allesfitter_priors as priors

    parameters = [0.01, 0.001, 0.2] * component_count
    curves = [np.full(2000, value) for value in (1., 3., 2., 1.)]
    model = Mock(side_effect=curves)
    monkeypatch.setattr(priors.aflare, 'aflare', model)
    monkeypatch.setattr(priors, 'planck_integrator', lambda lower, upper, temperature: temperature)
    monkeypatch.setattr(priors, 'asymmetric_sample', lambda value, upper, lower: value)
    monkeypatch.setattr(priors.np.random, 'normal', lambda **kwargs: 9000.)
    time = np.linspace(0, 0.02, num=2000)  # [day]

    def original_energy(area):
        return (5.67e-8 * 9000.**4 * area * np.pi * (0.8 * 6.957e8 * 0.8 * 6.957e8)
                * (5000. / 9000.) * 1e7 * 86400)

    nominal = original_energy(simpson(curves[0], time))  # [erg]
    areas = [simpson(curve, time) for curve in curves[1:]]
    samples = sorted(original_energy(area) for area in areas)
    expected = (nominal, -abs(nominal - samples[0]), abs(nominal - samples[2]))
    actual = priors.flare_energy(parameters, 5000., 0.8, uncertainty=True,
                                 param_lower=[0.] * 6, param_upper=[0.] * 6,
                                 Teff_unc=[0., 0.], R_unc=[0., 0.], N=component_count, N_samp=3)
    np.testing.assert_array_equal(actual, expected)
    assert model.call_count == 4


@pytest.mark.parametrize('component_count', [2, 3])
def test_multiflare_uncertainty_uses_real_sampled_profiles(monkeypatch, component_count):
    from scipy.integrate import simpson
    from unittest.mock import Mock
    from ardor.Flares import allesfitter_priors as priors

    parameters = [0.005, 0.001, 0.2, 0.010, 0.002, 0.3, 0.015, 0.003, 0.4][:3 * component_count]
    upper = [0.0002, 0.05, 0.0003, 0.06, 0.0004, 0.07][:2 * component_count]
    sampled_parameters = parameters.copy()
    for component in range(component_count):
        sampled_parameters[3 * component + 1] += upper[2 * component]
        sampled_parameters[3 * component + 2] += upper[2 * component + 1]
    time = np.linspace(0, 0.02, num=2000)  # [day]

    def reference_energy(values):
        curve = sum(priors.aflare.aflare1(time, *values[3 * index:3 * index + 3])
                    for index in range(component_count))
        area = simpson(curve, time)  # [day]
        return (5.67e-8 * 9000.**4 * area * np.pi * (0.8 * 6.957e8)**2
                * (5000. / 9000.) * 1e7 * 86400)

    monkeypatch.setattr(priors, 'planck_integrator', lambda lower, upper, temperature: temperature)
    sampling = Mock(side_effect=lambda value, upper_error, lower_error: value + upper_error)
    monkeypatch.setattr(priors, 'asymmetric_sample', sampling)
    monkeypatch.setattr(priors.np.random, 'normal', lambda **kwargs: 9000.)
    nominal = reference_energy(parameters)  # [erg]
    sampled = reference_energy(sampled_parameters)  # [erg]
    assert sampled > nominal
    result = priors.flare_energy(parameters, 5000., 0.8, uncertainty=True,
                                 param_lower=[0.] * len(upper), param_upper=upper,
                                 Teff_unc=[0., 0.], R_unc=[0., 0.], N=component_count, N_samp=1)
    np.testing.assert_allclose(result, (nominal, -abs(nominal - sampled), abs(nominal - sampled)), rtol=1e-14)
    expected_shape_values = [parameters[3 * component + offset]
                             for component in range(component_count) for offset in (1, 2)]
    assert [call.args[0] for call in sampling.call_args_list[2:]] == expected_shape_values


@pytest.mark.parametrize(('time_unit', 'seconds_per_unit'), [('days', 86400), ('minutes', 60)])
def test_bolometric_flare_energy_reuses_scaling_and_time_units(monkeypatch, time_unit, seconds_per_unit):
    from unittest.mock import Mock
    from ardor.Flares import Flare
    from ardor.Utils.planck_law import nominal_flare_temperature_k
    from tdpy.time_units import seconds_per_minute

    assert Flare.nominal_flare_temperature_k is nominal_flare_temperature_k
    assert Flare.seconds_per_minute is seconds_per_minute
    monkeypatch.setattr(Flare, 'quad', Mock(return_value=(0.2, 0.0)))
    minute_seconds = Mock(wraps=seconds_per_minute)
    monkeypatch.setattr(Flare, 'seconds_per_minute', minute_seconds)
    temperature = Mock(wraps=Flare.nominal_flare_temperature_k)
    monkeypatch.setattr(Flare, 'nominal_flare_temperature_k', temperature)
    scaler = Mock(wraps=Flare.flare_energy_from_integral)
    monkeypatch.setattr(Flare, 'flare_energy_from_integral', scaler)
    day_seconds = Mock(wraps=Flare.flare_day_seconds)
    monkeypatch.setattr(Flare, 'flare_day_seconds', day_seconds)
    expected = (5.67e-8 * 9000**4 * 0.2 * np.pi * (0.8 * 6.957e8 * 0.8 * 6.957e8)
                * 0.3 * 1e7 * seconds_per_unit)

    assert Flare.bolo_flare_energy([0.1, 0.2, 1.1], 0.8, 0.3, t_unit=time_unit) == expected
    scaler.assert_called_once_with(9000, 0.2, 0.8, 0.3, seconds_per_unit)
    temperature.assert_called_once_with()
    assert day_seconds.call_count == (1 if time_unit == 'days' else 0)
    assert minute_seconds.call_count == (1 if time_unit == 'minutes' else 0)


@pytest.mark.parametrize(('time_unit', 'length_cap'), [('days', 0.08333), ('minutes', 120)])
@pytest.mark.parametrize('model_name', ['exp_decay', 'aflare1'])
def test_bolometric_flare_energy_preserves_integration_conventions(monkeypatch, time_unit, length_cap, model_name):
    from unittest.mock import Mock
    from ardor.Flares import Flare

    model = Flare.exp_decay if model_name == 'exp_decay' else Flare.aflare.aflare1
    integration = Mock(return_value=(0.2, 0.0))
    monkeypatch.setattr(Flare, 'quad', integration)
    Flare.bolo_flare_energy([0.1, 0.2, 1.1], 0.8, 0.3, t_unit=time_unit, function=model)
    if model_name == 'exp_decay':
        integration.assert_called_once_with(model, 0, length_cap, args=(0.1, 0.2, 1.1 - 1))
    else:
        integration.assert_called_once_with(model, -length_cap, length_cap, args=(0.1, 0.2, 1.1))


@pytest.mark.parametrize(('time_unit', 'length_cap', 'seconds_per_unit'),
                         [('days', 0.08333, 86400), ('minutes', 120, 60)])
@pytest.mark.parametrize('model_name', ['exp_decay', 'aflare1'])
def test_bolometric_flare_energy_with_real_quadrature(time_unit, length_cap, seconds_per_unit, model_name):
    from scipy.integrate import quad
    from ardor.Flares import Flare

    parameters = [0.1 * length_cap, 0.2 * length_cap, 1.1]
    model = Flare.exp_decay if model_name == 'exp_decay' else Flare.aflare.aflare1
    arguments = (parameters[0], parameters[1], parameters[2] - 1) if model_name == 'exp_decay' else tuple(parameters)
    lower_bound = 0 if model_name == 'exp_decay' else -length_cap
    integral = quad(model, lower_bound, length_cap, args=arguments)[0]
    expected = Flare.flare_energy_from_integral(9000, integral, 0.8, 0.3, seconds_per_unit)
    actual = Flare.bolo_flare_energy(parameters, 0.8, 0.3, t_unit=time_unit, function=model)
    assert np.isfinite(actual) and actual > 0
    np.testing.assert_allclose(actual, expected, rtol=1e-14)


@pytest.mark.parametrize('options', [{'t_unit': 'hours'}, {'function': lambda *args: 1.}])
def test_bolometric_flare_energy_rejects_unsupported_options_before_integration(monkeypatch, options):
    from unittest.mock import Mock
    from ardor.Flares import Flare

    integration = Mock()
    monkeypatch.setattr(Flare, 'quad', integration)
    with pytest.raises(ValueError, match='t_unit|function'):
        Flare.bolo_flare_energy([0.1, 0.2, 1.1], 0.8, 0.3, **options)
    integration.assert_not_called()


def test_tier2_csv_reader_passes_reference_bjd_and_flux_data(tmp_path, monkeypatch):
    target_file = tmp_path / "Flare_3.csv"
    print(f"Writing to {target_file}...")
    np.savetxt(
        target_file,
        np.array([[0.0, 1.02, 0.01], [0.01, 1.01, 0.01], [0.02, 1.0, 0.01]]),
        delimiter=",",
        header="2460001.5",
    )
    captured = {}

    def fake_fit(time_days, flux, uncertainty, run_directory, **kwargs):
        captured.update(
            time_days=time_days,
            flux=flux,
            uncertainty=uncertainty,
            run_directory=run_directory,
            **kwargs,
        )
        return "fit"

    monkeypatch.setattr(pcat_flares, "fit_variable_flares_pcat", fake_fit)

    result = pcat_flares.fit_tier2_csv_pcat(target_file, tmp_path / "run")

    assert result == "fit"
    assert captured["reference_bjd"] == 2460001.5
    np.testing.assert_allclose(captured["time_days"], [0.0, 0.01, 0.02])
    np.testing.assert_allclose(captured["flux"], [1.02, 1.01, 1.0])
    np.testing.assert_allclose(captured["uncertainty"], 0.01)


def test_variable_flare_fit_rejects_nonpositive_flux_and_reuses_no_output(tmp_path):
    time_days = np.linspace(0.0, 0.1, 10)
    uncertainty = np.full(time_days.size, 0.01)
    with pytest.raises(ValueError, match="flux must be positive"):
        pcat_flares._flare_fit_configuration(
            time_days, np.r_[0.0, np.ones(time_days.size - 1)], uncertainty
        )

    run_directory = tmp_path / "occupied"
    run_directory.mkdir()
    (run_directory / "keep.txt").write_text("existing run", encoding="utf-8")
    with pytest.raises(FileExistsError, match="not empty"):
        pcat_flares.fit_variable_flares_pcat(
            time_days,
            np.ones(time_days.size),
            uncertainty,
            run_directory,
            numbswep=100,
            numbproc=1,
        )