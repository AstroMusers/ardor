import numpy as np
import pytest

from ardor.SPI_Forward_Models.Orbit_Model_Library import Star
from tdpy.stellar_magnetism import stellar_wind_estimate


def test_alfven_sampler_reuses_half_normal_and_preserves_draw_order(monkeypatch):
    import importlib
    import pandas as pd
    from unittest.mock import Mock
    from tdpy.statistics import sample_half_normal

    data = pd.DataFrame({name: [1.] for name in ('Column1', 'r_close_+', 'r_close_-',
                                                  'Alfven_Rad', '0.13', '-0.135')})
    monkeypatch.setattr(pd, 'read_csv', Mock(return_value=data))
    module = importlib.import_module('ardor.Statistical_Tests.Alfven_Probability')
    assert module.sample_half_normal is sample_half_normal
    shared = Mock(wraps=sample_half_normal)
    monkeypatch.setattr(module, 'sample_half_normal', shared)
    reference = np.random.RandomState(712)
    count = 0
    for _ in range(10000):
        first_choice = reference.random()
        first_draw = np.abs(reference.normal(loc=0, scale=2. if first_choice > .5 else 3.))
        first = 10. + first_draw if first_choice > .5 else 10. - first_draw
        second_choice = reference.random()
        second_draw = np.abs(reference.normal(loc=0, scale=4. if second_choice > .5 else 5.))
        second = 11. + second_draw if second_choice > .5 else 11. - second_draw
        count += first < second
    previous_state = np.random.get_state()
    try:
        np.random.seed(712)
        actual = module.sampler(10., -2., -3., 11., -4., -5.)
        assert np.random.random() == reference.random()
    finally:
        np.random.set_state(previous_state)
    assert actual == count / 10000
    assert shared.call_count == 20000


def test_alfven_sampler_preserves_exact_half_branch(monkeypatch):
    import importlib
    import pandas as pd
    from unittest.mock import Mock

    data = pd.DataFrame({name: [1.] for name in ('Column1', 'r_close_+', 'r_close_-',
                                                  'Alfven_Rad', '0.13', '-0.135')})
    monkeypatch.setattr(pd, 'read_csv', Mock(return_value=data))
    module = importlib.import_module('ardor.Statistical_Tests.Alfven_Probability')
    monkeypatch.setattr(module, 'range', lambda count: range(2), raising=False)
    normal = Mock(return_value=-1.)
    monkeypatch.setattr(np.random, 'normal', normal)
    monkeypatch.setattr(np.random, 'random', Mock(side_effect=[.5, .5]))
    with pytest.raises(UnboundLocalError):
        module.sampler(10., 2., 3., 20., 4., 5.)
    normal.assert_not_called()
    monkeypatch.setattr(np.random, 'random', Mock(side_effect=[.6, .4, .5, .5]))
    assert module.sampler(10., 2., 3., 20., 4., 5.) == 2 / 10000
    assert normal.call_count == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_sky_projection_reuses_unit_circle_ordinate(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.angles import unit_circle_ordinate

    anomaly = np.array([-.3, 0., .5, 1.], dtype=dtype)  # [rad]
    if scalar:
        anomaly = anomaly[0]
    original = anomaly.copy()
    axis, eccentricity, inclination, omega = dtype(2.), dtype(.3), dtype(.8), dtype(.2)
    radius = orbit_model.r_orbit(axis, eccentricity, anomaly)
    projected = np.sin(omega + anomaly) * np.sin(inclination)
    expected = radius * np.sqrt(1 - projected**2)
    assert orbit_model.unit_circle_ordinate is unit_circle_ordinate
    shared = Mock(wraps=unit_circle_ordinate)
    monkeypatch.setattr(orbit_model, 'unit_circle_ordinate', shared)
    actual = orbit_model.sky_proj_sep(axis, eccentricity, inclination, omega, anomaly)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected) and np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_equal(anomaly, original)
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[0], projected)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_mean_anomaly_reuses_angular_frequency(dtype, scalar, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.dynamics import angular_frequency_from_period

    time = np.array([-.2, .1, 1.5], dtype=dtype)  # [day]
    if scalar:
        time = time[1]
    original = time.copy()
    period, epoch = dtype(2.), dtype(.2)  # [day]
    expected = ((2 * np.pi / period) * (time - epoch)) % (2 * np.pi)
    assert orbit_model.angular_frequency_from_period is angular_frequency_from_period
    shared = Mock(wraps=angular_frequency_from_period)
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', shared)
    actual = orbit_model.mean_anomaly(time, period, epoch)
    np.testing.assert_array_equal(actual, expected)
    assert type(actual) is type(expected) and np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_equal(time, original)
    shared.assert_called_once_with(period)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('kind', ['scalar', 'array', 'masked'])
def test_true_anomaly_reuses_ellipse_ratio(dtype, kind, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.dynamics import elliptical_axis_ratio

    eccentricity = np.array([-.3, 0., .9, 1.1], dtype=dtype)
    anomaly = np.array([-1., 0., .4, 1.], dtype=dtype)  # [rad]
    if kind == 'scalar':
        eccentricity, anomaly = eccentricity[0], anomaly[0]
    elif kind == 'masked':
        eccentricity = np.ma.array(eccentricity, mask=[False, True, False, False])
    originals = eccentricity.copy(), anomaly.copy()
    with np.errstate(invalid='ignore'):
        beta = eccentricity / (1 + np.sqrt(1 - eccentricity**2))
        expected = anomaly + 2 * np.arctan((beta * np.sin(anomaly)) / (1 - beta * np.cos(anomaly)))
        assert orbit_model.elliptical_axis_ratio is elliptical_axis_ratio
        shared = Mock(wraps=elliptical_axis_ratio)
        monkeypatch.setattr(orbit_model, 'elliptical_axis_ratio', shared)
        actual = orbit_model.true_anomaly(anomaly, eccentricity)
    np.testing.assert_equal(actual, expected)
    assert type(actual) is type(expected) and np.asarray(actual).dtype == np.asarray(expected).dtype
    np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
    np.testing.assert_equal(eccentricity, originals[0])
    np.testing.assert_equal(anomaly, originals[1])
    shared.assert_called_once_with(eccentricity)


def test_true_anomaly_reuses_angular_frequency_without_changing_roots(monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.dynamics import angular_frequency_from_period

    time = np.array([.1, .5, 1.2])  # [day]
    original = time.copy()
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', lambda period: 2 * np.pi / period)
    expected = orbit_model.time_to_true_anomaly(time, 2., .1, 0.)
    shared = Mock(wraps=angular_frequency_from_period)
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', shared)
    actual = orbit_model.time_to_true_anomaly(time, 2., .1, 0.)
    np.testing.assert_array_equal(actual, expected)
    np.testing.assert_equal(time, original)
    shared.assert_called_once_with(2.)


def test_eclipse_anomalies_reuse_angular_frequency_without_changing_roots(monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.dynamics import angular_frequency_from_period

    arguments = (1., 0., 90., 0., .1, 2.)
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', lambda period: 2 * np.pi / period)
    expected = orbit_model.secondary_eclipse_true_anomaly_range_exact(*arguments)
    shared = Mock(wraps=angular_frequency_from_period)
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', shared)
    actual = orbit_model.secondary_eclipse_true_anomaly_range_exact(*arguments)
    np.testing.assert_array_equal(actual, expected)
    assert shared.call_count > 1000
    assert all(call.args == (2.,) and not call.kwargs for call in shared.call_args_list)


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('container', ['scalar', 'array', 'masked', 'series', 'quantity'])
def test_elliptical_distance_reuses_orbital_separation(dtype, container, monkeypatch):
    from astropy import units as u
    import pandas as pd
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.exoplanet import orbital_separation

    eccentricity = np.array([.1, .2, .4], dtype=dtype)
    anomaly = np.array([.1, .4, .7], dtype=dtype)  # [rad]
    axis = dtype(2.)  # [AU]
    if container == 'scalar':
        eccentricity, anomaly = eccentricity[1], anomaly[1]
    elif container == 'masked':
        anomaly = np.ma.array(anomaly, mask=[False, True, False])
    elif container == 'series':
        eccentricity = pd.Series(eccentricity, index=['b', 'a', 'c'])
        anomaly = pd.Series(anomaly, index=['a', 'c', 'b'])
    elif container == 'quantity':
        axis, anomaly = axis * u.AU, anomaly * u.rad
    originals = eccentricity.copy(), anomaly.copy()
    expected = axis * (1 - eccentricity**2) / (1 + np.cos(anomaly) * eccentricity)
    assert orbit_model.orbital_separation is orbital_separation
    shared = Mock(wraps=orbital_separation)
    monkeypatch.setattr(orbit_model, 'orbital_separation', shared)
    actual = orbit_model.elliptical_dist(axis, eccentricity, anomaly)
    if container == 'series':
        pd.testing.assert_series_equal(actual, expected, check_exact=True)
        pd.testing.assert_series_equal(eccentricity, originals[0])
        pd.testing.assert_series_equal(anomaly, originals[1])
    else:
        np.testing.assert_equal(actual, expected)
        np.testing.assert_array_equal(np.ma.getmaskarray(actual), np.ma.getmaskarray(expected))
        np.testing.assert_equal(eccentricity, originals[0])
        np.testing.assert_equal(anomaly, originals[1])
    assert type(actual) is type(expected)
    assert np.asarray(actual).dtype == np.asarray(expected).dtype
    shared.assert_called_once_with(axis, eccentricity, anomaly)


@pytest.mark.parametrize('eccentricity', [0., 0.3, 0.85])
@pytest.mark.parametrize('phase', [False, True])
def test_orbital_trajectory_reuses_shared_calculations(eccentricity, phase, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.dynamics import angular_frequency_from_period
    from tdpy.exoplanet import orbital_separation

    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', lambda period: np.pi * 2 / period)
    monkeypatch.setattr(orbit_model, 'orbital_separation',
                        lambda axis, eccentricity, anomaly:
                        axis * (1 - eccentricity**2) / (1 + np.cos(anomaly) * eccentricity))
    expected = orbit_model.orbit_pos_v_time(1.7, eccentricity, .1, 25, phase=phase, arg_periastron=30.)
    frequency = Mock(wraps=angular_frequency_from_period)
    separation = Mock(wraps=orbital_separation)
    monkeypatch.setattr(orbit_model, 'angular_frequency_from_period', frequency)
    monkeypatch.setattr(orbit_model, 'orbital_separation', separation)
    actual = orbit_model.orbit_pos_v_time(1.7, eccentricity, .1, 25, phase=phase, arg_periastron=30.)
    for result, reference in zip(actual, expected):
        np.testing.assert_array_equal(result, reference)
        assert result.dtype == reference.dtype
    frequency.assert_called_once_with(1.7)
    assert separation.call_count == len(actual[0])


@pytest.mark.parametrize('eccentricity', [0., 0.3, 0.9])
def test_planet_uses_shared_orbital_separation(eccentricity, monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model

    shared = Mock(wraps=orbit_model.r_orbit)
    monkeypatch.setattr(orbit_model, 'r_orbit', shared)
    semi_major_axis = 0.065  # [AU]
    planet = orbit_model.Planet(1., 4., semi_major_axis, eccentricity, 10.,
                                star=SimpleNamespace(mass=1.), orbit_length=20)
    expected = semi_major_axis * (1 - eccentricity**2) / (1 + eccentricity * np.cos(planet.phase))
    np.testing.assert_array_equal(planet.orbit, expected)
    shared.assert_called_once()
    np.testing.assert_array_equal(shared.call_args.args[2], planet.phase)


@pytest.mark.parametrize('mass', [0.6, 1.0, 1.4])
def test_star_density_uses_independently_rounded_solar_mass(mass, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.astro import nominal_solar_radius_cm, rounded_solar_mass_g

    assert orbit_model.rounded_solar_mass_g is rounded_solar_mass_g
    assert orbit_model.nominal_solar_radius_cm is nominal_solar_radius_cm
    shared = Mock(wraps=rounded_solar_mass_g)
    radius = Mock(wraps=nominal_solar_radius_cm)
    monkeypatch.setattr(orbit_model, 'rounded_solar_mass_g', shared)
    monkeypatch.setattr(orbit_model, 'nominal_solar_radius_cm', radius)
    star = orbit_model.Star(mass, 1., radius=0.7, age=2e9, B=100.)
    expected = (mass*1.989e33)/((4/3)*np.pi*(6.957e10*star.radius)**3)
    assert star.density == expected
    assert type(star.density) is type(expected)
    shared.assert_called_once_with()
    assert star.radius == 0.7 * 6.957e10
    assert radius.call_count == 2


@pytest.mark.parametrize('dtype', [np.float32, np.float64])
@pytest.mark.parametrize('scalar', [False, True])
def test_interaction_uses_rounded_au_without_changing_cgs_formulas(dtype, scalar, monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.astro import rounded_astronomical_unit_m
    from tdpy.time_units import minutes_per_day

    axis = np.array([0.065, 0.25, 1.2], dtype=dtype)  # [AU]
    if scalar:
        axis = axis[0]
    star = SimpleNamespace(B=100.0, radius=6.957e10)  # [G], [cm]
    planet = SimpleNamespace(a=axis, period=3.0, e=0.2, B=5.0, radius=7.149e9)  # [AU], [day], [G], [cm]
    expected_time = 24*60*planet.period*(2/np.pi)*((2*1.16)**(1/3) * ((planet.a*1.496e13)/star.radius)**(-(1/3))
        * ((1-planet.e)**(7/6))/((1+planet.e)**(1/2)) * (planet.B/star.B)**(1/3) * planet.radius/star.radius)
    expected_energy = (star.B**2*star.radius**3)*(((planet.B/star.B)*0.04)/((planet.a*(1-planet.e)*1.496e13)/star.radius)**2) * (
        1+(1/3)*((planet.a*(1-planet.e))/(2*(2*1.16)**(1/3)*(planet.B/(star.B*(planet.a*(1-planet.e)/star.radius)**(-2)))**(1/3)*planet.radius)))
    shared = Mock(wraps=rounded_astronomical_unit_m)
    minutes = Mock(wraps=minutes_per_day)
    monkeypatch.setattr(orbit_model, 'rounded_astronomical_unit_m', shared)
    monkeypatch.setattr(orbit_model, 'minutes_per_day', minutes)
    actual = orbit_model.interaction(star, planet)
    for result, expected in zip(actual, (expected_time, expected_energy)):
        np.testing.assert_array_equal(result, expected)
        assert type(result) is type(expected)
        assert np.asarray(result).dtype == np.asarray(expected).dtype
    shared.assert_called_once_with()
    minutes.assert_called_once_with()


@pytest.mark.parametrize(('axis', 'mass'), [(0.065, 1.), (0.25, 0.6), (1.2, 1.4)])
@pytest.mark.parametrize('scalar_type', [float, np.float32, np.float64])
def test_planet_computed_period_preserves_rounded_constants(axis, mass, scalar_type, monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.astro import rounded_astronomical_unit_m, rounded_gravitational_constant_si, rounded_solar_mass_kg, seconds_per_day
    from tdpy.exoplanet import orbital_period_from_gravitational_parameter

    assert orbit_model.rounded_astronomical_unit_m is rounded_astronomical_unit_m
    assert orbit_model.rounded_solar_mass_kg is rounded_solar_mass_kg
    assert orbit_model.rounded_gravitational_constant_si is rounded_gravitational_constant_si
    assert orbit_model.seconds_per_day is seconds_per_day
    assert orbit_model._orbital_period_kernel is orbital_period_from_gravitational_parameter
    shared = Mock(wraps=orbit_model._orbital_period_kernel)
    gravity = Mock(wraps=rounded_gravitational_constant_si)
    day = Mock(wraps=seconds_per_day)
    monkeypatch.setattr(orbit_model, '_orbital_period_kernel', shared)
    monkeypatch.setattr(orbit_model, 'rounded_gravitational_constant_si', gravity)
    monkeypatch.setattr(orbit_model, 'seconds_per_day', day)
    axis, mass = scalar_type(axis), scalar_type(mass)
    planet = orbit_model.Planet(1., 4., axis, 0.3, 10., star=SimpleNamespace(mass=mass),
                                orbit_length=20, compute_period=True)
    expected = np.sqrt((4 * np.pi**2 * (axis * 1.496e11)**3)
                       / (6.67 * 10**(-11) * mass * 1.989e30)) / (24 * 60 * 60)
    assert planet.period == expected
    assert type(planet.period) is type(expected)
    shared.assert_called_once_with(axis * 1.496e11, 6.67 * 10**(-11) * mass * 1.989e30)
    gravity.assert_called_once_with()
    day.assert_called_once_with()




@pytest.mark.parametrize('distance', [0., 1., 12.5])
def test_star_distance_uses_shared_rounded_parsec(distance, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.astro import rounded_parsec_cm

    assert orbit_model.rounded_parsec_cm is rounded_parsec_cm
    shared = Mock(wraps=rounded_parsec_cm)
    monkeypatch.setattr(orbit_model, 'rounded_parsec_cm', shared)
    star = orbit_model.Star(1., distance, radius=1., B=1.)
    assert star.dist == distance * 3.086e18  # [cm]
    shared.assert_called_once_with()


def test_planet_supplied_period_does_not_call_kepler_kernel(monkeypatch):
    from types import SimpleNamespace
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model

    shared = Mock(wraps=orbit_model._orbital_period_kernel)
    monkeypatch.setattr(orbit_model, '_orbital_period_kernel', shared)
    planet = orbit_model.Planet(1., 4., 0.065, 0.3, 10., star=SimpleNamespace(mass=1.), orbit_length=20)
    assert planet.period == 4.
    shared.assert_not_called()


@pytest.mark.parametrize('argument', [10., 100., 350.])
def test_transit_epoch_preserves_rotated_orbit_calculation(argument, monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model

    original_positions = orbit_model.orbit_pos_v_time
    shared = Mock(wraps=orbit_model.r_orbit)

    def positions_with_legacy_third_value(*args, **kwargs):
        time, position = original_positions(*args, **kwargs)
        return time, position, None

    def original_separation(semi_major_axis, eccentricity, anomaly):
        return semi_major_axis * (1 - eccentricity**2) / (1 + eccentricity * np.cos(anomaly))

    monkeypatch.setattr(orbit_model, 'orbit_pos_v_time', positions_with_legacy_third_value)
    monkeypatch.setattr(orbit_model, 'r_orbit', original_separation)
    old_errors = [20., 30.]
    expected = orbit_model.arg_peri_to_epoch(argument, .3, .065, 4., tran_epoch=100., err=old_errors)
    monkeypatch.setattr(orbit_model, 'r_orbit', shared)
    new_errors = [20., 30.]
    actual = orbit_model.arg_peri_to_epoch(argument, .3, .065, 4., tran_epoch=100., err=new_errors)

    np.testing.assert_array_equal(actual, expected)
    assert new_errors == old_errors
    assert shared.call_count == 3


@pytest.mark.parametrize("age,rotation,field", [(4.6e9, None, None), (None, 20, None),
    (2e9, 12, None), (None, None, 100)])
def test_star_delegates_legacy_central_values(age, rotation, field):
    star = Star(.6, 10, radius=.7, age=age, p_rot=rotation, B=field)
    reference = stellar_wind_estimate(.6, .7, age_years=age, rotation_days=rotation,
        field_gauss=field, empirical_profile="ardor_legacy", prescription="ardor_legacy")
    assert star.Alfven == pytest.approx(reference["radius_au"])
    assert star.eta == pytest.approx(reference["confinement"])


def test_star_uncertainties_use_drawn_fields_and_winds(monkeypatch):
    from unittest.mock import Mock
    from ardor.SPI_Forward_Models import Orbit_Model_Library as orbit_model
    from tdpy.statistics import quantile_triplet

    assert orbit_model.quantile_triplet is quantile_triplet
    monkeypatch.setattr(orbit_model, 'quantile_triplet', lambda values: np.quantile(values, [.16, .5, .84]))
    original_rng = np.random.default_rng(42)
    expected = Star(.6, 10, radius=.7, age=4.6e9, err=True, rng=original_rng)
    shared = Mock(wraps=quantile_triplet)
    monkeypatch.setattr(orbit_model, 'quantile_triplet', shared)
    actual_rng = np.random.default_rng(42)
    star = Star(.6, 10, radius=.7, age=4.6e9, err=True, rng=actual_rng)
    assert star.__dict__.keys() == expected.__dict__.keys()
    for key in star.__dict__:
        np.testing.assert_equal(star.__dict__[key], expected.__dict__[key])
    assert shared.call_count == 3
    assert actual_rng.random() == original_rng.random()
    assert len(star.alfven_samples) == 5000
    assert np.ptp(star.alfven_samples) > 0
    lower, median, upper = np.quantile(star.alfven_samples, [.16, .5, .84])
    assert star.alfven_median == median
    assert star.alfven_lower == lower-median
    assert star.alfven_upper == upper-median


def test_explicit_field_uncertainties_and_override_work():
    star = Star(.6, 10, radius=.7, B=100, err=True, alfven=.1, rng=np.random.default_rng(43))
    assert star.Alfven == .1
    assert star.B_median == 100
    assert star.B_lower == star.B_upper == 0


def test_radius_inferred_mass_stays_in_solar_units():
    star = Star(None, 10, radius=.7, B=10)
    assert star.mass == pytest.approx(.7**(1/.8))
    assert np.isfinite(star.Alfven)