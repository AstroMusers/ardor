"""emcee MCMC interface matching the ns.py model and CSV workflow.

Model:
	flux(t) = 1 + aflare1(t, tpeak, fwhm, ampl) + baseline(t)

Optional auxiliary constraint:
	aux_value(t_aux) = ratio(Teff, E(B-V)) * flare_excess(t_aux)

Baseline options:
	- none
	- sine
	- spline (cubic spline through free knot values)
"""

import argparse
import multiprocessing as mp
from pathlib import Path

from ardor.Flares.aflare import aflare1
from ardor.Roman.flare_model import (
	RATIO_GRID_FILES,
	baseline_model,
	create_data_model_axes,
	ensure_ratio_param_specs,
	infer_ratio_filter_from_path,
	infer_ratio_grid_bounds,
	interpolate_ratio,
	load_flare_data_csv,
	load_ratio_data_csv,
	load_ratio_grid,
	load_sampler_params_csv as _load_sampler_params_csv,
	load_sampler_settings_csv as _load_sampler_settings_csv,
	log_likelihood,
	make_corner_plot as _make_corner_plot,
	model_flux,
	normalize_ratio_filter,
	observed_implied_ratio,
	parameter_names,
	plot_auxiliary_observation,
	plot_posterior_quantiles,
	plot_ratio_observation,
	posterior_model_fluxes,
	posterior_ratio_predictions,
	ratio_model_value,
	resolve_ratio_grid_path,
	save_sampler_params_csv as _save_sampler_params_csv,
	save_sampler_settings_csv as _save_sampler_settings_csv,
	split_theta,
	truth_vector_from_names,
)
import numpy as np
import pandas as pd
from tdpy.numerics import (
	build_kde_prior_from_samples as _build_kde_prior,
	logpdf_gaus,
	prepare_kde_prior_spec as _prepare_kde_prior_spec,
	prepare_parameter_prior_specs as _prepare_param_specs,
)
from tdpy.statistics import quantile_triplet


try:
	import emcee
except ImportError as exc:
	raise ImportError("emcee is required for this script. Install with: pip install emcee") from exc

def build_kde_prior_from_samples(samples, low=None, high=None, bandwidth=None, grid_size=4096):
	prior = _build_kde_prior(samples, low, high, bandwidth, grid_size)
	prior.pop("n_samples")
	return prior


def prepare_custom_prior_spec(spec, custom_prior_samples=None):
	return _prepare_kde_prior_spec(
		spec, custom_prior_samples, prior_builder=build_kde_prior_from_samples,
		pipeline_name="mcmc_pipeline()",
	)


def prepare_param_specs(param_specs, custom_prior_samples=None):
	return _prepare_param_specs(
		param_specs, custom_prior_samples, prepare_custom_prior=prepare_custom_prior_spec,
	)


def default_param_specs(tmin, tmax, baseline_type="none", n_spline_knots=5, use_ratio_model=False, ratio_grid=None):
	specs = [
		{"name": "tpeak", "prior_type": "uniform", "low": float(tmin), "high": float(tmax)},
		{"name": "fwhm", "prior_type": "uniform", "low": 0.002, "high": 0.08},
		{"name": "ampl", "prior_type": "uniform", "low": 0.001, "high": 0.4},
		{"name": "sigma", "prior_type": "uniform", "low": 1.0e-5, "high": 0.02},
	]

	if baseline_type == "sine":
		specs.extend(
			[
				{"name": "base_c0", "prior_type": "uniform", "low": -0.02, "high": 0.02},
				{"name": "base_amp", "prior_type": "uniform", "low": 0.0, "high": 0.03},
				{"name": "base_freq", "prior_type": "uniform", "low": 0.5, "high": 8.0},
				{"name": "base_phase", "prior_type": "uniform", "low": -np.pi, "high": np.pi},
			]
		)
	elif baseline_type == "spline":
		for i in range(n_spline_knots):
			specs.append({"name": f"spline_c{i}", "prior_type": "uniform", "low": -0.02, "high": 0.02})

	if use_ratio_model:
		if ratio_grid is None:
			raise ValueError("ratio_grid is required when use_ratio_model=True")
		bounds = infer_ratio_grid_bounds(ratio_grid)
		specs.extend(
			[
				{"name": "teff", "prior_type": "uniform", "low": bounds["teff_min"], "high": bounds["teff_max"]},
				{"name": "ebv", "prior_type": "uniform", "low": bounds["ebv_min"], "high": bounds["ebv_max"]},
			]
		)

	return specs


def log_prior(theta, param_specs):
	lp = 0.0
	for value, spec in zip(theta, param_specs):
		prior_type = spec.get("prior_type", "uniform").lower()
		if prior_type == "none":
			continue
		if prior_type == "fixed":
			fixed_value = spec.get("fixed_value")
			if fixed_value is None:
				raise ValueError(f"Fixed prior requires fixed_value for {spec.get('name', '?')}")
			if abs(value - float(fixed_value)) > 1.0e-12:
				return -np.inf
			continue
		if prior_type == "uniform":
			low, high = spec.get("low"), spec.get("high")
			if low is None or high is None:
				raise ValueError(f"Uniform prior requires low/high for {spec.get('name', '?')}")
			if value < low or value > high:
				return -np.inf
			continue
		if prior_type == "gaussian":
			mean, std = spec.get("mean"), spec.get("std")
			if mean is None or std is None:
				raise ValueError(f"Gaussian prior requires mean/std for {spec.get('name', '?')}")
			if std <= 0.0:
				raise ValueError(f"Gaussian prior std must be > 0 for {spec.get('name', '?')}")
			lp += logpdf_gaus(value, mean, std)
			continue
		if prior_type == "custom":
			x_grid = spec.get("x_grid")
			pdf_grid = spec.get("pdf_grid")
			low = spec.get("low")
			high = spec.get("high")
			if x_grid is None or pdf_grid is None:
				raise ValueError(f"Custom prior for {spec.get('name', '?')} is missing prepared KDE metadata")
			if low is not None and value < float(low):
				return -np.inf
			if high is not None and value > float(high):
				return -np.inf
			pdf = float(np.interp(float(value), x_grid, pdf_grid, left=0.0, right=0.0))
			if not np.isfinite(pdf) or pdf <= 0.0:
				return -np.inf
			lp += np.log(pdf)
			continue
		raise ValueError(f"Unknown prior_type: {prior_type}")
	return lp


def log_probability(
	theta,
	t,
	flux,
	yerr,
	param_specs,
	baseline_type="none",
	spline_knots=None,
	n_spline_knots=5,
	ratio_data=None,
	ratio_grid=None,
	flare_quiescent_flux=None,
):
	lp = log_prior(theta, param_specs)
	if not np.isfinite(lp):
		return -np.inf
	ll = log_likelihood(
		theta,
		t,
		flux,
		yerr,
		baseline_type=baseline_type,
		spline_knots=spline_knots,
		n_spline_knots=n_spline_knots,
		ratio_data=ratio_data,
		ratio_grid=ratio_grid,
		flare_quiescent_flux=flare_quiescent_flux,
	)
	if not np.isfinite(ll):
		return -np.inf
	return lp + ll


def initialize_walkers(nwalkers, param_specs, rng):
	def _draw_from_custom_prior(spec, size):
		cdf_grid = spec.get("cdf_grid")
		cdf_x_grid = spec.get("cdf_x_grid")
		if cdf_grid is None or cdf_x_grid is None:
			raise ValueError(f"Custom prior for {spec.get('name', '?')} is missing prepared KDE metadata")
		u = rng.uniform(0.0, 1.0, size=int(size))
		return np.interp(u, cdf_grid, cdf_x_grid)

	ndim = len(param_specs)
	p0 = np.zeros((nwalkers, ndim), dtype=float)
	for j, spec in enumerate(param_specs):
		prior_type = spec.get("prior_type", "uniform").lower()
		if prior_type == "fixed":
			fixed_value = spec.get("fixed_value")
			if fixed_value is None:
				raise ValueError(f"Fixed prior requires fixed_value for {spec.get('name', '?')}")
			p0[:, j] = float(fixed_value)
		elif prior_type == "uniform":
			p0[:, j] = rng.uniform(float(spec["low"]), float(spec["high"]), size=nwalkers)
		elif prior_type == "gaussian":
			p0[:, j] = rng.normal(float(spec["mean"]), float(spec["std"]), size=nwalkers)
		elif prior_type == "custom":
			p0[:, j] = _draw_from_custom_prior(spec, nwalkers)
		else:
			p0[:, j] = rng.normal(0.0, 1.0, size=nwalkers)
	return p0


def summarize_posterior(samples, names):
	q16, q50, q84 = quantile_triplet(samples, axis=0)
	print("\nPosterior summary (median +/- 1 sigma):")
	for i, name in enumerate(names):
		print(f"  {name:>5s} = {q50[i]: .4f} (+{q84[i] - q50[i]: .4f}, -{q50[i] - q16[i]: .4f})")


def weighted_median_params(samples):
	from tdpy.numerics import weighted_median
	return weighted_median(samples, axis=0)


def make_corner_plot(samples, names, truths=None, output_path="mcmc_corner.png"):
	return _make_corner_plot(samples, names, truths, output_path, narrator=print)


def make_data_model_plot(
	t,
	flux,
	yerr,
	samples,
	baseline_type="none",
	n_spline_knots=5,
	spline_knots=None,
	output_path="mcmc_data_model.png",
	n_draws=80,
	seed=11,
	ratio_data=None,
	ratio_grid=None,
	flare_quiescent_flux=None,
):
	try:
		import matplotlib.pyplot as plt
	except ImportError:
		print("\nData/model plot not created: install matplotlib with `pip install matplotlib`.")
		return

	tgrid = np.linspace(np.min(t), np.max(t), 600)
	rng = np.random.default_rng(seed)
	n = min(n_draws, samples.shape[0])
	draw_idx = rng.choice(samples.shape[0], size=n, replace=False)

	fig, ax, aux_ax, ratio_ax = create_data_model_axes(plt, ratio_data, ratio_grid)

	for curve in posterior_model_fluxes(
		samples, draw_idx, tgrid, baseline_type=baseline_type, spline_knots=spline_knots,
		n_spline_knots=n_spline_knots, use_ratio_model=ratio_data is not None, model=model_flux,
	):
		ax.plot(
			tgrid,
			curve,
			color="tab:blue",
			alpha=0.10,
			lw=1.0,
		)

	theta_best = weighted_median_params(samples)
	ax.plot(
		tgrid,
		model_flux(
			theta_best,
			tgrid,
			baseline_type=baseline_type,
			spline_knots=spline_knots,
			n_spline_knots=n_spline_knots,
			use_ratio_model=ratio_data is not None,
		),
		color="tab:red",
		lw=2.2,
		label="Best-fit (median)",
	)

	tpeak_best, fwhm_best, ampl_best = theta_best[:3]
	flare_only = 1.0 + aflare1(tgrid, tpeak_best, fwhm_best, ampl_best)
	ax.plot(tgrid, flare_only, color="tab:orange", lw=1.8, ls="--", label="Flare only")

	ax.errorbar(t, flux, yerr=yerr, fmt="o", ms=4, alpha=0.85, color="black", ecolor="gray", elinewidth=1.0, capsize=2, label="Observed data")

	if ratio_data is not None:
		ax.axvline(ratio_data["time"], color="tab:green", lw=1.5, ls=":", label="Auxiliary point time")

		if aux_ax is not None:
			aux_predictions, ratio_predictions, best_aux_value, best_ratio_value = posterior_ratio_predictions(
				samples, draw_idx, theta_best, ratio_data, ratio_grid,
				baseline_type=baseline_type, n_spline_knots=n_spline_knots,
				flare_quiescent_flux=flare_quiescent_flux, model=ratio_model_value,
			)

			plot_posterior_quantiles(aux_ax, aux_predictions, rng, color="tab:blue", alpha=0.25,
			                         quantiles=quantile_triplet)

			plot_auxiliary_observation(aux_ax, ratio_data, best_aux_value)

			if ratio_ax is not None and ratio_predictions.size > 0:
				plot_posterior_quantiles(ratio_ax, ratio_predictions, rng, color="tab:purple", alpha=0.28,
				                         quantiles=quantile_triplet)
				plot_ratio_observation(ratio_ax, ratio_data, best_ratio_value, (tpeak_best, fwhm_best, ampl_best),
				                       flare_quiescent_flux, model=aflare1, implied_ratio=observed_implied_ratio)

	ax.set_xlabel("Time")
	ax.set_ylabel("Relative Flux")
	ax.legend(loc="best")

	fig.tight_layout()
	fig.savefig(output_path, dpi=180)
	plt.close(fig)
	print(f"Data/model plot saved to: {output_path}")


def run_mcmc(
	t,
	flux,
	yerr,
	param_specs,
	baseline_type="none",
	n_spline_knots=5,
	spline_knots=None,
	nwalkers=64,
	nsteps=2000,
	nburn=500,
	n_cores=1,
	ratio_data=None,
	ratio_grid=None,
	flare_quiescent_flux=None,
	seed=123,
):
	tmin = float(np.min(t))
	tmax = float(np.max(t))
	if baseline_type == "spline" and spline_knots is None:
		spline_knots = np.linspace(tmin, tmax, n_spline_knots)

	ndim = len(param_specs)
	nwalkers = max(int(nwalkers), 2 * ndim + 2)
	nsteps = int(nsteps)
	nburn = max(0, min(int(nburn), nsteps - 1))

	rng = np.random.default_rng(seed)
	p0 = initialize_walkers(nwalkers, param_specs, rng)

	sampler_kwargs = dict(
		nwalkers=nwalkers,
		ndim=ndim,
		log_prob_fn=log_probability,
		args=(
			t,
			flux,
			yerr,
			param_specs,
			baseline_type,
			spline_knots,
			n_spline_knots,
			ratio_data,
			ratio_grid,
			flare_quiescent_flux,
		),
	)

	n_cores = max(1, int(n_cores))
	if n_cores == 1:
		sampler = emcee.EnsembleSampler(**sampler_kwargs)
		sampler.run_mcmc(p0, nsteps, progress=True)
	else:
		with mp.Pool(processes=n_cores) as pool:
			sampler = emcee.EnsembleSampler(pool=pool, **sampler_kwargs)
			sampler.run_mcmc(p0, nsteps, progress=True)

	chain = sampler.get_chain(discard=nburn, flat=True)
	log_prob = sampler.get_log_prob(discard=nburn, flat=True)
	return sampler, chain, log_prob


def load_settings_csv(filepath):
	return _load_sampler_settings_csv(filepath, sampler="mcmc")


def load_params_csv(filepath):
	return _load_sampler_params_csv(filepath)


def save_settings_csv(filepath, settings_dict):
	return _save_sampler_settings_csv(filepath, settings_dict)


def save_params_csv(filepath, param_specs):
	return _save_sampler_params_csv(filepath, param_specs)


def mcmc_pipeline(
	flare_data_csv,
	params_csv=None,
	settings_csv=None,
	custom_prior_samples=None,
	ratio_data_csv=None,
	ratio_grid_csv=None,
	baseline_model="none",
	n_spline_knots=5,
	nwalkers=64,
	nsteps=2000,
	nburn=500,
	n_cores=1,
	use_ratio_model=False,
	ratio_filter="F087",
	aux_quiescent_flux=None,
	flare_quiescent_flux=None,
	output_dir=".",
	plot_prefix="mcmc",
	update_settings_csv=False,
	update_params_csv=False,
	seed=123,
):
	if settings_csv is not None:
		settings = load_settings_csv(settings_csv)
		baseline_model = settings.get("baseline_model", baseline_model)
		n_spline_knots = settings.get("n_spline_knots", n_spline_knots)
		nwalkers = settings.get("nwalkers", nwalkers)
		nsteps = settings.get("nsteps", nsteps)
		nburn = settings.get("nburn", nburn)
		n_cores = settings.get("n_cores", n_cores)
		flare_data_csv = settings.get("flare_data_csv", flare_data_csv)
		use_ratio_model = settings.get("use_ratio_model", use_ratio_model)
		ratio_filter = settings.get("ratio_filter", ratio_filter)
		if settings.get("ratio_grid_csv") is not None:
			ratio_grid_csv = settings["ratio_grid_csv"]
		if settings.get("ratio_data_csv") is not None:
			ratio_data_csv = settings["ratio_data_csv"]
		if aux_quiescent_flux is None and settings.get("aux_quiescent_flux") is not None:
			aux_quiescent_flux = settings["aux_quiescent_flux"]
		if flare_quiescent_flux is None and settings.get("flare_quiescent_flux") is not None:
			flare_quiescent_flux = settings["flare_quiescent_flux"]

	ratio_grid = None
	if use_ratio_model:
		ratio_grid_path = resolve_ratio_grid_path(ratio_filter=ratio_filter, ratio_grid_csv=ratio_grid_csv)
		ratio_grid = load_ratio_grid(ratio_grid_path)

	if flare_data_csv is None:
		raise ValueError("flare_data_csv is required")
	t, flux, yerr = load_flare_data_csv(flare_data_csv)
	tmin, tmax = float(np.min(t)), float(np.max(t))

	if params_csv is not None:
		param_specs = load_params_csv(params_csv)
	else:
		param_specs = default_param_specs(
			tmin,
			tmax,
			baseline_type=baseline_model,
			n_spline_knots=n_spline_knots,
			use_ratio_model=use_ratio_model,
			ratio_grid=ratio_grid,
		)

	if use_ratio_model and ratio_grid is not None:
		param_specs = ensure_ratio_param_specs(param_specs, ratio_grid)

	param_specs = prepare_param_specs(param_specs, custom_prior_samples=custom_prior_samples)

	ratio_data = None
	if use_ratio_model:
		if ratio_data_csv is None:
			raise ValueError(
				"ratio_data_csv is required when use_ratio_model=true. Provide it in settings.csv or via argument."
			)
		ratio_data = load_ratio_data_csv(
			ratio_data_csv,
			aux_quiescent_flux=aux_quiescent_flux,
			flare_quiescent_flux=flare_quiescent_flux,
		)

	truth = {"baseline_type": baseline_model}
	spline_knots = None
	if use_ratio_model and ratio_data is not None:
		truth["ratio_filter"] = infer_ratio_filter_from_path(ratio_grid["path"])
		if aux_quiescent_flux is not None:
			truth["aux_quiescent_flux"] = float(aux_quiescent_flux)
		if flare_quiescent_flux is not None:
			truth["flare_quiescent_flux"] = float(flare_quiescent_flux)

	print("Model/input metadata:")
	print(truth)
	if ratio_data is not None:
		print("Auxiliary single-point data:")
		print(ratio_data)

	print(
		f"Running MCMC with baseline={baseline_model}, nwalkers={nwalkers}, "
		f"nsteps={nsteps}, nburn={nburn}, n_cores={n_cores}, use_ratio_model={use_ratio_model}"
	)

	if update_settings_csv and settings_csv is not None:
		settings_dict = {
			"baseline_model": baseline_model,
			"n_spline_knots": n_spline_knots,
			"nwalkers": nwalkers,
			"nsteps": nsteps,
			"nburn": nburn,
			"n_cores": n_cores,
			"flare_data_csv": flare_data_csv,
			"use_ratio_model": use_ratio_model,
			"ratio_filter": ratio_filter,
			"ratio_grid_csv": ratio_grid_csv if ratio_grid_csv is not None else "",
			"ratio_data_csv": ratio_data_csv if ratio_data_csv is not None else "",
			"aux_quiescent_flux": aux_quiescent_flux if aux_quiescent_flux is not None else "",
			"flare_quiescent_flux": flare_quiescent_flux if flare_quiescent_flux is not None else "",
		}
		save_settings_csv(settings_csv, settings_dict)

	if update_params_csv and params_csv is not None:
		save_params_csv(params_csv, param_specs)

	sampler, samples, log_prob = run_mcmc(
		t,
		flux,
		yerr,
		param_specs=param_specs,
		baseline_type=baseline_model,
		n_spline_knots=n_spline_knots,
		spline_knots=spline_knots,
		nwalkers=nwalkers,
		nsteps=nsteps,
		nburn=nburn,
		n_cores=n_cores,
		ratio_data=ratio_data,
		ratio_grid=ratio_grid,
		flare_quiescent_flux=flare_quiescent_flux,
		seed=seed,
	)

	names = [spec["name"] for spec in param_specs]
	plot_indices = [
		i for i, spec in enumerate(param_specs)
		if spec.get("prior_type", "uniform").lower() != "fixed"
	]
	plot_names = [names[i] for i in plot_indices]
	plot_samples = samples[:, plot_indices] if len(plot_indices) > 0 else np.empty((samples.shape[0], 0))

	if len(plot_names) > 0:
		truths = truth_vector_from_names(plot_names, truth)
		summarize_posterior(plot_samples, names=plot_names)
		make_corner_plot(
			plot_samples,
			names=plot_names,
			truths=truths,
			output_path=f"{output_dir}/{plot_prefix}_corner_{baseline_model}.png",
		)
	else:
		print("All parameters are fixed; skipping posterior summary and corner plot.")

	# Data/model plotting still uses the full parameter vector.
	make_data_model_plot(
		t,
		flux,
		yerr,
		samples,
		baseline_type=baseline_model,
		n_spline_knots=n_spline_knots,
		spline_knots=spline_knots,
		output_path=f"{output_dir}/{plot_prefix}_data_model_{baseline_model}.png",
		n_draws=80,
		ratio_data=ratio_data,
		ratio_grid=ratio_grid,
		flare_quiescent_flux=flare_quiescent_flux,
	)

	return sampler, samples, log_prob, names


def parse_args():
	parser = argparse.ArgumentParser(description="emcee MCMC for aflare1 flare fitting")
	parser.add_argument("--baseline-model", choices=["none", "sine", "spline"], default="none")
	parser.add_argument("--n-spline-knots", type=int, default=5)
	parser.add_argument("--nwalkers", type=int, default=64)
	parser.add_argument("--nsteps", type=int, default=2000)
	parser.add_argument("--nburn", type=int, default=500)
	parser.add_argument("--n-cores", type=int, default=1)
	parser.add_argument("--settings-csv", type=str, default=None)
	parser.add_argument("--params-csv", type=str, default=None)
	parser.add_argument("--flare-data-csv", type=str, default=None)
	parser.add_argument("--use-ratio-model", action="store_true")
	parser.add_argument("--ratio-filter", choices=sorted(RATIO_GRID_FILES), default="F087")
	parser.add_argument("--ratio-grid-csv", type=str, default=None)
	parser.add_argument("--ratio-data-csv", type=str, default=None)
	parser.add_argument("--aux-quiescent-flux", type=float, default=None)
	parser.add_argument("--flare-quiescent-flux", type=float, default=None)
	parser.add_argument("--seed", type=int, default=123)
	return parser.parse_args()


def main():
	args = parse_args()
	mcmc_pipeline(
		flare_data_csv=args.flare_data_csv,
		params_csv=args.params_csv,
		settings_csv=args.settings_csv,
		ratio_data_csv=args.ratio_data_csv,
		ratio_grid_csv=args.ratio_grid_csv,
		baseline_model=args.baseline_model,
		n_spline_knots=args.n_spline_knots,
		nwalkers=args.nwalkers,
		nsteps=args.nsteps,
		nburn=args.nburn,
		n_cores=args.n_cores,
		use_ratio_model=args.use_ratio_model,
		ratio_filter=args.ratio_filter,
		aux_quiescent_flux=args.aux_quiescent_flux,
		flare_quiescent_flux=args.flare_quiescent_flux,
		seed=args.seed,
	)
