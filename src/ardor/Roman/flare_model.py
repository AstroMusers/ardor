"""Sampler-independent flare, baseline, and auxiliary-ratio models."""

import numpy as np
import pandas as pd
from pathlib import Path
from scipy.interpolate import CubicSpline, RegularGridInterpolator
from tdpy.verbosity import print

from ardor.Flares.aflare import aflare1
from ardor.Roman.flare_color import get_data_file

RATIO_GRID_FILES = {"F087": "F087.csv", "F213": "F213.csv"}
_NO_CORNER_WEIGHTS = object()


def create_data_model_axes(plotting, ratio_data, ratio_grid):
    """Create the original data/model layout, with auxiliary panels when available."""
    if ratio_data is not None and ratio_grid is not None:
        figure, axes = plotting.subplots(1, 3, figsize=(12.6, 5.0), gridspec_kw={"width_ratios": [3.3, 1.7, 1.4]})
        return figure, axes[0], axes[1], axes[2]
    figure, axis = plotting.subplots(figsize=(7.5, 5.0))
    return figure, axis, None, None


def plot_posterior_quantiles(axis, values, rng, *, color, alpha, quantiles):
    """Draw posterior samples and their supplied quantile interval."""
    if values.size == 0:
        return
    jitter = rng.uniform(-0.12, 0.12, size=values.size)
    axis.scatter(values, jitter, s=18, color=color, alpha=alpha, edgecolors="none", label="Posterior samples")
    lower, median, upper = quantiles(values)
    axis.axvspan(lower, upper, color=color, alpha=0.10)
    axis.axvline(median, color=color, lw=1.5, ls="--", label="Sample median")


def plot_auxiliary_observation(axis, ratio_data, best_value):
    """Draw the auxiliary observation and its best-fit prediction."""
    axis.axvspan(ratio_data["value"] - ratio_data["err"], ratio_data["value"] + ratio_data["err"],
                 color="tab:red", alpha=0.15)
    axis.axvline(ratio_data["value"], color="tab:red", lw=2.0, label="Observed point")
    if np.isfinite(best_value):
        axis.axvline(best_value, color="black", lw=1.8, ls="-.", label="Best-fit prediction")
    axis.set_ylim(-0.2, 0.2)
    axis.set_yticks([])
    axis.set_xlabel("Auxiliary Flux (absolute)" if ratio_data.get("input_mode") == "absolute" else "Auxiliary Value")
    axis.set_title("Auxiliary Posterior")
    axis.legend(loc="best", fontsize=8)


def observed_implied_ratio(ratio_data, flare_parameters, flare_quiescent_flux, *, model):
    """Return the auxiliary observation's implied ratio and uncertainty when finite."""
    flare_model = float(model(np.array([ratio_data["time"]]), *flare_parameters)[0])
    if ratio_data.get("input_mode") == "absolute" and flare_quiescent_flux is not None:
        flare_model *= float(flare_quiescent_flux)
    if not np.isfinite(flare_model) or abs(flare_model) <= 0.0:
        return None
    ratio = ratio_data["value"] / flare_model
    error = ratio_data["err"] / abs(flare_model)
    if np.isfinite(ratio) and np.isfinite(error):
        return ratio, error
    return None


def plot_ratio_observation(axis, ratio_data, best_value, flare_parameters, flare_quiescent_flux, *, model, implied_ratio):
    """Draw the ratio reference markers and labels."""
    if np.isfinite(best_value):
        axis.axvline(best_value, color="black", lw=1.8, ls="-.", label="Best-fit")
    implied = implied_ratio(ratio_data, flare_parameters, flare_quiescent_flux, model=model)
    if implied is not None:
        ratio, error = implied
        axis.axvspan(ratio - error, ratio + error, color="tab:red", alpha=0.12)
        axis.axvline(ratio, color="tab:red", lw=2.0, label="Observed-implied")
    axis.set_ylim(-0.2, 0.2)
    axis.set_yticks([])
    axis.set_xlabel("Ratio")
    axis.set_title("Ratio Posterior")
    axis.legend(loc="best", fontsize=8)


def make_corner_plot(samples, names, truths, output_path, *, weights=_NO_CORNER_WEIGHTS, narrator=print):
    """Render a sampler corner plot, optionally including nested-sampling weights."""
    try:
        import matplotlib.pyplot as plt
        import corner
    except ImportError:
        narrator("\nCorner plot not created: install plotting deps with `pip install corner matplotlib`.")
        return

    options = dict(labels=names, truths=truths, quantiles=[0.16, 0.50, 0.84],
                   show_titles=True, title_fmt=".3f")
    if weights is not _NO_CORNER_WEIGHTS:
        options['weights'] = weights
    options['smooth'] = 1.0
    figure = corner.corner(samples, **options)
    narrator(f"Writing to {output_path}...")
    figure.savefig(output_path, dpi=180, bbox_inches="tight")
    plt.close(figure)
    narrator(f"Corner plot saved to: {output_path}")


def load_sampler_settings_csv(filepath, *, sampler):
    """Read Roman settings while retaining each sampler's defaults and fields."""
    if sampler not in {"mcmc", "ns"}:
        raise ValueError(f"Unknown Roman sampler '{sampler}'")
    print(f"Reading from {filepath}...")
    dataframe = pd.read_csv(filepath)
    if len(dataframe) != 1:
        raise ValueError(f"settings.csv must have exactly 1 row, got {len(dataframe)}")
    row = dataframe.iloc[0]

    def maybe_bool(value, default=False):
        if pd.isna(value):
            return default
        if isinstance(value, str):
            return value.strip().lower() in {"1", "true", "yes", "y"}
        return bool(value)

    settings = {
        "baseline_model": row.get("baseline_model", "none"),
        "n_spline_knots": int(row.get("n_spline_knots", 5)),
    }
    if sampler == "mcmc":
        nwalkers = row.get("nwalkers", row.get("nlive", 64))
        nsteps = row.get("nsteps", row.get("maxiter", 2000))
        nburn = row.get("nburn", 500)
        settings.update({
            "nwalkers": int(nwalkers) if pd.notna(nwalkers) else 64,
            "nsteps": int(nsteps) if pd.notna(nsteps) else 2000,
            "nburn": int(nburn) if pd.notna(nburn) else 500,
        })
    else:
        settings.update({
            "nlive": int(row.get("nlive", 200)),
            "dlogz": float(row.get("dlogz", 0.5)),
            "maxiter": int(row.get("maxiter", None)) if pd.notna(row.get("maxiter")) else None,
        })
    settings.update({
        "n_cores": max(1, int(row.get("n_cores", 1))) if pd.notna(row.get("n_cores", 1)) else 1,
        "flare_data_csv": row.get("flare_data_csv", None) if pd.notna(row.get("flare_data_csv", None)) else None,
        "use_ratio_model": maybe_bool(row.get("use_ratio_model", False), default=False),
        "ratio_filter": normalize_ratio_filter(row.get("ratio_filter", "F087")),
        "ratio_grid_csv": row.get("ratio_grid_csv", None) if pd.notna(row.get("ratio_grid_csv", None)) else None,
        "ratio_data_csv": row.get("ratio_data_csv", None) if pd.notna(row.get("ratio_data_csv", None)) else None,
        "aux_quiescent_flux": float(row.get("aux_quiescent_flux")) if pd.notna(row.get("aux_quiescent_flux")) else None,
        "flare_quiescent_flux": float(row.get("flare_quiescent_flux")) if pd.notna(row.get("flare_quiescent_flux")) else None,
    })
    return settings


def save_sampler_settings_csv(filepath, settings_dict):
    """Write a single row of sampler settings."""
    print(f"Writing to {filepath}...")
    pd.DataFrame([settings_dict]).to_csv(filepath, index=False)


def load_sampler_params_csv(filepath):
    """Read parameter specifications shared by both Roman samplers."""
    print(f"Reading from {filepath}...")
    dataframe = pd.read_csv(filepath)
    specs = []
    for index, row in dataframe.iterrows():
        spec = {"name": row["name"], "prior_type": row["prior_type"].strip().lower()}
        if spec["prior_type"] not in ["none", "uniform", "gaussian", "fixed", "custom"]:
            raise ValueError(f"Unknown prior_type: {spec['prior_type']} at row {index}")
        if spec["prior_type"] == "uniform":
            spec["low"] = float(row["low"])
            spec["high"] = float(row["high"])
        elif spec["prior_type"] == "gaussian":
            spec["mean"] = float(row["mean"])
            spec["std"] = float(row["std"])
        elif spec["prior_type"] == "custom":
            custom_kind = "kde"
            if "custom_kind" in row.index and pd.notna(row["custom_kind"]):
                custom_kind = str(row["custom_kind"]).strip().lower()
            elif "prior_kind" in row.index and pd.notna(row["prior_kind"]):
                custom_kind = str(row["prior_kind"]).strip().lower()
            spec["custom_kind"] = custom_kind
            for name in ("bandwidth", "grid_size", "low", "high"):
                if name in row.index and pd.notna(row[name]):
                    spec[name] = int(row[name]) if name == "grid_size" else float(row[name])
        elif spec["prior_type"] == "fixed":
            fixed_value = None
            for name in ("fixed_value", "mean", "low", "high"):
                if name in row.index and pd.notna(row[name]):
                    fixed_value = float(row[name])
                    break
            if fixed_value is None:
                raise ValueError(f"Fixed prior requires fixed_value (or mean/low/high fallback) at row {index}")
            spec["fixed_value"] = fixed_value
        specs.append(spec)
    return specs


def save_sampler_params_csv(filepath, param_specs):
    """Write the parameter specification columns shared by both samplers."""
    rows = [
        {"name": spec["name"], "prior_type": spec["prior_type"],
         **{key: spec.get(key, "") for key in
            ("low", "high", "mean", "std", "fixed_value", "bandwidth", "grid_size", "custom_kind")}}
        for spec in param_specs
    ]
    print(f"Writing to {filepath}...")
    pd.DataFrame(rows).to_csv(filepath, index=False)


def load_flare_data_csv(filepath):
    """Load time, flux, and uncertainty arrays for either Roman sampler."""
    print(f"Reading from {filepath}...")
    dataframe = pd.read_csv(filepath)
    missing = {"time", "flux", "yerr"}.difference(dataframe.columns)
    if missing:
        raise ValueError(f"flare_data.csv is missing required columns: {', '.join(sorted(missing))}")
    if len(dataframe) < 2:
        raise ValueError("flare_data.csv must contain at least 2 rows")
    return tuple(dataframe[column].to_numpy(dtype=float) for column in ("time", "flux", "yerr"))


def normalize_ratio_filter(ratio_filter):
    if ratio_filter is None or pd.isna(ratio_filter):
        return "F087"
    normalized = str(ratio_filter).strip().upper()
    if normalized not in RATIO_GRID_FILES:
        allowed = ", ".join(sorted(RATIO_GRID_FILES))
        raise ValueError(f"Unknown ratio_filter '{ratio_filter}'. Expected one of: {allowed}")
    return normalized


def resolve_ratio_grid_path(ratio_filter="F087", ratio_grid_csv=None):
    if ratio_grid_csv is not None:
        return Path(ratio_grid_csv)
    return Path(get_data_file(RATIO_GRID_FILES[normalize_ratio_filter(ratio_filter)]))


def infer_ratio_filter_from_path(ratio_grid_path):
    filename = Path(ratio_grid_path).name.upper()
    for ratio_filter, mapped_name in RATIO_GRID_FILES.items():
        if filename == mapped_name.upper():
            return ratio_filter
    return "CUSTOM"


def load_ratio_grid(grid_csv_path):
    """Load legacy or matrix Teff/E(B-V) CSV grids and build an interpolator."""
    dataframe = pd.read_csv(grid_csv_path)
    if "Teff_K" in dataframe.columns:
        teff_values = dataframe["Teff_K"].to_numpy(dtype=float)
        ebv_columns = [column for column in dataframe.columns if column.startswith("EBV_")]
        if not ebv_columns:
            raise ValueError(f"Ratio grid must include EBV_* columns: {grid_csv_path}")
        ebv_values = np.array([float(column.replace("EBV_", "")) for column in ebv_columns])
        ratio_values = dataframe[ebv_columns].to_numpy(dtype=float)
    else:
        dataframe = pd.read_csv(grid_csv_path, index_col=0)
        try:
            teff_values = dataframe.index.to_numpy(dtype=float)
            ebv_values = np.array(dataframe.columns, dtype=float)
        except ValueError as error:
            raise ValueError(
                "Ratio grid must use either a 'Teff_K' column with 'EBV_*' columns "
                "or a numeric Teff index with numeric EBV headers: "
                f"{grid_csv_path}"
            ) from error
        ratio_values = dataframe.to_numpy(dtype=float)

    interpolator = RegularGridInterpolator(
        (teff_values, ebv_values), ratio_values, bounds_error=False, fill_value=np.nan
    )
    return {
        "path": str(grid_csv_path),
        "teff_values": teff_values,
        "ebv_values": ebv_values,
        "ratio_values": ratio_values,
        "interpolator": interpolator,
    }


def infer_ratio_grid_bounds(ratio_grid):
    return {
        "teff_min": float(np.min(ratio_grid["teff_values"])),
        "teff_max": float(np.max(ratio_grid["teff_values"])),
        "ebv_min": float(np.min(ratio_grid["ebv_values"])),
        "ebv_max": float(np.max(ratio_grid["ebv_values"])),
    }


def load_ratio_data_csv(filepath, aux_quiescent_flux=None, flare_quiescent_flux=None):
    """Load one auxiliary ratio datum in relative-excess or absolute-flux form.

    Absolute input is converted to auxiliary-band excess using the supplied
    quiescent fluxes. The returned value and uncertainty use the same units.
    """
    dataframe = pd.read_csv(filepath)
    if len(dataframe) != 1:
        raise ValueError(f"ratio_data.csv must have exactly 1 row, got {len(dataframe)}")

    row = dataframe.iloc[0]
    if "time" not in row.index:
        raise ValueError("ratio_data.csv is missing required column: time")

    has_relative = all(column in row.index for column in ["value", "err"])
    has_absolute = all(column in row.index for column in ["flux_abs", "err_abs"])
    if has_relative:
        if pd.isna(row["value"]) or pd.isna(row["err"]):
            raise ValueError("ratio_data.csv has missing value/err for relative-input format")
        return {
            "time": float(row["time"]),
            "value": float(row["value"]),
            "err": float(row["err"]),
            "input_mode": "relative",
        }

    if has_absolute:
        if pd.isna(row["flux_abs"]) or pd.isna(row["err_abs"]):
            raise ValueError("ratio_data.csv has missing flux_abs/err_abs for absolute-input format")
        flux_abs = float(row["flux_abs"])
        err_abs = float(row["err_abs"])
        if aux_quiescent_flux is None or flare_quiescent_flux is None:
            raise ValueError(
                "ratio_data.csv uses flux_abs/err_abs. Provide both aux_quiescent_flux "
                "and flare_quiescent_flux as absolute quantities."
            )
        if float(aux_quiescent_flux) <= 0.0:
            raise ValueError("aux_quiescent_flux must be > 0 when using absolute auxiliary flux")
        if float(flare_quiescent_flux) <= 0.0:
            raise ValueError("flare_quiescent_flux must be > 0 when using absolute auxiliary flux")

        aux_quiescent_flux = float(aux_quiescent_flux)
        flare_quiescent_flux = float(flare_quiescent_flux)
        return {
            "time": float(row["time"]),
            "value": flux_abs - aux_quiescent_flux,
            "err": err_abs,
            "input_mode": "absolute",
            "flux_abs": flux_abs,
            "err_abs": err_abs,
            "aux_quiescent_flux": aux_quiescent_flux,
            "flare_quiescent_flux": flare_quiescent_flux,
        }

    raise ValueError(
        "ratio_data.csv must contain either columns (time,value,err) or (time,flux_abs,err_abs)"
    )


def ensure_ratio_param_specs(param_specs, ratio_grid):
    """Append Teff/E(B-V) priors from the grid when they are missing."""
    specs = list(param_specs)
    existing_names = {spec["name"].lower() for spec in specs}
    bounds = infer_ratio_grid_bounds(ratio_grid)

    if "teff" not in existing_names:
        specs.append(
            {
                "name": "teff",
                "prior_type": "uniform",
                "low": bounds["teff_min"],
                "high": bounds["teff_max"],
            }
        )
    if "ebv" not in existing_names:
        specs.append(
            {
                "name": "ebv",
                "prior_type": "uniform",
                "low": bounds["ebv_min"],
                "high": bounds["ebv_max"],
            }
        )
    return specs


def parameter_names(baseline_type="none", n_spline_knots=5, use_ratio_model=False):
    """Return parameter names in model-vector order."""
    names = ["tpeak", "fwhm", "ampl", "sigma"]
    if baseline_type == "sine":
        names.extend(["base_c0", "base_amp", "base_freq", "base_phase"])
    elif baseline_type == "spline":
        names.extend([f"spline_c{i}" for i in range(n_spline_knots)])
    if use_ratio_model:
        names.extend(["teff", "ebv"])
    return names


def truth_vector_from_names(names, truth):
    """Build a truth vector aligned with the selected parameter names."""
    truths = []
    spline_coeffs = truth.get("spline_coeffs")
    for name in names:
        if name.startswith("spline_c") and spline_coeffs is not None:
            idx = int(name.replace("spline_c", ""))
            truths.append(float(spline_coeffs[idx]))
        elif name in truth:
            truths.append(float(truth[name]))
        else:
            truths.append(np.nan)
    return truths


def baseline_model(t, baseline_type="none", params=None, spline_knots=None):
    if baseline_type == "none":
        return np.zeros_like(t)
    if baseline_type == "sine":
        c0, amp, freq, phase = params
        t0 = 0.5 * (np.min(t) + np.max(t))
        return c0 + amp * np.sin(2.0 * np.pi * freq * (t - t0) + phase)
    if baseline_type == "spline":
        if spline_knots is None:
            spline_knots = np.linspace(np.min(t), np.max(t), len(params))
        return CubicSpline(spline_knots, np.asarray(params), bc_type="natural")(t)
    raise ValueError(f"Unknown baseline_type: {baseline_type}")


def interpolate_ratio(teff, ebv, ratio_grid):
    point = np.array([float(teff), float(ebv)], dtype=float)
    return float(np.asarray(ratio_grid["interpolator"](point)).item())


def split_theta(theta, baseline_type="none", n_spline_knots=5, use_ratio_model=False):
    parts = {
        "tpeak": float(theta[0]),
        "fwhm": float(theta[1]),
        "ampl": float(theta[2]),
        "sigma": float(theta[3]),
    }
    index = 4
    if baseline_type == "sine":
        parts["baseline_params"] = np.asarray(theta[index:index + 4], dtype=float)
        index += 4
    elif baseline_type == "spline":
        parts["baseline_params"] = np.asarray(theta[index:index + n_spline_knots], dtype=float)
        index += n_spline_knots
    else:
        parts["baseline_params"] = np.array([], dtype=float)
    if use_ratio_model:
        parts["teff"] = float(theta[index])
        parts["ebv"] = float(theta[index + 1])
    return parts


def model_flux(theta, t, baseline_type="none", spline_knots=None, n_spline_knots=5, use_ratio_model=False):
    parts = split_theta(
        theta,
        baseline_type=baseline_type,
        n_spline_knots=n_spline_knots,
        use_ratio_model=use_ratio_model,
    )
    if baseline_type == "none":
        baseline = np.zeros_like(t)
    elif baseline_type in {"sine", "spline"}:
        baseline = baseline_model(
            t, baseline_type, parts["baseline_params"], spline_knots=spline_knots
        )
    else:
        raise ValueError(f"Unknown baseline_type: {baseline_type}")
    flare = aflare1(t, parts["tpeak"], parts["fwhm"], parts["ampl"])
    return 1.0 + flare + baseline


def posterior_model_fluxes(samples, draw_indices, time, *, baseline_type, spline_knots,
                           n_spline_knots, use_ratio_model, model):
    """Yield model curves in the order selected by a sampler."""
    for index in draw_indices:
        yield model(samples[index], time, baseline_type=baseline_type, spline_knots=spline_knots,
                    n_spline_knots=n_spline_knots, use_ratio_model=use_ratio_model)


def ratio_model_value(
    theta,
    ratio_time,
    ratio_grid,
    baseline_type="none",
    n_spline_knots=5,
    flare_quiescent_flux=None,
):
    parts = split_theta(theta, baseline_type, n_spline_knots, use_ratio_model=True)
    expected_ratio = interpolate_ratio(parts["teff"], parts["ebv"], ratio_grid)
    if not np.isfinite(expected_ratio):
        return np.nan, np.nan
    flare_value = float(
        aflare1(np.array([ratio_time]), parts["tpeak"], parts["fwhm"], parts["ampl"])[0]
    )
    if flare_quiescent_flux is not None:
        flare_value *= float(flare_quiescent_flux)
    return expected_ratio * flare_value, expected_ratio


def posterior_ratio_predictions(samples, draw_indices, theta_best, ratio_data, ratio_grid, *,
                                baseline_type, n_spline_knots, flare_quiescent_flux,
                                model):
    """Evaluate auxiliary predictions for selected draws and a best-fit sample."""
    kwargs = dict(baseline_type=baseline_type, n_spline_knots=n_spline_knots,
                  flare_quiescent_flux=flare_quiescent_flux if ratio_data.get("input_mode") == "absolute" else None)
    auxiliary = []
    ratios = []
    for index in draw_indices:
        value, ratio = model(samples[index], ratio_data["time"], ratio_grid, **kwargs)
        auxiliary.append(value)
        ratios.append(ratio)
    auxiliary = np.asarray(auxiliary, dtype=float)
    auxiliary = auxiliary[np.isfinite(auxiliary)]
    ratios = np.asarray(ratios, dtype=float)
    ratios = ratios[np.isfinite(ratios)]
    best_auxiliary, best_ratio = model(theta_best, ratio_data["time"], ratio_grid, **kwargs)
    return auxiliary, ratios, best_auxiliary, best_ratio


def log_likelihood(
    theta,
    t,
    flux,
    yerr,
    baseline_type="none",
    spline_knots=None,
    n_spline_knots=5,
    ratio_data=None,
    ratio_grid=None,
    flare_quiescent_flux=None,
):
    sigma = theta[3]
    if not np.isfinite(sigma) or sigma <= 0.0:
        return -np.inf
    from tdpy.numerics import logpdf_gaus

    model = model_flux(
        theta,
        t,
        baseline_type=baseline_type,
        spline_knots=spline_knots,
        n_spline_knots=n_spline_knots,
        use_ratio_model=ratio_data is not None and ratio_grid is not None,
    )
    variance = yerr**2 + sigma**2
    result = np.sum(logpdf_gaus(flux, model, np.sqrt(variance)))
    if ratio_data is not None:
        if ratio_grid is None:
            raise ValueError("ratio_grid must be provided when ratio_data is used")
        auxiliary_model, _ = ratio_model_value(
            theta,
            ratio_data["time"],
            ratio_grid,
            baseline_type=baseline_type,
            n_spline_knots=n_spline_knots,
            flare_quiescent_flux=(
                flare_quiescent_flux
                if ratio_data.get("input_mode") == "absolute"
                else None
            ),
        )
        if not np.isfinite(auxiliary_model):
            return -np.inf
        auxiliary_variance = ratio_data["err"] ** 2
        result += logpdf_gaus(ratio_data["value"], auxiliary_model, np.sqrt(auxiliary_variance))
    return result