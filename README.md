# _ardor_

Do stellar flares favor a particular orbital phase, or can a small sample make coincidence look like a pattern? Ardor detects and models flares in photometry so we can test their timing against planetary orbits and stellar rotation. Our main science case is magnetic star-planet interactions. Simulations show how readily small samples can mimic a preferred phase.

## Stellar-wind estimates

We use `tdpy.stellar_magnetism` as the shared implementation of stellar magnetic confinement and scalar Alfvén radii. `SPI_Forward_Models.Orbit_Model_Library.Star` delegates its field, wind, confinement, and radius calculations to TDpy. The estimator is based on the prescriptions discussed in [Whitsett and Daylan (2026)](https://doi.org/10.3847/1538-4357/ae6446).

The default `wind_profile="ardor_legacy"` and `alfven_prescription="ardor_legacy"` preserve the checked-in central-value conventions. To use the published equation 13 with an explicit solar-age extrapolation, set `wind_profile="solar_age"` and `alfven_prescription="whitsett_daylan_2026"`. Field, mass-loss, and wind conventions are documented in TDpy. These scalings are not validated for all M dwarfs, young stars, or arbitrary magnetic geometries.

The uncertainty path now recomputes confinement from each drawn field and mass-loss rate. It also handles an explicitly supplied field without empty sample lists and reports 16th/50th/84th percentiles. This corrects the former reuse of the central confinement parameter and the 32nd/68th-percentile indices. Consequently, earlier uncertainty results are not preserved and need recalculation. The inherited exponent priors and normalization scatter remain modeling assumptions. They do not establish the paper's catalog intervals or observational errors. An inferred mass is kept in solar-mass units, avoiding the earlier double conversion to grams.

For these uncommitted sibling-library changes, install the local TDpy checkout before Ardor:

```bash
python -m pip install -e ../../tansudaylan/tdpy
python -m pip install -e . --no-deps
```

The old TDpy commit pin has been removed. A fresh remote installation needs a TDpy revision containing `stellar_magnetism`. These development changes have not been committed or pushed.

## Repository paths

Set `ARDOR_PATH` to the checkout directory when using Ardor from another location. If it is unset, the package uses its checkout root. Local inputs and generated figures belong in the ignored `data/` and `visuals/` directories.

# Flare Detection Pipeline
`ardor` incorporates a flare detection pipeline to identify, characterize, and validate stellar flares in photometry. The pipeline has four tiers.
- **Tier 0.** Light-curve detrending
- **Tier 1.** Outlier identification
- **Tier 2.** Preliminary model parameterization
- **Tier 3.** Bayesian modeling with `allesfitter` or transdimensional inference with PCAT

The pipeline returns identified flares and their parameters, including epoch, amplitude, duration, and bolometric energy. The implementation is in the `Flare.py` module.

`SMA_detrend()` repeats its periodic fit up to `LS_Iterations` times while the single-term periodogram's false-alarm probability is below 0.3. Previously it performed at most one fit even when more iterations were requested, so affected detrended light curves and downstream results should be reassessed.

Tier 1 now resets the event length and advances its statistics window after rejecting a nearby event. Earlier detections and injection-recovery results involving close events should be reassessed because a rejected event could affect the length or detection of a later event.

Tier 1 ends a candidate when the next sample is at or below its end threshold. Previously an exactly equal sample left the candidate open, which could merge events or miss a flare on a constant baseline. Earlier detections affected by threshold equality should be reassessed.

Tier 2 computes its reduced chi-squared from the number of samples actually fitted and requires at least three samples. Its ten-point $R^2$ check requires ten available samples, and accepted fits must have a finite positive decay rate and half-life. Cutouts stop at gaps exceeding 20 times the median cadence. Earlier cutouts and fits near observing gaps should be reassessed because the previous threshold could include data across a gap. Earlier results for fits truncated by gaps or light-curve boundaries should also be reassessed because their quality statistics could be incorrect. Earlier catalogs should also be checked for candidates with nonpositive or nonfinite decay rates or half-lives.

Tier 2 skips cutouts with masked, complex, nonfinite, zero, or negative uncertainties. Earlier catalogs containing such uncertainties should be reassessed, since masked cutout values could be written as ordinary numbers, invalid uncertainties outside the fitted decay could be saved, and the $R^2$ criterion could accept a fit even when its chi-squared was invalid.

Tier 2 rejects time or detrended flux with masked samples before writing outputs. Earlier runs could use hidden underlying values or mishandle gaps, so affected flare fits should be reassessed.

For events lasting at least 15 cadences, Tier 2 fits up to 15 available decay samples. Previously, events lasting 1000 or more cadences fell back to three samples, which could change fit parameters and acceptance; affected results should be reassessed.

When `graphics_tier2=True`, `tier2()` saves flare cutouts as 300 dpi PNG files by default. Set `typefileplot='pdf'` to save PDF cutouts instead; the selection applies to accepted and rejected candidates.

Tier 3 skips a flare when its host-parameter query fails or its temperature or radius and their uncertainties are missing or invalid, and reports the error. Earlier versions substituted a 4000 K star with one solar radius after a failed query, so affected flare energies and catalogs should be reassessed.

Tier 3 resumes each cutout whose matching corner-plot file is absent, including earlier failed events and events with the same number in another sector. A corner-plot filename alone does not validate the fit. Catalog rows are appended before the corner plot is copied, so check the catalog for duplicate rows after an interrupted run.

New Tier 3 catalog rows put the flare number and TESS-relative epoch in their labeled columns for both cadences. Earlier 20-second rows swapped those two fields, and earlier unit-header rows had one fewer field than the column header. Existing catalogs are appended to, not repaired; review their provenance before using or correcting them.

For standard Tier 2 filenames, Tier 3 records each cutout's sector and cadence from its filename. For other filenames it uses the `sector` and `fast` arguments. Earlier runs used those arguments for every row, so catalogs from mixed-sector or mixed-cadence runs also need review.

For two- and three-component flare fits, the energy uncertainty calculation now samples each component's own width and amplitude and integrates each sampled model. Earlier multi-component energy uncertainties used incorrect parameter indices and retained the nominal flare area, so they should be recalculated.

For solar EVE Level 2 lines files, `EVE_data_extract()` converts the TAI seconds since 1958-01-01 defined in the [EVE Level 2 readme](https://lasp.colorado.edu/eve/data_access/eve_data/products/level2/EVE_L2_V8_README.pdf) to Julian Date on the TAI scale. These times are not barycentric corrected. The reader takes line and band wavelength limits from the file's metadata and reports the selected line or band name. It supports the `HI` line or diode and the seven named GOES-14 and MEGS bands; unsupported channel names and simultaneous line and diode selection raise before opening the file. It returns an empty light curve when no cadences survive quality filtering; quadratic detrending requires at least three distinct finite times. Earlier Ardor versions used an incorrect time conversion and some incorrect channel metadata, so previously derived EVE epochs and wavelength labels require reassessment. `tier2()` labels its output epochs as BJD and rejects light curves returned directly by `EVE_tier0()`. Copying EVE times into an untagged light curve does not make them BJD.

For CHEOPS, `TESS_data_extract(..., inst='CHEOPS')` returns the file's `MJD_TIME` values unchanged. `tier0_CHEOPS()` likewise leaves its supplied times unchanged and marks their time system as unspecified by default, so `tier2()` rejects them. Pass `time_system='BJD'` only after independently establishing that the supplied values are barycentric Julian dates. Adding the MJD-to-JD offset alone does not establish a barycentric correction or time scale. Previously reported CHEOPS BJD epochs should be checked against the input time convention.

![](../ardor/graphics/Ardor_T1_T2_Rescale.jpg)

![](../ardor/graphics/Allesfitter.png)

## Variable-count PCAT fits

The existing `tier3()` pipeline uses Allesfitter to compare fixed models with up to three flare peaks. For a variable number of flares, install the optional PCAT backend and run the Tier 2 cutouts through `tier3_pcat()`:

```bash
pip install -e '.[pcat]'
```

```python
from ardor.Flares.pcat_flares import tier3_pcat

fits = tier3_pcat(
	tier_2_output_dir="path/to/tier2/flare_csvs",
	tier_3_output_dir="path/to/pcat/results",
	host_name="TIC_123456",
	numbswep=20000,
	max_flares=10,
)
```

Each flare cutout gets its own PCAT run directory. The PCAT posterior retains the sampled flare count and catalog samples instead of forcing them into the fixed-count Allesfitter CSV schema. A simulated end-to-end example is available with `python examples/pcat_variable_flares.py --smoke`.

The [variable-flare notebook](examples/pcat_variable_flares.ipynb) runs the
same synthetic Tier 2 input through `tier3_pcat()` and displays the full-baseline
fit and sampled flare-count distribution. Install the optional interactive
renderer with `python -m pip install -e '.[bokeh]'`. The notebook then writes
hoverable HTML views of the flux posterior and flare-count posterior beside the
static figures under `examples/visuals/`. The notebook runs 1,200 sweeps.
Convergence and recovery rates require separate analyses.

## Testing flare recovery
We inject simulated flares into real light curves and measure recovery and precision-recall across flare parameter space. These results show which signals the pipeline detects and which it misses.

![](../ardor/graphics/Injection_Recovery_Parameters.png)

## Roman flare fits

Install the Roman sampling dependencies with `pip install -e '.[roman]'`.
The MCMC and nested samplers share the flare model and CSV loader in
`ardor.Roman.flare_model`. Both build custom KDE priors with
`tdpy.numerics.build_kde_prior_from_samples`, retaining their existing grid
normalization and prior metadata.
`ardor.Roman.flare_color.create_syn_lc()` interprets the requested spot period
and returned times in days. Earlier synthetic light curves generated with spot
modulation used a period 1,440 times longer than requested and need regeneration.
The single-band Roman injection-recovery workflow uses a seeded random generator
for both the synthetic baseline and injected flares. Its time and flare widths
are in days, and its integrated relative flux is in days. It does not need
multi-band flare-ratio tables for this single-band calculation.
For multi-band flare injections, each event's F146 fractional amplitude is
converted independently using the F087/F146 and F213/F146 flare-flux ratios
and the supplied quiescent fluxes. Earlier multi-band injections used incorrect
amplitude scaling and need regeneration.
The blackbody ratio-grid exporter preserves fractional temperatures and the
reddening values used for the calculation. Earlier grids exported with fractional
temperatures or reddening steps finer than 0.1 need regeneration before use.

# Statistical Tests
For a particular planetary system, we test whether the observed flare phases are consistent with a uniform distribution. Ardor provides two approaches:
- Goodness-of-fit (GoF) tests
- Unbinned Likelihood Analysis

Both use flare epochs folded on the planetary orbital period and return test statistics. Interpreting them also requires considering observing coverage and the assumptions of the chosen test.

## GoF Tests
Ardor supports the Kolmogorov-Smirnov (KS), Anderson-Darling (AD), and Kuiper (KU) tests, using `scipy`, `skgof`, and `astropy`, respectively. Each compares the empirical cumulative distribution function (eCDF) of the phase-folded flare epochs with the assumed uniform distribution. The statistic has a corresponding null distribution. Under the uniform-phase assumption, the p-value is the probability of obtaining a statistic at least as extreme as the observed one. A small p-value is evidence against uniform timing. To describe a phase-dependent pattern, fit the flare phases directly.

## Unbinned Likelihood Analysis
We fit the phase distribution with a von Mises probability density function (PDF):

$$ f(x \mid \mu, \kappa) = \frac{\exp\left[\kappa \cos(x-\mu)\right]}{2\pi I_{0}(\kappa)}. $$
The von Mises distribution is the circular counterpart of a Gaussian. Phases just below 1 and just above 0 are neighbors on the orbit, so flares clustered across that boundary remain together. The location parameter sets the peak's phase, and the concentration parameter sets how tightly the flares cluster around it. Ardor finds these parameters by minimizing the negative log-likelihood with `scipy.optimize.minimize`.

![](../ardor/graphics/CDF+VM_Poster.png)
# Acknowledgements

The development of ardor has been supported by the McDonnell Center for Space Sciences at Washington University in St. Louis.
