# Fitting Models from EcoRRAP Data

## Overview

Kora ships with bundled growth and survival models fitted to offshore northern Great Barrier
Reef data from the Ecological and Reef Restoration Action Program (EcoRRAP). These models
are loaded automatically at startup and are used whenever `initialize_reef` is called without
providing custom models.

If sites are in a different region, or if models constrained by a specific reef
or time period are needed, custom models can be fitted from raw EcoRRAP demographic survey data. The fitting
process produces `PolyGrowthModel` and `PolySurvivalModel` objects. Both can be serialised to
JSON and reloaded in future sessions without refitting.

The recommended entry point for most users is `process_ecorrap_models`, which handles the
full pipeline in one call. The sections below also document the individual steps for users
who need finer control.

## Required Input Files

Two CSV files are required.

### Coral demographic survey data

The first file contains paired colony observations. Each row records the same colony at two
time points. The minimum required columns are listed in the table below.

| Column | Type | Description |
|---|---|---|
| `area_t1_sqcm` | numeric | Colony area at first observation, in $\text{cm}^2$ |
| `area_t2_sqcm` | numeric | Colony area at second observation, in $\text{cm}^2$ |
| `taxon` | string | Species or taxon code |
| `survival` | integer | 1 if colony was alive at second observation, 0 if dead |
| `growth_use` | boolean | `true` if the row should be used for growth model fitting |
| `survival_use` | boolean | `true` if the row should be used for survival model fitting |
| `days_t1.t2` | numeric | Number of days between the two observations |

A site or location identifier column is also expected. The `cluster` column is used during
regional grouping and must be present. A `site_code` column is used for spatial train/test
splitting and should be included if available.

The function `standardize_ecorrap_data!` normalises column names automatically before any
further processing. It renames `area_t1_sqcm` to `size`, `area_t2_sqcm` to `sizenext`,
`taxon` to `taxa`, and `survival` to `surv`. It also standardises cluster name strings
to match the expected internal values. Manual column renaming is not required before
calling any of the processing functions.

### Species-to-functional-group mapping

The second file maps each taxon code to a functional group recognised by Kora. It requires
at minimum two columns.

| Column | Type | Description |
|---|---|---|
| `Code` | string | Taxon code matching the `taxon` column in the survey data |
| `Cscape_group` | string | Functional group identifier, must be one of the five values listed below |

The five valid functional group identifiers are drawn from `Kora.TARGET_GROUPS`.

| Identifier | Common name |
|---|---|
| `acro_table` | Tabular Acropora |
| `acro_corym` | Corymbose Acropora |
| `corym_non_acro` | Branching non-Acropora |
| `small_massive` | Small Massives |
| `large_massive` | Large Massives |

Any taxon code that does not appear in the mapping file, or that maps to a group not in
`Kora.TARGET_GROUPS`, will be silently excluded from the fitted models.

## Fitting Both Models in One Call

For most workflows, `process_ecorrap_models` is the recommended entry point; it handles the full pipeline in one call. Individual steps are documented below for workflows requiring finer control.

```julia
using Kora

results = process_ecorrap_models(
    "ecorrap_demographics.csv",
    "taxon_group_mapping.csv";
    region="Offshore_North",
    output_dir="my_models"
)

growth_fits   = results.growth_fits
survival_fits = results.survival_fits
```

The `region` keyword is used to label the saved JSON files and is stored in the file header
for reference. It does not affect which data are used for fitting. The files are saved as
`<region>_growth_models.json` and `<region>_survival_models.json` in `output_dir`.

The `degree` keyword sets the polynomial degree for both models (default is 2). If different degrees are needed for growth and survival, use `process_growth_models` and
`process_survival_models` separately.

## Processing Data Step by Step

Intermediate outputs can be inspected or modified by calling the individual steps directly.

### Loading and standardising the survey data

```julia
using CSV, DataFrames, Kora

ecorrap_data = CSV.read("ecorrap_demographics.csv", DataFrame; missingstring=["NA", ""])
Kora.standardize_ecorrap_data!(ecorrap_data)
```

`standardize_ecorrap_data!` modifies the DataFrame in place and returns it. After this call,
column names follow the internal convention used by all downstream functions.

### Extracting growth and survival entries

```julia
growth_data   = Kora.get_growth_entries(ecorrap_data)
survival_data = Kora.get_survival_entries(ecorrap_data)
```

`get_growth_entries` removes rows not suitable for growth regression and adds derived columns
including colony diameter, log diameter, linear extension, and annualised growth rate.
`get_survival_entries` removes rows not suitable for survival regression and adds colony
diameter at the time of the mortality event.

### Grouping by taxa and region

```julia
using DataFrames, CSV

growth_gdf   = groupby(growth_data,   [:taxa, :cluster])
survival_gdf = groupby(survival_data, [:taxa, :cluster])
```

`taxon_group_mapping.csv` is a user-supplied lookup table that maps each taxon code (as it
appears in the raw EcoRRAP dataset) to one of Kora's functional groups. It must have four
columns:

| Column | Description |
|--------|-------------|
| `Dataset` | Source dataset name, e.g. `juv_quadrat` or `photogrammetry` |
| `Code` | Taxon identifier as it appears in the raw data |
| `Updated.name` | Full species name (may be `NA`) |
| `Cscape_group` | Functional group label used by Kora, e.g. `acro_table`, `large_massive` |

A minimal example:

```
Dataset,Code,Updated.name,Cscape_group
juv_quadrat,Acropora,,acro_table and acro_corym
juv_quadrat,Porites,,large_massive
photogrammetry,Acor,Acropora corymbose,acro_corym
photogrammetry,Atab,Acropora table,acro_table
photogrammetry,Pmas,Porites massive,large_massive
```

The `Cscape_group` values must correspond to the functional group identifiers listed in
`Kora.TARGET_GROUPS`.

```julia
group_map = CSV.read("taxon_group_mapping.csv", DataFrame; missingstring="NA")
group_map.Code .= String.(group_map.Code)

growth_groupings   = Kora.organize_functional_groups(
    Kora.TARGET_GROUPS, group_map, growth_gdf, "offshore_north"
)
survival_groupings = Kora.organize_functional_groups(
    Kora.TARGET_GROUPS, group_map, survival_gdf, "offshore_north"
)
```

The cluster name passed to `organize_functional_groups` must match the normalised cluster
label produced by `standardize_ecorrap_data!`. The three cluster labels produced after
normalisation are `"offshore_north"`, `"offshore_central"`, and `"offshore_south"`.

`organize_functional_groups` returns an `OrderedDict` mapping each functional group identifier
to its corresponding DataFrame, with a train/test split already applied.

## Fitting the Models

### Colony-interval GP and boosted hazard models

The study-local checkout additionally exposes `fit_gp_hazard` and
`fit_evotree_hazard`. These accept **already selected training** vectors of
initial diameter (cm), binary survival and observation duration (years). They
do not create partitions, re-map taxa or convert photo-transect cover to survival.

```julia
gp = Kora.fit_gp_hazard(diameter_train, survived_train, years_train;
    lambda=100.0, n_knots=20)
trees = Kora.fit_evotree_hazard(diameter_train, survived_train, years_train;
    max_depth=2, nrounds=100, seed=20261103)
predictions = Kora.predict_hazard(gp, diameter_test, years_test)
```

Both fit the same Bernoulli interval-death likelihood:
`P(survive) = exp(-years * exp(log_annual_hazard(diameter)))`.
The GP is an unconstrained, reduced-rank integrated-Wiener MAP size effect,
not a squared-exponential GP or an HMC posterior sampler. Scaling/knots use
training data only. Its natural-spline tails extrapolate linearly in log size.
The trees use a custom CPU gradient/Hessian hook for this exact likelihood,
not ordinary classification, Poisson regression or post-fit recalibration.
Duration offsets remain in the training cache; saved tree predictions represent
annual log hazard. The adapter uses EvoTrees **0.20.0** internal interfaces,
pins that version and refuses an unvalidated version. It does not mutate
EvoTrees' global loss registry or change its standard losses.

No pooled-data diameter cap or artificial survival probability clamp is
applied. `predict_hazard` returns `annual`, `interval`, `log_hazard`,
`outside_training_support` and `numerical_probability_boundary`. Callers must
report these diagnostics and use the log-hazard likelihood when scoring extreme
probabilities. Unsupported training/convergence raises `HazardFitFailure`;
invalid inputs raise `ArgumentError`. Neither method manufactures uncertainty:
the study driver supplies training-only block tuning and whole-plot bootstrap
bands, conditional on the selected hyperparameters.

Individual fitted hazards are callable annual-survival functions for positive
diameters; zero diameter returns zero as in the existing simulation API.
`IntervalSurvivalModel(names, fitted_functions)` supplies an
`AbstractCoralBehavior` collection to `initialize_reef`. The collection must
follow the simulation's functional-group order. These objects are not supported
by the existing polynomial JSON/AOT or spline-version-2 loaders. The study keeps
trusted local Julia serializations together with source/environment hashes;
do not load unknown/untrusted serializations or claim cross-version portability.
Simulation initialization and external observation matching remain separate work.

Once the groupings are prepared, the fitting step is straightforward.

```julia
growth_fits = Kora.fit_growth_models(growth_groupings; degree=2)
survival_fits = Kora.fit_survival_models(survival_groupings; degree=2)
```

The `degree` keyword controls the degree of the polynomial fitted to log-transformed colony
diameter. The default of 2 (quadratic) is appropriate for most EcoRRAP datasets. A higher
degree may capture more complex growth curves but is more likely to overfit if the sample
size per group is small.

Both functions return model objects that carry per-group fitted functions as well as
train and test performance metrics including RMSE, R-squared, Pearson, Spearman, and
Kendall correlations.

### Natural cubic regression splines

Reef-specific fitting holds out entire composite plots when only one site is
available, using `(reef, site_code, habitat_type, depth_cat, plot)` as identity.
At least two plots with complete identifiers are required. If colony IDs are
present, colonies recorded across plots are rejected. There is no random-row
fallback. Multi-site data retains the existing site-blocked split. This applies
to both polynomial and spline processing; annualized survival targets are unchanged.
Previously saved reef-specific fits and validation figures must be regenerated
to use the new assignments.

Spline fits are opt-in; polynomial defaults are unchanged:

```julia
growth_splines = Kora.fit_growth_spline_models(growth_groupings; n_knots=3)
survival_splines = Kora.fit_survival_spline_models(survival_groupings; n_knots=3)
```

These fit least squares against natural-log diameter, using three **interior**
training-quantile knots plus two training boundary knots. The log predictor is
centred and scaled before fitting in Float64; predictions use stored Float32
parameters. Duplicate/rank-deficient knots are reduced with a warning, down to a
linear spline. Fewer than two distinct training diameters raises an error.
Survival retains the existing per-row annualized bin responses and bin-count
weighting; it does not apply a logistic link.

Growth uses training-only range limits, the observed response below the minimum
training diameter, and the training maximum growth cap. Both splines have natural
linear tails. Spline growth additionally limits shrinkage to the current diameter
to avoid negative colony sizes. Zero diameter produces zero growth/survival;
negative or nonfinite diameters raise an error. Survival predictions are clamped
to `[0, 1]`. These safeguards do not change existing polynomial callables.

Scalar spline prediction accumulates basis contributions directly, without
temporary arrays, including in the linear tails. This optimization preserves
the Float32 accumulation order, stored parameters and JSON format.

The file-processing APIs accept `model_family=:spline, n_knots=3`. The combined
processor accepts `growth_model_family` and `survival_model_family` independently.
Spline output filenames contain `_spline`, avoiding replacement of polynomial files.
A supplied RNG is forwarded to spatial splitting. Updated EcoRRAP tables containing
`growth_use_no_neg` but no `growth_use` use that flag, modelling usual growth
without negative-growth transitions. An explicit existing `growth_use` is preserved.

Spline JSON is version 2, and has a separate loader:

```julia
Kora.save_models(growth_splines, "growth_splines.json")
gm = Kora.load_spline_models("growth_splines.json")
```

Each entry stores `type`, `name`, `dtype`, range limits, `basis`, `predictor`,
`log_center`, `log_scale`, ordered boundary/interior `knots`, `coefficients`,
`extrapolation`, and `constraints`. The basis ordering is intercept, scaled log
diameter, then the natural truncated-power contrasts in knot order. Performance
keeps the usual train/test metric arrays; nonfinite metrics round-trip as JSON
`null`. Loaded splines can be passed explicitly to native `initialize_reef`.
The version-1 polynomial loaders, bundled defaults and AOT/WASM entry points
remain polynomial-only.

For fair held-out comparisons, use identical data assignments and preprocessing
for each family, training-defined survival bins, and
`fit_growth_models(...; training_limits=true)` for the polynomial baseline.
Existing growth performance fields assess next-year diameter, not growth-rate
R-squared. Independent comparison scores should state their response and weighting.

## Saving and Loading Model Files

### Saving to JSON

```julia
Kora.save_models(growth_fits, "my_region_growth.json"; region="My Region")
Kora.save_models(survival_fits, "my_region_survival.json"; region="My Region")
```

The JSON files record the polynomial coefficients, numeric range limits, performance metrics,
a fitted-at timestamp, and the region label. The `format_version` field is set to 1 and is
checked on load; an informative error is raised if the version is not supported by the
installed Kora release. For the full field-by-field schema and an annotated example, see
[Fitted Model Files (JSON)](../reference/input-data-reference.md#section-3-fitted-model-files-json)
in the Input Data Reference.

### Loading from JSON

```julia
gm = Kora.load_models("my_region_growth.json")
sm = Kora.load_models("my_region_survival.json")
```

`load_models` inspects the `model_kind` field in the file and returns either a
`PolyGrowthModel` or `PolySurvivalModel`. The return value is ready to pass directly to
`initialize_reef`.

### Checking that growth and survival files match

If it is unclear whether two model files were fitted from the same dataset and fitting run,
use `check_model_pair_skew` to compare their fitted-at timestamps.

```julia
Kora.check_model_pair_skew("my_region_growth.json", "my_region_survival.json")
```

If the timestamps differ by more than 24 hours (the default threshold), a warning is emitted.
A large timestamp gap suggests the files may have come from separate fitting runs on different
data subsets, which would produce inconsistently parameterised model pairs. No error is
raised; the warning is advisory.

## Using Custom Models in a Simulation

Pass the loaded models to `initialize_reef` via the `growth_models` and `survival_models`
keyword arguments.

```julia
using Random, Kora

gm = Kora.load_models("my_region_growth.json")
sm = Kora.load_models("my_region_survival.json")

reef = Kora.initialize_reef(;
    n_timesteps=50,
    n_locs=20,
    area=100.0,
    density=15,
    growth_models=gm,
    survival_models=sm
)

Kora.initialize_coral_population!(reef)

environ = Kora.generate_example_environment(50, 20)
Kora.run_model!(reef, environ; rng=Random.default_rng())
```

Any call to `initialize_reef` that does not supply explicit model arguments falls back to
the package-level defaults, which are the bundled offshore northern GBR models loaded from
`assets/models/offshore_north_growth_models.json` and
`assets/models/offshore_north_survival_models.json` at package load time.
