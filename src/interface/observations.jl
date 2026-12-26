using Missings

const BIN_ID = :surv_logclass
const TRAIN_CLASS = :class_train
const TRAIN_CLASS_MEAN_ID = :class_train_mean
const TRAIN_CLASS_STD_ID = :class_train_std
const TEST_CLASS = :class_test
const TEST_CLASS_MEAN_ID = :class_test_mean
const TEST_CLASS_STD_ID = :class_test_std
const DAYS_COL = Symbol("days_t1.t2")

"""
    _annualized_survival(surv::AbstractVector, days::AbstractVector)::Float64

Constant-hazard (exponential survival) estimate of one-year survival
probability from binary survive/die outcomes observed over variable-length
intervals.

Colonies are pooled by total colony-days at risk rather than by simple
average of their raw survival flags: `hazard = deaths / colony_days`,
annualized as `exp(-hazard * 365.25)`. This avoids conflating "observed over
a short interval" with "high survival" -- pooling raw 0/1 outcomes without
weighting by exposure time systematically favours whichever colonies
happened to be surveyed on shorter intervals, since they had less time
exposed to risk.

# Arguments
- `surv::AbstractVector`: Binary survival outcomes (`1` = survived, `0` =
  died) for a set of colonies.
- `days::AbstractVector`: Corresponding observation interval (days) for each
  colony in `surv`.

# Returns
- `Float64`: Estimated probability of surviving a 365.25-day interval.
"""
function _annualized_survival(surv::AbstractVector, days::AbstractVector)::Float64
    colony_days = sum(days)
    deaths = sum(1 .- surv)
    hazard = deaths / colony_days
    return exp(-hazard * 365.25)
end

"""
    area_to_diam(area::AbstractFloat)::AbstractFloat
    area_to_diam(_::Missing)::Missing

Convert a coral planar area (cm^2) to an equivalent circle diameter (cm).

Assumes the coral footprint is circular. The conversion solves for `d` in
`area = pi * (d/2)^2`, giving `d = sqrt(4 * area / pi)`.

# Arguments
- `area`: Planar area of the coral colony in cm^2. Accepts `AbstractFloat`
  or `Missing`.

# Returns
- `AbstractFloat`: Equivalent circle diameter in cm when input is numeric.
- `Missing`: Returned when `area` is `missing`.

# Examples
```jldoctest
julia> using Kora

julia> area_to_diam(Float64(pi))
2.0

julia> area_to_diam(missing)
missing
```
"""
function area_to_diam(area::AbstractFloat)::AbstractFloat
    return sqrt(4.0 * area / π)
end
function area_to_diam(_::Missing)::Missing
    return missing
end

"""
    adaptive_min_sample_binning(data::Vector, min_samples::Int64)::Vector{Int64}

Adaptive binning ensures each bin has at least `min_samples` samples: calculate maximum possible bins, sort data, sequentially assign samples with minimum-sample enforcement, and distribute remainders to balance bins.
"""
function adaptive_min_sample_binning(data::Vector, min_samples::Int64)::Vector{Int64}
    n = length(data)

    # Maximum bins given minimum-sample constraint:
    n_bins = n ÷ min_samples  # this is an integer division

    # Edge case: insufficient data for even one bin
    if n_bins == 0
        throw(
            ArgumentError(
                "Not enough data points for minimum bin size. Need at least $min_samples samples, got $n"
            )
        )
    end

    # n_bins is now known; apply equal-width bin-assignment:
    target_size = n ÷ n_bins  # This will be >= min_samples
    remainder = n % n_bins

    # Get indices of sorted data
    sorted_indices = sortperm(data)

    # Create bin assignments for each original data point
    bin_assignments = Vector{Int64}(undef, n)

    if remainder == 0
        bin_size = target_size
    end

    # Assign samples to bins sequentially
    current_position = 1

    for bin_idx in 1:n_bins
        if remainder != 0
            # Distribute remainder samples across first few bins
            bin_size = target_size + (bin_idx <= remainder ? 1 : 0)
        end

        # Assign samples to this bin
        this_bin = sorted_indices[current_position:(current_position + bin_size - 1)]
        bin_assignments[this_bin] .= bin_idx
        current_position = (current_position + bin_size)
    end

    return bin_assignments
end

"""
    get_growth_entries(
        standardized_data::DataFrame; use_col::Symbol=:growth_use_all
    )::DataFrame

Extract and prepare rows suitable for growth model fitting from a standardized
EcoRRAP demographic dataset.

Rows are kept when the `use_col` flag (default `growth_use_all`) is `true`,
`survival_use == true`, and both
`size` and `sizenext` are present (not `missing`). A `missing` use-flag is
treated as `false`. Rows with no recorded date between observations
(`days_t1.t2` missing) or a non-positive interval (`days_t1.t2 <= 0`, e.g.
same-day duplicate observations or mortality-imputed rows where `t2` is
backfilled from `t1`'s last known size) are excluded by forcing their
`use_col` flag to `false` -- an annualised rate is undefined over a zero-day
interval. Transitions with zero or negative linear extension (partial
mortality, fragmentation, or measurement noise) are otherwise retained rather
than dropped, so the fitted growth rate reflects net demographic change
rather than only the subset of transitions that happened to grow.

The returned DataFrame adds the following derived columns:
- `diam`: equivalent circle diameter at observation time (cm)
- `diamnext`: equivalent circle diameter at next observation (cm)
- `logdiam`: log base-2 of `diam`
- `growth`: raw area change between observations (cm^2)
- `lin_ext`: linear extension -- diameter change between observations (cm)
- `growth_rate`: annualised linear extension (cm/yr)
- `est_1yo_growth`: estimated diameter after one year at `growth_rate`

# Arguments
- `standardized_data::DataFrame`: Output of `standardize_ecorrap_data!`. Must
  contain columns `survival_use`, `size`, `sizenext`, `taxa`, `days_t1.t2` and the
  column named by `use_col`.
- `use_col::Symbol`: Name of the Bool column marking rows to use for growth fitting
  (default: `:growth_use_all`). Use `:growth_use_noise_k2` to keep only rows whose
  annualised log area ratio is at or above the collator's noise threshold (`-2` sigma of the
  functional group), with `:growth_use_all` as the unfiltered sensitivity option. If the default `:growth_use_all` is absent but the legacy `growth_use` column is
  present, `growth_use` is used and a warning is logged. An `ArgumentError` is thrown if
  the column is absent from `standardized_data`.

# Returns
- `DataFrame`: Filtered and augmented subset of `standardized_data` ready for
  `organize_functional_groups`.

# See Also
`standardize_ecorrap_data!`, `get_survival_entries`, `organize_functional_groups`
"""
function get_growth_entries(
    standardized_data::DataFrame; use_col::Symbol=:growth_use_all
)::DataFrame
    if use_col === :growth_use_all &&
       !hasproperty(standardized_data, :growth_use_all) &&
       hasproperty(standardized_data, :growth_use)
        @warn "Column `growth_use_all` not found; falling back to the legacy `growth_use` column. " *
              "Regenerate the dataset with a collator that writes `growth_use_all`." maxlog = 1
        use_col = :growth_use
    end

    if !hasproperty(standardized_data, use_col)
        available = filter(n -> startswith(n, "growth_use"), names(standardized_data))
        throw(ArgumentError(
            "Growth-use column `$(use_col)` not found in the data; " *
            (isempty(available) ? "the data has no `growth_use*` columns" :
             "available columns include: " * join(available, ", "))
        ))
    end

    # Construct masks to remove unused and missing data

    # Do not use growth data marked for use with no dates between observations,
    # or a non-positive interval (same-day duplicate/mortality-imputed
    # observations, where t2 is backfilled from t1's last known size) -- an
    # annualised rate is undefined for a zero-day interval and would divide by
    # zero.
    # Materialise the column first — Parquet2-backed columns are read-only.
    standardized_data[!, use_col] = Vector{Union{Missing,Bool}}(standardized_data[!, use_col])
    days_col = standardized_data[!, DAYS_COL]
    growth_use_check = ismissing.(days_col) .| (coalesce.(days_col, 1) .<= 0)
    standardized_data[growth_use_check, use_col] .= false

    # Every component must resolve to `true`/`false`, never `missing`: a
    # `missing` anywhere in the row mask throws when used to index. A missing
    # use-flag means "not marked for use", and a row missing either area has no
    # computable growth increment.
    growth_mask = coalesce.(standardized_data[!, use_col], false)
    survived_mask = coalesce.(standardized_data.survival_use, false)
    complete_area_mask =
        .!ismissing.(standardized_data.size) .&& .!ismissing.(standardized_data.sizenext)

    # Remove missing and unused data
    growth_data::DataFrame = standardized_data[
        growth_mask .&& survived_mask .&& complete_area_mask, :
    ]

    # Add diameter column and diameter Next column
    @. growth_data[!, :diam] = area_to_diam(growth_data.size)
    @. growth_data[!, :diamnext] = area_to_diam(growth_data.sizenext)

    # Add log diameter column
    @. growth_data[!, :logdiam] = log(2, growth_data.diam)

    # Add growth and linear extension entries into data frame
    @. growth_data[!, :growth] = growth_data.sizenext - growth_data.size
    @. growth_data[!, :lin_ext] = growth_data.diamnext - growth_data.diam

    days_between_obs = growth_data[!, DAYS_COL]
    growth_data[!, :growth_rate] .=
        passmissing(/).(growth_data.lin_ext, (days_between_obs ./ 365.25))

    @. growth_data[!, :est_1yo_growth] =
        Float64.(growth_data.diam + growth_data.growth_rate)

    # Cast taxa String15 type to string type
    growth_data[!, :taxa] .= String.(growth_data.taxa)

    return growth_data
end

"""
    get_survival_entries(standardized_data::DataFrame)::DataFrame

Extract and prepare rows suitable for survival model fitting from a standardized
EcoRRAP demographic dataset.

Rows are kept when `survival_use == true` and the observation interval
(`days_t1.t2`) is present and positive -- a non-positive or missing interval
(same-day duplicate observations, or a data-entry error placing `t2` before
`t1`) cannot be annualised and is excluded, mirroring the equivalent guard in
[`get_growth_entries`](@ref). For rows where `sizenext` is missing or zero,
the `size` column is used as a fallback so that the `diam_next` column (size
at the next observation) is always populated.

**Assumption:** a `sizenext` of exactly `0.0` is treated as "no second
measurement was recorded" (a data-entry convention), not as a genuine
observation that the colony's area shrank to zero. This assumption is not
verified against the source data dictionary — if the raw data ever encodes a
true zero-area observation, this fallback would silently overwrite it with
`size`, understating any real decline in colony area for that row.

The returned DataFrame adds the following derived columns:
- `diam`: equivalent circle diameter at observation time (cm)
- `diam_next`: equivalent circle diameter at next observation (cm), derived
  from `sizenext`. Not used for fitting; survival models are fit against
  `diam` (start-of-interval size), matching the size-class bins.
- `logdiam`: natural log of `diam`

# Arguments
- `standardized_data::DataFrame`: Output of `standardize_ecorrap_data!`. Must
  contain columns `survival_use`, `size`, `sizenext`, and `taxa`.

# Returns
- `DataFrame`: Filtered and augmented subset of `standardized_data` ready for
  `organize_functional_groups`.

# See Also
`standardize_ecorrap_data!`, `get_growth_entries`, `organize_functional_groups`
"""
function get_survival_entries(standardized_data::DataFrame)::DataFrame
    # Construct masks to remove unused and missing data
    for_survival = standardized_data[:, :survival_use] .== true
    for_survival[ismissing.(for_survival)] .= 0

    # Exclude rows with a missing or non-positive observation interval (see
    # docstring) -- same guard as `get_growth_entries`.
    days_col = standardized_data[!, DAYS_COL]
    invalid_days = ismissing.(days_col) .| (coalesce.(days_col, 1) .<= 0)
    for_survival[invalid_days] .= false

    # If data is "missing" in the sizenext column, fill with data in `size` column
    # `diam_next` is derived from `sizenext`; survival models are fitted on `diam` (start size)
    # Missing entries are filled from `size`
    missing_sizenext = ismissing.(standardized_data.sizenext)
    standardized_data[missing_sizenext, :sizenext] .= standardized_data[
        missing_sizenext, :size
    ]

    # Assumption: sizenext == 0.0 means "not measured" (recording convention),
    # not a genuine observation of the colony shrinking to zero area — see
    # docstring. Treated the same as `missing` and backfilled from `size`.
    zero_size = standardized_data.sizenext .== 0.0
    standardized_data[zero_size, :sizenext] .= standardized_data[zero_size, :size]

    # Only keep data marked for use for survival regressions
    survival_data::DataFrame = standardized_data[for_survival, :]

    # Insert diameter column
    survival_data[!, :diam] .= area_to_diam.(survival_data.size)
    survival_data[!, :diam_next] .= area_to_diam.(survival_data.sizenext)

    # Add log diameter column
    survival_data[!, :logdiam] .= log.(survival_data.diam)

    # Cast taxa String15 type to string type
    survival_data[!, :taxa] .= String.(survival_data.taxa)

    return survival_data
end

function standardize_ecorrap_data!(df::DataFrame)::DataFrame
    # Make all columns lowercase
    rename!(df, Dict(n => lowercase(n) for n in names(df)))

    try
        rename!(df, :area_t1_sqcm => :size, :area_t2_sqcm => :sizenext)
    catch
    end

    try
        rename!(df, :taxon => :taxa, :survival => :surv)
    catch
    end

    # Handle differences between ecorrap data and other combined datasets.
    df.cluster = lowercase.(df.cluster)
    df[df.cluster .== "offshore_northern", :cluster] .= "offshore_north"
    df[df.cluster .== "offshore_central", :cluster] .= "offshore_central"
    df[df.cluster .== "offshore_southern", :cluster] .= "offshore_south"

    # Normalise use-flag columns to Bool: parquet may emit native Bool (true/false)
    # or legacy String ("yes"/"no") depending on the source pipeline/vintage.
    for col in (
        :growth_use_all, :growth_use, :survival_use,
        :growth_use_noise_k2, :growth_use_no_neg, :growth_use_no_outlier
    )
        col in propertynames(df) || continue
        raw = df[!, col]
        if nonmissingtype(eltype(raw)) <: AbstractString
            df[!, col] = [ismissing(x) ? missing : lowercase(String(x)) == "yes" for x in raw]
        end
    end

    return df
end

"""
    collate_functional_groups(
        target::String,
        src_gdf::GroupedDataFrame,
        cluster_name::String;
        reef_name::Union{String,Nothing}=nothing,
        group_col::Symbol=:functional_group
    )::DataFrame

Collect and concatenate all demographic records belonging to a single functional
group and reef cluster.

The functional group of each record is read from the data itself, from the
`group_col` column (default `:functional_group`), which the EcoRRAP data collator
populates with exactly one of the values in `TARGET_GROUPS` per modelled row.
Kora no longer maps species codes to groups: the species-to-group assignment (including
any random split of records recorded under more than one group) is the collator's
responsibility.

Records in the requested cluster (and reef, when `reef_name` is supplied) whose group
equals `target` are concatenated. Records with a missing group are dropped and
records whose group is not `target` are ignored; the number of each is logged via `@info`.

A `Cscape_group` column set to `target` is appended to the result. This column is
**deprecated**: it is retained only so existing scripts keep working and duplicates
`group_col`. Read `group_col` instead.

Throws `ArgumentError` if `group_col` is not a column of the data (the dataset must come
from a collator version that provides it), or if no records are found for `target` in the
specified cluster (or reef, when `reef_name` is supplied).

# Arguments
- `target::String`: Functional group name to collect (matched exactly against `group_col`).
- `src_gdf::GroupedDataFrame`: Demographic data grouped by `(:taxa, :cluster)`
  or `(:taxa, :cluster, :reef)` -- typically the result of applying `groupby`
  to output from `get_growth_entries` or `get_survival_entries`.
- `cluster_name::String`: Reef cluster to extract (e.g., `"offshore_central"`).
- `reef_name::Union{String,Nothing}`: Optional reef name for finer filtering.
  When `nothing` (default), all reefs within the cluster are included.
- `group_col::Symbol`: Column holding each record's functional group
  (default: `:functional_group`).

# Returns
- `DataFrame`: Concatenated records for `target` within the specified cluster, with a
  (deprecated) `Cscape_group` column added.

# See Also
`organize_functional_groups`, `get_growth_entries`, `get_survival_entries`
"""
function collate_functional_groups(
    target::String,
    src_gdf::GroupedDataFrame,
    cluster_name::String;
    reef_name::Union{String,Nothing}=nothing,
    group_col::Symbol=:functional_group
)
    if group_col ∉ propertynames(parent(src_gdf))
        throw(
            ArgumentError(
                "Dataset has no '$(group_col)' column, which holds each record's " *
                "functional group. The dataset must come from an EcoRRAP data collator " *
                "version that provides it."
            )
        )
    end

    parts = DataFrame[]
    n_missing = 0
    n_other = 0
    for (key, sub) in pairs(src_gdf)
        key.cluster == cluster_name || continue
        isnothing(reef_name) || key.reef == reef_name || continue

        grp = sub[!, group_col]
        is_target = [!ismissing(g) && string(g) == target for g in grp]
        n_missing += count(ismissing, grp)
        n_other += count(!ismissing, grp) - count(is_target)
        any(is_target) && push!(parts, sub[is_target, :])
    end

    n_missing > 0 && @info "Dropped $(n_missing) record(s) with a missing '$(group_col)' " *
          "in cluster '$(cluster_name)' (while collating '$(target)')"
    n_other > 0 && @info "Ignored $(n_other) record(s) in cluster '$(cluster_name)' " *
          "belonging to groups other than '$(target)'"

    if isempty(parts)
        msg = "No valid records found for target group '$(target)' in cluster '$(cluster_name)'"
        throw(ArgumentError(msg))
    end

    res = reduce(vcat, parts)

    # Deprecated alias of `group_col`, kept for backward compatibility.
    res[!, :Cscape_group] .= target

    return res
end

"""
    collate_functional_groups(target, group_map::DataFrame, src_gdf, cluster_name; kwargs...)

Deprecated. The species-to-group map `group_map` is no longer used; groups are read from
the data's `functional_group` column. Forwards to the method without `group_map`.
"""
function collate_functional_groups(
    target::String,
    group_map::DataFrame,
    src_gdf::GroupedDataFrame,
    cluster_name::String;
    kwargs...
)
    @warn "Passing a species group map to `collate_functional_groups` is deprecated and " *
        "the map is ignored: groups are read from the data's `functional_group` column." maxlog =
        1
    return collate_functional_groups(target, src_gdf, cluster_name; kwargs...)
end

"""
    organize_functional_groups(
        target_groups::Vector{String},
        gdf::GroupedDataFrame,
        cluster_name::String;
        reef::Union{String,Nothing}=nothing,
        n_bins::Int=10,
        rng::AbstractRNG=Random.default_rng(),
        group_col::Symbol=:functional_group,
        site_col::Symbol=:site_code
    )::OrderedDict

Build an ordered mapping from functional group name to train/test-split
demographic data for use in model fitting.

For each name in `target_groups`, calls `collate_functional_groups` to
assemble the raw records (grouped by the data's `group_col` column), then applies
`train_test_split!` to add size-binned train/test class columns. The result is an
`OrderedDict` keyed by group name, preserving the order of `target_groups`.

# Arguments
- `target_groups::Vector{String}`: Ordered list of functional group names to
  process (e.g., `Kora.TARGET_GROUPS`).
- `gdf::GroupedDataFrame`: Demographic data grouped by `(:taxa, :cluster)` or
  `(:taxa, :cluster, :reef)`, with a `functional_group` column.
- `cluster_name::String`: Reef cluster to extract (e.g., `"offshore_central"`).
- `reef::Union{String,Nothing}`: Optional reef name. When `nothing` (default),
  all reefs in the cluster are included.
- `n_bins::Int`: Target number of size bins passed to `train_test_split!`
  (default: 10).
- `rng::AbstractRNG`: Random number generator for reproducible train/test splits.
- `group_col::Symbol`: Column holding each record's functional group.
- `site_col::Symbol`: Column used as the spatial blocking unit by `train_test_split!`
  (default: `:site_code`, the reef). Use a finer column (e.g. `:plot_uid`) to block by plot.

# Returns
- `OrderedDict{String, DataFrame}`: Keys are functional group names from
  `target_groups`; values are the corresponding DataFrames with train/test
  split columns added in place.

# See Also
`collate_functional_groups`, `train_test_split!`, `process_growth_models`,
`process_survival_models`
"""
function organize_functional_groups(
    target_groups::Vector{String},
    gdf::GroupedDataFrame,
    cluster_name::String;
    reef::Union{String,Nothing}=nothing,
    n_bins=10,
    rng::AbstractRNG=Random.default_rng(),
    group_col::Symbol=:functional_group,
    site_col::Symbol=:site_code
)::OrderedDict
    groupings = OrderedDict(
        fg => train_test_split!(
            collate_functional_groups(fg, gdf, cluster_name; reef_name=reef, group_col),
            n_bins;
            site_col,
            rng
        )
        for fg in target_groups
    )

    return groupings
end

"""
    organize_functional_groups(target_groups, group_map::DataFrame, gdf, cluster_name; kwargs...)

Deprecated. The species-to-group map `group_map` is no longer used; groups are read from
the data's `functional_group` column. Forwards to the method without `group_map`.
"""
function organize_functional_groups(
    target_groups::Vector{String},
    group_map::DataFrame,
    gdf::GroupedDataFrame,
    cluster_name::String;
    kwargs...
)
    @warn "Passing a species group map to `organize_functional_groups` is deprecated and " *
        "the map is ignored: groups are read from the data's `functional_group` column." maxlog =
        1
    return organize_functional_groups(target_groups, gdf, cluster_name; kwargs...)
end

"""
    train_test_split!(df::DataFrame, n_bins::Int; site_col::Symbol=:site_code, rng::AbstractRNG=Random.default_rng())

Split coral demographic data into training and test sets using spatially blocked splitting and size-stratified binning.

Records are split by the unique values of `site_col` (default `:site_code`, the reef): 60% of the values are
assigned to the training set and the rest to the test set, so no value appears in both sets. Blocking by a
finer column (e.g. `:plot_uid`) gives a finer spatial block.

If `site_col` has only one unique value, the split falls back to a random observation-level 60/40 split, in
which repeat records of the same colony can fall in both sets.

The function then ensures that each size bin (created via `adaptive_min_sample_binning`) contains observations
in both the training and test sets. If a bin is empty in either set, it is merged with its neighbor
that has the most observations (Bin Merging). For each resulting bin-set combination, a one-year
survival probability is estimated under a constant-hazard (exponential survival) model, pooling
colonies by total colony-days at risk (`hazard = deaths / colony_days`, annualized as
`exp(-hazard * 365.25)`) rather than by a plain average of raw survival flags, so that colonies
observed over different interval lengths (`days_t1.t2`) contribute in proportion to their actual
exposure to risk. See [`_annualized_survival`](@ref). The reported standard deviation is the
bootstrap standard error of this estimate (resampling colonies, preserving each colony's
survival/interval pairing).

# Arguments
- `df` : Coral demographic data containing at minimum `logdiam`, `surv`, `days_t1.t2`, and `site_col` columns
- `n_bins` : Target number of size bins for stratification
- `site_col` : Column whose unique values are the blocking units (default: `:site_code`)
- `rng` : Random number generator for reproducible splitting (default: `Random.default_rng()`)

# Modifications
The DataFrame is modified in place with the following columns added:
- `BIN_ID` : Integer identifier for the size bin
- `TRAIN_CLASS` : Bin ID if observation is in training set, 0 otherwise
- `TEST_CLASS` : Bin ID if observation is in test set, 0 otherwise
- `TRAIN_CLASS_MEAN_ID` : Annualized survival probability for training observations in each bin
- `TRAIN_CLASS_STD_ID` : Bootstrap standard error of the annualized estimate for training observations
- `TEST_CLASS_MEAN_ID` : Annualized survival probability for test observations in each bin
- `TEST_CLASS_STD_ID` : Bootstrap standard error of the annualized estimate for test observations

# Returns
The modified DataFrame with spatially blocked train/test assignments and bootstrapped statistics.
"""
function train_test_split!(
    df,
    n_bins;
    site_col::Symbol=:site_code,
    rng::AbstractRNG=Random.default_rng()
)
    obs_per_bin = nrow(df) ÷ n_bins
    df[!, BIN_ID] = adaptive_min_sample_binning(df.logdiam, obs_per_bin)

    # Spatial split: split by site to avoid pseudoreplication
    sites = unique(df[!, site_col])
    n_sites = length(sites)

    # Initialize class columns
    df[!, TRAIN_CLASS] .= 0
    df[!, TEST_CLASS] .= 0
    df[!, TRAIN_CLASS_MEAN_ID] .= 0.0
    df[!, TEST_CLASS_MEAN_ID] .= 0.0
    df[!, TRAIN_CLASS_STD_ID] .= 0.0
    df[!, TEST_CLASS_STD_ID] .= 0.0

    # Assign observations to train/test based on site
    local train_mask, test_mask
    if n_sites >= 2
        # Clamp to [1, n_sites-1] so both sets are always non-empty
        n_train_sites = clamp(floor(Int64, n_sites * 0.6), 1, n_sites - 1)
        train_sites = sample(rng, sites, n_train_sites; replace=false)
        test_sites = setdiff(sites, train_sites)
        train_mask = df[!, site_col] .∈ Ref(train_sites)
        test_mask = df[!, site_col] .∈ Ref(test_sites)
    else
        # Only 1 site — fall back to observation-level split
        n = nrow(df)
        n_train = max(1, floor(Int64, n * 0.6))
        train_idx = sort(sample(rng, 1:n, n_train; replace=false))
        train_mask = falses(n)
        train_mask[train_idx] .= true
        test_mask = .!train_mask
    end

    df[train_mask, TRAIN_CLASS] .= df[train_mask, BIN_ID]
    df[test_mask, TEST_CLASS] .= df[test_mask, BIN_ID]

    # Bin Merging (Option 2): Ensure every bin has data in both sets
    # Empty bins are merged with the neighbor having more data
    actual_bins = sort(unique(df[!, BIN_ID]))

    # Helper to calculate and assign annualized-survival bootstrap stats for a
    # set of indices. Resamples (surv, days) row-pairs together so each
    # colony's survival outcome stays linked to its own observation interval
    # -- see `_annualized_survival`.
    function assign_stats!(indices, mean_col, std_col)
        if isempty(indices)
            return nothing
        end

        surv = df[indices, :surv]
        days = df[indices, DAYS_COL]
        valid = .!ismissing.(surv) .& .!ismissing.(days) .& (days .> 0)
        obs = DataFrame(; surv=Float64.(surv[valid]), days=Float64.(days[valid]))
        if isempty(obs)
            return nothing
        end

        samp_strat = BalancedSampling(1000)
        bs = bootstrap(d -> _annualized_survival(d.surv, d.days), obs, samp_strat)
        t_mean = bs.t0[1]
        t_std = stderror(bs)[1]

        df[indices, mean_col] .= t_mean
        return df[indices, std_col] .= t_std
    end

    # First pass: calculate stats for current split
    for i in actual_bins
        assign_stats!(
            findall(df[!, TRAIN_CLASS] .== i),
            TRAIN_CLASS_MEAN_ID,
            TRAIN_CLASS_STD_ID
        )
        assign_stats!(
            findall(df[!, TEST_CLASS] .== i),
            TEST_CLASS_MEAN_ID,
            TEST_CLASS_STD_ID
        )
    end

    # Consolidation pass: merge empty bins
    for i in actual_bins
        train_idx = findall(df[!, TRAIN_CLASS] .== i)
        test_idx = findall(df[!, TEST_CLASS] .== i)

        if isempty(train_idx) || isempty(test_idx)
            # Find neighbor (i-1 or i+1) with most total observations
            neighbors = filter(x -> 1 <= x <= length(actual_bins), [i - 1, i + 1])
            if isempty(neighbors)
                continue
            end

            best_neighbor = first(
                sortperm(
                    [length(findall(df[!, BIN_ID] .== actual_bins[n])) for n in neighbors];
                    rev=true
                )
            )
            neighbor_bin = actual_bins[neighbors[best_neighbor]]

            # Merge this bin into the neighbor
            df[df[!, BIN_ID] .== i, BIN_ID] .= neighbor_bin

            # Update class assignments
            df[
                (df[!, BIN_ID] .== neighbor_bin) .& train_mask,
                TRAIN_CLASS
            ] .= neighbor_bin
            df[
                (df[!, BIN_ID] .== neighbor_bin) .& test_mask,
                TEST_CLASS
            ] .= neighbor_bin

            # Recalculate stats for the merged bin
            assign_stats!(
                findall(df[!, TRAIN_CLASS] .== neighbor_bin),
                TRAIN_CLASS_MEAN_ID,
                TRAIN_CLASS_STD_ID
            )
            assign_stats!(
                findall(df[!, TEST_CLASS] .== neighbor_bin),
                TEST_CLASS_MEAN_ID,
                TEST_CLASS_STD_ID
            )
        end
    end

    return df
end

"""
    scale_feature(data::Vector{<:Real})::Vector{<:Real}

Apply z-score normalization.
"""
function scale_feature(X::Vector{<:Real})::Vector{<:Real}
    X_scaled = (X .- mean(X)) ./ std(X)

    return X_scaled
end
