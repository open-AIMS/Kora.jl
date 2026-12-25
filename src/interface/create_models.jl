using Random
using Statistics, StatsBase
using CSV
using DataFrames
using Kora

const _FILE_READERS = Dict{String,Function}(
    ".csv" => (f) -> CSV.read(f, DataFrame; missingstring=["NA", ""]),
    ".parquet" =>
        (f) -> error("Parquet2 must be loaded to read .parquet files: `using Parquet2`"),
    ".arrow" => (f) -> error("Arrow must be loaded to read .arrow files: `using Arrow`")
)

function _read_datafile(filepath::String)::DataFrame
    ext = lowercase(last(splitext(filepath)))
    reader = get(_FILE_READERS, ext, nothing)
    isnothing(reader) && throw(ArgumentError("Unsupported file format: '$ext'"))
    return reader(filepath)
end

"""
    process_growth_models(
        ecorrap_data_file::String;
        region::String = "offshore_central",
        degree::Int = 2,
        save_model::Bool = true,
        output_dir::String = ".",
        target_groups::Union{Vector, Nothing} = nothing,
        seed::Int = 101,
        rng::Union{AbstractRNG, Nothing} = nothing,
        site_col::Symbol = :site_code,
        growth_use_col::Symbol = :growth_use_all,
        fit_target::Symbol = :bin_mean
    )

Process EcoRRAP data to create growth models for coral functional groups.

Each record's functional group is read from the dataset's `functional_group` column
(one of `Kora.TARGET_GROUPS`), as written by the EcoRRAP data collator. The species-to-group
map is the collator's responsibility; a second positional `functional_group_file`
argument is still accepted for backward compatibility but is deprecated and ignored.

# Arguments
- `ecorrap_data_file::String`: Path to the EcoRRAP CSV data file
- `region::String`: Region to process (default: "offshore_central")
- `degree::Int`: Polynomial degree for growth models (default: 2)
- `plot_validation::Bool=true`: Whether to plot model performance (default: `true`)
- `save_model::Bool`: Whether to serialize model to disk (default: true)
- `output_dir::String`: Directory to save model (default: Kora package assets
- `target_groups::Union{Vector, Nothing}`: Target groups to use (default: Kora.TARGET_GROUPS)
- `seed::Int`: Random seed for reproducibility (default: 101)
- `rng::Union{AbstractRNG, Nothing}`: Random number generator (default: constructed from `seed`)
- `site_col::Symbol`: Column whose unique values are the train/test blocking units (default: `:site_code`, the reef; e.g. `:plot_uid` to block by plot). See `train_test_split!`
- `growth_use_col::Symbol`: Bool column marking rows to use for growth fitting (default: `:growth_use_all`; e.g. `:growth_use_noise_k2`). See `get_growth_entries`
- `fit_target::Symbol`: Regression target for growth, `:bin_mean` (default; mean growth of the training records in each size bin) or `:records` (each record's own growth). See `fit_growth_models`

# Returns
- `NamedTuple`: Contains `growth_fits`, `growth_groupings`

# Example
```julia
results = process_growth_models(
    "ecorrap_unified.parquet";
    region="offshore_central"
)

growth_models = results.growth_fits
```
"""
function process_growth_models(
    ecorrap_data_file::String;
    region::String="offshore_central",
    reef::Union{String,Nothing}=nothing,
    degree::Int64=2,
    plot_validation::Bool=false,
    save_model::Bool=true,
    output_dir::String=".",
    target_groups::Union{Vector,Nothing}=Kora.TARGET_GROUPS,
    n_bins::Int64=10,
    seed::Int64=101,
    rng::Union{AbstractRNG,Nothing}=nothing,
    site_col::Symbol=:site_code,
    growth_use_col::Symbol=:growth_use_all,
    fit_target::Symbol=:bin_mean
)
    # Set up random number generator if not provided
    if isnothing(rng)
        rng = Random.seed!(seed)
    end

    # Cluster names are lowercased by `standardize_ecorrap_data!`
    region = lowercase(region)

    # Load and process EcoRRAP data
    @info "Loading EcoRRAP data from: $ecorrap_data_file"
    ecorrap_data = _read_datafile(ecorrap_data_file)

    # Standardize data
    ecorrap_data = standardize_ecorrap_data!(ecorrap_data)

    @info "Extracting growth entries..."
    ecorrap_growth = get_growth_entries(ecorrap_data; use_col=growth_use_col)

    if !isnothing(reef)
        if reef ∉ ecorrap_growth.reef
            throw(ArgumentError("Reef $reef not in provided data file"))
        end
    end

    # Group by taxa and cluster (and reef if provided)
    growth_gdf = if isnothing(reef)
        groupby(ecorrap_growth, [:taxa, :cluster])
    else
        groupby(ecorrap_growth, [:taxa, :cluster, :reef])
    end

    # Organize functional groups
    @info "Organizing functional groups for region: $region"
    growth_groupings = organize_functional_groups(
        target_groups, growth_gdf, region; reef, n_bins, site_col
    )

    # Fit models
    @info "Fitting growth models (degree=$degree)..."
    growth_fits = Kora.fit_growth_models(growth_groupings; degree=degree, fit_target=fit_target)

    # Generate validation plots if requested and extension is available
    if plot_validation && (length(methods(Kora.viz.growth_performance_plots)) > 0)
        @info "Generating validation plots..."
        Kora.viz.growth_performance_plots(growth_groupings, growth_fits)
    end

    # Save model if requested
    if save_model
        fn = "$(region)"
        if !isnothing(reef)
            fn *= "_$(reef)"
        end
        _save_growth_model(growth_fits, output_dir; fn="$(fn)_growth_models", region=region)
    end

    @info "Growth model processing complete!"

    return (
        growth_fits=growth_fits,
        growth_groupings=growth_groupings
    )
end

"""
    process_survival_models(
        ecorrap_data_file::String;
        region::String="offshore_central",
        degree::Int64=2,
        save_model::Bool=true,
        output_dir::String=".",
        plot_validation::Bool=true,
        target_groups::Union{Vector, Nothing}=nothing,
        seed::Int64=101,
        rng::Union{AbstractRNG, Nothing}=nothing,
        site_col::Symbol=:site_code
    )

Process EcoRRAP data to create survival models for coral functional groups.

Each record's functional group is read from the dataset's `functional_group` column
(one of `Kora.TARGET_GROUPS`), as written by the EcoRRAP data collator. The species-to-group
map is the collator's responsibility; a second positional `functional_group_file`
argument is still accepted for backward compatibility but is deprecated and ignored.

# Arguments
- `ecorrap_data_file::String`: Path to the EcoRRAP CSV data file
- `region::String`: Region to process (default: "offshore_central")
- `degree::Int`: Polynomial degree for survival models (default: 2)
- `save_model::Bool`: Whether to serialize model to disk (default: true)
- `output_dir::String`: Directory to save model (default: Kora package assets)
- `plot_validation::Bool`: Whether to generate validation plots (default: `true`)
- `target_groups::Union{Vector, Nothing}`: Target groups to use (default: Kora.TARGET_GROUPS)
- `seed::Int64`: Random seed for reproducibility (default: 101)
- `rng::Union{AbstractRNG, Nothing}`: Random number generator (default: constructed from `seed`)
- `site_col::Symbol`: Column whose unique values are the train/test blocking units (default: `:site_code`, the reef; e.g. `:plot_uid` to block by plot). See `train_test_split!`

# Returns
- `NamedTuple`: Contains `survival_fits`, `survival_groupings`

# Example
```julia
results = process_survival_models(
    "ecorrap_unified.parquet";
    region = "offshore_central",
    plot_validation = true
)

survival_models = results.survival_fits
```
"""
function process_survival_models(
    ecorrap_data_file::String;
    region::String="offshore_central",
    reef::Union{String,Nothing}=nothing,
    degree::Int=2,
    save_model::Bool=true,
    output_dir::String=".",
    plot_validation::Bool=true,
    target_groups::Vector{String}=Kora.TARGET_GROUPS,
    n_bins=10,
    seed::Int=101,
    rng::Union{AbstractRNG,Nothing}=nothing,
    site_col::Symbol=:site_code
)
    # Set up random number generator
    if rng === nothing
        rng = Random.seed!(seed)
    end

    # Cluster names are lowercased by `standardize_ecorrap_data!`
    region = lowercase(region)

    # Load and process EcoRRAP data
    @info "Loading EcoRRAP data from: $ecorrap_data_file"
    ecorrap_data = _read_datafile(ecorrap_data_file)

    # Standardize data
    ecorrap_data = standardize_ecorrap_data!(ecorrap_data)

    @info "Extracting survival entries..."
    ecorrap_survival = get_survival_entries(ecorrap_data)

    # Group by taxa and cluster
    if isnothing(reef)
        survival_gdf = groupby(ecorrap_survival, [:taxa, :cluster])
    else
        survival_gdf = groupby(ecorrap_survival, [:taxa, :cluster, :reef])
    end

    # Organize functional groups
    @info "Organizing functional groups for region: $region"
    surv_groupings = organize_functional_groups(
        target_groups, survival_gdf, region; reef, n_bins, site_col
    )

    # Fit models
    @info "Fitting survival models (degree=$degree)..."
    surv_fits = Kora.fit_survival_models(surv_groupings; degree=degree)

    # Generate validation plots if requested and extension is available
    if plot_validation && (length(methods(Kora.viz.survival_performance_plots)) > 0)
        @info "Generating validation plots..."
        Kora.viz.survival_performance_plots(
            surv_groupings, surv_fits; target_groups=target_groups
        )
    end

    # Save model if requested
    if save_model
        fn = "$(region)"
        if !isnothing(reef)
            fn *= "_$(reef)"
        end
        _save_survival_model(
            surv_fits, output_dir; fn="$(fn)_survival_models", region=region
        )
    end

    @info "Survival model processing complete!"

    return (
        survival_fits=surv_fits,
        survival_groupings=surv_groupings
    )
end

"""
    process_ecorrap_models(
        ecorrap_data_file::String;
        region::String="offshore_central",
        reef=nothing,
        growth_degree::Int=2,
        survival_degree::Int=2,
        save_models::Bool=true,
        output_dir::String=".",
        plot_validation::Bool=false,
        target_groups::Union{Vector, Nothing}=nothing,
        seed::Int=101,
        rng::Union{AbstractRNG, Nothing}=nothing,
        site_col::Symbol=:site_code,
        growth_use_col::Symbol=:growth_use_all,
        fit_target::Symbol=:bin_mean
    )

Process EcoRRAP data to create both growth and survival models for coral functional groups.
This function combines the individual model creation functions for convenience.

Each record's functional group is read from the dataset's `functional_group` column
(one of `Kora.TARGET_GROUPS`), as written by the EcoRRAP data collator. The species-to-group
map is the collator's responsibility; a second positional `functional_group_file`
argument is still accepted for backward compatibility but is deprecated and ignored.

# Arguments
- `ecorrap_data_file::String`: Path to the EcoRRAP CSV data file
- `region::String`: Region to process (default: "offshore_central")
- `reef`: Reef to process
- `growth_degree::Int`: Polynomial degree for growth models (default: 2)
- `survival_degree::Int`: Polynomial degree for survival models (default: 2)
- `save_models::Bool`: Whether to serialize models to disk (default: true)
- `output_dir::String`: Directory to save models (default: Kora package assets)
- `plot_validation::Bool`: Whether to generate validation plots (default: false)
- `target_groups::Union{Vector, Nothing}`: Target groups to use (default: Kora.TARGET_GROUPS)
- `seed::Int64`: Random seed for reproducibility (default: 101)
- `rng::Union{AbstractRNG, Nothing}`: Random number generator (default: constructed from `seed`)
- `site_col::Symbol`: Column whose unique values are the train/test blocking units (default: `:site_code`); forwarded to both model functions
- `growth_use_col::Symbol`: Bool column marking rows to use for growth fitting (default: `:growth_use_all`); growth models only
- `fit_target::Symbol`: Growth regression target, `:bin_mean` (default) or `:records`; growth models only

# Returns
- `NamedTuple`: Contains `growth_fits`, `survival_fits`, `growth_groupings`, `survival_groupings`

# Example
```julia
results = process_ecorrap_models(
    "ecorrap_unified.parquet";
    region = "offshore_central",
    plot_validation = true
)

# Access the fitted models
growth_models = results.growth_fits
survival_models = results.survival_fits
```
"""
function process_ecorrap_models(
    ecorrap_data_file::String;
    region::String="offshore_central",
    reef=nothing,
    growth_degree::Int=2,
    survival_degree::Int=2,
    seed::Int=101,
    save_models::Bool=true,
    output_dir::String=".",
    plot_validation::Bool=false,
    target_groups::Vector{String}=Kora.TARGET_GROUPS,
    n_bins=15,
    rng::AbstractRNG=Random.GLOBAL_RNG,
    site_col::Symbol=:site_code,
    growth_use_col::Symbol=:growth_use_all,
    fit_target::Symbol=:bin_mean
)
    # Set up shared random number generator
    Random.seed!(rng, seed)

    @info "Processing both growth and survival models..."

    # Process growth models
    growth_results = process_growth_models(
        ecorrap_data_file;
        region=region,
        reef=reef,
        degree=growth_degree,
        seed=seed,
        save_model=save_models,
        output_dir=output_dir,
        plot_validation=plot_validation,
        target_groups=target_groups,
        n_bins=n_bins,
        rng=rng,
        site_col=site_col,
        growth_use_col=growth_use_col,
        fit_target=fit_target
    )

    # Process survival models
    survival_results = process_survival_models(
        ecorrap_data_file;
        region=region,
        reef=reef,
        degree=survival_degree,
        seed=seed,
        save_model=save_models,
        output_dir=output_dir,
        plot_validation=plot_validation,
        target_groups=target_groups,
        n_bins=n_bins,
        rng=rng,
        site_col=site_col
    )

    @info "All model processing complete!"

    return (
        growth_fits=growth_results.growth_fits,
        survival_fits=survival_results.survival_fits,
        growth_groupings=growth_results.growth_groupings,
        survival_groupings=survival_results.survival_groupings
    )
end

function _make_filepath(output_dir, fn)
    # Ensure output directory exists
    mkpath(output_dir)
    out_path = joinpath(output_dir, fn * ".json")

    return out_path
end

"""
Helper function to save growth model to disk.
"""
function _save_growth_model(
    growth_fits::PolyGrowthModel, output_dir::String;
    fn::String="growth_models", region::String=""
)::Nothing
    growth_path = _make_filepath(output_dir, fn)

    @info "Saving growth models to: $growth_path"
    save_models(growth_fits, growth_path; region=region)

    return nothing
end

"""
Helper function to save survival model to disk.
"""
function _save_survival_model(
    surv_fits::PolySurvivalModel, output_dir::String;
    fn::String="survival_models", region::String=""
)::Nothing
    survival_path = _make_filepath(output_dir, fn)

    @info "Saving survival models to: $survival_path"
    save_models(surv_fits, survival_path; region=region)

    return nothing
end

"""
Helper function to save both models to disk.
"""
function _save_models(
    growth_fits::PolyGrowthModel, surv_fits::PolySurvivalModel,
    output_dir::Union{String,Nothing}; region::String=""
)::Nothing
    _save_growth_model(growth_fits, output_dir; region=region)
    _save_survival_model(surv_fits, output_dir; region=region)

    return nothing
end

# Deprecated methods retaining the previous positional `functional_group_file` argument.
# Functional groups are now read from the dataset's `functional_group` column, so the
# species map is ignored.
for fn in (:process_growth_models, :process_survival_models, :process_ecorrap_models)
    @eval function $fn(
        ecorrap_data_file::String, functional_group_file::String; kwargs...
    )
        @warn "The `functional_group_file` argument of `$($(QuoteNode(fn)))` is " *
            "deprecated and ignored: functional groups are read from the dataset's " *
            "`functional_group` column." maxlog = 1
        return $fn(ecorrap_data_file; kwargs...)
    end
end
