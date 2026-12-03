module OfflineLagrangianFilter

using DocStringExtensions
using KernelAbstractions: @index, @kernel

using Oceananigans
using Oceananigans.Utils
using Oceananigans.Grids
using Oceananigans.Solvers
using JLD2
using NCDatasets

using Oceananigans.DistributedComputations
using Oceananigans.DistributedComputations: reconstruct_global_grid, Distributed
using Oceananigans.Grids: XYZRegularRG, topology, Flat, TwoSided, Open
using Oceananigans.ImmersedBoundaries: ImmersedBoundaryGrid
using Oceananigans.Utils: sum_of_velocities
using Oceananigans.OutputReaders: InMemory
using Oceananigans.Grids: AbstractGrid
using Oceananigans.Architectures

import Oceananigans: fields, prognostic_fields 
import Oceananigans.Advection: cell_advection_timescale, AbstractAdvectionScheme
import Oceananigans.Simulations:timestepper
using ..OceananigansLagrangianFilter: AbstractConfig, AbstractOfflineConfig
import Oceananigans.OutputWriters: default_included_properties

export OfflineFilterConfig, run_offline_Lagrangian_filter, LagrangianFilter

using ..Utils
using ..Utils: resolve_map_options, filter_output_options, filtered_output_names, number_of_coefficient_fields, zero_frequency_gain, check_relaxation_options, check_frequency_scale_options

include("run_offline_lagrangian_filter.jl")
include("filter_term_batches.jl")
include("lagrangian_filter.jl")
include("lagrangian_filter_rk3_substep.jl")
include("lagrangian_filter_ab2_step.jl")
include("cache_lagrangian_filter_tendencies.jl")
include("compute_lagrangian_filter_buffer_tendencies.jl")
include("compute_lagrangian_filter_tendencies.jl")
include("lagrangian_filter_tendency_kernel_functions.jl")
include("lagrangian_filtering_advection_operators.jl")
include("set_lagrangian_filter.jl")
include("show_lagrangian_filter.jl")
include("update_lagrangian_filter_state.jl")

#####
##### Update some Oceananigans internal methods for our new LagrangianFilter model.
#####

function cell_advection_timescale(model::LagrangianFilter)
    grid = model.grid
    velocities = model.velocities
    return cell_advection_timescale(grid, velocities)
end

"""
    fields(model::LagrangianFilter)

Return a flattened `NamedTuple` of the fields in `model.velocities`, `model.tracers`, and any
auxiliary fields for a `LagrangianFilter` model.
"""
fields(model::LagrangianFilter) = merge(model.velocities,
                                        model.tracers,
                                        model.auxiliary_fields)

"""
    prognostic_fields(model::LagrangianFilter)

Return a flattened `NamedTuple` of the prognostic fields associated with `LagrangianFilter`. Here only the tracers are prognostic.
"""
prognostic_fields(model::LagrangianFilter) = model.tracers

# Extend default_included_properties to include grid in LagrangianFilter outputs
# default_included_properties(::LagrangianFilter) = [:grid] (not necessary, as grid in serialized)

##### Define a config structure

"""
    OfflineFilterConfig

The configuration of an offline Lagrangian filter, run with `run_offline_Lagrangian_filter`, made with the keyword
constructor below.
"""
struct OfflineFilterConfig <: AbstractOfflineConfig
    original_data_filename::String
    var_names_to_filter::Tuple{Vararg{String}}
    velocity_names::Tuple{Vararg{String}}
    extra_auxiliary_var_names::Tuple{Vararg{String}}
    T_start::Real
    T_end::Real
    T::Real
    architecture::AbstractArchitecture 
    T_out::Real 
    filter_params::NamedTuple
    Δt::Real
    compute_maps::Bool
    regrid_to_mean::Bool
    forward_output_filename::String
    backward_output_filename::String
    output_filename::String
    compute_mean_velocities::Bool
    delete_intermediate_files::Bool
    compute_Eulerian_filter::Bool
    output_netcdf::Bool
    output_original_data::Bool
    lagrangian::Bool
    advection::AbstractAdvectionScheme
    grid::AbstractGrid
    label::String
    relaxation_mask_func::Union{Function, Nothing}
    relaxation_params::Union{NamedTuple, Nothing}
    frequency_scale_func::Union{Function, Nothing}
    frequency_scale_params::Union{NamedTuple, Nothing}
    frequency_scale_dependencies::Tuple{Vararg{Symbol}}

end

"""
    OfflineFilterConfig(; original_data_filename::String,
                        var_names_to_filter::Tuple{Vararg{String}},
                        velocity_names::Tuple{Vararg{String}},
                        extra_auxiliary_var_names::Tuple{Vararg{String}} = (),
                        T_start::Union{Real,Nothing} = nothing,
                        T_end::Union{Real,Nothing} = nothing,
                        T::Union{Real,Nothing} = nothing,
                        architecture::AbstractArchitecture = CPU(),
                        T_out::Union{Real,Nothing} = nothing,
                        N::Union{Int, Nothing} = nothing,
                        freq_c::Union{Real, Nothing} = nothing,
                        filter_params::Union{NamedTuple, Nothing} = nothing,
                        Δt::Union{Real,Nothing} = nothing,
                        compute_maps::Bool = true,
                        regrid_to_mean::Bool = true,
                        forward_output_filename::String = "forward_output.jld2",
                        backward_output_filename::String = "backward_output.jld2",
                        output_filename::String = "filtered_output.jld2",
                        compute_mean_velocities::Bool = true,
                        delete_intermediate_files::Bool = true,
                        compute_Eulerian_filter::Bool = false,
                        output_netcdf::Bool = false,
                        output_original_data::Bool = true,
                        lagrangian::Bool = true,
                        advection::AbstractAdvectionScheme = WENO(),
                        grid::Union{AbstractGrid, Nothing} = nothing,
                        label::String = "",
                        relaxation_mask_func::Union{Function, Nothing} = nothing,
                        relaxation_params::Union{NamedTuple, Nothing} = nothing,
                        frequency_scale_func::Union{Function, Nothing} = nothing,
                        frequency_scale_params::Union{NamedTuple, Nothing} = nothing,
                        frequency_scale_dependencies::Tuple{Vararg{Symbol}} = ())

Constructs a configuration object for offline Lagrangian filtering of Oceananigans data.
This function validates the input data file, time specifications, and filter parameters
before creating the `OfflineFilterConfig` object.

Keyword arguments
=================

  - `original_data_filename`: (required) The path to the JLD2 or NetCDF file containing the original Oceananigans output data.
  - `var_names_to_filter`: (required) A `Tuple` of `String`s specifying the names of the tracer variables to be filtered.
  - `velocity_names`: (required) A `Tuple` of `String`s specifying the names of the velocity fields in the data file to be used for advection.
  - `extra_auxiliary_var_names`: A `Tuple` of `String`s naming extra variables in the data file to read in as auxiliary fields of the filter model, without filtering them, e.g. for use in `frequency_scale_func`. They are interpolated in time like the filtered variables, but are not reversed in sign on the backward pass. Default: `()`.
  - `T_start`: Start time for the filter. Must be within the time range of the data. If not given, defaults to either T_end - T (if they are given), or the start time of the original data.
  - `T_end`: End time for the filter. Must be within the time range of the data. If not given, defaults to either T_start + T (after T_start given or computed, if T is given), or the end time of the original data.
  - `T`: Duration of the filtering. If not given, defaults to T_end - T_start (after T_start and T_end are given or computed).
  - `architecture`: The architecture (CPU or GPU) to be used for the filtering computation. Default: `CPU()`.
  - `T_out`: The output time step for the filtered data. If `nothing`, it defaults to the time step of the original data.
  - `N`, `freq_c`: Parameters for a Butterworth squared filter. `N` is the order of the filter, and `freq_c` is the cutoff frequency. 
     These are used to automatically generate `filter_params` if not provided. Must be specified together if `filter_params` is not given.
  - `filter_params`: A `NamedTuple` containing the coefficients for a custom filter. Only filter_params OR `N` and `freq_c` should be given.
  - `Δt`: The time step for the internal Lagrangian filter simulation. If `nothing`, it defaults to `T_out / 10`, but this may not be appropriate.
  - `compute_maps`: A `Bool` indicating whether to solve for and output the maps (displacements from the mean position). Default: `true`.
  - `regrid_to_mean`: A `Bool` indicating whether to interpolate the filtered fields to the mean position (i.e. calculate the generalised Lagrangian mean). This requires the maps, so `compute_maps` is set to `true` if needed. Only possible for a Lagrangian filter with normalised filter coefficients on a `RectilinearGrid` or `LatitudeLongitudeGrid`, and set to `false` otherwise. On a `LatitudeLongitudeGrid` it assumes the grid is locally Cartesian over the trajectory excursions (see [Regridding to the mean position](@ref)). Default: `true`.
  - `forward_output_filename`: The filename for the output of the forward filter pass. Default: `"forward_output.jld2"`.
  - `backward_output_filename`: The filename for the output of the backward filter pass. Default: `"backward_output.jld2"`.
  - `output_filename`: The filename for the final combined and mapped output. Default: `"filtered_output.jld2"`.
  - `compute_mean_velocities`: A `Bool` indicating whether to compute and output the mean velocities (from the maps). Default: `true`.
  - `delete_intermediate_files`: A `Bool` indicating whether to delete `forward_output.jld2` and `backward_output.jld2` after the final combined file is created. Default: `true`.
  - `compute_Eulerian_filter`: A `Bool` indicating whether to also compute an Eulerian-mean-based filter for comparison. Default: `false`.
  - `output_netcdf`: A `Bool` indicating whether to also convert the final JLD2 output file to a NetCDF file. Default: `false`.
  - `output_original_data`: A `Bool` indicating whether to include the original data in the final output file for comparison. Default: `true`.
  - `lagrangian`: `true` for the Lagrangian filter, or `false` for the Eulerian filter, which filters at fixed points: the filtered variables aren't advected, and the outputs are named `_Eulerian_filtered`. The maps and mean velocities can still be computed, but not regridded. Default: `true`.
  - `advection`: The advection scheme to use for the Lagrangian filter simulation (not used if `lagrangian = false`). Default: `WENO()`. Using lower-order schemes may be a source of error.
  - `grid`: The grid for the simulation. If `nothing`, the grid is inferred from the `original_data_filename` (preferred option)
  - `label`: A `String` label for the variables that will be created to pass to the model. For use when multiple filter configurations are to be run
     at the same time.  Default: "".
  - `relaxation_mask_func`: A `Function` defining the mask for relaxing the filtered variables towards their local equilibrium (see [Boundary relaxation](@ref "Boundary relaxation")), e.g. near the boundaries of the domain. Should be 1 for full relaxation, and 0 for no relaxation. Arguments should be the non-flat spatial coordinates and `relaxation_params`. Relaxation is only included if this is given. Default `nothing`.
  - `relaxation_params`: A `NamedTuple` of parameters for `relaxation_mask_func`, which must include the relaxation `timescale`. Default `nothing`.
  - `frequency_scale_func`: A `Function` giving the frequency scale ``M``, which locally multiplies the filter's frequencies (e.g. the cutoff frequency), so that the filter can vary in space, and in time through `frequency_scale_dependencies`. Must be positive everywhere throughout the run (with `frequency_scale_dependencies`, it is only checked for the initial fields), and GPU-compatible if running on a GPU. Arguments should be the non-flat spatial coordinates, the values of the `frequency_scale_dependencies`, and `frequency_scale_params`. The filter is the same everywhere if this is `nothing`. See [Varying cutoff frequency](@ref). Default `nothing`.
  - `frequency_scale_params`: A `NamedTuple` of parameters for `frequency_scale_func`. Default `nothing`.
  - `frequency_scale_dependencies`: A `Tuple` of `Symbol`s naming fields at cell centres whose values are passed to `frequency_scale_func`, e.g. `(:zeta,)`. They can't be the velocities: compute what the frequency scale needs (e.g. the vorticity) as a field at cell centres instead. Offline, they must be in `var_names_to_filter` or `extra_auxiliary_var_names`. Online, they can be any field of the model, e.g. one of its `auxiliary_fields`. Default `()`.
# Example:

```jldoctest offline_config
using OceananigansLagrangianFilter
using Oceananigans.Units
path_to_sim = "../test/data/reference_sim.jld2"
filter_config = OfflineFilterConfig(original_data_filename=path_to_sim, 
                                    output_filename = "output_file.jld2", 
                                    var_names_to_filter = ("b",), 
                                    velocity_names = ("u","w"), 
                                    architecture = CPU(), 
                                    Δt = 20minutes, 
                                    T_out = 1hour, 
                                    N = 2, 
                                    freq_c = 1e-4/2, 
                                    compute_mean_velocities = true, 
                                    output_netcdf = true, 
                                    delete_intermediate_files = true, 
                                    compute_Eulerian_filter = true) 

# output
┌ Info: Advection for Lagrangian filtering will be performed using only velocities ("u", "w") -
│ any other velocity components will be zero by default. Maps (displacements from the mean position) will
└ be computed corresponding to velocities: ("u", "w").
[ Info: Mean velocities corresponding to ("u", "w") will be computed.
[ Info: Filter interval will be from T_start=0.0 to T_end=86400.0, duration T=86400.0
[ Info: Setting filter parameters to use Butterworth squared, order 2, cutoff frequency 5.0e-5
OfflineFilterConfig("../test/data/reference_sim.jld2", ("b",), ("u", "w"), (), 0.0, 86400.0, 86400.0, CPU(), 3600.0, (a1 = 1.767766952966369e-5, b1 = 1.767766952966369e-5, c1 = 3.535533905932738e-5, d1 = 3.535533905932738e-5, N_coeffs = 1, outputs = :combined, sine_parity = :even), 1200.0, true, true, "forward_output.jld2", "backward_output.jld2", "output_file.jld2", true, true, true, true, true, true, WENO{3, Float64, Nothing}(order=5)
├── buffer_scheme: WENO{2, Float64, Nothing}(order=3)
│   └── buffer_scheme: Centered(order=2)
└── advecting_velocity_scheme: Centered(order=2), 10×1×10 RectilinearGrid{Float64, Periodic, Flat, Bounded} on CPU with 3×0×3 halo
├── Periodic x ∈ [-5000.0, 5000.0) regularly spaced with Δx=1000.0
├── Flat y
└── Bounded  z ∈ [-100.0, 0.0]     regularly spaced with Δz=10.0, "", nothing, nothing, nothing, nothing, ())

```

"""
function OfflineFilterConfig(; original_data_filename::String,
                            var_names_to_filter::Tuple{Vararg{String}},
                            velocity_names::Tuple{Vararg{String}},
                            extra_auxiliary_var_names::Tuple{Vararg{String}} = (),
                            T_start::Union{Real,Nothing} = nothing,
                            T_end::Union{Real,Nothing} = nothing,
                            T::Union{Real,Nothing} = nothing,
                            architecture::AbstractArchitecture = CPU(),
                            T_out::Union{Real,Nothing} = nothing,
                            N::Union{Int, Nothing} = nothing,
                            freq_c::Union{Real, Nothing} = nothing,
                            filter_params::Union{NamedTuple, Nothing} = nothing,
                            Δt::Union{Real,Nothing} = nothing,
                            compute_maps::Bool = true,
                            regrid_to_mean::Bool = true,
                            forward_output_filename::String = "forward_output.jld2",
                            backward_output_filename::String = "backward_output.jld2",
                            output_filename::String = "filtered_output.jld2",
                            compute_mean_velocities::Bool = true,
                            delete_intermediate_files::Bool = true,
                            compute_Eulerian_filter::Bool = false,
                            output_netcdf::Bool = false,
                            output_original_data::Bool = true,
                            lagrangian::Bool = true,
                            advection::AbstractAdvectionScheme = WENO(),
                            grid::Union{AbstractGrid, Nothing} = nothing,
                            label::String = "",
                            relaxation_mask_func::Union{Function, Nothing} = nothing,
                            relaxation_params::Union{NamedTuple, Nothing} = nothing,
                            frequency_scale_func::Union{Function, Nothing} = nothing,
                            frequency_scale_params::Union{NamedTuple, Nothing} = nothing,
                            frequency_scale_dependencies::Tuple{Vararg{Symbol}} = (),
                            map_to_mean = nothing # Removed option, gives an error explaining what to use instead
                            )

    # Check that the original file exists 
    if !isfile(original_data_filename)
        error("Source file not found: $original_data_filename")
    end

    # Check that velocities aren't in the var_names_to_filter
    for vel_str in ("u","v","w")
        if vel_str in var_names_to_filter
            error("Velocity variable '$vel_str' cannot be in 'var_names_to_filter'. 
If you want to filter a velocity that you will also be advecting with, include it in 'velocity_names'. 
If you want to filter a velocity that you don't want to advect with, then output it as a variable with 
a different name in the original simulation.")
        end
    end

    if "t" in var_names_to_filter
        error("Time variable 't' cannot be in 'var_names_to_filter'.")
    end

    # Check that the extra auxiliary variables are new names
    for var in extra_auxiliary_var_names
        if var in (var_names_to_filter..., velocity_names..., "t")
            error("'$var' is in 'extra_auxiliary_var_names', so it cannot also be in 'var_names_to_filter' or 'velocity_names', or be 't'.")
        end
    end

    # Notify about the velocities that will be used (the Eulerian filter is noted below)
    if lagrangian && (compute_maps || regrid_to_mean)
        @info "Advection for Lagrangian filtering will be performed using only velocities $(velocity_names) - 
any other velocity components will be zero by default. Maps (displacements from the mean position) will
be computed corresponding to velocities: $(velocity_names)."
    elseif lagrangian
        @info "Advection for Lagrangian filtering will be performed using only velocities $(velocity_names) - 
any other velocity components will be zero by default."
    end

    if compute_mean_velocities
        @info "Mean velocities corresponding to $(velocity_names) will be computed."
    end

    # Open up the file for some checks — extract times and verify variables exist
    times = if endswith(original_data_filename, ".nc")
        NCDatasets.Dataset(original_data_filename, "r") do file
            for var in (var_names_to_filter..., velocity_names..., extra_auxiliary_var_names...)
                if !haskey(file, var)
                    error("Variable '$var' not found in original data file.")
                end
            end
            Float64.(file["time"][:])
        end
    else  # JLD2
        jldopen(original_data_filename, "r") do file
            for var in (var_names_to_filter..., velocity_names..., extra_auxiliary_var_names...)
                if !haskey(file["timeseries"], var)
                    error("Variable '$var' not found in original data file.")
                end
            end
            iterations = parse.(Int, keys(file["timeseries/t"]))
            Float64.([file["timeseries/t/$iter"] for iter in iterations])
        end
    end

    # Check for consistent T_start, T_end, T
    if isnothing(T_start) + isnothing(T_end) + isnothing(T) == 0
        if !isapprox(T_start + T, T_end)
            error("Inconsistent time specifications: T_start + T != T_end")
        elseif T_start > T_end
            error("Inconsistent time specifications: T_start > T_end")
        end

    # If 0, 1, or 2 are specified, calculate the others
    elseif isnothing(T_start)
        if !isnothing(T_end) && !isnothing(T)
            T_start = T_end - T
        elseif !isnothing(T_end) && isnothing(T)
            T_start = times[1]
            T = T_end - T_start
        elseif !isnothing(T) && isnothing(T_end)
            T_start = times[1]
            T_end = T_start + T
        else # isnothing(T) && isnothing(T_end)
            T_start = times[1]
            T_end = times[end]
            T = T_end - T_start
        end
    elseif isnothing(T_end)
        if isnothing(T)
            T_end = times[end]
            T = T_end - T_start
        else # !isnothing(T)
            T_end = T_start + T
        end
    else # !isnothing(T)
        T = T_end - T_start
        if T < 0
            error("Inconsistent time specifications: T_start > T_end")
        end
    end

    # Check that T_start and T_end are within the original data range
    if T_start < times[1] || T_start > times[end]
        error("T_start=$T_start is outside the range of the original data: [$(times[1]), $(times[end])].")
    end

    if T_end < times[1] || T_end > times[end]
        error("T_end=$T_end is outside the range of the original data: [$(times[1]), $(times[end])].")
    end

    @info "Filter interval will be from T_start=$T_start to T_end=$T_end, duration T=$T"

    # Now check T_out, set if necessary to same as input
    if isnothing(T_out)
        T_out = times[2] - times[1]
        @info "T_out not set. Setting T_out = $T_out"
    end

    # If Δt not set, set to T_out/10
    if isnothing(Δt)
        Δt = T_out / 10
        @info "Δt (filter simulation timestep) not set. Setting Δt = $Δt, but be careful"
    end

    # Make sure we have some filter parameters
    if !isnothing(filter_params) && (!isnothing(N) || !isnothing(freq_c))
        error("Specify either filter_params or N and freq_c, not both.")
    elseif isnothing(filter_params) && (isnothing(N) || isnothing(freq_c))
        error("Must specify either filter_params or both N and freq_c.")
    elseif isnothing(filter_params) && !isnothing(N) && !isnothing(freq_c)
        filter_params = set_offline_BW2_filter_params(;N,freq_c)
        @info "Setting filter parameters to use Butterworth squared, order $N, cutoff frequency $freq_c"
    else # !isnothing(filter_params) && isnothing(N) && isnothing(freq_c)
        # User has specified filter_params directly, but we should check it has the right fields
        if haskey(filter_params, :N_coeffs)
            if filter_params.N_coeffs == 0.5 # Single exponential special case
                if !all((haskey(filter_params, :a1) , haskey(filter_params, :c1)))
                    error("For N_coeffs=0.5, filter_params must have fields :a1, and :c1")
                end
            elseif Int(floor(filter_params.N_coeffs)) !== filter_params.N_coeffs
                error("N_coeffs must be a positive integer or 0.5")
            else

                if !all((haskey(filter_params, Symbol(coeff,i)) for coeff in ["a","b","c","d"] for i in 1:filter_params.N_coeffs))
                    error("For N_coeffs>0.5, filter_params must have fields :a1, :a2, ..., :b1, :b2, ..., :c1, :c2, ..., :d1, :d2, ...")
                end
            
            end
        else # N_coeffs isn't provided, but we might be able to infer it
            if number_of_coefficient_fields(filter_params) > 0 && number_of_coefficient_fields(filter_params) % 4 == 0
                filter_params = merge(filter_params, (N_coeffs = number_of_coefficient_fields(filter_params) ÷ 4,))
                # But we still have to check that the right entries are there:
                if !all((haskey(filter_params, Symbol(coeff,i)) for coeff in ["a","b","c","d"] for i in 1:filter_params.N_coeffs))
                    error("filter_params must have fields :a1, :a2, ..., :b1, :b2, ..., :c1, :c2, ..., :d1, :d2, ...")
                end
            elseif number_of_coefficient_fields(filter_params) == 2
                filter_params = merge(filter_params, (N_coeffs = 0.5,))
                if !all((haskey(filter_params, :a1) , haskey(filter_params, :c1)))
                    error("For a filter with two coefficients, filter_params must have fields :a1, and :c1")
                end
            else
                error("filter_params must have either 2 coefficients (for single exponential) or a multiple of 4 coefficients, e.g. 2*N coefficients for Butterworth squared of order N, N even.")
            
            end

        end
    end

    # Check the output options of the filter
    outputs, sine_parity = filter_output_options(filter_params)
    if sine_parity === :odd && filter_params.N_coeffs == 0.5
        error("sine_parity = :odd requires sine terms, but a single exponential filter (N_coeffs = 0.5) has none.")
    end

    # Check normalisation of filter coefficients (unit gain at zero frequency, so a constant is preserved)
    normalised = true
    gain = zero_frequency_gain(filter_params, :both)
    if !(gain ≈ 1)
        @warn "Filter coefficients are not normalised: the gain at zero frequency is $(round(gain; sigdigits = 4)), not 1, " *
              "so a constant is not preserved. This is expected for a band-pass or spectral filter."
        normalised = false
    end

    # If grid is not given, we can define it using the data file (this would be the typical behaviour for Oceananigans output)
    if isnothing(grid)
        example_timeseries = FieldTimeSeries(original_data_filename, velocity_names[1]; architecture=architecture, backend = InMemory(2)) # Only the grid is needed
        grid = example_timeseries.grid
    end

    # Give a warning if the grid has an immersed boundary
    if grid isa ImmersedBoundaryGrid && regrid_to_mean
        @info "Regridding to the mean position next to an immersed boundary is approximate: the first fluid cells use maps " *
              "and fields extrapolated from the fluid, and points that are not the mean position of any particle in the " *
              "fluid are NaN."
    end

    underlying_rectilinear_grid = (grid isa RectilinearGrid) || ((grid isa ImmersedBoundaryGrid) && (grid.underlying_grid isa RectilinearGrid))

    underlying_latlon_grid = (grid isa LatitudeLongitudeGrid) || ((grid isa ImmersedBoundaryGrid) && (grid.underlying_grid isa LatitudeLongitudeGrid))

    underlying = grid isa ImmersedBoundaryGrid ? grid.underlying_grid : grid
    regrid_supported_grid = underlying isa Union{RectilinearGrid, LatitudeLongitudeGrid}

    if !underlying_rectilinear_grid && !underlying_latlon_grid && output_netcdf
        @warn "The grid type $(typeof(grid)) won't work with NetCDF output functionality - setting output_netcdf=false"
        output_netcdf = false
    end

    if !lagrangian
        @info "lagrangian = false, so the Eulerian (not Lagrangian) filter will be computed."
    end

    # Check and reconcile the options for the maps (e.g. no regridding for the Eulerian filter)
    compute_maps, regrid_to_mean = resolve_map_options(; compute_maps, regrid_to_mean, map_to_mean,
                                                       lagrangian, normalised,
                                                       supported_grid = regrid_supported_grid,
                                                       combined_outputs = outputs === :combined)

    # Warn if Eulerian filter is being calculated twice
    if compute_Eulerian_filter && !lagrangian
        @warn "compute_Eulerian_filter=true and lagrangian=false - Eulerian filter will be computed twice, so you should probably set compute_Eulerian_filter=false."
        compute_Eulerian_filter = false
    end

    # The Eulerian filter in post-processing only supports a frequency scale that doesn't vary in time
    if compute_Eulerian_filter && !isempty(frequency_scale_dependencies)
        @warn "compute_Eulerian_filter=true with frequency_scale_dependencies, but the Eulerian filter in post-processing only supports a frequency scale that depends on the coordinates alone (so doesn't vary in time), so it won't be computed. Run the filter again with lagrangian = false for the Eulerian filter with the same frequency scale."
        compute_Eulerian_filter = false
    end

    # Check relaxation fields are appropriate
    check_relaxation_options(relaxation_mask_func, relaxation_params, grid)

    # Filtered variables entering through an Open side need relaxing towards their local equilibrium
    if lagrangian && isnothing(relaxation_mask_func) && any(T -> T <: TwoSided{Open} || T <: TwoSided{<:Any, Open}, topology(grid))
        @warn "The grid has an Open side but no relaxation_mask_func is given. Fluid entering through an Open side carries " *
              "a filtered value copied from the edge cell, so the filtered fields are wrong near inflow. Give a " *
              "relaxation_mask_func that is 1 in a band along each Open side (see Boundary relaxation)."
    end

    # Check the frequency scale options
    check_frequency_scale_options(frequency_scale_func, frequency_scale_params, frequency_scale_dependencies, grid)
    for name in frequency_scale_dependencies
        if String(name) in velocity_names
            error("frequency_scale_dependencies can't include the velocity '$name': save what the frequency scale needs " *
                  "(e.g. the vorticity) as its own variable in the data, and read it in with extra_auxiliary_var_names")
        end
        if !(String(name) in (var_names_to_filter..., extra_auxiliary_var_names...))
            error("frequency_scale_dependencies must be in var_names_to_filter or extra_auxiliary_var_names, but '$name' is not")
        end
    end

    return OfflineFilterConfig(original_data_filename,
                            var_names_to_filter,
                            velocity_names,
                            extra_auxiliary_var_names,
                            T_start,
                            T_end,
                            T,
                            architecture,
                            T_out,
                            filter_params,
                            Δt,
                            compute_maps,
                            regrid_to_mean,
                            forward_output_filename,
                            backward_output_filename,
                            output_filename,
                            compute_mean_velocities,
                            delete_intermediate_files,
                            compute_Eulerian_filter,
                            output_netcdf,
                            output_original_data,
                            lagrangian,
                            advection,
                            grid,
                            label,
                            relaxation_mask_func,
                            relaxation_params,
                            frequency_scale_func,
                            frequency_scale_params,
                            frequency_scale_dependencies
                            )

end


end # module OfflineLagrangianFilter

