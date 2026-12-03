# Initialising the filtered variables, and the closure for them

"""
    initialise_filtered_vars_from_model(model::AbstractModel,config::AbstractConfig)


Initializes the model's filtered tracer fields using the actual tracer fields that are
assumed to have been already set. This improves the "spin-up" of the filter simulation 
by providing a good starting point.

Each term has a `_C` tracer and, unless it is a real exponential (`b = d = 0`), an `_S` tracer, which are
initialised to their local equilibrium.

Both the filtered variables and the maps are initialised.

Arguments
=========
- `model`: The `AbstractModel` whose tracers are to be initialized.
- `config`: An instance of `AbstractConfig` with the filter parameters.
"""
function initialise_filtered_vars_from_model(model::AbstractModel, config::AbstractConfig)
    check_filtered_vars_advection(model, config)

    # The frequency scale at every cell centre, or `nothing` for a uniform filter
    M = frequency_scale_field(model, config)

    filter_params = config.filter_params
    var_names_to_filter = config.var_names_to_filter
    vel_names = config.velocity_names
    label = config.label
    for var_name in var_names_to_filter
        labelled_var_name = var_name * label
        # original data can be tracer or auxiliary field
        if Symbol(var_name) in propertynames(model.tracers)
            original_field = getproperty(model.tracers, Symbol(var_name))
        elseif Symbol(var_name) in propertynames(model.auxiliary_fields)
            original_field = getproperty(model.auxiliary_fields, Symbol(var_name))
        else
            error("Variable $var_name not found in model tracers or auxiliary fields.")
        end
        for i in 1:filter_params.N_coeffs
            ci = getproperty(filter_params,Symbol("c$i"))
            di = getproperty(filter_params,Symbol("d$i"))
            new_field_C = getproperty(model.tracers, Symbol(labelled_var_name,"_C",i))
            if real_term(filter_params, i)
                parent(new_field_C) .= 1/ci*parent(original_field)
            else
                new_field_S = getproperty(model.tracers, Symbol(labelled_var_name,"_S",i))
                parent(new_field_C) .= ci/(ci^2 + di^2)*parent(original_field)
                parent(new_field_S) .= di/(ci^2 + di^2)*parent(original_field)
            end
        end
    end

    if maps_needed(config)
        for vel_name in vel_names
            original_vel = getproperty(model.velocities, Symbol(vel_name))
            original_vel_centred = Field(@at (Center, Center, Center) original_vel)
            for i in 1:filter_params.N_coeffs
                ci = getproperty(filter_params,Symbol("c$i"))
                di = getproperty(filter_params,Symbol("d$i"))
                map_C = getproperty(model.tracers, Symbol("xi_", vel_name, label, "_C",i))
                if real_term(filter_params, i)
                    parent(map_C) .= (-1/ci^2)*parent(original_vel_centred)
                else
                    map_S = getproperty(model.tracers, Symbol("xi_", vel_name, label, "_S",i))
                    parent(map_C) .= ((di^2 - ci^2)/(ci^2 + di^2)^2)*parent(original_vel_centred)
                    parent(map_S) .= (-2*ci*di/(ci^2 + di^2)^2)*parent(original_vel_centred)
                    divide_by_scale!(map_S, M)
                end
                divide_by_scale!(map_C, M)
            end
        end
    end

end

# The maps' local equilibria are divided by the frequency scale M, if there is one
divide_by_scale!(map, ::Nothing) = nothing
divide_by_scale!(map, M) = (interior(map) ./= interior(M); nothing)

function change_sign_of_map_variables!(model::AbstractModel, config::AbstractConfig)
    # There are no map variables unless we are regridding to the mean position or computing mean velocities
    maps_needed(config) || return nothing

    vel_names = config.velocity_names
    label = config.label
    for vel_name in vel_names
        for i in 1:config.filter_params.N_coeffs
            map_C = getproperty(model.tracers, Symbol("xi_", vel_name, label, "_C",i))
            parent(map_C) .= -parent(map_C)
            if !real_term(config.filter_params, i)
                map_S = getproperty(model.tracers, Symbol("xi_", vel_name, label, "_S",i))
                parent(map_S) .= -parent(map_S)
            end
        end
    end
end




"""
    zero_closure_for_filtered_vars(config::AbstractConfig)

The diffusivities for the filtered variables of the online filter, all zero, to merge into the `κ` of the model's
closure, e.g.

    closure = ScalarDiffusivity(ν = 1e-6, κ = merge((; b = 1e-6), zero_closure_for_filtered_vars(filter_config)))

The filtered variables are then not diffused. Includes the maps if they are solved for.

Arguments
=========
- `config`: An instance of `AbstractConfig` with the filter parameters.
"""
zero_closure_for_filtered_vars(config::AbstractConfig) = NamedTuple(name => 0.0 for name in create_filtered_vars(config))

"""
    filtered_vars_advection(config::AbstractConfig; advection = WENO())

The tracer advection schemes for the filtered variables of the online filter, to merge into the model's
`tracer_advection`: `advection` for the Lagrangian filter, or `nothing` (no advection) for the Eulerian filter
(`lagrangian = false`). Tracers missing from a `NamedTuple` `tracer_advection` are advected with `Centered()`,
so list all the other tracers too, e.g.

    tracer_advection = merge((; b = WENO(), T = WENO()), filtered_vars_advection(filter_config))
"""
filtered_vars_advection(config::AbstractConfig; advection = WENO()) =
    NamedTuple(name => (config.lagrangian ? advection : nothing) for name in create_filtered_vars(config))

"""
    initialise_filtered_vars_from_data(model, reader::BufferedDataReader, config)

Initialises the model's tracer fields, which represent the components of the
filtered variables, to the (scaled) original data at `sim_t = 0` (i.e. the
physical start/end of the filter interval for forward/backward runs). This
improves the "spin-up" of the filter simulation by providing a good starting
point. The data is read into the model's velocities and auxiliary fields, as at each
time step, and the filtered variables are then initialised from the model with
[`initialise_filtered_vars_from_model`](@ref).

Each term has a `_C` tracer and, unless it is a real exponential (`b = d = 0`), an `_S` tracer, which are
initialised to their local equilibrium.

If maps are being computed (`compute_maps` or `compute_mean_velocities`), the
maps are initialised from the velocities in the same way.
"""
function initialise_filtered_vars_from_data(model::AbstractModel,
                                            reader::BufferedDataReader,
                                            config::AbstractConfig)
    # Read the data at the start of the filter into the model, then initialise from the model
    advance_buffer!(reader, 0.0)
    interpolate_to_model!(model, reader, 0.0)
    initialise_filtered_vars_from_model(model, config)
    return nothing
end
