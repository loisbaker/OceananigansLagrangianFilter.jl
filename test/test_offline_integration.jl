using JLD2

@testset "Offline run test on $(arch_label(arch))" for arch in test_architectures()

    # Test the offline filter on small saved simulation data, comparing against
    # a saved reference output (generated with the same N=2 Butterworth filter).
    test_filename_stem = "data/test_offline_output_" * arch_label(arch)
    try
        filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2", # Where the original simulation output is
                                        output_filename = test_filename_stem * ".jld2", # Where to save the filtered output
                                        var_names_to_filter = ("b",), # Which variables to filter
                                        velocity_names = ("u", "w"), # Velocities to use for Lagrangian filtering
                                        architecture = arch, # CPU(), and GPU() if CUDA finds one
                                        Δt = 20minutes, # Time step of filtering simulation
                                        T_out = 1hour, # How often to output filtered data
                                        N = 2, # Order of Butterworth filter
                                        freq_c = 1e-4 / 4, # Cut-off frequency of Butterworth filter
                                        compute_mean_velocities = true, # Whether to compute the mean velocities
                                        output_netcdf = true, # Whether to output filtered data to a netcdf file in addition to .jld2
                                        delete_intermediate_files = true, # Delete the individual output of the forward and backward passes
                                        compute_Eulerian_filter = true) # Whether to compute the Eulerian filter for comparison

        # Run the offline Lagrangian filter. Letting any error here propagate means the
        # @testset itself reports it (with a full stacktrace), rather than us swallowing
        # it into a single boolean assertion.
        run_offline_Lagrangian_filter(filter_config)

        compare_filter_output_to_reference(test_filename_stem, "data/reference_offline_output.jld2", "u")
    finally
        # Clean up generated files even if an assertion above failed.
        rm(test_filename_stem * ".jld2", force = true)
        rm(test_filename_stem * ".nc", force = true)
    end
end

@testset "Offline run test: single-exponential filter (N=1) runs without error" begin
    # The single exponential (a real exponential term) is exercised analytically in
    # test_initialisation.jl; here we just check that the full offline pipeline
    # (run_offline_Lagrangian_filter end-to-end) also completes for it without error.
    # There's no saved reference output for this N, so we only check the run completes
    # and produces finite, non-trivial output - not that the values are "correct".
    test_filename_stem = "data/test_offline_output_N1"
    try
        filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2",
                                        output_filename = test_filename_stem * ".jld2",
                                        var_names_to_filter = ("b",),
                                        velocity_names = ("u", "w"),
                                        architecture = CPU(),
                                        Δt = 20minutes,
                                        T_out = 1hour,
                                        N = 1, # Single-exponential filter, instead of N=2 above
                                        freq_c = 1e-4 / 4,
                                        compute_mean_velocities = true,
                                        delete_intermediate_files = true)

        run_offline_Lagrangian_filter(filter_config)

        @test isfile(test_filename_stem * ".jld2")
        u_filtered = FieldTimeSeries(test_filename_stem * ".jld2", "u_Lagrangian_filtered")
        @test all(isfinite, u_filtered.data)
        @test any(!=(0), u_filtered.data)
    finally
        rm(test_filename_stem * ".jld2", force = true)
    end
end

@testset "Offline run test: feedthrough" begin
    # A filter that is only a feedthrough, D δ(t), gives D times the original fields: the forward and backward passes
    # each add half of it, and the Eulerian filter in post-processing the same
    D = 0.7
    test_filename_stem = "data/test_offline_output_feedthrough"
    try
        filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2",
                                            output_filename = test_filename_stem * ".jld2",
                                            var_names_to_filter = ("b",), velocity_names = ("u", "w"),
                                            architecture = CPU(), Δt = 20minutes, T = 3hours, T_out = 1hour,
                                            filter_params = (N_coeffs = 0, feedthrough = D),
                                            compute_mean_velocities = true, compute_Eulerian_filter = true,
                                            delete_intermediate_files = true)
        @test !filter_config.compute_maps && !filter_config.regrid_to_mean
        run_offline_Lagrangian_filter(filter_config)

        file = test_filename_stem * ".jld2"
        b = FieldTimeSeries(file, "b")
        @test interior(FieldTimeSeries(file, "b_Lagrangian_filtered")) ≈ D .* interior(b) rtol = 1e-6 # saved as Float32
        @test interior(FieldTimeSeries(file, "b_Eulerian_filtered")) ≈ D .* interior(b) rtol = 1e-6
        # The mean velocity is D times the velocity at cell centres
        u = FieldTimeSeries(file, "u")
        u_centred = (interior(u)[1:end-1, :, :, :] .+ interior(u)[2:end, :, :, :]) ./ 2 # x is bounded or periodic, compare the interior
        u_mean = interior(FieldTimeSeries(file, "u_Lagrangian_filtered"))
        @test u_mean[1:size(u_centred, 1), :, :, :] ≈ D .* u_centred rtol = 1e-6
    finally
        rm(test_filename_stem * ".jld2", force = true)
    end
end

@testset "Offline run test: maps output without regridding" begin
    # compute_maps = true with regrid_to_mean = false: the maps are written, but nothing is regridded
    # to the mean position, and no mean velocities are computed. Kept short (T = 3hours).
    test_filename_stem = "data/test_offline_output_maps_only"
    try
        filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2",
                                        output_filename = test_filename_stem * ".jld2",
                                        var_names_to_filter = ("b",),
                                        velocity_names = ("u", "w"),
                                        architecture = CPU(),
                                        Δt = 20minutes,
                                        T = 3hours,
                                        T_out = 1hour,
                                        N = 2,
                                        freq_c = 1e-4 / 4,
                                        compute_maps = true,
                                        regrid_to_mean = false,
                                        compute_mean_velocities = false,
                                        delete_intermediate_files = true)

        run_offline_Lagrangian_filter(filter_config)

        output_names = jldopen(file -> keys(file["timeseries"]), test_filename_stem * ".jld2")
        @test "xi_u" in output_names && "xi_w" in output_names
        @test "b_Lagrangian_filtered" in output_names
        @test !any(endswith("_at_mean"), output_names)
        @test !("u_Lagrangian_filtered" in output_names)

        xi_u = FieldTimeSeries(test_filename_stem * ".jld2", "xi_u")
        @test all(isfinite, xi_u.data)
        @test any(!=(0), xi_u.data)
    finally
        rm(test_filename_stem * ".jld2", force = true)
    end
end

@testset "Offline run test: separate outputs and odd sine terms" begin
    # Two short runs (T = 3hours) with the same Butterworth filter and odd sine terms, output combined and separately.
    # The separate outputs of each pass, and so of the summed forward and backward passes, add up to the combined
    # outputs. This checks the backward-pass sign of the odd sine terms for both kinds of output. Only the variable
    # is filtered, to keep the runs quick (the maps and mean velocities are tested in test_initialisation.jl). The
    # Eulerian filters for comparison add up in the same way.
    stems = Dict(:combined => "data/test_offline_output_combined_odd", :separate => "data/test_offline_output_separate_odd")
    butterworth = merge(set_offline_BW2_filter_params(N = 2, freq_c = 1e-4 / 4), (sine_parity = :odd,))
    filter_params = Dict(:combined => butterworth, :separate => merge(butterworth, (outputs = :separate,)))
    try
        for (options, stem) in stems
            filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2",
                                                output_filename = stem * ".jld2",
                                                var_names_to_filter = ("b",), velocity_names = ("u", "w"),
                                                architecture = CPU(), Δt = 20minutes, T = 3hours, T_out = 1hour,
                                                filter_params = filter_params[options],
                                                compute_maps = false, regrid_to_mean = false, compute_mean_velocities = false,
                                                compute_Eulerian_filter = true, delete_intermediate_files = true)
            run_offline_Lagrangian_filter(filter_config)
        end

        # Each pass saves its outputs as Float32, so the separate terms only add up to the combined output to Float32 precision
        output(options, name) = FieldTimeSeries(stems[options] * ".jld2", name).data
        @test isapprox(output(:separate, "b_C1_scaled") .+ output(:separate, "b_S1_scaled"),
                       output(:combined, "b_Lagrangian_filtered"); rtol = 1e-6)
        @test all(isfinite, output(:separate, "b_S1_scaled"))

        # Likewise for the Eulerian filter for comparison, which filters with each term's weight function
        @test isapprox(output(:separate, "b_Eulerian_filtered_C1_scaled") .+ output(:separate, "b_Eulerian_filtered_S1_scaled"),
                       output(:combined, "b_Eulerian_filtered"); rtol = 1e-6)
    finally
        for stem in values(stems)
            rm(stem * ".jld2", force = true)
        end
    end
end

@testset "Offline run test: batches of filter terms" begin
    # The filter terms are independent, so running them in batches gives the same output as running them together:
    # - a spectrum filter with five terms output separately, run in batches of 2 (and a last batch of 1) and of 1,
    #   whose outputs are renumbered as in the whole filter and should be identical
    # - a Butterworth filter (N = 4, two terms) with combined outputs, maps and mean velocities, run in batches of 1,
    #   whose outputs are summed, so agree to the Float32 precision they are saved with. The regridding to the mean
    #   position and the Eulerian filter are then computed from the merged output
    # - an odd Butterworth filter (N = 3: a complex pair and a real exponential) plus a feedthrough, the same, in batches of 1
    spectrum = set_offline_spectrum_filter_params(alpha = 1e-4, freqs = [0, 1e-4, 1.5e-4, 2e-4, 3e-4])
    butterworth = set_offline_BW2_filter_params(N = 4, freq_c = 1e-4)
    odd = set_offline_BW2_filter_params(N = 3, freq_c = 1e-4) # scaled by 0.8, with a feedthrough of 0.2 to stay normalised
    odd_butterworth = merge(odd, NamedTuple(k => 0.8 * odd[k] for k in (:a1, :b1, :a2, :b2)), (feedthrough = 0.2,))
    cases = [(spectrum, false, nothing), (spectrum, false, 2), (spectrum, false, 1),
             (butterworth, true, nothing), (butterworth, true, 1),
             (odd_butterworth, true, nothing), (odd_butterworth, true, 1)]
    label(filter_params) = filter_params === spectrum ? "spectrum" : filter_params === butterworth ? "butterworth" : "odd_butterworth"
    stem(filter_params, batch_size) = "data/test_offline_output_" * label(filter_params) * "_batch_size_$batch_size"
    try
        for (filter_params, maps, batch_size) in cases
            filter_config = OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2",
                                                output_filename = stem(filter_params, batch_size) * ".jld2",
                                                var_names_to_filter = ("b",), velocity_names = ("u", "w"),
                                                architecture = CPU(), Δt = 20minutes, T = 3hours, T_out = 1hour,
                                                filter_params = filter_params, compute_maps = maps, compute_mean_velocities = maps,
                                                compute_Eulerian_filter = true, delete_intermediate_files = true)
            run_offline_Lagrangian_filter(filter_config; batch_size)
            @test !isfile(stem(filter_params, batch_size) * "_batch1.jld2")
        end

        names(filename) = jldopen(file -> sort(keys(file["timeseries"])), filename)
        data(filename, name) = FieldTimeSeries(filename, name).data
        for (filter_params, _, batch_size) in cases
            isnothing(batch_size) && continue
            whole, batched = stem(filter_params, nothing) * ".jld2", stem(filter_params, batch_size) * ".jld2"
            @test names(batched) == names(whole)
            same(name) = filter_params === spectrum ? data(batched, name) == data(whole, name) :
                                                      isapprox(data(batched, name), data(whole, name); rtol = 1e-6, nans = true)
            @test all(name -> name == "t" || same(name), names(whole))
        end
        @test "b_C5_scaled" in names(stem(spectrum, 1) * ".jld2")
        @test "u_Lagrangian_filtered_at_mean" in names(stem(butterworth, 1) * ".jld2")
        @test "u_Lagrangian_filtered_at_mean" in names(stem(odd_butterworth, 1) * ".jld2")
    finally
        for (filter_params, _, batch_size) in cases
            rm(stem(filter_params, batch_size) * ".jld2", force = true)
        end
    end
end

@testset "Offline Eulerian filter in post-processing with a frequency scale" begin
    # compute_Eulerian_filter! on copies of the reference output, with a frequency scale M that only depends on the
    # coordinates. At a fixed point the weight function is then M G(M tau), so a uniform M = m is the same as a cutoff
    # m * freq_c, and a varying M is, at each point, the uniform filter with the local value of M there (evaluated where
    # each variable is saved, e.g. at the u points for u)
    freq_c = 1e-4 / 4
    config(filename; kwargs...) = OfflineFilterConfig(; original_data_filename = "data/reference_sim.jld2", output_filename = filename,
                                                      var_names_to_filter = ("b",), velocity_names = ("u", "w"), N = 2, kwargs...)
    Eulerian_filter(; kwargs...) = (filename = reference_output_without_Eulerian_filter("data/reference_offline_output.jld2");
                                    compute_Eulerian_filter!(config(filename; kwargs...)); filename)
    output(filename, name) = FieldTimeSeries(filename, name)

    m = 1.7
    scaled = Eulerian_filter(; freq_c, frequency_scale_func = (x, z, p) -> p.m, frequency_scale_params = (; m))
    faster = Eulerian_filter(; freq_c = m * freq_c)
    for name in ("b_Eulerian_filtered", "u_Eulerian_filtered", "w_Eulerian_filtered")
        @test output(scaled, name).data ≈ output(faster, name).data
    end

    M_func(x, z, p) = 1 + 0.5 * cos(2pi * x / 10kilometers) * (1 + z / 100)
    varying = Eulerian_filter(; freq_c, frequency_scale_func = M_func)
    for name in ("b_Eulerian_filtered", "u_Eulerian_filtered")
        varying_output = output(varying, name)
        @test all(isfinite, varying_output.data) # including the halo points, which are saved too
        loc = map(L -> L(), Oceananigans.Fields.location(varying_output))
        for (i, k) in ((1, 1), (6, 10)) # points at different x and z
            x, z = Oceananigans.Grids.xnode(i, 1, k, varying_output.grid, loc...), Oceananigans.Grids.znode(i, 1, k, varying_output.grid, loc...)
            uniform = Eulerian_filter(; freq_c = M_func(x, z, nothing) * freq_c)
            @test varying_output.data[i, 1, k, :] ≈ output(uniform, name).data[i, 1, k, :]
        end
    end
end

@testset "Offline Eulerian filter in post-processing reads the original data" begin
    # Offline, the Eulerian filter reads the fields from the original data, so it doesn't depend on the output interval
    # or need the unfiltered fields in the output file: with every other output time removed from the reference output
    # (as if T_out were twice the interval of the original data), and the unfiltered fields, it is the same at the
    # remaining output times
    coarse = reference_output_without_Eulerian_filter("data/reference_offline_output.jld2")
    jldopen(coarse, "a+") do file
        foreach(name -> Base.delete!(file["timeseries"], name), ("b", "u", "w"))
        iterations = sort(parse.(Int, collect(keys(file["timeseries/t"]))))
        for name in keys(file["timeseries"]), iter in iterations[2:2:end]
            Base.delete!(file, "timeseries/$name/$iter")
        end
    end
    compute_Eulerian_filter!(OfflineFilterConfig(original_data_filename = "data/reference_sim.jld2", output_filename = coarse,
                                                 var_names_to_filter = ("b",), velocity_names = ("u", "w"), N = 2,
                                                 freq_c = 1e-4 / 4))
    for name in ("b_Eulerian_filtered", "u_Eulerian_filtered", "w_Eulerian_filtered")
        coarse_output = FieldTimeSeries(coarse, name)
        reference = FieldTimeSeries("data/reference_offline_output.jld2", name)
        @test length(coarse_output.times) < length(reference.times)
        @test coarse_output.data ≈ reference.data[:, :, :, findall(t -> t in coarse_output.times, reference.times)]
    end
end

@testset "Eulerian filter in post-processing of a constant field" begin
    # Each field is taken to be constant before the first saved time (and offline, the sums over later times start
    # from the sums over earlier times), and the weight function is integrated exactly between saved times, so a field
    # that is constant in time is unchanged by the normalised filter, including at the ends of the data
    function constant_b_copy(reference)
        filename = reference_output_without_Eulerian_filter(reference)
        jldopen(filename, "a+") do file
            for iter in filter(!=("serialized"), collect(keys(file["timeseries/b"])))
                data = file["timeseries/b/$iter"]
                Base.delete!(file, "timeseries/b/$iter")
                file["timeseries/b/$iter"] = fill(2.5, size(data))
            end
        end
        return filename
    end

    # Offline, the fields are read from the original data
    offline = reference_output_without_Eulerian_filter("data/reference_offline_output.jld2")
    compute_Eulerian_filter!(OfflineFilterConfig(original_data_filename = constant_b_copy("data/reference_sim.jld2"),
                                                 output_filename = offline, var_names_to_filter = ("b",),
                                                 velocity_names = ("u", "w"), N = 2, freq_c = 1e-4 / 4))
    @test all(FieldTimeSeries(offline, "b_Eulerian_filtered").data .≈ 2.5)

    online = constant_b_copy("data/reference_online_output.jld2")
    compute_Eulerian_filter!(OnlineFilterConfig(grid = jldopen(file -> file["serialized/grid"], online), output_filename = online,
                                                var_names_to_filter = ("b", "T"), velocity_names = ("u", "w"), N = 1,
                                                freq_c = 1e-4 / 4))
    @test all(FieldTimeSeries(online, "b_Eulerian_filtered").data .≈ 2.5)
end
