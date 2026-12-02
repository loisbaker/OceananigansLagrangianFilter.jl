using OceananigansLagrangianFilter.Utils: regrid_fields
using JLD2

@testset "Open boundaries" begin

    # Regridding treats an Open side as a wall: the same result as Bounded
    @testset "regridding on an Open grid" begin
        grids = [RectilinearGrid(CPU(), size = (8, 8), x = (0, 1), z = (0, 1), topology = (T, Flat, Bounded)) for T in (Bounded, Open)]
        shift = (0.3 / 8, 0.2 / 8)
        results = map(grids) do grid
            x, z = ((-grid.Hx+1:8+grid.Hx) .- 0.5) ./ 8, ((-grid.Hz+1:8+grid.Hz) .- 0.5) ./ 8 # centres, with halos
            data(f) = [f(xi, zk) for xi in x, _ in 1:1, zk in z]
            maps = (data((x, z) -> shift[1]), nothing, data((x, z) -> shift[2]))
            regridded, status, _ = regrid_fields(grid, maps, (data((x, z) -> 1 + 2x + 4z),))
            (regridded, status)
        end
        @test isequal(results[1][1], results[2][1]) && results[1][2] == results[2][2]
    end

    # Uniform flow through an x-Open domain: the filter runs, and warns if there is no relaxation at the Open sides
    @testset "filtering on an Open grid" begin
        datafile, outfile = "test_open_data.jld2", "test_open_filtered.jld2"
        rm.((datafile, outfile), force = true)
        Lx, Nx, U = 10kilometers, 10, 0.2
        grid = RectilinearGrid(CPU(), size = (Nx, 2), halo = (4, 4), x = (0, Lx), z = (-100, 0), topology = (Open, Flat, Bounded))

        times = collect(0:2hours:1days)
        u_fts = FieldTimeSeries{Face, Center, Center}(grid, times; backend = OnDisk(), path = datafile, name = "u")
        w_fts = FieldTimeSeries{Center, Center, Face}(grid, times; backend = OnDisk(), path = datafile, name = "w")
        c_fts = FieldTimeSeries{Center, Center, Center}(grid, times; backend = OnDisk(), path = datafile, name = "c")
        u, w, c = XFaceField(grid), ZFaceField(grid), CenterField(grid)
        parent(u) .= U
        for (n, t) in enumerate(times)
            set!(c, (x, z) -> sin(2π * (x - U * t) / Lx))
            set!(u_fts, u, n); set!(w_fts, w, n); set!(c_fts, c, n)
        end

        filter_kw = (original_data_filename = datafile, output_filename = outfile, var_names_to_filter = ("c",),
                     velocity_names = ("u", "w"), architecture = CPU(), Δt = 10minutes, T_out = 2hours, N = 1, freq_c = 1e-4)
        @test_logs (:warn, r"Open side") match_mode = :any OfflineFilterConfig(; filter_kw...)

        edge_mask(x, z, p) = max(0, 1 - x / p.band, 1 - (p.Lx - x) / p.band)
        config = OfflineFilterConfig(; filter_kw..., relaxation_mask_func = edge_mask, relaxation_params = (; timescale = 10minutes, band = 2kilometers, Lx))
        run_offline_Lagrangian_filter(config)

        jldopen(outfile) do file
            for name in ("c_Lagrangian_filtered", "c_Lagrangian_filtered_at_mean"), it in keys(file["timeseries/t"])
                @test !any(isnan, file["timeseries/$name/$it"][5:Nx+4, 1, 5:6])
            end
        end
        rm.((datafile, outfile), force = true)
    end
end
