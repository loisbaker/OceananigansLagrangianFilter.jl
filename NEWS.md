# OceananigansLagrangianFilter.jl release notes

## v0.4.1

### Changes and fixes

- Regridding to the mean position sets grid points within folds of the mean-position map (inside the image of a deformed cell that is turned inside out) to NaN, as they are the mean position of more than one particle. `regrid_to_mean_position!(...; nan_in_folds = false)` keeps the previous values. The fold warning gives the number of points set to NaN. Values outside folds are unchanged.

## v0.4.0

### Breaking changes

- A single exponential is now one term with `b1 = d1 = 0` and `N_coeffs = 1`. `N_coeffs = 0.5`, and `filter_params` with only `a1` and `c1`, are no longer supported: write `(a1 = ..., b1 = 0, c1 = ..., d1 = 0)` instead.
- The filter helpers mark their filters with `form = :online` or `form = :offline`, and passing an online filter to `OfflineFilterConfig` (or an offline filter to `OnlineFilterConfig`) is an error. Filters given without `form` can be used for either.

### New features

- Filters can be any sum of real exponentials (terms with `b = d = 0`, which only need one filtered tracer) and damped cosine and sine terms, so Butterworth filters can have any order `N`, odd or even.
- A feedthrough term `D δ(t)` (`feedthrough = D` in `filter_params`) adds `D` times the original field, for filters whose response doesn't go to zero at high frequency. A filter can be only a feedthrough (`N_coeffs = 0`).
- `offline_from_online` gives the offline filter whose response is the squared magnitude of an online filter's.
- With DSP.jl loaded (a package extension), `filter_params_from_zpk` gives a filter from any of DSP's analog filters: Butterworth, Chebyshev type I and II and elliptic, as lowpass, highpass, bandpass or bandstop filters. `filter_params_from_zpk(zeros, poles, gain)` works without DSP.jl.

### Changes and fixes

- Grids with `Open` sides can be filtered offline. The velocities on an `Open` side are taken from the data, filtered variables should be relaxed in a band along `Open` sides (see Boundary relaxation), and regridding treats `Open` sides as walls.
- The first output of the backward pass of the offline filter now has the negated velocities, as the later outputs do.
- Combined filter outputs are computed by one kernel that loops over the filter terms, instead of a chain of `+` operations whose type grew with the number of terms. Filters with many terms, such as N = 8 Butterworth filters, now compile on the GPU. Float64 outputs are unchanged.
- Regridding to the mean position starts its Newton solve with fixed-point steps, so it no longer stalls when the mean displacement is large. Fewer points are set to NaN, particularly near walls; values elsewhere are unchanged.

## v0.3.0

### Breaking changes

- Oceananigans 0.118 is now required. Data saved by Oceananigans 0.95–0.117 can still be filtered by passing the grid of the original simulation to the config.

### Changes and fixes

- Oceananigans 0.117.1 made initialising a `JLD2Writer` much faster for many computed outputs, as in the filters here, so filters with many terms compile much faster.

## v0.2.0

### Breaking changes

- Oceananigans 0.115 and JLD2 0.6 are now required. Data saved by older Oceananigans versions can still be filtered, by passing the grid of the original simulation to the config.
- `map_to_mean` is replaced by `compute_maps` (output the maps) and `regrid_to_mean` (regrid to the mean position, which needs the maps). With Julie Meunier.
- The relaxation options are renamed: `relaxation_mask_func` and `relaxation_params` replace `boundary_relaxation`, `relax_timescale`, `mask_func` and `mask_params`.
- Offline, `advection = nothing` is replaced by `lagrangian = false` (see below).
- The `npad` and `backend` options are removed.
- Each pass of the offline filter now outputs its contribution to the filtered fields (`create_output_fields` has a `direction` keyword, and negates the mean velocities on the backward pass), and `sum_forward_backward_contributions!` sums them all, so it no longer takes `extra_filtered_velocity_names`.
- Input data is now always read by a `BufferedDataReader` from the original data file, so the intermediate input file and `create_input_data_on_disk` and `load_data` are removed. `initialise_filtered_vars_from_data` and `update_input_data!` now take a `BufferedDataReader` (made with `create_buffered_reader`).
- `get_frequency_response` replaces `get_offline_frequency_response` and `get_online_frequency_response`, and the `direction` of `get_weight_function` is now a `Symbol` (`:both`, `:forward` or `:backward`).
- Python is no longer needed: PythonCall, CondaPkg and SciPy are no longer dependencies.
- `jld2_to_netcdf` writes the interior points only, without halos, and the grid spacings from `xspacings`, `yspacings` and `zspacings` (2D on a `LatitudeLongitudeGrid`), so the NetCDF layout changes.

### New features

- Regridding to the mean position now inverts the map with Newton's method, on the CPU or GPU, instead of using SciPy's Delaunay interpolation. It works in 3D, on stretched grids, with immersed boundaries and on a `LatitudeLongitudeGrid`, and returns `NaN` where no particle in the fluid has its mean position. `regrid_to_mean_position!` takes the `architecture` to run on and the maximum number of iterations `maxiter`. See the new theory page, "Regridding to the mean position".
- A frequency scale (`frequency_scale_func`, `frequency_scale_params` and `frequency_scale_dependencies`) lets the cutoff frequency vary in space and time. With Tatsu D Monkman.
- `lagrangian = false` computes the Eulerian filter with the same equations, online or offline. Online, `filtered_vars_advection` gives the model's advection schemes for it.
- Spectral filters, with `set_offline_spectrum_filter_params` and `set_online_spectrum_filter_params`. Filters can have sine terms that are odd in time (`sine_parity = :odd`), and their terms can be output separately (`outputs = :separate`). `get_weight_function` and `get_frequency_response` can give the response of a single term. With Julie Meunier.
- `extra_auxiliary_var_names` reads unfiltered variables into the offline filter, e.g. for the frequency scale.
- Offline input data can be read from NetCDF files.
- `run_offline_Lagrangian_filter` can run the filter in batches of its terms (`batch_size`), one after the other, each with a smaller model. A model with many tracers is slow to compile, so this reduces the compile time of filters with many terms. The output is the same as without batches.

### Changes and fixes

- Offline, the Eulerian filter in post-processing (`compute_Eulerian_filter!`) reads the original data, at its saved times, rather than the fields in the output file, so it no longer depends on `T_out`.
- The Eulerian filter in post-processing (`compute_Eulerian_filter!`) is computed with running sums, so its cost grows linearly with the number of saved times, and it treats the ends of the data as the Lagrangian filter does. A field that is constant in time is now unchanged by it. It also supports separate outputs, and a frequency scale that depends only on position. The reference test data was regenerated for this and for the new regridding.
- The Eulerian filter in post-processing is sped up: the weights of each running sum are computed once rather than at every point, terms with the same decay rate (such as the cosine and sine terms at each frequency of a spectral filter) share a running sum, and the running sums are computed on the filter's architecture, so on a GPU if the filter runs on one.
- The offline filter compiles its output writer once, rather than again for the backward pass.
- The code is reorganised: the utilities are split into files by purpose (filter parameters, variables, forcing, outputs, initialisation, post-processing and regridding), the forcing of each filtered variable is a single `DiscreteForcing`, and input data is read in a new `DataIO` module, which now holds `update_input_data!` (still exported).
- The integration tests also run on a GPU, if there is one, and CI tests on the LTS and latest Julia.

### Bug fixes

- The backward pass could use the forward pass's input data when there were few saved times in the filter window.
- High-order advection schemes (e.g. `WENO(order=9)`) no longer fail with a `DimensionMismatch`.
- Offline runs without maps (no regridding or mean velocities) no longer fail at the start of the backward pass.
- Passing consistent `T_start`, `T` and `T_end` no longer throws an `UndefVarError`, and `T_start + T` is compared with `T_end` to rounding error.
- When `T_start` or `T_end` is between saved times, the input data is interpolated from the saved times either side.
- The default `output_filename` of `OnlineFilterConfig` now ends in `.jld2`, the name of the file that `JLD2Writer` writes, so that post-processing finds it.
