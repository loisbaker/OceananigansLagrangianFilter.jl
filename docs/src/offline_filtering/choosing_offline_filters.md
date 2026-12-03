# Choosing offline filters

## General form

The offline filter uses weight functions of the form
```math
G(t) = D\,\delta(t) + \sum_{n=1}^{N_\mathrm{coeffs}} e^{-c_n|t|}(a_n\cos{d_n t} + b_n\sigma(t)\sin{d_n|t|})\,,
```
where ``a_n``, ``b_n``, ``c_n``, ``d_n`` and ``D`` are real scalars and ``c_n > 0``. Each term with ``d_n \neq 0`` is a complex conjugate pair of exponentials. A term with ``b_n = d_n = 0`` is a single real exponential, ``a_n e^{-c_n|t|}``, and only needs one filtered tracer instead of two. A filter can be any mix of the two kinds of term. The sine terms are even in time by default, with ``\sigma(t) = 1``, so that ``G`` is even; they can instead be odd in time, with ``\sigma(t) = \mathrm{sgn}(t)`` (see `sine_parity` below). These coefficients can be provided to [`OfflineFilterConfig`](@ref) inside the `NamedTuple` `filter_params`.

```julia
filter_params = (a1 = 0.5, b1 = 0.5, c1 = 1, d1 = 1)

```
The feedthrough term ``D\,\delta(t)`` is optional, given by `feedthrough = D` in `filter_params` (0 by default). It adds ``D`` times the original field to the filtered field (and ``D`` times the velocity to the mean velocity). ``D`` is the high-frequency limit of this filter's frequency response, which doesn't go to zero for filters such as even-order Chebyshev type II (inverse Chebyshev) or elliptic filters. All the coefficients, including ``D``, are those of the offline weight function itself: for example, an offline filter designed as the squared magnitude ``|H(\omega)|^2`` of a response ``H`` with high-frequency limit ``D_H`` has ``D = D_H^2``. A filter can be only a feedthrough (`N_coeffs = 0`).

`filter_params` can also contain two options for how the filter is applied and output, given as `Symbol`s:
- `sine_parity`: `:even` (default), for even sine terms, or `:odd`, for odd sine terms ``b_n \sin(d_n t)``.
- `outputs`: `:combined` (default), to output each filtered quantity as the sum of its terms (e.g. `b_Lagrangian_filtered`), or `:separate`, to output each term separately, named after its filtered tracer with a `_scaled` suffix (e.g. `b_C1_scaled` and `b_S1_scaled`, the ``a_1`` and ``b_1`` terms of the filtered ``b``, summed over the forward and backward passes). Separate outputs can't be regridded to the mean position.

For the weight function to be normalised (so that the mean of a constant is the constant itself, i.e. the gain at zero frequency is 1), these coefficients must be chosen such that

```math
\sum_{n=1}^{N_\mathrm{coeffs}} \frac{a_nc_n + b_n d_n}{c_n^2 +d_n^2} = \frac{1 - D}{2}
```

for even sine terms, where ``D`` is the feedthrough (0 if there is none). Odd sine terms integrate to zero, so for odd sine terms the ``b_n d_n`` terms are left out.

Un-normalised filters can be used (for example the spectral filter below), but `regrid_to_mean` will be set to false as the maps are no longer displacements from the mean position. 

To check a filter, [`get_weight_function`](@ref) and [`get_frequency_response`](@ref) compute its weight function and frequency response, for the whole filter or a single term (e.g. `term = "C1"`).

Each complex pair needs two filtered tracers and each real exponential one, so a weight function composed of ``N`` exponentials needs ``N`` filtered tracers to find the Lagrangian mean of each tracer. The number of equations that the filtering simulation solves is therefore linear in ``N``, so beware making ``N`` too large. 

## Exponential
A single real exponential has one term with ``b_1 = d_1 = 0`` (or set ``N = 1``):

```julia
filter_params = (a1 = 0.5, b1 = 0, c1 = 1, d1 = 0)
```
giving 
```math
G(t) = a_1 e^{-c_1 |t|}\,.
```

## Butterworth (squared)

Instead of providing the individual parameters in `filter_params`, the user can provide ``N`` (the filter order, a positive integer) and `freq_c` (the cut-off frequency) to use a filter with frequency response 

```math
\begin{equation}
    \hat{G}(\omega) = \frac{1}{1 + \left(\omega/\omega_c\right)^{2N}}\,.
\end{equation} 
```

This frequency response is the squared amplitude of that of the Butterworth order-``N`` filter.

The filter coefficients are set as
```math
\begin{align}
    a_n &= \frac{\omega_c}{N}\sin{\frac{\pi}{2N}(2n-1)}\,, \\
    b_n &= \frac{\omega_c}{N}\cos{\frac{\pi}{2N}(2n-1)}\,, \\
    c_n &= \omega_c\sin{\frac{\pi}{2N}(2n-1)}\,, \\
    d_n &= \omega_c\cos{\frac{\pi}{2N}(2n-1)}\,.
\end{align}
```
for ``n = 1, \dots, \lceil N/2 \rceil``. For odd ``N``, the last term is a real exponential, with ``a_n = \omega_c/(2N)``, ``b_n = d_n = 0`` and ``c_n = \omega_c``.

## Squared online filters

[`offline_from_online`](@ref) turns an online filter (see [Choosing online filters](@ref)) with response ``H(\omega)`` into the offline filter with response ``|H(\omega)|^2``: the online filter applied forward in time, then backward in time on the result. Its response is real, and its weight function even.

The offline filter also runs two passes, but differently: both passes filter the original data, and their outputs are added. The forward pass, run forward in time, gives the contribution of the weight function at times before each output time, and the backward pass, run backward in time, the contribution at times after it. The backward pass doesn't filter the output of the forward pass.

So the passes can't use the online filter's coefficients. Instead, `offline_from_online` writes the squared filter's weight function in the general form above, and the passes use its coefficients: each online term gives a term with the same ``c_n`` and ``d_n`` and amplitude ``a_n' - i b_n' = (a_n - i b_n) H(c_n - i d_n)`` (``a_n' = a_n H(c_n)`` for a real exponential), where ``H`` is the online transfer function, and the feedthrough ``D`` becomes ``D^2``.

For example, the first of these is `set_offline_BW2_filter_params(N = 3, freq_c = 1e-4)`, and the second uses a DSP.jl filter (see [Choosing online filters](@ref)):

```julia
filter_params = offline_from_online(set_online_BW_filter_params(N = 3, freq_c = 1e-4))

using DSP
filter_params = offline_from_online(filter_params_from_zpk(analogfilter(Bandpass(1e-4, 2e-4), Chebyshev2(4, 40))))
```

The helpers mark their filters `form = :online` or `form = :offline`, and an online filter in [`OfflineFilterConfig`](@ref) is an error. Filters without `form` work in either.

## Spectral filter

A spectral filter, [`set_offline_spectrum_filter_params`](@ref), extracts the signal in a narrow band around each of a set of frequencies ``\omega_n``, using an exponential window that lasts a time of about ``1/\alpha``:

```julia
filter_params = set_offline_spectrum_filter_params(alpha = 1e-5, freqs = [1e-4, 2e-4], normalisation = :unit_gain)
```

The weight functions at each frequency are
```math
\begin{align}
    G_{Cn}(t) &= A_n e^{-\alpha|t|}\cos{\omega_n t}\,, \\
    G_{Sn}(t) &= A_n e^{-\alpha|t|}\sin{\omega_n t}\,,
\end{align}
```
so that ``a_n = b_n = A_n``, ``c_n = \alpha`` and ``d_n = \omega_n``, with odd sine terms (`sine_parity = :odd`). Each term is output separately (`outputs = :separate`), e.g. `b_C1_scaled` and `b_S1_scaled` for a filtered variable `b` at ``\omega_1``.

There are two normalisations:
- `:spectral` (default): ``A_n = \sqrt{\alpha}``, so that the window has unit energy. Then the sum of the squares of the two outputs at ``\omega_n`` (e.g. `b_C1_scaled^2 + b_S1_scaled^2`) estimates the (two-sided) power spectral density of the signal at ``\omega_n``.
- `:unit_gain`: ``A_n = \alpha(\alpha^2 + 4\omega_n^2)/(2\alpha^2 + 4\omega_n^2)``, so that the cosine term (e.g. `b_C1_scaled`) passes a signal at exactly ``\omega_n`` through unchanged. Its frequency response is
```math
\hat{G}_{Cn}(\omega) = A_n\left(\frac{\alpha}{\alpha^2 + (\omega - \omega_n)^2} + \frac{\alpha}{\alpha^2 + (\omega + \omega_n)^2}\right)\,,
```
which is real (the weight function is even), and ``A_n`` is chosen so that ``\hat{G}_{Cn}(\omega_n) = 1``.

The Eulerian filter for comparison (`compute_Eulerian_filter = true`) also outputs the terms separately, e.g. `b_Eulerian_filtered_C1_scaled`.
