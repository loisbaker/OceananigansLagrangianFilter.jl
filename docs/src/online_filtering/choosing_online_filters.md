# Choosing online filters

## General form

The online filter uses weight functions of the form
```math
G(t) = 
\begin{cases}
&D\,\delta(t) + \sum_{n=1}^{N_\mathrm{coeffs}} e^{-c_n t}(a_n\cos{d_n t} + b_n\sin{d_n t})\,, \hspace{1cm} &t \geq 0 \,, \\
& 0 &t < 0 \,,
\end{cases}
```
where ``a_n``, ``b_n``, ``c_n``, ``d_n`` and ``D`` are real scalars and ``c_n > 0``. Each term with ``d_n \neq 0`` is a complex conjugate pair of exponentials. A term with ``b_n = d_n = 0`` is a single real exponential, ``a_n e^{-c_n t}``, and only needs one filtered tracer instead of two. A filter can be any mix of the two kinds of term. These coefficients can be provided to [`OnlineFilterConfig`](@ref) inside the `NamedTuple` `filter_params`.

```julia
filter_params = (a1 = 1, b1 = 1, c1 = 1, d1 = 1)
```
The feedthrough term ``D\,\delta(t)`` is optional, given by `feedthrough = D` in `filter_params` (0 by default). It adds ``D`` times the original field to the filtered field (and ``D`` times the velocity to the mean velocity). ``D`` is the high-frequency limit of the frequency response, which doesn't go to zero for filters such as even-order Chebyshev type II (inverse Chebyshev) or elliptic filters. A filter can be only a feedthrough (`N_coeffs = 0`).

For the weight function to be normalised (so that the mean of a constant is the constant itself), these coefficients must be chosen such that

```math
D + \sum_{n=1}^{N_\mathrm{coeffs}} \frac{a_nc_n + b_n d_n}{c_n^2 +d_n^2} = 1\,,
```

where ``D`` is the feedthrough (0 if there is none).

Un-normalised filters can be used (for example the spectral filter below), but `regrid_to_mean` will be set to false as the maps are no longer displacements from the mean position. 

`filter_params` can also contain the option `outputs`: `:combined` (default), to output each filtered quantity as the sum of its terms (e.g. `b_Lagrangian_filtered`), or `:separate`, to output each term separately, named after its filtered tracer with a `_scaled` suffix (e.g. `b_C1_scaled` and `b_S1_scaled`, the ``a_1`` and ``b_1`` terms of the filtered ``b``). Separate outputs can't be regridded to the mean position. (The option `sine_parity` of the offline filter has no effect here, since the online weight function is only used for ``t > 0``.)

To check a filter, [`get_weight_function`](@ref) and [`get_frequency_response`](@ref) (with `direction = :forward`) compute its weight function and frequency response, for the whole filter or a single term (e.g. `term = "C1"`).

Each complex pair needs two filtered tracers and each real exponential one, so a weight function composed of ``N`` exponentials needs ``N`` filtered tracers to find the Lagrangian mean of each tracer. The number of equations that the filtering simulation solves is therefore linear in ``N``, so beware making ``N`` too large. 

## Exponential
A single real exponential has one term with ``b_1 = d_1 = 0`` (or set ``N = 1``):

```julia
filter_params = (a1 = 1, b1 = 0, c1 = 1, d1 = 0)
```
giving 
```math
G(t) = a_1 e^{-c_1 t}\,.
```

## Butterworth

Instead of providing the individual parameters in `filter_params`, the user can provide ``N`` (the filter order, a positive integer) and `freq_c` (the cut-off frequency) to use a filter with frequency response 

```math
\begin{equation}
    |\hat{G}(\omega)| = \frac{1}{\sqrt{1 + \left(\omega/\omega_c\right)^{2N}}}\,.
\end{equation} 
```

This is a Butterworth order-``N`` filter.

## Other filter shapes, with DSP.jl

With [DSP.jl](https://github.com/JuliaDSP/DSP.jl) loaded, any analog filter from `DSP.analogfilter` can be used, with [`filter_params_from_zpk`](@ref):

```julia
using DSP
filter_params = filter_params_from_zpk(analogfilter(Lowpass(1e-4), Elliptic(4, 0.5, 40)); normalise = true)
```

The filter shapes are `Butterworth(N)`, `Chebyshev1(N, ripple)` (ripple in the passband, in dB), `Chebyshev2(N, attenuation)` (a stopband floor, attenuation in dB) and `Elliptic(N, ripple, attenuation)` (both, with the sharpest cut-off for a given order). Each can be a `Lowpass(ω_c)`, `Highpass(ω_c)`, `Bandpass(ω_1, ω_2)` or `Bandstop(ω_1, ω_2)` filter, with frequencies in radians per unit time. A bandpass or bandstop filter has twice as many exponentials as its order. The cut-off ``\omega_c`` is the ``-3`` dB point for `Butterworth`, the edge of the passband for `Chebyshev1` and `Elliptic`, and the edge of the stopband for `Chebyshev2`.

DSP.jl gives the filter's transfer function ``H(s) = k \prod_j (s - z_j)/\prod_n (s - p_n)`` as its zeros ``z_j``, poles ``p_n`` and gain ``k``, which [`filter_params_from_zpk`](@ref) writes as a sum of exponentials by partial fractions: each real pole ``-c_n`` gives a real exponential term, and each complex conjugate pair ``-c_n \pm i d_n`` a cosine and sine term. If there are as many zeros as poles (e.g. even-order `Chebyshev2` and `Elliptic` lowpass filters, and highpass and bandstop filters), the response doesn't go to zero at high frequency, and the filter has a feedthrough ``D = k``. Zeros, poles and gain can also be given directly, as `filter_params_from_zpk(zeros, poles, gain)`.

Even-order `Chebyshev1` and `Elliptic` lowpass and bandstop filters have their passband ripple at zero frequency, so their gain there is less than 1 and they don't preserve a constant. Like highpass and bandpass filters, which have zero frequency in their stopband, they are then not normalised: the maps aren't displacements from the mean position, and `regrid_to_mean` is set to false. `normalise = true` divides a filter with zero frequency in its passband by its gain there, so that it is normalised (and its passband ripple is then above 1).

Filters with sharper cut-offs have weight functions that decay more slowly, so need longer to spin up. Check a filter with [`get_frequency_response`](@ref) (with `direction = :forward`) and [`get_weight_function`](@ref) before using it.

The helpers mark their filters with `form = :online` (or `form = :offline` for the offline filters), and passing an offline filter to [`OnlineFilterConfig`](@ref) is an error. Filters given without `form` can be used for either.

## Spectral filter

A spectral filter, [`set_online_spectrum_filter_params`](@ref), is the causal version of the offline spectral filter (see [Choosing offline filters](@ref)). It extracts the signal in a narrow band around each of a set of frequencies ``\omega_n``, using an exponential window over the past that lasts a time of about ``1/\alpha``:

```julia
filter_params = set_online_spectrum_filter_params(alpha = 1e-5, freqs = [1e-4, 2e-4], normalisation = :unit_gain)
```

The weight functions at each frequency are, for ``t > 0``,
```math
\begin{align}
    G_{Cn}(t) &= A_n e^{-\alpha t}\cos{\omega_n t}\,, \\
    G_{Sn}(t) &= A_n e^{-\alpha t}\sin{\omega_n t}\,,
\end{align}
```
so that ``a_n = b_n = A_n``, ``c_n = \alpha`` and ``d_n = \omega_n``. Each term is output separately (`outputs = :separate`), e.g. `b_C1_scaled` and `b_S1_scaled` for a filtered variable `b` at ``\omega_1``. Because the window only uses the past, changes in the amplitude of the signal show up in the outputs after a delay of about ``1/\alpha``.

There are two normalisations:
- `:spectral` (default): ``A_n = \sqrt{2\alpha}``, so that the (one-sided) window has unit energy. Then, as for the offline filter, the sum of the squares of the two outputs at ``\omega_n`` (e.g. `b_C1_scaled^2 + b_S1_scaled^2`) estimates the (two-sided) power spectral density of the signal at ``\omega_n``.
- `:unit_gain`: ``A_n = \alpha\sqrt{\alpha^2 + 4\omega_n^2}/\sqrt{\alpha^2 + \omega_n^2}``, so that the cosine term (e.g. `b_C1_scaled`) passes a signal at exactly ``\omega_n`` with its amplitude preserved. Its frequency response is
```math
\hat{G}_{Cn}(\omega) = \frac{A_n}{2}\left(\frac{1}{\alpha + i(\omega - \omega_n)} + \frac{1}{\alpha + i(\omega + \omega_n)}\right)\,,
```
and ``A_n`` is chosen so that ``|\hat{G}_{Cn}(\omega_n)| = 1``. Unlike the offline filter, ``\hat{G}_{Cn}(\omega_n)`` is complex, since the weight function is one-sided, so the phase of the signal is shifted slightly, by about ``\alpha/(2\omega_n)`` radians.

The Eulerian filter for comparison ([`compute_Eulerian_filter!`](@ref)) also outputs the terms separately, e.g. `b_Eulerian_filtered_C1_scaled`.
