module OceananigansLagrangianFilterDSPExt

using DSP: ZeroPoleGain
import OceananigansLagrangianFilter.Utils: filter_params_from_zpk

filter_params_from_zpk(f::ZeroPoleGain{:s}; normalise = false) = filter_params_from_zpk(f.z, f.p, f.k; normalise)
filter_params_from_zpk(::ZeroPoleGain; normalise = false) = error("The filter must be analog: design it with DSP.analogfilter, not digitalfilter.")

end
