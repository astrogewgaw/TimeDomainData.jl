"""
    TimeDomainRadioData

Shared, dependency-free containers and an accessor interface for time-domain
radio astronomy data: dynamic spectra, time series, DM–time transforms, folded
cubes and pulse profiles.

Conventions (see the README for details):

- Frequencies in MHz, times in seconds, epochs in MJD, DMs in pc cm⁻³.
- `DynamicSpectrum` is `nchan × nsamp`; channel `c` is centred at
  `fch1 + (c - 1) * foff`. `foff < 0` (highest frequency first) is the
  ecosystem convention; use [`descending`](@ref) to obtain it.
- `DMTransform` is `nsamp × ndm`, so each column is a time series.
- `FoldedCube` is `nbin × nchan × nsubint`.
"""
module TimeDomainRadioData

export AbstractTimeDomainRadioData, DMTransform, DynamicSpectrum, FoldEphemeris, FoldedCube
export ObservationInfo, PulseProfile, TimeSeries

export bandwidth, channelwidth, descending, dm, dms, duration, ephemeris, fcentre, fhigh
export flow, freqs, info, nbins, nchans, ndms, nsamples, nsubints, period, phases, profile
export reffreq, sampletime, source, starttime, times, timeseries, withdata

include("types.jl")
include("interface.jl")
include("show.jl")

end
