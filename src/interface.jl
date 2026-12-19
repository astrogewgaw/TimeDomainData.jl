# Accessors. Frequencies in MHz, times in seconds, epochs in MJD.

const _Spectral = Union{DynamicSpectrum, FoldedCube}
const _Sampled = Union{DynamicSpectrum, TimeSeries, DMTransform}
const _Folded = Union{FoldedCube, PulseProfile}
const _Dispersed = Union{DynamicSpectrum, TimeSeries, FoldedCube, PulseProfile}

# --- frequency ---------------------------------------------------------------

"""
    freqs(x)

Centre frequency (MHz) of each channel, in storage order.
"""
freqs(ds::DynamicSpectrum) = range(ds.fch1; step = ds.foff, length = nchans(ds))
freqs(c::FoldedCube) = c.freqs

"Number of frequency channels (or subbands)."
nchans(ds::DynamicSpectrum) = size(ds, 1)
nchans(c::FoldedCube) = size(c, 2)

"Channel width in MHz (always positive)."
channelwidth(ds::DynamicSpectrum) = abs(ds.foff)

"Total bandwidth in MHz, `nchans(ds) * channelwidth(ds)`."
bandwidth(ds::DynamicSpectrum) = nchans(ds) * channelwidth(ds)

"Centre frequency (MHz) of the highest channel."
fhigh(ds::DynamicSpectrum) = ds.foff < 0 ? ds.fch1 : last(freqs(ds))
fhigh(c::FoldedCube) = maximum(c.freqs)

"Centre frequency (MHz) of the lowest channel."
flow(ds::DynamicSpectrum) = ds.foff < 0 ? last(freqs(ds)) : ds.fch1
flow(c::FoldedCube) = minimum(c.freqs)

"Centre frequency (MHz) of the band, midway between [`fhigh`](@ref) and [`flow`](@ref)."
fcentre(x::_Spectral) = (fhigh(x) + flow(x)) / 2

# --- time --------------------------------------------------------------------

"""
    times(x)

Time (s) of each sample relative to the first one. For a `FoldedCube`, the
start time of each subintegration.
"""
times(x::_Sampled) = range(0.0; step = x.tsamp, length = nsamples(x))
times(c::FoldedCube) = c.subtimes

"Number of time samples."
nsamples(ds::DynamicSpectrum) = size(ds, 2)
nsamples(ts::TimeSeries) = length(ts)
nsamples(dmt::DMTransform) = size(dmt, 1)

"""
Sampling time in seconds. For folded data, that of the data that were folded
(`NaN` if not recorded).
"""
sampletime(x::Union{_Sampled, _Folded}) = x.tsamp

"MJD of the first sample."
starttime(x::_Sampled) = x.tstart

"Duration in seconds, `nsamples(x) * sampletime(x)`."
duration(x::_Sampled) = nsamples(x) * sampletime(x)

# --- dispersion measure -------------------------------------------------------

"DM (pc cm⁻³) the data have been dedispersed or folded at."
dm(x::_Dispersed) = x.dm

"Trial DMs (pc cm⁻³) of a `DMTransform`, one per column."
dms(dmt::DMTransform) = dmt.dms

"Number of trial DMs."
ndms(dmt::DMTransform) = length(dmt.dms)

"""
    reffreq(x)

The frequency (MHz) whose arrival times the time axis of dedispersed data
gives: a pulse that reaches `reffreq(x)` at time `t` appears at `t` in `x`.
`Inf` means delays were removed to infinite frequency; `NaN` that the
reference is not recorded, as for raw data at DM 0, where it does not matter.
"""
reffreq(x::Union{_Sampled, _Folded}) = x.fref

# --- folding -----------------------------------------------------------------

"Number of phase bins."
nbins(c::FoldedCube) = size(c, 1)
nbins(p::PulseProfile) = length(p)

"Number of subintegrations."
nsubints(c::FoldedCube) = size(c, 3)

"Phase (in turns, from 0) at the start of each bin."
phases(x::_Folded) = range(0.0; step = 1 / nbins(x), length = nbins(x))

"The [`FoldEphemeris`](@ref) used to fold the data."
ephemeris(x::_Folded) = x.eph

"Spin period in seconds at the reference epoch."
period(e::FoldEphemeris) = 1 / e.f0
period(x::_Folded) = period(ephemeris(x))

# --- header ------------------------------------------------------------------

"The [`ObservationInfo`](@ref) header."
info(x::AbstractTimeDomainRadioData) = x.info

"Source name."
source(x::AbstractTimeDomainRadioData) = info(x).source

# --- helpers -----------------------------------------------------------------

"""
    descending(ds::DynamicSpectrum)

Return `ds` with the highest frequency in channel 1 (`foff < 0`), which is the
order dedispersion and folding routines expect. If `ds` is already in that
order it is returned as is; otherwise a reversed-channel view is returned, with
`fch1` and `foff` updated. No data are copied.
"""
function descending(ds::DynamicSpectrum)
    ds.foff < 0 && return ds
    n = nchans(ds)
    return DynamicSpectrum(
        view(parent(ds), n:-1:1, :),
        last(freqs(ds)),
        -ds.foff,
        ds.tsamp,
        ds.tstart,
        ds.dm,
        ds.info,
        ds.fref,
    )
end

"""
    timeseries(ds::DynamicSpectrum)

Sum over channels and return the result as a [`TimeSeries`](@ref) at the DM
(and reference frequency) of `ds`.
"""
function timeseries(ds::DynamicSpectrum)
    return TimeSeries(
        vec(sum(parent(ds); dims = 1)), ds.tsamp, ds.tstart, ds.dm, ds.info, ds.fref
    )
end

"""
    profile(c::FoldedCube)

Sum over channels and subintegrations and return a [`PulseProfile`](@ref).
"""
function profile(c::FoldedCube)
    return PulseProfile(
        vec(sum(parent(c); dims = (2, 3))), c.eph, c.dm, c.info, c.fref, c.tsamp
    )
end

"""
    withdata(x, data)

Wrap `data` with the metadata of `x`. `data` must have the same size as `x`
but may have a different element or array type. Use it to return typed
results from routines that work on `parent(x)`.
"""
function withdata(x::AbstractTimeDomainRadioData, data::AbstractArray)
    size(data) == size(x) ||
        throw(DimensionMismatch("new data has size $(size(data)), expected $(size(x))"))
    return _withdata(x, data)
end
function _withdata(x::DynamicSpectrum, d)
    return DynamicSpectrum(d, x.fch1, x.foff, x.tsamp, x.tstart, x.dm, x.info, x.fref)
end
_withdata(x::TimeSeries, d) = TimeSeries(d, x.tsamp, x.tstart, x.dm, x.info, x.fref)
_withdata(x::DMTransform, d) = DMTransform(d, x.dms, x.tsamp, x.tstart, x.info, x.fref)
function _withdata(x::FoldedCube, d)
    return FoldedCube(d, x.freqs, x.subtimes, x.eph, x.dm, x.info, x.fref, x.tsamp)
end
_withdata(x::PulseProfile, d) = PulseProfile(d, x.eph, x.dm, x.info, x.fref, x.tsamp)
