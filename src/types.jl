"""
    AbstractTimeDomainRadioData{T, N} <: AbstractArray{T, N}

Supertype of all containers in this package. Every subtype wraps an array in
its `data` field and behaves as that array (`size`, indexing, `parent`), so it
can be passed straight to functions that accept plain arrays.
"""
abstract type AbstractTimeDomainRadioData{T, N} <: AbstractArray{T, N} end

Base.parent(x::AbstractTimeDomainRadioData) = x.data
Base.size(x::AbstractTimeDomainRadioData) = size(parent(x))
Base.axes(x::AbstractTimeDomainRadioData) = axes(parent(x))
Base.IndexStyle(::Type{<:AbstractTimeDomainRadioData}) = IndexCartesian()
Base.@propagate_inbounds Base.getindex(
    x::AbstractTimeDomainRadioData{T, N}, I::Vararg{Int, N}
) where {T, N} = getindex(parent(x), I...)
Base.@propagate_inbounds Base.getindex(x::AbstractTimeDomainRadioData, i::Int) =
    getindex(parent(x), i)
Base.@propagate_inbounds Base.setindex!(
    x::AbstractTimeDomainRadioData{T, N}, v, I::Vararg{Int, N}
) where {T, N} = setindex!(parent(x), v, I...)
Base.@propagate_inbounds Base.setindex!(x::AbstractTimeDomainRadioData, v, i::Int) =
    setindex!(parent(x), v, i)

"""
    ObservationInfo(;
        source = "", telescope = "", backend = "", ra = NaN, dec = NaN,
        barycentric = false, nbits = 0, extras = Dict{Symbol, Any}()
    )

Format-agnostic observation header. `ra` and `dec` are J2000 coordinates in
degrees. `nbits` is the bit depth on disk (0 if unknown). `extras` holds any
format-specific keys, so that readers and writers can round-trip losslessly.
"""
Base.@kwdef struct ObservationInfo
    source::String = ""
    telescope::String = ""
    backend::String = ""
    ra::Float64 = NaN
    dec::Float64 = NaN
    barycentric::Bool = false
    nbits::Int = 0
    extras::Dict{Symbol, Any} = Dict{Symbol, Any}()
end

function Base.:(==)(a::ObservationInfo, b::ObservationInfo)
    return all(fieldnames(ObservationInfo)) do f
        x, y = getfield(a, f), getfield(b, f)
        return x isa Float64 ? isequal(x, y) : x == y
    end
end

"""
    FoldEphemeris(f0, f1 = 0.0, f2 = 0.0, epoch = 0.0)
    FoldEphemeris(; f0, f1 = 0.0, f2 = 0.0, epoch = 0.0)

Spin ephemeris used for folding: frequency `f0` (Hz), its derivatives `f1`
(Hz/s) and `f2` (Hz/s²), referenced to `epoch` (MJD).
"""
struct FoldEphemeris
    f0::Float64
    f1::Float64
    f2::Float64
    epoch::Float64
    function FoldEphemeris(f0::Real, f1::Real = 0.0, f2::Real = 0.0, epoch::Real = 0.0)
        f0 > 0 || throw(ArgumentError("f0 must be positive, got $f0"))
        return new(f0, f1, f2, epoch)
    end
end
FoldEphemeris(; f0, f1 = 0.0, f2 = 0.0, epoch = 0.0) = FoldEphemeris(f0, f1, f2, epoch)

function _checktsamp(tsamp)
    return tsamp > 0 || throw(ArgumentError("tsamp must be positive, got $tsamp"))
end
function _checkfoldtsamp(tsamp)
    return isnan(tsamp) ||
        tsamp > 0 ||
        throw(ArgumentError("tsamp must be positive or NaN, got $tsamp"))
end
function _checkfref(fref)
    return isnan(fref) ||
        fref > 0 ||
        throw(ArgumentError("fref must be positive, Inf or NaN, got $fref"))
end

"""
    DynamicSpectrum(
        data::AbstractMatrix; fch1, foff, tsamp, tstart = 0.0, dm = 0.0,
        info = ObservationInfo(), fref = NaN
    )

Filterbank data of size `nchan × nsamp`. Channel `c` is centred at
`fch1 + (c - 1) * foff` MHz; `foff < 0` means highest frequency first, which
is the convention algorithms expect (see [`descending`](@ref)). `tsamp` is the
sampling time in seconds, `tstart` the MJD of the first sample, and `dm` the
DM the data have already been dedispersed to (0 for raw data). For
dedispersed data, `fref` is the frequency (MHz) whose arrival times the time
axis gives: see [`reffreq`](@ref).
"""
struct DynamicSpectrum{T, A <: AbstractMatrix{T}} <: AbstractTimeDomainRadioData{T, 2}
    data::A
    fch1::Float64
    foff::Float64
    tsamp::Float64
    tstart::Float64
    dm::Float64
    info::ObservationInfo
    fref::Float64
    function DynamicSpectrum(
            data::AbstractMatrix{T},
            fch1::Real,
            foff::Real,
            tsamp::Real,
            tstart::Real,
            dm::Real,
            info::ObservationInfo,
            fref::Real = NaN,
        ) where {T}
        foff != 0 || throw(ArgumentError("foff must be non-zero"))
        _checktsamp(tsamp)
        _checkfref(fref)
        return new{T, typeof(data)}(data, fch1, foff, tsamp, tstart, dm, info, fref)
    end
end
function DynamicSpectrum(
        data::AbstractMatrix;
        fch1,
        foff,
        tsamp,
        tstart = 0.0,
        dm = 0.0,
        info = ObservationInfo(),
        fref = NaN,
    )
    return DynamicSpectrum(data, fch1, foff, tsamp, tstart, dm, info, fref)
end

"""
    TimeSeries(
        data::AbstractVector; tsamp, tstart = 0.0, dm = 0.0,
        info = ObservationInfo(), fref = NaN
    )

A (usually dedispersed) time series sampled every `tsamp` seconds, starting at
MJD `tstart`, at dispersion measure `dm`, giving arrival times at the frequency
`fref` (MHz): see [`reffreq`](@ref).
"""
struct TimeSeries{T, A <: AbstractVector{T}} <: AbstractTimeDomainRadioData{T, 1}
    data::A
    tsamp::Float64
    tstart::Float64
    dm::Float64
    info::ObservationInfo
    fref::Float64
    function TimeSeries(
            data::AbstractVector{T},
            tsamp::Real,
            tstart::Real,
            dm::Real,
            info::ObservationInfo,
            fref::Real = NaN,
        ) where {T}
        _checktsamp(tsamp)
        _checkfref(fref)
        return new{T, typeof(data)}(data, tsamp, tstart, dm, info, fref)
    end
end
function TimeSeries(
        data::AbstractVector;
        tsamp,
        tstart = 0.0,
        dm = 0.0,
        info = ObservationInfo(),
        fref = NaN,
    )
    return TimeSeries(data, tsamp, tstart, dm, info, fref)
end

"""
    DMTransform(
        data::AbstractMatrix; dms, tsamp, tstart = 0.0, info = ObservationInfo(),
        fref = NaN
    )

Dedispersed data of size `nsamp × ndm`: column `j` is the time series at
`dms[j]`, giving arrival times at the frequency `fref` (MHz): see
[`reffreq`](@ref).
"""
struct DMTransform{T, A <: AbstractMatrix{T}} <: AbstractTimeDomainRadioData{T, 2}
    data::A
    dms::Vector{Float64}
    tsamp::Float64
    tstart::Float64
    info::ObservationInfo
    fref::Float64
    function DMTransform(
            data::AbstractMatrix{T},
            dms::AbstractVector{<:Real},
            tsamp::Real,
            tstart::Real,
            info::ObservationInfo,
            fref::Real = NaN,
        ) where {T}
        length(dms) == size(data, 2) || throw(
            DimensionMismatch(
                "length(dms) = $(length(dms)) but data has $(size(data, 2)) columns",
            ),
        )
        _checktsamp(tsamp)
        _checkfref(fref)
        return new{T, typeof(data)}(
            data, collect(Float64, dms), tsamp, tstart, info, fref
        )
    end
end
function DMTransform(
        data::AbstractMatrix; dms, tsamp, tstart = 0.0, info = ObservationInfo(), fref = NaN
    )
    return DMTransform(data, dms, tsamp, tstart, info, fref)
end

"""
    FoldedCube(
        data::AbstractArray{T, 3}; freqs, subtimes, ephemeris, dm = 0.0,
        info = ObservationInfo(), fref = NaN, tsamp = NaN
    )

Folded data of size `nbin × nchan × nsubint`. `freqs` gives the reference
frequency (MHz) of each channel or subband: the frequency its data were
dedispersed to, which for a subband is usually not its centre (PRESTO uses its
highest channel). The frequencies may be in any order and need not be uniform.
`subtimes` gives the start of each subintegration in seconds from the start of
the observation. `ephemeris` is the [`FoldEphemeris`](@ref) used to fold.
`fref` is the frequency (MHz) the DM delays were taken relative to (see
[`reffreq`](@ref)), and `tsamp` the sampling time (s) of the folded data: `NaN`
if not recorded.
"""
struct FoldedCube{T, A <: AbstractArray{T, 3}} <: AbstractTimeDomainRadioData{T, 3}
    data::A
    freqs::Vector{Float64}
    subtimes::Vector{Float64}
    eph::FoldEphemeris
    dm::Float64
    info::ObservationInfo
    fref::Float64
    tsamp::Float64
    function FoldedCube(
            data::AbstractArray{T, 3},
            freqs::AbstractVector{<:Real},
            subtimes::AbstractVector{<:Real},
            eph::FoldEphemeris,
            dm::Real,
            info::ObservationInfo,
            fref::Real = NaN,
            tsamp::Real = NaN,
        ) where {T}
        length(freqs) == size(data, 2) || throw(
            DimensionMismatch(
                "length(freqs) = $(length(freqs)) but data has $(size(data, 2)) channels",
            ),
        )
        length(subtimes) == size(data, 3) || throw(
            DimensionMismatch(
                "length(subtimes) = $(length(subtimes)) but data has $(size(data, 3)) " *
                    "subintegrations",
            ),
        )
        _checkfref(fref)
        _checkfoldtsamp(tsamp)
        return new{T, typeof(data)}(
            data,
            collect(Float64, freqs),
            collect(Float64, subtimes),
            eph,
            dm,
            info,
            fref,
            tsamp,
        )
    end
end
function FoldedCube(
        data::AbstractArray{<:Any, 3};
        freqs,
        subtimes,
        ephemeris,
        dm = 0.0,
        info = ObservationInfo(),
        fref = NaN,
        tsamp = NaN,
    )
    return FoldedCube(data, freqs, subtimes, ephemeris, dm, info, fref, tsamp)
end

"""
    PulseProfile(
        data::AbstractVector; ephemeris, dm = 0.0, info = ObservationInfo(),
        fref = NaN, tsamp = NaN
    )

A folded pulse profile with `length(data)` phase bins. `fref` and `tsamp` are
as for [`FoldedCube`](@ref).
"""
struct PulseProfile{T, A <: AbstractVector{T}} <: AbstractTimeDomainRadioData{T, 1}
    data::A
    eph::FoldEphemeris
    dm::Float64
    info::ObservationInfo
    fref::Float64
    tsamp::Float64
    function PulseProfile(
            data::AbstractVector{T},
            eph::FoldEphemeris,
            dm::Real,
            info::ObservationInfo,
            fref::Real = NaN,
            tsamp::Real = NaN,
        ) where {T}
        _checkfref(fref)
        _checkfoldtsamp(tsamp)
        return new{T, typeof(data)}(data, eph, dm, info, fref, tsamp)
    end
end
function PulseProfile(
        data::AbstractVector;
        ephemeris,
        dm = 0.0,
        info = ObservationInfo(),
        fref = NaN,
        tsamp = NaN,
    )
    return PulseProfile(data, ephemeris, dm, info, fref, tsamp)
end
