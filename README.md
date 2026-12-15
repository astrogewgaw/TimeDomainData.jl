# TimeDomainData.jl

Shared, dependency-free containers for time-domain radio astronomy data. I/O
packages (SIGPROCFiles.jl, PRESTOFiles.jl, …) read into them and algorithm
packages (DirectDedispersion.jl, EpochFolding.jl, …) accept them.

Every type subtypes `AbstractArray` and forwards to its `data` field. Any
function that takes a plain array also accepts these types, and `parent(x)`
returns the underlying array.

## Types

| Type | Shape | Metadata |
|---|---|---|
| `DynamicSpectrum` | `nchan × nsamp` | `fch1`, `foff`, `tsamp`, `tstart`, `dm`, `info`, `fref` |
| `TimeSeries` | `nsamp` | `tsamp`, `tstart`, `dm`, `info`, `fref` |
| `DMTransform` | `nsamp × ndm` | `dms`, `tsamp`, `tstart`, `info`, `fref` |
| `FoldedCube` | `nbin × nchan × nsubint` | `freqs`, `subtimes`, `eph::FoldEphemeris`, `dm`, `info`, `fref`, `tsamp` |
| `PulseProfile` | `nbin` | `eph::FoldEphemeris`, `dm`, `info`, `fref`, `tsamp` |

`ObservationInfo` holds the header: source, telescope, backend, ra/dec,
barycentric, nbits. Its `extras::Dict{Symbol,Any}` holds format-specific keys
so they survive a round trip.

## Conventions

- Frequencies are in MHz, times in seconds, epochs in MJD, DMs in pc cm⁻³, and
  RA/Dec in degrees.
- Channel `c` of a `DynamicSpectrum` is centred at `fch1 + (c - 1) * foff`.
  Algorithms expect `foff < 0`, i.e. the highest frequency first. Call
  `descending(ds)` to get that order; it is a no-copy view when the band needs
  reversing.
- `fhigh` and `flow` are the centres of the highest and lowest channels.
  `bandwidth` is `nchans * |foff|`.
- Each `DMTransform` column is the time series at one trial DM.
- Dedispersed data record the frequency their times refer to, `reffreq(x)`
  (`fref`, in MHz). A pulse reaching that frequency at time `t` appears at `t`.
  `Inf` means infinite frequency, and `NaN` means not recorded, as for raw data
  at DM 0. Dedispersers differ here, e.g. DirectDedispersion uses the highest
  channel and FastDedispersion the lower band edge.
- Folded data also record the sampling time of the data that were folded,
  `sampletime(x)`, which searches on a cube need (`NaN` if not recorded).

## Interface

```julia
freqs nchans channelwidth bandwidth fhigh flow fcentre
times nsamples sampletime starttime duration
dm dms ndms reffreq
phases nbins nsubints ephemeris period
info source
descending timeseries profile withdata
```

```julia
using TimeDomainData
ds = DynamicSpectrum(rand(Float32, 64, 1024); fch1=1500, foff=-1, tsamp=1e-3)
ts = timeseries(ds)            # sum over channels -> TimeSeries
y  = withdata(ds, float(ds))   # same metadata, new data
```

## Integrating other packages

TimeDomainData depends on nothing. Each other package depends on it and adds
methods for its types next to its existing array-based ones, which stay
unchanged. Packages that also have accessors named `dms`, `ndms` or
`nsamples` add their methods to TimeDomainData's functions, so there is one
function per name.

TimeDomainData is not registered. On Julia 1.11 and later, each package finds
it through `[sources]` in its `Project.toml`. On Julia 1.10 (the LTS),
`[sources]` is ignored, so add it with
`Pkg.develop(path = "path/to/TimeDomainData")` before the package.

Some other packages export the same names: CairoMakie exports `TimeSeries` and
`timeseries`, and Distributions `nsamples`. When using them together, import
the names you need explicitly, e.g.
`using TimeDomainData: TimeSeries, sampletime`.

- **I/O packages** add typed methods to their existing functions, such as
  `loadfil(DynamicSpectrum, f)`, `savefil(f, ds)` and
  `loadpfd(FoldedCube, f)`.
- **Algorithm packages** unpack the metadata, call their array method and wrap
  the result, e.g. in DirectDedispersion:

  ```julia
  function dd(ds::DynamicSpectrum, dm::Real)
      d = descending(ds)
      x = dd(parent(d), fhigh(d), bandwidth(d), sampletime(d), dm)
      TimeSeries(x, sampletime(d), starttime(d), dm, info(d), fhigh(d))
  end
  ```
