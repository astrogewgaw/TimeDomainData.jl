<div align="center">
<h1><code>TimeDomainRadioData.jl</code></h1>
<h4><i>Containers for time-domain radio astronomy data, in Julia.</i></h4>
<br/>

![License][license]
![GitHub Stars][stars]
[![Gitmoji Badge][gitmoji_badge]][gitmoji]
[![CI][ci_badge]][ci]
[![Coverage][coverage_badge]][coverage]
[![Code Style: Blue][blue_badge]][blue]
[![Code Style: Runic][runic_badge]][runic]

<br/>
</div>

<div align="justify">

This package provides shared, dependency-free containers for time-domain radio astronomy data: dynamic spectra, time series, DM transforms, folded cubes and pulse profiles. I/O packages ([**`SIGPROCFiles.jl`**][sigprocfiles], [**`PRESTOFiles.jl`**][prestofiles], …) read into them, and algorithm packages ([**`DirectDedispersion.jl`**][directdedispersion], [**`EpochFolding.jl`**][epochfolding], …) accept them, so data and its metadata pass from one package to the next.

Every type subtypes `AbstractArray` and forwards to its `data` field. Any function that takes a plain array also accepts these types, and `parent(x)` returns the underlying array.

Install it by typing and running:

```bash
] add TimeDomainRadioData
```

in the Julia REPL.

## Types

| Type              | Shape                    | Metadata                                                                 |
|:----------------- |:------------------------ |:------------------------------------------------------------------------ |
| `DynamicSpectrum` | `nchan × nsamp`          | `fch1`, `foff`, `tsamp`, `tstart`, `dm`, `info`, `fref`                  |
| `TimeSeries`      | `nsamp`                  | `tsamp`, `tstart`, `dm`, `info`, `fref`                                  |
| `DMTransform`     | `nsamp × ndm`            | `dms`, `tsamp`, `tstart`, `info`, `fref`                                 |
| `FoldedCube`      | `nbin × nchan × nsubint` | `freqs`, `subtimes`, `eph::FoldEphemeris`, `dm`, `info`, `fref`, `tsamp` |
| `PulseProfile`    | `nbin`                   | `eph::FoldEphemeris`, `dm`, `info`, `fref`, `tsamp`                      |

`ObservationInfo` holds the header: source, telescope, backend, ra/dec, barycentric, nbits. Its `extras::Dict{Symbol,Any}` holds format-specific keys so they survive a round trip.

## Conventions

- Frequencies are in MHz, times in seconds, epochs in MJD, DMs in pc cm⁻³, and RA/Dec in degrees.
- Channel `c` of a `DynamicSpectrum` is centred at `fch1 + (c - 1) * foff`. Algorithms expect `foff < 0`, i.e. the highest frequency first. Call `descending(ds)` to get that order; it is a no-copy view when the band needs reversing.
- `fhigh` and `flow` are the centres of the highest and lowest channels. `bandwidth` is `nchans * |foff|`.
- Each `DMTransform` column is the time series at one trial DM.
- Dedispersed data record the frequency their times refer to, `reffreq(x)` (`fref`, in MHz). A pulse reaching that frequency at time `t` appears at `t`. `Inf` means infinite frequency, and `NaN` means not recorded, as for raw data at DM 0. Dedispersers differ here, e.g. DirectDedispersion uses the highest channel and FastDedispersion the lower band edge.
- Folded data also record the sampling time of the data that were folded, `sampletime(x)`, which searches on a cube need (`NaN` if not recorded).

## Usage

```julia
using TimeDomainRadioData

ds = DynamicSpectrum(rand(Float32, 64, 1024); fch1=1500, foff=-1, tsamp=1e-3)
ts = timeseries(ds)            # sum over channels -> TimeSeries
y  = withdata(ds, float(ds))   # same metadata, new data
```

The accessors are the same for every type that has the quantity:

```julia
freqs nchans channelwidth bandwidth fhigh flow fcentre
times nsamples sampletime starttime duration
dm dms ndms reffreq
phases nbins nsubints ephemeris period
info source
descending timeseries profile withdata
```

Some other packages export the same names: CairoMakie exports `TimeSeries` and `timeseries`, and Distributions `nsamples`. When using them together, import the names you need explicitly, e.g. `using TimeDomainRadioData: TimeSeries, sampletime`.

## Integrating other packages

TimeDomainRadioData depends on nothing. Each other package depends on it and adds methods for its types next to its existing array-based ones, which stay unchanged. Packages that also have accessors named `dms`, `ndms` or `nsamples` add their methods to TimeDomainRadioData's functions, so there is one function per name.

- **I/O packages** add typed methods to their existing functions, such as `loadfil(DynamicSpectrum, f)`, `savefil(f, ds)` and `loadpfd(FoldedCube, f)`.
- **Algorithm packages** unpack the metadata, call their array method and wrap the result, e.g. in DirectDedispersion:

  ```julia
  function dd(ds::DynamicSpectrum, dm::Real)
      d = descending(ds)
      x = dd(parent(d), fhigh(d), bandwidth(d), sampletime(d), dm)
      TimeSeries(x, sampletime(d), starttime(d), dm, info(d), fhigh(d))
  end
  ```

</div>

[gitmoji]: https://gitmoji.dev
[sigprocfiles]: https://github.com/astrogewgaw/SIGPROCFiles.jl
[prestofiles]: https://github.com/astrogewgaw/PRESTOFiles.jl
[directdedispersion]: https://github.com/astrogewgaw/DirectDedispersion.jl
[epochfolding]: https://github.com/astrogewgaw/EpochFolding.jl
[gitmoji_badge]: https://img.shields.io/badge/gitmoji-%20😜%20😍-FFDD67.svg?style=for-the-badge
[stars]: https://img.shields.io/github/stars/astrogewgaw/TimeDomainRadioData.jl?style=for-the-badge
[license]: https://img.shields.io/github/license/astrogewgaw/TimeDomainRadioData.jl?style=for-the-badge
[ci]: https://github.com/astrogewgaw/TimeDomainRadioData.jl/actions/workflows/CI.yml
[ci_badge]: https://img.shields.io/github/actions/workflow/status/astrogewgaw/TimeDomainRadioData.jl/CI.yml?branch=main&label=CI&style=for-the-badge
[coverage]: https://codecov.io/gh/astrogewgaw/TimeDomainRadioData.jl
[coverage_badge]: https://img.shields.io/codecov/c/github/astrogewgaw/TimeDomainRadioData.jl?style=for-the-badge
[blue]: https://github.com/JuliaDiff/BlueStyle
[blue_badge]: https://img.shields.io/badge/code%20style-blue-4495d1.svg?style=for-the-badge
[runic]: https://github.com/fredrikekre/Runic.jl
[runic_badge]: https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black?style=for-the-badge
