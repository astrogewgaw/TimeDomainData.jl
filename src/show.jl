# `summary` is the header line of the text/plain display of any AbstractArray,
# so overriding it is enough to show the metadata above the elements.

_dims(x) = join(size(x), "×")
_name(x) = "$(nameof(typeof(x))){$(eltype(x))}"
_src(x) = isempty(source(x)) ? "" : "$(source(x)), "
_g(x) = string(round(x; sigdigits = 6))
_fref(io, x) = isnan(x.fref) || print(io, ", at ", isinf(x.fref) ? "∞" : _g(x.fref), " MHz")

function Base.summary(io::IO, ds::DynamicSpectrum)
    print(
        io,
        _dims(ds),
        " ",
        _name(ds),
        ": ",
        _src(ds),
        _g(ds.fch1),
        " MHz (foff ",
        _g(ds.foff),
        " MHz), tsamp ",
        _g(ds.tsamp),
        " s, ",
        _g(duration(ds)),
        " s",
    )
    ds.dm == 0 || print(io, ", DM ", _g(ds.dm))
    return _fref(io, ds)
end

function Base.summary(io::IO, ts::TimeSeries)
    print(
        io,
        _dims(ts),
        " ",
        _name(ts),
        ": ",
        _src(ts),
        "tsamp ",
        _g(ts.tsamp),
        " s, ",
        _g(duration(ts)),
        " s, DM ",
        _g(ts.dm),
    )
    return _fref(io, ts)
end

function Base.summary(io::IO, x::DMTransform)
    print(io, _dims(x), " ", _name(x), ": ", _src(x), "tsamp ", _g(x.tsamp), " s, ")
    if isempty(x.dms)
        print(io, "no DMs")
    else
        print(io, "DM ", _g(first(x.dms)), "–", _g(last(x.dms)), " (", ndms(x), " trials)")
    end
    return _fref(io, x)
end

function Base.summary(io::IO, c::FoldedCube)
    print(
        io, _dims(c), " ", _name(c), ": ", _src(c), "P ", _g(period(c)), " s, DM ", _g(c.dm)
    )
    return _fref(io, c)
end

function Base.summary(io::IO, p::PulseProfile)
    print(
        io, _dims(p), " ", _name(p), ": ", _src(p), "P ", _g(period(p)), " s, DM ", _g(p.dm)
    )
    return _fref(io, p)
end
