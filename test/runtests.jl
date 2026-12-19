using Aqua
using TimeDomainRadioData
using Test

@testset "TimeDomainRadioData.jl" begin
    @testset "DynamicSpectrum" begin
        data = reshape(Float32.(1:12), 4, 3)
        ds = DynamicSpectrum(
            data;
            fch1 = 1500,
            foff = -10,
            tsamp = 1.0e-3,
            tstart = 60000.0,
            info = ObservationInfo(source = "B0329+54"),
        )
        @test ds isa AbstractMatrix{Float32}
        @test size(ds) == (4, 3)
        @test ds[2, 3] == data[2, 3]
        @test ds[5] == data[5]
        @test parent(ds) === data
        @test sum(ds) == sum(data)
        ds[1, 1] = 0
        @test data[1, 1] == 0

        @test nchans(ds) == 4
        @test nsamples(ds) == 3
        @test collect(freqs(ds)) == [1500, 1490, 1480, 1470]
        @test fhigh(ds) == 1500
        @test flow(ds) == 1470
        @test fcentre(ds) == 1485
        @test channelwidth(ds) == 10
        @test bandwidth(ds) == 40
        @test collect(times(ds)) ≈ [0, 1.0e-3, 2.0e-3]
        @test sampletime(ds) == 1.0e-3
        @test starttime(ds) == 60000
        @test duration(ds) ≈ 3.0e-3
        @test dm(ds) == 0
        @test source(ds) == "B0329+54"

        @test_throws ArgumentError DynamicSpectrum(
            data; fch1 = 1500, foff = 0, tsamp = 1.0e-3
        )
        @test_throws ArgumentError DynamicSpectrum(
            data; fch1 = 1500, foff = -1, tsamp = 0
        )

        # Time-major storage behind a lazy transpose.
        tm = DynamicSpectrum(
            transpose(rand(UInt8, 3, 4)); fch1 = 1500, foff = -1, tsamp = 1.0e-3
        )
        @test size(tm) == (4, 3)
        @test eltype(tm) == UInt8
    end

    @testset "descending" begin
        data = reshape(1:12, 4, 3) |> collect
        up = DynamicSpectrum(data; fch1 = 1470, foff = 10, tsamp = 1.0e-3)
        @test fhigh(up) == 1500
        @test flow(up) == 1470
        down = descending(up)
        @test down.foff == -10
        @test down.fch1 == 1500
        @test collect(freqs(down)) == reverse(collect(freqs(up)))
        @test down[1, :] == data[4, :]
        @test parent(parent(down)) === data          # a view, not a copy
        @test descending(down) === down
        @test bandwidth(down) == bandwidth(up)
    end

    @testset "TimeSeries and timeseries" begin
        ds = DynamicSpectrum(
            ones(Float32, 4, 5); fch1 = 1500, foff = -1, tsamp = 2.0e-3, dm = 56.7
        )
        ts = timeseries(ds)
        @test ts isa TimeSeries{Float32}
        @test ts == fill(4.0f0, 5)
        @test sampletime(ts) == 2.0e-3
        @test dm(ts) == 56.7
        @test nsamples(ts) == 5
        @test duration(ts) ≈ 1.0e-2
        @test_throws ArgumentError TimeSeries(ones(3); tsamp = -1)
    end

    @testset "DMTransform" begin
        x = rand(Float32, 100, 3)
        dmt = DMTransform(x; dms = [0, 10, 20], tsamp = 1.0e-3)
        @test dms(dmt) == [0.0, 10.0, 20.0]
        @test ndms(dmt) == 3
        @test nsamples(dmt) == 100
        @test dmt[:, 2] == x[:, 2]
        @test_throws DimensionMismatch DMTransform(x; dms = [0, 10], tsamp = 1.0e-3)
    end

    @testset "FoldedCube, PulseProfile" begin
        eph = FoldEphemeris(f0 = 2.0, f1 = -1.0e-15, epoch = 60000)
        @test period(eph) == 0.5
        @test_throws ArgumentError FoldEphemeris(f0 = 0)
        cube = FoldedCube(
            ones(32, 4, 3);
            freqs = [1500, 1490, 1480, 1470],
            subtimes = [0, 10, 20],
            ephemeris = eph,
            dm = 26.8,
        )
        @test nbins(cube) == 32
        @test nchans(cube) == 4
        @test nsubints(cube) == 3
        @test fhigh(cube) == 1500
        @test flow(cube) == 1470
        @test times(cube) == [0, 10, 20]
        @test period(cube) == 0.5
        @test phases(cube)[2] == 1 / 32
        @test_throws DimensionMismatch FoldedCube(
            ones(32, 4, 3); freqs = 1:3, subtimes = 1:3, ephemeris = eph
        )

        p = profile(cube)
        @test p isa PulseProfile{Float64}
        @test p == fill(12.0, 32)
        @test ephemeris(p) === eph
        @test dm(p) == 26.8
        @test nbins(p) == 32
    end

    @testset "withdata" begin
        ds = DynamicSpectrum(
            rand(UInt8, 4, 3); fch1 = 1500, foff = -1, tsamp = 1.0e-3, dm = 5
        )
        f = withdata(ds, Float32.(parent(ds)))
        @test f isa DynamicSpectrum{Float32}
        @test (f.fch1, f.foff, f.tsamp, f.dm) == (ds.fch1, ds.foff, ds.tsamp, ds.dm)
        @test_throws DimensionMismatch withdata(ds, zeros(4, 2))
        ts = TimeSeries(zeros(3); tsamp = 1.0e-3)
        @test withdata(ts, ones(3)) == ones(3)
    end

    @testset "ObservationInfo equality" begin
        @test ObservationInfo() == ObservationInfo()      # NaN ra/dec compare equal
        @test ObservationInfo(source = "A") != ObservationInfo(source = "B")
    end

    @testset "show" begin
        ds = DynamicSpectrum(
            zeros(Float32, 4, 3);
            fch1 = 1500,
            foff = -1,
            tsamp = 1.0e-3,
            info = ObservationInfo(source = "FRB"),
        )
        s = sprint(show, MIME"text/plain"(), ds)
        @test occursin("4×3 DynamicSpectrum{Float32}: FRB, 1500.0 MHz", s)
        for x in (
                timeseries(ds),
                DMTransform(zeros(3, 2); dms = [0, 1], tsamp = 1),
                profile(
                    FoldedCube(
                        zeros(8, 1, 1);
                        freqs = [1],
                        subtimes = [0],
                        ephemeris = FoldEphemeris(1.0),
                    ),
                ),
            )
            @test !isempty(sprint(show, MIME"text/plain"(), x))
        end
    end

    @testset "reffreq" begin
        ds = DynamicSpectrum(ones(4, 3); fch1 = 1500, foff = -1, tsamp = 1.0e-3)
        @test isnan(reffreq(ds))
        dd = DynamicSpectrum(
            ones(4, 3); fch1 = 1470, foff = 1, tsamp = 1.0e-3, dm = 10, fref = 1500
        )
        @test reffreq(dd) == 1500
        @test reffreq(descending(dd)) == 1500
        @test reffreq(timeseries(dd)) == 1500
        @test reffreq(withdata(dd, zeros(4, 3))) == 1500
        ts = TimeSeries(ones(3); tsamp = 1.0e-3, dm = 5, fref = Inf)
        @test reffreq(ts) == Inf
        @test reffreq(withdata(ts, zeros(3))) == Inf
        dmt = DMTransform(ones(3, 2); dms = [0, 1], tsamp = 1.0e-3, fref = 1230)
        @test reffreq(dmt) == 1230
        @test reffreq(
            DMTransform(ones(3, 2), [0, 1], 1.0e-3, 0.0, ObservationInfo())
        ) |> isnan
        @test_throws ArgumentError TimeSeries(ones(3); tsamp = 1.0e-3, fref = -1)
        @test_throws ArgumentError DMTransform(
            ones(3, 2); dms = [0, 1], tsamp = 1.0e-3, fref = 0
        )
        @test occursin("at 1230.0 MHz", summary(dmt))
        @test occursin("at ∞ MHz", summary(ts))
        @test !occursin("MHz,", summary(TimeSeries(ones(3); tsamp = 1)))
    end

    @testset "folded data: reffreq and sampletime" begin
        eph = FoldEphemeris(2.0)
        cube = FoldedCube(
            ones(8, 2, 3);
            freqs = [1500, 1400],
            subtimes = [0, 1, 2],
            ephemeris = eph,
            dm = 20,
            fref = 1500,
            tsamp = 1.0e-3,
        )
        @test (reffreq(cube), sampletime(cube)) == (1500, 1.0e-3)
        p = profile(cube)
        @test (reffreq(p), sampletime(p)) == (1500, 1.0e-3)
        @test (
            reffreq(withdata(cube, zeros(8, 2, 3))),
            sampletime(withdata(p, zeros(8))),
        ) == (1500, 1.0e-3)
        bare = FoldedCube(ones(8, 1, 1); freqs = [1], subtimes = [0], ephemeris = eph)
        @test isnan(reffreq(bare)) && isnan(sampletime(bare))
        @test isnan(sampletime(PulseProfile(ones(4); ephemeris = eph)))
        @test_throws ArgumentError PulseProfile(ones(4); ephemeris = eph, tsamp = 0)
        @test occursin("at 1500.0 MHz", summary(cube))
    end

    @testset "Aqua" begin
        Aqua.test_all(TimeDomainRadioData)
    end
end
