module MultiBandTest

using Test: @test, @testset, @inferred, @test_throws
using GNSSSignals: CBOC
using Random: Xoshiro
using Unitful: Hz, ms
using GNSSSignals:
    GPSL1CA,
    GPSL1C_D,
    GPSL1C_P,
    GPSL5I,
    GalileoE1B,
    GalileoE5aI,
    L1,
    L5,
    gen_code,
    get_band_id,
    get_chip_rate,
    get_chip_rate_to_center_frequency_ratio

using Tracking:
    TrackState,
    CPUDownconvertAndCorrelator,
    BandSamples,
    SignalGroup,
    track,
    track!,
    add_satellite!,
    downconvert_and_correlate!,
    get_band_ids,
    get_carrier_doppler,
    get_code_phase,
    get_last_filtered_prompt,
    OneBitDownconvertAndCorrelator,
    TwoBitDownconvertAndCorrelator,
    _validate_equal_durations
using TrackingLoops: NumAnts, get_num_ants

# Samples for one PRN at a Doppler and starting code phase.
function _make_signal(
    ::Type{S},
    prn,
    carrier_doppler,
    start_code_phase,
    num_samples,
    sampling_frequency,
) where {S}
    s = S()
    code_freq =
        carrier_doppler * get_chip_rate_to_center_frequency_ratio(s) + get_chip_rate(s)
    range = 0:(num_samples-1)
    cis.(2π .* carrier_doppler .* range ./ sampling_frequency) .*
    gen_code(num_samples, s, prn, sampling_frequency, code_freq, start_code_phase)
end

# Quantise a unit-amplitude signal to the 12-bit-ADC `Complex{Int16}` the bit-wise
# backends take.
_to_int16(x) = complex.(round.(Int16, real.(x) .* 600), round.(Int16, imag.(x) .* 600))

@testset "BandSamples takes the intermediate frequency as a keyword" begin
    buf = zeros(ComplexF64, 100)
    low_if = BandSamples(buf, 4e6Hz; intermediate_frequency = 1.5e6Hz)
    @test low_if.samples === buf
    @test low_if.sampling_frequency == 4e6Hz
    @test low_if.intermediate_frequency == 1.5e6Hz

    baseband = BandSamples(buf, 4e6Hz)
    @test baseband.intermediate_frequency == 0.0Hz
    # Positionally, an intermediate frequency would read as a second rate.
    @test_throws MethodError BandSamples(buf, 4e6Hz, 1.5e6Hz)
end

@testset "BandSamples promotes mixed frequency types" begin
    buf = zeros(ComplexF64, 100)
    # An integer IF with a Float64 sampling frequency promotes.
    band_samples = @inferred BandSamples(buf, 4e6Hz; intermediate_frequency = 100Hz)
    @test band_samples.sampling_frequency === 4e6Hz
    @test band_samples.intermediate_frequency === 100.0Hz
end

@testset "track with integer-typed intermediate_frequency" begin
    fs = 4e6Hz
    buf = _make_signal(GPSL1CA, 1, 200Hz, 100.0, 4000, fs)
    ts = TrackState(; signal = GPSL1CA())
    ts = add_satellite!(ts; prn = 1, code_phase = 100.0, carrier_doppler = 180Hz)
    new_ts = track(buf, ts, fs; intermediate_frequency = 0Hz)
    @test new_ts isa TrackState
end

@testset "BandSamples rejects non-dense sample buffers (issue #134)" begin
    # The kernels assume dense columns, so a strided view would silently
    # correlate the wrong data.
    buf = zeros(ComplexF64, 100, 4)
    vec_buf = zeros(ComplexF64, 100)

    @test BandSamples(vec_buf, 4e6Hz) isa BandSamples
    @test BandSamples(buf, 4e6Hz) isa BandSamples
    @test BandSamples(view(vec_buf, 1:50), 4e6Hz) isa BandSamples
    @test BandSamples(view(buf, :, 2), 4e6Hz) isa BandSamples
    @test BandSamples(view(buf, :, 2:3), 4e6Hz) isa BandSamples

    @test_throws ArgumentError BandSamples(view(vec_buf, 1:2:99), 4e6Hz)
    @test_throws ArgumentError BandSamples(view(buf, 1:50, 2:3), 4e6Hz)
    @test_throws ArgumentError BandSamples(transpose(buf), 4e6Hz)
end

@testset "get_band_id for L1 and L5" begin
    @test @inferred(get_band_id(L1())) === :L1
    @test @inferred(get_band_id(L5())) === :L5
end

@testset "Single-BandSamples track/track! shortcut on single-band TrackState" begin
    fs = 4e6Hz
    num_samples = 4000
    prn = 1
    carrier_doppler = 200Hz
    start_code_phase = 100.0
    buf = _make_signal(GPSL1CA, prn, carrier_doppler, start_code_phase, num_samples, fs)
    band_samples = BandSamples(buf, fs)

    ts_imm = TrackState(; signal = GPSL1CA())
    ts_imm = add_satellite!(
        ts_imm;
        prn,
        code_phase = start_code_phase,
        carrier_doppler = carrier_doppler - 20Hz,
    )
    new_ts = track(band_samples, ts_imm)
    @test abs(get_carrier_doppler(new_ts, :default, prn) - carrier_doppler) < 50Hz

    ts_inp = TrackState(; signal = GPSL1CA())
    ts_inp = add_satellite!(
        ts_inp;
        prn,
        code_phase = start_code_phase,
        carrier_doppler = carrier_doppler - 20Hz,
    )
    track!(band_samples, ts_inp)
    @test abs(get_carrier_doppler(ts_inp, :default, prn) - carrier_doppler) < 50Hz
end

@testset "Bare-buffer track! rejects multi-band TrackState" begin
    ts = TrackState(; signals = (gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
    # No single band to key a bare buffer to.
    @test_throws ArgumentError track!(zeros(ComplexF64, 4000), ts, 4e6Hz)
end

@testset "get_band_ids for single-band TrackState" begin
    ts = TrackState(; signal = GPSL1CA())
    @test get_band_ids(ts) == (:L1,)
end

@testset "get_band_ids for multi-band TrackState" begin
    ts = TrackState(; signals = (legacy_gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
    @test get_band_ids(ts) == (:L1, :L5)
end

@testset "Two groups sharing a band yield one band key" begin
    ts = TrackState(; signals = (legacy_gps = (GPSL1CA(),), another_l1 = (GPSL1CA(),)))
    @test get_band_ids(ts) == (:L1,)
end

@testset "Single-band track! still accepts bare buffer" begin
    sampling_frequency = 4e6Hz
    num_samples = 4000
    prn = 1
    # Integer-typed Hz, next to Float64-typed ones.
    carrier_doppler = 200Hz
    start_code_phase = 100.0

    track_state = TrackState(; signal = GPSL1CA())
    track_state = add_satellite!(
        track_state;
        prn,
        code_phase = start_code_phase,
        carrier_doppler = carrier_doppler - 20Hz,
    )

    samples = _make_signal(
        GPSL1CA,
        prn,
        carrier_doppler,
        start_code_phase,
        num_samples,
        sampling_frequency,
    )

    track!(samples, track_state, sampling_frequency)
    @test abs(get_carrier_doppler(track_state, :default, prn) - carrier_doppler) < 50Hz
end

@testset "Multi-band track! with two synthetic bands" begin
    fs_l1 = 4e6Hz
    fs_l5 = 25e6Hz
    n_l1 = 4000   # 4 MHz × 1 ms
    n_l5 = 25000  # 25 MHz × 1 ms

    prn_l1 = 1
    prn_l5 = 1
    # Integer- and Float64-typed Hz, both end to end.
    cd_l1 = 200Hz
    cd_l5 = -150.0Hz
    cp_l1 = 100.0
    cp_l5 = 250.0

    signal_l1 = _make_signal(GPSL1CA, prn_l1, cd_l1, cp_l1, n_l1, fs_l1)
    signal_l5 = _make_signal(GPSL5I, prn_l5, cd_l5, cp_l5, n_l5, fs_l5)

    track_state =
        TrackState(; signals = (legacy_gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
    track_state = add_satellite!(
        track_state;
        prn = prn_l1,
        group_key = :legacy_gps_l1,
        code_phase = cp_l1,
        carrier_doppler = cd_l1 - 20Hz,
    )
    track_state = add_satellite!(
        track_state;
        prn = prn_l5,
        group_key = :gps_l5,
        code_phase = cp_l5,
        carrier_doppler = cd_l5 - 20.0Hz,
    )

    samples_by_band =
        (L1 = BandSamples(signal_l1, fs_l1), L5 = BandSamples(signal_l5, fs_l5))

    track!(samples_by_band, track_state)

    cd_l1_tracked = get_carrier_doppler(track_state, :legacy_gps_l1, prn_l1)
    cd_l5_tracked = get_carrier_doppler(track_state, :gps_l5, prn_l5)
    @test abs(cd_l1_tracked - cd_l1) < 50Hz
    @test abs(cd_l5_tracked - cd_l5) < 50.0Hz
end

@testset "BandSamples keys mismatch errors" begin
    ts = TrackState(; signal = GPSL1CA())
    m = BandSamples(zeros(ComplexF64, 4000), 4e6Hz)
    @test_throws ArgumentError track!((L5 = m,), ts)
end

@testset "Mismatched durations error (no tolerance)" begin
    ts = TrackState(; signals = (legacy_gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
    ts = add_satellite!(ts; prn = 1, group_key = :legacy_gps_l1, carrier_doppler = 0Hz)
    ts = add_satellite!(ts; prn = 1, group_key = :gps_l5, carrier_doppler = 0Hz)

    # One L5 sample too many.
    m_l1 = BandSamples(zeros(ComplexF64, 4000), 4e6Hz)
    m_l5 = BandSamples(zeros(ComplexF64, 25001), 25e6Hz)
    @test_throws ArgumentError track!((L1 = m_l1, L5 = m_l5), ts)
end

@testset "Equal durations across mixed Float32/Float64 sampling rates" begin
    # Equal durations pass with a Float32 rate, though `4000 / 4e6Hz` and
    # `25000 / 25f6Hz` are not `==`.
    m_l1 = BandSamples(zeros(ComplexF64, 4000), 4e6Hz)
    m_l5 = BandSamples(zeros(ComplexF64, 25000), 25.0f6Hz)
    @test _validate_equal_durations((L1 = m_l1, L5 = m_l5)) === nothing

    # A real mismatch still throws, in seconds rather than Hz^-1.
    m_bad = BandSamples(zeros(ComplexF64, 25001), 25.0f6Hz)
    err = try
        _validate_equal_durations((L1 = m_l1, L5 = m_bad))
        nothing
    catch e
        e
    end
    @test err isa ArgumentError
    @test !occursin("Hz^-1", err.msg)
end

# The bit-wise backends pack each band's sample planes once per new set of samples
# and reuse them across the band's groups and NCO update spans. Each band must keep
# its own planes; a second multi-satellite group on a band reuses the first one's
# pack; a single-satellite group (direct pack) must not disturb them; and new samples
# in the same buffer must be packed again. So every group matches tracking it on its
# own, call after call, with each call fed the next chunk into the same buffers.
@testset "Multi-band track! with $(nameof(B)) matches per-group tracking" for B in (
    OneBitDownconvertAndCorrelator,
    TwoBitDownconvertAndCorrelator,
)
    fs = (L1 = 10e6Hz, L5 = 25e6Hz)
    chunk = (L1 = 40000, L5 = 100000)   # 4 ms per call: several NCO update spans
    num_calls = 2
    cd = (L1 = 200Hz, L5 = -150Hz)
    cp = 100.0
    # Two multi-satellite groups on L1 (the second reuses the first's pack), then a
    # single-satellite group (the direct pack) ahead of L5's multi-satellite group.
    # Order matters: a single-satellite group last would, with one plane buffer
    # shared by all bands, empty it and mask a stale pack behind the direct pack.
    groups = (
        (key = :gps_l1, signal = GPSL1CA, prns = (1, 5, 12), band = :L1),
        (key = :gal_e1b, signal = GalileoE1B, prns = (11, 19), band = :L1),
        (key = :gal_e5a, signal = GalileoE5aI, prns = (11,), band = :L5),
        (key = :gps_l5, signal = GPSL5I, prns = (1, 5, 12), band = :L5),
    )
    # Continuous signals over all calls, cut into one chunk per call.
    signals = map((:L1, :L5)) do band
        n = num_calls * chunk[band]
        _to_int16(
            sum(
                _make_signal(grp.signal, prn, cd[band], cp, n, fs[band]) for
                grp in groups if grp.band == band for prn in grp.prns
            ),
        )
    end
    signals = NamedTuple{(:L1, :L5)}(signals)
    # One buffer per band, refilled every call as a receiver does: same memory,
    # new content.
    buffers = map(band -> similar(signals[band], chunk[band]), (L1 = :L1, L5 = :L5))
    samples_by_band = map((L1 = :L1, L5 = :L5)) do band
        BandSamples(buffers[band], fs[band])
    end

    function add_sats(ts, grp)
        for prn in grp.prns
            ts = add_satellite!(
                ts;
                prn,
                group_key = grp.key,
                code_phase = cp,
                carrier_doppler = cd[grp.band] - 20Hz,
            )
        end
        ts
    end
    multi = TrackState(;
        signals = NamedTuple{map(grp -> grp.key, groups)}(
            map(grp -> (grp.signal(),), groups),
        ),
    )
    for grp in groups
        multi = add_sats(multi, grp)
    end
    alone = map(groups) do grp
        add_sats(TrackState(; signals = NamedTuple{(grp.key,)}(((grp.signal(),),))), grp)
    end

    # One span length for all, as each state would otherwise pick its own shortest
    # code period (Galileo E1B alone: 4 ms).
    nco_update_interval = 1ms
    dc = B(; threaded = true)
    for call = 1:num_calls
        for band in (:L1, :L5)
            copyto!(
                buffers[band],
                view(signals[band], (call-1)*chunk[band] .+ (1:chunk[band])),
            )
        end
        track!(samples_by_band, multi; downconvert_and_correlator = dc, nco_update_interval)
        # A fresh backend per reference call: it packs from scratch, so the
        # references stay right even if invalidating the packs on new samples broke.
        for (grp, ts) in zip(groups, alone)
            track!(
                NamedTuple{(grp.band,)}((samples_by_band[grp.band],)),
                ts;
                downconvert_and_correlator = B(; threaded = true),
                nco_update_interval,
            )
        end
        for (grp, ts) in zip(groups, alone), prn in grp.prns
            @test get_last_filtered_prompt(multi, grp.key, prn) ==
                  get_last_filtered_prompt(ts, grp.key, prn)
            @test get_carrier_doppler(multi, grp.key, prn) ==
                  get_carrier_doppler(ts, grp.key, prn)
            @test get_code_phase(multi, grp.key, prn) == get_code_phase(ts, grp.key, prn)
        end
    end
end

# Gated to Julia ≥ 1.11: 1.10 leaves 3–8 kB per multi-band call on every backend.
#
# Inside a function: `@allocated` at module scope counts the boxing of globals.
function measure_track!(samples_by_band, track_state, dc)
    for _ = 1:8
        track!(samples_by_band, track_state; downconvert_and_correlator = dc)
    end
    @allocated track!(samples_by_band, track_state; downconvert_and_correlator = dc)
end

if VERSION >= v"1.11"
    @testset "Multi-band track! with $(nameof(B)) is allocation-free in steady state" for B in
                                                                                          (
        CPUDownconvertAndCorrelator,
        OneBitDownconvertAndCorrelator,
        TwoBitDownconvertAndCorrelator,
    )
        # A runtime loop over a multi-band `SamplesByBand` boxes each `BandSamples`;
        # single-band states never showed it. Two satellites per band, so the bit-wise
        # backends take their per-band sample-plane pack. Serial, as the threaded loop
        # allocates its tasks.
        fs_l1, fs_l5 = 4e6Hz, 25e6Hz
        prns = (1, 5)
        samples_by_band = (
            L1 = BandSamples(
                _to_int16(
                    sum(
                        _make_signal(GPSL1CA, prn, 200Hz, 100.0, 4000, fs_l1) for
                        prn in prns
                    ),
                ),
                fs_l1,
            ),
            L5 = BandSamples(
                _to_int16(
                    sum(
                        _make_signal(GPSL5I, prn, -150Hz, 250.0, 25000, fs_l5) for
                        prn in prns
                    ),
                ),
                fs_l5,
            ),
        )
        ts = TrackState(; signals = (gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
        for prn in prns
            ts = add_satellite!(
                ts;
                prn,
                group_key = :gps_l1,
                code_phase = 100.0,
                carrier_doppler = 180Hz,
            )
            ts = add_satellite!(
                ts;
                prn,
                group_key = :gps_l5,
                code_phase = 250.0,
                carrier_doppler = -170Hz,
            )
        end
        dc = B(; threaded = false)
        @test measure_track!(samples_by_band, ts, dc) == 0
    end
end

# Four signals on two bands, three satellites each.
function _four_group_state()
    signals = (
        gps_l1ca = (GPSL1CA(),),
        gps_l1c = (GPSL1C_D(),),
        gps_l5 = (GPSL5I(),),
        galileo_e5a = (GalileoE5aI(),),
    )
    ts = TrackState(; signals)
    for group_key in keys(signals), prn = 1:3
        ts = add_satellite!(
            ts;
            prn,
            group_key,
            code_phase = 100.0prn,
            carrier_doppler = 300.0Hz,
        )
    end
    ts
end

_noise_samples(rng, n) = Complex{Int16}.(rand(rng, -900:900, n), rand(rng, -900:900, n))

if VERSION >= v"1.11"
    @testset "track! over four groups with $(nameof(B)) is allocation-free in steady state" for B in
                                                                                                (
        CPUDownconvertAndCorrelator,
        OneBitDownconvertAndCorrelator,
        TwoBitDownconvertAndCorrelator,
    )
        # A recursion over the groups exceeds inference's limits from three groups on.
        rng = Xoshiro(1)
        samples_by_band = (
            L1 = BandSamples(_noise_samples(rng, 25_000), 25e6Hz),
            L5 = BandSamples(_noise_samples(rng, 25_000), 25e6Hz),
        )
        @test measure_track!(samples_by_band, _four_group_state(), B(; threaded = false)) ==
              0
    end
end

# The bare buffer and `BandSamples` forms look up the state's one band.
function measure_single_band_track!(samples, track_state, dc)
    sampling_frequency = 25e6Hz
    track_buffer!() =
        track!(samples, track_state, sampling_frequency; downconvert_and_correlator = dc)
    track_band_samples!() = track!(
        BandSamples(samples, sampling_frequency),
        track_state;
        downconvert_and_correlator = dc,
    )
    track_buffer!(), track_band_samples!()
    @allocated(track_buffer!()), @allocated(track_band_samples!())
end

if VERSION >= v"1.11"
    @testset "single-band track! over four groups is allocation-free in steady state" begin
        signals = (
            gps_l1ca = (GPSL1CA(),),
            gps_l1c = (GPSL1C_D(),),
            gps_l1c_p = (GPSL1C_P(),),
            gps_l1ca_and_l1c = (GPSL1CA(), GPSL1C_D()),
        )
        ts = TrackState(; signals)
        for group_key in keys(signals)
            ts = add_satellite!(ts; prn = 1, group_key, carrier_doppler = 300.0Hz)
        end
        samples = _noise_samples(Xoshiro(1), 25_000)
        @test measure_single_band_track!(samples, ts, CPUDownconvertAndCorrelator()) ==
              (0, 0)
    end
end

# On more than one thread the threaded backend runs all groups' items in one loop.
@testset "threaded $(nameof(B)) over four groups matches serial bit for bit" for B in (
    CPUDownconvertAndCorrelator,
    OneBitDownconvertAndCorrelator,
    TwoBitDownconvertAndCorrelator,
)
    rng = Xoshiro(1)
    serial, threaded = _four_group_state(), _four_group_state()
    dc_serial, dc_threaded = B(; threaded = false), B(; threaded = true)
    for _ = 1:10
        samples_by_band = (
            L1 = BandSamples(_noise_samples(rng, 25_000), 25e6Hz),
            L5 = BandSamples(_noise_samples(rng, 25_000), 25e6Hz),
        )
        track!(samples_by_band, serial; downconvert_and_correlator = dc_serial)
        track!(samples_by_band, threaded; downconvert_and_correlator = dc_threaded)
    end
    for group_key in keys(serial.groups), prn = 1:3
        for get in (get_last_filtered_prompt, get_carrier_doppler, get_code_phase)
            @test get(threaded, group_key, prn) == get(serial, group_key, prn)
        end
    end

    # Samples for one band only: its groups advance, a group with satellites on the
    # other band throws.
    only_l1 = (; L1 = BandSamples(_noise_samples(rng, 25_000), 25e6Hz))
    for dc in (dc_serial, dc_threaded)
        @test_throws ArgumentError downconvert_and_correlate!(
            dc,
            only_l1,
            _four_group_state(),
        )
        ts = TrackState(; signals = (gps_l1 = (GPSL1CA(),), gps_l5 = (GPSL5I(),)))
        for prn = 1:2
            ts = add_satellite!(ts; prn, group_key = :gps_l1, carrier_doppler = 300.0Hz)
        end
        @test downconvert_and_correlate!(dc, only_l1, ts) === ts
    end
end

@testset "Antenna shape mismatch errors" begin
    ts = TrackState(; signal = GPSL1CA(), num_ants = NumAnts(2))
    ts = add_satellite!(ts; prn = 1, carrier_doppler = 0Hz)
    m = BandSamples(zeros(ComplexF64, 4000), 4e6Hz)
    @test_throws ArgumentError track!((L1 = m,), ts)
end

@testset "Per-band antenna counts via SignalGroup entries" begin
    ts = TrackState(;
        signals = (
            legacy_gps_l1 = SignalGroup((GPSL1CA(),); num_ants = NumAnts(2)),
            gps_l5 = SignalGroup((GPSL5I(),); num_ants = NumAnts(1)),
        ),
    )
    ts = add_satellite!(ts; prn = 1, group_key = :legacy_gps_l1, carrier_doppler = 0Hz)
    ts = add_satellite!(ts; prn = 1, group_key = :gps_l5, carrier_doppler = 0Hz)

    @test get_num_ants(ts, :legacy_gps_l1, 1) == 2
    @test get_num_ants(ts, :gps_l5, 1) == 1
end

@testset "Same band, mismatched NumAnts is rejected" begin
    # Two groups on L1 with different antenna counts.
    @test_throws ArgumentError TrackState(;
        signals = (
            gps = SignalGroup((GPSL1CA(),); num_ants = NumAnts(2)),
            galileo = SignalGroup((GalileoE1B(CBOC),); num_ants = NumAnts(1)),
        ),
    )
end

@testset "Two groups on the same band with matching NumAnts is fine" begin
    ts = TrackState(;
        signals = (
            gps = SignalGroup((GPSL1CA(),); num_ants = NumAnts(2)),
            galileo = SignalGroup((GalileoE1B(CBOC),); num_ants = NumAnts(2)),
        ),
    )
    @test get_band_ids(ts) == (:L1,)
end

end # module
