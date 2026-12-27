module SignalCoverageTest

# Every concrete GNSSSignals signal must have the complete per-signal API, pass
# through `track` and have a row in `docs/src/signals.md`, or be listed in
# `UNSUPPORTED` with a reason. The list comes from the type tree, so a new
# GNSSSignals signal fails here rather than in user code.

using Test: @test, @testset, @inferred, @test_throws
using Unitful: Hz, upreferred
using InteractiveUtils: subtypes
using GNSSSignals
using GNSSSignals:
    AbstractGNSSSignal,
    BPSK,
    gen_code,
    get_code_periods_per_bit,
    get_chip_rate,
    get_code_length,
    get_bit_rate,
    get_modulation,
    get_signal_name
import Tracking
using Tracking:
    TrackState,
    TrackedSat,
    TrackedSignal,
    get_code_phase,
    get_num_bits,
    get_preferred_num_code_periods_to_integrate,
    get_tracked_sat,
    track
import TrackingLoops
using TrackingLoops:
    NumAnts,
    default_narrow_carrier_loop_bandwidth,
    calc_effective_carrier_loop_bandwidth,
    default_code_loop_bandwidth,
    default_num_code_periods_to_integrate,
    get_default_correlator_bank,
    max_num_code_periods_to_integrate

# Signals deliberately not supported, by type name, with the reason. Empty
# since #236.
const UNSUPPORTED = Dict{Symbol,String}()

# Signals excluded from the end-to-end `track` pass only (their per-signal API is
# still checked), because one code period is too many samples for a unit test.
const NO_END_TO_END =
    Dict(:GPSL2CL => "1.5 s primary code period — one code period is millions of samples")

# The concrete signal types GNSSSignals defines; the module filter drops the
# fake signals other test files define.
function _signal_types()
    function leaves(T)
        subs = subtypes(T)
        isempty(subs) ? [T] : reduce(vcat, leaves.(subs))
    end
    types = filter(T -> Base.typename(T).module === GNSSSignals, leaves(AbstractGNSSSignal))
    sort(types; by = T -> string(nameof(T)))
end

# 5 samples per chip, at least 25 MHz for BOC signals: a whole number of samples
# per code period, so whole periods return to the seeded code phase.
function _sampling_frequency(signal)
    fs = 5 * get_chip_rate(signal)
    get_modulation(signal) isa BPSK ? fs : max(fs, 25.0e6Hz)
end

_is_unsupported(T) = haskey(UNSUPPORTED, Symbol(string(nameof(T))))
_skips_end_to_end(T) = haskey(NO_END_TO_END, Symbol(string(nameof(T))))

const SUPPORTED =
    [Base.typename(T).wrapper() for T in _signal_types() if !_is_unsupported(T)]
const END_TO_END = [
    Base.typename(T).wrapper() for
    T in _signal_types() if !_is_unsupported(T) && !_skips_end_to_end(T)
]

@testset "Every GNSSSignals signal type is accounted for" begin
    known = Set(Symbol(string(nameof(T))) for T in _signal_types())
    for T in _signal_types()
        supported =
            hasmethod(get_default_correlator_bank, Tuple{Base.typename(T).wrapper,NumAnts})
        @test _is_unsupported(T) || supported
        # A supported signal must leave `UNSUPPORTED`, which exempts it.
        @test !(_is_unsupported(T) && supported)
    end
    # No stale entries.
    for name in keys(UNSUPPORTED)
        @test name in known
    end
    for name in keys(NO_END_TO_END)
        @test name in known
    end
end

# The correlator, the sync-search buffer and the detectors are checked per
# signal in TrackingLoops (`test/signals.jl` there).
@testset "Per-signal API — $(get_signal_name(signal))" for signal in SUPPORTED
    # The default must divide the ceiling, or it is clamped to one (#128).
    default_code_periods = @inferred default_num_code_periods_to_integrate(signal)
    max_code_periods = @inferred max_num_code_periods_to_integrate(signal)
    @test 1 <= default_code_periods <= max_code_periods
    @test max_code_periods % default_code_periods == 0
    @test get_preferred_num_code_periods_to_integrate(TrackedSignal(signal)) ==
          default_code_periods

    # Sane at the default integration (E5a-QP: 31 code periods): carrier below
    # 100 Hz and inside its cap, updates below 2 kHz.
    integration_time =
        upreferred(get_code_length(signal) * default_code_periods / get_chip_rate(signal))
    carrier_bandwidth = @inferred calc_effective_carrier_loop_bandwidth(
        default_narrow_carrier_loop_bandwidth(signal),
        integration_time,
    )
    code_bandwidth = @inferred default_code_loop_bandwidth(signal)
    @test 0.0Hz < carrier_bandwidth < 100.0Hz
    @test carrier_bandwidth * integration_time <=
          TrackingLoops.MAX_CARRIER_LOOP_BANDWIDTH_TIME_PRODUCT + 1e-12
    @test 0.0Hz < code_bandwidth < 100.0Hz
    @test get_chip_rate(signal) / (get_code_length(signal) * default_code_periods) <
          2000.0Hz
end

# A smoke test of the whole chain over four default integrations (so E5a-QP
# completes a 31-code-period cycle), stopping before sync wherever there is something to
# sync on; sync is tested per signal in TrackingLoops' `test/signals.jl`.
@testset "Runs a clean signal through track — $(get_signal_name(signal))" for signal in
                                                                              END_TO_END
    # Defined everywhere, the first B2b-I PRN, and a BeiDou MEO/IGSO satellite
    # (B1I/B3I carry the NH20 overlay).
    prn = 6
    start_code_phase = 100
    sampling_frequency = _sampling_frequency(signal)
    code_length = get_code_length(signal)
    code_frequency = get_chip_rate(signal)

    # Zero Doppler, so the code phase returns to the seed.
    samples_per_period = code_length * sampling_frequency / code_frequency
    @test isinteger(upreferred(samples_per_period))
    num_samples =
        4 *
        default_num_code_periods_to_integrate(signal) *
        round(Int, upreferred(samples_per_period))

    code = gen_code(
        num_samples,
        signal,
        prn,
        sampling_frequency,
        code_frequency,
        start_code_phase,
    )
    # Unit peak: CBOC/TMBOC replicas have integer amplitudes (±13/±25).
    samples = ComplexF32.(code ./ maximum(abs, code))

    track_state = TrackState([TrackedSat(signal, prn, start_code_phase, 0.0Hz)])
    track_state = track(samples, track_state, sampling_frequency)
    tracked_sat = get_tracked_sat(track_state, prn)

    # A secondary-code lock may snap by whole primary periods.
    @test mod(get_code_phase(tracked_sat), code_length) ≈ start_code_phase atol = 0.1

    # A dataless signal broadcasts no bits and produces none.
    if iszero(get_bit_rate(signal))
        @test get_code_periods_per_bit(signal) == 0
        @test get_num_bits(tracked_sat) == 0
    else
        # A bit must be a whole number of code periods.
        code_periods_per_bit = get_code_periods_per_bit(signal)
        @test code_periods_per_bit >= 1
        @test upreferred(
            code_periods_per_bit * code_length / code_frequency * get_bit_rate(signal),
        ) ≈ 1
    end
end

@testset "BeiDou B2b-I precompile workload" begin
    signal = BeiDouB2bI()
    @test any(s -> s isa BeiDouB2bI, Tracking._PRECOMPILE_SIGNALS)
    samples_f32, samples_i16, fs = Tracking._precompile_samples(signal)
    # PRN 1 gives an all-zero code, even before correlation (#234).
    @test all(!iszero, samples_f32)
    @test all(!iszero, samples_i16)
    backend = Tracking.Int16DownconvertAndCorrelator(; max_sample_amplitude = 2^12)
    @test Tracking._precompile_track(signal, samples_f32, samples_i16, fs, backend) ===
          nothing
end

# Every signal has a row and no row is stale, and the integration-policy cell
# matches the traits; the prose cells are left to review.
@testset "docs/src/signals.md capability matrix is complete and current" begin
    path = joinpath(@__DIR__, "..", "docs", "src", "signals.md")
    @test isfile(path)
    rows = Dict{Symbol,Tuple{Int,Int}}()
    for line in eachline(path)
        m = match(r"^\|\s*`(\w+)`\s*\|.*\|\s*(\d+)\s*\(max\s*(\d+)\)\s*\|", line)
        isnothing(m) && continue
        rows[Symbol(m[1])] = (parse(Int, m[2]), parse(Int, m[3]))
    end
    documented = Set(keys(rows))
    known = Set(Symbol(string(nameof(T))) for T in _signal_types())
    @test setdiff(known, documented) == Set{Symbol}()
    @test setdiff(documented, known) == Set{Symbol}()
    for signal in SUPPORTED
        name = Symbol(string(nameof(typeof(signal))))
        haskey(rows, name) || continue
        documented_default, documented_max = rows[name]
        @test documented_default == default_num_code_periods_to_integrate(signal)
        @test documented_max == max_num_code_periods_to_integrate(signal)
    end
end

end
