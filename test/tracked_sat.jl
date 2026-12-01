module TrackedSatTest

using Test: @test, @testset, @inferred
using GNSSSignals: CBOC, TMBOC
using TrackingLoopFilters: ThirdOrderAssistedBilinearLF
using Unitful: Unitful, Hz, ms, upreferred
using Dictionaries: dictionary
using GNSSSignals:
    GNSSSignals,
    AbstractGNSSSignal,
    GPSL1CA,
    GPSL1C_D,
    GPSL1C_P,
    get_chip_rate_to_center_frequency_ratio,
    get_code_length,
    get_chip_rate
using Acquisition: Acquisition, AcquisitionResults
import Tracking
using Tracking:
    TrackedSat,
    get_prn,
    get_code_phase,
    get_code_doppler,
    get_carrier_phase,
    get_accumulated_carrier_phase,
    get_carrier_doppler,
    get_num_integrated_samples,
    get_next_sample_index,
    get_correlator_bank,
    get_last_correlator_bank,
    get_last_filtered_prompt,
    get_last_num_code_periods,
    get_last_coherent_integration_time,
    get_bit_polarity,
    get_num_code_periods_into_bit,
    TrackState,
    get_signal,
    get_signals,
    get_tracked_sat,
    get_bit_synchronizer,
    to_dictionary
import TrackingLoops
using TrackingLoops: is_bit_or_secondary_code_synced

# `_make_acq`, an Acquisition-version shim.
include("acquisition_test_helpers.jl")

@testset "Satellite state" begin
    gpsl1 = GPSL1CA()
    tracked_sat = @inferred TrackedSat(gpsl1, 1, 10.0, 500.0Hz)
    @test get_prn(tracked_sat) == 1
    @test get_code_phase(tracked_sat) == 10.0
    @test get_code_doppler(tracked_sat) ==
          500.0Hz * get_chip_rate_to_center_frequency_ratio(gpsl1)
    @test get_carrier_phase(tracked_sat) == 0.0
    @test get_carrier_doppler(tracked_sat) == 500.0Hz
    @test get_num_integrated_samples(tracked_sat) == 0
    @test get_next_sample_index(tracked_sat) == 1
    @test get_correlator_bank(tracked_sat).correlator_outputs == zeros(3)
    @test get_last_correlator_bank(tracked_sat).correlator_outputs == zeros(3)
    @test is_bit_or_secondary_code_synced(tracked_sat) == false
    @test length(get_bit_synchronizer(tracked_sat)) == 0

    acq = _make_acq(gpsl1, 5, 524.6, 100.0Hz)
    tracked_sat = @inferred TrackedSat(acq)
    @test get_prn(tracked_sat) == 5
    @test get_code_phase(tracked_sat) == 524.6
    @test get_code_doppler(tracked_sat) ==
          100.0Hz * get_chip_rate_to_center_frequency_ratio(gpsl1)
    @test get_carrier_phase(tracked_sat) == 0.0
    @test get_carrier_doppler(tracked_sat) == 100.0Hz
    @test get_num_integrated_samples(tracked_sat) == 0.0
    @test get_correlator_bank(tracked_sat).correlator_outputs == zeros(3)
    @test get_last_correlator_bank(tracked_sat).correlator_outputs == zeros(3)
    @test get_last_filtered_prompt(tracked_sat) == complex(0.0, 0.0)
    @test is_bit_or_secondary_code_synced(tracked_sat) == false
    @test length(get_bit_synchronizer(tracked_sat)) == 0
end

@testset "TrackedSat signal/dict helpers" begin
    gpsl1 = GPSL1CA()
    sat = TrackedSat(gpsl1, 11, 10.5, 100.0Hz)

    sigs = @inferred get_signals(sat)
    @test length(sigs) == 1
    @test get_signal(sigs[1]) isa GPSL1CA

    d = dictionary([11 => sat])
    @test to_dictionary(d) === d

    @test get_tracked_sat(d).prn == 11

    # The wrap is 1023 chips until sync, then 1023 chips × 20 code periods per bit.
    @test @inferred(Tracking.current_code_phase_period(sat.signals)) == 1023

    tsig = only(sat.signals)
    synced_sig = Tracking.TrackedSignal(
        tsig;
        post_correlation_state = TrackingLoops.PostCorrelationState(
            tsig.post_correlation_state;
            bit_synchronizer = TrackingLoops.BitSynchronizer(
                tsig.post_correlation_state.bit_synchronizer;
                bit_or_secondary_code_synced = true,
                bit_polarity = 1,
            ),
        ),
    )
    synced_signals = (synced_sig,)
    @test @inferred(Tracking.current_code_phase_period(synced_signals)) == 20460

    # The recursion's base case, the lcm identity; a TrackedSat never has an
    # empty signal tuple.
    @test Tracking.current_code_phase_period(()) == 1

    @testset "_post_sync_code_phase_period per signal" begin
        import GNSSSignals: GalileoE1B, GPSL5I, GPSL1C_D, GPSL1C_P
        @test Tracking._post_sync_code_phase_period(Tracking.TrackedSignal(GPSL1CA())) ==
              1023 * 20
        @test Tracking._post_sync_code_phase_period(
            Tracking.TrackedSignal(GalileoE1B(CBOC)),
        ) == 4092 * 1   # 1 code period per symbol
        @test Tracking._post_sync_code_phase_period(Tracking.TrackedSignal(GalileoE1B())) ==
              4092 * 1
        @test Tracking._post_sync_code_phase_period(Tracking.TrackedSignal(GPSL5I())) ==
              10230 * 10
        @test Tracking._post_sync_code_phase_period(Tracking.TrackedSignal(GPSL1C_D())) ==
              10230 * 1
        @test Tracking._post_sync_code_phase_period(
            Tracking.TrackedSignal(GPSL1C_P(TMBOC)),
        ) == 10230 * 1800
    end
end

# A pilot with arbitrary code lengths: real signal pairings have wraps that
# divide each other, so lcm and max agree on them (#129).
struct FakeWrapSignal <: AbstractGNSSSignal{Matrix{Int16}}
    code_length::Int
    secondary_code_length::Int
end
GNSSSignals.get_code_length(s::FakeWrapSignal) = s.code_length
GNSSSignals.get_secondary_code_length(s::FakeWrapSignal) = s.secondary_code_length
GNSSSignals.get_bit_rate(::Type{FakeWrapSignal}) = 0Hz

@testset "shared code wrap is a common multiple, not a max (issue #129)" begin
    # Each signal re-derives its phase as `mod(code_phase, wrap)`, correct only
    # if the shared period is a multiple of every signal's.
    base = Tracking.TrackedSignal(GPSL1CA())
    synced_buffer(::TrackingLoops.BitSynchronizer{B}) where {B} =
        TrackingLoops.BitSynchronizer{B}(
            zero(B),
            0,
            true,
            0,
            Int8(+1),
            complex(0.0, 0.0),
            0,
            Float32[],
            TrackingLoops.SyncHypothesisAccumulators(),
        )
    # `base`'s post-correlation state on a fake signal, its other fields kept.
    function fake_tracked_signal(code_length, secondary_length, found)
        state = base.post_correlation_state
        bit_synchronizer =
            found ? synced_buffer(state.bit_synchronizer) : state.bit_synchronizer
        state = TrackingLoops.PostCorrelationState(state; bit_synchronizer)
        fake_state = TrackingLoops.PostCorrelationState(
            FakeWrapSignal(code_length, secondary_length),
            (getfield(state, f) for f in Base.tail(fieldnames(typeof(state))))...,
        )
        Tracking.TrackedSignal(
            base.num_integrated_samples,
            base.correlator_bank,
            base.last_correlator_bank,
            fake_state,
            base.filtered_prompts,
            base.correlator_bank_outputs,
            base.preferred_num_code_periods_to_integrate,
        )
    end

    # Wraps 4 and 6: 12, where max would give 6, no multiple of 4.
    s4 = fake_tracked_signal(4, 5, false)
    s6 = fake_tracked_signal(6, 1, false)
    @test @inferred(Tracking.current_code_phase_period((s4, s6))) == 12

    # Synced, the 4-chip signal wraps at 4 × 5 = 20.
    s4_synced = fake_tracked_signal(4, 5, true)
    @test @inferred(Tracking.current_code_phase_period((s4_synced, s6))) == 60
end

@testset "Public multi-signal TrackedSat constructor" begin
    # #133.
    sigs = (GPSL1C_P(TMBOC), GPSL1C_D(), GPSL1CA())
    sat = @inferred TrackedSat(sigs, 11, 1234.5, 500.0Hz)
    @test get_prn(sat) == 11
    @test get_code_phase(sat) == 1234.5
    @test get_carrier_doppler(sat) == 500.0Hz
    # Code Doppler from the driver, `signals[1]`.
    @test get_code_doppler(sat) ==
          500.0Hz * get_chip_rate_to_center_frequency_ratio(GPSL1C_P(TMBOC))
    @test get_next_sample_index(sat) == 1
    sigs_on_sat = get_signals(sat)
    @test length(sigs_on_sat) == 3
    @test get_signal(sigs_on_sat[1]) isa GPSL1C_P
    @test get_signal(sigs_on_sat[2]) isa GPSL1C_D
    @test get_signal(sigs_on_sat[3]) isa GPSL1CA
    @test sat.loop_state isa TrackingLoops.ScalarLoopState

    sat_tuple = @inferred TrackedSat((GPSL1CA(),), 1, 10.0, 500.0Hz)
    sat_scalar = @inferred TrackedSat(GPSL1CA(), 1, 10.0, 500.0Hz)
    @test typeof(sat_tuple) === typeof(sat_scalar)

    # The auto-bandwidth tracking loop sizes the loop from the driver, GPS L1C-P.
    tracking_loop = TrackingLoops.ScalarTrackingLoop(ThirdOrderAssistedBilinearLF)
    sat_kw = TrackedSat(
        sigs,
        7,
        0.25,
        -250.0Hz;
        carrier_phase = 0.5,
        code_doppler = -0.3Hz,
        tracking_loop,
    )
    # Stored and reported in cycles, as given.
    @test sat_kw.carrier_phase == 0.5
    @test get_carrier_phase(sat_kw) == 0.5
    @test get_code_doppler(sat_kw) == -0.3Hz
    @test sat_kw.loop_state.bandwidths.wide_carrier ==
          TrackingLoops.default_wide_carrier_loop_bandwidth(GPSL1C_P(TMBOC))
end

@testset "Last integration time" begin
    # Post-integration SNR is C/N₀ · T, so judging the last integration needs its
    # own integration time.
    gpsl1 = GPSL1CA()
    code_period = get_code_length(gpsl1) / get_chip_rate(gpsl1)
    @test upreferred(code_period) ≈ 1ms

    fs = 4e6Hz
    tsig = Tracking.TrackedSignal(gpsl1)
    # Nothing completed yet: one code period, and no integration time.
    @test get_last_num_code_periods(tsig) == 1
    @test isnan(get_last_coherent_integration_time(tsig))

    # `tsig` as if its latest integration spanned `num_code_periods` code periods.
    with_last_integration(num_code_periods) = Tracking.TrackedSignal(
        tsig;
        post_correlation_state = TrackingLoops.PostCorrelationState(
            tsig.post_correlation_state;
            sampling_frequency = fs,
            last_num_code_periods = num_code_periods,
            last_num_integrated_samples = num_code_periods * 4000,
        ),
    )
    for num_code_periods in (1, 2, 20)
        t = with_last_integration(num_code_periods)
        @test get_last_num_code_periods(t) == num_code_periods
        @test get_last_coherent_integration_time(t) ≈ num_code_periods * code_period
    end

    twenty = with_last_integration(20)
    @test upreferred(get_last_coherent_integration_time(twenty)) ≈ 20ms

    # Not `get_num_integrated_samples`, which counts the integration in progress.
    @test get_num_integrated_samples(twenty) == 0

    sat = TrackedSat(gpsl1, 1, 10.0, 500.0Hz)
    @test get_last_num_code_periods(sat) == 1
    @test isnan(get_last_coherent_integration_time(sat))
    @test get_last_num_code_periods(sat, 1) == 1
    @test isnan(get_last_coherent_integration_time(sat, 1))

    track_state = TrackState([sat])
    @test get_last_num_code_periods(track_state, 1) == 1
    @test isnan(get_last_coherent_integration_time(track_state, 1))
end

@testset "The bit synchronizer's readers read 0 before sync" begin
    gpsl1 = GPSL1CA()
    sat = TrackedSat(gpsl1, 1, 10.0, 500.0Hz)
    track_state = TrackState([sat])
    for reader in (get_bit_polarity, get_num_code_periods_into_bit)
        @test reader(only(get_signals(sat))) == 0
        @test reader(sat) == 0
        @test reader(sat, 1) == 0
        @test reader(track_state, 1) == 0
        @test reader(track_state, :default, 1, 1) == 0
    end
end

@testset "The accumulated carrier phase carries whole cycles into its count" begin
    sat = TrackedSat(GPSL1CA(), 1, 0.0, 1000.0Hz)
    @test get_accumulated_carrier_phase(sat) == 0.0
    # Far into a long track the stored fraction keeps full precision; the sum below is
    # exact only because 10^12 + 0.25 is representable.
    sat = TrackedSat(
        sat;
        accumulated_carrier_cycles = 10^12,
        accumulated_carrier_phase_fraction = 0.25,
    )
    @test Tracking._accumulate_carrier_phase(sat, 0.5) == (10^12, 0.75)
    @test Tracking._accumulate_carrier_phase(sat, 2.875) == (10^12 + 3, 0.125)
    # A receding satellite counts down.
    @test Tracking._accumulate_carrier_phase(sat, -0.5) == (10^12 - 1, 0.75)
    @test get_accumulated_carrier_phase(sat) == 10^12 + 0.25
end

end
