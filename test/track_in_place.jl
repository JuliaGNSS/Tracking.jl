module TrackInPlaceTest

using Test: @test, @test_throws, @testset
using GNSSSignals: CBOC
using Random: MersenneTwister
using Unitful: Hz
using GNSSSignals:
    GPSL1CA,
    GPSL5I,
    GalileoE1C,
    gen_code,
    get_chip_rate_to_center_frequency_ratio,
    get_chip_rate

using Tracking:
    TrackedSat,
    TrackState,
    BandSamples,
    track,
    track!,
    _prepare_for_new_buffer!,
    downconvert_and_correlate!,
    step_tracking_loops!,
    get_code_phase,
    get_carrier_phase,
    get_code_doppler,
    get_carrier_doppler,
    get_last_filtered_prompt,
    get_filtered_prompts,
    get_tracked_sat,
    CPUDownconvertAndCorrelator,
    TwoBitDownconvertAndCorrelator
using TrackingLoops:
    NoiseReferencedCN0Estimator,
    NWPRCN0Estimator,
    append_noise_observation!,
    calc_noise_observation_from_samples

# 1 ms of GPS L1 C/A PRN 1 with a known carrier Doppler and code phase.
function gen_samples(sampling_frequency)
    gpsl1 = GPSL1CA()
    carrier_doppler = 200.0Hz
    start_code_phase = 100.0
    code_frequency =
        carrier_doppler * get_chip_rate_to_center_frequency_ratio(gpsl1) +
        get_chip_rate(gpsl1)
    range = 0:3999
    start_carrier_phase = π / 2
    samples_template =
        cis.(2π .* carrier_doppler .* range ./ sampling_frequency .+ start_carrier_phase) .*
        gen_code(4000, gpsl1, 1, sampling_frequency, code_frequency, start_code_phase)
    ComplexF32.(samples_template), gpsl1, carrier_doppler, start_code_phase
end

@testset "track! produces same result as track (threaded = $threaded)" for threaded in
                                                                           (false, true)
    sampling_frequency = 4e6Hz
    samples, gpsl1, carrier_doppler, start_code_phase = gen_samples(sampling_frequency)

    sat_immutable = TrackedSat(gpsl1, 1, start_code_phase, carrier_doppler - 20Hz)
    sat_mutable = TrackedSat(gpsl1, 1, start_code_phase, carrier_doppler - 20Hz)

    ts_immutable = TrackState([sat_immutable])
    ts_mutable = TrackState([sat_mutable])

    dc = CPUDownconvertAndCorrelator(; threaded)

    ts_immutable =
        track(samples, ts_immutable, sampling_frequency; downconvert_and_correlator = dc)
    track!(samples, ts_mutable, sampling_frequency; downconvert_and_correlator = dc)

    @test get_code_phase(ts_immutable) == get_code_phase(ts_mutable)
    @test get_carrier_phase(ts_immutable) == get_carrier_phase(ts_mutable)
    @test get_code_doppler(ts_immutable) == get_code_doppler(ts_mutable)
    @test get_carrier_doppler(ts_immutable) == get_carrier_doppler(ts_mutable)
    @test get_last_filtered_prompt(ts_immutable) == get_last_filtered_prompt(ts_mutable)
    @test get_filtered_prompts(get_tracked_sat(ts_immutable)) ==
          get_filtered_prompts(get_tracked_sat(ts_mutable))
end

@testset "track! returns same TrackState identity" begin
    sampling_frequency = 4e6Hz
    samples, gpsl1, carrier_doppler, start_code_phase = gen_samples(sampling_frequency)
    track_state =
        TrackState([TrackedSat(gpsl1, 1, start_code_phase, carrier_doppler - 20Hz)])
    returned = track!(samples, track_state, sampling_frequency)
    @test returned === track_state
end

# Per-stage allocation measurement, inside functions: `@allocated` at module
# scope counts the boxing of untyped globals. The warmup calls page in Bumper's
# slab buffer and settle the capacity of `filtered_prompts`.

function measure_reset!(track_state)
    for _ = 1:8
        _prepare_for_new_buffer!(track_state)
    end
    @allocated _prepare_for_new_buffer!(track_state)
end

function measure_dc!(dc, samples, track_state, sampling_frequency)
    samples_by_band = (L1 = BandSamples(samples, sampling_frequency),)
    for _ = 1:8
        downconvert_and_correlate!(dc, samples_by_band, track_state)
    end
    # The smallest of several calls: a thread's scratch grows when a spawned task first
    # runs there, which can still happen after the warm-up.
    minimum(1:10) do _
        @allocated downconvert_and_correlate!(dc, samples_by_band, track_state)
    end
end

function measure_est!(track_state, sampling_frequency)
    # Only `sampling_frequency` is read.
    samples_by_band = (L1 = BandSamples(ComplexF64[], sampling_frequency),)
    for _ = 1:8
        step_tracking_loops!(track_state, samples_by_band)
    end
    @allocated step_tracking_loops!(track_state, samples_by_band)
end

@testset "track! per-stage is allocation-free in steady state (threaded = $threaded)" for threaded in
                                                                                          (
    false,
    true,
)
    sampling_frequency = 4e6Hz
    samples, gpsl1, carrier_doppler, start_code_phase = gen_samples(sampling_frequency)

    # An estimator that reads no noise density: the default's per-signal despread
    # has its own test below, gated to Julia >= 1.11.
    track_state = TrackState([
        TrackedSat(
            gpsl1,
            1,
            start_code_phase,
            carrier_doppler - 20Hz;
            cn0_estimator = NWPRCN0Estimator(gpsl1),
        ),
    ],)
    dc = CPUDownconvertAndCorrelator(; threaded)

    # Warm up: compile, and settle the bit synchronizer and `filtered_prompts`.
    for _ = 1:8
        track!(samples, track_state, sampling_frequency; downconvert_and_correlator = dc)
    end

    @test measure_reset!(track_state) == 0
    # The threaded backend spawns tasks when there is more than one work item (not here:
    # one satellite, no noise despread), capped loosely enough to still catch
    # per-satellite allocations.
    @test measure_est!(track_state, sampling_frequency) == 0
    if !threaded
        @test measure_dc!(dc, samples, track_state, sampling_frequency) == 0
    else
        @test measure_dc!(dc, samples, track_state, sampling_frequency) <= 1024
    end
end

# The same with a per-signal noise reference: the walk over `noise_estimators`
# in the correlate step and the per-signal densities in the estimate step. On
# Julia 1.10 the despread leaves a few hundred bytes per sub-integration that
# 1.11 elides.
@static if VERSION >= v"1.11"
    @testset "a noise-referenced signal adds no allocation (threaded = $threaded)" for threaded in
                                                                                       (
        false,
        true,
    )
        sampling_frequency = 4e6Hz
        samples, gpsl1, carrier_doppler, start_code_phase = gen_samples(sampling_frequency)
        track_state = TrackState([
            TrackedSat(
                gpsl1,
                1,
                start_code_phase,
                carrier_doppler - 20Hz;
                cn0_estimator = NoiseReferencedCN0Estimator(),
            ),
        ],)
        dc = CPUDownconvertAndCorrelator(; threaded)
        @test keys(track_state.noise_estimators) == (:GPSL1CA,)
        observation = calc_noise_observation_from_samples(4000.0, 4000, sampling_frequency)
        for _ = 1:8
            append_noise_observation!(track_state, observation, :GPSL1CA)
            track!(
                samples,
                track_state,
                sampling_frequency;
                downconvert_and_correlator = dc,
            )
        end

        @test measure_est!(track_state, sampling_frequency) == 0
        if !threaded
            @test measure_dc!(dc, samples, track_state, sampling_frequency) == 0
        else
            # Two items, the satellite and the noise despread: the loop spawns a task.
            @test measure_dc!(dc, samples, track_state, sampling_frequency) <= 2048
        end
    end
end

# Each `track!` call spawns its own tasks, so calls that run at the same time, and calls
# after one that threw, track as the serial backend does.
@testset "threaded track! calls do not disturb each other" begin
    sampling_frequency = 4e6Hz
    samples, gpsl1, carrier_doppler, start_code_phase = gen_samples(sampling_frequency)
    make_state() = TrackState([
        TrackedSat(gpsl1, prn, start_code_phase, carrier_doppler - 20Hz) for prn = 1:6
    ],)
    function run_track(threaded)
        state = make_state()
        dc = CPUDownconvertAndCorrelator(; threaded)
        for _ = 1:50
            track!(samples, state, sampling_frequency; downconvert_and_correlator = dc)
        end
        map(1:6) do prn
            sat = get_tracked_sat(state, prn)
            get_code_phase(sat), get_carrier_doppler(sat), get_last_filtered_prompt(sat)
        end
    end
    expected = run_track(false)
    @test run_track(true) == expected
    tasks = [Threads.@spawn(run_track(true)) for _ = 1:6]
    @test all(==(expected), fetch.(tasks))

    # The bit-wise backends reject float samples.
    @test_throws ArgumentError track!(
        samples,
        make_state(),
        sampling_frequency;
        downconvert_and_correlator = TwoBitDownconvertAndCorrelator(;
            magnitude_threshold = 2,
            threaded = true,
        ),
    )
    @test run_track(true) == expected
end

# Pre-sync allocation guard (#198). The per-stage test above measures its
# loop update with no integrations to process, so never TrackingLoops' pre-sync bit-edge
# search. Noise never locks, so the search runs on every code period, and a warm call
# must allocate nothing at any length: a per-code-period leak grows with the chunk.
#
# The soft bit-edge detector scores nothing below `2 * code_periods_per_bit` (40 code periods),
# so 2 and 20 code periods cannot see a leak in the Student-t threshold. Its
# incomplete-beta inverse once allocated ~600 B per code period, at `dof` around 11 and
# from ~42 up. The measured second call sweeps `dof ≈ n/20 … n/10`, so 200 code periods
# covers `dof ≈ 9…19` and 900 code periods `dof ≈ 44…89`.
#
# Gated to Julia ≥ 1.11: 1.10 leaves ~770 B per code period in the pre-sync soft-bit
# path.
if VERSION >= v"1.11"
    @testset "track! is allocation-free during acquisition (pre-sync bit search)" begin
        sampling_frequency = 5e6Hz
        samples_per_code_period = 5000               # 1 ms GPS L1CA code period @ 5 MHz
        function measure_track_alloc(num_code_periods)
            gpsl1 = GPSL1CA()
            track_state = TrackState([TrackedSat(gpsl1, 1, 10.5, 1000.0Hz)])
            dc = CPUDownconvertAndCorrelator()
            samples = rand(
                MersenneTwister(num_code_periods),
                ComplexF32,
                samples_per_code_period * num_code_periods,
            )
            call() = track!(
                samples,
                track_state,
                sampling_frequency;
                downconvert_and_correlator = dc,
            )
            call()                             # warmup
            @allocated call()
        end
        @test measure_track_alloc(2) == 0
        @test measure_track_alloc(20) == 0
        # Past `2 * code_periods_per_bit`: the threshold is scored.
        @test measure_track_alloc(200) == 0
        @test measure_track_alloc(900) == 0
    end

    # The same for the secondary-code detector (GPS L5I, NH10), which shares the
    # threshold but has its own per-rotation accumulators. Both lengths score
    # every code period and sweep the same `dof` stretches as above.
    @testset "track! is allocation-free during acquisition (pre-sync secondary-code search)" begin
        sampling_frequency = 25e6Hz
        samples_per_code_period = 25000              # 1 ms GPS L5I code period @ 25 MHz
        function measure_track_alloc_l5i(num_code_periods)
            gpsl5i = GPSL5I()
            track_state = TrackState([TrackedSat(gpsl5i, 1, 10.5, 1000.0Hz)])
            dc = CPUDownconvertAndCorrelator()
            samples = rand(
                MersenneTwister(num_code_periods),
                ComplexF32,
                samples_per_code_period * num_code_periods,
            )
            call() = track!(
                samples,
                track_state,
                sampling_frequency;
                downconvert_and_correlator = dc,
            )
            call()                             # warmup
            @allocated call()
        end
        @test measure_track_alloc_l5i(200) == 0
        @test measure_track_alloc_l5i(900) == 0
    end

    # And for a pilot whose secondary code starts with a negative chip (Galileo
    # E1C, CS25): its pre-sync prompts are multiplied by that chip before the
    # loop update. Both lengths are past `2 × 25` code periods.
    @testset "track! is allocation-free during acquisition (pre-sync pilot)" begin
        sampling_frequency = 16.368e6Hz
        samples_per_code_period = 65472              # 4 ms Galileo E1C code period
        function measure_track_alloc_e1c(num_code_periods)
            e1c = GalileoE1C(CBOC)
            track_state = TrackState([TrackedSat(e1c, 1, 10.5, 1000.0Hz)])
            dc = CPUDownconvertAndCorrelator()
            samples = rand(
                MersenneTwister(num_code_periods),
                ComplexF32,
                samples_per_code_period * num_code_periods,
            )
            call() = track!(
                samples,
                track_state,
                sampling_frequency;
                downconvert_and_correlator = dc,
            )
            call()                             # warmup
            @allocated call()
        end
        @test measure_track_alloc_e1c(60) == 0
        @test measure_track_alloc_e1c(120) == 0
    end
end

end
