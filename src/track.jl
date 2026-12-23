"""
$(SIGNATURES)

Track the samples of one or more bands: downconvert, correlate and step the
tracking loops of every satellite. Returns the updated `TrackState`.

The first argument is one of:

| Argument                                       | Meaning                                                                                    |
|:---------------------------------------------- |:------------------------------------------------------------------------------------------ |
| `AbstractVecOrMat`                             | Bare sample buffer. Single-band TrackState only.                                           |
| [`BandSamples`](@ref)                          | One band's samples with their sample rate. Single-band TrackState.                         |
| [`SamplesByBand`](@ref Tracking.SamplesByBand) | Multi-band: a NamedTuple of one `BandSamples` per band id (see `GNSSSignals.get_band_id`). |

The bare buffer takes `sampling_freq` as the next positional argument and
an `intermediate_frequency` keyword (default `0`). Every form runs the same
loop over its NCO update spans: downconvert and correlate all groups, then step the
tracking loops.

The returned `TrackState` is *structurally* detached from the input: each
group's key set and slot vector are copied, so adding, removing or tracking
satellites on one never affects the other. The copy is shallow, though, and
these are shared with the input (treat it as a stale handle, or `deepcopy` it
first):

  - the per-satellite scratch vectors (`filtered_prompts`, `correlator_bank_outputs`,
    the soft bits, the C/N₀ estimator's buffer), overwritten by the next call on
    either state; a bare `downconvert_and_correlate` likewise appends to the
    input's `correlator_bank_outputs`;
  - each signal's noise estimator, which `track` advances in place: branched
    states divide by one noise reference, and advancing two concurrently races,
    so build one `TrackState` per thread (see `downconvert_and_correlate` for why
    the window is not copied);
  - the `tracking_loop` itself, so results can be read off the instance you
    passed in. One with state of its own (TrackingLoops' `VectorTrackingLoop`) is
    advanced by `track` as by [`track!`](@ref), and two branches would mix their
    integrations in one navigation filter.

For real-time loops, construct the backend once outside the loop and pass it as
`downconvert_and_correlator` (see [`track!`](@ref)).

The coherent-integration length is set per signal with
[`set_preferred_num_code_periods_to_integrate!`](@ref), not passed to `track`.
"""
function track(
    samples_by_band::SamplesByBand,
    track_state::TS;
    kwargs...,
) where {TS<:TrackState}
    # Detach keys and values once (#123), then run in place (#133).
    detached = TrackState(
        track_state;
        groups = _detach_groups_slot_vectors(track_state.groups),
        sample_index_offsets = copy(track_state.sample_index_offsets),
    )
    track!(samples_by_band, detached; kwargs...)::TS
end

# Key a single band's samples by the state's only band (errors if multi-band).
@inline function _as_samples_by_band(band_samples::BandSamples, track_state::TrackState)
    key = get_band_id(_single_band(track_state))
    NamedTuple{(key,)}((band_samples,))
end

# Bare-buffer convenience wrapper. Single-band TrackStates only.
function track(
    samples::AbstractVecOrMat,
    track_state::TrackState,
    sampling_freq;
    intermediate_frequency = zero(sampling_freq),
    kwargs...,
)
    band_samples = BandSamples(samples, sampling_freq; intermediate_frequency)
    track(_as_samples_by_band(band_samples, track_state), track_state; kwargs...)
end

# Single-band convenience.
function track(band_samples::BandSamples, track_state::TrackState; kwargs...)
    track(_as_samples_by_band(band_samples, track_state), track_state; kwargs...)
end

"""
$(SIGNATURES)

In-place version of [`track`](@ref): overwrites the satellite slots of
`track_state` and returns it.

After one warmup call the single-threaded path is allocation-free. The threaded one
(`threaded = true`, the default here) shares a group's satellites among tasks and spawns
one per extra thread, about 336 B each plus ~96 B for the shared item counter, at most
`Threads.nthreads() - 1` tasks per group per correlate pass (one per `nco_update_interval` span, so it scales with the buffer
length), when running on more than one thread with more than one work item in the
group (the noise despreads count, riding the first group); see
[`CPUDownconvertAndCorrelator`](@ref).

For real-time loops, **construct the backend once outside the loop**:

```julia
track_state = TrackState(initial_sats)
dc = CPUDownconvertAndCorrelator(; threaded = true)   # hoist!

while got_chunk(rx)
    chunk = read_chunk!(rx)
    track!(chunk, track_state, sampling_freq; downconvert_and_correlator = dc)
end
```

The per-thread scratch buffers grow on first use; the default regrows them every
call.
"""
function track!(
    samples_by_band::SamplesByBand,
    track_state::TrackState;
    downconvert_and_correlator::AbstractDownconvertAndCorrelator = CPUDownconvertAndCorrelator(;
        threaded = true,
    ),
    nco_update_interval = nothing,
)
    _validate_samples_by_band(track_state, samples_by_band)
    _prepare_for_new_buffer!(track_state)
    nco_update_interval = _resolve_nco_update_interval(nco_update_interval, track_state)
    _validate_nco_update_interval(nco_update_interval, samples_by_band)
    # Per NCO update span, one correlate pass at fixed NCO Doppler, then one estimate that
    # updates every satellite at a common epoch. The pass stops at each satellite's
    # last completed integration boundary (`stop_before_partial`), so the next pass
    # covers boundary to boundary at the updated Doppler: every integration sees
    # one Doppler, and each correction takes effect at its completing boundary.
    # The buffers are fixed for the call, so sample-derived caches (the bit
    # backends' per-band pack) are built on the first pass only.
    nco_update_index = 0
    while _nco_updates_left(nco_update_interval, nco_update_index, samples_by_band)
        downconvert_and_correlate!(
            downconvert_and_correlator,
            samples_by_band,
            track_state;
            nco_update_index,
            nco_update_interval,
            stop_before_partial = true,
            samples_unchanged = nco_update_index > 0,
        )
        step_tracking_loops!(track_state, samples_by_band)
        nco_update_index += 1
    end
    # Drain each satellite's trailing partial into its correlator bank, carried into
    # the next call; a boundary exactly at the buffer end completes here, hence
    # the loop update. Noise is measured here only if no span ran, or every sample
    # would enter the noise window twice.
    downconvert_and_correlate!(
        downconvert_and_correlator,
        samples_by_band,
        track_state;
        samples_unchanged = nco_update_index > 0,
        measure_noise = nco_update_index == 0,
    )
    step_tracking_loops!(track_state, samples_by_band)
    _advance_sample_index_offsets!(track_state.sample_index_offsets, samples_by_band)
    return track_state
end

# The next samples of every band start where these ended.
@inline _advance_sample_index_offsets!(
    sample_index_offsets::Dict{Symbol,Int},
    samples_by_band::SamplesByBand,
) = _advance_sample_index_offsets!(
    sample_index_offsets,
    keys(samples_by_band),
    values(samples_by_band),
)
@inline _advance_sample_index_offsets!(
    sample_index_offsets::Dict{Symbol,Int},
    ::Tuple{},
    ::Tuple{},
) = sample_index_offsets
@inline function _advance_sample_index_offsets!(
    sample_index_offsets::Dict{Symbol,Int},
    bands::Tuple,
    samples_by_band::Tuple,
)
    band = first(bands)
    sample_index_offsets[band] =
        get(sample_index_offsets, band, 0) + get_num_samples(first(samples_by_band))
    _advance_sample_index_offsets!(
        sample_index_offsets,
        Base.tail(bands),
        Base.tail(samples_by_band),
    )
end

# Bare-buffer convenience wrapper. Single-band TrackStates only.
function track!(
    samples::AbstractVecOrMat,
    track_state::TrackState,
    sampling_freq;
    intermediate_frequency = zero(sampling_freq),
    kwargs...,
)
    band_samples = BandSamples(samples, sampling_freq; intermediate_frequency)
    track!(_as_samples_by_band(band_samples, track_state), track_state; kwargs...)
end

# Single-band convenience.
function track!(band_samples::BandSamples, track_state::TrackState; kwargs...)
    track!(_as_samples_by_band(band_samples, track_state), track_state; kwargs...)
end

# True until the previous NCO update span reached the buffer end on every band, independent
# of per-satellite progress. For `nco_update_index == 0`: is any buffer non-empty.
# `map` over the bands' tuple unrolls; a `for` loop over a multi-band NamedTuple boxes
# each `BandSamples`.
@inline function _nco_updates_left(
    nco_update_interval,
    nco_update_index::Int,
    samples_by_band,
)
    any(
        map(values(samples_by_band)) do band_samples
            n = get_num_samples(band_samples)
            last(
                _nco_update_sample_range(
                    nco_update_interval,
                    nco_update_index - 1,
                    band_samples.sampling_frequency,
                    n,
                ),
            ) < n
        end,
    )
end

# `nothing` => the smallest primary-code period of any tracked signal.
@inline _resolve_nco_update_interval(nco_update_interval, ::TrackState) =
    nco_update_interval
@inline function _resolve_nco_update_interval(::Nothing, track_state::TrackState)
    _smallest_code_period(track_state)
end

@inline _min_signal_code_period(::Tuple{}, m) = m
@inline _min_signal_code_period(signals::Tuple, m) =
    _min_signal_code_period(Base.tail(signals), min(m, get_code_period(first(signals))))

@inline _min_group_code_period(::Tuple{}, m) = m
@inline _min_group_code_period(groups::Tuple, m) = _min_group_code_period(
    Base.tail(groups),
    _min_signal_code_period(first(groups).signals, m),
)

function _smallest_code_period(track_state::TrackState)
    groups = Tuple(track_state.groups)
    # Seeded from the first signal, which always exists, for type stability.
    init = get_code_period(first(first(groups).signals))
    _min_group_code_period(groups, init)
end

# An NCO update span must cover a sample on every band, or `track!` would not terminate. A
# plain number gets a clear error rather than a Unitful one.
function _validate_nco_update_interval(nco_update_interval, samples_by_band::SamplesByBand)
    dimension(nco_update_interval) == dimension(1.0s) || throw(
        ArgumentError(
            "nco_update_interval must be a time quantity, e.g. `1u\"ms\"` or `1e-3u\"s\"` " *
            "(with `using Unitful`); got $nco_update_interval.",
        ),
    )
    # Unrolled over the bands, as in `_nco_updates_left`.
    map(values(samples_by_band)) do band_samples
        samples_per_nco_update =
            uconvert(NoUnits, nco_update_interval * band_samples.sampling_frequency)
        samples_per_nco_update >= 1 || throw(
            ArgumentError(
                "nco_update_interval $nco_update_interval is shorter than one sample period " *
                "at sampling frequency $(band_samples.sampling_frequency); pick a longer interval.",
            ),
        )
        nothing
    end
    nothing
end

# The one band of a single-band state, for the bare-buffer `track` entry points.
@inline function _single_band(track_state::TrackState)
    keys_tuple = get_band_ids(track_state)
    if length(keys_tuple) != 1
        throw(
            ArgumentError(
                string(
                    "Bare-buffer `track`/`track!` requires a single-band TrackState, ",
                    "but this TrackState spans bands ",
                    keys_tuple,
                    ". Pass a NamedTuple of `BandSamples` instead, ",
                    "one per band.",
                ),
            ),
        )
    end
    first(track_state.groups).band
end

# `Set(a) == Set(b)` without allocating, for short tuples.
@inline _tuple_sets_equal(a::Tuple, b::Tuple) = all(x -> x in b, a) && all(y -> y in a, b)

# The bands' samples must match the band keys and antenna shapes and have exactly equal
# durations.
@inline function _validate_samples_by_band(
    track_state::TrackState,
    samples_by_band::SamplesByBand,
)
    # One band id per group, by `map`, which unrolls: `get_band_ids`' recursion exceeds
    # inference's limits with several groups and allocates.
    group_bands = map(g -> get_band_id(g.band), Tuple(track_state.groups))
    got_keys = keys(samples_by_band)
    if !_tuple_sets_equal(group_bands, got_keys)
        expected_keys = get_band_ids(track_state)
        throw(
            ArgumentError(
                string(
                    "BandSamples keys do not match the TrackState's band set. ",
                    "Expected: ",
                    expected_keys,
                    ". Got: ",
                    got_keys,
                    ".",
                ),
            ),
        )
    end
    _validate_antenna_shapes(track_state, samples_by_band)
    _validate_equal_durations(samples_by_band)
    return nothing
end

# Vector → 1 antenna; Matrix → cols = num_ants. Tuple recursion, since a `for`
# loop over heterogeneous groups boxes.
@inline function _validate_antenna_shapes(
    track_state::TrackState,
    samples_by_band::SamplesByBand,
)
    _validate_antenna_shapes_walk(Tuple(track_state.groups), samples_by_band)
end

@inline _validate_antenna_shapes_walk(::Tuple{}, ::SamplesByBand) = nothing
@inline function _validate_antenna_shapes_walk(
    groups::Tuple,
    samples_by_band::SamplesByBand,
)
    g = first(groups)
    band_samples = samples_by_band[get_band_id(g.band)]
    _assert_antenna_shape(g, band_samples)
    _validate_antenna_shapes_walk(Base.tail(groups), samples_by_band)
end

@inline function _assert_antenna_shape(
    g::SignalGroup{B,S,Sigs,NumAnts{M}},
    band_samples::BandSamples,
) where {B,S,Sigs,M}
    cols = band_samples.samples isa AbstractMatrix ? size(band_samples.samples, 2) : 1
    cols == M && return nothing
    throw(
        ArgumentError(
            string(
                "Antenna shape mismatch for band `:",
                get_band_id(g.band),
                "`. Group declares NumAnts(",
                M,
                ") but the band's ",
                "`samples` has ",
                cols,
                " column(s).",
            ),
        ),
    )
end

# Cross-multiplied with promoted rates, so mixed-precision sampling rates with
# identical durations compare equal.
@inline function _validate_equal_durations(samples_by_band::SamplesByBand)
    samples_by_band = Tuple(samples_by_band)
    isempty(samples_by_band) && return nothing
    first_band_samples = first(samples_by_band)
    ref_num_samples = get_num_samples(first_band_samples)
    for band_samples in Base.tail(samples_by_band)
        ref_sampling_freq, sampling_freq =
            promote(first_band_samples.sampling_frequency, band_samples.sampling_frequency)
        get_num_samples(band_samples) * ref_sampling_freq ==
        ref_num_samples * sampling_freq && continue
        throw(
            ArgumentError(
                string(
                    "BandSamples durations must be exactly equal across bands. ",
                    "Got ",
                    uconvert(
                        s,
                        get_num_samples(band_samples) / band_samples.sampling_frequency,
                    ),
                    " and ",
                    uconvert(s, ref_num_samples / first_band_samples.sampling_frequency),
                    ". ",
                    "Check `num_samples / sampling_frequency` for each band.",
                ),
            ),
        )
    end
    return nothing
end
