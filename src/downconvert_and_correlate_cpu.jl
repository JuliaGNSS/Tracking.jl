# Scratch byte buffers, one per role: `code_replica` for a sat's first signal,
# `extra_code_replicas` (grown lazily) for signals 2..N, and `tile_re` / `tile_im`
# for the `AbstractVector`-offsets fused kernel and the multi-signal tile-share
# kernel. The single-threaded backend holds one, the threaded one one per thread.
# The buffers are only resized in place, so the struct can be immutable.
struct ScratchBuffers
    code_replica::Vector{UInt8}
    extra_code_replicas::Vector{Vector{UInt8}}
    tile_re::Vector{UInt8}
    tile_im::Vector{UInt8}
end

ScratchBuffers() = ScratchBuffers(UInt8[], Vector{UInt8}[], UInt8[], UInt8[])

# Isbits typed view over a `Vector{UInt8}` slot, free to build. Implements just
# enough of `AbstractArray` for the kernels: linear indexing, `size`, and
# `pointer` (for SIMD `vstore`).
struct ScratchView{T} <: DenseVector{T}
    ptr::Ptr{T}
    len::Int
end
@inline Base.size(v::ScratchView) = (v.len,)
@inline Base.IndexStyle(::Type{<:ScratchView}) = IndexLinear()
Base.@propagate_inbounds function Base.getindex(v::ScratchView, i::Int)
    @boundscheck checkbounds(v, i)
    unsafe_load(v.ptr, i)
end
Base.@propagate_inbounds function Base.setindex!(v::ScratchView, x, i::Int)
    @boundscheck checkbounds(v, i)
    unsafe_store!(v.ptr, x, i)
    v
end
Base.unsafe_convert(::Type{Ptr{T}}, v::ScratchView{T}) where {T} = v.ptr
Base.pointer(v::ScratchView) = v.ptr
Base.elsize(::Type{ScratchView{T}}) where {T} = sizeof(T)

"""
$(SIGNATURES)

CPU-based implementation of downconversion and correlation, single-threaded or, with
`threaded = true`, multi-threaded over the satellites (PRNs) of each group. Its scratch
buffers grow lazily on first use and are reused thereafter, so a hoisted instance is
allocation-free per `track!` call in steady state.

For real-time loops, construct the backend **once outside** the `track!` loop and
pass it via the `downconvert_and_correlator` keyword; the default rebuilds the
buffers on every call.

The threaded variant holds one set of scratch buffers per thread, indexed by
`Threads.threadid()`. It shares all groups' satellites among up to `Threads.nthreads()`
tasks: the calling task is one, and each other task is spawned on the default
threadpool (`Threads.@spawn`); they claim satellites from a shared counter, so the caller
never waits for a thread to wake. With one thread or one work item it runs inline and
allocates nothing. Otherwise each launch (one per `downconvert_and_correlate!` call, so
one per code period inside `track!`) allocates ~336 B per spawned task and ~96 B for the
counter, bounded by the thread count and independent of the input buffer size.
Measuring a noise density adds work items (the noise despreads ride the loop as extra
items behind one pointer, see `_park_noise_items!`), so a single-satellite state then
spawns a task too; in exchange the despread usually costs a fraction of its ~1.75 µs
serial time.

Julia's scheduler rather than a spinning worker pool such as Polyester's `@batch`, so
that `track!` inside an application with its own tasks and allocations (a receiver)
neither stalls the GC nor holds threads between calls (#278).
"""
struct CPUDownconvertAndCorrelator{B<:Union{ScratchBuffers,Vector{ScratchBuffers}}} <:
       AbstractDownconvertAndCorrelator
    buffers::B
end

CPUDownconvertAndCorrelator(; threaded::Bool = false) =
    CPUDownconvertAndCorrelator(_scratch_sets(ScratchBuffers, threaded))

# A backend's scratch: one set, or one per thread for a threaded backend.
_scratch_sets(make, threaded::Bool) =
    threaded ? [make() for _ = 1:Threads.maxthreadid()] : make()

# This thread's scratch set. Bounds-checked: threads adopted after construction
# (`jl_adopt_thread`) can exceed the `Threads.maxthreadid()` it was sized for, and must
# fail loudly.
@inline _this_thread(scratch_sets::Vector) = scratch_sets[Threads.threadid()]
@inline _this_thread(scratch) = scratch

# This thread's scratch set of a backend that keeps its sets in `buffers`, as every
# backend here does.
@inline _scratch_buffers(dc::AbstractDownconvertAndCorrelator) = _this_thread(dc.buffers)

# Grow `buf` to fit `n` elements of `T` and hand `f` a `ScratchView` of exactly
# that size, keeping `buf` rooted while `f` runs (the view holds a raw `Ptr`).
@inline function _with_scratch_view(f, buf::Vector{UInt8}, ::Type{T}, n::Int) where {T}
    nbytes = n * sizeof(T)
    length(buf) < nbytes && resize!(buf, nbytes)
    GC.@preserve buf begin
        f(ScratchView{T}(Ptr{T}(pointer(buf)), n))
    end
end

@inline function _with_code_replica_buffer(
    f,
    dc::CPUDownconvertAndCorrelator,
    ::Type{T},
    n::Int,
) where {T}
    _with_scratch_view(f, _scratch_buffers(dc).code_replica, T, n)
end

# Grow `extra_code_replicas` to hold at least `n_extra` byte vectors.
@inline function _ensure_extra_code_replicas!(bufs::ScratchBuffers, n_extra::Int)
    while length(bufs.extra_code_replicas) < n_extra
        push!(bufs.extra_code_replicas, UInt8[])
    end
end

# Pick the `i`-th code-replica byte buffer for this thread: slot 1 is the
# primary `code_replica`; slots 2..N are extra slots, grown lazily.
@inline function _code_replica_slot(bufs::ScratchBuffers, i::Int)
    i == 1 && return bufs.code_replica
    _ensure_extra_code_replicas!(bufs, i - 1)
    bufs.extra_code_replicas[i-1]
end

# Views over the `tile_re` / `tile_im` SoA buffers, `num_ants * num_samples`
# Float32s each (antennas back-to-back).
@inline function _with_tile_buffers(
    f,
    dc::CPUDownconvertAndCorrelator,
    num_samples::Int,
    num_ants::Int = 1,
)
    bufs = _scratch_buffers(dc)
    n = num_samples * num_ants
    _with_scratch_view(bufs.tile_re, Float32, n) do tile_re
        _with_scratch_view(bufs.tile_im, Float32, n) do tile_im
            f(tile_re, tile_im)
        end
    end
end

# THE per-backend correlation primitive: one despread of one signal over one range
# of samples, accumulating into (and returning) `correlator_bank`. Every despread goes
# through it, the per-satellite path (`_correlate_signals`) and the open-loop noise
# reference (`update_noise!`) alike. That makes the noise measurement model-free by
# construction: the reference runs the prompt's own quantise → downconvert → despread
# path, so its `N₀` carries the quantisation loss and code amplitude, and is on the
# same scale even where the one- and two-bit accumulators are popcount counts rather
# than sample sums.
#
# `carrier_phase` is where the caller's carrier stands (`0.0` for the open-loop
# reference). `code_replica_size` is the replica the backend needs if it generates
# one (the CPU kernels do; the Int16 and bit-wise kernels ignore it): the whole sample
# buffer plus the correlator spread, since `gen_code_replica!` writes *at* `first(sample_range)`.
# The CPU method draws it from the backend's per-thread `ScratchBuffers`, shared by
# satellites and noise reference: each loop iteration, serial or in one of the threaded
# loop's tasks (which never yields mid-item), uses the slot alone.
#
# `use_band_cache = false` keeps a bit-wise backend from reading the band sign planes
# packed once per group: the noise reference passes it, as the planes belong to the
# group whose loop it rides, possibly on another band. Other backends ignore it.
@inline function _despread_one_signal!(
    dc::CPUDownconvertAndCorrelator,
    correlator_bank,
    samples,
    signal,
    prn,
    correlator_sample_offsets,
    code_phase,
    carrier_phase,
    code_freq,
    carrier_freq,
    sampling_freq,
    sample_range,
    code_replica_size,
    use_band_cache::Bool = true,
)
    # GNSSSignals' embedded-LUT `gen_code!` is Int8-only; the fused kernel widens
    # it to Float32. CBOC (Galileo E1B) is the Int8 integer-amplitude approximation.
    _with_code_replica_buffer(dc, Int8, code_replica_size) do code_replica
        gen_code_replica!(
            code_replica,
            signal,
            code_freq,
            sampling_freq,
            code_phase,
            sample_range,
            correlator_sample_offsets,
            prn,
        )
        _fused_with_tile_scratch!(
            dc,
            correlator_bank,
            samples,
            code_replica,
            correlator_sample_offsets,
            carrier_freq,
            sampling_freq,
            carrier_phase,
            sample_range,
        )::typeof(correlator_bank)
    end
end

# Fused kernel call with SoA tile buffers from the backend's `ScratchBuffers`, which
# only the `AbstractVector`-offsets fallback needs; `SVector` offsets need none.
@inline function _fused_with_tile_scratch!(
    dc::CPUDownconvertAndCorrelator,
    correlator_bank::AbstractCorrelatorBank{M},
    samples,
    code_replica,
    correlator_sample_offsets::SVector,
    carrier_freq,
    sampling_freq,
    carrier_phase,
    sample_range,
) where {M}
    downconvert_and_correlate_fused!(
        correlator_bank,
        samples,
        code_replica,
        correlator_sample_offsets,
        carrier_freq,
        sampling_freq,
        carrier_phase,
        sample_range,
    )::typeof(correlator_bank)
end

@inline function _fused_with_tile_scratch!(
    dc::CPUDownconvertAndCorrelator,
    correlator_bank::AbstractCorrelatorBank{M},
    samples,
    code_replica,
    correlator_sample_offsets::AbstractVector,
    carrier_freq,
    sampling_freq,
    carrier_phase,
    sample_range,
) where {M}
    num_samples = length(sample_range)
    _with_tile_buffers(dc, num_samples, M) do tile_re, tile_im
        downconvert_and_correlate_fused!(
            correlator_bank,
            samples,
            code_replica,
            correlator_sample_offsets,
            carrier_freq,
            sampling_freq,
            carrier_phase,
            sample_range,
            tile_re,
            tile_im,
        )::typeof(correlator_bank)
    end
end

# The same for the public single-satellite `downconvert_and_correlate!`, which has no
# `ScratchBuffers`: `AbstractVector` offsets allocate their tile buffers per call.
@inline function _fused_standalone!(
    correlator_bank::AbstractCorrelatorBank{M},
    samples,
    code_replica,
    correlator_sample_offsets::SVector,
    carrier_freq,
    sampling_freq,
    carrier_phase,
    sample_range,
) where {M}
    downconvert_and_correlate_fused!(
        correlator_bank,
        samples,
        code_replica,
        correlator_sample_offsets,
        carrier_freq,
        sampling_freq,
        carrier_phase,
        sample_range,
    )::typeof(correlator_bank)
end

@inline function _fused_standalone!(
    correlator_bank::AbstractCorrelatorBank{M},
    samples,
    code_replica,
    correlator_sample_offsets::AbstractVector,
    carrier_freq,
    sampling_freq,
    carrier_phase,
    sample_range,
) where {M}
    num_samples = length(sample_range)
    tile_re = Vector{Float32}(undef, num_samples * M)
    tile_im = Vector{Float32}(undef, num_samples * M)
    downconvert_and_correlate_fused!(
        correlator_bank,
        samples,
        code_replica,
        correlator_sample_offsets,
        carrier_freq,
        sampling_freq,
        carrier_phase,
        sample_range,
        tile_re,
        tile_im,
    )::typeof(correlator_bank)
end

# Per-sat downconvert+correlate for every backend; returns the updated TrackedSat.
# The kernel is chosen in `_correlate_signals` / `_despread_one_signal!`.
function _update_tracked_sat_correlator_bank(
    sat::TrackedSat,
    dc::AbstractDownconvertAndCorrelator,
    samples,
    num_buffer_samples,
    nco_update_sample_range,
    sampling_freq,
    interm_freq,
    stop_before_partial::Bool = false,
)
    # Each sub-step runs to the nearest integration boundary of any signal (or the
    # span's end), so an NCO update span yields 0, 1 or several outputs per signal; a
    # partial at its end carries in the correlator bank. The NCO Doppler is untouched
    # here. `stop_before_partial = true` leaves the trailing partial to the next span's
    # pass, so every completed integration sees a single Doppler; a final pass
    # without the flag drains the buffer's trailing partial.
    while sat.next_sample_index <= last(nco_update_sample_range)
        num_samples_to_integrate, per_signal_completed = _calc_min_samples_and_completed(
            sat.signals,
            sat.next_sample_index:last(nco_update_sample_range),
            sampling_freq,
            sat.code_doppler,
            sat.code_phase,
            num_buffer_samples,
        )
        num_samples_to_integrate == 0 && break
        # A sub-step that completes no signal is the span-clamped trailing partial.
        stop_before_partial && !any(per_signal_completed) && break
        carrier_freq = sat.carrier_doppler + interm_freq
        new_signals_data = _correlate_signals(
            sat.signals,
            per_signal_completed,
            dc,
            samples,
            sat.code_doppler,
            sat.code_phase,
            carrier_freq,
            sat.carrier_phase,
            sampling_freq,
            range(sat.next_sample_index; length = num_samples_to_integrate),
            sat.prn,
            num_buffer_samples,
        )
        sat = _advance_sat(
            sat,
            num_samples_to_integrate,
            interm_freq,
            sampling_freq,
            new_signals_data,
        )
    end
    return sat
end

# The MIN over all signals' samples-to-next-boundary, clamped to `sample_range`,
# the rest of the NCO update span (boundaries and replica sizing still see the whole buffer),
# and which signals that completes.
@inline function _calc_min_samples_and_completed(
    signals::Tuple,
    sample_range,
    sampling_freq,
    code_doppler,
    code_phase,
    num_buffer_samples,
)
    per_signal_num_samples_to_boundary = _per_signal_num_samples_to_boundary(
        signals,
        sampling_freq,
        code_doppler,
        code_phase,
        num_buffer_samples,
    )
    num_samples_to_integrate =
        min(minimum(per_signal_num_samples_to_boundary), length(sample_range))
    per_signal_completed =
        _flag_completed(per_signal_num_samples_to_boundary, num_samples_to_integrate)
    return num_samples_to_integrate, per_signal_completed
end

# Each signal's samples to the end of its integration window.
@inline _per_signal_num_samples_to_boundary(::Tuple{}, _, _, _, _) = ()
@inline function _per_signal_num_samples_to_boundary(
    signals::Tuple,
    sampling_freq,
    code_doppler,
    code_phase,
    num_buffer_samples,
)
    head = first(signals)
    # Measured against the secondary-aware period (`_replica_code_phase_period`), so a
    # multi-code-period window past sync ends on a bit boundary instead of straddling one.
    p = _signal_replica_params(
        head,
        code_doppler,
        code_phase,
        sampling_freq,
        num_buffer_samples,
    )
    n = calc_num_samples_left_to_integrate(
        get_signal(head),
        p.num_code_periods,
        sampling_freq,
        code_doppler,
        p.signal_code_phase,
    )
    (
        n,
        _per_signal_num_samples_to_boundary(
            Base.tail(signals),
            sampling_freq,
            code_doppler,
            code_phase,
            num_buffer_samples,
        )...,
    )
end

# For each signal, `is_completed = (chosen_samples == num_samples_to_boundary)`.
@inline _flag_completed(::Tuple{}, _) = ()
@inline _flag_completed(t::Tuple, chosen) =
    (first(t) == chosen, _flag_completed(Base.tail(t), chosen)...)

# Code-phase period for a signal's replica and integration window. Past sync it is
# the secondary-/bit-period length, so `gen_code!` bakes the current code period's
# secondary chip into the replica and wipes the overlay at every integration
# length (#125); before sync only the primary phase is known. At one code period the
# boundary is unchanged, as `calc_num_chips_left_to_integrate` re-mods by the primary
# length.
@inline _replica_code_phase_period(tsig::TrackedSignal) =
    is_bit_or_secondary_code_synced(tsig) ? _post_sync_code_phase_period(tsig) :
    get_code_length(get_signal(tsig))

# All per-signal replica/kernel parameters, derived in one place so the boundary
# calc, replica generation and kernel correlator offsets cannot diverge (#133).
@inline function _signal_replica_params(
    tsig::TrackedSignal,
    code_doppler,
    code_phase,
    sampling_freq,
    num_buffer_samples,
)
    s = get_signal(tsig)
    code_freq = code_doppler + get_chip_rate(s)
    correlator_sample_offsets =
        calc_correlator_sample_offsets(tsig.correlator_bank, sampling_freq, code_freq)
    code_replica_size =
        num_buffer_samples + maximum(correlator_sample_offsets) -
        minimum(correlator_sample_offsets)
    num_code_periods = calc_num_code_periods_to_integrate(
        s,
        tsig.preferred_num_code_periods_to_integrate,
        is_bit_or_secondary_code_synced(tsig),
    )
    signal_code_phase = mod(code_phase, _replica_code_phase_period(tsig))
    (;
        code_frequency = code_freq,
        correlator_sample_offsets,
        code_replica_size,
        num_code_periods,
        signal_code_phase,
    )
end

# Single-signal path for every backend (the per-backend part is
# `_despread_one_signal!`). Returns `((new_correlator_bank, completed),)`.
@inline function _correlate_signals(
    signals::Tuple{TrackedSignal},
    per_signal_completed::Tuple{Bool},
    dc,
    samples,
    code_doppler,
    code_phase,
    carrier_freq,
    carrier_phase,
    sampling_freq,
    sample_range,
    prn,
    num_buffer_samples,
)
    head = signals[1]
    p = _signal_replica_params(
        head,
        code_doppler,
        code_phase,
        sampling_freq,
        num_buffer_samples,
    )
    new_corr = _despread_one_signal!(
        dc,
        head.correlator_bank,
        samples,
        get_signal(head),
        prn,
        p.correlator_sample_offsets,
        p.signal_code_phase,
        carrier_phase,
        p.code_frequency,
        carrier_freq,
        sampling_freq,
        sample_range,
        p.code_replica_size,
    )
    ((new_corr, per_signal_completed[1]),)
end

# Multi-signal path (N >= 2): N code replicas, then the tile-share kernel
# `downconvert_and_correlate_fused_tuple!`. Per-backend, as the tile-share kernels
# have no single-signal form.
@inline function _correlate_signals(
    signals::Tuple{TrackedSignal,TrackedSignal,Vararg{TrackedSignal}},
    per_signal_completed::Tuple,
    dc,
    samples,
    code_doppler,
    code_phase,
    carrier_freq,
    carrier_phase,
    sampling_freq,
    sample_range,
    prn,
    num_buffer_samples,
)
    # The replica views hold raw pointers into `dc`'s scratch, so root `dc`.
    new_correlator_banks = GC.@preserve dc begin
        code_replicas = _gen_all_code_replicas(
            signals,
            dc,
            code_doppler,
            code_phase,
            sampling_freq,
            sample_range,
            prn,
            num_buffer_samples,
        )
        correlator_banks = map(s -> s.correlator_bank, signals)
        correlator_sample_offsets_tuple = _signal_correlator_sample_offsets(
            signals,
            code_doppler,
            code_phase,
            sampling_freq,
            num_buffer_samples,
        )
        # All correlators of a sat share M (enforced by SignalGroup).
        num_ants = get_num_ants(correlator_banks[1])
        _with_tile_buffers(dc, num_buffer_samples, num_ants) do tile_re, tile_im
            downconvert_and_correlate_fused_tuple!(
                correlator_banks,
                samples,
                code_replicas,
                correlator_sample_offsets_tuple,
                carrier_freq,
                sampling_freq,
                carrier_phase,
                sample_range,
                tile_re,
                tile_im,
            )
        end
    end
    map(tuple, new_correlator_banks, per_signal_completed)
end

# Each signal's code replica in its scratch slot, as a tuple of `ScratchView`s. An
# enumerated `map`, as recursive splatting stops inlining around N=3 and boxes.
@inline function _gen_all_code_replicas(
    signals::Tuple,
    dc,
    code_doppler,
    code_phase,
    sampling_freq,
    sample_range,
    prn,
    num_buffer_samples,
)
    bufs = _scratch_buffers(dc)
    idx_tuple = ntuple(identity, length(signals))
    map(signals, idx_tuple) do head, i
        s = get_signal(head)
        p = _signal_replica_params(
            head,
            code_doppler,
            code_phase,
            sampling_freq,
            num_buffer_samples,
        )
        slot = _code_replica_slot(bufs, i)
        CT = Int8  # embedded-LUT `gen_code!` is Int8-only; see `_despread_one_signal!`
        nbytes = p.code_replica_size * sizeof(CT)
        length(slot) < nbytes && resize!(slot, nbytes)
        # Outlives this function; the caller's `GC.@preserve dc` roots `slot`.
        view = ScratchView{CT}(Ptr{CT}(pointer(slot)), p.code_replica_size)
        gen_code_replica!(
            view,
            s,
            p.code_frequency,
            sampling_freq,
            p.signal_code_phase,
            sample_range,
            p.correlator_sample_offsets,
            prn,
        )
        view
    end
end

@inline _signal_correlator_sample_offsets(
    signals::Tuple,
    code_doppler,
    code_phase,
    sampling_freq,
    num_buffer_samples,
) = map(signals) do head
    _signal_replica_params(head, code_doppler, code_phase, sampling_freq, num_buffer_samples).correlator_sample_offsets
end

"""
$(SIGNATURES)

Downconvert and correlate all available satellites, for every backend (a backend
customises `_despread_one_signal!`, `_group_backend`, `_check_sample_type` and
`_threading`). Returns a new `TrackState` whose slot *values* are detached from the
input but whose key set (`Indices`) is *shared* with it, which saves copying the hash
table on every `track` iteration; `track` detaches the keys once. Do not
`add_satellite!`/`remove_satellite!` on this function's direct output, or you corrupt
the input's keys (#123). The copy is otherwise shallow: per-sat scratch vectors are
shared, see [`track`](@ref). The only per-call allocation is the slot-value copy.

The **noise estimators are shared too**, and this call advances them: a
[`CorrelatorNoiseDensityEstimator`](@extref TrackingLoops.CorrelatorNoiseDensityEstimator)'s window
and RNG stream are written in place, so the input's window grows and its draws
advance. Copying a window (~1000 observations per samples) per call would cost O(K)
and reset the reference's PRN rotation. Hence:

  - Two outputs branched from one input share its noise reference: the same samples
    enter one window twice and every branch divides by the same figure.
  - Advancing two such states **concurrently** races on that window and RNG. Give
    each thread its own `TrackState` (built separately, not branched), or its own
    `noise_estimators` entry.
"""
function downconvert_and_correlate(
    dc::AbstractDownconvertAndCorrelator,
    samples_by_band::SamplesByBand,
    track_state::TrackState;
    kwargs...,
)
    new_track_state =
        TrackState(track_state; groups = _copy_groups_slot_vectors(track_state.groups))
    downconvert_and_correlate!(dc, samples_by_band, new_track_state; kwargs...)
end

"""
$(SIGNATURES)

In-place version: writes the new `TrackedSat` values into each group's existing
storage (the threaded loop's tasks write disjoint slots) and returns
`track_state`. Allocation-free in steady state, see [`track!`](@ref).

`nco_update_interval` and `nco_update_index` restrict the pass to one NCO update span of a
fixed per-band time grid: each satellite integrates up to sample
`min(round((nco_update_index + 1) * nco_update_interval * sampling_frequency), num_samples)`,
re-anchored to the absolute `nco_update_index` so rounding never drifts and bands stay
aligned. `nco_update_interval = nothing` (the default) consumes the whole buffer. Every
completed integration is snapshotted into its signal's `correlator_bank_outputs`; only the
trailing partial stays in the live correlator.

`stop_before_partial = true` stops each satellite at its last integration boundary
inside the span, leaving the trailing partial to the next span's pass at the
Doppler the tracking loop writes in between (as `track!` does). Default `false`.

`samples_unchanged = true` promises every band's buffer holds the same content as on
the previous call with this `dc`, so backends may reuse sample-derived caches (the
bit-wise backends skip re-packing the sign planes they keep per band). `track!` passes
it on every NCO update span after the first; keep `false` whenever a buffer may have
been refilled.

`measure_noise = false` (default `true`) leaves every
[`CorrelatorNoiseDensityEstimator`](@extref TrackingLoops.CorrelatorNoiseDensityEstimator)'s window
untouched. Pass it on a call that re-covers samples already measured, as `track!`'s
final drain pass does, so they do not enter the window twice.

A band **absent** from `samples_by_band` is not correlated and does not throw, so a
multi-band `TrackState` may be advanced one band at a time; groups with satellites on
that band still require its samples.

The noise estimators are shared with the input on the out-of-place
`downconvert_and_correlate` and [`track`](@ref), see there.
"""
function downconvert_and_correlate!(
    dc::AbstractDownconvertAndCorrelator,
    samples_by_band::SamplesByBand,
    track_state::TrackState;
    nco_update_index::Int = 0,
    nco_update_interval = nothing,
    stop_before_partial::Bool = false,
    samples_unchanged::Bool = false,
    measure_noise::Bool = true,
)
    # `measure_noise = false` skips resolving the noise work, not just running it.
    # Branching here, not in `_noise_items`, keeps each arm's `_NoiseWork` concretely
    # typed; the empty arm is the `()` specialisation the group tail compiles anyway.
    samples_unchanged || _new_samples!(dc)
    groups = Tuple(track_state.groups)
    if measure_noise
        noise_items = _noise_items(
            dc,
            track_state,
            samples_by_band,
            nco_update_index,
            nco_update_interval,
        )
        _dc_groups!(
            groups,
            noise_items,
            _num_noise_items(noise_items),
            dc,
            samples_by_band,
            nco_update_index,
            nco_update_interval,
            stop_before_partial,
        )
    else
        _dc_groups!(
            groups,
            (),
            0,
            dc,
            samples_by_band,
            nco_update_index,
            nco_update_interval,
            stop_before_partial,
        )
    end
    return track_state
end

# Threading strategy for the satellite loops, declared per backend via `_threading`.
struct _SerialLoop end
struct _ThreadedLoop end

# Walk the groups, handing the span's noise work to the first. The items carry
# their own band samples and signal; they only ride that group's loop, so on a
# threaded backend the despread runs alongside the satellite correlations. Handing
# them to one group (not every `_dc_one_group!`) despreads each signal exactly once
# however the satellites are grouped. A state with no groups has no noise estimators.
#
# A threaded backend runs all groups' items in one launch instead: a launch per group
# would wait for its last item once per signal, and keep Julia's idle threads spinning
# between the many short launches.
@inline _dc_groups!(groups::Tuple, noise_items, n_noise::Int, dc, args::Vararg{Any,4}) =
    _dc_groups!(_threading(dc), groups, noise_items, n_noise, dc, args...)

@inline function _dc_groups!(
    ::_ThreadedLoop,
    groups::Tuple,
    noise_items,
    n_noise::Int,
    dc,
    args::Vararg{Any,4},
)
    num_items = _num_satellites(groups) + n_noise
    ntasks = min(Threads.nthreads(), num_items)
    ntasks <= 1 &&
        return _dc_groups!(_SerialLoop(), groups, noise_items, n_noise, dc, args...)
    # One pointer for the spawned tasks' closures, which would each copy the tuple.
    work = Ref(_group_work(groups, dc, args...))
    _foreach_item(num_items, ntasks) do i
        _run_item!(i, work[], noise_items, dc)
    end
    return nothing
end

@inline _num_satellites(groups::Tuple) =
    sum(map(g -> length(g.satellites.values), groups); init = 0)

# Per group, its satellites, the backend it runs on and its loop's arguments, resolved
# on the calling task; `nothing`, by type, for a group on a band without samples.
@inline _group_work(groups::Tuple, dc, args::Vararg{Any,4}) =
    map(g -> _one_group_work(g, dc, args...), groups)
@inline function _one_group_work(
    g::SignalGroup,
    dc,
    samples_by_band,
    nco_update_index,
    nco_update_interval,
    stop_before_partial,
)
    vals = g.satellites.values
    band_id = get_band_id(g.band)
    if !haskey(samples_by_band, band_id)
        isempty(vals) || samples_by_band[band_id]    # throws, as from the serial loop
        return nothing
    end
    band_samples = samples_by_band[band_id]
    isempty(vals) || _check_sample_type(dc, band_samples)
    (
        vals,
        _group_backend(dc, vals, band_id, band_samples),
        _group_loop_args(
            band_samples,
            nco_update_index,
            nco_update_interval,
            stop_before_partial,
        ),
    )
end

# Run item `i` of the groups' satellites followed by the noise despreads: an unrolled
# walk, as the groups' types differ. Each item is the only writer of its satellite
# slot, or of its noise estimator's window and RNG (so seeded runs stay reproducible),
# and replica scratch is per thread.
@inline _run_item!(i::Int, ::Tuple{}, noise_items, dc) =
    _run_noise_item!(i, noise_items, dc)
@inline _run_item!(i::Int, work::Tuple{Nothing,Vararg{Any}}, noise_items, dc) =
    _run_item!(i, Base.tail(work), noise_items, dc)
@inline function _run_item!(i::Int, work::Tuple, noise_items, dc)
    vals, group_dc, args = first(work)
    n = length(vals)
    i > n && return _run_item!(i - n, Base.tail(work), noise_items, dc)
    @inbounds vals[i] = _update_tracked_sat_correlator_bank(vals[i], group_dc, args...)
    return nothing
end

@inline _dc_groups!(::_SerialLoop, ::Tuple{}, args::Vararg{Any,7}) = nothing
@inline function _dc_groups!(
    ::_SerialLoop,
    groups::Tuple{SignalGroup,Vararg{SignalGroup}},
    noise_items,
    n_noise::Int,
    dc,
    samples_by_band,
    nco_update_index,
    nco_update_interval,
    stop_before_partial,
)
    _dc_one_group!(
        first(groups),
        dc,
        samples_by_band,
        nco_update_index,
        nco_update_interval,
        stop_before_partial,
        noise_items,
        n_noise,
    )
    _dc_groups!(
        _SerialLoop(),
        Base.tail(groups),
        (),
        0,
        dc,
        samples_by_band,
        nco_update_index,
        nco_update_interval,
        stop_before_partial,
    )
end

# The span's noise work: one descriptor per measured signal, keyed off
# `noise_estimators`, so a signal two groups carry is measured once. Resolved on the
# caller's thread, so `_check_sample_type` still throws its `ArgumentError` before
# any kernel, and parked behind one pointer for the threaded loop's closure (see
# `_park_noise_items!`).
#
# Unrolled, as estimator types differ per signal and a runtime loop would allocate.
# Only type-domain decisions are made here (a signal no group tracks, a band without
# samples), so the tuple's length depends on types alone; an out-of-range span is left
# to `update_noise!`'s `num_samples > 0` guard.
@inline function _noise_items(
    dc::AbstractDownconvertAndCorrelator,
    track_state::TrackState,
    samples_by_band::SamplesByBand,
    nco_update_index::Int,
    nco_update_interval,
)
    noise_estimators = track_state.noise_estimators
    _park_noise_items!(
        track_state.noise_descriptor,
        _noise_items_walk(
            noise_estimators,
            dc,
            track_state.groups,
            samples_by_band,
            nco_update_index,
            nco_update_interval,
        ),
    )
end

# Park the descriptors in the `TrackState`'s reusable cell and return the box. The
# threaded loop's closure, and each spawned task's closure holding it, copy an immutable
# descriptor by value (152 B for a `CorrelatorNoiseDensityEstimator`, a `BandSamples`
# and a `GPSL1CA`) but a mutable box as one 8 B pointer.
#
# The box is reused across launches. Its type names the caller's `BandSamples`,
# unknown until the first call, so the cell is a `Base.RefValue{Any}` holding a
# concretely typed box, replaced only when the sample type changes. The box roots
# the descriptors, hence keeps the last call's sample buffer reachable until the
# next call. Nothing to measure stays `()` and adds nothing to the launch.
@inline _park_noise_items!(::Base.RefValue{Any}, ::Tuple{}) = ()
@inline function _park_noise_items!(
    cell::Base.RefValue{Any},
    items::T,
) where {T<:Tuple{Any,Vararg{Any}}}
    box = cell[]
    box isa Base.RefValue{T} || return _new_noise_items_box!(cell, items)
    box[] = items
    box
end

# First call with this descriptor type; `@noinline` keeps the hot path small.
@noinline function _new_noise_items_box!(
    cell::Base.RefValue{Any},
    items::T,
) where {T<:Tuple}
    box = Base.RefValue{T}(items)
    cell[] = box
    box
end

# Work items to add to the satellites' range; folds to a literal.
@inline _num_noise_items(::Tuple{}) = 0
@inline _num_noise_items(::Base.RefValue{<:Tuple{Vararg{Any,N}}}) where {N} = N

# A group loop's noise work: `()` (nothing to measure, or not the carrying group)
# or the box the descriptors are parked in.
const _NoiseWork = Union{Tuple{},Base.RefValue{<:Tuple}}

# Unrolled over the estimators; a recursion passing the groups along exceeds inference's
# limits from three groups on and boxes them.
@generated function _noise_items_walk(
    estimators::NamedTuple{K},
    dc::AbstractDownconvertAndCorrelator,
    groups::SignalGroups,
    samples_by_band::SamplesByBand,
    nco_update_index::Int,
    nco_update_interval,
) where {K}
    items = map(eachindex(K)) do i
        :(
            _noise_item(
                estimators[$i],
                Val($(QuoteNode(K[i]))),
                dc,
                groups,
                samples_by_band,
                nco_update_index,
                nco_update_interval,
            )...
        )
    end
    quote
        $(Expr(:meta, :inline))
        ($(items...),)
    end
end

# One signal's descriptor as a 0- or 1-tuple, keeping "nothing to measure" in the
# type domain.
@inline function _noise_item(
    estimator::AbstractNoiseDensityEstimator,
    ::Val{K},
    dc::AbstractDownconvertAndCorrelator,
    groups::SignalGroups,
    samples_by_band::SamplesByBand,
    nco_update_index::Int,
    nco_update_interval,
) where {K}
    # A signal no group tracks measures nothing: the correlator-ingest case, whose
    # window `append_noise_observation!` fills.
    found = _first_signal_with_id(Tuple(groups), Val(K))
    isempty(found) && return ()
    signal = first(found)
    # The samples are per band; only the despreading code is per signal. A band
    # without samples in this call measures nothing (a multi-band state may be
    # advanced one band at a time); a group with satellites there still throws in
    # `_one_group_work` or `_dc_one_group!`.
    found_band_samples =
        _band_samples_if_present(samples_by_band, Val(_signal_band_id(typeof(signal))))
    isempty(found_band_samples) && return ()
    band_samples = first(found_band_samples)
    _check_sample_type(dc, band_samples)
    num_buffer_samples = get_num_samples(band_samples)
    ((
        estimator,
        band_samples,
        _nco_update_sample_range(
            nco_update_interval,
            nco_update_index,
            band_samples.sampling_frequency,
            num_buffer_samples,
        ),
        signal,
    ),)
end

# A signal type's band id, folded to a literal symbol (bands are singletons).
@inline _signal_band_id(::Type{S}) where {S<:AbstractGNSSSignal} = get_band_id(get_band(S))

# Builds the `NoiseUpdateContext` here, as the loop already captures the backend.
@inline _apply_noise_item!(item::Tuple, dc) =
    (update_noise!(item[1], item[2], item[3], NoiseUpdateContext(item[4], dc)); nothing)

# Run the `j`-th descriptor: an unrolled walk, as the tuple is heterogeneous.
@inline _run_noise_item!(::Int, ::Tuple{}, ::Any) = nothing
@inline _run_noise_item!(j::Int, box::Base.RefValue{<:Tuple}, dc) =
    _run_noise_item!(j, box[], dc)
@inline _run_noise_item!(j::Int, items::Tuple, dc) =
    j == 1 ? _apply_noise_item!(first(items), dc) :
    _run_noise_item!(j - 1, Base.tail(items), dc)

# All of them, in order: the serial backends' path.
@inline _run_noise_items!(::Tuple{}, ::Any) = nothing
@inline _run_noise_items!(box::Base.RefValue{<:Tuple}, dc) = _run_noise_items!(box[], dc)
@inline _run_noise_items!(items::Tuple, dc) =
    (_apply_noise_item!(first(items), dc); _run_noise_items!(Base.tail(items), dc))

# Band `B`'s samples as a 0- or 1-tuple; folds at compile time.
@inline _band_samples_if_present(
    samples_by_band::NamedTuple{K,<:Tuple{Vararg{BandSamples}}},
    ::Val{B},
) where {K,B} = B in K ? (samples_by_band[B],) : ()

# An instance of signal `K` from any group, as a 0- or 1-tuple; folds at compile
# time.
@inline _first_signal_with_id(::Tuple{}, ::Val) = ()
@inline function _first_signal_with_id(
    groups::Tuple{SignalGroup,Vararg{SignalGroup}},
    v::Val,
)
    found = _first_signal_with_id(first(groups).signals, v)
    isempty(found) ? _first_signal_with_id(Base.tail(groups), v) : found
end
@inline function _first_signal_with_id(
    signals::Tuple{AbstractGNSSSignal,Vararg{AbstractGNSSSignal}},
    ::Val{K},
) where {K}
    signal = first(signals)
    get_signal_id(typeof(signal)) === K ? (signal,) :
    _first_signal_with_id(Base.tail(signals), Val(K))
end

# The NCO update span's samples on the per-band time grid; `nothing` is the whole buffer.
@inline _nco_update_sample_range(::Nothing, nco_update_index, sampling_freq, num_samples) =
    1:num_samples
@inline _nco_update_sample_range(
    nco_update_interval,
    nco_update_index,
    sampling_freq,
    num_samples,
) =
    (_nco_update_end_index(
        nco_update_interval,
        nco_update_index-1,
        sampling_freq,
        num_samples,
    )+1):_nco_update_end_index(
        nco_update_interval,
        nco_update_index,
        sampling_freq,
        num_samples,
    )

# Last index of the NCO update span, anchored to the absolute `nco_update_index` so rounding never
# drifts.
@inline function _nco_update_end_index(
    nco_update_interval,
    nco_update_index,
    sampling_freq,
    num_samples,
)
    grid = uconvert(NoUnits, (nco_update_index + 1) * nco_update_interval * sampling_freq)
    min(round(Int, grid), num_samples)
end

# Called once per `downconvert_and_correlate!` call that may bring new samples
# (`samples_unchanged = false`), before any group: invalidates sample-derived caches.
@inline _new_samples!(::AbstractDownconvertAndCorrelator) = nothing

# Per-backend sample-type check before any kernel runs; the integer backends reject
# non-`Complex{Int16}` buffers with an `ArgumentError`.
@inline _check_sample_type(::AbstractDownconvertAndCorrelator, band_samples) = nothing

# Per-group body of the serial loop, the noise despreads first. `noise_items` /
# `n_noise` are the span's noise despreads, non-empty for one group (see `_dc_groups!`);
# they carry their own band samples, and an empty group still runs to carry them.
@inline function _dc_one_group!(
    g::SignalGroup,
    dc::AbstractDownconvertAndCorrelator,
    samples_by_band::SamplesByBand,
    nco_update_index::Int,
    nco_update_interval,
    stop_before_partial::Bool,
    noise_items::_NoiseWork,
    n_noise::Int,
)
    vals = g.satellites.values
    isempty(vals) && n_noise == 0 && return nothing
    band_samples = samples_by_band[get_band_id(g.band)]
    _check_sample_type(dc, band_samples)
    group_dc = _group_backend(dc, vals, get_band_id(g.band), band_samples)
    args = _group_loop_args(
        band_samples,
        nco_update_index,
        nco_update_interval,
        stop_before_partial,
    )
    n_noise > 0 && _run_noise_items!(noise_items, dc)
    @inbounds for i in eachindex(vals)
        vals[i] = _update_tracked_sat_correlator_bank(vals[i], group_dc, args...)
    end
    return nothing
end

# The backend a group's satellites run on, prepared before its loop: the bit-wise
# backends pack the band's sample planes and return themselves reading those.
@inline _group_backend(dc::AbstractDownconvertAndCorrelator, vals, band_id, band_samples) =
    dc

@inline function _group_loop_args(
    band_samples,
    nco_update_index,
    nco_update_interval,
    stop_before_partial,
)
    num_buffer_samples = get_num_samples(band_samples)
    (
        band_samples.samples,
        num_buffer_samples,
        _nco_update_sample_range(
            nco_update_interval,
            nco_update_index,
            band_samples.sampling_frequency,
            num_buffer_samples,
        ),
        band_samples.sampling_frequency,
        band_samples.intermediate_frequency,
        stop_before_partial,
    )
end

# A backend holding one scratch set per thread (`threaded = true`) runs its loops as
# tasks (`_foreach_item`).
@inline _threading(dc::AbstractDownconvertAndCorrelator) = _threading_of(dc.buffers)
@inline _threading_of(::Vector) = _ThreadedLoop()
@inline _threading_of(_) = _SerialLoop()

# Run `f(i)` for each item `i` in `1:nitems`, on the calling task and up to
# `ntasks - 1` tasks spawned on the default threadpool. The tasks claim items from a
# shared counter, so the caller starts at once and a task whose thread wakes late finds
# the items taken and returns: a launch never waits for a thread to wake, only for the
# items already claimed. With `ntasks <= 1` it runs inline and allocates nothing.
#
# Julia's scheduler, not Polyester's `@batch`: `@batch` hands work to tasks pinned to
# threads 2…N, which spin ~15 ms after each job, without a GC safepoint, before they
# sleep. Called every few ms, as in a receiver, they never sleep. Every stop-the-world
# GC then waits for their spin to run out, and the application's own tasks are left
# one thread (#278). A spawned task costs a few hundred bytes per launch.
#
# Per-thread scratch (`_this_thread`) stays sound: `f` never yields, so nothing
# else runs on its thread until it is done.
@inline function _foreach_item(f::F, nitems::Int, ntasks::Int) where {F}
    if ntasks <= 1
        for i = 1:nitems
            f(i)
        end
        return nothing
    end
    claims = _ItemClaims()
    for _ = 2:ntasks
        Threads.@spawn _claim_items!(f, claims, nitems)
    end
    _claim_items!(f, claims, nitems)
    _await_items(claims, nitems)
    claims.failed[] == 0 || throw(claims.err[])
    return nothing
end

# One per launch, so a late task of one launch can never claim the next one's items.
struct _ItemClaims
    next::Threads.Atomic{Int}
    done::Threads.Atomic{Int}
    failed::Threads.Atomic{Int}
    err::Base.RefValue{Any}
end
_ItemClaims() = _ItemClaims(
    Threads.Atomic{Int}(0),
    Threads.Atomic{Int}(0),
    Threads.Atomic{Int}(0),
    Ref{Any}(nothing),
)

# Claims and runs items until none are left. The first item error is kept and
# rethrown as is by the caller, as from the serial loop (e.g. the bit-wise backends'
# modulation gate); the spawned tasks are never waited for, so never fail. The error
# is stored before `done` counts its item, so the caller sees it once all are done.
function _claim_items!(f::F, claims::_ItemClaims, nitems::Int) where {F}
    while true
        i = Threads.atomic_add!(claims.next, 1) + 1
        i > nitems && return nothing
        try
            f(i)
        catch e
            Threads.atomic_cas!(claims.failed, 0, 1) == 0 && (claims.err[] = e)
        finally
            Threads.atomic_add!(claims.done, 1)
        end
    end
end

# Wait for the items other tasks have claimed, each already running on its thread: a
# short spin that lets the GC in, then yields.
@noinline function _await_items(claims::_ItemClaims, nitems::Int)
    spins = 0
    while claims.done[] < nitems
        GC.safepoint()
        if spins < 4096
            spins += 1
            ccall(:jl_cpu_pause, Cvoid, ())
        else
            yield()
        end
    end
    return nothing
end

"""
$(SIGNATURES)

Downconvert and correlate a single satellite on the CPU.
"""
function downconvert_and_correlate!(
    signal,
    samples,
    correlator_bank::AbstractCorrelatorBank{M},
    code_replica,
    code_phase,
    carrier_phase,
    code_freq,
    carrier_freq,
    sampling_freq,
    sample_range,
    prn,
) where {M}
    correlator_sample_offsets =
        calc_correlator_sample_offsets(correlator_bank, sampling_freq, code_freq)
    gen_code_replica!(
        code_replica,
        signal,
        code_freq,
        sampling_freq,
        code_phase,
        sample_range,
        correlator_sample_offsets,
        prn,
    )
    _fused_standalone!(
        correlator_bank,
        samples,
        code_replica,
        correlator_sample_offsets,
        carrier_freq,
        sampling_freq,
        carrier_phase,
        sample_range,
    )
end
