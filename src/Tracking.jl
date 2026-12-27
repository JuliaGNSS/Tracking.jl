module Tracking

using DocStringExtensions
using FastSinCos
using GNSSSignals
using SIMD
using SinCosLUT
using StaticArrays
using Dictionaries
using Accessors

# The device-independent loop core (post-correlation processing, discriminators,
# bit synchronization, C/N₀ and noise estimation, loop filters, the tracking
# loops' `step_loop!`) lives in TrackingLoops.jl, so a hardware correlator's loop
# runs the same code. Users load it next to Tracking; only the result readers below
# the export list are re-exported. Imported by name so a binding TrackingLoops
# renames or drops fails at precompile.
import TrackingLoops
import TrackingLoops:
    AbstractCN0Estimator,
    AbstractCorrelatorBank,
    AbstractNoiseDensityEstimator,
    AbstractPostCorrFilter,
    AbstractTrackingLoop,
    append_despread_noise!,
    append_noise_observation!,
    BitSynchronizer,
    calc_carrier_phase_correction,
    calc_correlator_sample_offsets,
    calc_num_code_periods_to_integrate,
    ConstantNCOCommand,
    CorrelatorNoiseDensityEstimator,
    CorrelatorBankOutput,
    default_cn0_estimator,
    default_num_code_periods_to_integrate,
    DefaultPostCorrFilter,
    drain_soft_bits!,
    estimate_cn0,
    FLL_ASSISTED_PLL,
    get_bit_polarity,
    get_carrier_loop_stage,
    get_correlator_outputs,
    get_decoder,
    get_default_correlator_bank,
    get_early,
    get_late,
    get_last_coherent_integration_time,
    get_loop_bandwidths,
    get_navigation_elapsed_time,
    get_navigation_solution,
    get_navigation_status,
    get_navigation_update_index,
    get_noise_correlator_bank,
    get_noise_density_and_status,
    get_nco_command,
    get_num_ants,
    get_num_code_periods_into_bit,
    get_phase_lock_indicator,
    get_prompt,
    get_satellite_report,
    get_secondary_code_phase,
    get_soft_bits,
    get_vector_tracking_members,
    init_loop_state,
    is_bit_or_secondary_code_synced,
    is_dataless_with_secondary_code,
    is_phase_locked,
    map_correlator_outputs,
    noise_despreads,
    NoiseDensityEstimators,
    NOISE_DENSITY_INVALID,
    NOISE_DENSITY_READY,
    NARROW_PLL,
    NOISE_WINDOW_EMPTY,
    NoiseObservation,
    NoiseUpdateContext,
    NumAnts,
    PostCorrelationState,
    process_correlator_bank_output!,
    requires_noise_density,
    reinit_loop_state,
    reset_post_correlation!,
    ScalarTrackingLoop,
    set_correlator_outputs,
    step_loop!,
    SYNC_LOST,
    update_noise!,
    VECTOR_LOOP,
    WIDE_PLL

# `dBHz` serves the manual: its custom C/N₀ estimator doctest reads `Tracking.dBHz`.
using Unitful: upreferred, uconvert, ustrip, dimension, NoUnits, Hz, dBHz, s
# Extended in `position_velocity_time.jl` to hand tracked satellites over for a PVT solve.
import PositionVelocityTime
using GNSSDecoder: GNSSDecoderState
import Base.zero, Base.length, Base.resize!

export get_prn,
    get_code_phase,
    get_code_doppler,
    get_carrier_phase,
    get_accumulated_carrier_phase,
    get_carrier_doppler,
    get_num_integrated_samples,
    get_preferred_num_code_periods_to_integrate,
    set_preferred_num_code_periods_to_integrate!,
    reinit_loop_states!,
    get_next_sample_index,
    get_correlator_bank,
    get_last_correlator_bank,
    get_last_filtered_prompt,
    get_last_num_code_periods,
    get_filtered_prompts,
    get_correlator_bank_outputs,
    append_correlator_bank_output!,
    get_num_bits,
    track,
    track!,
    TrackedSignal,
    TrackedSat,
    get_signal,
    get_signals,
    get_loop_state,
    CPUDownconvertAndCorrelator,
    Int16DownconvertAndCorrelator,
    OneBitDownconvertAndCorrelator,
    TwoBitDownconvertAndCorrelator,
    TrackState,
    get_tracking_loop,
    add_satellite!,
    add_satellite,
    remove_satellite!,
    remove_satellite,
    merge_sats,
    get_tracked_sats,
    get_tracked_sat,
    SignalGroup,
    BandSamples,
    get_band_ids,
    get_signal_observations

# TrackingLoops functions that read this package's results or feed its noise
# estimators, re-exported.
export estimate_cn0,
    get_last_coherent_integration_time,
    calc_carrier_phase_correction,
    get_soft_bits,
    is_bit_or_secondary_code_synced,
    get_bit_polarity,
    get_num_code_periods_into_bit,
    get_num_ants,
    append_noise_observation!,
    get_prompt,
    get_early,
    get_late,
    get_correlator_outputs

# TrackingLoops' readers of a satellite's loop state, forwarded from a `TrackedSat` and
# a `TrackState`, and the carrier-loop stages `get_carrier_loop_stage` returns.
export get_carrier_loop_stage,
    is_phase_locked,
    get_phase_lock_indicator,
    get_loop_bandwidths,
    FLL_ASSISTED_PLL,
    WIDE_PLL,
    NARROW_PLL,
    VECTOR_LOOP

# TrackingLoops' navigation readers, forwarded from a `TrackState` to its tracking loop.
export get_navigation_solution,
    get_navigation_status,
    get_navigation_update_index,
    get_navigation_elapsed_time,
    get_satellite_report,
    get_decoder,
    get_vector_tracking_members

TupleLike{T<:Tuple} = Union{T,NamedTuple{<:Any,T}}
const Maybe{T} = Union{T,Nothing}

"""
$(SIGNATURES)

Supertype of the downconvert-and-correlate backends.

The `downconvert_and_correlate(!)` loops are defined once on this type (see
`downconvert_and_correlate_cpu.jl`); a subtype implements the hooks:
`_despread_one_signal!` (the correlation primitive, for satellites and the noise
reference alike; alone it gives a working single-signal backend),
`_correlate_signals` (multi-signal kernel), `_scratch_buffers` (default this thread's
set of the backend's `buffers`), `_max_num_tasks` (default from the backend's `buffers`:
`Threads.nthreads()` for one set per thread, else 1), `_prepare_band_samples` (per-band
work shared by its satellites, default none) and `_check_sample_type` (default no-op).
"""
abstract type AbstractDownconvertAndCorrelator end

"""
$(SIGNATURES)

Get the number of samples per antenna in `samples`.
"""
@inline function get_num_samples(samples)
    length(samples)
end

@inline function get_num_samples(samples::AbstractMatrix)
    size(samples, 1)
end

include("band_samples.jl")
include("code_replica.jl")
include("carrier_replica.jl")
include("downconvert.jl")
# Software fill path of the noise reference: despreading an untracked PRN.
include("noise_estimators/correlator.jl")
include("tracked_sat.jl")
include("tracking_state.jl")
include("sample_parameters.jl")
include("downconvert_and_correlate.jl")
include("downconvert_and_correlate_fused.jl")
include("threaded_loop.jl")
include("downconvert_and_correlate_cpu.jl")
include("downconvert_and_correlate_int16.jl")
include("downconvert_and_correlate_onebit.jl")
include("downconvert_and_correlate_twobit.jl")
include("tracking_loops.jl")
include("track.jl")
include("position_velocity_time.jl")
include("precompile.jl")

end
