# Changelog

## [12.1.4](https://github.com/JuliaGNSS/Tracking.jl/compare/v12.1.3...v12.1.4) (2027-01-02)


### Performance Improvements

* **track:** pick a signal by constant index without allocating ([4763ee7](https://github.com/JuliaGNSS/Tracking.jl/commit/4763ee7d4ad01330340b583dd7f46610355dd8c4))

## [12.1.3](https://github.com/JuliaGNSS/Tracking.jl/compare/v12.1.2...v12.1.3) (2026-12-30)


### Performance Improvements

* **dc:** run the threaded correlation on Julia's scheduler instead of Polyester ([cd6cda4](https://github.com/JuliaGNSS/Tracking.jl/commit/cd6cda4d8e60cb0f1b17daa8097e5d7b6892bd2a)), closes [#278](https://github.com/JuliaGNSS/Tracking.jl/issues/278)
* **track:** stop allocating in track! with three or more signal groups ([dc4ba42](https://github.com/JuliaGNSS/Tracking.jl/commit/dc4ba4258777304f772d8bb6f44fb4a9bda35169))

## [12.1.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v12.1.1...v12.1.2) (2026-12-29)


### Bug Fixes

* **track:** precompile BeiDou B2b-I with a defined PRN ([18e03c7](https://github.com/JuliaGNSS/Tracking.jl/commit/18e03c75666270b0e348b29c059ade94f57b7697)), closes [#234](https://github.com/JuliaGNSS/Tracking.jl/issues/234)

## [12.1.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v12.1.0...v12.1.1) (2026-12-20)


### Bug Fixes

* **dc:** keep the bit-wise backends' packed sample planes per band ([e4a462c](https://github.com/JuliaGNSS/Tracking.jl/commit/e4a462c343b421c3e8bce3d8246ca44d63e849ef))


### Performance Improvements

* **track:** stop allocating in multi-band track! by unrolling the band walks ([13afcf7](https://github.com/JuliaGNSS/Tracking.jl/commit/13afcf72eb176efb30f6c6e92b561c678b0aae43))

# [12.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v12.0.0...v12.1.0) (2026-12-07)


### Features

* **sat:** count the carrier phase the replica accumulates from the carrier Doppler ([a8c1dfd](https://github.com/JuliaGNSS/Tracking.jl/commit/a8c1dfda251b453ad58166ebfb41acd0ec668f09))

# [12.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v11.2.0...v12.0.0) (2026-11-30)


* feat!: build on GNSSSignals 5, GNSSDecoder 6, PositionVelocityTime 8, TrackingLoops 7 and Acquisition 4 ([6159f2f](https://github.com/JuliaGNSS/Tracking.jl/commit/6159f2f992cfaf521e3af982bba8c5f38d73ebc7))
* feat(track)!: configure a group's correlator bank, post-correlation filter and C/N₀ estimator ([90fe262](https://github.com/JuliaGNSS/Tracking.jl/commit/90fe26250472dc140014bba4608a8a120dab38cd))
* fix!: take and report the carrier phase in cycles ([03e4e45](https://github.com/JuliaGNSS/Tracking.jl/commit/03e4e45993654df51af541ed7cc498e1109e378c))
* refactor!: call the bit buffer a bit synchronizer, as TrackingLoops 7 does ([21c0907](https://github.com/JuliaGNSS/Tracking.jl/commit/21c0907df26f45793198395e1f2973e8ceb2dcd0))
* refactor!: call the chunk length the NCO update interval, and the chunk an NCO update span ([bc66bf1](https://github.com/JuliaGNSS/Tracking.jl/commit/bc66bf1102735b4f79dee204701a405a6b9e211a))
* refactor!: call the code-phase period and the band ids by one name each ([4c04e17](https://github.com/JuliaGNSS/Tracking.jl/commit/4c04e17c655302b64f014dfc7cab239a6c5e4528))
* refactor!: call the group selector group_key ([1d39345](https://github.com/JuliaGNSS/Tracking.jl/commit/1d393459853e6c5bffa52c1ab33828c698d258de))
* refactor!: call the per-band sample origin a sample index offset ([bfb429d](https://github.com/JuliaGNSS/Tracking.jl/commit/bfb429de077de4cf7efcf887448fceaff01e657b))
* refactor!: compute the carrier phase correction as calc_carrier_phase_correction ([1fa6ffa](https://github.com/JuliaGNSS/Tracking.jl/commit/1fa6ffa1656a8b99934a8ce324373b3db10551a7))
* refactor!: count code periods and integrations as TrackingLoops 7 does ([3555d5c](https://github.com/JuliaGNSS/Tracking.jl/commit/3555d5c2259946ff522a6bdb483cea8ba238f053))
* refactor!: drop the BandMeasurement accessors ([517a285](https://github.com/JuliaGNSS/Tracking.jl/commit/517a285fd45903d7efc6a3234ec84d8742ed9b7b))
* refactor!: drop what Tracking never varies or calls ([32d81ca](https://github.com/JuliaGNSS/Tracking.jl/commit/32d81cafdb19ac3468d6a61fbd5fa6e7d5656a56))
* refactor!: export only the names a caller writes ([70d12e5](https://github.com/JuliaGNSS/Tracking.jl/commit/70d12e5412a03e53ed211aedc645c014e8e65411))
* refactor!: get a TrackedSat as a tracked sat ([70a20e1](https://github.com/JuliaGNSS/Tracking.jl/commit/70a20e1dd039f1c6caa01173abba2166323939f5))
* refactor!: hand a band's samples to track as BandSamples ([67df065](https://github.com/JuliaGNSS/Tracking.jl/commit/67df065c579947f7aec1afe0df24d469b569d219))
* refactor!: name the tracking loop and its loop state as TrackingLoops 7 does ([2a0ef36](https://github.com/JuliaGNSS/Tracking.jl/commit/2a0ef36c01fc6da84e0b1a6f3424a2535beef407))
* refactor!: pass sample positions as indices and spans as ranges ([9fcb41f](https://github.com/JuliaGNSS/Tracking.jl/commit/9fcb41fbbed97971d3ba7047a5e645b9f433d520))
* refactor!: read the latest integration as TrackingLoops 7 does ([45f9157](https://github.com/JuliaGNSS/Tracking.jl/commit/45f91576942c39d60f021f3ee2327156c080c48e))
* refactor!: seed a tracking loop only through TrackingLoops' init_loop_state ([4fb5da5](https://github.com/JuliaGNSS/Tracking.jl/commit/4fb5da5c35ba584ff81088e40a0286dbee98edee))
* refactor(dc)!: call the Int16 peak amplitude, the two-bit threshold and the strip-mine block length by name ([ba0a9aa](https://github.com/JuliaGNSS/Tracking.jl/commit/ba0a9aa42017f84a65ba3af730b7b17951c26627)), closes [#168](https://github.com/JuliaGNSS/Tracking.jl/issues/168)
* refactor(dc)!: run any backend multi-threaded with threaded = true ([8ceb058](https://github.com/JuliaGNSS/Tracking.jl/commit/8ceb0580bf8a84f8868082da9c493fa4191594fc))
* refactor(track)!: build a TrackState from its tracked satellites alone ([e05a2a4](https://github.com/JuliaGNSS/Tracking.jl/commit/e05a2a49519406bbc547fd80957c30d1d29ab652))
* refactor(track)!: rename reset_loop_filters! to reinit_loop_states! ([509e17b](https://github.com/JuliaGNSS/Tracking.jl/commit/509e17bfb5988a3625ffc89da71fb09d7c594dc4))


### Bug Fixes

* **sat:** shorten the integration-length error so a trimmed executable compiles ([c790977](https://github.com/JuliaGNSS/Tracking.jl/commit/c7909770d6d6055111d229fa298704a7989c7c48))


### Features

* **sat:** read a satellite's carrier-loop stage, phase lock and loop bandwidths ([338d968](https://github.com/JuliaGNSS/Tracking.jl/commit/338d96869f69ff6152dc8e27c7e7509751d6f665))
* **sat:** read a signal's bit polarity and code periods into the bit ([cb84f5c](https://github.com/JuliaGNSS/Tracking.jl/commit/cb84f5cb358463b39f29df7703cc5fbeedc2552f))
* **track:** re-export the navigation readers ([24362fb](https://github.com/JuliaGNSS/Tracking.jl/commit/24362fb8bf98db7796c8c13d4c56f9fb1371dbfd))
* **track:** read a TrackState's tracking loop and its vector-loop members ([d2466d1](https://github.com/JuliaGNSS/Tracking.jl/commit/d2466d1db2ca519f653d54293b04ede1f75856e6))


### BREAKING CHANGES

* SignalGroup has a fifth field and type parameter,
`signal_templates`, a tuple of one TrackedSignal per signal; code that
constructs a SignalGroup positionally passes it too, or uses
`SignalGroup(signals; ...)`, and code that names its type parameters adds
one. On a TrackState built from TrackedSats (`TrackState(sats)`),
`add_satellite!` with acquisition values now builds the satellite from the
first satellite's correlator bank, post-correlation filter, C/N₀ estimator
and preferred integration length instead of the signals' defaults. A custom
C/N₀ estimator needs a `Base.copy` method, which the TrackedSat, SignalGroup
and TrackState constructors and add_satellite! call (one without buffers
returns itself); one that add_satellite! builds satellites from also needs a
`TrackingLoops.reset_cn0_estimator!` method.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `TrackState(signal, tracked_sats; kwargs...)` is
`TrackState(tracked_sats; kwargs...)`: drop the signal argument. The keywords
(`tracking_loop`, `noise_estimators`, `sample_index_offsets`) are unchanged.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `TrackingLoops.init_loop_state(tracking_loop,
sat::TrackedSat)` is removed. A custom tracking loop defines
`TrackingLoops.init_loop_state(tracking_loop, driver_signal,
carrier_doppler, code_doppler)` instead, where `driver_signal` is the
satellite's first signal and the Dopplers are its handoff Dopplers.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `CPUThreadedDownconvertAndCorrelator`,
`Int16ThreadedDownconvertAndCorrelator`,
`OneBitThreadedDownconvertAndCorrelator` and
`TwoBitThreadedDownconvertAndCorrelator` are removed. Construct the
single-threaded type with `threaded = true` instead, e.g.
`CPUDownconvertAndCorrelator(; threaded = true)` or
`Int16DownconvertAndCorrelator(; max_sample_amplitude, threaded = true)`. The backends'
type parameters change accordingly: each now has a parameter for its
scratch, the last one for `Int16DownconvertAndCorrelator`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `Int16(Threaded)DownconvertAndCorrelator(max_meas)` is
`Int16(Threaded)DownconvertAndCorrelator(; max_sample_amplitude)`. The
`threshold` keyword and field of `TwoBit(Threaded)DownconvertAndCorrelator`
is `magnitude_threshold`. The `blk` keyword and field of
`Int16(Threaded)DownconvertAndCorrelator`,
`OneBit(Threaded)DownconvertAndCorrelator` and
`TwoBit(Threaded)DownconvertAndCorrelator` is `block_length`. The `steps`
keyword of `Int16(Threaded)DownconvertAndCorrelator` is removed: drop it,
as the table always has the default 64 steps.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* AbstractDownconvertAndCorrelator,
update_tracking_loop_on_new_sats, current_code_phase_period, TrackedSatDicts
and SignalGroups are no longer exported. They are unchanged and documented;
write Tracking.name, or import them by name.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `BandMeasurement` is `BandSamples`, and the alias
`BandMeasurements` is `Tracking.SamplesByBand`, which is not exported.
`BandMeasurement(samples, fs, intermediate_frequency)` is
`BandSamples(samples, fs; intermediate_frequency)`, and
`BandMeasurement(samples; sampling_frequency, intermediate_frequency)` is
`BandSamples(samples, sampling_frequency; intermediate_frequency)`;
`BandSamples(samples, fs)` stays at an intermediate frequency of zero.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `get_last_fully_integrated_correlator`,
`get_last_fully_integrated_filtered_prompt`,
`get_last_fully_integrated_num_code_blocks` and
`get_last_fully_integrated_integration_time` are
`get_last_correlator_bank`, `get_last_filtered_prompt`,
`get_last_num_code_periods` and `get_last_coherent_integration_time`;
the coherent integration time is now in seconds (`s`) instead of `1/Hz`,
the same value, so code that strips the unit with `ustrip(Hz^-1, …)` reads
it with `ustrip(s, …)`. The TrackedSignal field and keyword
`last_fully_integrated_correlator` is `last_correlator_bank`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `get_sat_state` is `get_tracked_sat` and `get_sat_states`
is `get_tracked_sats`, with the same arguments. `Tracking.SatelliteDicts` is
`Tracking.TrackedSatDicts`. `src/sat_state.jl` is `src/tracked_sat.jl`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `get_integrated_samples` is `get_num_integrated_samples`
and the TrackedSignal field `integrated_samples` `num_integrated_samples`.
`get_preferred_num_code_blocks_to_integrate` and
`set_preferred_num_code_blocks_to_integrate!` are
`get_preferred_num_code_periods_to_integrate` and
`set_preferred_num_code_periods_to_integrate!`, and the
`preferred_num_code_blocks_to_integrate` keyword and field is
`preferred_num_code_periods_to_integrate`. The `num_prompts_for_cn0_estimation`
keyword of TrackedSignal and TrackedSat is removed: it only set the span of
the default C/N₀ estimator, now TrackingLoops' default_cn0_estimator(signal).
Pass the estimator instead:
`cn0_estimator = NoiseReferencedCN0Estimator(; num_averaged_integrations = n)`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `get_carrier_phase_correction(track_state, group, prn,
sampling_frequency)` is `calc_carrier_phase_correction(track_state, group,
prn)`, and on a single-group TrackState
`get_carrier_phase_correction(track_state, prn, sampling_frequency)` is
`calc_carrier_phase_correction(track_state, prn)`: drop the sampling
frequency. A call that still passes it reads its PRN as the group and its
sampling frequency as the PRN, and fails.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the TrackState keyword and field `sample_offsets` is
`sample_index_offsets`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `get_bit_buffer` is no longer exported. Read the bits and
the sync state with `get_soft_bits`, `get_num_bits` and
`is_bit_or_secondary_code_synced`, or call `Tracking.get_bit_synchronizer`,
as it is now named.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `reset_loop_filters!` is renamed to `reinit_loop_states!`,
with the same methods and behaviour: `reinit_loop_states!(track_state)`,
`reinit_loop_states!(track_state, group_key, prn)` and, for a single group,
`reinit_loop_states!(track_state, prn)`. Rename the calls.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the `doppler_estimator` keyword of TrackState and
TrackedSat and the TrackState field are `tracking_loop`. SignalGroup takes no
Doppler estimator any more: its keyword only shaped the group's satellite
type, which the TrackState fits to its own tracking loop, so set the
tracking loop on the TrackState. The `doppler_estimator_state` keyword and
TrackedSat field are `loop_state`, and `get_doppler_estimator_state` is
`get_loop_state`. The TrackedSignal
field `loop_state` is `post_correlation_state`.
`Tracking.update_estimator_on_handoff` is
`Tracking.update_tracking_loop_on_new_sats` and
`Tracking.estimate_dopplers_and_filter_prompt(!)` is
`Tracking.step_tracking_loops(!)`.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* get_samples, get_sampling_frequency and
get_intermediate_frequency are removed; read the BandMeasurement's
samples, sampling_frequency and intermediate_frequency fields instead.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* renamed, without deprecated aliases:
- get_signal_start_sample → get_next_sample_index, and the TrackedSat
  field and the keyword of the copy-with-changes constructor
  TrackedSat(sat; …) signal_start_sample → next_sample_index; the values
  are unchanged.
- The single-satellite Tracking.downconvert_and_correlate!(signal,
  samples, correlator_bank, code_replica, code_phase, carrier_phase,
  code_frequency, carrier_frequency, sampling_frequency, sample_range,
  prn) takes the span as one range where it took a start sample and a
  count: pass `start:(start + count - 1)`.
- A custom AbstractDownconvertAndCorrelator's hooks do the same:
  `_despread_one_signal!` and `_correlate_signals` take `sample_range`
  in place of the start sample and the sample count.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the `doppler_update_interval` keyword of `track` and
`track!` is `nco_update_interval`, with the same meaning and default.
The `chunk_duration` and `chunk_index` keywords of
`downconvert_and_correlate(!)` are `nco_update_interval` and
`nco_update_index`. The manual's "Chunked Doppler updates" section is
"NCO updates".

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the carrier phase is in cycles everywhere, and the change
is silent: nothing stops compiling, but values differ by a factor of 2π.
The `carrier_phase` keyword of the TrackedSat signal constructors and of
add_satellite!/add_satellite now takes cycles: divide radians by 2π.
get_carrier_phase now returns cycles (wrapped to [-0.5, 0.5) by tracking),
and get_carrier_phase_correction returns cycles: multiply by 2π where
radians are needed, and drop a `/ 2π` that turned them into cycles, e.g.
when building RINEX `L`. PositionVelocityTime.SignalObservation built from a
TrackedSat now carries cycles.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* the `group` keyword of add_satellite!, add_satellite,
remove_satellite! and remove_satellite, including their
AcquisitionResults methods, is now `group_key`: write
`add_satellite!(track_state; prn, group_key = :gps, …)` for
`group = :gps`. Positional group arguments are unaffected.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* Tracking.current_code_wrap is
Tracking.current_code_phase_period, and band_keys is get_band_ids.
Tracking.max_code_length is removed; take current_code_phase_period of
synced signals for the post-sync period.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* Tracking requires GNSSSignals 5, GNSSDecoder 6,
PositionVelocityTime 8, TrackingLoops 7 and Acquisition 4; see their release
notes for their own changes. The default Doppler estimator is TrackingLoops'
ScalarTrackingLoop(), the FLL-assisted PLL/DLL that
ConventionalAssistedPLLAndDLL was. A TrackedSat or signal group that gives
one signal id twice (GPS L1 C/A twice, say) throws an ArgumentError: track
each signal once per satellite. `has_bit_or_secondary_code_been_found` is
`is_bit_or_secondary_code_synced`. A custom estimator implements
TrackingLoops' `init_loop_state`, `reinit_loop_state` and
`step_loop!(estimator, state, post_correlation_state, nco_history,
application_sample_index)`, where it implemented `init_estimator_state`,
`reset_estimator_state` and `step_loop`. The TrackedSignal field `signal` is
gone: read it with `get_signal`. The last integration's time
(`get_last_fully_integrated_integration_time`) is its samples over the
sampling frequency, `NaN` before the first, and the C/N₀ estimate divides by
it. `PositionVelocityTime.SatelliteState(decoder, signal, sat_state)` is
`PositionVelocityTime.SignalObservation(decoder, signal, sat_state)`, and
`PositionVelocityTime.signal_groups(track_state, decoders)` and
`PositionVelocityTime.SignalGroup(group, decoders; signal)` are
`get_signal_observations(track_state, decoders)` and
`get_signal_observations(group, decoders; signal)`; the observation no
longer carries the satellite's carrier phase. `get_correlator` is
`get_correlator_bank`, `get_correlator_outputs` and
`append_correlator_output!` are `get_correlator_bank_outputs` and
`append_correlator_bank_output!`, and the re-exported `get_accumulators` is
`get_correlator_outputs`; the TrackedSignal fields `correlator` and
`correlator_outputs` are `correlator_bank` and `correlator_bank_outputs`,
and the `correlator` keyword of TrackedSignal and TrackedSat is
`correlator_bank`. TrackingLoops' `EarlyPromptLateCorrelator`,
`CorrelatorOutput` and `CorrelatorNoiseEstimator` are
`EarlyPromptLateCorrelatorBank`, `CorrelatorBankOutput` and
`CorrelatorNoiseDensityEstimator`; a post-correlation filter's `update`
returns the filter instead of updating it. Tracking.get_code_type is gone;
write GNSSSignals.get_code_type.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* calc_signal_samples_to_integrate is removed, with no
public replacement. It sized one signal's integration against the end of
the samples, which track and downconvert_and_correlate! do internally over
all of a satellite's signals; drop the call.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [11.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v11.1.0...v11.2.0) (2026-10-22)


### Features

* **track:** read the carrier phase correction of the vector loop ([035a7a3](https://github.com/JuliaGNSS/Tracking.jl/commit/035a7a32083625b13bab3532d47aa24a651c431d))

# [11.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v11.0.0...v11.1.0) (2026-10-21)


### Features

* **track:** support TrackingLoops 6 ([bc4a671](https://github.com/JuliaGNSS/Tracking.jl/commit/bc4a6710f37549da6d19a414fd00771d207b4ef0))

# [11.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v10.0.0...v11.0.0) (2026-10-14)


* feat(track)!: stage the carrier loop and read synced pilots four-quadrant, with TrackingLoops 5 ([b43e701](https://github.com/JuliaGNSS/Tracking.jl/commit/b43e70142fb011f488c3531dee3afb43227e1ef7))
* refactor(track)!: hold a signal's per-record state as TrackingLoops' SignalLoopState ([d764dc3](https://github.com/JuliaGNSS/Tracking.jl/commit/d764dc3e4cd936e848b078012843298d8fc97a00))


### BREAKING CHANGES

* Tracking requires TrackingLoops 5, and track! runs its
staged carrier loop. Instead of an FLL-assisted PLL at 18 Hz throughout,
the default loop pulls in at 50 Hz FLL-assisted and narrows to 18 Hz on
phase lock, and secondary-coded pilots (GPS L1C-P, L5Q, Galileo E1C,
E5a-Q, E5b-Q, E6-C, BeiDou B1C-P, B2a-Q) switch to the four-quadrant
discriminators once synced, so tracking results differ. For one PLL
bandwidth throughout, pass the same wide_carrier_loop_filter_bandwidth and
narrow_carrier_loop_filter_bandwidth to the estimator; the estimators'
carrier_loop_filter_bandwidth keyword and field are now
wide_carrier_loop_filter_bandwidth (see TrackingLoops' release notes).
reset_loop_filters! keeps the stage a satellite's carrier loop has
reached, as TrackingLoops' reset_estimator_state does; a satellite added
anew starts over. The pre-sync records of a dataless, secondary-coded
signal whose PRN's secondary chip 0 is negative are negated before they
are folded, so their filtered prompts (get_filtered_prompts,
get_last_fully_integrated_filtered_prompt) and
get_last_fully_integrated_correlator have the opposite sign until the
sync. Tracking's SatConventionalPLLAndDLL(sat::TrackedSat,
carrier_loop_filter, code_loop_filter; carrier_loop_filter_bandwidth,
code_loop_filter_bandwidth) is removed: build the state with
init_estimator_state(ConventionalPLLAndDLL(typeof(carrier_loop_filter),
typeof(code_loop_filter); wide_carrier_loop_filter_bandwidth,
narrow_carrier_loop_filter_bandwidth, fll_assist_loop_filter_bandwidth,
code_loop_filter_bandwidth), sat), whose bandwidths left out are the
satellite's first signal's, or replace a state's filters and bandwidths
with TrackingLoops' SatConventionalPLLAndDLL(state; carrier_loop_filter,
code_loop_filter, bandwidths). A custom AbstractDopplerEstimator now
receives records whose previous_prompt is zero across a change of carrier
phase polarity, and whose carrier_phase_polarity is the prompt's sign
where it is known.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* TrackedSignal's fields bit_buffer, cn0_estimator,
post_corr_filter, last_fully_integrated_filtered_prompt and
last_fully_integrated_num_code_blocks are replaced by one field
loop_state::TrackingLoops.SignalLoopState: read them with get_bit_buffer,
get_cn0_estimator, get_post_corr_filter,
get_last_fully_integrated_filtered_prompt and
get_last_fully_integrated_num_code_blocks, or from loop_state (its
last_filtered_prompt and last_num_code_blocks); the keyword constructor
TrackedSignal(t; ...) still takes them. Code calling TrackedSignal's
all-positional constructor passes (signal, integrated_samples, correlator,
last_fully_integrated_correlator, loop_state, filtered_prompts,
correlator_outputs, preferred_num_code_blocks_to_integrate).

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [10.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v9.0.0...v10.0.0) (2026-10-11)


* feat(track)!: step every record of a satellite through the estimator ([50347b5](https://github.com/JuliaGNSS/Tracking.jl/commit/50347b5fc56bae4489b23760617bf675c201416d)), closes [JuliaGNSS/TrackingLoops.jl#36](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/36)
* fix(track)!: track with the carrier loop's configured bandwidth from TrackingLoops 4 ([0f36e21](https://github.com/JuliaGNSS/Tracking.jl/commit/0f36e216627e5d7d8dbeb54446ef5c85ddf3600c)), closes [JuliaGNSS/TrackingLoops.jl#38](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/38)


### BREAKING CHANGES

* requires TrackingLoops 4. A custom estimator's `step_loop`
now also receives the passengers' records; one that steps its loop on every
record must tell the driver's apart (the shipped loops do, by the driver
`init_estimator_state` records). `SatConventionalPLLAndDLL(sat, ...)` records
the satellite's driver signal.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* tracking uses TrackingLoops 4, whose carrier loops have
the bandwidth they are configured with and default to a flat 18 Hz capped
at `0.09 / T_int`. Before, a loop's actual noise bandwidth was about
5–6× the configured one (about 100 Hz for the default 1 ms GPS L1 C/A
loop), and the default was `0.018 / T` divided by the number of
coherently integrated code blocks. The 1 ms loops are therefore about
5–6× narrower, with less thermal jitter but less dynamic tolerance and
slower settling: on a clean GPS L1 C/A signal the default
`ConventionalAssistedPLLAndDLL` still pulls in offsets up to the FLL's
±250 Hz, but takes about 1.1 s instead of 0.4 s, and
`ConventionalPLLAndDLL` without the FLL assist pulls in about 65 Hz
instead of 90 Hz. `default_carrier_loop_filter_bandwidth` returns
18 Hz for every signal, and an explicit carrier bandwidth is no longer
divided by the number of integrated blocks but capped. Code that set
`carrier_loop_filter_bandwidth`, or relied on the defaults, for a given
dynamic behaviour must re-tune it; to get approximately the previous loop
back, configure 85 Hz, e.g.
`ConventionalAssistedPLLAndDLL(; carrier_loop_filter_bandwidth = 85.0Hz)`.
`TrackingLoops.MAX_LOOP_BANDWIDTH_TIME_PRODUCT` is now
`MAX_CODE_LOOP_BANDWIDTH_TIME_PRODUCT`. See the TrackingLoops 4.0.0
release notes for the full migration.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>

# [9.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.3.2...v9.0.0) (2026-10-06)


* build!: require TrackingLoops 2 and drop Windows ([0d71e11](https://github.com/JuliaGNSS/Tracking.jl/commit/0d71e11fd07583ea1d0769bf9fd8903bbc5b77f8))
* feat!: export only this package's API and the functions that read it ([b1f34c0](https://github.com/JuliaGNSS/Tracking.jl/commit/b1f34c0f4cb0365b0069e044fd6c1cceb295c469))
* feat(track)!: drive any estimator that implements step_loop ([9801822](https://github.com/JuliaGNSS/Tracking.jl/commit/98018220439150727c8bd52a9b424aca702fefbf))
* feat(track)!: remove the vector PLL and DLL, which moved to TrackingLoops ([f84794c](https://github.com/JuliaGNSS/Tracking.jl/commit/f84794cb5216932f064839c8230907e8a783f2ec)), closes [JuliaGNSS/TrackingLoops.jl#3](https://github.com/JuliaGNSS/TrackingLoops.jl/issues/3)


### Features

* ask the track state for the estimator's navigation solution ([f8c68d3](https://github.com/JuliaGNSS/Tracking.jl/commit/f8c68d36618b91927dc9448b1a02a51df7c97168))
* hand the estimator records that name their satellite on one sample grid ([54b2e7e](https://github.com/JuliaGNSS/Tracking.jl/commit/54b2e7ebeccd5b77ec1847c1df687400942a95b5))
* **pvt:** hand tracked satellites to PositionVelocityTime from here ([b4d6790](https://github.com/JuliaGNSS/Tracking.jl/commit/b4d679029c1393baa2ae587db2964af2163081d9))
* **track:** keep each state's sample grid its own, and carry it into rebuilt ones ([dd9baac](https://github.com/JuliaGNSS/Tracking.jl/commit/dd9baac5acb72a4e499cdadb78348aa8637b9043))


### BREAKING CHANGES

* `estimate_dopplers_and_filter_prompt` and
`estimate_dopplers_and_filter_prompt!` now have a method for every
`TrackState{<:Any,<:AbstractDopplerEstimator}`. A custom estimator that
overrides them with an untyped second argument is now ambiguous with it.
Type the second argument as documented (`measurements::BandMeasurements`),
or drop the override and implement `TrackingLoops.step_loop` instead.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* Tracking no longer installs on Windows, because
TrackingLoops 2 depends on GNSSDecoder, whose Aff3ct dependency has no
Windows build. Linux and macOS are unaffected. Stay on Tracking 8 on
Windows.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* `VectorPLLAndDLL`, `SatVectorPLLAndDLL`, `enable_vt!`,
`disable_vt!`, `reset_code_discr_acc!`, `reset_carrier_discr_acc!`,
`mean_code_discr`, `mean_carrier_discr`, `set_code_freq_updates!` and
`set_carrier_freq_updates!` are removed, and `track!` no longer runs a
vector loop. TrackingLoops 2 provides vector tracking instead: its
`VectorPLLAndDLL(inner)` wraps a satellite's scalar loop, its
`enable_vector_tracking`, `disable_vector_tracking`, `set_vector_corrections`,
`reset_discriminator_accumulators`, `mean_code_discriminator` and
`mean_carrier_discriminator` act on one satellite's state, and its
`VectorTrackingState` / `update_navigation!` close the loops.
`reset_loop_filters!` no longer has a vector-loop case.

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
* Tracking no longer exports the TrackingLoops
configuration API or GNSSSignals' accessors. Add `using TrackingLoops`
(and `using GNSSSignals` where not already loaded) next to
`using Tracking`, or qualify the names. No longer exported from
Tracking:

- from TrackingLoops: `AbstractCN0Estimator`, `AbstractCorrelator`,
  `AbstractDopplerEstimator`, `AbstractNoiseEstimator`,
  `AbstractPostCorrFilter`, `CN0UpdateContext`,
  `ConventionalAssistedPLLAndDLL`, `ConventionalPLLAndDLL`,
  `CorrelatorNoiseEstimator`, `CorrelatorOutput`,
  `default_carrier_loop_filter_bandwidth`,
  `default_code_loop_filter_bandwidth`,
  `default_num_code_blocks_to_integrate`, `DefaultPostCorrFilter`,
  `EarlyPromptLateCorrelator`, `get_correlator_sample_shifts`,
  `get_default_correlator`, `get_early_late_sample_spacing`,
  `get_noise_density`, `get_num_accumulators`, `get_weights`,
  `init_estimator_state`, `max_num_code_blocks_to_integrate`,
  `MomentsCN0Estimator`, `NoCN0Estimator`, `noise_observation`,
  `noise_observation_from_correlator`, `noise_observation_from_samples`,
  `NoiseObservation`, `NoiseRefCN0Estimator`, `NumAccumulators`,
  `NumAnts`, `NWPRCN0Estimator`, `requires_noise_density`,
  `update_accumulator`, `update_noise!`,
  `VeryEarlyPromptLateCorrelator`;
- from GNSSSignals: `get_band_id`, `get_code_frequency`,
  `get_code_length`, `get_codes`, `get_modulation`,
  `get_secondary_code`.

Internals that moved to TrackingLoops are no longer reachable as
`Tracking.X`; use `TrackingLoops.X`, including for method overrides such
as `TrackingLoops.get_bit_edge_detection_confidence`.

Co-Authored-By: Claude Opus 5.5 (1M context) <noreply@anthropic.com>

## [8.3.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.3.1...v8.3.2) (2026-09-30)

No changes to the package. Replaces the accidental 9.0.0 release.

## [8.3.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.3.0...v8.3.1) (2026-09-21)


### Bug Fixes

* **bit_buffer:** resync when a record crosses the bit boundary ([9cec9b9](https://github.com/JuliaGNSS/Tracking.jl/commit/9cec9b960240576b59a8a120150908cc17a57bb0)), closes [#238](https://github.com/JuliaGNSS/Tracking.jl/issues/238)

# [8.3.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.2.0...v8.3.0) (2026-09-16)


### Features

* **signals:** track Galileo E5a-QP and pin the signal capability matrix ([562c095](https://github.com/JuliaGNSS/Tracking.jl/commit/562c095eb669e9231a45f4c074005ab1c24f57ec)), closes [#234](https://github.com/JuliaGNSS/Tracking.jl/issues/234) [#215](https://github.com/JuliaGNSS/Tracking.jl/issues/215) [#120](https://github.com/JuliaGNSS/Tracking.jl/issues/120) [#151](https://github.com/JuliaGNSS/Tracking.jl/issues/151) [#230](https://github.com/JuliaGNSS/Tracking.jl/issues/230) [#236](https://github.com/JuliaGNSS/Tracking.jl/issues/236)

# [8.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.1.0...v8.2.0) (2026-09-03)


### Bug Fixes

* precompile track! for Float64 sampling frequencies ([0f9b509](https://github.com/JuliaGNSS/Tracking.jl/commit/0f9b509f52c32f59bbc5ebd08bae61bfa4d6bf34))


### Features

* precompile every signal Tracking can track, not only GPS L1 C/A ([059348e](https://github.com/JuliaGNSS/Tracking.jl/commit/059348e2e0cdf738b679ffe078cb7108edc2284d)), closes [#234](https://github.com/JuliaGNSS/Tracking.jl/issues/234)
* precompile the common track! shapes ([cb49c62](https://github.com/JuliaGNSS/Tracking.jl/commit/cb49c62b7fcf4751432277a9268cf02e1072952a)), closes [GNSSReceiver.jl#107](https://github.com/GNSSReceiver.jl/issues/107)

# [8.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v8.0.0...v8.1.0) (2026-08-21)


### Features

* **signals:** move to GNSSSignals v4 and track its Galileo E5b/E6 and BeiDou signals ([d4d3e96](https://github.com/JuliaGNSS/Tracking.jl/commit/d4d3e966e2a5f74644e6d45892daf499ef7806d0))

# [8.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v7.0.0...v8.0.0) (2026-08-20)


* feat(cn0)!: measure an antenna array's noise as a spatial covariance ([a5ce50a](https://github.com/JuliaGNSS/Tracking.jl/commit/a5ce50afdf16b08b795cd1684dc52efc8026cca8))


### Features

* **cn0:** withhold a covariance until it spans its own dimensions ([548411d](https://github.com/JuliaGNSS/Tracking.jl/commit/548411d4f2817b86dacde5d354c3c5d4aaa2188a))


### BREAKING CHANGES

* `AbstractPostCorrFilter` no longer works as a callable. An
implementation must define `get_weights(filter, ::NumAnts{M})` returning its
combining weights — a `ComplexF64` at one antenna, an `SVector{M,ComplexF64}`
above — and must drop its call operator. A mean-of-antennas beamformer that was

    (::MyBeamformer)(x::AbstractVector) = sum(x) / length(x)
    (::MyBeamformer)(x) = x

becomes

    Tracking.get_weights(::MyBeamformer, ::NumAnts{1}) = 1.0 + 0.0im
    Tracking.get_weights(::MyBeamformer, ::NumAnts{M}) where {M} =
        SVector{M,ComplexF64}(ntuple(_ -> 1 / M + 0.0im, M))

`get_default_post_corr_filter` is removed; it had no caller and its
multi-antenna method could never dispatch.

`CorrelatorNoiseEstimator` gained a `num_ants` keyword. `TrackState` provisions
it from each signal group automatically, but an explicitly-passed
`noise_estimators` whose antenna count disagrees with its group now throws an
`ArgumentError` at construction instead of silently measuring one column — pass
`CorrelatorNoiseEstimator(; num_ants = NumAnts(M))` to match the group.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>

# [7.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v6.0.3...v7.0.0) (2026-08-18)


* feat(cn0)!: make NoiseRefCN0Estimator the default ([7d331d8](https://github.com/JuliaGNSS/Tracking.jl/commit/7d331d8671ab5a3fca1c77d5041e32d8ba849d7a)), closes [#217](https://github.com/JuliaGNSS/Tracking.jl/issues/217)
* feat(cn0)!: measure the noise floor per band and add NoiseRefCN0Estimator ([decd94d](https://github.com/JuliaGNSS/Tracking.jl/commit/decd94d373d002fc1c196cea28768cb69203d66b)), closes [#217](https://github.com/JuliaGNSS/Tracking.jl/issues/217)


### Bug Fixes

* **bench:** drop the removed tracked-PRN argument from NoiseUpdateContext ([cbb501e](https://github.com/JuliaGNSS/Tracking.jl/commit/cbb501ec7a5f6542083293521f5497bad19f6b50))
* **cn0:** keep a NaN out of the measured noise reference's C/N₀ ([62af0e3](https://github.com/JuliaGNSS/Tracking.jl/commit/62af0e397e0b23f58890e2dafb1ed87dbc72e816))
* **cn0:** name a missing integration time instead of throwing a MethodError ([7d18c8f](https://github.com/JuliaGNSS/Tracking.jl/commit/7d18c8f4b67dded487ef546bd04c39fcaf5ac70a))
* **dc:** do not resolve the noise pass for a band the call brought no samples for ([2b8583a](https://github.com/JuliaGNSS/Tracking.jl/commit/2b8583a63807deeea744f1392a178a540c390f11))
* **noise:** stop dropping an observation whose number type is not Float64 ([5ab085c](https://github.com/JuliaGNSS/Tracking.jl/commit/5ab085cef3566bdf96241bf9c00787759c797576))


### Features

* **cn0:** measure the band noise from samples in CorrelatorNoiseEstimator ([bb3c088](https://github.com/JuliaGNSS/Tracking.jl/commit/bb3c088fe9aa0a3b809fc72cb31acf3b7eb253f9))


### Performance Improvements

* **cn0:** build the per-record CN0UpdateContext positionally ([b870e78](https://github.com/JuliaGNSS/Tracking.jl/commit/b870e783a5a764e69d2cf5b3b66a5a471ce5297b))
* **cn0:** make the noise window's read and append O(1) ([72b3031](https://github.com/JuliaGNSS/Tracking.jl/commit/72b30310b57884d12746ecd451af977bee90f9ee))
* **cn0:** run the noise despread inside the per-satellite parallel loop ([8f90139](https://github.com/JuliaGNSS/Tracking.jl/commit/8f901399a625fdbae87be1c693e192967c1cb9b0))
* **dc:** hand the parallel loop one box of noise descriptors, not copies ([5453a51](https://github.com/JuliaGNSS/Tracking.jl/commit/5453a5131384a3d71ae6e55ca4505ef4d59af0b0))
* **dc:** return the bit-wise kernels' tap sums as an SVector ([c06ecb6](https://github.com/JuliaGNSS/Tracking.jl/commit/c06ecb6c6f14a07faf0c1c993f41d657e9df6fae))


### Tests

* **cn0:** pin the ingest path's C/N₀ under the default estimator ([9106d27](https://github.com/JuliaGNSS/Tracking.jl/commit/9106d27f41b54a92aaa836e103c85de2e2501987))


### BREAKING CHANGES

* **cn0:** actually alters on that path was invisible to CI: with the
default estimator now noise-referenced, a producer that appends correlator
outputs and nothing else gets every C/N₀ update skipped and reports
`-Inf dB-Hz` forever.

Nothing on that path can tell you so — nothing throws, nothing returns an
error, and the one warning is `maxlog = 1` — which is exactly why it belongs in
an assertion rather than only in a docstring.

Two states, differing only in whether the producer feeds the second half of the
contract: the starved one is pinned at `-Inf dB-Hz` with an empty ring, and the
fed one is pinned at the exact figure its prompt power and density imply. The
pair also makes a future move of `default_cn0_estimator` show up here as a
behaviour change instead of as silence.

The existing testsets already used explicit `NoiseRefCN0Estimator()` instances,
so they would have passed unchanged had the default been reverted.

Co-Authored-By: Claude Opus 5 <noreply@anthropic.com>
* `default_cn0_estimator` now returns a `NoiseRefCN0Estimator`,
so every `TrackedSignal` built without an explicit `cn0_estimator` changes
estimator, and its band is provisioned a `CorrelatorNoiseEstimator` that
`track!` fills from the samples. Sample-driven callers need no change and get a
better estimate. Callers that feed **externally supplied correlator outputs**
and cannot supply a noise observation must now pass
`cn0_estimator = NWPRCN0Estimator(signal)` explicitly, or their C/N₀ will read
`-Inf dB-Hz` (with a warning naming the fix) — see `default_cn0_estimator`.

An unmeasured estimator now reports `-Inf dB-Hz` rather than `0.0 dB-Hz`,
matching the house convention that a missing estimate is never a finite number a
lock detector might clear.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>
* `TrackState` gains a third field, `noise_estimators`, and a
third type parameter. Code that constructs it positionally
(`TrackState(groups, doppler_estimator)`) or that spells the type with two
parameters (`TrackState{G,DE}`) must be updated; every keyword constructor
gained a `noise_estimators = nothing` keyword that derives it, so the usual
construction paths are unaffected.

`CN0UpdateContext` gains two fields, `noise_density` and `integration_time`, and
two type parameters. A custom `AbstractCN0Estimator` dispatching on
`CN0UpdateContext{S,B}` must be respelled. The five-field positional constructor
and the convenience constructor both keep their current call shape by defaulting
the new fields, so an estimator that ignores them needs no change.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>

## [6.0.3](https://github.com/JuliaGNSS/Tracking.jl/compare/v6.0.2...v6.0.3) (2026-08-12)


### Bug Fixes

* **acq:** match acquisition signals by id, not by concrete type ([2ff62dc](https://github.com/JuliaGNSS/Tracking.jl/commit/2ff62dc26b2b4b66f5123ec4eb27eedc03fd0cd1))

## [6.0.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v6.0.1...v6.0.2) (2026-08-12)


### Bug Fixes

* **discriminators:** slope-normalize the VEML DLL discriminator to chips ([1e03559](https://github.com/JuliaGNSS/Tracking.jl/commit/1e035596990d4d8665b954ff05e9c9df55764f4b))

## [6.0.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v6.0.0...v6.0.1) (2026-08-05)


### Bug Fixes

* **ci:** serialize Documentation deploys to stop the tag/branch push race ([c60831b](https://github.com/JuliaGNSS/Tracking.jl/commit/c60831bf8eb2f779e33f24a56f4ed3438e7aef5d)), closes [#pages](https://github.com/JuliaGNSS/Tracking.jl/issues/pages)

# [6.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v5.1.1...v6.0.0) (2026-08-05)


* feat(cn0)!: default to NWPR and forward the navigation-bit state to the estimator ([56469e5](https://github.com/JuliaGNSS/Tracking.jl/commit/56469e5e09fa1e0060d372e649278b8548927f77))
* feat(cn0)!: make the CN0 estimator pluggable via a type parameter ([ed6c93f](https://github.com/JuliaGNSS/Tracking.jl/commit/ed6c93f32afd5162936dfe2bf59a77877893f94a))


### Bug Fixes

* **cn0:** cap NWPR's coherent window at the loop's coherence time ([b4c2fad](https://github.com/JuliaGNSS/Tracking.jl/commit/b4c2fad9c7f21094c8009bad3c0769d4e9733437))
* **cn0:** drop the buffered windows when a record outgrows its own window ([04e7cc3](https://github.com/JuliaGNSS/Tracking.jl/commit/04e7cc382968f6898f6e1ac5928b00c9a37a4efb))
* **cn0:** estimate the NWPR power ratio as ΣNBP/ΣWBP ([4e58670](https://github.com/JuliaGNSS/Tracking.jl/commit/4e5867082ee8c0f98b62cc8ecbceeea3b6a94fbe))
* **cn0:** keep a record spanning no whole code block out of the window ([772d688](https://github.com/JuliaGNSS/Tracking.jl/commit/772d688c7c872131f8f203db5eb66f96a7907da7))


### Features

* **cn0:** add NoCN0Estimator for signals that should not be measured ([21644a2](https://github.com/JuliaGNSS/Tracking.jl/commit/21644a26806807e7654a742c1b5900e14e3d8b6d))


### BREAKING CHANGES

* `estimate_cn0` now returns NWPR's estimate instead of the
moment ratio's, so its numbers change for every satellite — most visibly below
~30 dB-Hz, where it stops reporting the moment ratio's ~27.6 dB-Hz noise floor.
Two consequences for downstream code:

  - the value can be `-Inf dB-Hz` ("no detectable signal", the limit of the
    expression on noise). Thresholding needs no change; *averaging* the estimate
    does;
  - NWPR measures *coherent* C/N₀, so residual loop phase noise counts against
    it: with the conventional PLL at 1 ms records it reads ~1.5 dB low at a true
    35 dB-Hz and ~5 dB low at 25 dB-Hz.

Pass `cn0_estimator = MomentsCN0Estimator(num_prompts_for_cn0_estimation)` to
`TrackedSignal` / `TrackedSat` to keep the previous estimator, or
`NWPRCN0Estimator(; num_presync_narrowband_code_blocks = 0)` to use it only
until bit sync.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>
* `TrackedSignal` gained a fifth type parameter,
`TrackedSignal{Sig, B, C, PCF, CN0}`, holding the CN0 estimator type. Code that
spells the type out with exactly four parameters — e.g. a method signature
`f(::TrackedSignal{Sig,B,C,PCF})` used as a concrete type, or a stored
`Dictionary{Int, TrackedSat{Tuple{TrackedSignal{S,B,C,P}}, D}}` slot type — must
add the parameter or leave it off entirely (`TrackedSignal{Sig,B,C,PCF}` still
works as a `UnionAll` in dispatch position). Field access, the accessor ladder
(`get_cn0_estimator`, `estimate_cn0`, …) and all constructor calls are
unaffected.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>

## [5.1.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v5.1.0...v5.1.1) (2026-08-04)


### Bug Fixes

* **track:** advance the secondary-code anchor across a mid-fold sync ([0ddebe9](https://github.com/JuliaGNSS/Tracking.jl/commit/0ddebe9bc832600d3cb8d949ff873632c2aefc37)), closes [#219](https://github.com/JuliaGNSS/Tracking.jl/issues/219)
* **track:** credit pre-sync-correlated records to the bit accumulator ([d50be8a](https://github.com/JuliaGNSS/Tracking.jl/commit/d50be8abfa383300b0f6a278977d1e0f692b6ccf)), closes [#219](https://github.com/JuliaGNSS/Tracking.jl/issues/219)

# [5.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v5.0.0...v5.1.0) (2026-08-03)


### Features

* **sat_state:** expose the last record's integration time ([3573c45](https://github.com/JuliaGNSS/Tracking.jl/commit/3573c45c8c85f3ad9aaa653837a980b71fcb3207)), closes [JuliaGNSS/GNSSReceiver.jl#107](https://github.com/JuliaGNSS/GNSSReceiver.jl/issues/107)

# [5.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.4.0...v5.0.0) (2026-08-03)


* feat(bit_buffer)!: drop get_bits, soft bits are the only bit store ([4f0c508](https://github.com/JuliaGNSS/Tracking.jl/commit/4f0c5083def6257cd5a3a911e63ef9dea04a535b))
* feat(bit_buffer)!: store decoded bits as soft bits only, unbounded ([a86a561](https://github.com/JuliaGNSS/Tracking.jl/commit/a86a561d6f7443228bc1f955cb35af4ead3f4ac6)), closes [GNSSReceiver.jl#107](https://github.com/GNSSReceiver.jl/issues/107)
* fix(cn0)!: divide by the record's real integration time, not one code period ([dc81782](https://github.com/JuliaGNSS/Tracking.jl/commit/dc8178286cd60d258c92628dac674f3b19632111)), closes [JuliaGNSS/GNSSReceiver.jl#107](https://github.com/JuliaGNSS/GNSSReceiver.jl/issues/107)


### BREAKING CHANGES

* the exported `get_bits` accessor is removed — on `BitBuffer`,
`TrackedSignal`, `TrackedSat` and `TrackState`. Read `get_soft_bits` and take
the sign instead: `soft_bit > 0` is the hard bit, and unlike `get_bits` it is
not capped at 128 bits. `get_num_bits` and `get_soft_bits` are unchanged. The
internal convenience constructor drops its two hard-bit arguments, becoming
`BitBuffer(code_block_buffer, code_block_buffer_length, found,
prompt_accumulator, prompt_accumulator_integrated_code_blocks[, soft_bits])`.

Co-Authored-By: Claude Opus 5 (1M context) <noreply@anthropic.com>
* `BitBuffer` loses its `buffer::UInt128` and `length::Int`
fields, so its internal positional constructor goes from eleven arguments to
nine. The type is not exported, but code that constructs it positionally or
reads those two fields must be updated — this repo's own
`benchmark/benchmarks.jl` did, and it carries per-layout shims precisely because
it is run against every revision.

The exported surface is unaffected: `get_bits` is bit-identical to the old packed
buffer for every history that previously did not throw (and now returns a value
where it used to throw past 128 bits), `get_num_bits` / `length` can no longer
disagree with `soft_bits`, `get_soft_bits` is unchanged, and the legacy 7-argument
`BitBuffer` constructor still works by synthesizing ±1 soft bits.

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>
* `TrackedSignal`, which is exported, gains a
`last_fully_integrated_num_code_blocks::Int` field, so constructing one
positionally takes one more argument. Code using the keyword constructor is
unaffected; code building `TrackedSignal`s positionally must be updated, as
this repo's own `test/sat_state.jl` was.

`estimate_cn0` also returns different numbers: any signal whose records span N
primary-code blocks now reads 10*log10(N) dB lower, which is the correction, but
downstream thresholds calibrated against the inflated figure need retuning.
Records of one code block — everything before bit sync, and the default
configuration — are unchanged.

# [4.4.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.3.0...v4.4.0) (2026-08-03)


### Features

* **track:** merge the VT membership managers into enable_vt! / disable_vt! ([f7ae64d](https://github.com/JuliaGNSS/Tracking.jl/commit/f7ae64d98870f4ee43669ceff6824f08c9952b3f))

# [4.3.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.2.0...v4.3.0) (2026-07-28)


### Features

* **track:** add VectorPLLAndDLL vector-tracking Doppler estimator ([79f25f8](https://github.com/JuliaGNSS/Tracking.jl/commit/79f25f8a6357ef57db4ba39606534fa72f1be216))

# [4.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.1.2...v4.2.0) (2026-07-28)


### Features

* **track:** soft-decision CFAR secondary-code detection ([59f2d53](https://github.com/JuliaGNSS/Tracking.jl/commit/59f2d53a9ddea99ec6c01a0e634ff3e9066b5695)), closes [#149](https://github.com/JuliaGNSS/Tracking.jl/issues/149)

## [4.1.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.1.1...v4.1.2) (2026-07-27)


### Performance Improvements

* **bit-buffer:** allocation-free Student-t quantile via Hill's algorithm ([ba57474](https://github.com/JuliaGNSS/Tracking.jl/commit/ba574743dbb1e298680aefc91f734737f8d0c5d6)), closes [#208](https://github.com/JuliaGNSS/Tracking.jl/issues/208) [#208](https://github.com/JuliaGNSS/Tracking.jl/issues/208)

## [4.1.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.1.0...v4.1.1) (2026-07-24)


### Bug Fixes

* **gpsl1ca:** Student-t small-sample threshold in CFAR bit-edge detector ([be7c2d8](https://github.com/JuliaGNSS/Tracking.jl/commit/be7c2d89d0d218c8280642c2642d14da6f21c011)), closes [#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124) [#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)

# [4.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v4.0.0...v4.1.0) (2026-07-24)


### Features

* **track:** external correlator-output ingest for FPGA offload ([#203](https://github.com/JuliaGNSS/Tracking.jl/issues/203)) ([8b03d86](https://github.com/JuliaGNSS/Tracking.jl/commit/8b03d86471e7a11e1b7a3371e3b6d4dea1accf31))

# [4.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.2.3...v4.0.0) (2026-07-23)


* feat(track)!: per-chunk Doppler update with collected correlator outputs ([bd27c16](https://github.com/JuliaGNSS/Tracking.jl/commit/bd27c163b8c74264ee821c8c67e41a4842f4db9f))


### Bug Fixes

* **track:** clear error for update_interval without time units; document buffer sharing ([aa85595](https://github.com/JuliaGNSS/Tracking.jl/commit/aa855950b8f7301832c9468550f9c8a2f661f512))
* **track:** keep records after a mid-fold sync out of the bit buffer ([47aace3](https://github.com/JuliaGNSS/Tracking.jl/commit/47aace3a5a3566404edc0fac6376f0a68518fbc8))
* **track:** scale loop bandwidth by the record's actual integration length ([c8d3caf](https://github.com/JuliaGNSS/Tracking.jl/commit/c8d3cafdf9d0b21544a8fa7dfc573bfedd9ab63d)), closes [#125](https://github.com/JuliaGNSS/Tracking.jl/issues/125)


### Documentation

* add AGENTS.md with commit-message and release conventions ([483de69](https://github.com/JuliaGNSS/Tracking.jl/commit/483de694cf6def8e1988c83b1b8929804453d51c))


### Features

* **track:** two-pass chunk restores per-completion NCO timing ([11996ac](https://github.com/JuliaGNSS/Tracking.jl/commit/11996ac98d0a6041101d2df60526280d0e975408))


### Performance Improvements

* **dc:** pack the bit-backend band sign planes once per track! call ([21db33f](https://github.com/JuliaGNSS/Tracking.jl/commit/21db33f5ae67357197e7c90ae335b6eccd70ef2d))
* **track:** merge the per-chunk residue pass into the next chunk's pass ([5d2ff87](https://github.com/JuliaGNSS/Tracking.jl/commit/5d2ff8793fbcd5fc131b7d32d887643ccc3302de))


### BREAKING CHANGES

* footer (it drives the major bump and the release
notes), and that CHANGELOG.md and Project.toml's version are generated
by CI (semantic-release) and must not be edited manually. Also notes
the pinned JuliaFormatter check.

Co-Authored-By: Claude Fable 5 <noreply@anthropic.com>
* Custom `AbstractDopplerEstimator` implementations must now
fold over each signal's `correlator_outputs` (a `Vector{CorrelatorOutput}`,
to be `empty!`-ed when consumed) instead of checking the removed
`TrackedSignal.is_integration_completed` flag and reading the live
correlator. `TrackedSignal` lost the `is_integration_completed` field and
gained `correlator_outputs`, so its positional constructor arity and
copy-constructor kwargs changed. A bare `downconvert_and_correlate(!)` call
now consumes the whole sample buffer, moving each completed accumulator into
`correlator_outputs` and leaving only the trailing partial integration in the
live correlator — previously one call advanced a single integration step
whose completed accumulator remained readable via `get_correlator`.

Co-Authored-By: Claude Opus 4.8 (1M context) <noreply@anthropic.com>

## [3.2.3](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.2.2...v3.2.3) (2026-07-22)


### Performance Improvements

* **dc:** pack the bit-backend band sign planes once per track! call ([c57c926](https://github.com/JuliaGNSS/Tracking.jl/commit/c57c926e4d0652da6337487c7b5f2cbdab0a1fa0))

## [3.2.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.2.1...v3.2.2) (2026-07-15)


### Bug Fixes

* combined pilot+data decode for quadrature signals (GPS L5, Galileo E5a) ([32f7178](https://github.com/JuliaGNSS/Tracking.jl/commit/32f71785482c40d343f88603c044f4a03c2b7561))

## [3.2.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.2.0...v3.2.1) (2026-07-08)


### Performance Improvements

* **bit-buffer:** fix pre-sync per-code-block allocation in _buffer_find_bit ([a892769](https://github.com/JuliaGNSS/Tracking.jl/commit/a8927694793220cc8f71bf4ba796e002987e7e0e))

# [3.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.1.1...v3.2.0) (2026-07-08)


### Bug Fixes

* **twobit:** keep the threaded band pack off Polyester's closure fallback ([f453bbf](https://github.com/JuliaGNSS/Tracking.jl/commit/f453bbfdef7d01f2be629f7b02529e1826b73404))


### Features

* **tracking:** two-bit downconvert + correlate on SinCosLUT's native 2-bit NCO ([732d61c](https://github.com/JuliaGNSS/Tracking.jl/commit/732d61cd758a5d5a9b2db7d42635447b711eabdb)), closes [#162](https://github.com/JuliaGNSS/Tracking.jl/issues/162) [#160](https://github.com/JuliaGNSS/Tracking.jl/issues/160)


### Performance Improvements

* **twobit:** NEON addp-tree lowering for the sign and magnitude masks ([213ece9](https://github.com/JuliaGNSS/Tracking.jl/commit/213ece9729dd10fa6b906fdb88f3abcea8dd8650))

## [3.1.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.1.0...v3.1.1) (2026-07-08)


### Performance Improvements

* **int16:** NEON SMLAL widening accumulate on aarch64 ([9394948](https://github.com/JuliaGNSS/Tracking.jl/commit/9394948975603e70bdb729aba89ea5823ccdf223))
* **onebit:** faster NEON sign-mask via addp tree on aarch64 ([dd3d599](https://github.com/JuliaGNSS/Tracking.jl/commit/dd3d5995f8137c1ea104eefdf7e03a3e08bafa9e))

# [3.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.0.2...v3.1.0) (2026-07-07)


### Bug Fixes

* **bench:** rebuild track! state per sample so the loop can't drift to NaN ([ca4f0d7](https://github.com/JuliaGNSS/Tracking.jl/commit/ca4f0d74c673af917f64bddaccd3e4949e1c484b))
* **onebit:** adapt to master's get_band_id + required Int16 max_meas ([50b86ff](https://github.com/JuliaGNSS/Tracking.jl/commit/50b86ff8cd5fda3b7ae3baf217d775633920e245))
* **onebit:** correct tap funnel shift for sample-shift offset ≥ 64 ([2f7998c](https://github.com/JuliaGNSS/Tracking.jl/commit/2f7998cf08d7ce503ef16c2470a05a7e2c40cbb1))
* **onebit:** gate on modulation, not code element type, to reject CBOC ([1e92533](https://github.com/JuliaGNSS/Tracking.jl/commit/1e92533a20dd1b1f63cfe88f16528075f2b5ec82))
* **onebit:** gate shared-measurement packing to >1 sat (no single-sat regression) ([0280dd7](https://github.com/JuliaGNSS/Tracking.jl/commit/0280dd7fa41eafcdfefb8b615b20e4190f9081ad)), closes [#1](https://github.com/JuliaGNSS/Tracking.jl/issues/1) [3/#4](https://github.com/JuliaGNSS/Tracking.jl/issues/4)


### Features

* one-bit (bit-wise) downconvert + correlate backend ([e5f3eaa](https://github.com/JuliaGNSS/Tracking.jl/commit/e5f3eaaafa695b6e10c83921716ebf42e87ca8ed)), closes [#69](https://github.com/JuliaGNSS/Tracking.jl/issues/69) [90/#69](https://github.com/JuliaGNSS/Tracking.jl/issues/69)
* **onebit:** dynamic (runtime tap-count) correlator support ([e84e3eb](https://github.com/JuliaGNSS/Tracking.jl/commit/e84e3eb5195f9a0731bbc74b6ffb94ffb15e2e95)), closes [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126)


### Performance Improvements

* **onebit:** multi-signal-per-sat carrier+measurement tile-share ([f7a329e](https://github.com/JuliaGNSS/Tracking.jl/commit/f7a329ef64f336a75be1c89a48fc968b4a627e44))
* **onebit:** pack measurement sign planes once per band, share across sats ([3b1f53b](https://github.com/JuliaGNSS/Tracking.jl/commit/3b1f53ba59d3803b904360fa6bbe671afcbf3235))
* **onebit:** real multi-signal-per-sat carrier+measurement tile-share ([0ec6722](https://github.com/JuliaGNSS/Tracking.jl/commit/0ec67225453c5d9614ab9a783102b502e050ee3a))
* **onebit:** SIMD VPOPCNTQ correlation + pack-once code plane ([21ad38d](https://github.com/JuliaGNSS/Tracking.jl/commit/21ad38d683b241391b818d2918d96b5fe511174d))

## [3.0.2](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.0.1...v3.0.2) (2026-07-07)


### Bug Fixes

* **int16:** require max_meas to size the carrier amplitude ([333ccd0](https://github.com/JuliaGNSS/Tracking.jl/commit/333ccd0b9b062254a5d42fe212528fcc3cbed092))

## [3.0.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v3.0.0...v3.0.1) (2026-07-07)


### Bug Fixes

* **int16:** normalize the Int8 carrier amplitude out of the correlator ([cfe553b](https://github.com/JuliaGNSS/Tracking.jl/commit/cfe553b0d68a034ba101193add4739c97e1a0f2d)), closes [#165](https://github.com/JuliaGNSS/Tracking.jl/issues/165)
* **normalize:** divide out code amplitude for multi-level CBOC codes ([96c008e](https://github.com/JuliaGNSS/Tracking.jl/commit/96c008e9357f9b5e92b8bb8918853fef94b43391))
* **normalize:** source code amplitude from GNSSSignals.get_code_amplitude ([0fba2ee](https://github.com/JuliaGNSS/Tracking.jl/commit/0fba2ee86009d5e1cc498d53fc03fc90f1d30294))

# [3.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v2.3.0...v3.0.0) (2026-07-06)


* feat(bands)!: key multi-band measurements by GNSSSignals.get_band_id ([3d9a984](https://github.com/JuliaGNSS/Tracking.jl/commit/3d9a9844bb7572953dfdc74c4e157d9050e8b5ff))


### BREAKING CHANGES

* multi-band `track`/`track!` measurement NamedTuples are
now keyed by `GNSSSignals.get_band_id` (`:L1`, `:L2`, `:L5`) instead of
Tracking's lowercase `band_key` (`:l1`, `:l2`, `:l5`). `Tracking.band_key`
is removed — use `GNSSSignals.get_band_id`. `band_keys` now returns the
capitalized ids.

Co-Authored-By: Claude Opus 4.8 <noreply@anthropic.com>

# [2.3.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v2.2.0...v2.3.0) (2026-07-06)


### Features

* **deps:** require GNSSSignals 3.3 and adopt its get_signal_id accessor ([823ba8b](https://github.com/JuliaGNSS/Tracking.jl/commit/823ba8b60ca71e9b7bf95bf407577daafe216a42))

# [2.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v2.1.0...v2.2.0) (2026-07-05)


### Features

* **signals:** support GPS L2CM/L2CL/L5Q and Galileo E1C/E5a ([8e03224](https://github.com/JuliaGNSS/Tracking.jl/commit/8e03224c1f7d1b8317530dc558faac15b3e7ab72))

# [2.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v2.0.1...v2.1.0) (2026-07-04)


### Bug Fixes

* **int16:** cap strip-mine block so single Int32 lane can't overflow ([#166](https://github.com/JuliaGNSS/Tracking.jl/issues/166)) ([76701a1](https://github.com/JuliaGNSS/Tracking.jl/commit/76701a1e24a59418e85444c3858314e39052e8a6))
* **int16:** reject `steps` that changes the carrier engine width ([#168](https://github.com/JuliaGNSS/Tracking.jl/issues/168)) ([79ceddb](https://github.com/JuliaGNSS/Tracking.jl/commit/79ceddb50f2766f7ddbdf47ee2405d913b69bc0b))
* **int16:** shrink strip-mine block on large-max_meas fallback to bound Int32 accumulator ([#167](https://github.com/JuliaGNSS/Tracking.jl/issues/167)) ([6b8f8cb](https://github.com/JuliaGNSS/Tracking.jl/commit/6b8f8cbd068a94fa71dccfcbd589b6b91d7b1145))
* **int16:** Val{W} barrier for dynamic fallback so W const-folds (no per-block alloc) ([62e858a](https://github.com/JuliaGNSS/Tracking.jl/commit/62e858aeb9613f091a626cf4b7c8caae9d6d6304))
* **int16:** validate blk kwarg at construction ([#169](https://github.com/JuliaGNSS/Tracking.jl/issues/169)) ([adb1bb4](https://github.com/JuliaGNSS/Tracking.jl/commit/adb1bb481158d37e81fe6815f967c9608e81e049))
* **int16:** widen block-flush accumulator to Int64 before horizontal sum ([#165](https://github.com/JuliaGNSS/Tracking.jl/issues/165)) ([3cf1c95](https://github.com/JuliaGNSS/Tracking.jl/commit/3cf1c95b95cff60148787220391fb45e6e6fde56))
* **test:** repin Acquisition to the reachable 2.6.0 release commit ([b4fcb22](https://github.com/JuliaGNSS/Tracking.jl/commit/b4fcb224f481685232d40ea9c767c99c44b62d36))


### Features

* **int16:** dynamic (runtime) correlator tap count (Phase 3) ([fd0cca2](https://github.com/JuliaGNSS/Tracking.jl/commit/fd0cca2657c2903b5cb1b8abf62c7d827b4a46e4)), closes [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126)
* **int16:** integer hybrid-blocked downconvert+correlate backend (Phases 0–2) ([028ef11](https://github.com/JuliaGNSS/Tracking.jl/commit/028ef11d741db74c2d0546e71609f77773f58e23)), closes [#90](https://github.com/JuliaGNSS/Tracking.jl/issues/90)
* **int16:** multi-signal-per-sat tile-share kernel ([b87e8ac](https://github.com/JuliaGNSS/Tracking.jl/commit/b87e8acf4f76da0af2d71a682ac070b795a17837))
* **int16:** multiple antenna channels (Phase 4) ([5cfb2d7](https://github.com/JuliaGNSS/Tracking.jl/commit/5cfb2d79c22c6befe31237253d3241fa16641ca2))
* **int16:** user-configurable measurement amplitude; fix CBOC Int32 overflow ([638bb61](https://github.com/JuliaGNSS/Tracking.jl/commit/638bb61ff4594dbf0ba8f9938faebea613405acc))


### Performance Improvements

* **int16:** make dynamic-shifts fallback scratch-reusing with per-block flush ([002a415](https://github.com/JuliaGNSS/Tracking.jl/commit/002a415a56a2846bd98acb57ceaded48bf410f99))
* **int16:** one-shot per-block code gen (alloc-free) — fixes low-OSR tie ([e1ee142](https://github.com/JuliaGNSS/Tracking.jl/commit/e1ee142351188f4bb0f623bfaab77196de215ab5))

## [2.0.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v2.0.0...v2.0.1) (2026-07-04)


### Bug Fixes

* **remove_satellite:** keep the satellite Dictionary hole-free so track! is safe ([#182](https://github.com/JuliaGNSS/Tracking.jl/issues/182)) ([f6c4c53](https://github.com/JuliaGNSS/Tracking.jl/commit/f6c4c53a55a690543a5c78481c9b1499be2f24d6))

# [2.0.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.5.0...v2.0.0) (2026-06-17)


* build(deps)!: bump to GNSSSignals v2 and update for renamed API ([de2acc9](https://github.com/JuliaGNSS/Tracking.jl/commit/de2acc9806dd649b35df91d547494b131f83956a))
* feat!: add allocation-free track! and TrackedSat wrapper ([8b9c634](https://github.com/JuliaGNSS/Tracking.jl/commit/8b9c634a3ebfeaec2682f11452b769bbc9e69d5d))
* feat!: add remove_satellite!/remove_satellite, drop filter_out_sats ([42e1f93](https://github.com/JuliaGNSS/Tracking.jl/commit/42e1f9395c45750712a0f4d07c2647d9902fef21))
* feat!: signals=(...) constructor; add_satellite!/add_satellite API ([910804b](https://github.com/JuliaGNSS/Tracking.jl/commit/910804baa0022f47357aebb9039dd7f6448ff9a7))
* feat(tracking)!: per-signal coherent integration length with auto-scaled loop bandwidth ([66ed6e3](https://github.com/JuliaGNSS/Tracking.jl/commit/66ed6e37ac0606fc6bb32937aaec010fc9255476))
* fix(tracking)!: infer or require group= in the by-hand add/remove API ([3bffef4](https://github.com/JuliaGNSS/Tracking.jl/commit/3bffef45b9725a17cf0a6567dcdd626488492c62))
* refactor!: cached per-thread scratch buffers, drop Bumper dep ([ec5b778](https://github.com/JuliaGNSS/Tracking.jl/commit/ec5b77849ee187941cfdfd3b7692666209764274))
* refactor!: drop prewarm! and unexport wrap_sats ([af1426a](https://github.com/JuliaGNSS/Tracking.jl/commit/af1426a1dd4b44ea3c7dc7c68fe76ac3775e723a))
* refactor!: drop Val(sampling_frequency) plumbing for GNSSSignals 1.0.3 ([018dd67](https://github.com/JuliaGNSS/Tracking.jl/commit/018dd67682798a7c4c1caeba885ccce592fb1e27)), closes [#52](https://github.com/JuliaGNSS/Tracking.jl/issues/52)
* refactor!: error on mismatched doppler_estimator type; drop silent reseed ([40b2240](https://github.com/JuliaGNSS/Tracking.jl/commit/40b22403b29a5aad3adb095d7f5b990aba59c7eb))
* refactor!: generalize TrackedSat.signals to Tuple{Vararg{TrackedSignal}} ([6894d56](https://github.com/JuliaGNSS/Tracking.jl/commit/6894d56ff4b464f709ac02772f1e41928d3a9c2f))
* refactor!: introduce TrackedSignal; flatten TrackedSat; drop TrackedSystem ([2943a81](https://github.com/JuliaGNSS/Tracking.jl/commit/2943a81abc04716cf19e2613a300556260b6d7a7))
* refactor!: remove CUDA extension ([c37b4cd](https://github.com/JuliaGNSS/Tracking.jl/commit/c37b4cdf2d25d56b27a9368e2f6d6677935be83b))
* refactor!: rename SystemSatsState → TrackedSystem (and consequents) ([de04101](https://github.com/JuliaGNSS/Tracking.jl/commit/de04101f3214d5fe55678f70069695b9ff3fdbed))


### Bug Fixes

* address accessor gaps, error messages, and review polish from [#113](https://github.com/JuliaGNSS/Tracking.jl/issues/113) ([#134](https://github.com/JuliaGNSS/Tracking.jl/issues/134)) ([c8fa8f8](https://github.com/JuliaGNSS/Tracking.jl/commit/c8fa8f8c4f9eae60efadeed2f87e813aa8e4b18e))
* **api:** settle public-API naming before v2 ([#132](https://github.com/JuliaGNSS/Tracking.jl/issues/132)) ([57b1c75](https://github.com/JuliaGNSS/Tracking.jl/commit/57b1c75956fff27f8124889cd2a082ba4ab5d98f)), closes [#113](https://github.com/JuliaGNSS/Tracking.jl/issues/113)
* **bench:** make benchmarks.jl portable across master/new constructor signatures ([f105c06](https://github.com/JuliaGNSS/Tracking.jl/commit/f105c0649c02ad2f9e57b2c9277f1f2a8661b177))
* **benchmark:** build per-signal-typed found BitBuffer in steady-state setup ([785cbdc](https://github.com/JuliaGNSS/Tracking.jl/commit/785cbdc3e605c2c311b708f6f4a83a77cd9e3d1c))
* **bit_buffer:** apply lock polarity to pre-sync recovered bits ([35c6c4f](https://github.com/JuliaGNSS/Tracking.jl/commit/35c6c4fda4b59b4f122434afac76144b23b52c02)), closes [#127](https://github.com/JuliaGNSS/Tracking.jl/issues/127)
* **bit_buffer:** clamp within-bin residual to keep CFAR variance real ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([0d62da8](https://github.com/JuliaGNSS/Tracking.jl/commit/0d62da8da6754c328b00ce5ae727fa207cfcdbfb)), closes [hi#SNR](https://github.com/hi/issues/SNR)
* **bit_buffer:** decode post-sync data bits at 1-block integration ([#125](https://github.com/JuliaGNSS/Tracking.jl/issues/125)) ([1949aab](https://github.com/JuliaGNSS/Tracking.jl/commit/1949aab80c60f06d6c86823a7aa2987c3aed3454))
* **bit_buffer:** hoist Acklam constants; drop version-fragile alloc test ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([f839449](https://github.com/JuliaGNSS/Tracking.jl/commit/f83944935fe6ba29e748f0173342950bc322f8b8))
* **bit_buffer:** reject/clamp non-divisor coherent-integration length ([a2519ac](https://github.com/JuliaGNSS/Tracking.jl/commit/a2519acb8b746c42372e08a020a082a85a15e776)), closes [#128](https://github.com/JuliaGNSS/Tracking.jl/issues/128)
* **bit_buffer:** Welford variance, confidence clamp, signal-agnostic soft bit-edge ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([7381cff](https://github.com/JuliaGNSS/Tracking.jl/commit/7381cff6b1b1a748089ba1ff6a6b74e2c8c58bf0))
* **ci:** docs, exports, and Julia 1.10 alloc-test gating ([3c70d4d](https://github.com/JuliaGNSS/Tracking.jl/commit/3c70d4dbbd688d8b0be3da195ca55b1eee5e4484))
* **code_phase:** widen wrap to one full symbol period post-sync ([14a4f63](https://github.com/JuliaGNSS/Tracking.jl/commit/14a4f637e20e361203e2ab62b2f2b2f03a8f1283))
* **correlator:** use narrow 0.1-chip DLL spacing for GPS L1C-D and L1C-P ([4a1b747](https://github.com/JuliaGNSS/Tracking.jl/commit/4a1b7473ef4e91fdaa90bebb0652f7e368f1fcc1))
* **docs:** add [@docs](https://github.com/docs) blocks for default_carrier/code_loop_filter_bandwidth ([398eaec](https://github.com/JuliaGNSS/Tracking.jl/commit/398eaec5c7187130d6161d237510d9d41e690892))
* **docs:** drop [@ref](https://github.com/ref) to internal ScratchBuffers from public docstrings ([9dc7985](https://github.com/JuliaGNSS/Tracking.jl/commit/9dc7985a96cc64eb0b4b6f1daefd70ab9537e133))
* **ext:** rename GPU kernel-launch helper, update GPU test for TrackedSat ([a531337](https://github.com/JuliaGNSS/Tracking.jl/commit/a5313378cf85ebc503b3032fb2698b28e198d268))
* **ext:** unwrap TrackedSat in GPUDownconvertAndCorrelator constructor ([72531f7](https://github.com/JuliaGNSS/Tracking.jl/commit/72531f72009d462673442e6c2d4f8ca3a2e71b8a))
* **galileo_e1b:** drop bit-edge search — symbol is aligned with primary code ([f99775f](https://github.com/JuliaGNSS/Tracking.jl/commit/f99775f5689966de6c7298bca9762b38cd2a243f))
* **gpsl1ca:** edge-lock the L1CA bit-sync detector ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([f660a28](https://github.com/JuliaGNSS/Tracking.jl/commit/f660a2837e4117cd5de2e7524c7403e48f59190c))
* **gpsl1ca:** replace L1CA bit-sync with soft-decision CFAR detector ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([fa7f783](https://github.com/JuliaGNSS/Tracking.jl/commit/fa7f78318c38004dd8779c8e80e37b4c6880bf1c)), closes [#138](https://github.com/JuliaGNSS/Tracking.jl/issues/138)
* **measurement:** promote frequency types and fix mixed-precision duration check ([b585f42](https://github.com/JuliaGNSS/Tracking.jl/commit/b585f42c6d30b7e571589a052a6e0737dd7230a2)), closes [#131](https://github.com/JuliaGNSS/Tracking.jl/issues/131)
* **sat_state:** detach Dictionary Indices in immutable slot-vector copy ([c9794e9](https://github.com/JuliaGNSS/Tracking.jl/commit/c9794e930ce4f7be95a0709554c39e1e2a4fc237)), closes [#123](https://github.com/JuliaGNSS/Tracking.jl/issues/123)
* **sat_state:** validate SignalGroup band/chip-rate and use lcm for code wrap ([f852045](https://github.com/JuliaGNSS/Tracking.jl/commit/f85204544d21c8bd353c656a628279f162363cff)), closes [#129](https://github.com/JuliaGNSS/Tracking.jl/issues/129)
* **test:** measure track! allocations from typed scope ([7d7c2d3](https://github.com/JuliaGNSS/Tracking.jl/commit/7d7c2d337d304ffd47c0bc425606f5ada13c4710))
* **tracking:** actionable error for bands without a band_key method ([9a2b5e2](https://github.com/JuliaGNSS/Tracking.jl/commit/9a2b5e206fff8c6ccfdf0fe5e7e33151b8d5e111))
* **tracking:** honor rebuilt estimator from add_satellite! handoff ([328a32b](https://github.com/JuliaGNSS/Tracking.jl/commit/328a32b0c64fd13f3152781bbf5f7ab8f4879b5e)), closes [#130](https://github.com/JuliaGNSS/Tracking.jl/issues/130)
* **tracking:** index code replica by absolute start_sample in tile-share kernel ([543cf10](https://github.com/JuliaGNSS/Tracking.jl/commit/543cf108852efc79e872678b01a55f8a36a8e939))
* **tracking:** index dynamic-shifts fused kernel by absolute start_sample; unify CPU per-signal path ([74206e1](https://github.com/JuliaGNSS/Tracking.jl/commit/74206e186970831107e82793b31f3116c902de8c)), closes [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126) [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126) [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126)
* **tracking:** make fused correlator width-independent ([#152](https://github.com/JuliaGNSS/Tracking.jl/issues/152)) ([300c397](https://github.com/JuliaGNSS/Tracking.jl/commit/300c397a24b368ea2b414840f9f82e51caf59036))
* **tracking:** preserve secondary-code phase in multi-block coherent integration ([cde8e53](https://github.com/JuliaGNSS/Tracking.jl/commit/cde8e539742a25eca1fcbc6c156d84b5c8698509))
* **tracking:** prevent deadlock when chunks are one code period ([#117](https://github.com/JuliaGNSS/Tracking.jl/issues/117)) ([83681d4](https://github.com/JuliaGNSS/Tracking.jl/commit/83681d493426b4bb0ea9a002161b329c31b18fec))
* **tracking:** reject ambiguous duplicate signal-type selector ([647eab3](https://github.com/JuliaGNSS/Tracking.jl/commit/647eab3ecd12379f3419cf9275ce5e9156d53916))
* **tracking:** throw a consistent KeyError from remove_satellite! ([d00d5f0](https://github.com/JuliaGNSS/Tracking.jl/commit/d00d5f04fbe0eb8e90ac2e627ca0da9c041a83ed))
* **tracking:** unify secondary-code sync into a phase-recovering rotation search ([d63bec7](https://github.com/JuliaGNSS/Tracking.jl/commit/d63bec704f1eb43d8155af508d98cbb12496af46))


### Features

* Acquisition-aware TrackState/add_satellite! constructors ([3ae9110](https://github.com/JuliaGNSS/Tracking.jl/commit/3ae9110ec8cf1875d68a07a360605d45e08483d3))
* **acquisition:** auto-route add_satellite! by signal type when group= omitted ([525f86d](https://github.com/JuliaGNSS/Tracking.jl/commit/525f86d7f2682ba70d2958111719ecdb8b502746))
* add update_estimator_on_handoff hook for shared estimator state ([8daba12](https://github.com/JuliaGNSS/Tracking.jl/commit/8daba1245cd81f8a9ef7b0d0f0c8642cf9d28d0e))
* **bit_buffer:** output soft bits alongside hard bits ([08c6602](https://github.com/JuliaGNSS/Tracking.jl/commit/08c6602526a272ffc49c7ee8b6b4f3a6e2e84ff9))
* **bit_buffer:** per-signal sync-search buffer width via trait ([f840c49](https://github.com/JuliaGNSS/Tracking.jl/commit/f840c494482ab780566235bf52cee45a22275c36))
* **bit_buffer:** user-adjustable sync tolerance via dispatch ([16baf56](https://github.com/JuliaGNSS/Tracking.jl/commit/16baf5675cb86a919862a6835ea5787e67c27e85))
* **galileo_e1b:** support GalileoE1B_BOC11 alongside GalileoE1B ([5f4feac](https://github.com/JuliaGNSS/Tracking.jl/commit/5f4feac4bf96ed426f79b85c26c596d5914b41ee)), closes [GNSSSignals.jl#59](https://github.com/GNSSSignals.jl/issues/59)
* GPSL1C_D/P signal support, per-signal loop-bandwidth defaults, doc fixes ([81c0e29](https://github.com/JuliaGNSS/Tracking.jl/commit/81c0e29644d9aca915f02fde9196e999ed26eaf0))
* multi-antenna support + antenna-outer correlate for tuple kernel ([a9e26fc](https://github.com/JuliaGNSS/Tracking.jl/commit/a9e26fcb2f6c56d9a7bda2456ef5b5625ae132b7))
* per-group NumAnts via SignalGroup entries + same-band agreement check ([efc0ed5](https://github.com/JuliaGNSS/Tracking.jl/commit/efc0ed5448c37b484d6b35e51a1f109612d3bf1f))
* per-signal accessors with integer or signal-type selector ([9fbd928](https://github.com/JuliaGNSS/Tracking.jl/commit/9fbd92857598ec9eebdf9f8e1a1ef37e7315a008))
* singular `signal` kwarg on TrackState for one-signal shortcut ([78afaa8](https://github.com/JuliaGNSS/Tracking.jl/commit/78afaa8a95af96d63a95210531761574958acc7d))
* **sync:** Hamming tolerance on bit-edge / NH10 detectors ([abe8053](https://github.com/JuliaGNSS/Tracking.jl/commit/abe8053a2e56b9883fb03d7741a1e53d39832e66))
* **sync:** L1C-D one-symbol-per-block sync (trivial) ([9e8add5](https://github.com/JuliaGNSS/Tracking.jl/commit/9e8add59801c21372e82e21e38cb7011c330c9db))
* **sync:** L1C-P 1800-chip overlay-code phase search ([33439d3](https://github.com/JuliaGNSS/Tracking.jl/commit/33439d36a38be686b5671f141d15ed340239fafa))
* **tracking:** add reset_loop_filters! for clean integration-length handoff ([0bb7965](https://github.com/JuliaGNSS/Tracking.jl/commit/0bb796513f9170768e3f66c2368137166243f517))
* **tracking:** auto-size loop bandwidth per estimator-driver signal ([5556104](https://github.com/JuliaGNSS/Tracking.jl/commit/5556104f3db64bb75573853d30eca3a707ac866b))
* **tracking:** immutable batch add_satellite for acquisition results ([d2adb2e](https://github.com/JuliaGNSS/Tracking.jl/commit/d2adb2e839b30c0b74594021a544fb5f88f132a4))


### Performance Improvements

* avoid Set allocations in _validate_measurements ([62627b8](https://github.com/JuliaGNSS/Tracking.jl/commit/62627b8a52f0ebaf0796343c2431fb58f0fa9751))
* **bit_buffer:** incremental O(L) soft bit-edge detector + drift-robust noise ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([0706462](https://github.com/JuliaGNSS/Tracking.jl/commit/070646211337d6775aa79238c713ea69cec9625e))
* **bit_buffer:** make the soft bit-edge detector allocation-free ([#124](https://github.com/JuliaGNSS/Tracking.jl/issues/124)) ([54ad9a4](https://github.com/JuliaGNSS/Tracking.jl/commit/54ad9a45a64eedb59238860217a28aee1c667dd8))
* **fused:** wire ScratchBuffers tile_re/tile_im through fused fallback ([c43d7c6](https://github.com/JuliaGNSS/Tracking.jl/commit/c43d7c6846b41d57fd9a752ffe091eb21067116d))
* **multi-system:** walk system tuple recursively, avoid boxing ([57cdcfb](https://github.com/JuliaGNSS/Tracking.jl/commit/57cdcfbc4f588b2680991b30d4b44a7268568ff8))
* **sat_state:** detach Dictionary Indices once at the track boundary, not per loop iteration ([c50e730](https://github.com/JuliaGNSS/Tracking.jl/commit/c50e730389fe70bc87c45b5f9f8dc59ad865e8a0)), closes [#123](https://github.com/JuliaGNSS/Tracking.jl/issues/123) [#123](https://github.com/JuliaGNSS/Tracking.jl/issues/123)
* tile-share fused kernel for multi-signal sats ([e0538ec](https://github.com/JuliaGNSS/Tracking.jl/commit/e0538ec8372d4addc627a5ff3818368a7bdfc2df))
* **track!:** eliminate per-call Core.Box allocation in bit_buffer ([1a32840](https://github.com/JuliaGNSS/Tracking.jl/commit/1a32840bc61bde24671d8e2975ea96184f57def2))
* **tracking:** keep dynamic fused kernel buffer-taking only to avoid benchmark regression ([6d4e903](https://github.com/JuliaGNSS/Tracking.jl/commit/6d4e9031de9ae97c7723c99178d7972b626b356f)), closes [#126](https://github.com/JuliaGNSS/Tracking.jl/issues/126)
* tuple-recursive antenna-shape validation to keep track! alloc-free ([0f438a1](https://github.com/JuliaGNSS/Tracking.jl/commit/0f438a17ed9f13f366e1cb36e627b43e8966019d))


### BREAKING CHANGES

* the keyword add/remove API no longer assumes a `:default`
group; multi-group TrackStates must pass `group=` explicitly (previously a
raw KeyError) and single named groups are now inferred.

Co-Authored-By: Claude Opus 4.8 <noreply@anthropic.com>
* `track` / `track!` no longer accept a
`preferred_num_code_blocks_to_integrate` keyword, and the internal
`downconvert_and_correlate[!]` / `estimate_dopplers_and_filter_prompt[!]`
signatures drop the trailing parameter — custom `AbstractDopplerEstimator`
implementations of `estimate_dopplers_and_filter_prompt[!]` must drop it too
and read each signal's field instead. Configure integration length via
`set_preferred_num_code_blocks_to_integrate!` (or the `TrackedSignal`
constructor kwarg) before tracking.

The conventional PLL/DLL estimator auto-scales each signal's effective loop
bandwidth by `1/N` for its integration length `N`, holding the loop's `BL·Δt`
stability product at its one-primary-period value. The configured bandwidth is
a per-primary-period reference; longer coherent integration (e.g. L5I 10 ms)
stays stable with no manual bandwidth change. For N=1 it divides by 1 and is
bit-identical.

Also scopes the secondary-/overlay-aware code-replica + integration-window wrap
to multi-block integration only (`num_blocks > 1`); a single block keeps the
primary-only replica so the per-block secondary sign stays handled by the bit
buffer — restoring bit-identical N=1 behavior and fixing the GPS L5I
secondary-code phase-recovery test that the unscoped wrap perturbed.

Full test suite (incl. Aqua) passes. Verified on a real GPS L5I capture:
per-signal mixed lengths (PRN 1 at 10 ms, others at 1 ms) and a staged
1 ms->10 ms promotion both reach full coherent gain with no manual tuning.

Co-Authored-By: Claude Opus 4.8 (1M context) <noreply@anthropic.com>
* TrackedSat instances must be constructed with the
same doppler_estimator that the TrackState (or merge_sats target) uses.
Code that built sats with the default estimator and then passed them to
a TrackState with a custom estimator must now thread the estimator
through both calls explicitly. The keyword `add_satellite!(; prn, …)`
form is unaffected.
* filter_out_sats is removed. Use remove_satellite! (or
remove_satellite) instead. The new API takes one PRN at a time; for
batched removal, loop over the PRN list.
* `TrackState` now has three type parameters
(`{S, SG, DE}`) instead of two; external callers writing
`TrackState{S, DE}` type annotations must update them. The
`get_tracked_system` accessor was already removed in an earlier commit.
* `_update_tracked_sat_correlator`,
`_update_tracked_sat_doppler`, and `update` no longer accept a positional
`system` argument; the per-signal system is recovered from each
TrackedSignal's `.signal` field.
* SatState, TrackedSystem, get_tracked_system, and the
old wrapper-shape TrackedSat are gone. Callers that built SatState
directly must use `TrackedSat(signal, prn, code_phase, carrier_doppler;
doppler_estimator = ...)` instead. Code that read `sat.sat_state.x` or
`sat.estimator_state.y` now reads `sat.x` and `sat.doppler_estimator_state.y`
respectively.
* Tracking.jl no longer supports GNSSSignals v1 or
earlier. Downstream users must update their own signal-type names
and AbstractGNSS uses to match the new API.
* GPU tracking via TrackingCUDAExt is no longer
available. Use the CPU path for now; KernelAbstractions-based GPU
support will land in a follow-up.
* `SystemSatsState` is renamed to `TrackedSystem`.
Code that imports `Tracking.SystemSatsState` or constructs it
directly must update the symbol name.
* `MultipleSystemSatsState` is renamed to
`TrackedSystems`. Custom estimators with method signatures
constraining `MultipleSystemSatsState` need to update to
`TrackedSystems`.
* `get_system_sats_state` is renamed to
`get_tracked_system`. External callers must update.
* `TrackState`'s field
`multiple_system_sats_state::S` is renamed to `tracked_systems::S`.
The keyword argument on `TrackState(track_state; ...)` is also
renamed accordingly. Code that reaches into
`track_state.multiple_system_sats_state` directly must update
to `track_state.tracked_systems`.
* `MultipleSystemType` is no longer exported (and
the alias is gone from the source). The GPU extension inlines the
single use site.

Co-Authored-By: Claude Opus 4.7 (1M context) <noreply@anthropic.com>
* `CPUDownconvertAndCorrelator` lost its `{B}` type
parameter and `buffer` field. The constructor still works as
`CPUDownconvertAndCorrelator()` (zero-arg), but external code that
matched on `CPUDownconvertAndCorrelator{B}` or read
`.buffer::SlabBuffer` will break.
* `CPUThreadedDownconvertAndCorrelator` lost its
`buffers::Vector{SlabBuffer}` field; the new field is
`buffers::Matrix{Vector{UInt8}}`. External code that read the
`buffers` field directly will need to adapt.
* `Bumper` is no longer a dependency. Code that relied
on Tracking re-exporting Bumper symbols (none did, but listed for
completeness) needs to import Bumper directly.

Co-Authored-By: Claude Opus 4.7 (1M context) <noreply@anthropic.com>
* `prewarm!` is removed from the public API. Callers
should drop the `prewarm!(track_state, ...)` line from their setup;
the single-iteration warmup now happens automatically on the first
`track!` call.
* `wrap_sats` is no longer exported. Users who need
it (rare — the standard path is `SystemSatsState(estimator, system,
sats)`) must qualify as `Tracking.wrap_sats`.

Co-Authored-By: Claude Opus 4.7 (1M context) <noreply@anthropic.com>
* `CPUDownconvertAndCorrelator` and
`CPUThreadedDownconvertAndCorrelator` no longer have an `MESF` type
parameter and their constructors no longer accept
`Val(sampling_frequency)`. Replace
`CPUDownconvertAndCorrelator(Val(sampling_frequency))` with
`CPUDownconvertAndCorrelator()` (and likewise for the threaded
variant).
* The 13-arg single-sat `downconvert_and_correlate!`
and `gen_code_replica!` no longer accept the trailing
`maximum_expected_sampling_frequency::Val` argument. Callers must
drop it.
* `GNSSSignals` compat is tightened to `"1.0.3"`.
Downstream packages that pin `GNSSSignals 0.17.x` cannot use this
release of Tracking.

Co-Authored-By: Claude Opus 4.7 (1M context) <noreply@anthropic.com>
* `SystemSatsState`'s value type changed from
`SatState` to `TrackedSat`. Code that built a `SystemSatsState` from
a raw `Dictionary{I, SatState}` directly must now wrap each entry in
a `TrackedSat`, e.g. via `SystemSatsState(estimator, system, sats)`
or `wrap_sats(estimator, sats)`. External callers that go through
`merge_sats`, `filter_out_sats`, `get_sat_state`, etc. are
unaffected.
* `get_sat_states(track_state)` and
`get_sat_states(track_state, system_idx)` now return
`Dictionary{I, TrackedSat}` instead of `Dictionary{I, SatState}`.
Callers iterating these dictionaries must read `.sat_state` to reach
the underlying `SatState` (or use the new `get_sat_state(track_state,
prn)` accessor, which unwraps).
* `AbstractDopplerEstimator` lost its `{N, I}` type
parameters. Custom estimators declared as `MyEstimator <:
AbstractDopplerEstimator{N, I}` must drop the parameters.
* `ConventionalPLLAndDLL` and
`ConventionalAssistedPLLAndDLL` constructors no longer take a
`multiple_system_sats_state` positional argument. The estimator is
now config-only:

    # before
    ConventionalPLLAndDLL((system_sats_state,);
        carrier_loop_filter_bandwidth = 18.0Hz)

    # after
    ConventionalPLLAndDLL(;
        carrier_loop_filter_bandwidth = 18.0Hz)

Per-satellite estimator state is built lazily via
`init_estimator_state(estimator, sat_state)` when a sat enters the
track set, and lives inside its `TrackedSat` wrapper.
* `track_state.doppler_estimator.states` field is
removed. Per-satellite estimator state now lives on
`tracked_sat.estimator_state` for each `TrackedSat` in
`SystemSatsState.states`. Use the new `get_estimator_state` accessor
(`get_estimator_state(track_state, prn)`) to read it.

Co-Authored-By: Claude Opus 4.7 (1M context) <noreply@anthropic.com>

# [1.5.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.4.0...v1.5.0) (2026-04-30)

### Features

  - **deps:** support Acquisition v2 ([f58ee8e](https://github.com/JuliaGNSS/Tracking.jl/commit/f58ee8eae23f420dda224a88a96eea1eacdef4c3))

# [1.4.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.3.0...v1.4.0) (2026-04-27)

### Features

  - **pll_and_dll:** support per-satellite loop filter bandwidths ([5e4a9d3](https://github.com/JuliaGNSS/Tracking.jl/commit/5e4a9d32d1723be5783450832b5dc610a54f9508))

# [1.3.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.2.1...v1.3.0) (2026-04-27)

### Features

  - collect filtered prompt per correlation in SatState ([8a086b7](https://github.com/JuliaGNSS/Tracking.jl/commit/8a086b77c2f96eaf4727eb93a6047a2bb816d528))

## [1.2.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.2.0...v1.2.1) (2026-03-25)

### Bug Fixes

  - use Threads.maxthreadid() instead of Threads.nthreads() ([1f7d104](https://github.com/JuliaGNSS/Tracking.jl/commit/1f7d104f706439c17757ab7b8e14f1b9059249ff))

# [1.2.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.1.1...v1.2.0) (2026-03-25)

### Bug Fixes

  - remove objectid-based system lookup in CPUThreadedDownconvertAndCorrelator ([e4fa722](https://github.com/JuliaGNSS/Tracking.jl/commit/e4fa722487cd7e750c65dde1cc4ec1207e7975ee))

### Features

  - add CPUThreadedDownconvertAndCorrelator struct and constructor ([0b6ca67](https://github.com/JuliaGNSS/Tracking.jl/commit/0b6ca676ec0e74aaaa831255d1eb20a79db21387))
  - default to CPUThreadedDownconvertAndCorrelator in track() ([bd66b92](https://github.com/JuliaGNSS/Tracking.jl/commit/bd66b9242f3acd90591fd574a4634a573934e0cc))

### Performance Improvements

  - use Polyester [@batch](https://github.com/batch) instead of Threads.[@threads](https://github.com/threads) and update benchmarks ([01e190f](https://github.com/JuliaGNSS/Tracking.jl/commit/01e190f307b3bf371402f33d79ef952ab538ba59))

## [1.1.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.1.0...v1.1.1) (2026-03-25)

### Bug Fixes

  - drop conventional_pll_and_dll.jl change (no alloc reduction) ([6c84e3b](https://github.com/JuliaGNSS/Tracking.jl/commit/6c84e3bf91d761f1f97e7df7557506340b2dd339))

### Performance Improvements

  - reduce allocations in estimate_dopplers_and_filter_prompt ([894f3db](https://github.com/JuliaGNSS/Tracking.jl/commit/894f3db7357da705ec9db1e3f8675f4bf5c27560))
  - use map_unzip to avoid intermediate Dictionary in estimate_dopplers ([7137bd7](https://github.com/JuliaGNSS/Tracking.jl/commit/7137bd7c9414a8a84d811d39b1dfaf7a91c72278))

# [1.1.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.0.1...v1.1.0) (2026-03-21)

### Bug Fixes

  - compute SIMD width at [@generated](https://github.com/generated) time, not runtime ([2caba06](https://github.com/JuliaGNSS/Tracking.jl/commit/2caba0611e89cd39f406ceaa9535d53e38a1d26a))
  - use extension test path for v1.10 Buildkite step ([827e608](https://github.com/JuliaGNSS/Tracking.jl/commit/827e6085e0c6b80d4dd3266517e75ed52f5b6181))

### Features

  - add fused downconvert + correlate SIMD kernel ([960e472](https://github.com/JuliaGNSS/Tracking.jl/commit/960e4727fe5f6a90daab29ea46a3318aebe6a5b8))
  - fused carrier gen + downconvert with [@generated](https://github.com/generated) NumAnts unrolling ([9866a33](https://github.com/JuliaGNSS/Tracking.jl/commit/9866a33b50872d5a4236475ee61f6c2ea272f9f4))
  - restore VectorizationBase for optimal SIMD width detection ([23ff237](https://github.com/JuliaGNSS/Tracking.jl/commit/23ff2377136c1265f02e829ef7e6e65df161efd8))

### Performance Improvements

  - fix AVX-512 heap allocations in SIMD helpers ([2bf3ceb](https://github.com/JuliaGNSS/Tracking.jl/commit/2bf3ceb0e87821027409955e1883c12814663036))
  - optimize fused downconvert+correlate kernel ([a6a6213](https://github.com/JuliaGNSS/Tracking.jl/commit/a6a6213555ac0cfcd06b3b7bc0c8528127180bf9))

### Reverts

  - remove .codecov.yml, coverage fixed in test instead ([481047c](https://github.com/JuliaGNSS/Tracking.jl/commit/481047c939ec43a6520be60fbb9d5c71bc4585b1))

## [1.0.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v1.0.0...v1.0.1) (2026-02-25)

### Bug Fixes

  - correct DLL discriminator normalization and update docstrings ([bb9fa6f](https://github.com/JuliaGNSS/Tracking.jl/commit/bb9fa6ff7e1dd716548e5e9ea49e0df9dd8a5b16))

# [0.18.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.17.1...v0.18.0) (2026-01-11)

### Features

  - add type-stable loop filter selection for ConventionalPLLAndDLL ([18f3bc2](https://github.com/JuliaGNSS/Tracking.jl/commit/18f3bc2a5cd714fdbff1623e05bf4a84b8974277))

## [0.17.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.17.0...v0.17.1) (2025-12-20)

### Bug Fixes

  - initial fll discriminator ([3eb5a13](https://github.com/JuliaGNSS/Tracking.jl/commit/3eb5a13decd952e72685bac4e0b799fbd0a7977b))

# [0.17.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.16.1...v0.17.0) (2025-12-19)

### Bug Fixes

  - added missing imports for fll discriminator test ([8242dab](https://github.com/JuliaGNSS/Tracking.jl/commit/8242dab6840f3f95f19683a5c7ce0f34b4eaca7a))
  - correct units in fll discriminator test ([1b19ed1](https://github.com/JuliaGNSS/Tracking.jl/commit/1b19ed182faca872c81f84b1250586cda3f09ffd))
  - simplify fll discriminator ([51ba424](https://github.com/JuliaGNSS/Tracking.jl/commit/51ba424ac1295ee6ce0dd6febc6fab9cbe16d5da))
  - simplify units of fll discriminator ([28dfa8f](https://github.com/JuliaGNSS/Tracking.jl/commit/28dfa8f04cdc607098e69d5e54d7507dc4570eae))

### Features

  - fll discriminator ([b9b7124](https://github.com/JuliaGNSS/Tracking.jl/commit/b9b7124af03f1a5626330eed882f934a0d46d156))

## [0.16.1](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.16.0...v0.16.1) (2025-12-09)

### Bug Fixes

  - update acquisition to 0.2 ([1c756c0](https://github.com/JuliaGNSS/Tracking.jl/commit/1c756c0c9e70ce6e71e38a491f41e93643746eda))

# [0.16.0](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.15.8...v0.16.0) (2025-11-19)

### Bug Fixes

  - add Pkg.develop in CI to properly resolve Tracking dependencies ([6a7c299](https://github.com/JuliaGNSS/Tracking.jl/commit/6a7c299b17ae792bed86ed749d2beeadcc678bf4))
  - export types and functions needed by CUDA extension ([dde6f40](https://github.com/JuliaGNSS/Tracking.jl/commit/dde6f4070a6016b19bd44c044b9b0253d1c634d8))
  - import functions from Tracking to properly extend in GPU extension ([fbd09aa](https://github.com/JuliaGNSS/Tracking.jl/commit/fbd09aabeec55aa5839be9880183abe7fb6aecde))
  - import get_num_samples and update from Tracking in GPU extension ([90865cc](https://github.com/JuliaGNSS/Tracking.jl/commit/90865cccef2fa15ffdf9ebdb518f23e81558d038))
  - properly export GPU types from extension to parent module ([a50656d](https://github.com/JuliaGNSS/Tracking.jl/commit/a50656d4a6e92d6591452574f3fa348098e5cd9a))
  - remove __init__() pattern and update tests to import from TrackingCUDAExt ([49d0c44](https://github.com/JuliaGNSS/Tracking.jl/commit/49d0c446cdc49d6c8790a69a8dbf2fd6ad117d3e))
  - use Base.get_extension to access GPU types in extension tests ([3e6ccd7](https://github.com/JuliaGNSS/Tracking.jl/commit/3e6ccd74734c3b06d585291a66e047c924caecbd))

### Features

  - add TrackingCUDAExt extension entry point ([37f3113](https://github.com/JuliaGNSS/Tracking.jl/commit/37f3113764c24a586309ed7acdf94f088f192714))

## [0.15.8](https://github.com/JuliaGNSS/Tracking.jl/compare/v0.15.7...v0.15.8) (2025-10-04)

### Bug Fixes

  - use correct earliest and latest sample shift in gen_code_replica function ([a0be2d7](https://github.com/JuliaGNSS/Tracking.jl/commit/a0be2d7c761e124d9b49e599070f7e636a24f43b))
  - use correct latest sample shift in correlate function ([8b8b49b](https://github.com/JuliaGNSS/Tracking.jl/commit/8b8b49b9c402ae5409ab43bbd4231515d886d457))
