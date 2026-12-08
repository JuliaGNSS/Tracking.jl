module FlexibandIntegrationTest

# End-to-end test on Fraunhofer IIS's "Flexiband" roof-antenna recording
# `20140923_20-24-17_L125_roof_210s` (Nuremberg, 2014-09-23, configuration III-1b):
# GPS L1 C/A and Galileo E1B on the L1 band (20 MHz) and GPS L5I on the L5 band
# (40 MHz), tracked together.
#
# Opt-in via `ENV["TRACKING_RUN_INTEGRATION_TEST"] = "true"` (a 1 GB download,
# cached with Scratch.jl); CI runs it on one matrix job.
#
# ── Recording format ───────────────────────────────────────────────────────
# Fraunhofer publishes each band demultiplexed, as a zip holding one `.bin` of
# interleaved `Int8` I/Q at intermediate frequency 0, its 4-bit samples on the odd
# levels ±1…±15: https://www.iis.fraunhofer.de/de/ff/lv/lok/gnss/simulationtest/flexiband.html
#
# The test reads only the start of each 3.5 GB (L1) and 9.2 GB (L5) zip: an entry is
# one deflate stream, so a byte prefix inflates to a prefix of the samples. The
# server answers range requests, which the download relies on.
#
# The L5 band sits 252 Hz below its nominal 1176.45 MHz relative to L1: every
# satellite's L5 Doppler is 252 Hz below 1176.45 / 1575.42 times its L1 one. Tracking
# takes that as Doppler, the same on every satellite.

using Test
using GNSSSignals: CBOC, GPSL1CA, GPSL5I, GalileoE1B
using Downloads: Downloads
using Scratch: get_scratch!
using CodecZlib: DeflateDecompressorStream
using Unitful: Hz, ustrip
using Acquisition: acquire, is_detected
using Tracking:
    Tracking, TrackState, BandSamples, add_satellite!, track!, get_carrier_doppler
using TrackingLoops: estimate_cn0

# ── Download / cache ───────────────────────────────────────────────────────

const BASE_URL = "https://www2.iis.fraunhofer.de/flexiband/reference-data/"
const L1_ZIP = "20140923_20-24-17_L125_roof_210s_L1.bin.zip"
const L5_ZIP = "20140923_20-24-17_L125_roof_210s_L5.bin.zip"
# 16.6 s of L1 and 16.2 s of L5.
const L1_PREFIX_BYTES = 270_000_000
const L5_PREFIX_BYTES = 700_000_000

# The first `nbytes` of `name`, fetched as byte ranges (the server drops long
# connections) and assembled once each has its exact size. Returns its cached path.
function download_prefix(name, nbytes)
    dir = get_scratch!(Tracking, "flexiband_roof")
    path = joinpath(dir, "$(name).prefix_$(nbytes)")
    isfile(path) && filesize(path) == nbytes && return path

    chunk = 200_000_000
    parts = mktempdir(dir)
    try
        idx, start = 0, 0
        partfiles = String[]
        while start < nbytes
            stop = min(start + chunk - 1, nbytes - 1)
            want = stop - start + 1
            part = joinpath(parts, "part_$(lpad(idx, 2, '0'))")
            tries = 0
            while !(isfile(part) && filesize(part) == want)
                tries += 1
                tries > 30 &&
                    error("Flexiband download: $name chunk $idx failed after 30 tries")
                try
                    Downloads.download(
                        BASE_URL * name,
                        part;
                        headers = ["Range" => "bytes=$start-$stop"],
                    )
                catch err
                    @warn "Flexiband download $name chunk $idx attempt $tries failed; retrying" err
                end
            end
            push!(partfiles, part)
            start = stop + 1
            idx += 1
        end
        tmp = path * ".part"
        open(tmp, "w") do out
            for p in partfiles
                write(out, read(p))
            end
        end
        filesize(tmp) == nbytes ||
            error("Flexiband download: assembled size $(filesize(tmp)) != $nbytes")
        mv(tmp, path; force = true)
    finally
        rm(parts; recursive = true, force = true)
    end
    return path
end

# ── Reading ────────────────────────────────────────────────────────────────

# The samples of a zip's first entry, inflated as they are read. A zip prefix has no
# central directory, so the stream starts behind the entry's local header.
function open_samples(path)
    io = open(path)
    header = read(io, 30)
    reinterpret(UInt32, header[1:4])[1] == 0x04034b50 ||
        error("$path does not start with a zip entry")
    reinterpret(UInt16, header[9:10])[1] == 8 || error("$path is not deflated")
    name_length = reinterpret(UInt16, header[27:28])[1]
    extra_length = reinterpret(UInt16, header[29:30])[1]
    skip(io, name_length + extra_length)
    DeflateDecompressorStream(io)
end

function read_samples(stream, num_samples)
    raw = Vector{Int8}(undef, 2num_samples)
    read!(stream, raw)
    [ComplexF32(raw[2k-1], raw[2k]) for k = 1:num_samples]
end

# ── Band parameters ────────────────────────────────────────────────────────

const FS_L1 = 20.0e6Hz
const FS_L5 = 40.0e6Hz
const L5_OVER_L1 = 1176.45 / 1575.42

samples(fs, seconds) = round(Int, ustrip(Hz, fs) * seconds)

prns(acqs) = [a.prn for a in acqs]

detected(acqs; pfa = 1e-8) = sort!(filter(a -> is_detected(a; pfa), acqs); by = a -> a.prn)

# ── Test ───────────────────────────────────────────────────────────────────

if get(ENV, "TRACKING_RUN_INTEGRATION_TEST", "false") != "true"
    @info "Skipping Flexiband integration test (downloads 1 GB of a recording). " *
          "Set ENV[\"TRACKING_RUN_INTEGRATION_TEST\"] = \"true\" to run it."
else
    @testset "Flexiband roof: GPS L1 C/A, Galileo E1B and GPS L5I hold lock on two bands" begin
        l1_stream = open_samples(download_prefix(L1_ZIP, L1_PREFIX_BYTES))
        l5_stream = open_samples(download_prefix(L5_ZIP, L5_PREFIX_BYTES))
        # Read and tracked in 0.2 s chunks; the first also serves the acquisition.
        chunk_seconds = 0.2
        n_chunks = round(Int, 15.0 / chunk_seconds)
        nl1 = samples(FS_L1, chunk_seconds)
        nl5 = samples(FS_L5, chunk_seconds)
        l1 = read_samples(l1_stream, nl1)
        l5 = read_samples(l5_stream, nl5)

        # GPS L1 C/A on the first 40 ms: eleven satellites, at 38-49 dB-Hz.
        acq_l1 = detected(
            acquire(
                GPSL1CA(),
                (@view l1[1:samples(FS_L1, 0.040)]),
                FS_L1,
                1:32;
                num_coherently_integrated_code_periods = 4,
                num_noncoherent_integrations = 2,
            ),
        )
        # Only one Galileo satellite was usable in September 2014, the IOV E11, at
        # about 30 dB-Hz: 200 ms find it at a peak-to-noise ratio of 14, the strongest
        # false peak is at 3.
        acq_e1 = detected(
            acquire(
                GalileoE1B(CBOC),
                l1,
                FS_L1,
                1:36;
                num_coherently_integrated_code_periods = 4,
                num_noncoherent_integrations = 12,
            );
            pfa = 1e-10,
        )
        # Two NH10 periods: within one, a data-bit edge can move the peak by the
        # 1 kHz NH chip rate (PRN 1 here).
        acq_l5 = detected(
            acquire(
                GPSL5I(),
                (@view l5[1:samples(FS_L5, 0.040)]),
                FS_L5,
                1:32;
                num_coherently_integrated_code_periods = 20,
                num_noncoherent_integrations = 1,
            ),
        )
        @info "Flexiband acquisition" GPS_L1CA = prns(acq_l1) Galileo_E1B = prns(acq_e1) GPS_L5I =
            prns(acq_l5)

        # A fixed set, so a band, sample format or acquisition regression shows. In
        # Sept 2014 only the Block IIF satellites carried L5: PRNs 1, 6 and 9 here.
        @test prns(acq_l1) == [1, 4, 6, 9, 11, 13, 17, 20, 23, 31, 32]
        @test prns(acq_e1) == [11]
        @test prns(acq_l5) == [1, 6, 9]

        track_state = TrackState(;
            signals = (
                gps_l1 = (GPSL1CA(),),
                galileo = (GalileoE1B(CBOC),),
                gps_l5 = (GPSL5I(),),
            ),
        )
        for a in acq_l1
            track_state = add_satellite!(track_state, a; group_key = :gps_l1)
        end
        for a in acq_e1
            track_state = add_satellite!(track_state, a; group_key = :galileo)
        end
        for a in acq_l5
            track_state = add_satellite!(track_state, a; group_key = :gps_l5)
        end

        # Tracked from the first sample, which the acquisition results refer to: an L5
        # code drifts out of the DLL's reach within a fraction of a second. After a
        # second to settle, each loop must keep its Doppler within 150 Hz of its
        # acquisition, half the coarsest acquisition bin (250 Hz, GPS L1 C/A) plus
        # margin, and its C/N0 above its floor, set a few dB below its weakest
        # satellite.
        groups_acqs = ((:gps_l1, acq_l1, 37), (:galileo, acq_e1, 30), (:gps_l5, acq_l5, 40))
        for c = 1:n_chunks
            if c > 1
                l1 = read_samples(l1_stream, nl1)
                l5 = read_samples(l5_stream, nl5)
            end
            track_state = track!(
                (L1 = BandSamples(l1, FS_L1), L5 = BandSamples(l5, FS_L5)),
                track_state,
            )
            c * chunk_seconds < 1.0 && continue
            for (group_key, acqs, cn0_floor) in groups_acqs, a in acqs
                doppler = ustrip(Hz, get_carrier_doppler(track_state, group_key, a.prn))
                @test abs(doppler - ustrip(Hz, a.carrier_doppler)) < 150
                @test ustrip(estimate_cn0(track_state, group_key, a.prn)) > cn0_floor
            end
        end

        # Each L5 satellite's Doppler sits the same distance from its L1 Doppler
        # scaled to L5 (the band offset, see the header): both bands are read and
        # tracked right, and in step.
        offsets = map(acq_l5) do a
            l1_doppler = ustrip(Hz, get_carrier_doppler(track_state, :gps_l1, a.prn))
            l5_doppler = ustrip(Hz, get_carrier_doppler(track_state, :gps_l5, a.prn))
            l5_doppler - L5_OVER_L1 * l1_doppler
        end
        @test maximum(offsets) - minimum(offsets) < 5
        @test all(offset -> abs(offset + 252) < 10, offsets)
    end
end

end # module
