# Shared helper for building an `AcquisitionResults` through Acquisition 4's keyword
# constructor.
#
# The including module imports `Acquisition` and `AcquisitionResults`.
function _make_acq(signal, prn, code_phase, carrier_doppler; noise_power = 1.0)
    AcquisitionResults(;
        signal,
        prn,
        sampling_frequency = 5e6Hz,
        carrier_doppler,
        code_phase,
        cn0 = 45.0 * Unitful.dBHz,
        noise_power,
        peak_to_noise_ratio = 10.0,
        doppler_bins = -500:100.0:500,
        power_bins = randn(10, 10),
    )
end
