"""
$(SIGNATURES)

Updates the carrier phase.
"""
function update_carrier_phase(num_samples, carrier_freq, sampling_freq, start_phase)
    phase = num_samples * carrier_freq / sampling_freq + start_phase
    mod(phase + 0.5, 1) - 0.5
end
