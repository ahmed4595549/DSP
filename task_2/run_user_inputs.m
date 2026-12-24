user_inputs;        % asks all the questions, including FIR or IIR

if filter_family == 1
    [y, filters] = fir_equalizer(x, Fs, bands, gains_dB, N, win_choice);
else
    [y, filters] = iir_equalizer(x, Fs, bands, gains_dB, N, iir_choice);
end

sound(y, Fs);