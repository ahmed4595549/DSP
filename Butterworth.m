%% ========================================================================
%  SECTION 0: INITIALIZATION & LOAD DATA
%  ========================================================================
clear;
clc;
close all;

load_noisy_signal;                                      % Loads x (noisy ECG), reference (clean ECG), Fs (360 Hz)
x = x(:);
reference = reference(:);
N_sig = length(x);
t = (0:N_sig-1)' / Fs;

%% ========================================================================
%  SECTION 1: STAGE 1 - LOW-PASS BUTTERWORTH FILTER (fc = 100 Hz, N = 4)
%  ========================================================================
fc_lp = 100;                                            % Cutoff frequency (Hz)
N_lp  = 4;                                              % Filter order

[b_lp, a_lp] = butter(N_lp, fc_lp / (Fs/2), 'low');     % Design LPF
y_lp = filter(b_lp, a_lp, x);                           % Apply LPF to noisy ECG

%% ========================================================================
%  SECTION 2: STAGE 2 - HIGH-PASS BUTTERWORTH FILTER (fc = 0.5 Hz, N = 2)
%  ========================================================================
fc_hp = 0.5;                                            % Cutoff frequency (Hz)
N_hp  = 2;                                              % Filter order

[b_hp, a_hp] = butter(N_hp, fc_hp / (Fs/2), 'high');    % Design HPF
y_hp = filter(b_hp, a_hp, y_lp);                        % Cascade onto Stage 1 output

%% ========================================================================
%  SECTION 3: STAGE 3 - BANDSTOP (NOTCH) BUTTERWORTH (48.5 - 51.5 Hz, N = 2)
%  ========================================================================
fc1_bs = 48.5;                                          % Lower cutoff frequency (Hz)
fc2_bs = 51.5;                                          % Upper cutoff frequency (Hz)
N_bs   = 2;                                             % Prototype order 2 -> 4th-order bandstop

[b_bs, a_bs] = butter(N_bs, [fc1_bs, fc2_bs] / (Fs/2), 'stop');  % Design BSF
y_bs = filter(b_bs, a_bs, y_hp);                        % Cascade onto Stage 2 output

%% ========================================================================
%  SECTION 4: PERFORMANCE METRICS (TRIM FIRST 1.5 s TRANSIENT)
%  ========================================================================
skip = round(1.5 * Fs);
ref_ss   = reference(skip+1:end);
noisy_ss = x(skip+1:end);
out_ss   = y_bs(skip+1:end);
t_ss     = t(skip+1:end);

snr_in   = 10 * log10(sum(ref_ss.^2) / sum((ref_ss - noisy_ss).^2));
snr_out  = 10 * log10(sum(ref_ss.^2) / sum((ref_ss - out_ss).^2));
snr_imp  = snr_out - snr_in;
rmse_in  = sqrt(mean((ref_ss - noisy_ss).^2));
rmse_out = sqrt(mean((ref_ss - out_ss).^2));

fprintf('\n======================================================\n');
fprintf('  CASCADED BUTTERWORTH IIR SUMMARY (MIT-BIH Record 100)\n');
fprintf('======================================================\n');
fprintf('Total Order:     %d (LP=%d, HP=%d, BS=%d)\n', ...
    (length(a_lp)-1) + (length(a_hp)-1) + (length(a_bs)-1), ...
    length(a_lp)-1, length(a_hp)-1, length(a_bs)-1);
fprintf('Input SNR:       %.2f dB (RMSE: %.4f mV)\n', snr_in, rmse_in);
fprintf('Output SNR:      %.2f dB (RMSE: %.4f mV)\n', snr_out, rmse_out);
fprintf('SNR Improvement: +%.2f dB\n', snr_imp);

%% ========================================================================
%  SECTION 5: 6-POINT VERIFICATION & PLOTS FOR ALL THREE STAGES
%  ========================================================================
verify_filter('Low-Pass (100 Hz, N=4)', 'LPF', b_lp, a_lp, Fs, [0, 180], 40, fc_lp);
verify_filter('High-Pass (0.5 Hz, N=2)', 'HPF', b_hp, a_hp, Fs, [0, 5], 360, fc_hp);
verify_filter('Bandstop (48.5-51.5 Hz, N=4)', 'BSF', b_bs, a_bs, Fs, [35, 65], 200, 50);

%% ========================================================================
%  SECTION 6: TIME-DOMAIN COMPARISON
%  ========================================================================
idx = 1:min(round(4 * Fs), length(t_ss));

figure('Name', 'Final Cascaded Butterworth ECG Comparison', 'Position', [100 80 1000 720]);

subplot(3, 1, 1);
plot(t_ss(idx), ref_ss(idx), 'c', 'LineWidth', 1.3);
title('Clean Reference ECG (Record 100)');
ylabel('Amplitude (mV)'); grid on;

subplot(3, 1, 2);
plot(t_ss(idx), noisy_ss(idx), 'r', 'LineWidth', 1.0);
title(sprintf('Noisy ECG (Input SNR = %.2f dB, RMSE = %.4f mV)', snr_in, rmse_in));
ylabel('Amplitude (mV)'); grid on;

subplot(3, 1, 3);
plot(t_ss(idx), out_ss(idx), 'g', 'LineWidth', 1.2);
title(sprintf('Butterworth Denoised ECG (Output SNR = %.2f dB, Improvement = +%.2f dB)', snr_out, snr_imp));
xlabel('Time (s)'); ylabel('Amplitude (mV)'); grid on;

%% ========================================================================
%  SECTION 7: FFT SPECTRUM COMPARISON
%  ========================================================================
Fvec      = linspace(-Fs/2, Fs/2, length(ref_ss));
REF_mag   = abs(fftshift(fft(ref_ss))) / length(ref_ss);
NOISY_mag = abs(fftshift(fft(noisy_ss))) / length(ref_ss);
OUT_mag   = abs(fftshift(fft(out_ss))) / length(ref_ss);

figure('Name', 'Final FFT Spectrum Comparison', 'Position', [120 100 950 450]);
plot(Fvec, NOISY_mag, 'r', 'LineWidth', 1.0); hold on;
plot(Fvec, REF_mag,   'c', 'LineWidth', 1.3);
plot(Fvec, OUT_mag,   'g', 'LineWidth', 1.2);
xlim([0, Fs/2]); grid on;
xlabel('Frequency (Hz)'); ylabel('Magnitude');
title('FFT Spectrum: Clean vs. Noisy vs. Cascaded Butterworth Output');
legend('Noisy ECG', 'Clean Reference', 'Butterworth Denoised', 'Location', 'northeast');

%% ========================================================================
%  SECTION 8: WELCH PSD COMPARISON (pwelch)
%  ========================================================================
win_len = 2048;
overlap = 1024;
nfft    = 4096;

[P_ref,   f_psd] = pwelch(ref_ss,   win_len, overlap, nfft, Fs);
[P_noisy, ~]     = pwelch(noisy_ss, win_len, overlap, nfft, Fs);
[P_out,   ~]     = pwelch(out_ss,   win_len, overlap, nfft, Fs);

figure('Name', 'Welch PSD Comparison', 'Position', [140 120 950 450]);
plot(f_psd, 10*log10(P_noisy + eps), 'r', 'LineWidth', 1.0); hold on;
plot(f_psd, 10*log10(P_ref   + eps), 'c', 'LineWidth', 1.3);
plot(f_psd, 10*log10(P_out   + eps), 'g', 'LineWidth', 1.2);
xlim([0, Fs/2]); grid on;
xlabel('Frequency (Hz)'); ylabel('Power / Frequency (dB/Hz)');
title('Welch PSD: Clean vs. Noisy vs. Cascaded Butterworth Output');
legend('Noisy ECG', 'Clean Reference', 'Butterworth Denoised', 'Location', 'northeast');

%% ========================================================================
%  SECTION 9: SPECTROGRAM (STFT) COMPARISON
%  ========================================================================
stft_win  = 256;
stft_ovlp = 128;
stft_nfft = 512;

figure('Name', 'STFT Spectrogram Comparison', 'Position', [160 100 1000 680]);

subplot(2, 1, 1);
spectrogram(noisy_ss, stft_win, stft_ovlp, stft_nfft, Fs, 'yaxis');
title('Spectrogram - Noisy ECG (50 Hz Line + >100 Hz EMG + Baseline)');

subplot(2, 1, 2);
spectrogram(out_ss, stft_win, stft_ovlp, stft_nfft, Fs, 'yaxis');
title('Spectrogram - Cascaded Butterworth Denoised ECG');

%% ========================================================================
%  SECTION 10: VERIFICATION HELPER FUNCTION
%  ========================================================================
function verify_filter(label, ftype, b, a, Fs, xlimRange, L, f_check)
    fprintf('\n=== %s Verification ===\n', label);
    fprintf('Design Method: Built-in butter() (Analog Prototype + Bilinear Transform)\n');
    fprintf('Numerator (b):\n'); disp(b);
    fprintf('Denominator (a):\n'); disp(a);

    [H, f_resp] = freqz(b, a, 4096, Fs);
    mag_dB = 20 * log10(abs(H) + eps);
    phase_deg = unwrap(angle(H)) * (180 / pi);

    delta  = [1; zeros(L-1, 1)];
    u      = ones(L, 1);
    h_imp  = filter(b, a, delta);
    s_step = filter(b, a, u);

    z_vals = roots(b);
    p_vals = roots(a);
    max_p  = max(abs(p_vals));

    [~, idx_dc] = min(abs(f_resp - 0));
    [~, idx_fc] = min(abs(f_resp - f_check));
    [~, idx_ny] = min(abs(f_resp - Fs/2));
    fprintf('Gain at DC (0 Hz):     %.2f dB\n', mag_dB(idx_dc));
    fprintf('Gain at %.1f Hz:       %.2f dB\n', f_check, mag_dB(idx_fc));
    fprintf('Gain at Nyquist:       %.2f dB\n', mag_dB(idx_ny));
    fprintf('Max |pole|:            %.6f (Stable: %s)\n', max_p, string(max_p < 1));

    figure('Name', label, 'Position', [90 70 1100 680]);

    subplot(2, 3, 1);
    plot(f_resp, mag_dB, 'c', 'LineWidth', 1.4); hold on;
    xline(f_check, '--m');
    xlim(xlimRange); ylim([-70, 5]); grid on;
    title([label, ' - Magnitude']);
    xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');

    subplot(2, 3, 2);
    plot(f_resp, phase_deg, 'y', 'LineWidth', 1.3);
    xlim(xlimRange); grid on;
    title('Phase Response');
    xlabel('Frequency (Hz)'); ylabel('Phase (deg)');

    subplot(2, 3, 3);
    th = linspace(0, 2*pi, 300);
    plot(cos(th), sin(th), '--w'); hold on;
    plot(real(z_vals), imag(z_vals), 'co', 'MarkerSize', 8, 'LineWidth', 1.4);
    plot(real(p_vals), imag(p_vals), 'rx', 'MarkerSize', 9, 'LineWidth', 1.5);
    axis equal; grid on;
    xlim([-1.4, 1.4]); ylim([-1.4, 1.4]);
    title('Pole-Zero Diagram');
    xlabel('Real'); ylabel('Imaginary');
    legend('Unit Circle', 'Zeros', 'Poles', 'Location', 'best');

    subplot(2, 3, 4);
    if L <= 60
        stem(0:L-1, h_imp, 'g', 'MarkerSize', 4, 'LineWidth', 1.1);
    else
        plot(0:L-1, h_imp, 'g', 'LineWidth', 1.2);
    end
    grid on; title('Impulse Response h[n]');
    xlabel('n (samples)'); ylabel('Amplitude');

    subplot(2, 3, 5);
    if L <= 60
        stem(0:L-1, s_step, 'm', 'MarkerSize', 4, 'LineWidth', 1.1);
    else
        plot(0:L-1, s_step, 'm', 'LineWidth', 1.2);
    end
    grid on; title('Step Response s[n]');
    xlabel('n (samples)'); ylabel('Amplitude');

    subplot(2, 3, 6);
    plot(f_resp, abs(H), 'c', 'LineWidth', 1.4); hold on;
    xline(f_check, '--m');
    xlim(xlimRange); ylim([0, 1.1]); grid on;
    title(['Linear Magnitude (', ftype, ')']);
    xlabel('Frequency (Hz)'); ylabel('|H(f)|');
end
