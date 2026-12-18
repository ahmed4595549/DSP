clear;
clc;
close all;

load_noisy_signal;
x = x(:);
reference = reference(:);
N_sig = length(x);
t = (0:N_sig-1)' / Fs;

K = 2 * Fs;


%  STAGE 1: LOW-PASS BUTTERWORTH FILTER (fc = 100 Hz, N = 4)

fc_lp = 100;
N_lp  = 4;

k_lp = 1:N_lp;
p_proto_lp = exp(1j * pi * (2*k_lp + N_lp - 1) / (2*N_lp));
Wc_lp = K * tan(pi * fc_lp / Fs);
p_s_lp = Wc_lp * p_proto_lp;

z_d_lp = -ones(1, N_lp);
p_d_lp = (K + p_s_lp) ./ (K - p_s_lp);

b_lp = real(poly(z_d_lp));
a_lp = real(poly(p_d_lp));
b_lp = b_lp * (sum(a_lp) / sum(b_lp));

y_lp = custom_iir_filter(b_lp, a_lp, x);


%  STAGE 2: HIGH-PASS BUTTERWORTH FILTER (fc = 0.5 Hz, N = 2)

fc_hp = 0.5;
N_hp  = 2;

k_hp = 1:N_hp;
p_proto_hp = exp(1j * pi * (2*k_hp + N_hp - 1) / (2*N_hp));
Wc_hp = K * tan(pi * fc_hp / Fs);
p_s_hp = Wc_hp ./ p_proto_hp;

z_d_hp = ones(1, N_hp);
p_d_hp = (K + p_s_hp) ./ (K - p_s_hp);

b_hp = real(poly(z_d_hp));
a_hp = real(poly(p_d_hp));
alt = (-1).^(0:N_hp);
b_hp = b_hp * (sum(a_hp .* alt) / sum(b_hp .* alt));

y_hp = custom_iir_filter(b_hp, a_hp, y_lp);


%  STAGE 3: BANDSTOP (NOTCH) BUTTERWORTH FILTER (48.5 - 51.5 Hz, N = 2)

fc1_bs = 48.5;                                              
fc2_bs = 51.5;                                              
N_bs   = 2;                                                 

k_bs = 1:N_bs;
p_proto_bs = exp(1j * pi * (2*k_bs + N_bs - 1) / (2*N_bs));
W1 = K * tan(pi * fc1_bs / Fs);                             
W2 = K * tan(pi * fc2_bs / Fs);                            
W0 = sqrt(W1 * W2);                                         
BW = W2 - W1;                                               


p_s_bs = [];
for i = 1:N_bs
    term = (BW ./ p_proto_bs(i)) / 2;
    r = sqrt(term^2 - W0^2);
    p_s_bs = [p_s_bs, term + r, term - r];                  
end


z_s_bs = repmat([1j*W0, -1j*W0], 1, N_bs);
z_d_bs = (K + z_s_bs) ./ (K - z_s_bs);
p_d_bs = (K + p_s_bs) ./ (K - p_s_bs);

b_bs = real(poly(z_d_bs));
a_bs = real(poly(p_d_bs));
b_bs = b_bs * (sum(a_bs) / sum(b_bs));                      % Normalize DC gain (z = 1) to 1

y_bs = custom_iir_filter(b_bs, a_bs, y_hp);

%% ========================================================================
%  PERFORMANCE METRICS (Trim first 1.5 s transient)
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
%  6-POINT VERIFICATION & PLOTS FOR ALL THREE STAGES
%  ========================================================================
verify_filter('Low-Pass (100 Hz, N=4)', 'LPF', b_lp, a_lp, Fs, [0, 180], 40, fc_lp);
verify_filter('High-Pass (0.5 Hz, N=2)', 'HPF', b_hp, a_hp, Fs, [0, 5], 360, fc_hp);
verify_filter('Bandstop (48.5-51.5 Hz, N=4)', 'BSF', b_bs, a_bs, Fs, [35, 65], 200, 50);

%% ========================================================================
%  FINAL BEFORE vs. AFTER COMPARISON (TIME DOMAIN & FFT SPECTRUM)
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

Fvec = linspace(-Fs/2, Fs/2, length(ref_ss));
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
%  HELPER FUNCTIONS (ZERO TOOLBOX CALLS)
%  ========================================================================
function y = custom_iir_filter(b, a, x)
    b = b(:) / a(1);
    a = a(:) / a(1);
    x = x(:);
    Nx = length(x);
    Nb = length(b);
    Na = length(a);
    y = zeros(Nx, 1);
    for n = 1:Nx
        acc = 0;
        for i = 1:min(Nb, n)
            acc = acc + b(i) * x(n - i + 1);
        end
        for i = 2:min(Na, n)
            acc = acc - a(i) * y(n - i + 1);
        end
        y(n) = acc;
    end
end

function verify_filter(label, ftype, b, a, Fs, xlimRange, L, f_check)
    fprintf('\n=== %s Verification ===\n', label);
    fprintf('Design Method: Analog Prototype + Pre-warping + Bilinear Transform\n');
    fprintf('Numerator (b):\n'); disp(b);
    fprintf('Denominator (a):\n'); disp(a);

    f_resp = linspace(0, Fs/2, 4096);
    ejw = exp(-1j * 2 * pi * f_resp / Fs);
    H = polyval(b, ejw) ./ polyval(a, ejw);
    mag_dB = 20 * log10(abs(H) + eps);
    phase_deg = unwrap(angle(H)) * (180 / pi);

    delta = [1; zeros(L-1, 1)];
    u     = ones(L, 1);
    h_imp  = custom_iir_filter(b, a, delta);
    s_step = custom_iir_filter(b, a, u);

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