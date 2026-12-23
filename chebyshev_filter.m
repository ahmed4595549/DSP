
clc;
close all;

%% 1. CHECK LOADED ECG DATA
% Run load_noisy_signal.m before running this file.
% Required variables: x, reference, Fs
% Needs the Signal Processing Toolbox.

if ~exist('x','var') || ~exist('reference','var') || ~exist('Fs','var')
    error('Run load_noisy_signal.m first.');
end

x = x(:);
reference = reference(:);

if length(x) ~= length(reference)
    error('ECG signals must have the same length.');
end

Fn = Fs/2;
N  = length(x);
t  = (0:N-1)'/Fs;

%% 2. HIGH-PASS (baseline wander)
Fp_hp = 0.5;   Fstop_hp = 0.3;
Rp_hp = 1;     As_hp = 40;

[N_hp, Wn_hp] = cheb1ord(Fp_hp/Fn, Fstop_hp/Fn, Rp_hp, As_hp);
[z, p, k]     = cheby1(N_hp, Rp_hp, Wn_hp, 'high');
sos_hp        = zp2sos(z, p, k);
p_hp = p;  z_hp = z;

%% 3. BAND-STOP / NOTCH (50 Hz power line)
Fp_bs = [48 52];   Fstop_bs = [49 51];
Rp_bs = 1;         As_bs = 40;

[N_bs, Wn_bs] = cheb1ord(Fp_bs/Fn, Fstop_bs/Fn, Rp_bs, As_bs);
[z, p, k]     = cheby1(N_bs, Rp_bs, Wn_bs, 'stop');
sos_bs        = zp2sos(z, p, k);
p_bs = p;  z_bs = z;

%% 4. LOW-PASS (muscle noise)
Fp_lp = 100;   Fstop_lp = 110;
Rp_lp = 1;     As_lp = 40;

[N_lp, Wn_lp] = cheb1ord(Fp_lp/Fn, Fstop_lp/Fn, Rp_lp, As_lp);
[z, p, k]     = cheby1(N_lp, Rp_lp, Wn_lp, 'low');
sos_lp        = zp2sos(z, p, k);
p_lp = p;  z_lp = z;

%% 5. ORDERS AND STABILITY
% For 'stop', the digital filter order is 2*N_bs
names  = {'High-Pass', 'Band-Stop', 'Low-Pass'};
orders = [N_hp, 2*N_bs, N_lp];
poles  = {p_hp, p_bs, p_lp};
soses  = {sos_hp, sos_bs, sos_lp};

for i = 1:3
    fprintf('\n===== CHEBYSHEV %s =====\n', upper(names{i}));
    fprintf('Filter order = %d\n', orders(i));
    fprintf('Maximum pole magnitude = %.8f\n', max(abs(poles{i})));
    if all(abs(poles{i}) < 1)
        fprintf('Filter is STABLE.\n');
    else
        fprintf('Filter is UNSTABLE.\n');
    end
    disp('Second-order sections [b0 b1 b2 a0 a1 a2]:');
    disp(soses{i});
end

%% 6. APPLY FILTERS (cascade)
y1      = sosfilt(sos_hp, x);
y2      = sosfilt(sos_bs, y1);
y_final = sosfilt(sos_lp, y2);

%% 7. VALIDATION
freq = linspace(0, Fn, 10000);
mag  = @(sos) 20*log10(abs(freqz(sos, freq, Fs)) + 1e-12);

checkSpecs('HIGH-PASS', mag(sos_hp), freq >= Fp_hp, freq <= Fstop_hp, Rp_hp, As_hp);
checkSpecs('BAND-STOP', mag(sos_bs), freq <= Fp_bs(1) | freq >= Fp_bs(2), ...
           freq >= Fstop_bs(1) & freq <= Fstop_bs(2), Rp_bs, As_bs);
checkSpecs('LOW-PASS',  mag(sos_lp), freq <= Fp_lp, freq >= Fstop_lp, Rp_lp, As_lp);

%% 8. SNR AND RMSE
snrdB  = @(s) 10*log10(sum(reference.^2) / sum((s - reference).^2));
rmse   = @(s) sqrt(mean((s - reference).^2));
snr_in  = snrdB(x);
snr_out = snrdB(y_final);

fprintf('\nInput  SNR = %.2f dB, RMSE = %.4f mV\n', snr_in,  rmse(x));
fprintf('Output SNR = %.2f dB, RMSE = %.4f mV\n', snr_out, rmse(y_final));
fprintf('SNR improvement = %+.2f dB\n', snr_out - snr_in);

%% FIGURE 1: ORIGINAL vs NOISY
figure('Name', 'Original vs Noisy ECG');
subplot(2,1,1);
plot(t, reference, 'c'); grid on; xlim([0 4]);
title('Original Clean ECG Signal'); xlabel('Time (s)'); ylabel('Amplitude (mV)');
subplot(2,1,2);
plot(t, x, 'r'); grid on; xlim([0 4]);
title('Noisy ECG Signal (Baseline Wander + 50 Hz + EMG)');
xlabel('Time (s)'); ylabel('Amplitude (mV)');

%% FIGURES 2-4: FILTER ANALYSIS
analyseFilter(sos_lp, z_lp, p_lp, Fs, [0 Fn],  40,   Fp_lp, ...
              sprintf('Low-Pass (%g Hz, N=%d)', Fp_lp, N_lp));
analyseFilter(sos_hp, z_hp, p_hp, Fs, [0 5],   4*Fs, Fp_hp, ...
              sprintf('High-Pass (%g Hz, N=%d)', Fp_hp, N_hp));
analyseFilter(sos_bs, z_bs, p_bs, Fs, [35 65], 2*Fs, 50, ...
              sprintf('Bandstop (%g-%g Hz, N=%d)', Fp_bs(1), Fp_bs(2), 2*N_bs));

%% FIGURE 5: FINAL ECG COMPARISON
figure('Name', 'Final Cascaded Chebyshev ECG Comparison');
subplot(3,1,1);
plot(t, reference, 'c'); grid on; xlim([1.5 5.5]);
title('Clean Reference ECG'); ylabel('Amplitude (mV)');
subplot(3,1,2);
plot(t, x, 'r'); grid on; xlim([1.5 5.5]);
title(sprintf('Noisy ECG (Input SNR = %.2f dB, RMSE = %.4f mV)', snr_in, rmse(x)));
ylabel('Amplitude (mV)');
subplot(3,1,3);
plot(t, y_final, 'g'); grid on; xlim([1.5 5.5]);
title(sprintf('Chebyshev Denoised ECG (Output SNR = %.2f dB, Improvement = %+.2f dB)', ...
              snr_out, snr_out - snr_in));
xlabel('Time (s)'); ylabel('Amplitude (mV)');

%% FIGURE 6: FFT SPECTRUM
f = (0:floor(N/2))' * Fs/N;
oneSided = @(s) abs(fft(s))/N;
X = oneSided(x);  R = oneSided(reference);  Y = oneSided(y_final);
idx = 1:length(f);

figure('Name', 'Final FFT Spectrum Comparison');
plot(f, X(idx), 'r'); hold on;
plot(f, R(idx), 'c');
plot(f, Y(idx), 'g'); grid on; hold off;
title('FFT Spectrum: Clean vs. Noisy vs. Chebyshev Output');
xlabel('Frequency (Hz)'); ylabel('Magnitude');
legend('Noisy ECG', 'Clean Reference', 'Chebyshev Denoised');

%% FIGURE 7: WELCH PSD
L = min(2048, N);
[Px, fw] = pwelch(x,         hamming(L), floor(L/2), L, Fs);
[Pr, ~]  = pwelch(reference, hamming(L), floor(L/2), L, Fs);
[Py, ~]  = pwelch(y_final,   hamming(L), floor(L/2), L, Fs);

figure('Name', 'Welch PSD Comparison');
plot(fw, 10*log10(Px), 'r'); hold on;
plot(fw, 10*log10(Pr), 'c');
plot(fw, 10*log10(Py), 'g'); grid on; hold off;
title('Welch PSD: Clean vs. Noisy vs. Chebyshev Output');
xlabel('Frequency (Hz)'); ylabel('Power / Frequency (dB/Hz)');
legend('Noisy ECG', 'Clean Reference', 'Chebyshev Denoised');

%% FIGURE 8: STFT SPECTROGRAM
W = 256;
figure('Name', 'STFT Spectrogram Comparison');
subplot(2,1,1);
spectrogram(x, hamming(W), W/2, 512, Fs, 'yaxis');
title('Spectrogram - Noisy ECG'); caxis([-150 -20]);
subplot(2,1,2);
spectrogram(y_final, hamming(W), W/2, 512, Fs, 'yaxis');
title('Spectrogram - Chebyshev Denoised ECG'); caxis([-150 -20]);

%% LOCAL FUNCTIONS (must stay at the end of the file)

function checkSpecs(name, m, passIdx, stopIdx, Rp, As)
    ripple = max(m(passIdx)) - min(m(passIdx));
    atten  = -max(m(stopIdx));
    fprintf('\n%s: ripple = %.4f dB, attenuation = %.4f dB\n', name, ripple, atten);
    if ripple <= Rp + 1e-3 && atten >= As - 1e-3
        fprintf('Specifications satisfied.\n');
    else
        fprintf('Specifications NOT satisfied.\n');
    end
end

function analyseFilter(sos, z, p, Fs, fRange, nSamples, fMark, name)
    f = linspace(fRange(1), fRange(2), 4000);
    H = freqz(sos, f, Fs);

    n = 0:nSamples-1;
    h = sosfilt(sos, [1; zeros(nSamples-1,1)]);   % impulse response
    s = sosfilt(sos, ones(nSamples,1));           % step response

    figure('Name', name);

    subplot(2,3,1);
    plot(f, 20*log10(abs(H) + 1e-12), 'c'); hold on;
    plot([fMark fMark], [-70 5], 'm--'); hold off; grid on;
    xlim(fRange); ylim([-70 5]);
    title([name ' - Magnitude']); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');

    subplot(2,3,2);
    plot(f, unwrap(angle(H))*180/pi, 'y'); grid on; xlim(fRange);
    title('Phase Response'); xlabel('Frequency (Hz)'); ylabel('Phase (deg)');

    subplot(2,3,3);
    th = linspace(0, 2*pi, 400);
    plot(cos(th), sin(th), 'k--'); hold on;
    plot(real(z), imag(z), 'co');
    plot(real(p), imag(p), 'rx'); hold off; grid on;
    axis equal; axis([-1.4 1.4 -1.4 1.4]);
    title('Pole-Zero Diagram'); xlabel('Real'); ylabel('Imaginary');
    legend('Unit Circle', 'Zeros', 'Poles');

    subplot(2,3,4);
    if nSamples <= 50
        stem(n, h, 'g');
    else
        plot(n, h, 'g');
    end
    grid on;
    title('Impulse Response h[n]'); xlabel('n (samples)'); ylabel('Amplitude');

    subplot(2,3,5);
    if nSamples <= 50
        stem(n, s, 'm');
    else
        plot(n, s, 'm');
    end
    grid on;
    title('Step Response s[n]'); xlabel('n (samples)'); ylabel('Amplitude');

    subplot(2,3,6);
    plot(f, abs(H), 'c'); hold on;
    plot([fMark fMark], [0 1.1], 'm--'); hold off; grid on;
    xlim(fRange); ylim([0 1.1]);
    title('Linear Magnitude'); xlabel('Frequency (Hz)'); ylabel('|H(f)|');
end
