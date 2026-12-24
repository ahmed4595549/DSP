%% ========================================================================
%  SECTION 0: INITIALIZATION & LOAD DATA
%  ========================================================================
clear;
clc;
close all;

load_noisy_signal;                          % Loads x (noisy ECG), reference (clean ECG), Fs (360 Hz)
x         = x(:)';                          % row vectors
reference = reference(:)';

x         = x(1:30*Fs);                     % first 30 seconds only
reference = reference(1:30*Fs);

reference = reference - sum(reference)/length(reference);    % remove DC offset
x_ac      = x - sum(x)/length(x);                            % noisy signal without DC (for SNR)

N_sig = length(x);
t     = (0:N_sig-1)/Fs;

Rp = 0.1;       % maximum passband ripple (dB)
As = 55;        % design attenuation (dB), the requirement is >= 50 dB

%% ========================================================================
%  SECTION 1: STAGE 1 - LOW-PASS FIR (pass 100 Hz, stop 120 Hz, N = 66)
%  ========================================================================
H_lp = design(fdesign.lowpass('N,Fp,Fst', 66, 100, 120, Fs), 'equiripple');
b_lp = H_lp.Numerator;

%% ========================================================================
%  SECTION 2: STAGE 2 - HIGH-PASS FIR (stop 0.25 Hz, pass 0.75 Hz)
%  ========================================================================
H_hp = design(fdesign.highpass('Fst,Fp,Ast,Ap', 0.25, 0.75, As, Rp, Fs), 'kaiserwin');
b_hp = H_hp.Numerator;

%% ========================================================================
%  SECTION 3: STAGE 3 - BANDSTOP (NOTCH) FIR (stop 49.5 - 50.5 Hz)
%  ========================================================================
H_bs = design(fdesign.bandstop('Fp1,Fst1,Fst2,Fp2,Ap1,Ast,Ap2', ...
       48.5, 49.5, 50.5, 51.5, Rp, As, Rp, Fs), 'kaiserwin');
b_bs = H_bs.Numerator;

%% ========================================================================
%  SECTION 4: APPLY THE CASCADE & PERFORMANCE METRICS
%  ========================================================================
b_fir = conv(conv(b_lp, b_hp), b_bs);       % stages in series
N_fir = length(b_fir) - 1;                  % total order
M     = N_fir/2;                            % constant delay (samples)

x_ext = [x(M+1:-1:2), x, x(end-1:-1:end-M)];    % mirror both ends
y_all = conv(x_ext, b_fir);
y_fir = y_all(2*M+1 : 2*M+N_sig);               % delay removed

skip     = 1.5*Fs;                          % skip first 1.5 s (same as the IIR code)
ref_ss   = reference(skip+1:end);
noisy_ss = x_ac(skip+1:end);
out_ss   = y_fir(skip+1:end);
t_ss     = t(skip+1:end);

% Results are printed because these lines have no semicolon
Total_Order     = N_fir
Delay_seconds   = M/Fs
Input_SNR_dB    = 10*log10(sum(ref_ss.^2) / sum((ref_ss - noisy_ss).^2))
Output_SNR_dB   = 10*log10(sum(ref_ss.^2) / sum((ref_ss - out_ss).^2))
SNR_Improvement = Output_SNR_dB - Input_SNR_dB
RMSE_in_mV      = (sum((ref_ss - noisy_ss).^2) / length(ref_ss))^0.5
RMSE_out_mV     = (sum((ref_ss - out_ss).^2)   / length(ref_ss))^0.5

%% ========================================================================
%  SECTION 5: VERIFICATION & PLOTS FOR ALL THREE STAGES
%  ========================================================================
f = linspace(0, Fs/2, 18001);               % frequency grid (0.01 Hz step)

% verify_filter(name, b, f, Fs, passband points, stopband points, zoom points)
verify_filter('Low-Pass', b_lp, f, Fs, find(f <= 100), find(f >= 120), find(f >= 80 & f <= 140));
verify_filter('High-Pass', b_hp, f, Fs, find(f >= 0.75), find(f <= 0.25), find(f <= 2));
verify_filter('Bandstop', b_bs, f, Fs, find(f <= 48.5 | f >= 51.5), ...
              find(f >= 49.5 & f <= 50.5), find(f >= 46 & f <= 54));

% Complete cascade: magnitude, phase and pole-zero diagram
H_all = freqz(b_fir, 1, f, Fs);
figure;
subplot(1,3,1); plot(f, 20*log10(abs(H_all) + 1e-12));
title('Cascade - Magnitude'); xlabel('Frequency (Hz)'); ylabel('dB');
subplot(1,3,2); plot(f, unwrap_phase(angle(H_all)));
title('Cascade - Phase'); xlabel('Frequency (Hz)'); ylabel('rad');
subplot(1,3,3); zplane([roots(b_lp(:)); roots(b_hp(:)); roots(b_bs(:))], zeros(N_fir,1));
title('Cascade - Pole-Zero Diagram');

% Filter coefficients (numerator b, denominator a = 1)
b_lp
Show_Long_Coefficients = 0;                 % change to 1 to print b_hp and b_bs
if Show_Long_Coefficients == 1
    b_hp
    b_bs
end

%% ========================================================================
%  SECTION 6: TIME-DOMAIN COMPARISON
%  ========================================================================
idx = 1:4*Fs;                               % show 4 seconds

figure;
subplot(3,1,1); plot(t_ss(idx), ref_ss(idx), 'c');
title('Clean Reference ECG (Record 100)'); ylabel('Amplitude (mV)');
subplot(3,1,2); plot(t_ss(idx), noisy_ss(idx), 'r');
title('Noisy ECG'); ylabel('Amplitude (mV)');
subplot(3,1,3); plot(t_ss(idx), out_ss(idx), 'g');
title('FIR Denoised ECG'); xlabel('Time (s)'); ylabel('Amplitude (mV)');

%% ========================================================================
%  SECTION 7: FFT SPECTRUM COMPARISON
%  ========================================================================
Fvec      = linspace(-Fs/2, Fs/2, length(ref_ss));
REF_mag   = abs(fftshift(fft(ref_ss)))   / length(ref_ss);
NOISY_mag = abs(fftshift(fft(noisy_ss))) / length(ref_ss);
OUT_mag   = abs(fftshift(fft(out_ss)))   / length(ref_ss);
k = find(Fvec >= 0);                        % positive frequencies

figure;
plot(Fvec(k), NOISY_mag(k), 'r'); hold on;
plot(Fvec(k), REF_mag(k),   'c');
plot(Fvec(k), OUT_mag(k),   'g');
title('FFT Spectrum: Noisy (red), Clean (cyan), FIR Output (green)');
xlabel('Frequency (Hz)'); ylabel('Magnitude');

%% ========================================================================
%  SECTION 8: WELCH PSD COMPARISON
%  ========================================================================
win_len = 2048;                             % 50% overlap

[P_ref, f_psd] = welch_psd(ref_ss,   win_len, Fs);
P_noisy        = welch_psd(noisy_ss, win_len, Fs);
P_out          = welch_psd(out_ss,   win_len, Fs);

figure;
plot(f_psd, 10*log10(P_noisy + 1e-12), 'r'); hold on;
plot(f_psd, 10*log10(P_ref   + 1e-12), 'c');
plot(f_psd, 10*log10(P_out   + 1e-12), 'g');
title('Welch PSD: Noisy (red), Clean (cyan), FIR Output (green)');
xlabel('Frequency (Hz)'); ylabel('Power / Frequency (dB/Hz)');

%% ========================================================================
%  SECTION 9: SPECTROGRAM (STFT) COMPARISON
%  ========================================================================
% imagesc, axis xy and colorbar are used only to draw the picture
stft_win = 256;
stft_hop = 128;

[S_noisy, t_s, f_s] = stft_db(noisy_ss, stft_win, stft_hop, Fs);
S_out               = stft_db(out_ss,   stft_win, stft_hop, Fs);

figure;
subplot(2,1,1); imagesc(t_s, f_s, S_noisy); axis xy; colorbar;
title('Spectrogram - Noisy ECG'); ylabel('Frequency (Hz)');
subplot(2,1,2); imagesc(t_s, f_s, S_out); axis xy; colorbar;
title('Spectrogram - FIR Denoised ECG'); xlabel('Time (s)'); ylabel('Frequency (Hz)');

%% ========================================================================
%  SECTION 10: HELPER FUNCTIONS
%  ========================================================================
function verify_filter(label, b, f, Fs, pass, stop, zoom)
    H    = freqz(b, 1, f, Fs);
    H_dB = 20*log10(abs(H) + 1e-12);
    L    = length(b);

    % Verification of the specifications (printed)
    Filter_Name     = label
    Order           = L - 1
    Ripple_dB       = max(abs(H_dB(pass)))      % must be <= 0.1
    Attenuation_dB  = -max(H_dB(stop))          % must be >= 50

    figure;
    subplot(2,3,1); plot(f, H_dB);
    title([label ' - Magnitude']); xlabel('Frequency (Hz)'); ylabel('dB');

    subplot(2,3,2); plot(f, unwrap_phase(angle(H)));
    title('Phase Response'); xlabel('Frequency (Hz)'); ylabel('rad');

    subplot(2,3,3); zplane(b, 1);
    title('Pole-Zero Diagram');

    subplot(2,3,4); stem(0:L-1, b);             % impulse response of FIR = b
    title('Impulse Response h[n]'); xlabel('n (samples)');

    subplot(2,3,5); plot(0:L-1, filter(b, 1, ones(1,L)));
    title('Step Response s[n]'); xlabel('n (samples)');

    subplot(2,3,6); plot(f(zoom), H_dB(zoom));
    title('Magnitude (zoom)'); xlabel('Frequency (Hz)'); ylabel('dB');
end

function p = unwrap_phase(p)
% angle() jumps between -pi and +pi; remove these jumps.
    for i = 2:length(p)
        while p(i) - p(i-1) > pi
            p(i) = p(i) - 2*pi;
        end
        while p(i) - p(i-1) < -pi
            p(i) = p(i) + 2*pi;
        end
    end
end

function [P, f] = welch_psd(s, L, Fs)
% Welch: cut into 50% overlapping segments, window each one,
% take |FFT|^2 and average over all segments.
    w = 0.54 - 0.46*cos(2*pi*(0:L-1)/(L-1));
    P = zeros(1, L/2+1);
    count = 0;
    for start = 1:L/2:length(s)-L+1
        seg = s(start:start+L-1) .* w;
        X = fft(seg);
        P = P + abs(X(1:L/2+1)).^2;
        count = count + 1;
    end
    P = P / (count * Fs * sum(w.^2));    % scale to power per Hz
    P(2:L/2) = 2*P(2:L/2);               % add the negative frequencies
    f = (0:L/2)*Fs/L;
end

function [S, t, f] = stft_db(s, L, hop, Fs)
% Short-time Fourier transform: FFT of short overlapping windows.
% Each column of S is the spectrum (dB) at one moment in time.
    w = 0.54 - 0.46*cos(2*pi*(0:L-1)/(L-1));
    starts = 1:hop:length(s)-L+1;
    S = zeros(L/2+1, length(starts));
    for i = 1:length(starts)
        X = fft(s(starts(i):starts(i)+L-1) .* w);
        S(:,i) = 20*log10(abs(X(1:L/2+1)) + 1e-6)';
    end
    t = (starts - 1 + L/2)/Fs;           % centre time of each window
    f = (0:L/2)*Fs/L;
end