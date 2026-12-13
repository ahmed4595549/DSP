%% Dataset Preparation: Load Clean ECG & Add Three Realistic Noise Sources
% Run this script once to generate data/ECG_100_RealNoisy.mat from the raw
% PhysioNet MIT-BIH (100.dat) and NSTDB (bw.dat, ma.dat) recordings.
clear; clc;

Fs = 360;               % Sampling frequency (Hz) from 100.hea
N  = 10800;             % 30 seconds of data (30 s * 360 samples/s)
t  = (0:N-1)' / Fs;     % Discrete time vector in seconds

%% 1. Load Raw 12-Bit Signals (WFDB Format 212) & Convert to Millivolts (mV)
% Gain = 200 ADC units/mV (specified in MIT-BIH .hea header)
ecg_raw = read_mit212(fullfile('data', '100.dat'), N) / 200;
bw_raw  = read_mit212(fullfile('data', 'bw.dat'),  N) / 200;
ma_raw  = read_mit212(fullfile('data', 'ma.dat'),  N) / 200;

% Remove DC offset so clean ECG is centered at 0 mV
ecg = ecg_raw - mean(ecg_raw);

%% 2. Construct the Three Noise Components
% A) Baseline Wander (< 0.5 Hz): Real recording from PhysioNet NSTDB (bw.dat)
noise_bw  = 0.40 * (bw_raw - mean(bw_raw));

% B) Muscle / EMG Artifact (20 - 150 Hz): Real recording from PhysioNet NSTDB (ma.dat)
noise_emg = 0.25 * (ma_raw - mean(ma_raw));

% C) Power-Line Interference (50 Hz): Synthetic sinusoidal hum
noise_50hz = 0.15 * sin(2 * pi * 50 * t);

%% 3. Additive Noise Model (Time-Domain Superposition)
noisyECG_real = ecg + noise_bw + noise_emg + noise_50hz;

%% 4. Save Clean & Noisy Signals for the Team's Filter Scripts
save(fullfile('data', 'ECG_100_RealNoisy.mat'), ...
    'ecg', 'noisyECG_real', 'noise_bw', 'noise_emg', 'noise_50hz', 'Fs');
fprintf('Saved ECG_100_RealNoisy.mat successfully (N = %d samples, Fs = %d Hz).\n', N, Fs);

%% Helper: Decode WFDB Format 212 (3 bytes -> two 12-bit signed samples)
function sig = read_mit212(filepath, numSamples)
fid = fopen(filepath, 'rb');
raw = fread(fid, ceil(numSamples / 2) * 3, 'uint8=>int32');
fclose(fid);

b0 = raw(1:3:end);
b1 = raw(2:3:end);
b2 = raw(3:3:end);

% Unpack Channel 0 (lower nibble of b1) and Channel 1 (upper nibble of b1)
s0 = b0 + bitshift(bitand(b1, 15), 8);
s1 = b2 + bitshift(bitand(b1, 240), 4);

% Two's complement sign conversion for 12-bit integers
s0(s0 >= 2048) = s0(s0 >= 2048) - 4096;
s1(s1 >= 2048) = s1(s1 >= 2048) - 4096;

sig = zeros(length(s0) * 2, 1);
sig(1:2:end) = s0;
sig(2:2:end) = s1;
sig = double(sig(1:numSamples));
end
