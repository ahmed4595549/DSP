load(fullfile('data', 'ECG_100_RealNoisy.mat'));

% Input signal for filtering
x = noisyECG_real;

% Original clean signal for comparison
reference = ecg;

Fs = 360;
