clear;
clc;
close all;

%  SECTION 1: USER INPUTS & VALIDATION

fprintf('======================================================\n');
fprintf('     MULTI-BAND SPEECH EQUALIZER (PODCAST ENHANCER)   \n');
fprintf('======================================================\n\n');

% 1. Audio file name
audio_file = input('Enter audio file name (e.g., podcast.wav): ', 's');
while ~isfile(audio_file)
    fprintf('File "%s" not found. Please check the path/name.\n', audio_file);
    audio_file = input('Enter audio file name: ', 's');
end
[x, Fs] = audioread(audio_file);
if size(x, 2) > 1
    x = mean(x, 2);                                     
end
x = x(:);                                               
fprintf('Loaded "%s" | Fs = %d Hz | Duration = %.2f s\n\n', ...
    audio_file, Fs, length(x) / Fs);

% 2. Mode of Operation: Preset (8 bands) or Custom (4-12 bands)
fprintf('Select Mode of Operation:\n');
fprintf('  1 - Preset Mode (8 speech-optimized bands)\n');
fprintf('  2 - Custom Mode (4 to 12 bands, 0 Hz to 20 kHz)\n');
mode = input('Choice [1/2]: ');
while ~ismember(mode, [1, 2])
    mode = input('Invalid choice. Enter 1 (Preset) or 2 (Custom): ');
end

if mode == 1
    bands = [
        0,     200;
        200,   500;
        500,   1000;
        1000,  2000;
        2000,  4000;
        4000,  6000;
        6000,  10000;
        10000, 20000
    ];
else
    num_bands = input('Enter number of bands (4 to 12): ');
    while num_bands < 4 || num_bands > 12 || floor(num_bands) ~= num_bands
        num_bands = input('Invalid. Enter an integer from 4 to 12: ');
    end
    fprintf('Enter %d cutoff frequencies in strictly increasing order\n', num_bands - 1);
    fprintf('(between 0 and 20000 Hz; start=0 and end=20000 are added automatically)\n');
    inner_edges = input('Example for 4 bands: [500, 2000, 8000] -> ');
    while length(inner_edges) ~= (num_bands - 1) || ...
          any(inner_edges <= 0) || any(inner_edges >= 20000) || ...
          any(diff(inner_edges) <= 0)
        inner_edges = input('Invalid edges. Enter strictly increasing values in (0, 20000): ');
    end
    all_edges = [0, inner_edges(:)', 20000];
    bands = [all_edges(1:end-1)', all_edges(2:end)'];
end
num_bands = size(bands, 1);

% 3. Gain of each frequency band (in dB)
fprintf('\nEnter gain in dB for each band (0 = unchanged, +boost, -cut):\n');
gains_dB = zeros(num_bands, 1);
for i = 1:num_bands
    gains_dB(i) = input(sprintf('  Band %2d (%5d - %5d Hz) [dB]: ', ...
        i, bands(i,1), bands(i,2)));
end

% 4. Filter type (FIR or IIR) & subtype
fprintf('\nSelect Filter Type:\n');
fprintf('  1 - FIR (Windowing)\n');
fprintf('  2 - IIR\n');
filter_family = input('Choice [1/2]: ');
while ~ismember(filter_family, [1, 2])
    filter_family = input('Invalid choice. Enter 1 (FIR) or 2 (IIR): ');
end

if filter_family == 1
    fprintf('\nSelect FIR Window:\n');
    fprintf('  1 - Hamming\n');
    fprintf('  2 - Hanning\n');
    fprintf('  3 - Blackman\n');
    win_choice = input('Choice [1/2/3]: ');
    while ~ismember(win_choice, [1, 2, 3])
        win_choice = input('Invalid choice. Enter 1, 2, or 3: ');
    end
    default_order = 2000;
else
    fprintf('\nSelect IIR Type:\n');
    fprintf('  1 - Butterworth\n');
    fprintf('  2 - Chebyshev Type I\n');
    fprintf('  3 - Chebyshev Type II\n');
    iir_choice = input('Choice [1/2/3]: ');
    while ~ismember(iir_choice, [1, 2, 3])
        iir_choice = input('Invalid choice. Enter 1, 2, or 3: ');
    end
    default_order = 4;
end

% 5. Filter order (user-defined or press Enter for default)
order_in = input(sprintf('\nEnter filter order (press Enter for default %d): ', default_order));
if isempty(order_in)
    N = default_order;
else
    N = round(order_in);
end

% 6. Output sample rate
fprintf('\nOriginal sample rate is %d Hz.\n', Fs);
Fs_out = input(sprintf('Enter output sample rate in Hz (press Enter to keep %d): ', Fs));
if isempty(Fs_out)
    Fs_out = Fs;
end

% Quick summary of selections
fprintf('\n--- Configuration Summary ---\n');
fprintf('File:          %s (Mono, %d Hz)\n', audio_file, Fs);
fprintf('Bands:         %d (0 Hz to 20000 Hz)\n', num_bands);
fprintf('Filter Order:  %d\n', N);
fprintf('Output Fs:     %d Hz\n', Fs_out);
