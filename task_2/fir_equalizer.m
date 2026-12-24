function [y, filters] = fir_equalizer(x, Fs, bands, gains_dB, N, win_choice, show_plots)
%% ========================================================================
%  FIR_EQUALIZER : multi-band FIR equalizer using fdesign (window method)
%  ========================================================================
%  x          : input audio (mono)          Fs       : sample rate (Hz)
%  bands      : num_bands x 2 [f_low f_high] in Hz
%  gains_dB   : gain of each band (dB)      N        : filter order
%  win_choice : 1 = Hamming, 2 = Hanning, 3 = Blackman
%  show_plots : 1 = draw figures (default), 0 = no figures
%  y          : equalized signal            filters  : coefficients of each band
%  Needs MATLAB with the DSP System Toolbox.

%% ========================================================================
%  SECTION 0: INITIALIZATION
%  ========================================================================
    if nargin < 7
        show_plots = 1;
    end

    if 2*length(1:N/2) ~= N            % true when N is odd
        N = N + 1;                     % even order -> whole-number delay N/2
    end

    x         = x(:)';                 % row vector
    N_sig     = length(x);
    M         = N/2;                   % delay of every band filter (samples)
    y         = zeros(1, N_sig);
    num_bands = length(gains_dB);
    filters   = cell(1, num_bands);

    % Window of length N+1 (computed from its equation)
    n = 0:N;
    if win_choice == 1
        w = 0.54 - 0.46*cos(2*pi*n/N);                          % Hamming
        win_name = 'Hamming';
    elseif win_choice == 2
        w = 0.5 - 0.5*cos(2*pi*n/N);                            % Hanning
        win_name = 'Hanning';
    else
        w = 0.42 - 0.5*cos(2*pi*n/N) + 0.08*cos(4*pi*n/N);      % Blackman
        win_name = 'Blackman';
    end

%% ========================================================================
%  SECTION 1: DESIGN EACH BAND FILTER (fdesign + design)
%  ========================================================================
    for i = 1:num_bands
        f1 = bands(i,1);
        f2 = bands(i,2);

        if f1 >= Fs/2                              % band above Nyquist
            Skipped_Band = [f1 f2]
        else
            if f1 == 0 && f2 >= Fs/2               % whole range: only delay
                b = zeros(1, N+1);
                b(M+1) = 1;
            else
                if f1 == 0                         % first band: LOW-PASS
                    d = fdesign.lowpass('N,Fc', N, f2, Fs);
                elseif f2 >= Fs/2                  % reaches Nyquist: HIGH-PASS
                    d = fdesign.highpass('N,Fc', N, f1, Fs);
                else                               % middle band: BAND-PASS
                    d = fdesign.bandpass('N,Fc1,Fc2', N, f1, f2, Fs);
                end
                Hd = design(d, 'window', 'window', w');
                b  = Hd.Numerator;
            end
            filters{i} = b;
        end
    end

%% ========================================================================
%  SECTION 2: FILTER, APPLY GAIN AND COMBINE THE BANDS
%  ========================================================================
    for i = 1:num_bands
        b = filters{i};
        if length(b) > 0
            v = conv(x, b);                        % filter the band
            v = v(M+1 : M+N_sig);                  % remove the delay
            y = y + 10^(gains_dB(i)/20) * v;       % apply gain and add
        end
    end
    y = y(:);

    % Summary (printed because there is no semicolon)
    Window_Type  = win_name
    Filter_Order = N
    Gains_in_dB  = gains_dB(:)'

%% ========================================================================
%  SECTION 3: ANALYSIS PLOTS FOR EVERY BAND AND THE TOTAL RESPONSE
%  ========================================================================
    if show_plots == 1
        f = linspace(0, Fs/2, 16384);              % frequency grid
        H_total = zeros(1, length(f));

        for i = 1:num_bands
            b = filters{i};
            if length(b) > 0
                label = ['Band ' int2str(i) ' (' int2str(bands(i,1)) '-' ...
                         int2str(bands(i,2)) ' Hz)'];
                analyze_band(label, b, f, Fs, bands(i,2));

                % response without the delay, so the bands add correctly
                H = freqz(b, 1, f, Fs);
                H_total = H_total + 10^(gains_dB(i)/20) * H .* exp(1i*2*pi*f*M/Fs);
            end
        end

        figure;
        plot(f, 20*log10(abs(H_total) + 1e-12), 'b');
        title(['Total Equalizer Response - ' win_name ' window']);
        xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)');
    end
end

%% ========================================================================
%  SECTION 4: HELPER FUNCTIONS
%  ========================================================================
function analyze_band(label, b, f, Fs, f_high)
    H    = freqz(b, 1, f, Fs);
    H_dB = 20*log10(abs(H) + 1e-12);
    L    = length(b);

    figure;
    subplot(2,3,1); plot(f, H_dB, 'b');
    title([label ' - Magnitude']); xlabel('Frequency (Hz)'); ylabel('dB');

    subplot(2,3,2); plot(f, unwrap_phase(angle(H)), 'r');
    title('Phase Response'); xlabel('Frequency (Hz)'); ylabel('rad');

    subplot(2,3,3); zplane(b, 1);
    title('Pole-Zero Diagram');

    subplot(2,3,4); plot(0:L-1, b, 'g');            % impulse response of FIR = b
    title('Impulse Response h[n]'); xlabel('n (samples)');

    subplot(2,3,5); plot(0:L-1, filter(b, 1, ones(1,L)), 'm');
    title('Step Response s[n]'); xlabel('n (samples)');

    k = find(f <= 1.3*f_high);                      % zoom around the band
    subplot(2,3,6); plot(f(k), H_dB(k), 'b');
    title(['Zoom, order = ' int2str(L-1)]); xlabel('Frequency (Hz)'); ylabel('dB');
end

function p = unwrap_phase(p)
% remove the jumps of angle() between -pi and +pi
    for i = 2:length(p)
        while p(i) - p(i-1) > pi
            p(i) = p(i) - 2*pi;
        end
        while p(i) - p(i-1) < -pi
            p(i) = p(i) + 2*pi;
        end
    end
end