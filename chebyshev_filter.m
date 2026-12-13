
clc;
close all;

%% 1. CHECK LOADED ECG DATA

% Run load_noisy_signal.m before running this file.
% Required variables: x, reference, Fs

if ~exist('x','var') || ~exist('reference','var') || ~exist('Fs','var')
    error('Run load_noisy_signal.m first.');
end

x = x(:);
reference = reference(:);

if length(x) ~= length(reference)
    error('ECG signals must have the same length.');
end

Fn = Fs/2;

%% 2. CHEBYSHEV TYPE I HIGH-PASS FILTER
% Remove baseline wander below 0.3 Hz
% Passband starts at 0.5 Hz

fprintf('\n========== CHEBYSHEV HIGH-PASS FILTER ==========\n');

Fp_hp = 0.5;
Fstop_hp = 0.3;

Rp_hp = 1;
As_hp = 40;

OmegaP = 2*Fs*tan(pi*Fp_hp/Fs);
OmegaS = 2*Fs*tan(pi*Fstop_hp/Fs);

epsilon_hp = sqrt(10^(Rp_hp/10)-1);

N_real_hp = acosh(sqrt((10^(As_hp/10)-1)/epsilon_hp^2)) ...
            / acosh(OmegaP/OmegaS);

N_hp = ceil(N_real_hp);

fprintf('Calculated Order = %.4f\n',N_real_hp);
fprintf('Selected Order = %d\n',N_hp);

%% 3. HIGH-PASS ANALOG POLES

mu_hp = asinh(1/epsilon_hp)/N_hp;

alpha_hp = sinh(mu_hp);
beta_hp = cosh(mu_hp);

pLP_hp = zeros(1,N_hp);

for k = 1:N_hp

    theta = (2*k-1)*pi/(2*N_hp);

    pLP_hp(k) = -alpha_hp*sin(theta) ...
                + 1i*beta_hp*cos(theta);

end

%% 4. LOW-PASS TO HIGH-PASS TRANSFORMATION

pAnalog_hp = OmegaP./pLP_hp;

%% 5. BILINEAR TRANSFORMATION

C = 2*Fs;

pDigital_hp = (C+pAnalog_hp)./(C-pAnalog_hp);

zDigital_hp = ones(1,N_hp);

%% 6. HIGH-PASS COEFFICIENTS

a_hp = polynomialFromRoots(pDigital_hp);
b_hp = polynomialFromRoots(zDigital_hp);

% Normalize gain at Nyquist frequency

gain_hp = 1;

for k = 1:length(pDigital_hp)
    gain_hp = gain_hp*(1+pDigital_hp(k));
end

K_hp = real(gain_hp)/(2^N_hp);

b_hp = K_hp*b_hp;
a_hp = real(a_hp);
b_hp = real(b_hp);

fprintf('\nHigh-Pass Numerator Coefficients:\n');
disp(b_hp);

fprintf('High-Pass Denominator Coefficients:\n');
disp(a_hp);

fprintf('Maximum Pole Magnitude = %.8f\n',max(abs(pDigital_hp)));

if all(abs(pDigital_hp)<1)
    fprintf('High-Pass Filter is STABLE.\n');
else
    fprintf('High-Pass Filter is UNSTABLE.\n');
end


%% 7. CHEBYSHEV TYPE I NOTCH FILTER
% Remove power-line interference around 50 Hz

fprintf('\n========== CHEBYSHEV NOTCH FILTER ==========\n');

Fp1 = 48;
Fs1 = 49;
Fs2 = 51;
Fp2 = 52;

Rp_notch = 1;
As_notch = 40;

%% 8. NOTCH PREWARPING

Op1 = 2*Fs*tan(pi*Fp1/Fs);
Os1 = 2*Fs*tan(pi*Fs1/Fs);
Os2 = 2*Fs*tan(pi*Fs2/Fs);
Op2 = 2*Fs*tan(pi*Fp2/Fs);

B = Op2-Op1;
O0 = sqrt(Op1*Op2);

Wls1 = B*Os1/abs(O0^2-Os1^2);
Wls2 = B*Os2/abs(O0^2-Os2^2);

Wls = min(Wls1,Wls2);

%% 9. NOTCH FILTER ORDER

epsilon_notch = sqrt(10^(Rp_notch/10)-1);

N_real_notch = acosh(sqrt((10^(As_notch/10)-1) ...
                  /epsilon_notch^2))/acosh(Wls);

N_notch = ceil(N_real_notch);

fprintf('Prototype Order = %d\n',N_notch);
fprintf('Final Notch Order = %d\n',2*N_notch);

%% 10. NOTCH ANALOG PROTOTYPE POLES

mu_notch = asinh(1/epsilon_notch)/N_notch;

alpha_notch = sinh(mu_notch);
beta_notch = cosh(mu_notch);

pLP_notch = zeros(1,N_notch);

for k = 1:N_notch

    theta = (2*k-1)*pi/(2*N_notch);

    pLP_notch(k) = -alpha_notch*sin(theta) ...
                   +1i*beta_notch*cos(theta);

end

%% 11. LOW-PASS TO BAND-STOP TRANSFORMATION

pAnalog_notch = zeros(1,2*N_notch);

for k = 1:N_notch

    p = pLP_notch(k);

    discriminant = B^2-4*p^2*O0^2;

    pAnalog_notch(2*k-1) = ...
        (B+sqrt(discriminant))/(2*p);

    pAnalog_notch(2*k) = ...
        (B-sqrt(discriminant))/(2*p);

end

zAnalog_notch = [1i*O0*ones(1,N_notch), ...
                -1i*O0*ones(1,N_notch)];

%% 12. NOTCH BILINEAR TRANSFORMATION

pDigital_notch = (C+pAnalog_notch)./(C-pAnalog_notch);

zDigital_notch = (C+zAnalog_notch)./(C-zAnalog_notch);

%% 13. NOTCH COEFFICIENTS

a_notch = real(polynomialFromRoots(pDigital_notch));
b_notch = real(polynomialFromRoots(zDigital_notch));

% Normalize gain at DC

sumA = 0;
sumB = 0;

for k = 1:length(a_notch)
    sumA = sumA+a_notch(k);
    sumB = sumB+b_notch(k);
end

K_notch = sumA/sumB;
b_notch = K_notch*b_notch;

fprintf('\nNotch Numerator Coefficients:\n');
disp(b_notch);

fprintf('Notch Denominator Coefficients:\n');
disp(a_notch);

fprintf('Maximum Pole Magnitude = %.8f\n', ...
        max(abs(pDigital_notch)));

if all(abs(pDigital_notch)<1)
    fprintf('Notch Filter is STABLE.\n');
else
    fprintf('Notch Filter is UNSTABLE.\n');
end


%% 14. CHEBYSHEV TYPE I LOW-PASS FILTER
% Reduce high-frequency muscle noise

fprintf('\n========== CHEBYSHEV LOW-PASS FILTER ==========\n');

Fp_lp = 100;
Fstop_lp = 110;

Rp_lp = 1;
As_lp = 40;

%% 15. LOW-PASS PREWARPING

Op = 2*Fs*tan(pi*Fp_lp/Fs);
Os = 2*Fs*tan(pi*Fstop_lp/Fs);

epsilon_lp = sqrt(10^(Rp_lp/10)-1);

N_real_lp = acosh(sqrt((10^(As_lp/10)-1)/epsilon_lp^2)) ...
            /acosh(Os/Op);

N_lp = ceil(N_real_lp);

fprintf('Calculated Order = %.4f\n',N_real_lp);
fprintf('Selected Order = %d\n',N_lp);

%% 16. LOW-PASS ANALOG PROTOTYPE POLES

mu_lp = asinh(1/epsilon_lp)/N_lp;

alpha_lp = sinh(mu_lp);
beta_lp = cosh(mu_lp);

pLP_lp = zeros(1,N_lp);

for k = 1:N_lp

    theta = (2*k-1)*pi/(2*N_lp);

    pLP_lp(k) = -alpha_lp*sin(theta) ...
                +1i*beta_lp*cos(theta);

end

%% 17. SCALE LOW-PASS POLES

pAnalog_lp = Op*pLP_lp;

%% 18. LOW-PASS BILINEAR TRANSFORMATION

pDigital_lp = (C+pAnalog_lp)./(C-pAnalog_lp);

zDigital_lp = -ones(1,N_lp);

%% 19. LOW-PASS COEFFICIENTS

a_low = real(polynomialFromRoots(pDigital_lp));
b_low = real(polynomialFromRoots(zDigital_lp));

% Normalize gain at DC

sumA = 0;
sumB = 0;

for k = 1:length(a_low)
    sumA = sumA+a_low(k);
    sumB = sumB+b_low(k);
end

K_low = sumA/sumB;
b_low = K_low*b_low;

fprintf('\nLow-Pass Numerator Coefficients:\n');
disp(b_low);

fprintf('Low-Pass Denominator Coefficients:\n');
disp(a_low);

fprintf('Maximum Pole Magnitude = %.8f\n', ...
        max(abs(pDigital_lp)));

if all(abs(pDigital_lp)<1)
    fprintf('Low-Pass Filter is STABLE.\n');
else
    fprintf('Low-Pass Filter is UNSTABLE.\n');
end


%% 20. APPLY FILTERS TO ECG SIGNAL

fprintf('\n========== APPLYING FILTERS TO ECG ==========\n');

% Apply High-Pass Filter
y_hp = manualIIR(x,b_hp,a_hp);

% Apply Notch Filter
y_notch = manualIIR(x,b_notch,a_notch);

% Apply Low-Pass Filter
y_low = manualIIR(x,b_low,a_low);

% Apply all filters in cascade
y1 = manualIIR(x,b_hp,a_hp);
y2 = manualIIR(y1,b_notch,a_notch);
y_final = manualIIR(y2,b_low,a_low);


%% 21. MANUAL FREQUENCY RESPONSE

freq = linspace(0,Fn,10000);

H_hp = manualFrequencyResponse(b_hp,a_hp,freq,Fs);
H_notch = manualFrequencyResponse(b_notch,a_notch,freq,Fs);
H_low = manualFrequencyResponse(b_low,a_low,freq,Fs);

mag_hp = 20*log10(abs(H_hp)+1e-12);
mag_notch = 20*log10(abs(H_notch)+1e-12);
mag_low = 20*log10(abs(H_low)+1e-12);


%% 22. HIGH-PASS VALIDATION

stopIndices = freq<=Fstop_hp;
passIndices = freq>=Fp_hp;

stopAtt_hp = -max(mag_hp(stopIndices));
passRipple_hp = max(mag_hp(passIndices))-min(mag_hp(passIndices));

fprintf('\n========== FILTER VALIDATION ==========\n');

fprintf('\nHIGH-PASS FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAtt_hp);
fprintf('Passband Ripple = %.4f dB\n',passRipple_hp);

if stopAtt_hp>=As_hp && passRipple_hp<=Rp_hp
    fprintf('High-Pass specifications satisfied.\n');
else
    fprintf('High-Pass specifications NOT satisfied.\n');
end


%% 23. NOTCH VALIDATION

stopIndices = freq>=Fs1 & freq<=Fs2;
passIndices = freq<=Fp1 | freq>=Fp2;

stopAtt_notch = -max(mag_notch(stopIndices));
passRipple_notch = max(mag_notch(passIndices))-min(mag_notch(passIndices));

fprintf('\nNOTCH FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAtt_notch);
fprintf('Passband Ripple = %.4f dB\n',passRipple_notch);

if stopAtt_notch>=As_notch && passRipple_notch<=Rp_notch
    fprintf('Notch specifications satisfied.\n');
else
    fprintf('Notch specifications NOT satisfied.\n');
end


%% 24. LOW-PASS VALIDATION

stopIndices = freq>=Fstop_lp;
passIndices = freq<=Fp_lp;

stopAtt_low = -max(mag_low(stopIndices));
passRipple_low = max(mag_low(passIndices))-min(mag_low(passIndices));

fprintf('\nLOW-PASS FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAtt_low);
fprintf('Passband Ripple = %.4f dB\n',passRipple_low);

if stopAtt_low>=As_lp && passRipple_low<=Rp_lp
    fprintf('Low-Pass specifications satisfied.\n');
else
    fprintf('Low-Pass specifications NOT satisfied.\n');
end


%% 25. FINAL ECG COMPARISON

N = length(x);
t = (0:N-1)'/Fs;

figure;

subplot(3,1,1);
plot(t,reference);
title('Clean Reference ECG');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(3,1,2);
plot(t,x);
title('Noisy ECG Signal');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(3,1,3);
plot(t,y_final);
title('Final Filtered ECG');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;


%% 26. MANUAL IIR FILTER FUNCTION

function y = manualIIR(x,b,a)

    x = x(:);

    L = length(x);
    y = zeros(L,1);

    for n = 1:L

        for k = 1:length(b)

            idx = n-k+1;

            if idx>0
                y(n) = y(n)+b(k)*x(idx);
            end

        end

        for k = 2:length(a)

            idx = n-k+1;

            if idx>0
                y(n) = y(n)-a(k)*y(idx);
            end

        end

        y(n) = y(n)/a(1);

    end

end


%% 27. MANUAL POLYNOMIAL FROM ROOTS

function coefficients = polynomialFromRoots(r)

    coefficients = 1;

    for k = 1:length(r)

        newCoefficients = zeros(1,length(coefficients)+1);

        for j = 1:length(coefficients)

            newCoefficients(j) = ...
                newCoefficients(j)+coefficients(j);

            newCoefficients(j+1) = ...
                newCoefficients(j+1)-r(k)*coefficients(j);

        end

        coefficients = newCoefficients;

    end

end


%% 28. MANUAL FREQUENCY RESPONSE FUNCTION

function H = manualFrequencyResponse(b,a,freq,Fs)

    H = zeros(1,length(freq));

    for i = 1:length(freq)

        w = 2*pi*freq(i)/Fs;

        numerator = 0;
        denominator = 0;

        for k = 1:length(b)

            numerator = numerator ...
                +b(k)*exp(-1i*w*(k-1));

        end

        for k = 1:length(a)

            denominator = denominator ...
                +a(k)*exp(-1i*w*(k-1));

        end

        H(i) = numerator/denominator;

    end

end


