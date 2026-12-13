
clc;
clear;
close all;

%% LOAD ECG DATA

load(fullfile('data','ECG_100_RealNoisy.mat'));

Fs = 360;

% Noisy ECG signal
x = noisyECG_real(:);

% Original clean ECG signal
reference = ecg(:);

if length(x) ~= length(reference)
    error('ECG signals must have the same length.');
end


%% 1. CHEBYSHEV TYPE I HIGH-PASS FILTER
% Remove Baseline Wander

fprintf('\n========== CHEBYSHEV HIGH-PASS FILTER ==========\n');

%% Step 1: Filter Specifications

Fp = 0.5;
Fstop = 0.3;

Rp = 1;
As = 40;

Fn = Fs/2;

Wp = Fp/Fn;
Ws = Fstop/Fn;

fprintf('\n===== FILTER SPECIFICATIONS =====\n');
fprintf('Fs = %.2f Hz\n',Fs);
fprintf('Fp = %.2f Hz\n',Fp);
fprintf('Fstop = %.2f Hz\n',Fstop);
fprintf('Rp = %.2f dB\n',Rp);
fprintf('As = %.2f dB\n',As);


%% Step 2: Calculate Filter Order

epsilon = sqrt(10^(Rp/10)-1);

OmegaP = 2*Fs*tan(pi*Fp/Fs);
OmegaS = 2*Fs*tan(pi*Fstop/Fs);

N_real = acosh(sqrt((10^(As/10)-1)/ ...
          (10^(Rp/10)-1))) / ...
          acosh(OmegaP/OmegaS);

N_hp = ceil(N_real);

fprintf('\n===== FILTER ORDER =====\n');
fprintf('Epsilon = %.8f\n',epsilon);
fprintf('OmegaP = %.8f\n',OmegaP);
fprintf('OmegaS = %.8f\n',OmegaS);
fprintf('Calculated Order = %.6f\n',N_real);
fprintf('Selected Order = %d\n',N_hp);


%% Step 3: Chebyshev Type I Analog Lowpass Poles

mu = asinh(1/epsilon)/N_hp;

alpha = sinh(mu);
beta = cosh(mu);

pLP = zeros(1,N_hp);

for k = 1:N_hp

    theta = (2*k-1)*pi/(2*N_hp);

    realPart = -alpha*sin(theta);
    imagPart = beta*cos(theta);

    pLP(k) = realPart + 1i*imagPart;

end

fprintf('\n===== ANALOG LOWPASS POLES =====\n');
disp(pLP);


%% Step 4: Lowpass to Highpass Transformation

pHP = OmegaP ./ pLP;

fprintf('\n===== ANALOG HIGHPASS POLES =====\n');
disp(pHP);

zHP = zeros(1,N_hp);

fprintf('\n===== ANALOG HIGHPASS ZEROS =====\n');
disp(zHP);


%% Step 5: Bilinear Transformation

C = 2*Fs;

pDigital_hp = (C+pHP)./(C-pHP);

zDigital_hp = ones(1,N_hp);

fprintf('\n===== DIGITAL POLES =====\n');
disp(pDigital_hp);

fprintf('\n===== DIGITAL ZEROS =====\n');
disp(zDigital_hp);

fprintf('\n===== POLE MAGNITUDES =====\n');
disp(abs(pDigital_hp));

if all(abs(pDigital_hp)<1)
    disp('High-Pass Filter is STABLE.');
else
    disp('High-Pass Filter is UNSTABLE.');
end


%% Step 6: Calculate Filter Coefficients

a_hp = real(manualPoly(pDigital_hp));

b_hp = real(manualPoly(zDigital_hp));

productValue = 1;

for k = 1:N_hp
    productValue = productValue*(1+pDigital_hp(k));
end

K_hp = 10^(-Rp/20)*productValue/(2^N_hp);

K_hp = real(K_hp);

b_hp = K_hp*b_hp;

fprintf('\n===== HIGH-PASS NUMERATOR COEFFICIENTS =====\n');
disp(b_hp);

fprintf('\n===== HIGH-PASS DENOMINATOR COEFFICIENTS =====\n');
disp(a_hp);


%% 2. CHEBYSHEV TYPE I NOTCH FILTER
% Remove Power Line Interference at 50 Hz

fprintf('\n========== CHEBYSHEV NOTCH FILTER ==========\n');


%% Step 1: Filter Specifications

Fp1 = 48;
Fstop1 = 49;
Fstop2 = 51;
Fp2 = 52;

Rp_notch = 1;
As_notch = 40;


%% Step 2: Prewarping

Op1 = 2*Fs*tan(pi*Fp1/Fs);
Os1 = 2*Fs*tan(pi*Fstop1/Fs);
Os2 = 2*Fs*tan(pi*Fstop2/Fs);
Op2 = 2*Fs*tan(pi*Fp2/Fs);


%% Step 3: Bandstop Transformation Parameters

B = Op2-Op1;

O0 = sqrt(Op1*Op2);

Wls1 = B*Os1/abs(O0^2-Os1^2);
Wls2 = B*Os2/abs(O0^2-Os2^2);

Wls = min(Wls1,Wls2);


%% Step 4: Calculate Chebyshev Order

epsilon_notch = sqrt(10^(Rp_notch/10)-1);

N_real_notch = acosh(sqrt((10^(As_notch/10)-1) ...
                   /epsilon_notch^2)) / acosh(Wls);

N_notch = ceil(N_real_notch);

fprintf('\n===== NOTCH FILTER ORDER =====\n');
fprintf('Prototype Order = %d\n',N_notch);
fprintf('Final Notch Order = %d\n',2*N_notch);


%% Step 5: Calculate Chebyshev Prototype Poles

mu_notch = asinh(1/epsilon_notch)/N_notch;

alpha_notch = sinh(mu_notch);
beta_notch = cosh(mu_notch);

pLP_notch = zeros(1,N_notch);

for k = 1:N_notch

    theta = (2*k-1)*pi/(2*N_notch);

    pLP_notch(k) = -alpha_notch*sin(theta) ...
                   +1i*beta_notch*cos(theta);

end


%% Step 6: Lowpass to Bandstop Transformation

pBS = zeros(1,2*N_notch);

for k = 1:N_notch

    p = pLP_notch(k);

    discriminant = B^2-4*p^2*O0^2;

    pBS(2*k-1) = (B+sqrt(discriminant))/(2*p);

    pBS(2*k) = (B-sqrt(discriminant))/(2*p);

end


% Analog zeros at +j*O0 and -j*O0

zBS = [1i*O0*ones(1,N_notch), ...
      -1i*O0*ones(1,N_notch)];


%% Step 7: Bilinear Transformation

pDigital_notch = (2*Fs+pBS)./(2*Fs-pBS);

zDigital_notch = (2*Fs+zBS)./(2*Fs-zBS);


%% Step 8: Calculate Digital Coefficients

b_notch = real(manualPoly(zDigital_notch));

a_notch = real(manualPoly(pDigital_notch));


% Normalize gain according to Chebyshev prototype parity

if mod(N_notch,2)==0
    targetGain_notch = 10^(-Rp_notch/20);
else
    targetGain_notch = 1;
end

K_notch = targetGain_notch*sum(a_notch)/sum(b_notch);

b_notch = K_notch*b_notch;


%% Step 9: Display Coefficients

fprintf('\n===== NOTCH NUMERATOR COEFFICIENTS =====\n');
disp(b_notch);

fprintf('\n===== NOTCH DENOMINATOR COEFFICIENTS =====\n');
disp(a_notch);


%% Step 10: Check Stability

maxPole_notch = max(abs(pDigital_notch));

fprintf('Maximum Pole Magnitude = %.8f\n',maxPole_notch);

if all(abs(pDigital_notch)<1)
    fprintf('Notch Filter is STABLE.\n');
else
    fprintf('Notch Filter is UNSTABLE.\n');
end


%% 3. CHEBYSHEV TYPE I LOW-PASS FILTER
% Reduce High Frequency Muscle Noise

fprintf('\n========== CHEBYSHEV LOW-PASS FILTER ==========\n');


%% Step 1: Filter Specifications

Fp_low = 100;
Fstop_low = 110;

Rp_low = 1;
As_low = 40;


%% Step 2: Prewarping

Op_low = 2*Fs*tan(pi*Fp_low/Fs);
Os_low = 2*Fs*tan(pi*Fstop_low/Fs);


%% Step 3: Calculate Chebyshev Order

epsilon_low = sqrt(10^(Rp_low/10)-1);

N_real_low = acosh(sqrt((10^(As_low/10)-1) ...
                /epsilon_low^2)) / acosh(Os_low/Op_low);

N_low = ceil(N_real_low);

fprintf('\n===== LOW-PASS FILTER ORDER =====\n');
fprintf('Calculated Order = %.6f\n',N_real_low);
fprintf('Selected Order = %d\n',N_low);


%% Step 4: Calculate Chebyshev Prototype Poles

mu_low = asinh(1/epsilon_low)/N_low;

alpha_low = sinh(mu_low);
beta_low = cosh(mu_low);

pLP_low = zeros(1,N_low);

for k = 1:N_low

    theta = (2*k-1)*pi/(2*N_low);

    pLP_low(k) = -alpha_low*sin(theta) ...
                 +1i*beta_low*cos(theta);

end


%% Step 5: Scale Poles to Desired Cutoff

pAnalog_low = Op_low*pLP_low;


%% Step 6: Bilinear Transformation

pDigital_low = (2*Fs+pAnalog_low)./(2*Fs-pAnalog_low);


%% Step 7: Calculate Digital Zeros

zDigital_low = -ones(1,N_low);


%% Step 8: Calculate Filter Coefficients

b_low = real(manualPoly(zDigital_low));

a_low = real(manualPoly(pDigital_low));


%% Step 9: Normalize Gain at DC

if mod(N_low,2)==0
    targetGain_low = 10^(-Rp_low/20);
else
    targetGain_low = 1;
end

K_low = targetGain_low*sum(a_low)/sum(b_low);

b_low = K_low*b_low;


%% Step 10: Display Coefficients

fprintf('\n===== LOW-PASS NUMERATOR COEFFICIENTS =====\n');
disp(b_low);

fprintf('\n===== LOW-PASS DENOMINATOR COEFFICIENTS =====\n');
disp(a_low);


%% Step 11: Check Stability

maxPole_low = max(abs(pDigital_low));

fprintf('Maximum Pole Magnitude = %.8f\n',maxPole_low);

if all(abs(pDigital_low)<1)
    fprintf('Low-Pass Filter is STABLE.\n');
else
    fprintf('Low-Pass Filter is UNSTABLE.\n');
end


%% 4. APPLY FILTERS TO NOISY ECG SIGNAL

fprintf('\n========== APPLYING FILTERS TO ECG ==========\n');


% Apply High-Pass Filter

y_hp = manualIIR(x,b_hp,a_hp);


% Apply Notch Filter

y_notch = manualIIR(x,b_notch,a_notch);


% Apply Low-Pass Filter

y_low = manualIIR(x,b_low,a_low);


% Apply All Three Filters in Cascade

y1 = manualIIR(x,b_hp,a_hp);

y2 = manualIIR(y1,b_notch,a_notch);

y_final = manualIIR(y2,b_low,a_low);


%% 5. TIME VECTOR

L = length(x);

t = (0:L-1)'/Fs;


%% 6. PLOT INDIVIDUAL FILTER RESULTS

figure;

subplot(4,1,1);
plot(t,x);
title('Noisy ECG Signal');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(4,1,2);
plot(t,y_hp);
title('High-Pass Filter Output');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(4,1,3);
plot(t,y_notch);
title('Notch Filter Output');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;

subplot(4,1,4);
plot(t,y_low);
title('Low-Pass Filter Output');
xlabel('Time (seconds)');
ylabel('Amplitude');
grid on;


%% 7. ORIGINAL VS FINAL FILTERED ECG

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


%% 8. FREQUENCY RESPONSE OF ALL FILTERS

freq = linspace(0,Fs/2,10000);

[H_hp,mag_hp,phase_hp] = manualResponse(b_hp,a_hp,freq,Fs);

[H_notch,mag_notch,phase_notch] = ...
    manualResponse(b_notch,a_notch,freq,Fs);

[H_low,mag_low,phase_low] = ...
    manualResponse(b_low,a_low,freq,Fs);


%% 9. MAGNITUDE RESPONSES

figure;

subplot(3,1,1);
plot(freq,mag_hp);
title('Chebyshev High-Pass Magnitude Response');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
grid on;

subplot(3,1,2);
plot(freq,mag_notch);
title('Chebyshev Notch Magnitude Response');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
grid on;

subplot(3,1,3);
plot(freq,mag_low);
title('Chebyshev Low-Pass Magnitude Response');
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
grid on;


%% 10. PHASE RESPONSES

figure;

subplot(3,1,1);
plot(freq,phase_hp);
title('High-Pass Phase Response');
xlabel('Frequency (Hz)');
ylabel('Phase (Degrees)');
grid on;

subplot(3,1,2);
plot(freq,phase_notch);
title('Notch Phase Response');
xlabel('Frequency (Hz)');
ylabel('Phase (Degrees)');
grid on;

subplot(3,1,3);
plot(freq,phase_low);
title('Low-Pass Phase Response');
xlabel('Frequency (Hz)');
ylabel('Phase (Degrees)');
grid on;


%% 11. IMPULSE AND STEP RESPONSES

L_response = 500;

impulse = zeros(L_response,1);
impulse(1) = 1;

stepInput = ones(L_response,1);


% High-Pass

impulse_hp = manualIIR(impulse,b_hp,a_hp);
step_hp = manualIIR(stepInput,b_hp,a_hp);


% Notch

impulse_notch = manualIIR(impulse,b_notch,a_notch);
step_notch = manualIIR(stepInput,b_notch,a_notch);


% Low-Pass

impulse_low = manualIIR(impulse,b_low,a_low);
step_low = manualIIR(stepInput,b_low,a_low);


figure;

subplot(3,2,1);
plot(0:L_response-1,impulse_hp);
title('High-Pass Impulse Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;

subplot(3,2,2);
plot(0:L_response-1,step_hp);
title('High-Pass Step Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;

subplot(3,2,3);
plot(0:L_response-1,impulse_notch);
title('Notch Impulse Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;

subplot(3,2,4);
plot(0:L_response-1,step_notch);
title('Notch Step Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;

subplot(3,2,5);
plot(0:L_response-1,impulse_low);
title('Low-Pass Impulse Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;

subplot(3,2,6);
plot(0:L_response-1,step_low);
title('Low-Pass Step Response');
xlabel('Sample');
ylabel('Amplitude');
grid on;


%% 12. POLE-ZERO PLOTS

theta = linspace(0,2*pi,500);

unitCircleX = cos(theta);
unitCircleY = sin(theta);


figure;

subplot(1,3,1);

plot(unitCircleX,unitCircleY,'--');
hold on;

plot(real(pDigital_hp),imag(pDigital_hp), ...
     'x','MarkerSize',8);

plot(real(zDigital_hp),imag(zDigital_hp), ...
     'o','MarkerSize',8);

title('High-Pass Pole-Zero Plot');
xlabel('Real');
ylabel('Imaginary');
axis equal;
grid on;
legend('Unit Circle','Poles','Zeros');


subplot(1,3,2);

plot(unitCircleX,unitCircleY,'--');
hold on;

plot(real(pDigital_notch),imag(pDigital_notch), ...
     'x','MarkerSize',8);

plot(real(zDigital_notch),imag(zDigital_notch), ...
     'o','MarkerSize',8);

title('Notch Pole-Zero Plot');
xlabel('Real');
ylabel('Imaginary');
axis equal;
grid on;
legend('Unit Circle','Poles','Zeros');


subplot(1,3,3);

plot(unitCircleX,unitCircleY,'--');
hold on;

plot(real(pDigital_low),imag(pDigital_low), ...
     'x','MarkerSize',8);

plot(real(zDigital_low),imag(zDigital_low), ...
     'o','MarkerSize',8);

title('Low-Pass Pole-Zero Plot');
xlabel('Real');
ylabel('Imaginary');
axis equal;
grid on;
legend('Unit Circle','Poles','Zeros');


%% 13. FILTER SPECIFICATION VALIDATION

% High-Pass validation

stopIndices_hp = freq <= Fstop;
passIndices_hp = freq >= Fp;

stopMagnitude_hp = mag_hp(stopIndices_hp);
passMagnitude_hp = mag_hp(passIndices_hp);

stopAttenuation_hp = -max(stopMagnitude_hp);

passRipple_hp = max(passMagnitude_hp)-min(passMagnitude_hp);


% Notch validation

stopIndices_notch = freq >= Fstop1 & freq <= Fstop2;

passIndices_notch = freq <= Fp1 | freq >= Fp2;

stopMagnitude_notch = mag_notch(stopIndices_notch);
passMagnitude_notch = mag_notch(passIndices_notch);

stopAttenuation_notch = -max(stopMagnitude_notch);

passRipple_notch = max(passMagnitude_notch) ...
                   -min(passMagnitude_notch);


% Low-Pass validation

passIndices_low = freq <= Fp_low;
stopIndices_low = freq >= Fstop_low;

passMagnitude_low = mag_low(passIndices_low);
stopMagnitude_low = mag_low(stopIndices_low);

stopAttenuation_low = -max(stopMagnitude_low);

passRipple_low = max(passMagnitude_low)-min(passMagnitude_low);


%% Display Validation Results

fprintf('\n========== FILTER VALIDATION ==========\n');

fprintf('\nHIGH-PASS FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAttenuation_hp);
fprintf('Passband Ripple = %.4f dB\n',passRipple_hp);

fprintf('\nNOTCH FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAttenuation_notch);
fprintf('Passband Ripple = %.4f dB\n',passRipple_notch);

fprintf('\nLOW-PASS FILTER\n');
fprintf('Stopband Attenuation = %.4f dB\n',stopAttenuation_low);
fprintf('Passband Ripple = %.4f dB\n',passRipple_low);


%% 14. MANUAL IIR FILTER FUNCTION

function y = manualIIR(x,b,a)

    x = x(:).';
    b = b(:).';
    a = a(:).';

    L = length(x);

    y = zeros(1,L);

    for n = 1:L

        % Feedforward

        for k = 1:length(b)

            idx = n-k+1;

            if idx > 0

                y(n) = y(n)+b(k)*x(idx);

            end

        end

        % Feedback

        for k = 2:length(a)

            idx = n-k+1;

            if idx > 0

                y(n) = y(n)-a(k)*y(idx);

            end

        end

        y(n) = y(n)/a(1);

    end

    y = y(:);

end


%% 15. MANUAL POLYNOMIAL COEFFICIENT CALCULATION

function coefficients = manualPoly(rootsArray)

    coefficients = 1;

    for k = 1:length(rootsArray)

        newCoefficients = zeros(1,length(coefficients)+1);

        for j = 1:length(coefficients)

            newCoefficients(j) = ...
                newCoefficients(j)+coefficients(j);

            newCoefficients(j+1) = ...
                newCoefficients(j+1) ...
                -rootsArray(k)*coefficients(j);

        end

        coefficients = newCoefficients;

    end

end


%% 16. MANUAL FREQUENCY RESPONSE CALCULATION

function [H,magnitudeDB,phaseDegree] = ...
    manualResponse(b,a,freq,Fs)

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

    magnitudeDB = 20*log10(abs(H)+eps);

    phaseDegree = unwrap(angle(H))*180/pi;

end

