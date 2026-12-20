clear;
clc;
close all;

% ========================================================
% Radar parameters
% ========================================================

c = 299792458;

f_start = 58.1e9;
f_stop = 63.1e9;

B = f_stop-f_start;

T = 100e-6;
S = B/T;

lambda = c/mean([f_start f_stop]);

fs_sim = 40e6;
adc_fs = 8e6;

if_gain = 700;
antenna_gain = 3;

% ========================================================
% Target configuration
% ========================================================

R = 20*c/(2*B);
rcs = 1;

% Linear IF to isolate DAC quantization error
coeff = 1;

% ========================================================
% DAC parameters
% ========================================================

bits = 12;
A = 0.9;

f_DAC = 1e6;
fs_DAC = 12e9;

f_LO = f_start-f_DAC;

% ========================================================
% Phase diversity
% ========================================================

K = 8;

phase_set = 2*pi*(0:K-1)/K;

f_mark = 400e3;

% ========================================================
% Simulation 1: Mathematical model verification
% ========================================================

tau = 2*R/c;

check = Verify_Model( ...
    A,bits,f_DAC,S,T,tau,K,f_mark);

% ========================================================
% Simulation 2: Complete sampled receiver
% ========================================================

t = (0:round(T*fs_DAC)-1)'/fs_DAC;

ADC = zeros(round(T*adc_fs),3,K);

for k = 1:K

    phi = phase_set(k);

    tx = Chirp_Gen( ...
        t,f_DAC,S,phi,A,bits);

    rx = channel_propagation_model( ...
        tx,fs_DAC,f_LO,c,lambda, ...
        antenna_gain,R,rcs);

    mixed = mixer( ...
        tx,rx,phi,fs_DAC,tau);

    x = If_Amp_LowPass_Filter( ...
        mixed,fs_DAC,fs_sim,if_gain);

    y = Nonlinearity(x,coeff);

    % ADC sampling
    ADC(:,:,k) = y(1:fs_sim/adc_fs:end,:);

end

% ========================================================
% FFT processing
% ========================================================

[S_rms,err_IF] = FFT_ADC( ...
    ADC,phase_set,adc_fs,f_mark);

% ========================================================
% Main results
% ========================================================

fprintf('\nSIMULATION RESULTS\n');
fprintf('--------------------------------------\n');

fprintf('DAC harmonic relative error: %.3e\n', ...
    check.errH);

fprintf('RMS suppression: %.3f dB\n', ...
    S_rms);

fprintf('First-order IF relative error: %.3e\n', ...
    err_IF);