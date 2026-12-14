clear;
clc;
close all;

% ========================================================
% Radar parameters
% ========================================================

c = 299792458;

f_start = 58.1e9;
f_stop = 63.1e9;
B = f_stop - f_start;

t_chirp = 100e-6;
S = B/t_chirp;

fs_sim = 40e6;
dt = 1/fs_sim;
adc_fs = 8e6;

antenna_gain = 3;
if_gain = 700;

lambda = c/((f_start + f_stop)/2);

t = (0:round(t_chirp*fs_sim)-1)*dt;

% ========================================================
% Target configuration
% ========================================================

range_resolution = c/(2*B);

target_range = 20*range_resolution;

target_ranges = [target_range, 3*target_range];
target_rcs = [1, 1e-4];

% Three uniformly distributed phase states
M = 3;
phase_set = 2*pi*(0:M-1)/M;

% Fourth-order nonlinearity
coeff = [1, 0.2, 1, 1];

% Generate fixed reference chirp
lo = Chirp_Gen(t, f_start, S, 0, true);

% ADC sampling
downsample_factor = round(fs_sim/adc_fs);
adc_idx = 1:downsample_factor:length(t);

ADC_all = zeros(M, length(adc_idx));
ADC_ref = zeros(M, length(adc_idx));

amplitude = zeros(1, 2);
delay = zeros(1, 2);

% ========================================================
% Simulation
% ========================================================

for k = 1:M

    tx_phase = phase_set(k);

    % Superposition of target reflections
    rx = complex(zeros(size(t)));

    for p = 1:2

        [rx_target, amplitude(p), delay(p)] = ...
            channel_propagation_model( ...
            t, c, lambda, antenna_gain, ...
            f_start, S, tx_phase, ...
            target_ranges(p), target_rcs(p), true);

        rx = rx + rx_target;

    end

    % Mixing and IF filtering
    mixed = mixer(lo, rx, true);

    [if_linear, b, a] = ...
        If_Amp_LowPass_Filter(dt, mixed, if_gain);

    % Theoretical IF amplitudes
    if k == 1

        omega = 2*pi*S*delay/fs_sim;

        H_if = freqz(b, a, omega);

        A = (if_gain/2)*amplitude.*abs(H_if(:).');

    end

    % Nonlinear and linear signals
    if_nonlinear = Nonlinearity(if_linear, coeff);
    if_reference = coeff(1)*if_linear;

    % ADC sampling
    adc = if_nonlinear(adc_idx);
    ref = if_reference(adc_idx);

    % DC removal
    ADC_all(k, :) = adc - mean(adc);
    ADC_ref(k, :) = ref - mean(ref);

end

% FFT processing and plotting
FFT_ADC(ADC_all, ADC_ref, phase_set, ...
    adc_fs, c, S, target_range, coeff, A);