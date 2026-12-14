
clear;
clc;
close all;

rng(1, 'twister');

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

f_beat = 2*S*target_range/c;

% ========================================================
% Nonlinearity parameters
% ========================================================

coeff = [1, 0.2, 1, 1];

% ========================================================
% Phase configuration
% ========================================================

M = 3;

phase_set = 2*pi*(0:M-1)/M;

phase_error_std_deg = [ ...
    0.01, 0.02, 0.05, ...
    0.1, 0.2, 0.25, 0.5, ...
    1, 2, 3, 5, 10];

phase_error_std_rad = deg2rad(phase_error_std_deg);

% ========================================================
% Monte Carlo configuration
% ========================================================

num_trials = 1000;
batch_size = 100;

% Independent Gaussian errors across states and trials
error_draws = randn(M, num_trials);

suppression_sim = zeros(size(phase_error_std_deg));

% ========================================================
% Generate nominal complex IF signal
% ========================================================

% Reference chirp
lo = Chirp_Gen(t, f_start, S, 0, true);

% Superposition of target reflections
rx = complex(zeros(size(t)));

for p = 1:length(target_ranges)

    rx_target = channel_propagation_model( ...
        t, c, lambda, antenna_gain, ...
        f_start, S, 0, ...
        target_ranges(p), target_rcs(p), true);

    rx = rx + rx_target;

end

% Complex difference-frequency mixer output
mixed = mixer(lo, rx);

% IF amplification and time-domain filtering
if_complex = If_Amp_LowPass_Filter( ...
    dt, mixed, if_gain);

% ========================================================
% ADC sampling
% ========================================================

downsample_factor = round(fs_sim/adc_fs);

adc_idx = 1:downsample_factor:length(t);

if_complex = if_complex(adc_idx);

% ========================================================
% Reference H2 amplitude before phase diversity
% ========================================================

if_reference = real(if_complex);

ADC_reference = Nonlinearity(if_reference, coeff);

ADC_reference = ADC_reference - mean(ADC_reference);

H2_before = abs(FFT_ADC( ...
    ADC_reference, 0, adc_fs, c, S, target_range));

% ========================================================
% Ideal phase-diversity suppression
% ========================================================

phase_rotation = exp(-1j*phase_set(:));

if_ideal = real(phase_rotation*if_complex);

ADC_ideal = Nonlinearity(if_ideal, coeff);

ADC_ideal = ADC_ideal - mean(ADC_ideal, 2);

H2_ideal = FFT_ADC( ...
    ADC_ideal, phase_set, adc_fs, ...
    c, S, target_range);

suppression_ideal = 20*log10( ...
    H2_before/abs(H2_ideal));

% ========================================================
% Phase-error simulation
% ========================================================

for p = 1:length(phase_error_std_deg)

    sigma_phi = phase_error_std_rad(p);

    H2_after = complex(zeros(1, num_trials));

    % Process trials in batches to reduce memory usage
    for first = 1:batch_size:num_trials

        trials = first:min( ...
            first + batch_size - 1, num_trials);

        % ------------------------------------------------
        % Introduce independent Gaussian phase errors
        % ------------------------------------------------

        phase_error = sigma_phi*error_draws(:, trials);

        phi_actual = phase_set(:) + phase_error;

        % ------------------------------------------------
        % Generate real-valued IF signals
        % ------------------------------------------------

        phase_rotation = exp(-1j*phi_actual(:));

        if_linear = real(phase_rotation*if_complex);

        % ------------------------------------------------
        % Apply fourth-order nonlinearity
        % ------------------------------------------------

        ADC_all = Nonlinearity(if_linear, coeff);

        % Remove DC from every capture
        ADC_all = ADC_all - mean(ADC_all, 2);

        % ------------------------------------------------
        % FFT and nominal phase compensation
        % ------------------------------------------------

        H2_after(trials) = FFT_ADC( ...
            ADC_all, phase_set, ...
            adc_fs, c, S, target_range);

    end

    % ----------------------------------------------------
    % Suppression based on residual RMS magnitude
    % ----------------------------------------------------

    H2_rms = sqrt(mean(abs(H2_after).^2));

    suppression_sim(p) = 20*log10( ...
        H2_before/H2_rms);

end

% ========================================================
% Print simulation results
% ========================================================

fprintf('\nPHASE ERROR ANALYSIS\n');
fprintf('============================================\n');

fprintf('Number of phase states: %d\n', M);
fprintf('Monte Carlo trials:     %d\n', num_trials);

fprintf('Strong target range:    %.4f m\n', ...
    target_ranges(1));

fprintf('Weak target range:      %.4f m\n', ...
    target_ranges(2));

fprintf('Beat frequency (A):     %.2f kHz\n', ...
    f_beat/1e3);

fprintf('ADC sampling rate:      %.2f MHz\n', ...
    adc_fs/1e6);

fprintf('Samples per chirp:      %d\n', ...
    length(if_complex));

fprintf('Ideal H2 suppression:   %.2f dB\n', ...
    suppression_ideal);

fprintf('\n');

fprintf('%15s %20s\n', ...
    'RMS Error (deg)', 'Suppression (dB)');

fprintf('---------------------------------------\n');

for p = 1:length(phase_error_std_deg)

    fprintf('%15.3f %20.2f\n', ...
        phase_error_std_deg(p), ...
        suppression_sim(p));

end
