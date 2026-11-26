
function main

clc; close all;
rng(1);

%% Radar parameters
c = 299792458;

f_start = 58.1e9;
f_stop = 63.1e9;
t_chirp = 100e-6;
S = (f_stop - f_start) / t_chirp;
lambda = c / ((f_start + f_stop) / 2);

antenna_gain = 3;
if_gain = 700;
adc_fs = 2e6;
fs_if = 8e6;

target_A_range = 0.6;
target_A_rcs = 1;

target_B_range = 1.2;
target_B_rcs = 0.001;

a1 = 1;
a2 = 0.2;

phase_set = [0, pi/2, pi, 3*pi/2];
K = numel(phase_set);

%% Monte Carlo parameters
sigma_deg = [0.1 0.25 0.5 1 2 3 5 10 15];
num_trials = 2000;
print_every = 100;

%% Precompute IF responses
% Simulate directly at IF to avoid the 60 GHz carrier.
% Linear filtering is performed once for each basis signal.

decimation = round(fs_if / adc_fs);

assert(abs(fs_if / adc_fs - decimation) < 1e-12, ...
    'IF rate must be an integer multiple of ADC rate.');

t = (0:round(t_chirp * fs_if)-1) / fs_if;

[b, a] = butter(2, 800e3 / (fs_if/2), 'low');

[cA, sA] = target_if_basis( ...
    t, target_A_range, target_A_rcs, ...
    c, lambda, antenna_gain, f_start, S, ...
    if_gain, b, a, decimation);

[cB, sB] = target_if_basis( ...
    t, target_B_range, target_B_rcs, ...
    c, lambda, antenna_gain, f_start, S, ...
    if_gain, b, a, decimation);

%% FFT setup
N = numel(cA);

range_resolution = c * adc_fs / (2*S*N);
bin_B = round(target_B_range/range_resolution) + 1;

assert(bin_B <= floor(N/2)+1, ...
    'Target B is outside the positive FFT range.');

w = hann(N).';
w = w / mean(w);

n = 0:N-1;

% DFT kernel at the target-B bin
fft_kernel = w .* exp(-1j*2*pi*(bin_B-1)*n/N);

%% Noiseless reference
[D0_before, D0_after, B0_before, B0_after] = ...
    evaluate_trial( ...
        zeros(K,1), phase_set, ...
        cA, sA, cB, sB, a1, a2, fft_kernel);

fprintf('Target A: %.2f m\n', target_A_range);
fprintf('Target B: %.2f m\n', target_B_range);
fprintf('Target B FFT bin: %d\n', bin_B);

fprintf('Ideal H2 suppression: %.2f dB\n\n', ...
    20*log10((abs(D0_before)+eps) / ...
             (abs(D0_after)+eps)));

%% Monte Carlo simulation
suppression_mc = zeros(size(sigma_deg));
recovery_before = zeros(size(sigma_deg));
recovery_after = zeros(size(sigma_deg));

for j = 1:numel(sigma_deg)

    sigma_rad = sigma_deg(j) * pi/180;

    D_before = complex(zeros(num_trials,1));
    D_after  = complex(zeros(num_trials,1));

    B_before = complex(zeros(num_trials,1));
    B_after  = complex(zeros(num_trials,1));

    fprintf('RMS phase error: %.2f deg\n', sigma_deg(j));

    for trial = 1:num_trials

        % Independent Gaussian error for each chirp
        phase_error = sigma_rad * randn(K,1);

        [D_before(trial), D_after(trial), ...
         B_before(trial), B_after(trial)] = ...
            evaluate_trial( ...
                phase_error, phase_set, ...
                cA, sA, cB, sB, ...
                a1, a2, fft_kernel);

        % Print progress every 100 trials
        if mod(trial, print_every) == 0 || ...
                trial == num_trials

            running_suppression = 10*log10( ...
                mean(abs(D_before(1:trial)).^2) / ...
                max(mean(abs(D_after(1:trial)).^2), eps));

            fprintf( ...
                '  %4d/%d trials | H2 suppression: %.2f dB\n', ...
                trial, num_trials, running_suppression);
        end
    end

    %% Harmonic suppression
    suppression_mc(j) = 10*log10( ...
        mean(abs(D_before).^2) / ...
        mean(abs(D_after).^2));

    %% Target-B recovery error
    % The linear contribution of target A is excluded.
    % Compare against the noiseless linear B-only reference.

    recovered_before = B_before + D_before;
    recovered_after = B_after + D_after;

    recovery_before(j) = 20*log10( ...
        sqrt(mean(abs(recovered_before - B0_before).^2)) ...
        / abs(B0_before));

    recovery_after(j) = 20*log10( ...
        sqrt(mean(abs(recovered_after - B0_after).^2)) ...
        / abs(B0_after));

    fprintf( ...
        'Completed %.2f deg: suppression = %.2f dB\n\n', ...
        sigma_deg(j), suppression_mc(j));

end

%% Results table
results = table( ...
    sigma_deg(:), ...
    suppression_mc(:), ...
    recovery_before(:), ...
    recovery_after(:), ...
    'VariableNames', { ...
    'RMSPhaseError_deg', ...
    'H2_Suppression_dB', ...
    'B_Error_Before_dB', ...
    'B_Error_After_dB'});

disp(results);

%% Figure 1: H2 suppression
figure('Color','w');

semilogx(sigma_deg, suppression_mc, '-o', ...
    'LineWidth', 2, 'MarkerSize', 7);

grid on;

xlabel('RMS Phase Error (degrees)');
ylabel('H2 Suppression (dB)');
title('Harmonic Suppression Under Phase Errors');

set(gca, 'FontSize', 12);

%% Figure 2: Target-B recovery
figure('Color','w');

semilogx(sigma_deg, recovery_before, '--o', ...
    'LineWidth', 2, 'MarkerSize', 7);
hold on;

semilogx(sigma_deg, recovery_after, '-o', ...
    'LineWidth', 2, 'MarkerSize', 7);

grid on;

xlabel('RMS Phase Error (degrees)');
ylabel('RMS Complex Target-B Recovery Error (dB)');
title('Weak-Target Recovery Under Phase Errors');

legend('Before Phase Diversity', ...
       'After Phase Diversity', ...
       'Location', 'best');

set(gca, 'FontSize', 12);

end

%% Helper: IF response for a single target
function [cos_adc, sin_adc] = target_if_basis( ...
    t, range, rcs, c, lambda, antenna_gain, ...
    f_start, S, if_gain, b, a, decimation)

    tau = 2*range/c;

    amplitude = sqrt( ...
        rcs*lambda^2*antenna_gain^2 / ...
        (64*pi^3*range^4));

    % Low-frequency term after mixing
    theta = 2*pi*( ...
        f_start*tau + S*tau*t - 0.5*S*tau^2);

    valid = double(t >= tau);

    cos_if = 0.5*amplitude*cos(theta).*valid;
    sin_if = 0.5*amplitude*sin(theta).*valid;

    cos_filtered = if_gain*filter(b, a, cos_if);
    sin_filtered = if_gain*filter(b, a, sin_if);

    cos_adc = cos_filtered(1:decimation:end);
    sin_adc = sin_filtered(1:decimation:end);

end

%% Helper: Evaluate one Monte Carlo realization
function [D_before, D_after, B_before, B_after] = ...
    evaluate_trial( ...
    phase_error, phase_set, ...
    cA, sA, cB, sB, a1, a2, fft_kernel)

    % Actual transmitted phases
    actual_phase = phase_set(:) + phase_error;

    % Filtered IF contributions from both targets
    xA = cos(actual_phase)*cA + ...
         sin(actual_phase)*sA;

    xB = cos(actual_phase)*cB + ...
         sin(actual_phase)*sB;

    x = xA + xB;

    % Quadratic nonlinearity
    distortion = a2*x.^2;

    % Linear B-only reference
    linear_B = a1*xB;

    % DC removal and complex FFT-bin extraction
    D = (distortion - mean(distortion,2)) ...
        * fft_kernel.';

    B = (linear_B - mean(linear_B,2)) ...
        * fft_kernel.';

    % Compensation with nominal phases, not actual phases
    correction = exp(1j*phase_set(:));

    D_before = D(1);
    D_after = mean(D.*correction);

    B_before = B(1);
    B_after = mean(B.*correction);

end
