
function H2_after = FFT_ADC( ...
    ADC_all, phase_set, adc_fs, ...
    c, S, target_range)

M = length(phase_set);
N = size(ADC_all, 2);

num_trials = size(ADC_all, 1)/M;

% ====================================================
% FFT
% ====================================================

% Symmetric Hann window without zero padding
w = hann(N, 'symmetric').';

N_fft = N;

% FFT with coherent gain normalization
Y = fft(ADC_all.*w, N_fft, 2)/sum(w);

% ====================================================
% Positive-frequency spectrum
% ====================================================

positive = 1:(floor(N_fft/2)+1);

Y = Y(:, positive);

f = (0:floor(N_fft/2))*adc_fs/N_fft;

range_axis = c*f/(2*S);

% ====================================================
% Locate second harmonic
% ====================================================

H2_range = 2*target_range;

[~, idx_H2] = min(abs( ...
    range_axis - H2_range));

% Extract second harmonic from each capture
H2 = Y(:, idx_H2);

% Arrange phase states and Monte Carlo trials
H2 = reshape(H2, M, num_trials);

% ====================================================
% Phase compensation
% ====================================================

% Compensation based on intended phase states
correction = exp(1j*phase_set(:).');

% ====================================================
% Coherent averaging
% ====================================================

H2_after = correction*H2/M;

end
