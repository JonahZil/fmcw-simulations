function FFT_ADC(ADC_all, ADC_ref, phase_set, ...
    adc_fs, c, S, target_range, coeff, A)

    M = size(ADC_all, 1);
    N = size(ADC_all, 2);

    % ====================================================
    % FFT
    % ====================================================

    % Symmetric Hann window without zero padding
    w = hann(N, 'symmetric').';
    N_fft = N;

    Y = fft(ADC_all.*w, N_fft, 2)/sum(w);
    Y_ref = fft(ADC_ref.*w, N_fft, 2)/sum(w);

    % Before phase cycling
    Y_before = Y(1, :);

    % Phase compensation and coherent averaging
    correction = exp(1j*phase_set(:).');

    Y_after = correction*Y/M;
    Y_linear = correction*Y_ref/M;

    % Positive-frequency spectrum
    positive = 1:(floor(N_fft/2)+1);

    Y_before = Y_before(positive);
    Y_after = Y_after(positive);
    Y_linear = Y_linear(positive);

    f = (0:floor(N_fft/2))*adc_fs/N_fft;
    range_axis = c*f/(2*S);

    % ====================================================
    % Locate H1-H4
    % ====================================================

    harmonic_ranges = (1:4)*target_range;

    idx = zeros(1, 4);

    for n = 1:4

        [~, idx(n)] = min(abs( ...
            range_axis - harmonic_ranges(n)));

    end

    % ====================================================
    % Simulated performance
    % ====================================================

    % H1 amplitude change
    H1_change = 20*log10( ...
        abs(Y_after(idx(1)))/ ...
        abs(Y_before(idx(1))));

    % H2 suppression
    H2_sim = 20*log10( ...
        abs(Y_before(idx(2)))/ ...
        abs(Y_after(idx(2))));

    % H3 weak-target recovery error
    H3_sim = 20*log10( ...
        abs(Y_after(idx(3)))/ ...
        abs(Y_linear(idx(3))));

    % H4 amplitude change
    H4_sim = 20*log10( ...
        abs(Y_after(idx(4)))/ ...
        abs(Y_before(idx(4))));

    % ====================================================
    % Theoretical predictions
    % ====================================================

    a1 = coeff(1);
    a3 = coeff(3);

    As = A(1);
    Aw = A(2);

    % Predicted weak-target recovery error
    H3_pred = 20*log10(abs( ...
        1 + 3*a3*As^2/(2*a1) ...
          + 3*a3*Aw^2/(4*a1)));

    % Predicted change of the isolated fourth harmonic
    H4_pred = 0;

    % ====================================================
    % Print results
    % ====================================================

    fprintf('\nSIMULATION RESULTS\n');
    fprintf('--------------------------------------\n');

    fprintf('H1 amplitude change: %+.2f dB\n', ...
        H1_change);

    fprintf('\nH2 suppression: %.2f dB\n', ...
        H2_sim);

    fprintf('\nH3 recovery error:\n');
    fprintf('Simulated: %+.2f dB\n', H3_sim);
    fprintf('Predicted: %+.2f dB\n', H3_pred);

    fprintf('\nH4 amplitude change:\n');
    fprintf('Simulated: %+.2f dB\n', H4_sim);
    fprintf('Predicted: %+.2f dB (isolated H4)\n', ...
        H4_pred);

    % ====================================================
    % Normalize spectra relative to H1
    % ====================================================

    reference = abs(Y_before(idx(1)));

    mag_before = 20*log10(max( ...
        abs(Y_before)/reference, realmin));

    mag_after = 20*log10(max( ...
        abs(Y_after)/reference, realmin));

    % ====================================================
    % Figure
    % ====================================================

    figure('Color', 'w', ...
        'Position', [100, 100, 1200, 650]);

    hold on;

    p1 = plot(range_axis, mag_before, ...
        'Color', [0, 0.447, 0.698], ...
        'LineWidth', 1.8);

    p2 = plot(range_axis, mag_after, ...
        'Color', [0.835, 0.369, 0], ...
        'LineStyle', '--', ...
        'LineWidth', 1.8);

    % ====================================================
    % H1: Strong target
    % ====================================================

    r = range_axis(idx(1));
    y_peak = mag_before(idx(1));

    text(r, y_peak+2, ...
        {'H_1', 'Strong target, Unchanged'}, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 20);

    % ====================================================
    % H2: Harmonic suppression
    % ====================================================

    r = range_axis(idx(2));

    y_top = mag_before(idx(2));
    y_bottom = mag_after(idx(2));

    % Arrow directly at harmonic frequency
    suppression_arrow(r, y_top, y_bottom);

    % Annotation position
    x_text = r + 0.12;
    y_text = y_top + 12;

    % Leader line starting near top of arrow
    y_anchor = y_top - 0.15*(y_top-y_bottom);

    plot([r, x_text-0.015], ...
         [y_anchor, y_text], ...
         'k-', ...
         'LineWidth', 0.8, ...
         'HandleVisibility', 'off');

    text(x_text, y_text, ...
        {'H_2', ...
         sprintf('Suppression: %.1f dB', H2_sim)}, ...
        'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 20);

    % ====================================================
    % H3: Weak-target recovery
    % ====================================================

    r = range_axis(idx(3));

    y_top = mag_before(idx(3));
    y_bottom = mag_after(idx(3));

    % Arrow directly at harmonic frequency
    suppression_arrow(r, y_top, y_bottom);

    % Annotation position
    x_text = r + 0.10;
    y_text = y_top + 14;

    % Leader line from arrow
    y_anchor = (y_top+y_bottom)/2;

    plot([r, x_text-0.015], ...
         [y_anchor, y_text], ...
         'k-', ...
         'LineWidth', 0.8, ...
         'HandleVisibility', 'off');

    text(x_text, y_text, ...
        {'H_3: Weak target recovered', ...
         sprintf('Sim. error: %+.2f dB', H3_sim), ...
         sprintf('Pred. error: %+.2f dB', H3_pred)}, ...
        'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 20);

    % ====================================================
    % H4: Preserved harmonic
    % ====================================================

    r = range_axis(idx(4));

    y_peak = max( ...
        mag_before(idx(4)), ...
        mag_after(idx(4)));

    % Annotation positioned to the left of H4
    x_text = r - 0.12;
    y_text = y_peak + 6;

    % Leader line from harmonic peak
    plot([r, x_text+0.015], ...
         [y_peak, y_text], ...
         'k-', ...
         'LineWidth', 0.8, ...
         'HandleVisibility', 'off');

    text(x_text, y_text, ...
        {'H_4: Preserved', ...
         sprintf('Sim: %+.2f dB', H4_sim), ...
         sprintf('Pred: %.0f dB', H4_pred)}, ...
        'HorizontalAlignment', 'right', ...
        'VerticalAlignment', 'bottom', ...
        'FontSize', 20);

    % ====================================================
    % Axis formatting
    % ====================================================

    xlabel('Apparent range (m)', ...
        'FontSize', 20);

    ylabel('Normalized magnitude (dB)', ...
        'FontSize', 20);

    xlim([0.3, 2.5]);

    % Automatically accommodate H2 suppression
    y_min = min(-120, ...
        20*floor((mag_after(idx(2))-10)/20));

    ylim([y_min, 25]);

    xticks(0.3:0.2:2.5);
    yticks(y_min:20:20);

    % ====================================================
    % Legend
    % ====================================================

    legend([p1, p2], ...
        {'Before phase cycling', ...
         'After phase cycling (3 Phase States)'}, ...
        'Location', 'northoutside', ...
        'Orientation', 'horizontal', ...
        'FontSize', 20, ...
        'TextColor', 'k', ...
        'Box', 'off');

    % ====================================================
    % Figure appearance
    % ====================================================

    set(gca, ...
        'Color', 'w', ...
        'XColor', 'k', ...
        'YColor', 'k', ...
        'FontName', 'Arial', ...
        'FontSize', 20, ...
        'LineWidth', 1, ...
        'TickDir', 'out', ...
        'GridColor', [0.3, 0.3, 0.3], ...
        'GridAlpha', 0.12, ...
        'Layer', 'top');

    % Apply Arial to all figure elements
    set(findall(gcf, '-property', 'FontName'), ...
        'FontName', 'Arial');

    set(findall(gcf, 'Type', 'text'), ...
        'Color', 'k');

    grid on;
    box on;

end

% ========================================================
% Draw suppression arrow
% ========================================================

function suppression_arrow(r, y_top, y_bottom)

    % Arrowhead dimensions
    head_width = 0.008;
    head_height = min(2.5, ...
        0.2*abs(y_top-y_bottom));

    % Vertical arrow shaft
    plot([r, r], [y_bottom, y_top], ...
        'k-', ...
        'LineWidth', 0.9, ...
        'HandleVisibility', 'off');

    % Thin, open upper arrowhead
    plot([r-head_width, r, r+head_width], ...
         [y_top-head_height, y_top, ...
          y_top-head_height], ...
         'k-', ...
         'LineWidth', 0.8, ...
         'HandleVisibility', 'off');

    % Thin, open lower arrowhead
    plot([r-head_width, r, r+head_width], ...
         [y_bottom+head_height, y_bottom, ...
          y_bottom+head_height], ...
         'k-', ...
         'LineWidth', 0.8, ...
         'HandleVisibility', 'off');

end