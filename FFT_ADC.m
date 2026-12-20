function [S_rms,err_IF] = FFT_ADC( ...
    ADC,phase_set,adc_fs,f_mark)

    N = size(ADC,1);

    % ====================================================
    % FFT processing
    % ====================================================

    w = hann(N,'symmetric');

    ADC = ADC-mean(ADC,1);

    Y = fft(ADC.*w,N,1)/sum(w);

    % Before phase diversity
    before = Y(:,:,1);

    % Phase compensation and coherent averaging
    after = mean(Y.*reshape( ...
        exp(1j*phase_set),1,1,[]),3);

    % Frequency axis
    f = (0:N-1)'*adc_fs/N;

    band = find(f>0 & f<=800e3);

    [~,i] = min(abs(f(band)-f_mark));

    % ====================================================
    % Quantization error
    % ====================================================

    % Exact error before phase diversity
    E0 = before(band,2);

    % Exact error after phase diversity
    EK = after(band,2);

    % First-order approximation after phase diversity
    E1 = after(band,3);

    % ====================================================
    % Performance metrics
    % ====================================================

    % RMS suppression
    S_rms = 20*log10(norm(E0)/norm(EK));

    % Relative first-order approximation error
    err_IF = norm(EK-E1)/norm(EK);

    % ====================================================
    % Normalization
    % ====================================================

    ref = max(abs(before(band,1)));

    dB = @(z) 20*log10(max(abs(z)/ref,realmin));

    y0 = dB(E0);

    yK = dB(EK);

    x = f(band)/1e3;

    xm = x(i);

    % ====================================================
    % Figure
    % ====================================================

    fig = figure('Color','w', ...
        'Units','inches', ...
        'Position',[1 1 3.5 3.1]);

    hold on;

    h1 = plot(x,y0, ...
        'Color',[0 0.40 0.68], ...
        'LineStyle','-', ...
        'LineWidth',1);

    h2 = plot(x,yK, ...
        'Color',[0.82 0.32 0], ...
        'LineStyle','--', ...
        'LineWidth',1.1);

    % ====================================================
    % Suppression annotation
    % ====================================================

    lo = min([y0;yK]);

    hi = max([y0;yK]);

    pad = max(hi-lo,10);

    yt = hi+0.10*pad;

    % Vertical suppression line
    plot([xm xm],[y0(i) yK(i)], ...
        'ko-', ...
        'MarkerSize',3.5, ...
        'LineWidth',1);

    % Leader line
    plot([xm 400], ...
        [max(y0(i),yK(i)) yt], ...
        'k:', ...
        'LineWidth',0.8);

    % Suppression label
    text(400,yt, ...
        sprintf('%.2f dB at %.0f kHz', ...
        y0(i)-yK(i),xm), ...
        'HorizontalAlignment','center', ...
        'VerticalAlignment','bottom', ...
        'FontName','Arial', ...
        'FontSize',10, ...
        'Color','k');

    % ====================================================
    % Axis formatting
    % ====================================================

    xlim([0 800]);

    xticks(0:200:800);

    ylim([lo-0.08*pad hi+0.33*pad]);

    set(gca, ...
        'FontName','Arial', ...
        'FontSize',10, ...
        'TickDir','out', ...
        'Color','w', ...
        'XColor','k', ...
        'YColor','k', ...
        'GridAlpha',0.12);

    xlabel('Beat frequency (kHz)', ...
        'FontSize',11);

    ylabel('Quantization error (dBc)', ...
        'FontSize',11);

    grid on;
    box on;

    % ====================================================
    % Legend
    % ====================================================

    key = legend([h1 h2], ...
        {'Before', ...
         sprintf('After (%d phases)', ...
         numel(phase_set))}, ...
        'Location','northoutside', ...
        'Orientation','horizontal', ...
        'FontSize',10, ...
        'Box','off', ...
        'TextColor','k');

    key.ItemTokenSize = [18 10];

end