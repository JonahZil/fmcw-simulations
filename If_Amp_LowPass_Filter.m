
function [y, b, a] = ...
    If_Amp_LowPass_Filter(dt, x, gain)

    order = 2;
    cutoff = 800e3;
    
    fs = 1/dt;
    
    % Second-order Butterworth low-pass filter
    [b, a] = butter(order, cutoff/(fs/2), 'low');
    
    % Time-domain filtering and amplification
    y = gain*filter(b, a, x);

end
