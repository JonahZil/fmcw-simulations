
function chirp = Chirp_Gen( ...
    t, f_start, S, phase_start, analytic)

    if nargin < 5
        analytic = false;
    end
    
    phase = 2*pi*( ...
        f_start*t + 0.5*S*t.^2) + phase_start;
    
    if analytic
    
        chirp = exp(1j*phase);
    
    else
    
        chirp = sin(phase);
    
    end

end
