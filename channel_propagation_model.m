
function [rx, amplitude, delay] = ...
    channel_propagation_model( ...
        t, c, lambda, antenna_gain, ...
        f_start, S, phase_start, ...
        range, rcs, analytic)

    if nargin < 10
        analytic = false;
    end

    % Round-trip propagation delay
    delay = 2*range/c;

    % Radar equation amplitude attenuation
    amplitude = sqrt( ...
        (rcs*lambda^2*antenna_gain^2) / ...
        (64*pi^3*range^4));

    if analytic

        rx = complex(zeros(size(t)));

    else

        rx = zeros(size(t));

    end

    % Signal arrives after round-trip delay
    valid = t >= delay;

    delayed_t = t(valid) - delay;

    rx(valid) = amplitude * ...
        Chirp_Gen(delayed_t, f_start, S, ...
                  phase_start, analytic);

end
