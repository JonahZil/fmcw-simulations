function y = mixer(lo, rx, analytic)

    if nargin < 3
        analytic = false;
    end

    if analytic

        % Difference-frequency component of real mixing
        y = 0.5*real(lo.*conj(rx));

    else

        % Conventional real-valued mixer
        y = lo.*rx;

    end

end