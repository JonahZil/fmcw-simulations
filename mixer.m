
function y = mixer(lo, rx)

    % Complex difference-frequency component
    y = 0.5*lo.*conj(rx);

end
