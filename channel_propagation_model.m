function [rx,tau] = channel_propagation_model( ...
        tx,fs_DAC,f_LO,c,lambda,gain,R,rcs)
    
    % Round-trip propagation delay
    tau = 2*R/c;
    
    d = round(tau*fs_DAC);
    
    assert(abs(d-tau*fs_DAC) < 1e-8, ...
        'Delay must be an integer sample count.');
    
    % Propagation attenuation
    amplitude = sqrt( ...
        rcs*lambda^2*gain^2/(64*pi^3*R^4));
    
    rx = zeros(size(tx));
    
    % Delayed and attenuated received signal
    rx(d+1:end,:) = ...
        amplitude*exp(-1j*2*pi*f_LO*tau) ...
        *tx(1:end-d,:);

end