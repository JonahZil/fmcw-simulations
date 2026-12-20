function mixed = mixer(tx,rx,phi,fs_DAC,tau)

    % Reference path phase compensation
    ref = tx*exp(-1j*phi);
    
    % Exact mixer output
    z = 0.5*rx.*conj(ref);
    
    % Relative complex DAC error
    e = (tx(:,2)-tx(:,1))./tx(:,1);
    
    % Frequency axis
    N = length(e);
    
    v = ifftshift((-N/2:N/2-1)')*fs_DAC/N;
    
    beta = pi*v*tau;
    
    % Amplitude and phase error spectra
    alpha = fft(real(e));
    
    b = fft(imag(e));
    
    % Theoretical prediction from Eq. (26)
    predicted = ifft( ...
        2*exp(-1j*beta).* ...
        (alpha.*cos(beta) + b.*sin(beta)));
    
    % Ideal IF, quantized IF, predicted IF error
    mixed = real([z, z(:,1).*predicted]);

end