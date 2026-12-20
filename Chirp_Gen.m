function tx = Chirp_Gen(t,f_DAC,S,phi,A,bits)

    % DAC input waveform
    theta = 2*pi*(f_DAC*t + 0.5*S*t.^2) + phi;
    
    x = A*sin(theta);
    
    % DAC quantization
    step = 2/2^bits;
    
    xq = step*round(x/step);
    
    % Complex representation for ideal upconversion
    tx = (1j/A)*hilbert([x xq]);

end