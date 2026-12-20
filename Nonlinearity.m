function y = Nonlinearity(x,coeff)

    % Polynomial coefficients
    P = [fliplr(coeff) 0];
    
    % Ideal and quantized receiver outputs
    ideal = polyval(P,x(:,1));
    
    quantized = polyval(P,x(:,2));
    
    % First-order theoretical prediction
    predicted = polyval(polyder(P),x(:,1)) ...
        .*x(:,3);
    
    % Ideal signal, simulated error, predicted error
    y = [ideal, quantized-ideal, predicted];

end