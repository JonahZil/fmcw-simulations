
function y = Nonlinearity(x, coeff)

    N = length(coeff);

    y = zeros(size(x));

    for n = 1:N

        y = y + coeff(n)*x.^n;

    end

end
