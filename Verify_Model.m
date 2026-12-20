function out = Verify_Model( ...
    A,bits,f0,S,T,tau,K,fmark)

    % ====================================================
    % Fourier coefficients (32)
    % ====================================================

    step = 2/2^bits;

    M = 65536;

    m = 1:2:M+1;

    theta = asin((0.5:1:A/step)*step/A);

    c = -2j*step./(pi*m).* ...
        arrayfun(@(k) sum(cos(k*theta)),m);

    c(1) = c(1)+1j*A/2;

    % ====================================================
    % Independent numerical calculation
    % ====================================================

    v = S*tau-fmark;

    beta = pi*v*tau;

    [coarse,coarseEdge] = directIF( ...
        A,step,f0,S,T,tau,K,v,2^18,64);

    [direct,overlap,c3] = directIF( ...
        A,step,f0,S,T,tau,K,v,2^20,128);

    % ====================================================
    % Verification of isolated third harmonic
    % ====================================================

    % Interior frequency of third harmonic sweep
    f3 = 3*(f0+S*T/4);

    out.f3 = f3;

    % Analytical prediction
    out.Q3model = c(2)*Hm(3,f3,0,T,f0,S);

    % Numerical reference
    out.Q3num = c3*directH3(f3,f0,S,T);

    % Relative prediction error
    out.errH = abs(out.Q3model-out.Q3num) ...
        /abs(out.Q3num);

    % ====================================================
    % Amplitude and phase coefficients (39)
    % ====================================================

    q = -M:2:M;

    d = [zeros(1,M/2), (2j/A)*c];

    paired = conj(fliplr(d));

    alpha = (d+paired)/2;

    b = (d-paired)/(2j);

    % ====================================================
    % Analytical prediction (26)
    % ====================================================

    terms = 2*exp(-1j*beta)* ...
        (alpha*cos(beta)+b*sin(beta)) ...
        .*Hm(q,v,0,T,f0,S);

    % Surviving harmonic orders
    keep = mod(q,K)==0;

    % Before and after phase diversity
    out.eq26 = [sum(terms) sum(terms(keep))];

    % Harmonic truncation convergence
    half = abs(q)<=M/2;

    truncated = [ ...
        sum(terms(half)) ...
        sum(terms(half & keep))];

    % ====================================================
    % Finite observation-window calculation
    % ====================================================

    finite = d*exp(-2j*beta).* ...
        Hm(q,v,0,T-tau,f0,S) ...
        + paired.*Hm(q,v,tau,T,f0,S);

    out.finite = [ ...
        sum(finite) ...
        sum(finite(keep))];

    % ====================================================
    % Relative errors
    % ====================================================

    out.direct = direct;

    out.overlap = overlap;

    rel = @(a,b) abs(a-b)./max(abs(b),realmin);

    out.err26 = rel(out.eq26,direct);

    out.errFinite = rel(out.finite,overlap);

    out.errOverlap = rel(out.eq26,overlap);

    out.cutoffChange = rel(truncated,out.eq26);

    out.gridChange = max( ...
        rel(coarse,direct), ...
        rel(coarseEdge,overlap));

    % ====================================================
    % Print results
    % ====================================================

    fprintf('\nVERIFICATION OF (26)\n');

    fprintf('Signed IF frequency: %.0f kHz\n', ...
        -fmark/1e3);

    fprintf('Frequency offset: %.0f kHz\n', ...
        v/1e3);

    fprintf('\nNormalized magnitude\n');

    fprintf('%-30s %12s %12s\n', ...
        'Method','Before','After');

    fprintf('%-30s %12.4e %12.4e\n', ...
        'Equation (26)',abs(out.eq26));

    fprintf('%-30s %12.4e %12.4e\n', ...
        'Direct integration',abs(direct));

    fprintf('\nRelative complex errors\n');

    fprintf('%-30s %12s %12s\n', ...
        'Method','Before','After');

    fprintf('%-30s %12.4e %12.4e\n', ...
        'Equation (26)',out.err26);

    fprintf('%-30s %12.4e %12.4e\n', ...
        'Including boundary effects',out.errOverlap);

    fprintf('%-30s %12.4e %12.4e\n', ...
        'Finite-window expression',out.errFinite);

    fprintf('\nHarmonic cutoff change: %.3e\n', ...
        max(out.cutoffChange));

    fprintf('Integration grid change: %.3e\n', ...
        max(out.gridChange));

end

% ========================================================
% Exact Fresnel expression (34)
% ========================================================

function H = Hm(q,f,t0,t1,f0,S)

    D = t1-t0;

    % Zero-order contribution
    H = D*sinc(f*D)*exp(-1j*pi*f*(t0+t1)) ...
        *ones(size(q));

    nz = q~=0;

    a = q(nz)*S;

    b = q(nz)*f0-f;

    g = sqrt(2*abs(a));

    u0 = g.*(t0+b./a);

    u1 = g.*(t1+b./a);

    H(nz) = exp(-1j*pi*b.^2./a)./g .* ...
        (fresnelc(u1)-fresnelc(u0) + ...
        1j*sign(a).*(fresnels(u1)-fresnels(u0)));

end

% ========================================================
% Numerical integration of (24) for m = 3
% ========================================================

function H = directH3(f,f0,S,T)

    N = ceil(8*3*(f0+S*T)*T);

    H = 0;

    for start = 1:250000:N

        t = ((start:min(start+249999,N))-0.5) ...
            *(T/N);

        H = H+sum(exp(2j*pi*( ...
            3*(f0*t+0.5*S*t.^2)-f*t)));

    end

    H = H*T/N;

end

% ========================================================
% Numerical integration of the quantization error
% ========================================================

function [Q,Qfinite,c3] = directIF( ...
    A,step,f0,S,T,tau,K,v,L,P)

    % Uniform phase grid
    x = ((0:L-1)'+0.5)/L;

    s = A*sin(2*pi*(0:L)'/L);

    % Actual rounding quantizer
    y = step*round(s/step);

    dy = diff(y);

    assert(mod(L,K)==0 && ...
        max(abs(dy))<=step, ...
        'Increase phase resolution.');

    % Quantization error
    g = y(1:L)-A*sinc(1/L)*sin(2*pi*x);

    % Account for quantizer transitions within cells
    i = find(dy~=0);

    part = (y(i)+dy(i)/2-s(i)) ...
        ./(s(i+1)-s(i));

    g(i) = g(i)+(1-part).*dy(i);

    % Numerically determined third-order coefficient
    c3 = mean(g.*exp(-6j*pi*x));

    % Relative complex DAC error
    e = (1j/A)*hilbert(g).*exp(-2j*pi*x);

    % Integration weights for received and reference paths
    Wr = weight(x,0,T,f0,S,v,P,tau);

    Wl = weight(x,0,T,f0,S,v,P,0);

    % Include finite chirp overlap
    R = Wr-weight(x,T-tau,T,f0,S,v,P,tau);

    Lref = Wl-weight(x,0,tau,f0,S,v,P,0);

    states = complex(zeros(K,2));

    % Explicit phase diversity
    for k = 0:K-1

        ek = circshift(e,-k*L/K);

        states(k+1,1) = mean( ...
            Wr.*ek+Wl.*conj(ek));

        states(k+1,2) = mean( ...
            R.*ek+Lref.*conj(ek));

    end

    % Before and after phase diversity
    Q = [states(1,1) mean(states(:,1))];

    Qfinite = [states(1,2) mean(states(:,2))];

end

% ========================================================
% Integration weights for periodic quantization error
% ========================================================

function W = weight(x,t0,t1,f0,S,v,P,delay)

    F = @(u) sqrt(f0^2+2*S*u);

    w = @(u) exp(-2j*pi*v* ...
        (2*u./(f0+F(u))+delay))./F(u);

    lo = f0*t0+S*t0^2/2;

    hi = f0*t1+S*t1^2/2;

    a = floor(lo);

    b = ceil(hi)-1;

    L = numel(x);

    W = zeros(size(x));

    % Partial first and last cycles
    for n = unique([a b],'stable')

        share = min(1,(hi-n-x)*L+0.5) ...
            -max(0,(lo-n-x)*L+0.5);

        W = W+max(0,share).*w(n+x);

    end

    % Complete intervening cycles
    if b>a+1

        n = (a+1:b-1)';

        knots = (0:P)/P;

        values = arrayfun( ...
            @(r) sum(w(n+r)),knots);

        W = W+interp1( ...
            knots,values,x,'spline');

    end

end