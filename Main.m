clear; clc; close all;

% Parameters
B = 6;
K = 8;
A = 0.9;
Fs = 4e9;
T = 100e-6;
f0 = 1e6;
f1 = 1.1e6;
S = (f1-f0)/T;

m = 3;
L = 2^20;
step = 2/2^B;
phi = 2*pi*(0:K-1)/K;

t = (0:round(Fs*T)-1)'/Fs;
N = length(t);
Nfft = 4*N;

psi = 2*pi*(f0*t + 0.5*S*t.^2);

f = (0:Nfft-1)'*Fs/Nfft;
idx = find(f >= 2.7e6 & f <= 3.6e6);
f = f(idx);

% Quantization error FFT
EK = zeros(size(f));

for k = 1:K
    x = A*sin(psi + phi(k));
    q = step*round(x/step)-x;

    E = fft(q,Nfft)/Fs;
    E = E(idx);

    if k == 1
        E1 = E;
    end

    EK = EK + E*exp(-1j*phi(k))/K;

    fprintf('Phase %d/%d completed\n',k,K);
end

% Fourier coefficient
fprintf('Computing Fourier coefficient...\n');

theta = 2*pi*(0:L-1)'/L;
x = A*sin(theta);
g = step*round(x/step)-x;

c = mean(g.*exp(-1j*m*theta));

% Exact theoretical spectrum
fprintf('Evaluating Fresnel integrals...\n');

a = m*S;
b = m*f0-f;

u0 = sqrt(2*abs(a))*b/a;
u1 = sqrt(2*abs(a))*(T+b/a);

H = exp(-1j*pi*b.^2/a)/sqrt(2*abs(a)).* ...
    (fresnelc(u1)-fresnelc(u0) + ...
    1j*sign(a)*(fresnels(u1)-fresnels(u0)));

Q = c*H;

% Predicted plateau
P = abs(c)/sqrt(abs(m*S));

% Normalization
scale = 2e6/(T*A);

E1 = abs(E1)*scale;
EK = abs(EK)*scale;
Q = abs(Q)*scale;
P = P*scale;

% Suppression
band = f >= 3.05e6 & f <= 3.25e6;

rms1 = sqrt(mean(E1(band).^2));
rmsK = sqrt(mean(EK(band).^2));
rmsTheory = sqrt(mean(Q(band).^2));

suppression = 20*log10(rms1/rmsK);

fprintf('\nPredicted plateau: %.3f ppm\n',P);
fprintf('Exact theoretical RMS: %.3f ppm\n',rmsTheory);
fprintf('Simulated RMS before: %.3f ppm\n',rms1);
fprintf('Simulated RMS after: %.3f ppm\n',rmsK);
fprintf('Suppression: %.3f dB\n',suppression);

% Figure
figure('Color','w','Position',[100 100 1000 450]);

plot(f/1e6,E1,'b','LineWidth',1.3);
hold on;
plot(f/1e6,EK,'r','LineWidth',1.3);
plot(f/1e6,Q,'k--','LineWidth',1.5);

plot([m*f0 m*f1]/1e6,[P P], ...
    'k:','LineWidth',2);

xline(m*f0/1e6,':k','HandleVisibility','off');
xline(m*f1/1e6,':k','HandleVisibility','off');

grid on;
box on;

xlabel('Frequency (MHz)');
ylabel('Normalized magnitude (ppm)');

legend('Single phase', ...
       sprintf('%d phases',K), ...
       'Exact theoretical spectrum', ...
       'Stationary-phase approximation', ...
       'Location','best');

xlim([2.7 3.6]);
ylim([0 1.1*max(E1)]);

set(gca,'FontSize',12);