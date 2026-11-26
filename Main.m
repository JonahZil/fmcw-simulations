clear; clc; close all;

% Parameters
B = 6;
K = 8;
A = 0.9;
Fs = 4e9;
T = 100e-6;
f0 = 1e6;
f1 = 2e6;
S = (f1-f0)/T;

L = 2^20;
M = 401;
fTarget = 9.5e6;

step = 2/2^B;
phi = 2*pi*(0:K-1)/K;

t = (0:round(Fs*T)-1)'/Fs;
N = length(t);
psi = 2*pi*(f0*t + 0.5*S*t.^2);

tic;

% Simulate quantization error
fprintf('Simulating quantization error...\n');

q = zeros(N,K);

for k = 1:K
    x = A*sin(psi + phi(k));
    q(:,k) = step*round(x/step)-x;

    fprintf('Phase %d/%d completed\n',k,K);
end

% FFT and phase compensation
fprintf('Computing FFT...\n');

E = fft(q)/Fs;
E1 = E(:,1);
EK = mean(E.*exp(-1j*phi),2);

f = (0:N-1)'*Fs/N;
idx = f >= 9.2e6 & f <= 9.8e6;

f = f(idx);
E1 = E1(idx);
EK = EK(idx);

% Fourier coefficients
fprintf('Computing Fourier coefficients...\n');

theta = 2*pi*(0:L-1)'/L;
x = A*sin(theta);
g = step*round(x/step)-x;

C = fft(g)/L;
m = (-M:2:M)';
c = C(mod(m,L)+1);
G = double(mod(m-1,K)==0);

% Theoretical spectrum
fprintf('Computing theoretical spectrum...\n');

Q1 = zeros(size(f));
QK = zeros(size(f));

h = waitbar(0,'Evaluating Fresnel integrals...');
timer = tic;

for n = 1:length(m)
    a = m(n)*S;
    b = m(n)*f0-f;

    u0 = sqrt(2*abs(a))*b/a;
    u1 = sqrt(2*abs(a))*(T+b/a);

    H = exp(-1j*pi*b.^2/a)/sqrt(2*abs(a)).* ...
        (fresnelc(u1)-fresnelc(u0) + ...
        1j*sign(a)*(fresnels(u1)-fresnels(u0)));

    Q1 = Q1 + c(n)*H;
    QK = QK + c(n)*G(n)*H;

    remaining = toc(timer)*(length(m)-n)/n;

    waitbar(n/length(m),h,sprintf( ...
        '%d/%d harmonics | %.1f s remaining', ...
        n,length(m),remaining));

    if mod(n,10)==0 || n==length(m)
        fprintf('Harmonics: %d/%d, ETA: %.1f s\n', ...
            n,length(m),remaining);
    end
end

close(h);

% Magnitude and suppression
toDB = @(x) 20*log10(max(2*abs(x)/(T*A),1e-15));

dB1 = toDB(E1);
dBK = toDB(EK);

Dsim = dB1-dBK;
Dth = toDB(Q1)-toDB(QK);

[~,i] = min(abs(f-fTarget));

% Band-integrated suppression
DbandSim = 10*log10(sum(abs(E1).^2)/sum(abs(EK).^2));
DbandTh = 10*log10(sum(abs(Q1).^2)/sum(abs(QK).^2));

% Results
fprintf('\nResults at %.3f MHz:\n',f(i)/1e6);
fprintf('Simulated suppression: %.3f dB\n',Dsim(i));
fprintf('Predicted suppression: %.3f dB\n',Dth(i));
fprintf('Prediction error: %.3f dB\n',abs(Dsim(i)-Dth(i)));

fprintf('\nBand-integrated results:\n');
fprintf('Simulated suppression: %.3f dB\n',DbandSim);
fprintf('Predicted suppression: %.3f dB\n',DbandTh);
fprintf('Prediction error: %.3f dB\n',abs(DbandSim-DbandTh));

fprintf('\nTotal execution time: %.2f s\n',toc);

% FFT comparison
figure('Color','w','Position',[100 100 1000 450]);

plot(f/1e6,dB1,'b','LineWidth',1.5);
hold on;
plot(f/1e6,dBK,'r','LineWidth',1.5);

% Expected suppression
fi = f(i)/1e6;
y1 = dB1(i);
y2 = y1-Dth(i);

plot([fi fi],[y1 y2],'k--','LineWidth',2);

plot(fi,y1,'ko','MarkerFaceColor','k', ...
    'HandleVisibility','off');

plot(fi,y2,'ko','MarkerFaceColor','w', ...
    'HandleVisibility','off');

text(fi+0.015,(y1+y2)/2, ...
    sprintf('Predicted: %.2f dB\nSimulated: %.2f dB', ...
    Dth(i),Dsim(i)), ...
    'BackgroundColor','w','FontSize',11);

grid on;
box on;

xlabel('Frequency (MHz)');
ylabel('Magnitude (dBc/bin)');

legend('Single phase',sprintf('%d phases',K), ...
    'Predicted suppression','Location','best');

xlim([9.2 9.8]);
set(gca,'FontSize',12);