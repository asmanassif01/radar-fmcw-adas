clear; clc; close all;
% Paramètres radar
c = 3e8; fc = 77e9; lambda = c/fc;
B = 150e6; Tc = 25e-6; S = B/Tc;      % bande, durée du chirp, pente
fs = 10.24e6; N = round(fs*Tc);       % 256 échantillons par chirp
M = 128;                              % nombre de chirps
t = (0:N-1)/fs;

% Cibles simulées (v > 0 : la cible s'approche)
R = [30 60];  v = [10 -5];  A = [1 0.7];

% Signal de battement
rx = zeros(N,M);
for m = 0:M-1
    for k = 1:numel(R)
        fb = 2*S*R(k)/c;  fd = 2*v(k)/lambda;
        rx(:,m+1) = rx(:,m+1) + A(k)*exp(1j*2*pi*(fb*t.' + fd*m*Tc));
    end
end
rx = rx + 0.3*(randn(N,M) + 1j*randn(N,M));   % bruit

% FFT distance puis FFT Doppler
RD = fft(rx.*hamming(N), [], 1);
RD = fftshift(fft(RD.*hamming(M).', [], 2), 2);

% Axes
rangeAxis = (0:N-1)*(fs/N)*c/(2*S);
velAxis   = (-M/2:M/2-1)*lambda/(2*M*Tc);
idx = rangeAxis <= 100;

% Affichage
imagesc(velAxis, rangeAxis(idx), 20*log10(abs(RD(idx,:))+eps));
axis xy; colorbar; xlabel('Vitesse (m/s)'); ylabel('Distance (m)');
title('Carte distance-vitesse');

% Pic principal
sub = abs(RD(idx,:)); ra = rangeAxis(idx);
[~,ind] = max(sub(:)); [ir,iv] = ind2sub(size(sub),ind);
fprintf('Pic : %.1f m, %.1f m/s\n', ra(ir), velAxis(iv));
