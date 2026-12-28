% wakefft.m
%
%  Compute the frequency content (in wavenumber) of vertical wake vortex
%  profiles.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear, close all

Fs = 1000;          % Sampling spatial frequency
x = 0:1/Fs:50;      % Vector of spatial coordinates (normalized by b).
L = length(x);
x0 = max(x)/2;
r1 = -(x - x0);
r2 = x - (x0 + pi/4);

% Pad signal to next power of 2 for FFT efficiency.
n = 2^nextpow2(L);
f = Fs*(0:(n/2))/n;
xmask = (x >= 20) & (x <= 30);
fmask = f <= 10;

% Loop through core values.
rc = [0.03 0.05 0.1];
leg = {'r_c=0.03b',...
       'r_c=0.05b',...
       'r_c=0.1b'};
lines = {'k-','k--','k:'};

for idx = 1:length(rc)
    % Wake -- coordinates normalized by b.
    X = r1./(r1.^2 + rc(idx)^2) + r2./(r2.^2 + rc(idx)^2);

    figure(1)
    plot(x(xmask), X(xmask), lines{idx}), hold on

    % Convert the given signal to the frequency domain.
    Y = fft(X, n);

    % Single-sided normalized wavenumber spectrum.
    P = abs(Y(1:n/2+1));
    P = P/max(P);

    figure(2)
    plot(f(fmask), P(fmask), lines{idx}, 'LineWidth', 2), hold on
end
figure(1)
    axis([20 30 -20 20])
    xlabel('x/b')
    ylabel('w_g(x)')
    legend(leg)
figure(2)
    xlabel('\kappa b/(2\pi)','FontSize',14)
    ylabel('FFT(w_g)','FontSize',14)
    axis([0 10 0 1])
    legend(leg)