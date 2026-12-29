% Function karmanrfa. 
%  Plot analytical expressions for the vertical component of the 
%  velocity in the von Karman turbulence model, and compare with 
%  Campbell's rational function approximation. Also includes the
%  longitudinal (horizontal) component and a numerical integration 
%  check of the von Karman spectrum.
%
%  Note: Frequencies are normalized by a turbulent time scale T=aL/V.
%  The turbulence filter is chosen as in Eq. (2.48) in the book:
%    G_{wn}(j*omega) = sigma_w * sqrt(T/(pi*a)) * (1+sqrt(8/3)*j*omega*T)
%                                               / (1+j*omega*T)^(11/6)
%  Plots in the script are normalized by C_3 = sigma_w * sqrt(T/(pi*a)).
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%
% Note: plots in the book are missing the complex part of G_{wn}
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
close all, clear

omegaT=logspace(-2,2,500);  % Nondimensional angular frequency omega*T.

% Vertical (transversal) wind component frequency-domain representation.
% No scale included.
fkarman=@(xx) (1 +sqrt(8/3)*1j*xx) ./ (1 + 1j*xx).^(11/6);
GKarman     = frd(fkarman(omegaT),omegaT);
GKarmanconj = frd(conj(fkarman(omegaT)),omegaT);
PSDKarman   = freqresp(GKarman*GKarmanconj,omegaT);

% Campbell's Rational function approximation (vertical component).
% Generate PSD values for the range of non-dimensional omegaT defined above.
GCampbell=tf([sqrt(8/3) 1],[1 1]) ...
         *tf([91/12 52 60],[935/216 561/12 102 60]);
PSDCampbell=freqresp(GCampbell*ctranspose(GCampbell),omegaT);

% Horizontal (longitudinal) wind component frequency-domain representation.
fkarman_u     = @(xx) sqrt(2) ./ (1 + 1j*xx).^(5/6);
GKarman_u     = frd(fkarman_u(omegaT),omegaT);
GKarmanconj_u = frd(conj(fkarman_u(omegaT)),omegaT);
PSDKarman_u   = freqresp(GKarman_u*GKarmanconj_u,omegaT);

% Campbell's Rational function approximation (horizontal component).
GCampbell_u  = tf(sqrt(2)*[91/12 52 60],[935/216 561/12 102 60]);
PSDCampbell_u= freqresp(GCampbell_u*ctranspose(GCampbell_u),omegaT);

% Define the von Karman constant (~1.339).
a = gamma(1/3) / (sqrt(pi) * gamma(5/6));

% Check that integration of the PSD gives unit variance/RMS (to numerical
% approximation; further refinement in omegaT will increase the accuracy).
rms_val = (1/(a*pi)) * trapz(omegaT(:), real(squeeze(PSDKarman_u)));
fprintf('RMS from Karman PSD (u):   %.6f\n', rms_val);
rms_val = (1/(a*pi)) * trapz(omegaT(:), real(squeeze(PSDKarman)));
fprintf('RMS from Karman PSD (w):   %.6f\n', rms_val);

rms_val = (1/(a*pi)) * trapz(omegaT(:), real(squeeze(PSDCampbell_u)));
fprintf('RMS from Campbell PSD (u): %.6f\n', rms_val);
rms_val = (1/(a*pi)) * trapz(omegaT(:), real(squeeze(PSDCampbell)));
fprintf('RMS from Campbell PSD (w): %.6f\n', rms_val);

% Plot PSD. (include abs simply to avoid numerical errors)
figure
loglog(omegaT,squeeze(abs(PSDKarman)),'b-','LineWidth',2), hold on 
loglog(omegaT,squeeze(abs(PSDCampbell)),'k--','LineWidth',2)
axis([0.01 100 0.001 2])
legend('von Karman','Campbell approximation')
 ylabel('\Phi_{w3}/C_3^2','FontSize',14,'FontWeight','bold')
 xlabel('\omega T','FontSize',14,'FontWeight','bold')

% Bode plot of the analytical and Campbell's approximated transfer 
% functions.
figure
[mag,phi]=bode(GKarman,omegaT);
subplot(2,1,1)
 semilogx(omegaT,squeeze(mag),'b-','LineWidth',2), hold on
subplot(2,1,2)
 semilogx(omegaT,squeeze(phi),'b-','LineWidth',2), hold on

[mag,phi]=bode(GCampbell,omegaT);
subplot(2,1,1)
 semilogx(omegaT,squeeze(mag),'k--','LineWidth',2)
 ylabel('Magnitude (abs)','FontSize',12,'FontWeight','bold')
 legend('von Karman','Campbell approximation')
subplot(2,1,2)
 semilogx(omegaT,squeeze(phi),'k--','LineWidth',2)
 axis([0.01 100 -90 5])
 xlabel('\omega T','FontSize',14,'FontWeight','bold')
 ylabel('Phase (deg)','FontSize',12,'FontWeight','bold')

% eof