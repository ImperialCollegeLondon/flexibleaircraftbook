%
% turb2dof.m: Example 3.4 - Continuous turbulence response of 2-DoF airfoil
%             using rational-function approximations to Theodorsen's and
%             Sears's functions (with Jones's 2-state Sears coefficients
%             optional).
%
% Dependencies:
%    theodorsen_ajbj.m: aj & bj coefficients of RFA to Theodorsen.
%    sears_ajbj.m: aj & bj coefficients of RFA to Sears.
%
% Copyright, Rafael Palacios, December 2026
%            r.palacios@imperial.ac.uk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear, close all

% Problem parameters:
c=1;                  % Airfoil chord - choice is arbitrary as results are normalized with it.
omega_a=5;            % Uncoupled pitch frequency - choice is arbitrary as results are normalized with it.
mu=5;                 % Mass ratio m / (pi * rho * c^2)
r_a =0.25*c;          % Radius of gyration sqrt(I_a / m)
x_ac=0.25*c;          % Coordinate of aerodynamic centre
x_ea=0.35*c;          % Coordinate of elastic axis
x_cg=0.45*c;          % Coordinate of center of gravity

rho=1;
omega_ratio=0.5;      % Ratio of plunge/pitch frequencies.
lturb=1*c;            % Turbulence length scale.

Na=4;                 % Order of the RFA
Ng=5;

MaxFreq=10*omega_a;      % Max value of omega
DeltaFreq=0.002*omega_a; % Delta of omega


% Obtain a rational-function approximation to Theodorsen:
[a,b]=theodorsen_ajbj(Na);

% Obtain a rational-function approximation to Sears:
[a_g, b_g]=sears_ajbj(Ng);
%a_g=[0.5 0.5]'; b_g=[0.13 1.0]'; Ng=2 % Uncomment for Jones coefficients.

% Von Karman turbulence PSD, written in reduced frequencies (unit sigma_w).
aturb = gamma(1/3) / (sqrt(pi) * gamma(5/6));  % ~1.339
PSDKarman=@(xx) ((2*lturb/c)/pi)*(1+(8/3)*(2*aturb*lturb*xx/c).^2) ./ ...
                ((1+ (2*aturb*lturb*xx/c).^2).^(11/6));


%% Construct system matrices.
% Set up the system using nondimensional time s = V*t/(c/2).

% Derived parameters:
m    = mu*pi*rho*c^2;
I_a  = m*r_a^2;
k_a  = I_a*omega_a^2;
omega_h=omega_ratio*omega_a;
k_h  = m * omega_h^2;
nu_ea=(x_ea-c/2)/(c/2);

% Aerodynamics influence coefficient matrices:
CLa0qs=2*pi;
CLa1qs=2*pi*(1/2-nu_ea);
CMa1qs=-pi/4;
CLa1nc=pi;
CLa2nc=-pi*nu_ea;
CMa1nc=-pi/4;
CMa2nc=-pi/4*(1/4-nu_ea);

A_0 = [[0 CLa0qs];[0 0]];
A_1 = [[CLa0qs CLa1qs+CLa1nc];[0 CMa1qs+CMa1nc]];
A_2 = [[CLa1nc CLa2nc];[CMa1nc CMa2nc]];
A_3 = [[CLa0qs CLa1qs];[0 0]];

% State-space matrices for unsteady aero.
A_a = zeros(2*Na, 2*Na);
B_a = zeros(2*Na, 2);
C_a = zeros(2, 2*Na);
for j=1:Na
  A_a((j-1)*2+1:j*2,(j-1)*2+1:j*2)=-eye(2)*b(j);
  B_a((j-1)*2+1:j*2,1:2)=eye(2);
  C_a(1:2,(j-1)*2+1:j*2)= a(j)*(b(j)*A_3-A_0);
end

% State-space matrices for gust aero.
A_g = zeros(Ng, Ng);
B_g = zeros(Ng, 1);
C_g = zeros(2, Ng);
for j=1:Ng
   A_g(j,j)=-b_g(j);
   B_g(j,1)=1;
   C_g(1:2,j)=a_g(j)*b_g(j)*A_0(1:2,2);
end

% Matrix of geometric coefficients for the generalized forces, 
% mass matrix, and stiffness matrix:
kappa_g=2*[[-1 0];[(x_ea-x_ac)/(c/2) 2]];
M=[[m m*(x_cg-x_ea)/(c/2)];[m*(x_cg-x_ea)/(c/2) I_a/(c^2/4)]];
K=[[k_h 0];[0 k_a/(c^2/4)]];

% Loop through the velocities.
k=0;
linestyles={'b:','b--','b-.','b-'};
freqs=[0:DeltaFreq:MaxFreq]; % Physical frequencies for plots.

Vinflist=(0.2:0.2:0.8)*c*omega_a; % Vinflist=(0.01:0.01:1.04)*c*omega_a;
sigmaw=zeros(size(Vinflist));
sigma1=zeros(size(Vinflist));
sigma2=zeros(size(Vinflist));
sigma12=zeros(size(Vinflist));

for Vinf=Vinflist
   k=k+1;
   if k>4, linestyles{k}='k-'; end
   
   % System matrices for the current dynamic pressure.
   qinf=1/2*rho*Vinf^2;

   M_ae=(4*Vinf^2/c^2)*M - qinf *kappa_g*A_2;
   C_ae=                 - qinf *kappa_g*(A_1-(1/2)*A_3);
   K_ae=               K - qinf *kappa_g*A_0;

   A_ae=[[zeros(2)        eye(2)     zeros(2,2*Na)              zeros(2,Ng)          ];
         [ -M_ae\K_ae    -M_ae\C_ae M_ae\(qinf*kappa_g*C_a)  M_ae\(qinf*kappa_g*C_g) ];
         [zeros(2*Na,2)    B_a          A_a                       zeros(2*Na,Ng)     ];
         [zeros(Ng,2)      zeros(Ng,2)  zeros(Ng,2*Na)              A_g              ]];

   B_ae=[zeros(2,1); zeros(2,1); zeros(2*Na,1); B_g];
   C_ae=[eye(2) zeros(2,2) zeros(2,2*Na) zeros(2,Ng)];
   
   % Construct the state-space description with no feed-through.
   ss_ae=ss(A_ae,B_ae,C_ae,0);
   
   % Compute bode plot to gust inputs and plot output on normalized
   % dimensional frequencies.
   k_vec=freqs*c/(2*Vinf);
   H=freqresp(ss_ae,k_vec);

   figure(1)
   subplot(2,2,1)
      plot(freqs/omega_a,squeeze(abs(H(1,1,:))),linestyles{k},'LineWidth',1)
      axis([0 2 0 3]), grid on
      title('w_g/V to \eta')
      ylabel('magnitude')
      hold on
   subplot(2,2,3)
      plot(freqs/omega_a,squeeze(angle(H(1,1,:)))*180/pi,linestyles{k},'LineWidth',1)
      axis([0 2 -180 180]), grid on
      ylabel('phase (deg)')
      yticks([-180:90:180])
      xlabel('\omega/\omega_\alpha','FontSize',12,'FontWeight','Bold')
      hold on
   subplot(2,2,2)
      plot(freqs/omega_a,squeeze(abs(H(2,1,:))),linestyles{k},'LineWidth',1)
      axis([0 2 0 3]), grid on
      title('w_g/V to \alpha','FontSize',12,'FontWeight','Bold')
      ylabel('magnitude','FontSize',12,'FontWeight','Bold')
      hold on
   subplot(2,2,4)
      plot(freqs/omega_a,squeeze(angle(H(2,1,:)))*180/pi,linestyles{k},'LineWidth',1)      
      axis([0 2 -180 180]), grid on
      hold on
      ylabel('phase (deg)','FontSize',12,'FontWeight','Bold')
      yticks([-180:90:180])
      xlabel('\omega/\omega_\alpha','FontSize',12,'FontWeight','Bold')
      

   % Compute spectral density in reduced frequency.
   H1 = reshape(H(1,1,:), 1, []);
   H2 = reshape(H(2,1,:), 1, []);
   psd_w = PSDKarman(k_vec);
   PSDeta = abs(H1).^2 .* psd_w;
   PSDalpha = abs(H2).^2 .* psd_w;
   psd_12 = H1 .* conj(H2) .* psd_w;
   
   % Plot nondimensional PSD (divided by sigma_w^2/omega_a).
   k_omega = c*omega_a/(2*Vinf);
   figure(2)
     subplot(3,1,1)
       plot(freqs/omega_a,psd_w*k_omega,linestyles{k},'LineWidth',1)
       hold on
       ylabel('\Phi_{w/V}/(\sigma_w^2/\omega_\alpha)','FontSize',12,'FontWeight','Bold')
       axis([0 2 0 2])
     subplot(3,1,2)
       plot(freqs/omega_a,PSDeta*k_omega,linestyles{k},'LineWidth',1)
       hold on
       ylabel('\Phi_\eta/(\sigma_w^2/\omega_\alpha)','FontSize',12,'FontWeight','Bold')
       axis([0 2 0 3])
     subplot(3,1,3)
       plot(freqs/omega_a,PSDalpha*k_omega,linestyles{k},'LineWidth',1)
       hold on       
       xlabel('\omega/\omega_\alpha','FontSize',14,'FontWeight','Bold')
       ylabel('\Phi_\alpha/(\sigma_w^2/\omega_\alpha)','FontSize',12,'FontWeight','Bold')
       axis([0 2 0 3])
       
    % Show that there is perfect coherence.
    coh = abs(psd_12).^2 ./ (PSDeta.*PSDalpha);
    figure(3)
     subplot(1,2,1)
       plot(freqs/omega_a,coh,linestyles{k},'LineWidth',1)
       hold on
     subplot(1,2,2)
       plot(freqs/omega_a,coh,linestyles{k},'LineWidth',1)
       hold on


    % Compute rms and correlation coefficient (integrated over reduced frequency).
    sigmaw(k)=sqrt(trapz(k_vec,psd_w));
    sigma1(k)=sqrt(trapz(k_vec,PSDeta));
    sigma2(k)=sqrt(trapz(k_vec,PSDalpha));
    sigma12(k)=trapz(k_vec,real(psd_12));
end

% Add legends to the figures.
if length(Vinflist) <= 6
    leg_labels = arrayfun(@(v) ['V_\infty=' num2str(v/(c*omega_a)) 'c\omega_\alpha'], Vinflist, 'UniformOutput', false);
    for k=1:3
        figure(k)
        legend(leg_labels)
    end
end

% Plot RMS and correlation coefficient
% (for a high density plot, use Vinflist=(0.01:0.01:1.04)*c*omega_a above)
figure(4)
 subplot(2,1,1)
 plot(Vinflist/(c*omega_a),sigma1./sigmaw,'b-','LineWidth',2)
 hold on
 plot(Vinflist/(c*omega_a),sigma2./sigmaw,'b--','LineWidth',2)
 ylabel('Output RMS')
 axis([0 1.1 0 4])
 plot([1.04 1.04],[0 100],'k:','LineWidth',1)
 legend('\sigma_\eta/\sigma_w','\sigma_\alpha/\sigma_w')
 subplot(2,1,2)
 plot(Vinflist/(c*omega_a),real(sigma12./(sigma1.*sigma2)),'b-','LineWidth',2)
 hold on
 plot([1.04 1.04],[-1 1],'k:','LineWidth',1)
 xlabel('V/(c\omega_\alpha)')
 ylabel('\rho')
 axis([0 1.1 -1 1])

% Display the RMS and correlation coefficient for each velocity.
% sigma_w converges to 1 when MaxFreq -> infty.
for k=1:length(Vinflist)
    fprintf('V=%.1f: sigma_w=%.4f, sigma_eta=%.4f, sigma_alpha=%.4f, rho=%.4f\n', ...
            Vinflist(k), sigmaw(k), sigma1(k), sigma2(k), real(sigma12(k)/(sigma1(k)*sigma2(k))));
end

 % eof