%
% turb2dof.m: Continuous turbulence response of 2-DoF airfoil using 
%             rational-function approximations to Theodorsen's and Sears's
%             functions (with Jones's 2-state Sears coefficients optional).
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
rho=1; c=1; omega_a=1;   % Non-dim results are independent of this choice.
mu=5;
r_a =0.25*c;
x_ac=0.25*c;
x_ea=0.35*c;
omega_ratio=0.5;      % Ratio of plunge/pitch frequencies.
xalpha=0.2;           % Nondimensional position of cg (in semichords from e.a.)

lturb=1*c;             % Turbulence length scale.

Na=4;                 % Order of the RFA
Ng=5;

MaxFreq=5;            % Max value of omega/omega_\alpha
DeltaFreq=0.002;      % Delta of omega/omega_\alpha


% Obtain a rational-function approximation to Theodorsen:
[a,b]=theodorsen_ajbj(Na);

% Obtain a rational-function approximation to Sears:
[a_g, b_g]=sears_ajbj(Ng);
%a_g=[0.5 0.5]'; b_g=[0.13 1.0]'; Ng=2 % Uncomment for Jones coefficients.

% Von Karman turbulence PSD, written in reduced frequencies.
PSDKarman=@(xx) ((2*lturb/c)/pi)*(1+(8/3)*(2*1.339*lturb*xx/c).^2) ./ ...
                ((1+ (2*1.339*lturb*xx/c).^2).^(11/6));


%% Construct system matrices.

% Derived parameters:
x_cg = x_ea+xalpha*c/2;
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

Vinflist=0.2:0.2:0.8; % Vinflist=0.01:0.01:1.04;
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
   
   % Compute bode plot to gust inputs and plot output on dimensional
   % frequencies.
   H=freqresp(ss_ae,freqs*c/(2*Vinf));

   figure(1)
   subplot(2,2,1)
      plot(freqs,squeeze(abs(H(1,1,:))),linestyles{k},'LineWidth',1)
      axis([0 2 0 3]), grid on
      title('w_g/V_\infty to \eta')
      ylabel('magnitude')
      hold on
   subplot(2,2,3)
      plot(freqs,squeeze(angle(H(1,1,:)))*180/pi,linestyles{k},'LineWidth',1)
      axis([0 2 -180 180]), grid on
      ylabel('phase (deg)')
      yticks([-180:90:180])
      xlabel('\omega/\omega_\alpha','FontSize',12,'FontWeight','Bold')
      hold on
   subplot(2,2,2)
      plot(freqs,squeeze(abs(H(2,1,:))),linestyles{k},'LineWidth',1)
      axis([0 2 0 3]), grid on
      title('w_g/V_\infty to \alpha','FontSize',12,'FontWeight','Bold')
      ylabel('magnitude','FontSize',12,'FontWeight','Bold')
      hold on
   subplot(2,2,4)
      plot(freqs,squeeze(angle(H(2,1,:)))*180/pi,linestyles{k},'LineWidth',1)      
      axis([0 2 -180 180]), grid on
      hold on
      ylabel('phase (deg)','FontSize',12,'FontWeight','Bold')
      yticks([-180:90:180])
      xlabel('\omega/\omega_\alpha','FontSize',12,'FontWeight','Bold')
      

   % Compute spectral density in dimensional frequency.
   H1 = reshape(H(1,1,:), 1, []);
   H2 = reshape(H(2,1,:), 1, []);
   psd_w = PSDKarman(freqs*c/(2*Vinf))*c/(2*Vinf);
   PSDeta = abs(H1).^2 .* psd_w;
   PSDalpha = abs(H2).^2 .* psd_w;
   psd_12 = H1 .* conj(H2) .* psd_w;
   
   % Plot PSD.
   figure(2)
     subplot(3,1,1)
       plot(freqs,psd_w,linestyles{k},'LineWidth',1)
       hold on
       ylabel('\Phi_{w/V}','FontSize',14,'FontWeight','Bold')
       axis([0 2 0 2])
     subplot(3,1,2)
       plot (freqs,PSDeta,linestyles{k},'LineWidth',1)
       hold on
       ylabel('\Phi_\eta','FontSize',14,'FontWeight','Bold')
       axis([0 2 0 3])
     subplot(3,1,3)
       plot (freqs,PSDalpha,linestyles{k},'LineWidth',1)
       hold on       
       xlabel('\omega/\omega_\alpha','FontSize',14,'FontWeight','Bold')
       ylabel('\Phi_\alpha','FontSize',14,'FontWeight','Bold')
       axis([0 2 0 3])
       
    % Show that there is perfect coherence.
    coh = abs(psd_12).^2 ./ (PSDeta.*PSDalpha);
    figure(3)
     subplot(1,2,1)
       plot (freqs,coh,linestyles{k},'LineWidth',1)
       hold on
     subplot(1,2,2)
       plot (freqs,coh,linestyles{k},'LineWidth',1)
       hold on


    % Compute rms and correlation coefficient.
    sigmaw(k)=sqrt(trapz(freqs,psd_w));
    sigma1(k)=sqrt(trapz(freqs,PSDeta));
    sigma2(k)=sqrt(trapz(freqs,PSDalpha));
    sigma12(k)=trapz(freqs,real(psd_12));
end

% Add legends to the figures.
if length(Vinflist) <= 6
    leg_labels = arrayfun(@(v) ['V_\infty=' num2str(v) 'c\omega_\alpha'], Vinflist, 'UniformOutput', false);
    for k=1:3
        figure(k)
        legend(leg_labels)
    end
end

% Plot PSDs
% (for a high density plot, use Vinflist=0.01:0.01:1.04 above)
figure(4)
 subplot(2,1,1)
 plot(Vinflist,sigma1,'b-','LineWidth',2)
 hold on
 plot(Vinflist,sigma2,'b--','LineWidth',2)
 ylabel('Output RMS')
 axis([0 1.1 0 4])
 plot([1.04 1.04],[0 100],'k:','LineWidth',1)
 legend('\sigma_\eta','\sigma_\alpha')
 subplot(2,1,2)
 plot(Vinflist,real(sigma12./(sigma1.*sigma2)),'b-','LineWidth',2)
 hold on
 plot([1.04 1.04],[-1 1],'k:','LineWidth',1)
 xlabel('V_\infty/(c\omega_\alpha)')
 ylabel('\rho')
 axis([0 1.1 -1 1])

 % eof