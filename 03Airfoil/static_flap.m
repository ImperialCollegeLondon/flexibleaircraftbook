% static_flap.m
%  Compute ideal lift and moment coefficients from trailing-edge flap.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%%%%%%%%%%%%%%%%%%%
clear, close all

% Nondimensional flap-hinge location:
theta_fh=0:0.001:pi;
nu_fh=-cos(theta_fh);

CL_beta0= 2*(pi-theta_fh+sin(theta_fh));
CL_beta1= 2*(pi-theta_fh).*(1/2-nu_fh)+(2-nu_fh).*sin(theta_fh);
CM_beta0=-((1+nu_fh)/2).*sin(theta_fh);
CM_beta1=-(1/4)*(pi-theta_fh+(2/3-nu_fh-2/3*nu_fh.^2).*sin(theta_fh));

figure
yyaxis left
plot(nu_fh,CL_beta1/pi,'--','LineWidth',2), hold on
plot(nu_fh,CL_beta0/pi,'-','LineWidth',2)
ylabel('C_L/\pi','FontSize',12,'FontWeight','bold')
yticks([0 1 2 3 4])

yyaxis right
plot(nu_fh,(4/pi)*CM_beta1,'--','LineWidth',2), hold on
plot(nu_fh,(4/pi)*CM_beta0,'-','LineWidth',2)
ylabel('C_M/(\pi/4)','FontSize',12,'FontWeight','bold')
yticks([-1 -0.75 -0.5 -0.25 0])

xlabel('\nu_{fh}','FontSize',12,'FontWeight','bold')
legend('C_{L\beta''}','C_{L\beta}','C_{M\beta''}','C_{M\beta}')
grid on