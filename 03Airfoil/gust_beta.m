% gust_beta.m
% 
%     Compute gust alleviation factor for 1-DoF airfoil.
%
% Dependencies:
%    theodorsen_ajbj.m: aj & bj coefficients of RFA to Theodorsen.
%    sears_rfa.m: RFA to Sears's function.
%
% Copyright, Rafael Palacios, December 2026
%            r.palacios@imperial.ac.uk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear, close all 

% RFA of Theodorsen's Lift deficiency function.
[a,b]=theodorsen_ajbj(2);
a_1=a(1); a_2=a(2); b_1=b(1);b_2=b(2);

% Uncomment to use Jones's coefficients instead.
% a_1=0.165; a_2=0.335; b_1=0.0455; b_2=0.3;

% Obtain RFA approximation to Sears of order 5.
ssys5=sears_rfa(5);

Hlist=[0.4:0.4:100];
mulist=[.2:.2:100];

dH=100;  % Discretization of the gust profile.
numH=6;% Number of gusts lengths that each simulation runs for.

beta=zeros(length(Hlist),length(mulist));

for j=1:length(Hlist)  % Gradient in semichords.
  H=Hlist(j);

  % Create 1-cos gust velocity profile.
  t=0:H/dH:numH*H;
  wg=zeros(size(t));
  wg(1:2*dH)=0.5*(1-cos(pi*t(1:2*dH)/H));

  % Obtain lift due to gust velocity (independent of mu).
  [CLg, tg]=lsim(ssys5,wg,t);  % Lift divided by 2\pi.

  for k=1:length(mulist)
  mu=mulist(k);

  % Equations of motion for the 1-dof aerofoil. 
  A=[-1/(4*mu+1) 2*a_1*b_1/(4*mu+1)  2*a_2*b_2/(4*mu+1);
      -1 -b_1 0;
      -1 0 -b_2];
  B=[2/(4*mu+1); 0; 0];
  
  % Output is the acceleration.
  C=A(1,:);
  D=B(1,1);
  sysgust=ss(A,B,C,D);

  % Solve problem.
  [ydot, ~]=lsim(sysgust,CLg,tg);
  beta(j,k)=2*mu*max(ydot);
  end
end

figure
plot(Hlist,beta(:,25:25:end),'k'), hold on
xlabel('Nondimensional gust gradient, 2H/c','FontSize',14,'FontWeight','bold')
ylabel('Gust alleviation factor, \beta','FontSize',14,'FontWeight','bold')
axis([0 50 0 1])

Href=0.01:0.01:100;
Kg=zeros(1,length(mulist));
iKg=zeros(1,length(mulist));
for k=1:length(mulist)
 [Kg(k), iKg(k)]=max(spline(Hlist,beta(:,k),Href));
end
hold on
plot(Href(iKg),Kg,'b--','LineWidth',2)


figure
Kgref=0.88*mulist./(5.3+mulist);
plot(mulist,Kg,'b--','LineWidth',2), hold on
plot(mulist,Kgref,'k','LineWidth',2)
grid on
axis([0 100 0 1])
xlabel('Mass parameter, \mu','FontSize',14,'FontWeight','bold')
ylabel('Critical gust alleviation factor, K_g','FontSize',14,'FontWeight','bold')
legend('1-DoF aerofoil','FAR25 formula')


