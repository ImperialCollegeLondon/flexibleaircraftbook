% Initial conditions:
x0 = zeros(4*N+3,1);

% Rotation with constant angular velocity at the centre of mass.
% x0(3,1)=0.1*pi/2;  
% x0(2,1)= x0(3,1)*L/2;

% Ramped force couple (pure moment -Fmax*L) at root and tip.
F=zeros(2*N+3,1);
F(3,1)=-Fmax*L;
F(3+2*N-1,1)=Fmax;
 

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Solve rigid problem.
% For pure moment, solution is a omega=at^2 for t<Tmax, with a=FmaxL/(2TmaxIB_cg)
 [t,x_rigid]=ode45(@frigid,[0:dt:tfinal],x0(1:3,1));
 
% out_rigid=post_snaps(rBP,x_rigid,zeros(length(t),N),dt,10);
    
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Modal solution
xmodal0=zeros(3+2*Nflexmodes,1);
Fmodal=transpose(V1(:,1:3+Nflexmodes))*F;
[t,xmodal]=ode45(@flinear,[0:dt:tfinal],xmodal0);
v1_rigid=xmodal(:,1:3+Nflexmodes)*transpose(V1(1:3,1:3+Nflexmodes));
xi1     =xmodal(:,Nflexmodes+4:end)*transpose(V1(4:end,4:3+Nflexmodes));
x1      =[v1_rigid, xi1];



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%   
% Plot modal amplitudes.
figure
subplot(3,1,1)
plot(t,xmodal(:,3),'k','LineWidth',2)
ylabel('dq_3/dt','FontSize',16)
legend(['EI=' num2str(EI) ' Nm^2'])
subplot(3,1,2)
plot(t,xmodal(:,Nflexmodes+5),'k','LineWidth',2)
ylabel('q_5','FontSize',16)
subplot(3,1,3)
plot(t,xmodal(:,Nflexmodes+7),'k--','LineWidth',2)
ylabel('q_7','FontSize',16)
xlabel('t (s)','FontSize',16)



% Create beam deformation plot.
out1=post_snaps(rBP,x1(:,1:3),x1(:,4:2:end),dt,20);

% Compare rigid and modal solution at reference-frame origin B (x=0).
figure
subplot(1,2,1)
    plot(t,x_rigid(:,2),'k:','LineWidth',2)
    hold on
    plot(t,x1(:,2),'k--','LineWidth',2)
    ylabel('v_z (m/s)')
    legend('Rigid',['EI=' num2str(EI) ' Nm^2'])
    grid on

subplot(1,2,2)
    plot(t,x_rigid(:,3),'k:','LineWidth',2)
    hold on
    plot(t,x1(:,3),'k--','LineWidth',2)
    ylabel('\omega_y (rad/s)')
    grid on

    
figure    
    plot(t,x1(:,end-1)/L,'k--','LineWidth',2)
    ylabel('w(L)/L')
    xlabel('t (s)')
    grid on
    



figure
subplot(2,1,1)
    plot(t,x1(:,1:3))
    grid on
    legend('Vx','Vz','Wy')

subplot(2,1,2)
    plot(t,x1(:,4:2:end)/L)
    ylabel('w/L')
    xlabel('time')
    grid on

    


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% solve the problem using stiff ODE solver.

[t,x2]=ode15s(@fnln,[0:dt:tfinal],x0);

figure
subplot(2,1,1)
    plot(t,x2(:,1:3))
    grid on
    legend('Vx','Vz','Wy')

subplot(2,1,2)
    plot(t,x2(:,2*N+4:2:end)/L)
    ylabel('w/L')
    xlabel('time')
    grid on

figure
    v_all=x2(:,1:2*N+3);
    xi_all=x2(:,2*N+4:end);
    KinEnergy=0.5*sum((v_all*M0).*v_all,2);
    PotEnergy=0.5*sum((xi_all*Kss).*xi_all,2);
    plot(t,KinEnergy,'k--'), hold on
    plot(t,PotEnergy,'k')
    plot(t,KinEnergy+PotEnergy)
    xlabel('t (s)')
    ylabel('Energy')
    legend('Kinetic Energy','Potential Energy','Total Energy')
    grid on

out2=post_snaps(rBP,x2(:,1:3),x2(:,2*N+4:2:end-1),dt,10);

%post_video(VideoWriter('flyingbar.avi'),...
%           rBP,out2,x2(:,2*N+4:2:end-1),dt,size(t)/100);

    
    
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
function dxdt=flinear(t,x)
    global Nflexmodes Tmax omega Fmodal
    A=zeros(2*Nflexmodes+3);
    for j=1:Nflexmodes
        A(3+j,3+Nflexmodes+j)=-omega(j+3)^2;
        A(3+Nflexmodes+j,3+j)=1;
    end
    Force=[Fmodal(1:Nflexmodes+3,1); zeros(Nflexmodes,1)];
    if t<Tmax
      Force=Force*t/Tmax;
    end
    dxdt = A * x + Force;
end


% Nonlinear rigid solution.    
function dxdt = frigid(t,x)
  global M0 m rcgcross F Tmax
    vB=x(1:2);
    oB=x(3);
    
    oBcross=[[0 oB]; [-oB 0]];

    C=[[m*oBcross       -m*oBcross*rcgcross];
       [zeros(1,2)       m*rcgcross(2)*vB(1)]];
   
    Force=F(1:3,1);
    if t<Tmax
      Force=Force*t/Tmax;
    end
   dxdt = M0(1:3,1:3)\(Force - C*x);
end


% Nonlinear solution (constant-M0 Boltzmann-Hamel equations). The coupling
% -oB*v0*Mrx acts on the elastic equations, so that a beam in force-free
% rigid-body flight stays undeformed.
function dxdt = fnln(t,x)
  global M0 Kss m rcgcross Mrx F Tmax
    Nxi=(length(x)-3)/2;
    v0=x(1); v1=x(2); oB=x(3);
    ve=x(4:Nxi+3);
    xi=x(Nxi+4:end);

    mrx_ve = Mrx(2,:)*ve;
    cv = zeros(Nxi+3,1);
    cv(1) = oB*(m*v1 - m*rcgcross(2)*oB + mrx_ve);
    cv(2) = -oB*(m*v0);
    cv(3) = v0*m*rcgcross(2)*oB;
    cv(4:end) = -oB*v0*Mrx(2,:)';

    rhs = F;
    if t<Tmax
      rhs = rhs*(t/Tmax);
    end
    rhs = rhs - cv;
    rhs(4:end) = rhs(4:end) - Kss*xi;
    dxdt = [M0 \ rhs; ve];
end
% eof