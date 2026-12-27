% Function vortex_getsys.m
%
%  Compute state-space matrices of the vortex solution on the airfoil.
%
%  Inputs: 
%    Nb: Number of panels on the airfoil
%    Nw: Number of panels on the wake
%    xa: Relative coordinates from the vortex locations to the reference point
%        for moment calculations.
%
%  Outputs:
%   Discrete-time state-space matrices.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [A,B,C,D]=vortex_getsys(Nb,Nw,xa)

% Define the value of the dissipation factor. These numbers have been
% obtained to enforce that the largest eigenvalue is 0.001, but it makes
% no actual difference to most results. It can be set to zero for bode
% plots.
epsilon=2.5e-4;
if Nw==Nb*30
    if Nb==100
        epsilon=0.2074e-4;
    elseif Nb==20
        epsilon=1.0193e-4;
    elseif Nb==8
        epsilon=2.5439e-4;
    end
end
if Nb==100
    if Nw==Nb*5
        epsilon=0.2224e-4;
    elseif Nw==Nb*15
        epsilon=0.2100e-4;
    elseif Nw==Nb*30
        epsilon=0.2074e-4;
    elseif Nw==Nb*100
        epsilon=0.2122e-4;
    elseif Nw==Nb*200
        epsilon=0.2426e-4;
    else
        epsilon=0.2e-4;
    end
end

%% Equations are written as: E x_a(n+1) = F x_a(n) + G w(n+1)
E=sparse(Nb+Nw,Nb+Nw);
F=sparse(Nb+Nw,Nb+Nw);
G=sparse(Nb+Nw,Nb);

% Non-penetration boundary conditions. Eq. (7.2)
for j=1:Nb
    for k=1:Nb+Nw
        E(j,k)=Nb/(2*pi*(k-j-1/2));  % ==1/(2*pi*(x(k)-xi(j)));
    end
end
G(1:Nb,1:Nb)=-eye(Nb);

% Kutta-Joukowski condition. Eq. (7.3)
E(Nb+1,1:Nb+1)=1;
F(Nb+1,1:Nb)  =1;

% Wake convection. Eq. (7.4)
for j=2:Nw
  E(Nb+j,Nb+j)  =1;
  F(Nb+j,Nb+j-1)=1;
end
F(Nb+Nw,Nb+Nw)=1-epsilon;  % Accumulate/dissipate vorticity in last panel.

% Transform from descriptor to regular form.
A=full(E\F);    % State matrix.
B=full(E\G);    % Input matrix.

%% Output equations
C=zeros(2,Nb+Nw);
% Lift coefficient:  Eq. (7.6) with first-order forward Euler for Gamma'.
for j=1:Nb
  C(1,j)=2-2*(Nb-j+1);
  Y(1,j)=2*(Nb-j+1);    % Contribution of Gamma_b^{n+1}
end

% Moment coefficient: Eq. (7.7) with first-order forward Euler for Gamma'.
for j=1:Nb
   beta=sum(xa(j:Nb));
   C(2,j)=-2*xa(j)+2*beta;
   Y(2,j)=-2*beta;       % Contribution of Gamma_b^{n+1}
end

% Use state equation to eliminate Gamma_b^{n+1}.
C=C+Y*A(1:Nb,:);
D=Y*B(1:Nb,:);
% eof