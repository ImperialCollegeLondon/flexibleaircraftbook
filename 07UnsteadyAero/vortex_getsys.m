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
% obtained to enforce that the largest eigenvalue is -0.001, but it makes
% no actual difference to most results. It can be set to zero for bode
% plots.
epsilon=2.5e-4;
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
elseif Nw==Nb*30
    if Nb==20
        epsilon=1.0193e-4;
    elseif Nb==8
        epsilon=2.5439e-4;
    end
end

%% Block elimination of descriptor form: E x_a(n+1) = F x_a(n) + G w(n+1)
N = Nb + Nw;
j_idx = (1:Nb)';
k_idx = 1:N;
K = Nb ./ (2*pi*(k_idx - j_idx - 0.5));
Kb = K(:,1:Nb);
Kw = K(:,Nb+1:N);

% Eliminate wake equations (except first wake panel) to leave an Nb x Nb solve
% for the bound vortices: (Kb - Kw(:,1)*ones(1,Nb)) * Gamma_b(n+1) = -KwP*x(n) - w(n+1).
KwP = zeros(Nb, N);
KwP(:,1:Nb) = repmat(Kw(:,1), 1, Nb);
KwP(:,Nb+1:N-1) = Kw(:,2:Nw);
KwP(:,N) = (1 - epsilon)*Kw(:,Nw);
M_bound = Kb - repmat(Kw(:,1), 1, Nb);

A = zeros(N, N);
B = zeros(N, Nb);
A(1:Nb,:) = -(M_bound \ KwP);
B(1:Nb,:) = -(M_bound \ eye(Nb));

% Wake rows: Kutta-Joukowski condition Eq. (7.3) and convection Eq. (7.4).
A(Nb+1,1:Nb) = 1;
idx = (Nb+2:N)';
if ~isempty(idx)
    A(sub2ind([N, N], idx, idx-1)) = 1;
end
A(N,N) = 1 - epsilon;
A(Nb+1,:) = A(Nb+1,:) - sum(A(1:Nb,:), 1);
B(Nb+1,:) = -sum(B(1:Nb,:), 1);

%% Output equations (preallocated & vectorized)
C = zeros(2, N);
Y = zeros(2, Nb);

% Lift coefficient: Eq. (7.6) with first-order forward Euler for Gamma'.
n_rem = Nb - (1:Nb) + 1;
C(1,1:Nb) = 2 - 2*n_rem;
Y(1,1:Nb) = 2*n_rem;

% Moment coefficient: Eq. (7.7) with first-order forward Euler for Gamma'.
xa_b = reshape(xa(1:Nb), 1, Nb);
beta = fliplr(cumsum(fliplr(xa_b)));
C(2,1:Nb) = -2*xa_b + 2*beta;
Y(2,1:Nb) = -2*beta;

% Use state equation to eliminate Gamma_b^{n+1}.
C = C + Y*A(1:Nb,:);
D = Y*B(1:Nb,:);
% eof