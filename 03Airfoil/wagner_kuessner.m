% wagner_kuessner.m
%
% Compute step responses to pitch and gust inputs.
%
% Dependencies:
%    theodorsen.m: Analytical expression for Theodorsen's lift deficiency
%                  function.
%    sears.m: Analytical expression for Sears's function.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear, close all

% Obtain RFA approximation to Theodorsen's function. Remove asymptotic
% value of C(k) as k->infty to speed up convergence.
k=0:0.0005:20;
theodm=@(x) theodorsen(x)-0.5;
tsys=frd(theodm(k),k);
tsys10=fitmagfrd(tsys,10);   % Fit a SS of dimension 10.

% Compute step response on a shared reduced-time grid, including the 0.5 limit.
s=0:0.05:50;
yt10=step(0.5+tsys10,s);


% Repeat the process with Sears's function. Here the function goes to zero
% at infinity.
ssys=frd(sears(k),k);
ssys10=fitmagfrd(ssys,10);
ys10=step(ssys10,s);


% Plot results, including Jones approximations
figure
plot(s,yt10,'k-', 'LineWidth',2), hold on
plot(s,1-0.165*exp(-0.0455*s)-0.335*exp(-0.3*s),'b-.')
plot(s,ys10,'k--','LineWidth',2)
plot(s,1-0.5*exp(-0.13*s)-0.5*exp(-1*s),'b:')
axis([0 50 0 1]); grid on
legend('Wagner, \phi','Wagner, 2-state','Kuessner, \psi','Kuessner, 2-state')
xlabel('s=2V_\infty t/c')
ylabel('\phi(s), \psi(s)')

% eof
