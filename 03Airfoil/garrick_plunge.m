% garrick_plunge.m
%
% Computes induced drag due to harmonic plunging motions.
%
% Dependencies:
%    theodorsen.m: Analytical expression for Theodorsen's lift deficiency
%                  function.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%% 
close all, clear

linestyles={'b:','b--','b-.','b-'};
k=[0.25:0.25:1];
ks=0:0.01:2*pi;
h=cos(ks);
for j=1:length(k)
    C=theodorsen(k(j));
    Cd=-2*pi*k(j)^2*(imag(C)*cos(ks)+real(C)*sin(ks)).^2;
    
    plot(h,Cd,linestyles{j},'LineWidth',1), hold on
end
grid on
ylabel('c_{di}')
xlabel('h_0/(c/2)')
legend(arrayfun(@(kv) ['k=' num2str(kv)], k, 'UniformOutput', false))