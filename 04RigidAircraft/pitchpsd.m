%
% pitchpsd.m: Plot the coefficients for the pitch response problem.
%
% Author: Rafael Palacios, r.palacios@imperial.ac.uk
% Latest update: Dec 2026
% 
% Note Dec'26: remove sqrt from 8/3 in von Karman's PSD.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
clear all, close all
styles={'b-','b--','b-.','b:'};
kt=[1 5 10 100];
for k=1:length(kt)
    xx=0:0.01:10;
    phi=1./(1+(xx/kt(k)).^2).* ...
        (1+(8/3)*xx.^2) ./ (1 + xx.^2).^(11/6);
    plot(xx,phi,styles{k},'LineWidth',2'), hold on
end

legend(['k_t=' num2str(kt(1))],...
       ['k_t=' num2str(kt(2))],...
       ['k_t=' num2str(kt(3))],...
       ['k_t=' num2str(kt(4))])
   
 xlabel('\omega T','FontSize',14,'FontWeight','bold')
 ylabel('\Xi','FontSize',14,'FontWeight','bold')