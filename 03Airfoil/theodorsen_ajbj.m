% Function theodorsen_ajbj. 
%  Compute the coefficients a_j and b_j that result when the RFA to 
%  Theodorsen's lift deficiency function is written in the form 
%  1 - sum_j(a_j*x/(b_j+x)).
%
%  Inputs: Order of the approximation (Na).
%  Outputs: a_j, b_j coefficients approximating C(ik).
%
% Dependencies:
%    theodorsen_rfa.m: RFA to Theodorsen's lift deficiency function.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [a,b]=theodorsen_ajbj(Na)

    % First, obtain the RFA to Theodorsen of order Na.
    sysC=theodorsen_rfa(Na);

    % Rewrite as 1 - sum_j(a_j*x/(b_j+x)) using partial fractions of the
    % transfer function (enforcing the exact steady limit C(0) = 1).
    [num, den] = tfdata(sysC, 'v');
    num(end) = den(end);
    [r, p, ~] = residue(num, den);
    b = -p;
    a = r ./ b;
    [~, idx] = sort(real(b));
    a = a(idx);
    b = b(idx);
end
% eof