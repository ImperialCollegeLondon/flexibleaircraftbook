% Function sears_ajbj. 
%  Compute the coefficients a_j and b_j that result when the RFA to 
%  Sears's function is written in the form 1 - sum_j(a_j*x/(b_j+x)).
%
%  Inputs: Order of the approximation (Na).
%  Outputs: a_j and b_j coefficients approximating S_0(ik).
%
% Dependencies:
%    sears_rfa.m: RFA to Sears's function.
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: December 2026.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function [a,b]=sears_ajbj(Na)

    % First, obtain the RFA to Sears of order Na.
    sysS0=sears_rfa(Na);

    % Rewrite as 1 - sum_j(a_j*x/(b_j+x)) using partial fractions of the
    % transfer function (enforcing the exact steady limit S_0(0) = 1).
    [num, den] = tfdata(sysS0, 'v');
    num(end) = den(end);
    [r, p, ~] = residue(num, den);
    b = -p;
    a = r ./ b;
    [~, idx] = sort(real(b));
    a = a(idx);
    b = b(idx);
end
% eof