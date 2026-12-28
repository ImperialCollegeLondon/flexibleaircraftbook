% Function theodorsen. 
%  Compute the analytical expression for Theodorsen's lift deficiency
%  function in terms of modified Bessel functions of the second kind.
%
%  Inputs: an array of reduced frequencies, k_n, as real numbers.
%  Outputs: complex values of C(i k_n).
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: April 2023. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function C=theodorsen(k)
  if any(k(:) < 0)
      error('Input must be non-negative.')
  end
  C = ones(size(k));
  C(isnan(k)) = NaN;
  m = k > 0;
  if any(m(:))
      k0 = besselk(0, 1i*k(m));
      k1 = besselk(1, 1i*k(m));
      C(m) = k1 ./ (k0 + k1);
  end
end
