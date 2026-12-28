% Function Sears. 
%  Compute the analytical expression for Sears's function about the 
%  leading edge in terms of modified Bessel functions of the second kind.
%
%  Inputs: an array of reduced frequencies, k_n, as real numbers.
%  Outputs: complex values of S_0(i k_n).
%
% Written by: Rafael Palacios (r.palacios@imperial.ac.uk)
% Latest update: April 2023. 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function S0=sears(k)
  if any(k(:) < 0)
      error('Input must be non-negative.')
  end
  S0 = ones(size(k));
  S0(isnan(k)) = NaN;
  m = k > 0;
  if any(m(:))
      km = k(m);
      S0(m) = exp(-1i*km) ./ (1i*km .* (besselk(0, 1i*km) + besselk(1, 1i*km)));
  end
end