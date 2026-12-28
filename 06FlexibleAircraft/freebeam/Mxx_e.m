function Mxx=Mxx_e(rho,L)

Mxx=zeros(4,4);
for i=1:4
  for j=1:4
    Mfun = @(x)rho*shape(x,L,i).*shape(x,L,j);
    Mxx(i,j)=integral(Mfun,0,L);
  end
end

% eof