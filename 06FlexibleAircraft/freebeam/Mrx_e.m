function Mrx=Mrx_e(rho,L)

Mrx=zeros(1,4);
for j=1:4
    Mfun = @(x)rho*shape(x,L,j);
    Mrx(j)=integral(Mfun,0,L);
end

% eof