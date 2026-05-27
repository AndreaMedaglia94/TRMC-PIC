function Obs = SetObservables(x,v,par,N)

Obs{1} = zeros(par.ntot+1,1);
E  = Poisson(x,par);
Obs{1}(1,1) = sqrt(sum((E.^2),2).*par.dX) ;

end