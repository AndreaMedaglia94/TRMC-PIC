function [x,v,E_x] = Solve(x,v,N,par)

binx              = discretize(x,par.X);
[x, v(:,1), ~]    = Transport(x,v(:,1),N,par,par.dt/2,binx);
binx              = discretize(x,par.X);

[x, v]            = Landau(x,v,N,par,binx);

[x, v(:,1), E_x]  = Transport(x,v(:,1),N,par,par.dt/2,binx);

end