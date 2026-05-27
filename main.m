close all
clear all
clc

% Set all the parameters  
N   = 1e6 ;            
par = SetParam ;

% Initial data
[x, v, N] = ICondition_particles(N,par) ;

% initialization Observables  
Et    = zeros(par.ntot+1,1);
Vt    = zeros(par.ntot+1,1);

% compute Observables
[E_x,~,~]   = Poisson(x,N,par);
Et(1) = 0.5 .* sum((E_x.^2),1).*par.dX ./ par.rho_x ;
Vt(1) = 0.5 .* sum(v(:,1).^2 + v(:,2).^2 + v(:,3).^2, 1) ./ N;

% Time cycle
for n=1:par.ntot 

    fprintf("t=%f \n",par.dt*n);
    [x,v,E_x] = Solve(x,v,N,par);

    % compute Observables
    Et(n+1) = 0.5 .* sum((E_x.^2),1).*par.dX ./ par.rho_x ;
    Vt(n+1) = 0.5 .* sum(v(:,1).^2 + v(:,2).^2 + v(:,3).^2, 1) ./ N;

end

% Plot the results
figure;
subplot(2,1,1);
plot(par.dt*(0:par.ntot), log(sqrt(2.*par.rho_x.*Et)));
xlabel('Time');
ylabel('Electric Energy');
title('Electric Energy vs Time');

subplot(2,1,2);
plot(par.dt*(0:par.ntot), Vt);
xlabel('Time');
ylabel('Temperature');
title('Temperature vs Time');