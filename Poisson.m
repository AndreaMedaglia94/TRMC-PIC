function [E, rho, phi] = Poisson(x, N, par)

% Particle density
rho = histcounts(x, par.X);
rho = rho ./ (N * par.dX) * par.rho_x;

% Cell-to-node interpolation
fx = zeros(1, par.Nx + 1);
fx(2:par.Nx) = ...
    0.5 * (rho(2:par.Nx) + rho(1:par.Nx-1));
fx(1) = ...
    0.5 * (rho(1) + rho(par.Nx));
fx(par.Nx+1) = fx(1);

% Poisson RHS
rhs = fx - 1;

% Solve Poisson equation
phi = par.AA * rhs(1:end-1)';
phi(par.Nx+1) = phi(1);

% Electric field
E = -(circshift(phi,-1) - circshift(phi,1)) ...
    / (2*par.dX);

end