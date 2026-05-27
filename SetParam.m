function params = SetParam()

%% ========================================================================
%  LANDAU DAMPING PARAMETERS
%  ========================================================================

params.wavelength = 0.5;
params.amplitude  = 0.1;

%% ========================================================================
%  COLLISION MODEL
%  ========================================================================

% Surrogate kernel:
% 1 -> D1
% 2 -> D2
% 3 -> D3
params.D = 3;

% Interaction kernel:
% 1 -> Maxwellian
% 2 -> Coulomb
params.Kernel = 1;

%% ========================================================================
%  SPATIAL DISCRETIZATION
%  ========================================================================

params.Nx = 32;
params.Lx = 2*pi / params.wavelength;
params.X  = linspace(0, params.Lx, params.Nx + 1);
params.dX = params.X(2) - params.X(1);
params.Xc = params.X(1:end-1) + params.dX/2;
params.rho_x = params.Lx;
params.eta = params.dX;

%% ========================================================================
%  VELOCITY DISCRETIZATION
%  ========================================================================

params.Nv = 50;
params.Lv = 6;
params.V = linspace(-params.Lv, params.Lv, params.Nv + 1);
params.dV = params.V(2) - params.V(1);
[params.V_x, params.V_y, params.V_z] = ...
    meshgrid(params.V, params.V, params.V);
params.rho_v = 1;

%% ========================================================================
%  TOTAL MASS
%  ========================================================================

params.rho = params.rho_x * params.rho_v;

%% ========================================================================
%  TIME DISCRETIZATION
%  ========================================================================

params.Tf = 10;
params.dt = 0.1;
params.ntot = ceil(params.Tf / params.dt);
params.time = 0 : params.dt : params.Tf;

%% ========================================================================
%  COLLISION FREQUENCY
%  ========================================================================

params.epsi = params.dt;
params.maxrho = 1 + params.amplitude;
params.Kn = 0.0 / params.epsi;

if params.Kn == 0
    params.nu = 0;
else
    params.nu = 1 - exp( ...
        -params.maxrho * params.dt / ...
        (params.Kn * params.epsi) );
end

N0   = 1 - params.nu;
N1   = (1 - params.nu) * params.nu;
Ninf = params.nu^2;

% Fraction of interacting particles
params.selec = [N0, N1, Ninf];

%% ========================================================================
%  POISSON MATRIX
%  ========================================================================

params.AA = MatrixPoisson( ...
    params.Nx, ...
    params.Lx);

%% ========================================================================
%  OUTPUT SETTINGS
%  ========================================================================

params.savedistr = 0;
params.save_t = 10;

%% ========================================================================
%  PHYSICAL PARAMETERS
%  ========================================================================

params.e = 1;
params.m = 1;
params.epsi0 = 1;
params.kB = 1;
params.Lambda = 0.5;

%% ========================================================================
%  TABLE FOR D1 KERNEL
%  ========================================================================

params.table = [
    0.01 100.5;
    0.02 50.50;
    0.03 33.84;
    0.04 25.50;
    0.05 20.50;
    0.06 17.17;
    0.07 14.79;
    0.08 13.01;
    0.09 11.62;
    0.10 10.51;
    0.20 5.516;
    0.30 3.845;
    0.40 2.987;
    0.50 2.448;
    0.60 2.067;
    0.70 1.779;
    0.80 1.551;
    0.90 1.363;
    1.00 1.207;
    2.00 0.4105;
    3.00 0.1496;
    4.00 0.05496
];

params.interp_method = 'linear';

end


function AA = MatrixPoisson(NNx, Lx)

% Finite difference matrix for Poisson equation
% with periodic boundary conditions

hx = Lx / NNx;

A = diag(2 * ones(1,NNx)) ...
    - diag(ones(1,NNx-1),1) ...
    - diag(ones(1,NNx-1),-1);

A(1,end) = -1;
A(end,1) = -1;

A = A / hx^2;

[Q,D] = eig(A);

lambda = diag(D);

lambda_inv = zeros(size(lambda));

lambda_inv(2:end) = 1 ./ lambda(2:end);

AA = Q * diag(lambda_inv) * Q';

end