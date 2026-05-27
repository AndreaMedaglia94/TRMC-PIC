function [x, v, N] = ICondition_particles(N, par)

% velocities
v = randn(N,3);
u = 0 ; E = 1 ;
v_prime = sum(v,1)/N ;  
E_prime = sum(v.^2,1)/N;
tau = sqrt( (E_prime-v_prime.^2/2)/(E-u.^2/2) );
lambda = v_prime - tau * u ;
v = (v - lambda)./tau ;
v_prime = sum(v,1)/N ;  
E_prime = sum(v.^2,1)/N;
tau = sqrt( (E_prime-v_prime.^2/2)/(E-u.^2/2) );
lambda = v_prime - tau * u ;
v = (v - lambda)./tau ;

% positions - stratified sampling 
fun   = @(x) (cos(x));
XX     = linspace(0,par.Lx,201);  
XXm    = (XX(2:end)+XX(1:end-1))./2 ;
dXm    = XXm(2) - XXm(1) ; 
fx = 1 + par.amplitude .* fun( par.wavelength .* XXm ) ;
cell_area = fx .* dXm ./ (2*pi / par.wavelength); 
N_cell    = cell_area .* N; 
N_cell    = round(N_cell);
if sum(N_cell) ~= N
    stop
end
x = zeros(N,1);
x(1:N_cell(1)) = XX(1) + ( XX(1+1)-XX(1) ) .* rand(N_cell(1),1) ;
for i=2:length(N_cell)
    x( (sum(N_cell(1:i-1))+1 : sum(N_cell(1:i-1))+N_cell(i)) ,1) = XX(i) + ( XX(i+1)-XX(i) ) .* rand(N_cell(i),1) ;
end
j  = randperm(N);
x = x(j);

end



