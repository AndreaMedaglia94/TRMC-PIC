function w = ConservativeGauss(N, u, E)

v = randn(N,3);

% u = 0 ; E = 1 ;
v_prime = sum(v,1)/N ;  
E_prime = sum(v.^2,1)/N;

tau = sqrt( (E_prime-v_prime.^2/2)/(E-u.^2/2) );
lambda = v_prime - tau * u ;

w = (v - lambda)./tau ;

end