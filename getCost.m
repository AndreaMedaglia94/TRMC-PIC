function [ct] = getCost(U,A)

v1 = (A < 1e-8) .* (2.*U - 1 - (2.*U - 1).^2./2.* A) ;
v2 = (A > 400 ) .* 1 ;
v3 = (A > 1e-8) .* (A < 400 ) .* log( U.*exp(A) + (1-U).*exp(-A) ) ./ A ;

v3(find(isnan(v3))) = 0 ;

ct = v1 + v2 + v3 ;

end