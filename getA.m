function A = getA(x, par)

% Preallocazione
A = zeros(size(x));

% Caso 1: x < 0.01
idx_low    = x < 0.01;
A(idx_low) = 1 ./ x(idx_low);

% Caso 3: x > 3
idx_high    = x > 3;
A(idx_high) = 3 * exp(-x(idx_high));

% Caso 2: Interpolazione per x tra 0.01 e 3
idx_mid = ~(idx_low | idx_high);
x_mid   = x(idx_mid);

% Interpolazione solo su [0.01, 3] — esclusi valori oltre i bordi
A(idx_mid) = interp1(par.table(:,1), par.table(:,2), x_mid, par.interp_method, 'extrap');

end