function [x_fin, v_fin, E] = Transport(x_n, v_n, N, par, DT, binx)

[E,~,~] = Poisson(x_n, N, par);

v_np1 = v_n + DT .* E(binx);

x_np1 = x_n + DT .* v_np1;

x_np1 = mod(x_np1, par.Lx);

x_fin = x_np1;
v_fin = v_np1;

end