function [x, w] = Landau(x,w,N,par,binx)

cell_particles = accumarray(binx, (1:N)', [par.Nx, 1], @(x) {x}); 

for k = 1:par.Nx
    current_idx  = cell_particles{k};
    Ncellk       = length(current_idx);
    if isempty(current_idx)
        continue; 
    end

    % local quantities
    Uk = sum(w(current_idx,:),1)./Ncellk;
    % Tk = sum(w(current_idx,1).^2+w(current_idx,2).^2+w(current_idx,3).^2,1)./Ncellk./3;
    Tk = sum( (w(current_idx,1)-Uk(1)).^2 + (w(current_idx,2)-Uk(2)).^2 + (w(current_idx,3)-Uk(3)).^2,1)./Ncellk./3 ;

    [~, n_int_2, n_int_3] = AdjustNi(Ncellk, par.selec(1), par.selec(2), par.selec(3));

    shuffled  = current_idx(randperm(n_int_2+n_int_3));
    shuffled2 = shuffled(1:n_int_2);
    shuffled3 = shuffled(n_int_2+1:n_int_2+n_int_3);

    j1 = shuffled2(1:n_int_2/2);
    j2 = shuffled2(n_int_2/2+1:n_int_2);

    wxi = w(j1,1); wxj=w(j2,1);
    wyi = w(j1,2); wyj=w(j2,2);
    wzi = w(j1,3); wzj=w(j2,3);

    qx  = wxi-wxj; 
    qy  = wyi-wyj; 
    qz  = wzi-wzj; 

    qtilde = sqrt(qx.^2 + qy.^2 + qz.^2) ;

    switch par.Kernel
        case 1
            one_over_t = ones(n_int_2/2,1) ;
        case 2
            one_over_t = 4.*pi.*(par.e.^2./(4.*pi.*par.m./2.*par.epsi0)).^2.*par.Lambda./(qtilde.^3);
    end

    switch par.D
        case 1
            tau0    = par.epsi./2 .* one_over_t;
            A = getA(tau0, par);
            U = rand(length(tau0),1); 
            ct = getCost(U,A);
        case 2
            tau0    = par.epsi./2 .* one_over_t;
            nu_tau0 = (1 - 2 .* tau0) ;
            ct      = nu_tau0.*(tau0<=1) + (-1).*(tau0>1);
        case 3
            tau0  = par.epsi./2 .* one_over_t;
            ct    = -2.*tanh(tau0)+1;
    end

    st    = sin(acos(ct));

    qperp = sqrt(qy.^2 + qz.^2);
    ep    = 2.*pi.*rand(length(j1),1);

    hx = qperp .* cos(ep);
    hy = -(qy.*qx.*cos(ep)+qtilde.*qz.*sin(ep))./qperp;
    hz = -(qz.*qx.*cos(ep)-qtilde.*qy.*sin(ep))./qperp;

    w(j1,1)=wxi - 0.5.*(qx.*(1-ct) + hx.*st);
    w(j1,2)=wyi - 0.5.*(qy.*(1-ct) + hy.*st);
    w(j1,3)=wzi - 0.5.*(qz.*(1-ct) + hz.*st);

    w(j2,1)=wxj + 0.5.*(qx.*(1-ct) + hx.*st);
    w(j2,2)=wyj + 0.5.*(qy.*(1-ct) + hy.*st);
    w(j2,3)=wzj + 0.5.*(qz.*(1-ct) + hz.*st);

    vGaussRescaled = ConservativeGauss(n_int_3, 0, 1);

    w(shuffled3,:) = Uk + sqrt(Tk) .* vGaussRescaled;

end

end