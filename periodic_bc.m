function [x_fin] = periodic_bc(x_in,L)

x_fin = x_in ;

while sum((x_in(:,1).^2+x_in(:,2).^2) > L^2) ~= 0

    theta = atan2(x_in(:,2),x_in(:,1)) ;
    dist  = (x_in(:,1).^2+x_in(:,2).^2) - L^2 ;
    rnew = (dist>0) .* sqrt(L^2-dist) + (dist<=0) .* 0 ;

    x_fin = ((x_in(:,1).^2+x_in(:,2).^2) > L^2) .* ( [rnew.*cos(theta), rnew.*sin(theta)] ) + ((x_in(:,1).^2+x_in(:,2).^2) <= L^2) .* x_in ;
    x_in = x_fin ;
end

end


