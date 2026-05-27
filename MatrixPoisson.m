function AA = MatrixPoisson(NNx,Lx,par) 

% matrix for solving the Poisson equation with finite difference and periodic bb
hx  = Lx ./ NNx ;
A = diag(2*ones(1,NNx)) - diag(1*ones(1,NNx-1),1) - diag(1*ones(1,NNx-1),-1) ;
A(1,end) = -1 ;  A(end,1) = -1 ; A = A ./ hx.^2 ;
eig_A  = eig(A); diag_LAMBDA(2:NNx) = 1./eig_A(2:NNx); diag_LAMBDA(1) = 0 ;
LAMBDA = diag(diag_LAMBDA);
[ESSE, ~]  = eig(A);
AA     = (ESSE * LAMBDA)/ESSE;


end