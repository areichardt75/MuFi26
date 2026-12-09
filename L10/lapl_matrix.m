function A = lapl_matrix(Ny, Nx)
%LAPL_MATRIX  Az ötpontos Laplace-operátor (h^2-tel szorozva) ritka mátrixa
%   a belső pontokon; a peremen nulla sor (Dirichlet: u = 0 marad).
    ex = ones(Nx,1);  ey = ones(Ny,1);
    Dx = spdiags([ex -2*ex ex], -1:1, Nx, Nx);
    Dy = spdiags([ey -2*ey ey], -1:1, Ny, Ny);
    A  = kron(speye(Nx), Dy) + kron(Dx, speye(Ny));
    belso = false(Ny, Nx);  belso(2:end-1, 2:end-1) = true;
    A(~belso(:), :) = 0;
end
