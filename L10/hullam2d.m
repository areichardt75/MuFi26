function [U, t, info] = hullam2d(p)
%HULLAM2D  A 2D hullámegyenlet  u_tt = c^2 (u_xx + u_yy) + f  megoldása
%   leapfrog sémával, ötpontos Laplace-sablonnal, vektorizáltan.
%
%   p.Nx, p.Ny  rácspontok száma x és y irányban (h egyenlő)
%   p.h         rácsállandó [m]
%   p.c         hullámsebesség: szám vagy Ny x Nx mátrix [m/s]
%   p.r         Courant-szám r = c_max dt / h  (stabil, ha r <= 1/sqrt(2))
%   p.T         szimulált idő [s]
%   p.u0, p.v0  kezdeti kitérés / sebesség: Ny x Nx mátrix (alapért. 0)
%   p.bc        külső perem: 'dirichlet' | 'neumann' | 'mur'
%   p.fal       Ny x Nx logikai maszk: itt u = 0 (merev fal, akadály)
%   p.forras    struktúratömb: .maszk (Ny x Nx logikai), .s (függvény s(t));
%               "puha" forrás: a forráspontokban u_tt-hez s(t) adódik
%   p.vevo      K x 2 mátrix [iy ix]: ezekben a pontokban minden lépésben mentünk
%   p.tsave     pillanatképek időpontjai
%   p.atlag     [t1 t2]: u^2 időátlaga ebben az ablakban (intenzitás)
%
%   U(:,:,k) pillanatkép; info.dt, info.vevo (K x nt), info.tv, info.I
    [Ny, Nx] = deal(p.Ny, p.Nx);  h = p.h;
    if ~isfield(p,'u0'), p.u0 = zeros(Ny, Nx); end
    if ~isfield(p,'v0'), p.v0 = zeros(Ny, Nx); end
    if ~isfield(p,'bc'), p.bc = 'dirichlet'; end
    if ~isfield(p,'fal'), p.fal = false(Ny, Nx); end
    if ~isfield(p,'forras'), p.forras = []; end
    if ~isfield(p,'vevo'), p.vevo = zeros(0, 2); end
    if ~isfield(p,'tsave'), p.tsave = p.T; end
    if ~isfield(p,'atlag'), p.atlag = []; end
    if isscalar(p.c), c = p.c*ones(Ny, Nx); else, c = p.c; end
    dt = p.r*h/max(c(:));  nt = ceil(p.T/dt - 1e-9);  dt = p.T/nt;
    C2 = (c*dt/h).^2;
    I = 2:Ny-1;  J = 2:Nx-1;
    lap = @(u) u(I+1,J) + u(I-1,J) + u(I,J+1) + u(I,J-1) - 4*u(I,J);
    neu = strcmp(p.bc, 'neumann');
    if neu, I = 1:Ny; J = 1:Nx; lap = @lap_neumann; end
    fv = @(tt) forras_ertek(p.forras, tt, Ny, Nx);
    % ---- első lépés (Taylor)
    u0 = p.u0;  u1 = u0 + dt*p.v0;
    u1(I,J) = u1(I,J) + 0.5*C2(I,J).*lap(u0);
    u1 = u1 + 0.5*dt^2*fv(0);
    u1 = perem(u1, u0, u0, p.bc, c, dt, h);  u1(p.fal) = 0;
    t = p.tsave(:)';  U = zeros(Ny, Nx, numel(t));  ks = 1;
    K = size(p.vevo, 1);  ind = sub2ind([Ny Nx], p.vevo(:,1), p.vevo(:,2));
    vev = zeros(K, nt+1);  vev(:,1) = u0(ind);  vev(:,2) = u1(ind);
    Isum = zeros(Ny, Nx);  nsum = 0;
    [U, ks] = ment(U, ks, t, 0, u0);  [U, ks] = ment(U, ks, t, dt, u1);
    um = u0;  u = u1;
    for n = 1:nt-1
        un = 2*u - um;
        un(I,J) = un(I,J) + C2(I,J).*lap(u);
        un = un + dt^2*fv(n*dt);
        un = perem(un, u, um, p.bc, c, dt, h);
        un(p.fal) = 0;
        um = u;  u = un;  tn = (n+1)*dt;
        vev(:, n+2) = u(ind);
        if ~isempty(p.atlag) && tn >= p.atlag(1) && tn <= p.atlag(2)
            Isum = Isum + u.^2;  nsum = nsum + 1;
        end
        [U, ks] = ment(U, ks, t, tn, u);
    end
    info = struct('dt', dt, 'nt', nt, 'vevo', vev, 'tv', (0:nt)*dt, ...
                  'I', Isum/max(nsum, 1));
end

function L = lap_neumann(u)
% ötpontos Laplace a teljes rácson, fiktív pontokkal: u(0) = u(2) (du/dn = 0)
    ue = [u(2,:); u; u(end-1,:)];
    ue = [ue(:,2), ue, ue(:,end-1)];
    L = ue(1:end-2,2:end-1) + ue(3:end,2:end-1) + ue(2:end-1,1:end-2) ...
        + ue(2:end-1,3:end) - 4*u;
end

function f = forras_ertek(F, tt, Ny, Nx)
    f = zeros(Ny, Nx);
    for k = 1:numel(F), f(F(k).maszk) = f(F(k).maszk) + F(k).s(tt); end
end

function un = perem(un, u, um, bc, c, dt, h)
    switch bc
        case 'dirichlet'
            un([1 end], :) = 0;  un(:, [1 end]) = 0;
        case 'neumann'
            % semmi teendő: a lap_neumann a fiktív pontokkal már kezelte
        case 'mur'
            % elsőrendű Mur-perem mind a négy oldalon (merőleges beesésre pontos)
            k = (c*dt/h - 1)./(c*dt/h + 1);
            un(:,1)   = u(:,2)     + k(:,1)  .*(un(:,2)     - u(:,1));
            un(:,end) = u(:,end-1) + k(:,end).*(un(:,end-1) - u(:,end));
            un(1,:)   = u(2,:)     + k(1,:)  .*(un(2,:)     - u(1,:));
            un(end,:) = u(end-1,:) + k(end,:).*(un(end-1,:) - u(end,:));
    end
end

function [U, ks] = ment(U, ks, t, tn, u)
    while ks <= numel(t) && t(ks) <= tn + 1e-12
        U(:,:,ks) = u;  ks = ks + 1;
    end
end
