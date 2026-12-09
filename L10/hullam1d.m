function [U, x, t, info] = hullam1d(p)
%HULLAM1D  Az 1D hullámegyenlet  u_tt = c(x)^2 u_xx + f(x,t)  megoldása
%   explicit "leapfrog" (CTCS) sémával a [0, L] szakaszon.
%
%   p.L      a szakasz hossza                         [m]
%   p.Nx     cellák száma (Nx+1 rácspont, h = L/Nx)
%   p.c      hullámsebesség: szám, vagy függvény c(x) [m/s]
%   p.r      Courant-szám r = c_max*dt/h (alapért. 0.9), VAGY
%   p.dt     időlépés (ha meg van adva, ez az erősebb)
%   p.T      szimulált idő                            [s]
%   p.u0     kezdeti kitérés,   függvény u0(x)
%   p.v0     kezdeti sebesség,  függvény v0(x)  (alapért. 0)
%   p.f      forrás, függvény f(x,t)            (alapért. nincs)
%   p.bc     peremfeltételek {bal, jobb}: 'dirichlet' | 'neumann' | 'mur'
%   p.tsave  mentési időpontok (alapért. 101 egyenletes)
%   p.naiv   true: elsőrendű (hibás!) első lépés u1 = u0 + dt v0
%
%   U(:,k) a kitérés a t(k) időpontban; info.E az energia minden lépésben,
%   info.dt, info.r, info.h.
    if ~isfield(p,'r'), p.r = 0.9; end
    if ~isfield(p,'v0'), p.v0 = @(x) 0*x; end
    if ~isfield(p,'f'), p.f = []; end
    if ~isfield(p,'bc'), p.bc = {'dirichlet','dirichlet'}; end
    if ~isfield(p,'naiv'), p.naiv = false; end
    h = p.L/p.Nx;  x = (0:p.Nx)'*h;  N = p.Nx + 1;
    if isa(p.c, 'function_handle'), c = p.c(x); else, c = p.c*ones(N,1); end
    cmax = max(c);
    if isfield(p,'dt'), dt = p.dt; else, dt = p.r*h/cmax; end
    nt = ceil(p.T/dt - 1e-9);  dt = p.T/nt;        % pontosan T-ben érünk véget
    r2 = (c*dt/h).^2;  rr = cmax*dt/h;
    if ~isfield(p,'tsave'), p.tsave = linspace(0, p.T, 101); end
    t = p.tsave(:)';  U = zeros(N, numel(t));
    j = 2:N-1;
    % ---- kezdeti értékek és az első (Taylor-) lépés
    u0 = p.u0(x);  v0 = p.v0(x);
    lap = zeros(N,1);  lap(j) = u0(j+1) - 2*u0(j) + u0(j-1);
    lap = perem_lap(lap, u0, p.bc);
    if p.naiv
        u1 = u0 + dt*v0;
    else
        u1 = u0 + dt*v0 + 0.5*r2.*lap;
        if ~isempty(p.f), u1 = u1 + 0.5*dt^2*p.f(x, 0); end
    end
    u1 = perem_ertek(u1, u0, u0, p.bc, c, dt, h);
    E = zeros(nt+1, 1);  E(1) = energia(u0, u1, c, h, dt);
    ks = 1;  [U, ks] = ment(U, ks, t, 0, u0);
    [U, ks] = ment(U, ks, t, dt, u1);
    um = u0;  u = u1;
    for n = 1:nt-1
        un = zeros(N,1);
        un(j) = 2*u(j) - um(j) + r2(j).*(u(j+1) - 2*u(j) + u(j-1));
        if ~isempty(p.f), un(j) = un(j) + dt^2*p.f(x(j), n*dt); end
        un = perem_leapfrog(un, u, um, p.bc, r2);
        un = perem_ertek(un, u, um, p.bc, c, dt, h);
        E(n+1) = energia(u, un, c, h, dt);
        um = u;  u = un;
        [U, ks] = ment(U, ks, t, (n+1)*dt, u);
    end
    E(end) = E(end-1);
    info = struct('E', E, 'dt', dt, 'r', rr, 'h', h, 'nt', nt);
end

function lap = perem_lap(lap, u, bc)
% Neumann-peremen fiktív pont: u(-1) = u(1)  =>  lap = 2(u1 - u0)
    if strcmp(bc{1}, 'neumann'), lap(1)   = 2*(u(2) - u(1)); end
    if strcmp(bc{2}, 'neumann'), lap(end) = 2*(u(end-1) - u(end)); end
end

function un = perem_leapfrog(un, u, um, bc, r2)
    if strcmp(bc{1}, 'neumann')
        un(1) = 2*u(1) - um(1) + r2(1)*2*(u(2) - u(1));
    end
    if strcmp(bc{2}, 'neumann')
        un(end) = 2*u(end) - um(end) + r2(end)*2*(u(end-1) - u(end));
    end
end

function un = perem_ertek(un, u, um, bc, c, dt, h)
% Dirichlet: u = 0.  Mur (elsőrendű elnyelő perem, u_t -/+ c u_x = 0 diszkrét alakja):
%   u_0^{n+1} = u_1^n + (r-1)/(r+1) (u_1^{n+1} - u_0^n),  r = c dt/h
    if strcmp(bc{1}, 'dirichlet'), un(1) = 0; end
    if strcmp(bc{2}, 'dirichlet'), un(end) = 0; end
    if strcmp(bc{1}, 'mur')
        r = c(1)*dt/h;  un(1) = u(2) + (r-1)/(r+1)*(un(2) - u(1));
    end
    if strcmp(bc{2}, 'mur')
        r = c(end)*dt/h;  un(end) = u(end-1) + (r-1)/(r+1)*(un(end-1) - u(end));
    end
end

function E = energia(u, un, c, h, dt)
% A leapfrog által (Dirichlet-peremmel, állandó c-vel) pontosan megőrzött
% diszkrét energia a t_{n+1/2} időpontban.
    ut = (un - u)/dt;
    cm = (c(1:end-1) + c(2:end))/2;
    E  = 0.5*h*sum(ut.^2) + 0.5*sum(cm.^2 .* diff(u).*diff(un))/h;
end

function [U, ks] = ment(U, ks, t, tn, u)
    while ks <= numel(t) && abs(t(ks) - tn) < 1e-9*max(1, abs(tn)) + 1e-12
        U(:, ks) = u;  ks = ks + 1;
    end
    % ha a mentési időpont két lépés közé esik, a legközelebbi lépést mentjük
    while ks <= numel(t) && t(ks) < tn - 1e-12
        U(:, ks) = u;  ks = ks + 1;
    end
end
