function [P, info] = akusztika1d(p)
%AKUSZTIKA1D  1D akusztika elsőrendű rendszerként, eltolt (staggered, Yee-)
%   rácson:
%        rho v_t = -p_x,          (1/K) p_t = -v_x,     K = rho c^2
%   A nyomás a cellák közepén (x_j), a sebesség a cellahatárokon
%   (x_{j+1/2}) és fél időlépéssel eltolva van tárolva.
%
%   p.h        cellaméret [m];  p.rho, p.c: cellánkénti vektorok (N elem)
%   p.r        Courant-szám (max c alapján);  p.T  szimulált idő [s]
%   p.p0       kezdeti nyomás (N x 1), p.v0  kezdeti sebesség a belső
%              határokon (N-1 x 1), a t = -dt/2 pillanatban
%   p.vevo     cellaindexek, ahol p(t)-t minden lépésben mentjük
%   p.tsave    pillanatképek időpontjai
%   A két szélső határon v = 0 (merev fal).
    N = numel(p.rho);  h = p.h;
    rho = p.rho(:);  c = p.c(:);  K = rho.*c.^2;
    rhof = (rho(1:end-1) + rho(2:end))/2;          % sűrűség a határokon (számtani közép)
    dt = p.r*h/max(c);  nt = ceil(p.T/dt);  dt = p.T/nt;
    pr = p.p0(:);  v = p.v0(:);
    if ~isfield(p, 'vevo'), p.vevo = []; end
    if ~isfield(p, 'tsave'), p.tsave = p.T; end
    rec = zeros(numel(p.vevo), nt+1);  rec(:,1) = pr(p.vevo);
    P = zeros(N, numel(p.tsave));  ks = 1;
    while ks <= numel(p.tsave) && p.tsave(ks) <= 0, P(:,ks) = pr; ks = ks + 1; end
    for n = 1:nt
        v  = v - dt./(rhof*h).*diff(pr);                 % v^{n-1/2} -> v^{n+1/2}
        pr = pr - dt*K/h.*diff([0; v; 0]);               % p^n -> p^{n+1}, falak: v = 0
        rec(:, n+1) = pr(p.vevo);
        while ks <= numel(p.tsave) && p.tsave(ks) <= n*dt + 1e-15
            P(:,ks) = pr;  ks = ks + 1;
        end
    end
    info = struct('dt', dt, 'nt', nt, 'rec', rec, 'tv', (0:nt)*dt);
end
