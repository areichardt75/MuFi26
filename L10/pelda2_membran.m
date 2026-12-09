%% 2. példa: 2D hullámok
%  (a) Ellenőrzés: négyzet alakú membrán sajátrezgése, pontos megoldással.
%      u = sin(2 pi x) sin(pi y) cos(w t),  w = c pi sqrt(5), Dirichlet-perem.
%  (b) "Hullámkád": síkhullám kettős résen, Mur-féle elnyelő peremmel;
%      az interferenciakép összevetése a Fraunhofer-képlettel.
clear;
%% (a) konvergencia
c = 1;  w = c*pi*sqrt(5);  T = 1;  ns = [20 40 80 160];  hib = zeros(size(ns));
for k = 1:numel(ns)
    n = ns(k);  h = 1/n;  [X, Y] = meshgrid(0:h:1);
    q = struct('Nx', n+1, 'Ny', n+1, 'h', h, 'c', c, 'r', 0.5, 'T', T, ...
               'u0', sin(2*pi*X).*sin(pi*Y), 'tsave', T);
    Uk = hullam2d(q);
    hib(k) = max(max(abs(Uk - sin(2*pi*X).*sin(pi*Y)*cos(w*T))));
end
fprintf('membrán: n = '); fprintf('%6d ', ns); fprintf('\n   hiba  = '); fprintf('%6.1e ', hib);
fprintf('\n   rend  =        '); fprintf('%6.2f ', log2(hib(1:end-1)./hib(2:end))); fprintf('\n');

%% (b) kettős rés
lam = 1;  c = 1;  f0 = c/lam;  h = lam/15;
Lx = 30;  Ly = 40;  x = 0:h:Lx;  y = -Ly/2:h:Ly/2;
Nx = numel(x);  Ny = numel(y);  [X, Y] = meshgrid(x, y);
xw = 6;  d = 4*lam;  wr = 1*lam;              % fal helye, rések távolsága és szélessége
fal = abs(X - xw) < h/2 & ~(abs(Y - d/2) < wr/2 | abs(Y + d/2) < wr/2);
% síkhullám-forrás: függőleges vonal x = 2-nél, lágyan felfutó szinuszjel
ramp = @(t) min(t/3, 1).^2;
F.maszk = abs(X - 2) < h/2;  F.s = @(t) 40*ramp(t)*sin(2*pi*f0*t);
xs = xw + 20;  ixs = round(xs/h) + 1;            % ernyő 20 hullámhossznyira
q = struct('Nx', Nx, 'Ny', Ny, 'h', h, 'c', c, 'r', 0.5, 'T', 52, 'bc', 'mur', ...
           'fal', fal, 'forras', F, 'tsave', [14 24 52], 'atlag', [48 52]);
tic; [U, t, info] = hullam2d(q); tf = toc;
fprintf('kettős rés: %d x %d rács, %d lépés, %.1f s (%.1f Mpont-lépés/s)\n', ...
        Ny, Nx, info.nt, tf, Nx*Ny*info.nt/tf/1e6);
Ie = info.I(:, ixs);  Ie = Ie/max(Ie);
th = atan(y'/(xs - xw));
s  = sin(th);
sincf = @(z) (sin(pi*z) + (z == 0))./(pi*z + (z == 0));
Ifr = cos(pi*d*s/lam).^2 .* sincf(wr*s/lam).^2;
% maximumhelyek összevetése (a középső 5 csúcs)
[~, im] = max(Ie);  fprintf('a középső maximum helye: y = %.2f\n', y(im));
% első melléksáv: sin(th) = lam/d
fprintf('első melléksáv: Fraunhofer sin(th) = %.3f;  ', lam/d);
j = find(s > 0.15 & s < 0.35);  [m1, k] = max(Ie(j));
fprintf('szimuláció %.3f\n', s(j(k)));
j2 = find(Ifr > 0 & s > 0.15 & s < 0.35);  m2 = max(Ifr(j2));
fprintf('első melléksáv relatív intenzitása: szimuláció %.3f, Fraunhofer %.3f\n', m1, m2);
U = single(U);
save('-v7', 'pelda2_eredmenyek.mat', 'ns', 'hib', 'U', 't', 'x', 'y', 'fal', 'xw', 'xs', ...
     'Ie', 'Ifr', 'th', 'd', 'wr', 'lam');

