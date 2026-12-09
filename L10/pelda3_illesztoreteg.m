%% 3. példa: ultrahang-átalakító negyedhullámú illesztőréteggel
%
%   Egy piezokerámia (PZT) a vízbe sugároz. A nagy impedancia-ugrás miatt
%   (Z_PZT ~ 30 MRayl, Z_víz ~ 1,5 MRayl) az energia nagy része visszaverődik.
%   A gyakorlatban egy Z_r = sqrt(Z1 Z3) impedanciájú, lambda/4 vastag
%   illesztőréteget tesznek közéjük (ugyanaz az elv, mint az optikai
%   tükröződésgátló bevonatnál).
%   Az energia-átviteli tényező a frekvencia függvényében (normális beesés):
%     T(f) = 4 Z1 Z3 / [ (Z1+Z3)^2 cos^2(k d) + (Z2 + Z1 Z3/Z2)^2 sin^2(k d) ]
clear;
f0 = 2e6;                                  % középfrekvencia [Hz]
Z1 = 7500*4000;  c1 = 4000;  rho1 = Z1/c1;  % PZT
c3 = 1480;  rho3 = 1000;  Z3 = rho3*c3;     % víz
Z2 = sqrt(Z1*Z3);  c2 = 2500;  rho2 = Z2/c2;  % illesztőréteg
d  = c2/(4*f0);                             % negyedhullám-vastagság
h  = 12.5e-6;  nd = round(d/h);
fprintf('Z1 = %.1f, Z2 = %.2f, Z3 = %.2f MRayl; d = %.4f mm = %d cella\n', ...
        Z1/1e6, Z2/1e6, Z3/1e6, d*1e3, nd);
n1 = round(8e-3/h);  n3 = round(14e-3/h);
eset = {'nincs réteg', 'illesztőréteg'};
% gauss-burkolós impulzus a PZT-ben, jobbra halad
x0 = 2.5e-3;  sig = 0.35e-6*c1;  xr1 = 5e-3;   % impulzus és 1. vevő               % kb. 0,35 us szélesség
g  = @(x) exp(-((x - x0)/sig).^2) .* cos(2*pi*f0*(x - x0)/c1);
T  = 13e-6;
for e = 1:2
    if e == 1, rho = [rho1*ones(n1,1); rho3*ones(n3+nd,1)]; c = [c1*ones(n1,1); c3*ones(n3+nd,1)];
    else,      rho = [rho1*ones(n1,1); rho2*ones(nd,1); rho3*ones(n3,1)];
               c   = [c1*ones(n1,1); c2*ones(nd,1); c3*ones(n3,1)]; end
    N = numel(rho);  xc = ((1:N)' - 0.5)*h;  xf = (1:N-1)'*h;
    q.h = h;  q.rho = rho;  q.c = c;  q.r = 0.9;  q.T = T;
    dt0 = q.r*h/max(c);
    q.p0 = g(xc);  q.v0 = g(xf + c1*dt0/2)/Z1;     % jobbra haladó hullám (t = -dt/2)
    q.v0(xf > n1*h) = 0;  q.p0(xc > n1*h) = 0;
    iv1 = round(xr1/h);  iv3 = n1 + nd + round(4e-3/h);
    q.vevo = [iv1 iv3];  q.tsave = linspace(0, T, 261);
    [P, info] = akusztika1d(q);
    tv = info.tv;  pi_ = info.rec(1,:);  pt = info.rec(2,:);
    % beeső jel az 1. vevőnél: csak a visszavert hullám érkezése előtt
    tr = (2*(n1*h) - xr1 - x0)/c1;               % visszavert jel érkezése
    tb = (xr1 - x0)/c1;                          % beeső jel érkezése
    bej = pi_ .* (tv < (tb + tr)/2);
    nf = 2^16;  df = 1/(nf*info.dt);  fr = (0:nf/2)*df;
    % átmenő jel: csak az első áthaladás (a PZT bal faláról visszavert, majd
    % ismét átjutó második impulzus előtt)
    ta = (n1*h - x0)/c1 + (iv3 - n1)*h/c3;                % első átmenő impulzus érkezése
    tm = ta + n1*h/c1;                             % félúton a második érkezése előtt
    atm = pt .* (tv < tm);
    Pi = abs(fft(bej, nf));  Pt = abs(fft(atm, nf));
    Pi = Pi(1:nf/2+1);  Pt = Pt(1:nf/2+1);
    Tnum = (Pt.^2/Z3) ./ (Pi.^2/Z1);
    sav = fr > 0.8e6 & fr < 3.2e6;
    eredm(e) = struct('fr', fr(sav), 'Tnum', Tnum(sav), 'P', P, 'tsave', q.tsave, ...
                      'x', xc, 'tv', tv, 'pi', pi_, 'pt', pt); %#ok<SAGROW>
    [~, i0] = min(abs(fr - f0));
    fprintf('%-14s: energiaátvitel f0-n: szimuláció %.3f, ', eset{e}, Tnum(i0));
    if e == 1, Ta = 4*Z1*Z3/(Z1+Z3)^2; else, Ta = 1; end
    fprintf('elmélet %.3f\n', Ta);
end
% elméleti görbék
fa = linspace(0.8e6, 3.2e6, 400);  kd = 2*pi*fa/c2*d;
Tret = 4*Z1*Z3 ./ ((Z1+Z3)^2*cos(kd).^2 + (Z2 + Z1*Z3/Z2)^2*sin(kd).^2);
Tnr  = 4*Z1*Z3/(Z1+Z3)^2*ones(size(fa));
hiba = max(abs(interp1(fa, Tret, eredm(2).fr) - eredm(2).Tnum));
fprintf('az átviteli görbe max. eltérése 0,8-3,2 MHz között: %.3f\n', hiba);
save('-v7', 'pelda3_eredmenyek.mat', 'eredm', 'fa', 'Tret', 'Tnr', 'n1', 'nd', 'h', 'f0', 'Z1', 'Z2', 'Z3');
