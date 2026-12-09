%% 1. példa: pengetett gitárhúr (rögzített végek)
%
%   A2-húr: L = 0.65 m, alapfrekvencia f1 = 110 Hz  =>  c = 2 L f1 = 143 m/s.
%   A húrt a lábtól L/5 távolságban 3 mm-re kitérítjük és elengedjük
%   (háromszög alakú kezdeti kitérés, v0 = 0).
clear;
L = 0.65;  f1 = 110;  c = 2*L*f1;  a = 3e-3;  xp = L/5;
g = @(x) a*min(x/xp, (L - x)/(L - xp)) .* (x >= 0 & x <= L);
T1 = 1/f1;                                   % egy rezgési periódus
tk = T1*[0 1/8 1/4 3/8 1/2];
% (a) a "varázs" r = 1 és a kisebb Courant-számok összevetése
Nx = 100;  R = [1 0.8 0.5];
p = struct('L', L, 'Nx', Nx, 'c', c, 'u0', g, 'T', T1, 'tsave', tk);
UU = cell(1, numel(R));
for k = 1:numel(R)
    p.r = R(k);  [UU{k}, x] = hullam1d(p);
    hiba = max(max(abs(UU{k} - dalembert(g, x, tk, c, L))));
    fprintf('r = %.1f: max. eltérés a pontos megoldástól egy periódus alatt: %.2e m (%.1f%%)\n', ...
            R(k), hiba, 100*hiba/a);
end
% (b) energiamegmaradás (hosszú futás, r = 0.8): 100 periódus
p.r = 0.8; p.T = 100*T1; p.tsave = [0 p.T];
[~, ~, ~, info] = hullam1d(p);
fprintf('100 periódus, r = 0.8: az energia relatív változása %.1e\n', ...
        max(abs(info.E - info.E(1)))/info.E(1));
% (c) konvergencia sima kezdőfeltétellel (Gauss-csomag), r = 0.5, t = 0.7 T1
gs = @(x) a*exp(-((x - 0.3*L)/(0.05*L)).^2);
Ns = [50 100 200 400 800];  hib = zeros(size(Ns));  hibN = hib;
for k = 1:numel(Ns)
    q = struct('L', L, 'Nx', Ns(k), 'c', c, 'u0', gs, 'T', 0.7*T1, 'r', 0.5, 'tsave', 0.7*T1);
    [Uk, xk] = hullam1d(q);
    hib(k) = max(abs(Uk - dalembert(gs, xk, 0.7*T1, c, L)));
    q.naiv = true;  Uk = hullam1d(q);  hibN(k) = max(abs(Uk - dalembert(gs, xk, 0.7*T1, c, L)));
end
rend  = log2(hib(1:end-1)./hib(2:end));
rendN = log2(hibN(1:end-1)./hibN(2:end));
fprintf('Nx:            '); fprintf('%9d ', Ns); fprintf('\n');
fprintf('hiba (Taylor): '); fprintf('%9.2e ', hib); fprintf('\n');
fprintf('  rend:        '); fprintf('%9.2f ', rend); fprintf('\n');
fprintf('hiba (naiv):   '); fprintf('%9.2e ', hibN); fprintf('\n');
fprintf('  rend:        '); fprintf('%9.2f ', rendN); fprintf('\n');
% egy hang: a húr egy pontjának kitérése (r = 0.8, 2 periódus) a "hangszedőnél"
q = struct('L', L, 'Nx', 200, 'c', c, 'u0', g, 'r', 0.8, 'T', 2*T1, 'tsave', linspace(0, 2*T1, 401));
[Uh, xh, th] = hullam1d(q);  [~, ih] = min(abs(xh - 0.9*L));
hang = Uh(ih, :);
save('-v7', 'pelda1_eredmenyek.mat', 'UU', 'x', 'tk', 'R', 'L', 'a', 'c', 'T1', ...
     'Ns', 'hib', 'hibN', 'th', 'hang', 'xp');
