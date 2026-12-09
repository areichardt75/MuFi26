%% Numerikus diszperzió és stabilitás (von Neumann-analízis)
%
%   u_j^n = G^n exp(i k x_j) behelyettesítve a leapfrog sémába:
%     1D, 2. rend:  sin(w dt/2) = r sin(kh/2)
%     1D, térben 4. rend:  sin(w dt/2) = (r/2) sqrt(5/2 - 8/3 cos(kh) + 1/6 cos(2kh))
%     2D, 2. rend:  sin^2(w dt/2) = r^2 [sin^2(kx h/2) + sin^2(ky h/2)]
%   A numerikus fázissebesség c_num = w/k; a pontos c-hez viszonyítjuk.
%   "Pont per hullámhossz": PPW = 2 pi /(k h).
clear;
kh  = linspace(1e-3, pi, 400);
ppw = 2*pi./kh;
R1  = [0.5 0.8 0.9 1.0];
cn1 = zeros(numel(R1), numel(kh));
for i = 1:numel(R1)
    r = R1(i);  cn1(i,:) = 2*asin(r*sin(kh/2)) ./ (r*kh);
end
% 4. rendű térbeli sablon (-1/12, 4/3, -5/2, 4/3, -1/12), r = 0.5
S4  = sqrt(5/2 - 8/3*cos(kh) + 1/6*cos(2*kh));       % |k_eff h|
r = 0.5;  cn4 = 2*asin(r*S4/2) ./ (r*kh);
r = 0.2;  cn4b = 2*asin(r*S4/2) ./ (r*kh);     % kisebb r: kisebb időbeli hiba
% 2D, r = 0.5 és r = 1/sqrt(2), két irányban (tengely, átló)
R2 = [0.5 1/sqrt(2)];  th = [0 pi/4];
cn2 = zeros(2, 2, numel(kh));
for i = 1:2
    for j = 1:2
        s2 = sin(kh*cos(th(j))/2).^2 + sin(kh*sin(th(j))/2).^2;
        cn2(i,j,:) = 2*asin(R2(i)*sqrt(s2)) ./ (R2(i)*kh);
    end
end
% stabilitás: r > 1 esetén |G| > 1 a kh = pi módusra
%   G^2 - (2 - 4 r^2) G + 1 = 0
rr = linspace(0.5, 1.2, 141);  Gmax = zeros(size(rr));
for i = 1:numel(rr)
    b = 2 - 4*rr(i)^2;  Gmax(i) = max(abs(roots([1 -b 1])));
end
fprintf('|G|max: r = 1.01 -> %.4f, r = 1.05 -> %.4f, r = 1.1 -> %.4f\n', ...
        interp1(rr, Gmax, 1.01), interp1(rr, Gmax, 1.05), interp1(rr, Gmax, 1.1));
% hány pont kell hullámhosszanként 0,1%-os fázissebesség-hibához?
cel = 1e-3;
% (a legkisebb PPW, amelynél nagyobb felbontásokra a hiba végig cel alatt marad)
f = @(c) ppw(find(abs(c - 1) > cel, 1, 'first') - 1);
fprintf('PPW a %.1f%%-os fázissebesség-hibához:\n', 100*cel);
for i = 1:numel(R1)
    v = f(cn1(i,:));
    if isempty(v), fprintf('   1D, 2. rend, r = %.1f: tetszőleges (a séma pontos)\n', R1(i));
    else, fprintf('   1D, 2. rend, r = %.1f: %5.1f\n', R1(i), v); end
end
fprintf('   1D, 4. rend térben, r = 0.5: %5.1f\n', f(cn4));
fprintf('   1D, 4. rend térben, r = 0.2: %5.1f\n', f(cn4b));
fprintf('   2D, 2. rend, r = 0.5, tengely: %5.1f, átló: %5.1f\n', f(squeeze(cn2(1,1,:))'), f(squeeze(cn2(1,2,:))'));
save('-v7', 'diszperzio_eredmenyek.mat', 'kh', 'ppw', 'R1', 'cn1', 'cn4', 'cn4b', 'R2', 'cn2', 'rr', 'Gmax');
