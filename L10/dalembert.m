function u = dalembert(g, x, t, c, L)
%DALEMBERT  Pontos megoldás rögzített végű húrra (u = 0 az x = 0 és x = L
%   helyen), nulla kezdősebességgel:  u = [G(x-ct) + G(x+ct)]/2,
%   ahol G a g kezdeti alak páratlan, 2L szerint periodikus kiterjesztése.
    G = @(s) paratlan(g, s, L);
    u = 0.5*(G(x - c*t) + G(x + c*t));
end

function v = paratlan(g, s, L)
    s = mod(s, 2*L);                  % [0, 2L)
    v = zeros(size(s));
    a = s <= L;  v(a) = g(s(a));
    b = ~a;      v(b) = -g(2*L - s(b));
end
