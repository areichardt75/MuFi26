function w = hann_(n)
%HANN_  Hann-ablak (sorvektor); a Signal Processing Toolbox nélkül is fut.
    w = 0.5 - 0.5*cos(2*pi*(0:n-1)/(n-1));
end
