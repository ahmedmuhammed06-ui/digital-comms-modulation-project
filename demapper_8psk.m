function bits = demapper_8psk(rx, gray)
    k = mod(round(angle(rx) / (pi/4)), 8);
    g = gray(k + 1);
    bits = [bitget(g, 3); bitget(g, 2); bitget(g, 1)];
    bits = bits(:).';
end