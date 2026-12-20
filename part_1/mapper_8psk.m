function tx = mapper_8psk(bits, amplitude, gray)
    idx = zeros(1, 8);
    idx(gray + 1) = 0:7;
    sym = reshape(bits, 3, []);
    dec = 4*sym(1,:) + 2*sym(2,:) + sym(3,:);
    tx = amplitude * exp(1j * 2*pi * idx(dec + 1) / 8);
end