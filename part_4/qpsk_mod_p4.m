function tx = qpsk_mod_p4(bits, scale)
    sym = reshape(bits, 2, []);
    tx = scale * ((2*sym(1,:) - 1) + 1j*(2*sym(2,:) - 1));
end