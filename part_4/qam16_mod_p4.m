function tx = qam16_mod_p4(bits, scale)
    sym = reshape(bits, 4, []);
    levels = [-3 -1 3 1];
    I = levels(2*sym(1,:) + sym(2,:) + 1);
    Q = levels(2*sym(3,:) + sym(4,:) + 1);
    tx = scale * (I + 1j*Q);
end