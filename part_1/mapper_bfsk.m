function tx = mapper_bfsk(bits, Eb)
    tx = sqrt(Eb) * (double(bits == 0) + 1j * double(bits == 1));
end