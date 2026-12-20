% With no noise, every demapper must return the original bits
bits = bit_generator();
assert(isequal(bpsk_demapper(bpsk_mapper(bits)), bits));
assert(isequal(qpsk_demapper(qpsk_mapper(bits)), bits));
assert(isequal(qpsk_demapper_nongray(qpsk_mapper_nongray(bits)), bits));
pairs = [0 0 0 1 1 0 1 1];               % 00 01 10 11
disp(qpsk_mapper(pairs));
disp(qpsk_mapper_nongray(pairs));
disp('All mapper tests passed');
