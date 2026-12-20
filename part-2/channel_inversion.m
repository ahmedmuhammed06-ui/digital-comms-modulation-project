function y_eq = channel_inversion(rx, h)
% Receiver knows h: divide it out. y/h = x + n/h
    y_eq = rx ./ h;
end
