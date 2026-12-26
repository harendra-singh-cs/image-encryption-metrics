function s = chaoticLattice(key, nBytes)
%CHAOTICLATTICE  Keystream of the counter-driven integer skew-tent lattice.
%   s = CHAOTICLATTICE(key, nBytes) returns nBytes uint8 values.
%
%   Lattice of L = 512 sites. Site i has a 32-bit state x(i), a Weyl counter c(i)
%   with odd increment w(i), and a skew-tent breakpoint p(i) = P(i)/2^20 in [1/4, 3/4).
%   One iteration n:
%       c <- c + w                       (mod 2^32)
%       y <- f_P(f_P(x + c mod 2^32))    two applications of the skew tent map
%       a <- y(1:H) + y(H+1:L)           (mod 2^32), H = L/2
%       d <- y(H+1:L) + shift(a, 2^(n mod 8))   (mod 2^32)
%       x <- [a; d]
%       output (x(i) mod 2^16) XOR floor(x(i + L/4) / 2^16), 16 bits per site
%
%   Every quantity is a non-negative integer below 2^53 held in double precision,
%   and the only operations are +, -, *, / followed by floor, and mod 2^32. The
%   result is therefore bit-identical on every IEEE 754 platform; no exp, sin or
%   other library function whose last bit may differ is used.

    L = 512; H = L / 2;
    BURN_IN = 64;
    M32 = 4294967296;               % 2^32
    T20 = 1048576;                  % 2^20

    seed = double(reshape(typecast(chacha20Keystream(key, 16 * L), 'uint32'), L, 4));
    x = seed(:, 1);
    c = seed(:, 2);
    w = 2 * floor(seed(:, 3) / 2) + 1;
    P = 262144 + mod(seed(:, 4), 524288);
    Q = T20 - P;
    breakpoint = 4096 * P;          % P * 2^12, the breakpoint on the 32-bit scale

    nIter = ceil(nBytes / (2 * L));
    out = zeros(L, nIter, 'uint16');
    quarter = [L/4+1:L, 1:L/4];

    for n = 0:(BURN_IN + nIter - 1)
        c = mod(c + w, M32);
        y = mod(x + c, M32);
        for r = 1:2
            up = y >= breakpoint;
            y(up) = M32 - 1 - y(up);
            den = P;
            den(up) = Q(up);
            y = floor(y * T20 ./ den);
        end
        shift = 2 ^ mod(n, 8);
        a = mod(y(1:H) + y(H+1:L), M32);
        d = mod(y(H+1:L) + a([shift+1:H, 1:shift]), M32);
        x = [a; d];
        if n >= BURN_IN
            out(:, n - BURN_IN + 1) = bitxor(uint16(mod(x, 65536)), ...
                                             uint16(floor(x(quarter) / 65536)));
        end
    end

    s = typecast(out(:), 'uint8');
    s = s(1:nBytes);
end
