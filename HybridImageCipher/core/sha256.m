function digest = sha256(msg)
%SHA256  SHA-256 (FIPS 180-4) of one message, or of many equal-length messages at once.
%   digest = SHA256(msg)
%     msg     uint8. A vector is one message; an n-by-m matrix is m messages of
%             n bytes each (one per column), hashed in parallel by vectorisation.
%     digest  32-by-m uint8.
%
%   No toolbox, Java or MEX dependency. Additions modulo 2^32 are carried out in
%   double precision (exact below 2^53) because MATLAB integer addition saturates.

    persistent K
    if isempty(K)
        K = hex2dec(reshape([ ...
            '428a2f9871374491b5c0fbcfe9b5dba53956c25b59f111f1923f82a4ab1c5ed5' ...
            'd807aa9812835b01243185be550c7dc372be5d7480deb1fe9bdc06a7c19bf174' ...
            'e49b69c1efbe47860fc19dc6240ca1cc2de92c6f4a7484aa5cb0a9dc76f988da' ...
            '983e5152a831c66db00327c8bf597fc7c6e00bf3d5a7914706ca635114292967' ...
            '27b70a852e1b21384d2c6dfc53380d13650a7354766a0abb81c2c92e92722c85' ...
            'a2bfe8a1a81a664bc24b8b70c76c51a3d192e819d6990624f40e3585106aa070' ...
            '19a4c1161e376c082748774c34b0bcb5391c0cb34ed8aa4a5b9cca4f682e6ff3' ...
            '748f82ee78a5636f84c878148cc7020890befffaa4506cebbef9a3f7c67178f2'], 8, 64).');
    end

    assert(isa(msg, 'uint8'), 'sha256:type', 'The message must be uint8.');
    if isempty(msg)
        msg = zeros(0, 1, 'uint8');
    elseif isvector(msg)
        msg = msg(:);
    end
    [n, m] = size(msg);

    % Padding: 0x80, zeros, 64-bit big-endian bit length.
    nZero = mod(55 - n, 64);
    bitLen = 8 * n;
    lenBytes = uint8(mod(floor(bitLen ./ 256 .^ (7:-1:0)), 256)).';
    pad = [uint8(128); zeros(nZero, 1, 'uint8'); lenBytes];
    msg = [msg; repmat(pad, 1, m)];
    nBlocks = size(msg, 1) / 64;

    % Big-endian 32-bit words: 16 x nBlocks x m.
    W0 = reshape(swapbytes(typecast(msg(:), 'uint32')), 16, nBlocks, m);

    H = hex2dec(['6a09e667'; 'bb67ae85'; '3c6ef372'; 'a54ff53a'; ...
                 '510e527f'; '9b05688c'; '1f83d9ab'; '5be0cd19']);
    H = repmat(H, 1, m);                       % double, 8 x m
    M32 = 4294967296;
    W = zeros(64, m, 'uint32');

    for t = 1:nBlocks
        W(1:16, :) = reshape(W0(:, t, :), 16, m);
        for i = 17:64
            w15 = W(i-15, :);
            w2 = W(i-2, :);
            s0 = bitxor(bitxor(rotr(w15, 7), rotr(w15, 18)), bitshift(w15, -3));
            s1 = bitxor(bitxor(rotr(w2, 17), rotr(w2, 19)), bitshift(w2, -10));
            W(i, :) = uint32(mod(double(W(i-16, :)) + double(s0) + ...
                                 double(W(i-7, :)) + double(s1), M32));
        end
        a = uint32(H(1, :)); b = uint32(H(2, :)); c = uint32(H(3, :)); d = H(4, :);
        e = uint32(H(5, :)); f = uint32(H(6, :)); g = uint32(H(7, :)); h = H(8, :);
        for i = 1:64
            S1 = bitxor(bitxor(rotr(e, 6), rotr(e, 11)), rotr(e, 25));
            ch = bitxor(g, bitand(e, bitxor(f, g)));
            T1 = h + double(S1) + double(ch) + K(i) + double(W(i, :));
            S0 = bitxor(bitxor(rotr(a, 2), rotr(a, 13)), rotr(a, 22));
            mj = bitxor(bitand(a, bitxor(b, c)), bitand(b, c));
            T2 = double(S0) + double(mj);
            h = double(g); g = f; f = e;
            e = uint32(mod(d + T1, M32));
            d = double(c); c = b; b = a;
            a = uint32(mod(T1 + T2, M32));
        end
        H = mod(H + [double(a); double(b); double(c); d; ...
                     double(e); double(f); double(g); h], M32);
    end

    words = swapbytes(uint32(H));
    digest = reshape(typecast(words(:), 'uint8'), 32, m);
end

function y = rotr(x, n)
%ROTR  Rotate uint32 words right by n bits.
    y = bitor(bitshift(x, -n), bitshift(x, 32 - n));
end
