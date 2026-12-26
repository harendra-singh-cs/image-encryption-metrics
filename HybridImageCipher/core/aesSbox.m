function [S, Sinv] = aesSbox()
%AESSBOX  The AES S-box and its inverse as 256-element uint8 lookup tables.
%   S(v+1) substitutes the byte v. The tables are generated from the definition in
%   FIPS 197: multiplicative inverse in GF(2^8) followed by the affine map.

    persistent F G
    if isempty(F)
        % Exponential and logarithm tables of GF(2^8) for the generator 0x03.
        ex = zeros(1, 255);
        v = 1;
        for i = 1:255
            ex(i) = v;
            t = 2 * v;
            if t > 255, t = bitxor(t - 256, 27); end
            v = bitxor(t, v);
        end
        lg = zeros(1, 256);
        lg(ex + 1) = 0:254;
        F = zeros(256, 1);
        for v = 0:255
            if v == 0
                q = 0;
            else
                q = ex(mod(255 - lg(v + 1), 255) + 1);
            end
            r = q;
            for k = 1:4
                q = mod(2 * q, 256) + floor(q / 128);      % rotate left by one bit
                r = bitxor(r, q);
            end
            F(v + 1) = bitxor(r, 99);
        end
        F = uint8(F);
        G = zeros(256, 1, 'uint8');
        G(double(F) + 1) = uint8(0:255);
    end
    S = F;
    Sinv = G;
end
