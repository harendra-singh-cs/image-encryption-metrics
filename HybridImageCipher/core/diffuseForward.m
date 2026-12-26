function X = diffuseForward(X, Z)
%DIFFUSEFORWARD  Chained, S-box based diffusion of a uint8 matrix.
%   X = DIFFUSEFORWARD(X, Z) with X of size M-by-W and Z of size M-by-W-by-nPass. The
%   cipher uses nPass = 4, that is two rounds; other values serve the ablation study.
%   Each round is one pass down the rows followed by one pass across the columns:
%       Y(1,:) = S[ (X(1,:) + Z(1,:) mod 256) XOR X(M,:) ]
%       Y(r,:) = S[ (X(r,:) + Z(r,:) mod 256) XOR Y(r-1,:) ],   r = 2..M
%   After two rounds every output byte depends on every input byte.

    S = aesSbox();
    for pass = 1:size(Z, 3)
        Zp = Z(:, :, pass);
        if mod(pass, 2) == 0            % even passes run across the columns
            X = X.';
            Zp = Zp.';
        end
        V = uint8(mod(double(X) + double(Zp), 256)).';   % one row of X per column of V
        prev = X(end, :).';
        for r = 1:size(V, 2)
            prev = S(double(bitxor(V(:, r), prev)) + 1);
            V(:, r) = prev;
        end
        X = V.';
        if mod(pass, 2) == 0
            X = X.';
        end
    end
end
