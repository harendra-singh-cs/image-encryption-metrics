function X = diffuseInverse(X, Z)
%DIFFUSEINVERSE  Inverse of diffuseForward.
%   Every row except the first depends only on two received rows, so each pass is
%   inverted without a loop, and with nPass = 4 one corrupted byte damages nine bytes
%   (up to 16 if it lies in the last two rows or columns).

    [~, Sinv] = aesSbox();
    for pass = size(Z, 3):-1:1
        Zp = Z(:, :, pass);
        if mod(pass, 2) == 0
            X = X.';
            Zp = Zp.';
        end
        U = reshape(Sinv(double(X) + 1), size(X));
        Y = zeros(size(X), 'uint8');
        Y(2:end, :) = unmask(bitxor(U(2:end, :), X(1:end-1, :)), Zp(2:end, :));
        Y(1, :) = unmask(bitxor(U(1, :), Y(end, :)), Zp(1, :));
        X = Y;
        if mod(pass, 2) == 0
            X = X.';
        end
    end
end

function p = unmask(v, z)
    p = uint8(mod(double(v) - double(z), 256));
end
