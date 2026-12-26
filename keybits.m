% Which of the 256 key bits of Linked-256 change the cipher-image at all?
% The functions are those of paperControls.m, copied.
function keybits()
    addpath(fullfile(fileparts(mfilename('fullpath')), 'HybridImageCipher', 'core'));
    I = uint8(mod((1:64).' * (1:64), 251)); n = numel(I);
    lost = zeros(3, 256);
    for t = 1:3
        key = sha256(uint8(sprintf('keybits %d', t)).');
        C = enc(I, key, n);
        for b = 0:255
            k = key; j = floor(b / 8) + 1; k(j) = bitxor(k(j), uint8(2 ^ mod(b, 8)));
            lost(t, b + 1) = isequal(enc(I, k, n), C);
        end
        fprintf('key %d: %d of 256 bits without effect\n', t, sum(lost(t, :)));
    end
    for v = 1:4
        w = lost(:, (v - 1) * 64 + (1:64));
        fprintf('value %d: bits without effect per key %s\n', v, mat2str(sum(w, 2).'));
    end
end
function C = enc(I, key, n)
    h = 17;
    w = double(typecast(uint8(key(:)), 'uint32'));
    u = (w(1:2:8) + w(2:2:8) / 4294967296) / 4294967296;
    [~, p] = sort(logistic(0.1 + 0.8 * mod(u(1) + h / 256, 1), 3.99 + 0.0099 * u(2), n));
    kk = mod(floor(logistic(0.1 + 0.8 * mod(u(3) + h / 256, 1), 3.99 + 0.0099 * u(4), n) * 1e14), 256);
    x = double(I(:)); c = mod(cumsum(x(p) + kk), 256);
    C = flipud(mod(cumsum(flipud(c + flipud(kk))), 256));
end
function o = logistic(x, mu, n)
    for i = 1:1000, x = mu * x * (1 - x); end
    o = zeros(n, 1);
    for i = 1:n, x = mu * x * (1 - x); o(i) = x; end
end
