function r = textbookCipherAttack(P)
%TEXTBOOKCIPHERATTACK  Why good-looking metrics do not establish security.
%   r = TEXTBOOKCIPHERATTACK(P) encrypts P (512 x 512, uint8) with a textbook logistic-
%   map permutation-diffusion cipher under a fixed secret key, records the usual
%   metrics, and then recovers P exactly from four chosen images, without the key.
%   The toy cipher is defined in this file only; it is not part of the proposed scheme.

    secret = toySecret(numel(P));
    oracle = @(I) toyEncrypt(I, secret);       % what a chosen-plaintext attacker can query

    C = oracle(P);
    r.metrics = imageMetrics(C);

    % C(I) - C(0) mod 256 is a key-free running sum of the permuted image, so it can be
    % undone. Three images holding the base-256 digits of the pixel index reveal the
    % permutation.
    n = numel(P);
    C0 = double(oracle(zeros(size(P), 'uint8')));
    index = zeros(n, 1);
    for digit = 0:2
        D = reshape(uint8(mod(floor((0:n-1).' / 256^digit), 256)), size(P));
        index = index + undoSums(oracle(D), C0) * 256^digit;
    end
    R = zeros(size(P), 'uint8');
    R(index + 1) = uint8(undoSums(C, C0));
    r.chosenImages = 4;
    r.recovered = isequal(R, P);
end

function p = undoSums(C, C0)
    d = mod(double(C(:)) - C0(:), 256);
    c = mod(d - [d(2:end); 0], 256);
    p = mod(c - [0; c(1:end-1)], 256);
end

function s = toySecret(n)
    [~, s.perm] = sort(logistic(0.3456789, 3.99999, n));
    s.k = mod(floor(logistic(0.7654321, 3.99998, n) * 1e14), 256);
end

function C = toyEncrypt(I, s)
    x = double(I(:));
    c = mod(cumsum(x(s.perm) + s.k), 256);                    % c(i) = p(i)+k(i)+c(i-1)
    d = flipud(mod(cumsum(flipud(c + flipud(s.k))), 256));    % second, backward pass
    C = reshape(uint8(d), size(I));
end

function o = logistic(x, mu, n)
    for i = 1:1000
        x = mu * x * (1 - x);
    end
    o = zeros(n, 1);
    for i = 1:n
        x = mu * x * (1 - x);
        o(i) = x;
    end
end
