function ks = chacha20Keystream(key, nBytes, nonce, counter)
%CHACHA20KEYSTREAM  ChaCha20 keystream (RFC 8439), vectorised over blocks.
%   ks = CHACHA20KEYSTREAM(key, nBytes) returns nBytes keystream bytes for the
%   32-byte key, the all-zero 96-bit nonce and initial block counter 0. In this
%   scheme every ChaCha20 key is derived for one image only, so a fixed nonce is safe.
%   ks = CHACHA20KEYSTREAM(key, nBytes, nonce, counter) sets both explicitly.

    if nargin < 3 || isempty(nonce), nonce = zeros(12, 1, 'uint8'); end
    if nargin < 4 || isempty(counter), counter = 0; end
    key = uint8(key(:));
    nonce = uint8(nonce(:));
    assert(numel(key) == 32, 'chacha20:key', 'The key must have 32 bytes.');
    assert(numel(nonce) == 12, 'chacha20:nonce', 'The nonce must have 12 bytes.');

    nBlocks = ceil(nBytes / 64);
    assert(counter + nBlocks <= 4294967296, 'chacha20:length', 'Keystream too long.');

    S0 = zeros(16, nBlocks, 'uint32');
    S0(1:4, :) = repmat(uint32([1634760805; 857760878; 2036477234; 1797285236]), 1, nBlocks);
    S0(5:12, :) = repmat(typecast(key, 'uint32'), 1, nBlocks);
    S0(13, :) = uint32(counter + (0:nBlocks-1));
    S0(14:16, :) = repmat(typecast(nonce, 'uint32'), 1, nBlocks);

    a = S0(1:4, :); b = S0(5:8, :); c = S0(9:12, :); d = S0(13:16, :);
    for r = 1:10
        [a, b, c, d] = quarterRounds(a, b, c, d);                      % column round
        b = b([2 3 4 1], :); c = c([3 4 1 2], :); d = d([4 1 2 3], :);
        [a, b, c, d] = quarterRounds(a, b, c, d);                      % diagonal round
        b = b([4 1 2 3], :); c = c([3 4 1 2], :); d = d([2 3 4 1], :);
    end
    ks = add32([a; b; c; d], S0);
    ks = typecast(ks(:), 'uint8');
    ks = ks(1:nBytes);
end

function [a, b, c, d] = quarterRounds(a, b, c, d)
    a = add32(a, b); d = rotl(bitxor(d, a), 16);
    c = add32(c, d); b = rotl(bitxor(b, c), 12);
    a = add32(a, b); d = rotl(bitxor(d, a), 8);
    c = add32(c, d); b = rotl(bitxor(b, c), 7);
end

function z = add32(x, y)
%ADD32  Addition modulo 2^32 (uint32 '+' would saturate).
    z = uint32(mod(double(x) + double(y), 4294967296));
end

function y = rotl(x, n)
    y = bitor(bitshift(x, n), bitshift(x, n - 32));
end
