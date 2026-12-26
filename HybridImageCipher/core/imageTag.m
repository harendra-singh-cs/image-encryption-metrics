function tag = imageTag(P, nonce, macKey)
%IMAGETAG  256-bit tag of an image; it serves as authentication tag and synthetic IV.
%   tag = HMAC-SHA-256(macKey, 0x01 | label | M | N | C | nonce | leaf_1 | ... | leaf_n)
%   leaf_j = SHA-256(0x00 | j-th 4096-byte chunk of the image, column-major order)
%   The leaves are hashed in parallel. The leading bytes 0x00 and 0x01 separate leaf
%   inputs from the final input, and M, N, C fix the number and lengths of the chunks.

    LEAF = 4096;
    msg = P(:);
    nFull = floor(numel(msg) / LEAF);
    chunks = reshape(msg(1:nFull * LEAF), LEAF, nFull);
    leaves = zeros(32, 0, 'uint8');
    if nFull > 0
        leaves = sha256([zeros(1, nFull, 'uint8'); chunks]);
    end
    rest = msg(nFull * LEAF + 1:end);
    if ~isempty(rest)
        leaves = [leaves, sha256([uint8(0); rest])];
    end

    dims = [size(P, 1); size(P, 2); size(P, 3)];
    dimBytes = typecast(uint32(dims), 'uint8');
    header = [uint8(1); uint8('HybridImageCipher-v1').'; dimBytes(:)];
    tag = hmacSha256(macKey, [header; uint8(nonce(:)); leaves(:)]);
end
