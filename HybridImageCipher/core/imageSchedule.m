function [perm, Z, mask] = imageSchedule(tag, encKey, M, W)
%IMAGESCHEDULE  Per-image permutation, diffusion keystreams and outer mask.
%   kLat  = HMAC(encKey, 0x01 | tag) seeds the chaotic lattice (permutation + diffusion)
%   kMask = HMAC(encKey, 0x02 | tag) keys ChaCha20 (outer mask)
%   perm is a permutation of 1..M*W, Z is M-by-W-by-4 uint8, mask is M-by-W uint8.

    n = M * W;
    kLat = hmacSha256(encKey, [uint8(1); tag(:)]);
    kMask = hmacSha256(encKey, [uint8(2); tag(:)]);

    s = chaoticLattice(kLat, 8 * n);
    [~, perm] = sort(double(typecast(s(1:4 * n), 'uint32')));    % stable: ties keep order
    Z = reshape(s(4 * n + 1:8 * n), M, W, 4);
    mask = reshape(chacha20Keystream(kMask, n), M, W);
end
