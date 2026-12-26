function [C, meta] = encryptImage(P, key, nonce)
%ENCRYPTIMAGE  Authenticated encryption of an 8-bit grey-level or RGB image.
%   [C, meta] = ENCRYPTIMAGE(P, key)
%     P     uint8 image, M-by-N or M-by-N-by-3 (designed for 512-by-512).
%     key   32 uniformly random bytes, e.g. secureRandomBytes(32).
%     C     uint8 cipher-image of the same size as P.
%     meta  public side information needed for decryption: meta.nonce (16 bytes)
%           and meta.tag (32 bytes). Neither is secret; store them beside C.
%   [C, meta] = ENCRYPTIMAGE(P, key, nonce) fixes the nonce (reproducible tests only).
%
%   Store C losslessly (PNG, TIFF). A lossy format such as JPEG destroys it.
%   See also DECRYPTIMAGE.

    addCorePath();
    assert(isa(P, 'uint8') && ~isempty(P) && any(size(P, 3) == [1 3]) && ndims(P) <= 3, ...
        'HybridImageCipher:image', 'P must be a uint8 grey-level or RGB image.');
    assert(size(P, 1) > 1 && size(P, 2) > 1, 'HybridImageCipher:image', ...
        'P must have at least two rows and two columns.');
    assert(max(size(P, 1), size(P, 2)) < 2 ^ 32 && numel(P) <= 2 ^ 38, 'HybridImageCipher:image', ...
        'Each dimension must be below 2^32 and the image at most 2^38 bytes.');
    if nargin < 3
        nonce = secureRandomBytes(16);
    end
    nonce = uint8(nonce(:));
    assert(numel(nonce) == 16, 'HybridImageCipher:nonce', 'The nonce must have 16 bytes.');

    % Stage 1: key separation.  Stage 2: tag = synthetic IV.
    [macKey, encKey] = masterSubkeys(key);
    tag = imageTag(P, nonce, macKey);

    % Stage 3: per-image schedule. Colour planes are laid side by side (M x 3N), so
    % permutation and diffusion mix the channels.
    M = size(P, 1);
    W = size(P, 2) * size(P, 3);
    [perm, Z, mask] = imageSchedule(tag, encKey, M, W);

    % Stage 4: permutation.  Stage 5: diffusion.  Stage 6: outer mask.
    X = reshape(P(perm), M, W);
    X = diffuseForward(X, Z);
    C = reshape(bitxor(X, mask), size(P));

    meta = struct('nonce', nonce, 'tag', tag);
end

function addCorePath()
    if exist('imageSchedule', 'file') ~= 2
        addpath(fullfile(fileparts(mfilename('fullpath')), 'core'));
    end
end
