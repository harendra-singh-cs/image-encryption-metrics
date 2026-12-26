function [P, authentic] = decryptImage(C, meta, key, mode)
%DECRYPTIMAGE  Decrypt and verify a cipher-image produced by encryptImage.
%   P = DECRYPTIMAGE(C, meta, key) returns the original image, or raises the error
%   'HybridImageCipher:authentication' if the key is wrong or if C, meta.nonce or
%   meta.tag was altered in any way.
%   [P, authentic] = DECRYPTIMAGE(C, meta, key, 'unverified') returns the decrypted
%   data even when verification fails, with authentic = false. It exists for the
%   noise and cropping experiments; do not act on unverified output.
%   See also ENCRYPTIMAGE.

    if exist('imageSchedule', 'file') ~= 2
        addpath(fullfile(fileparts(mfilename('fullpath')), 'core'));
    end
    if nargin < 4
        mode = 'strict';
    end
    assert(any(strcmp(mode, {'strict', 'unverified'})), 'HybridImageCipher:mode', ...
        'mode must be ''strict'' or ''unverified''.');
    assert(isa(C, 'uint8') && any(size(C, 3) == [1 3]) && ndims(C) <= 3 && ...
        size(C, 1) > 1 && size(C, 2) > 1, 'HybridImageCipher:image', ...
        'C must be a uint8 grey-level or RGB image.');
    assert(max(size(C, 1), size(C, 2)) < 2 ^ 32 && numel(C) <= 2 ^ 38, 'HybridImageCipher:image', ...
        'Each dimension must be below 2^32 and the image at most 2^38 bytes.');
    nonce = uint8(meta.nonce(:));
    tag = uint8(meta.tag(:));
    assert(numel(nonce) == 16 && numel(tag) == 32, 'HybridImageCipher:meta', ...
        'meta must hold a 16-byte nonce and a 32-byte tag.');

    [macKey, encKey] = masterSubkeys(key);
    M = size(C, 1);
    W = size(C, 2) * size(C, 3);
    [perm, Z, mask] = imageSchedule(tag, encKey, M, W);

    X = bitxor(reshape(C, M, W), mask);
    X = diffuseInverse(X, Z);
    P = zeros(size(C), 'uint8');
    P(perm) = X(:);

    % Recompute the tag from the recovered image; compare all bytes without early exit.
    difference = bitxor(imageTag(P, nonce, macKey), tag);
    authentic = sum(double(difference)) == 0;
    if ~authentic && strcmp(mode, 'strict')
        P = [];
        error('HybridImageCipher:authentication', ...
            'Verification failed: wrong key, or altered cipher-image, nonce or tag.');
    end
end
