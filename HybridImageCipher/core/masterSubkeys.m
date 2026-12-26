function [macKey, encKey] = masterSubkeys(key)
%MASTERSUBKEYS  Derive the independent MAC and encryption keys from the 256-bit key.

    key = uint8(key(:));
    assert(numel(key) == 32, 'HybridImageCipher:key', ...
        'The key must be 32 uniformly random bytes; see secureRandomBytes.');
    macKey = hmacSha256(key, uint8('HybridImageCipher-v1 mac').');
    encKey = hmacSha256(key, uint8('HybridImageCipher-v1 enc').');
end
