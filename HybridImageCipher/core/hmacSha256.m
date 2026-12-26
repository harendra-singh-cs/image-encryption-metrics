function mac = hmacSha256(key, msg)
%HMACSHA256  HMAC-SHA-256 (RFC 2104 / FIPS 198-1).
%   mac = HMACSHA256(key, msg) returns the 32-by-1 uint8 authentication code of
%   the uint8 vector msg under the uint8 vector key.

    key = uint8(key(:));
    msg = uint8(msg(:));
    if numel(key) > 64
        key = sha256(key);
    end
    key = [key; zeros(64 - numel(key), 1, 'uint8')];
    inner = sha256([bitxor(key, uint8(54)); msg]);      % ipad = 0x36
    mac = sha256([bitxor(key, uint8(92)); inner]);      % opad = 0x5c
end
