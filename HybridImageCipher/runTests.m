function runTests()
%RUNTESTS  Known-answer, round-trip and tamper tests. Run this first on a new machine.
%   Published vectors: FIPS 180-4 / NIST examples (SHA-256), RFC 4231 (HMAC),
%   RFC 8439 (ChaCha20), FIPS 197 (S-box). The end-to-end vector at the bottom fixes
%   the behaviour of the whole cipher, so a pass here means that this machine produces
%   exactly the reference cipher-image.

    here = fileparts(mfilename('fullpath'));
    addpath(here, fullfile(here, 'core'), fullfile(here, 'analysis'));
    nPass = 0;

    % --- SHA-256 ---------------------------------------------------------------
    check(sha256(zeros(0, 1, 'uint8')), ...
        'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'SHA-256 empty');
    check(sha256(uint8('abc')), ...
        'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad', 'SHA-256 abc');
    check(sha256(uint8('abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq')), ...
        '248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1', 'SHA-256 two blocks');
    lanes = uint8(reshape(mod((0:599) * 7, 251), 200, 3));
    batch = sha256(lanes);
    ok = isequal(batch(:, 2), sha256(lanes(:, 2))) && isequal(batch(:, 3), sha256(lanes(:, 3)));
    report(ok, 'SHA-256 parallel lanes agree with single messages');

    % --- HMAC-SHA-256 (RFC 4231, cases 1, 2 and 6) -------------------------------
    check(hmacSha256(repmat(uint8(11), 20, 1), uint8('Hi There')), ...
        'b0344c61d8db38535ca8afceaf0bf12b881dc200c9833da726e9376c2e32cff7', 'HMAC case 1');
    check(hmacSha256(uint8('Jefe'), uint8('what do ya want for nothing?')), ...
        '5bdcc146bf60754e6a042426089575c75a003f089d2739839dec58b964ec3843', 'HMAC case 2');
    check(hmacSha256(repmat(uint8(170), 131, 1), ...
        uint8('Test Using Larger Than Block-Size Key - Hash Key First')), ...
        '60e431591ee0b67f0d8a26aacbf5b77f8e0bc6213728c5140546040f0ee37f54', 'HMAC case 6');

    % --- ChaCha20 (RFC 8439, section 2.3.2) ---------------------------------------
    block = chacha20Keystream(uint8(0:31), 64, uint8([0 0 0 9 0 0 0 74 0 0 0 0]), 1);
    check(block, ['10f1e7e4d13b5915500fdd1fa32071c4c7d1f4c733c068030422aa9ac3d46c4e' ...
                  'd2826446079faa0914c2d705d98b02a2b5129cd1de164eb9cbd083e8a2503c4e'], 'ChaCha20 block');

    % --- AES S-box (FIPS 197) --------------------------------------------------------
    [S, Sinv] = aesSbox();
    ok = isequal(double(S([0 1 83 255] + 1)).', [99 124 237 22]) && ...
         isequal(Sinv(double(S) + 1), uint8(0:255).');
    report(ok, 'AES S-box and inverse');

    % --- End-to-end reference vector ---------------------------------------------------
    [c, r] = meshgrid(0:511, 0:511);
    P = uint8(mod(floor(r .* c / 64) + 3 * r + 5 * c, 256));
    key = uint8(0:31).';
    nonce = uint8(240:255).';
    [C, meta] = encryptImage(P, key, nonce);
    check(meta.tag, 'f301c3c56f26512374f8d1528aec292aac01905f577efdaf6e3fd563cd03b04a', 'Reference tag, 512 x 512 grey');
    check(fingerprint(C), '3220eb9a5567f8f9025f6ac547fcdc991448fa82367b5995d174e6b041be6bfd', 'Reference cipher-image, 512 x 512 grey');
    report(isequal(decryptImage(C, meta, key), P), 'Round trip, 512 x 512 grey');

    P3 = cat(3, P, P.', 255 - P);
    [C3, meta3] = encryptImage(P3, key, nonce);
    check(fingerprint(C3), '1018623ddefabf4b13e91cb6fde8c18b4fa052408a5bfe9cd698be7b03109bd8', 'Reference cipher-image, 512 x 512 x 3 RGB');
    report(isequal(decryptImage(C3, meta3, key), P3), 'Round trip, 512 x 512 x 3 RGB');

    small = P(1:37, 1:53);
    [Cs, metaS] = encryptImage(small, key);
    report(isequal(decryptImage(Cs, metaS, key), small), 'Round trip, 37 x 53 with a random nonce');

    % --- Rejection of altered input -------------------------------------------------------
    bad = C; bad(300, 17) = bitxor(bad(300, 17), uint8(1));
    report(isRejected(bad, meta, key), 'One flipped cipher bit is rejected');
    m2 = meta; m2.tag(5) = bitxor(m2.tag(5), uint8(128));
    report(isRejected(C, m2, key), 'One flipped tag bit is rejected');
    m2 = meta; m2.nonce(1) = bitxor(m2.nonce(1), uint8(1));
    report(isRejected(C, m2, key), 'One flipped nonce bit is rejected');
    k2 = key; k2(32) = bitxor(k2(32), uint8(1));
    report(isRejected(C, meta, k2), 'A key differing in one bit is rejected');
    report(isRejected(reshape(C, 256, 1024), meta, key), 'Changed image dimensions are rejected');

    fprintf('All %d tests passed.\n', nPass);

    function check(bytes, hex, name)
        got = lower(reshape(dec2hex(bytes(:), 2).', 1, []));
        report(strcmp(got, hex), name);
    end
    function report(ok, name)
        assert(ok, 'runTests:failure', 'FAILED: %s', name);
        nPass = nPass + 1;
        fprintf('  pass  %s\n', name);
    end
end

function h = fingerprint(C)
%FINGERPRINT  SHA-256 over the SHA-256 digests of the 4096-byte chunks of C.
    h = sha256(reshape(sha256(reshape(C, 4096, [])), [], 1));
end

function r = isRejected(C, meta, key)
    r = false;
    try
        decryptImage(C, meta, key);
    catch err
        r = strcmp(err.identifier, 'HybridImageCipher:authentication');
    end
end
