function paperControls(part)
%PAPERCONTROLS  Control experiments of the paper.
%   paperControls('selftest')   quick check of the new comparison cipher and its attack
%   paperControls('replicate')  ten repetitions of the usual tests for the controls that
%                               paperReplicate does not cover, plus the cipher Linked-256
%   paperControls('edge')       the same tests on diagnostic images: black, white, a single
%                               impulse, and two non-square crops, 100 encryptions each
%   paperControls('attack')     chosen-plaintext attack on Linked-256, 100 images, one key
%   Run paperExperiments('dataset') first. CSV files go to <project>/paper_results.
%
%   Linked-256: logistic-map permutation, key stream and running sums as in the cipher
%   'textbook' of paperExperiments, but with a 256-bit key and with initial values that
%   also depend on the plain-image, through the first four bytes of its MD5 digest folded
%   by XOR to one byte. That folding, and its use against differential attacks, is the
%   weakness described by Zhao et al. (Entropy 27, 40, 2025) for a published cipher.
%   Linked-256 is a construction of ours and not an implementation of that cipher.

    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root, fullfile(root, 'core'), fullfile(root, 'analysis'));
    out = fullfile(root, 'paper_results');
    switch part
        case 'selftest',  selfTest();
        case 'replicate', runReplicate(out);
        case 'edge',      runEdge(out);
        case 'attack',    runAttack(out);
        otherwise, error('paperControls:part', 'Unknown part %s.', part);
    end
end

% ------------------------------------------------------------- repeated tests -------
function runReplicate(out)
    s = load(fullfile(tempdir, 'sipi_100.mat')); P = s.P;
    names = {'standard', 'textbook', 'weak16', 'linked', 'random'};
    fid = fopen(fullfile(out, 'replicate_controls.csv'), 'w');
    fprintf(fid, 'cipher,id,rep,channels,chi2,local_entropy,corr_h,corr_v,corr_d,npcr,uaci\n');
    A = zeros(5, 7); t0 = tic;
    for r = 1:10
        rng(19000 + r, 'twister');
        for i = 1:numel(P)
            [ok, v] = testAll(P{i}, names, 1000 * r + i);
            for c = 1:5
                fprintf(fid, '%s,%d,%d,%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.5f,%.5f\n', names{c}, i, r, ...
                    size(P{i}, 3), v(c, :));
            end
            A = A + ok;
        end
        fprintf('controls: replicate %d of 10, %.0f s\n', r, toc(t0));
    end
    fclose(fid);
    show(names, A, 1000);
    copyfile(fullfile(out, 'replicate_controls.csv'), fullfile(out, 'replicate_controls.txt'));
end

function runEdge(out)
    s = load(fullfile(tempdir, 'sipi_100.mat')); P = s.P;
    g = P{find(cellfun(@(x) size(x, 3), P) == 1, 1)};
    black = zeros(512, 'uint8');
    impulse = black; impulse(256, 256) = 255;
    T = {black, black + 255, impulse, g(1:300, 1:500), g(101:228, 1:512)};
    label = {'black', 'white', 'impulse', '300x500', '128x512'};
    names = {'proposed', 'standard', 'textbook', 'weak16', 'linked', 'random'};
    fid = fopen(fullfile(out, 'edge.csv'), 'w');
    fprintf(fid, 'image,cipher,trial,chi2,local_entropy,corr_h,corr_v,corr_d,npcr,uaci\n');
    t0 = tic; lossless = 0;
    for k = 1:numel(T)
        rng(29000 + k, 'twister');
        A = zeros(6, 7);
        for i = 1:100
            [ok, v] = testAll(T{k}, names, 100000 * k + i);
            for c = 1:6
                fprintf(fid, '%s,%s,%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.5f,%.5f\n', label{k}, names{c}, i, v(c, :));
            end
            A = A + ok;
            key = derive('key', 100000 * k + i, 32);
            [C, meta] = encryptImage(T{k}, key, derive('nonce', 100000 * k + i, 16));
            lossless = lossless + isequal(decryptImage(C, meta, key), T{k});
        end
        fprintf('edge image %s, %.0f s\n', label{k}, toc(t0));
        show(names, A, 100);
    end
    fclose(fid);
    fprintf('edge images recovered exactly: %d of 500\n', lossless);
    copyfile(fullfile(out, 'edge.csv'), fullfile(out, 'edge.txt'));
end

function [ok, v] = testAll(I, names, id)
%   Every cipher gets a fresh key (and nonce) and the same altered image.
    MU = 7.902469316639265; SD = 0.008694225842;       % exact; one 44 x 44 block of uniform bytes
    ch = size(I, 3); [m, w, ~] = size(I);
    pairs = ch * [m * (w - 1), (m - 1) * w, (m - 1) * (w - 1)];
    j = randi(numel(I)); Q = I; Q(j) = bitxor(I(j), uint8(2 ^ randi([0 7])));
    key = derive('key', id, 32); nonce = derive('nonce', id, 16);
    ok = zeros(numel(names), 7); v = ok;
    for c = 1:numel(names)
        switch names{c}
            case 'proposed', A = encryptImage(I, key, nonce); B = encryptImage(Q, key, nonce);
            case 'standard', A = standardEncrypt(I, key, nonce); B = standardEncrypt(Q, key, nonce);
            case 'textbook', t = toySecret(numel(I), key); A = toyEncrypt(I, t); B = toyEncrypt(Q, t);
            case 'weak16',   k = randi([0 65535]); A = weakEncrypt(I, k); B = weakEncrypt(Q, k);
            case 'linked',   A = linkedEncrypt(I, key); B = linkedEncrypt(Q, key);
            case 'random',   A = randomImage(size(I)); B = randomImage(size(I));
        end
        x = imageMetrics(A); d = differentialMetrics(A, B);
        v(c, :) = [x.chi2, x.localEntropy, x.corr, d.npcr, d.uaci];
        ok(c, :) = [x.chi2 <= 293.24783, abs(x.corr) .* sqrt(pairs) <= 1.959963985, d.npcrOk, d.uaciOk, ...
            abs(x.localEntropy - MU) <= 1.959963985 * SD / sqrt(30 * ch)];
    end
end

function show(names, A, n)
    fprintf('accepted of %d        chi2  corrH corrV corrD NPCR  UACI  local\n', n);
    for c = 1:numel(names), fprintf('  %-16s %s\n', names{c}, sprintf('%6d', A(c, :))); end
end

% ------------------------------------------------------------- Linked-256 -----------
function s = linkedSecret(n, key, h)
%   256 key bits: initial value and control parameter of two logistic maps, 64 bits each.
%   h, 0..255, is the folded digest of the plain-image.
    w = double(typecast(uint8(key(:)), 'uint32'));
    u = (w(1:2:8) + w(2:2:8) / 4294967296) / 4294967296;
    [~, s.perm] = sort(logistic(0.1 + 0.8 * mod(u(1) + h / 256, 1), 3.99 + 0.0099 * u(2), n));
    s.k = mod(floor(logistic(0.1 + 0.8 * mod(u(3) + h / 256, 1), 3.99 + 0.0099 * u(4), n) * 1e14), 256);
end

function C = linkedEncrypt(I, key)
    C = toyEncrypt(I, linkedSecret(numel(I), key, foldedDigest(I)));
end

function h = foldedDigest(I)
%   First four bytes of MD5, folded by XOR.
    if exist('OCTAVE_VERSION', 'builtin')
        d = uint8(hex2dec(reshape(hash('md5', char(I(:).')), 2, []).'));
    else
        md = javaMethod('getInstance', 'java.security.MessageDigest', 'MD5');
        d = typecast(md.digest(typecast(I(:), 'int8')), 'uint8');
    end
    h = double(bitxor(bitxor(d(1), d(2)), bitxor(d(3), d(4))));
end

function [R, hit, queries] = breakLinked(oracle, C)
%   C is a cell array of cipher-images of one size under one unknown key. For each of the
%   256 values h the attacker prepares four chosen images whose public digest folds to h:
%   the zero image and the three base-256 digits of the pixel index, each with its first
%   two pixels adjusted until the digest fits. Their cipher-images give the permutation and
%   the key stream for h, which decrypt every image of that h. The right h is recognised by
%   the digest of the result and by its smoothness. The key is never used.
    sz = size(C{1}); n = numel(C{1}); idx = (0:n-1).';
    base = {zeros(sz, 'uint8')};
    for digit = 0:2
        base{digit + 2} = reshape(uint8(mod(floor(idx / 256 ^ digit), 256)), sz);
    end
    v = cell(1, 4);
    v{1} = adjust(base{1}, []);
    v{2} = adjust(base{2}, []);
    v{3} = adjust(base{3}, []);
    v{4} = adjust(base{4}, v{1});
    R = cell(size(C)); hit = -ones(numel(C), 1); best = inf(numel(C), 1); queries = 0;
    for h = 0:255
        Z = base{1}; Z(1:2) = v{1}(:, h + 1);
        C0 = double(oracle(Z)); queries = queries + 1;
        index = zeros(n, 1); false1 = 0; false2 = 0;
        for digit = 0:2
            D = base{digit + 2}; D(1:2) = v{digit + 2}(:, h + 1);
            index = index + undo(oracle(D), C0) * 256 ^ digit; queries = queries + 1;
            e = mod(double(D(1:2)) - double(Z(1:2)), 256);
            false1 = false1 + e(1) * 256 ^ digit; false2 = false2 + e(2) * 256 ^ digit;
        end
        a = index == false1; b = index == false2;       % where pixels 1 and 2 went
        index(a) = 0; index(b) = 1;
        for i = 1:numel(C)
            X = zeros(sz, 'uint8');
            X(index + 1) = uint8(undo(C{i}, C0));
            X(1:2) = uint8(mod(double(X(1:2)) + double(Z(1:2)), 256));
            q = mean(abs(diff(double(X(1:4096)))));
            if q < best(i) && foldedDigest(X) == h
                best(i) = q; R{i} = X; hit(i) = h;
            end
        end
    end
end

function v = adjust(D, z)
%   Values of the first two pixels that bring the folded digest to 0, 1, ..., 255. With z
%   given, the third index digit of both pixels is kept above every true one and unequal.
    v = zeros(2, 256, 'uint8'); open = true(1, 256);
    for a = 255:-1:0
        for b = 0:255
            D(1) = a; D(2) = b;
            h = foldedDigest(D) + 1;
            if ~open(h), continue; end
            if ~isempty(z)
                e = mod([a; b] - double(z(:, h)), 256);
                if any(e < 16) || e(1) == e(2), continue; end
            end
            v(:, h) = [a; b]; open(h) = false;
            if ~any(open), return; end
        end
    end
    error('paperControls:adjust', 'Digest values not all reached.');
end

function runAttack(out)
    s = load(fullfile(tempdir, 'sipi_100.mat')); P = s.P;
    key = derive('linked attack key', 0, 32);
    ch = cellfun(@(x) size(x, 3), P);
    fid = fopen(fullfile(out, 'attack_linked.csv'), 'w');
    fprintf(fid, 'id,channels,recovered\n');
    for c = [1 3]
        id = find(ch == c); C = cell(size(id));
        for i = 1:numel(id), C{i} = linkedEncrypt(P{id(i)}, key); end
        t = tic;
        [R, ~, queries] = breakLinked(@(X) linkedEncrypt(X, key), C);
        t = toc(t); good = 0;
        for i = 1:numel(id)
            r = isequal(R{i}, P{id(i)}); good = good + r;
            fprintf(fid, '%d,%d,%d\n', id(i), c, r);
        end
        fprintf('Linked-256, %d channel(s): %d of %d recovered, %d chosen images, %.1f s in all\n', ...
            c, good, numel(id), queries, t);
    end
    fclose(fid);
end

function selfTest()
    rng(1, 'twister');
    [x, y] = meshgrid(1:96, 1:80);
    I = uint8(mod(x + 2 * y, 200) + randi([0 5], 80, 96));
    J = uint8(255 * (sin(x / 9) .* cos(y / 7) + 1) / 2);
    key = derive('linked attack key', 0, 32);
    C = {linkedEncrypt(I, key), linkedEncrypt(J, key)};
    [R, h, q] = breakLinked(@(X) linkedEncrypt(X, key), C);
    assert(isequal(R{1}, I) && isequal(R{2}, J) && q == 1024, 'attack failed');
    assert(h(1) == foldedDigest(I), 'wrong class');
    disp('selftest passed');
end

% ------------------------------------------------ copied from paperExperiments.m ---
function C = standardEncrypt(P, key, nonce)
    [macKey, encKey] = masterSubkeys(key);
    tag = imageTag(P, nonce, macKey);
    mask = chacha20Keystream(hmacSha256(encKey, [uint8(2); tag]), numel(P));
    C = reshape(bitxor(P(:), mask), size(P));
end

function C = weakEncrypt(P, secret)
    k = sha256([publicDigest(P); typecast(uint16(secret), 'uint8').']);
    C = reshape(bitxor(P(:), chacha20Keystream(k, numel(P))), size(P));
end

function h = publicDigest(I)
%   As in paperExperiments; a last chunk shorter than 4096 bytes is hashed by itself.
    x = I(:); f = floor(numel(x) / 4096);
    L = sha256(reshape(x(1:4096 * f), 4096, f));
    if numel(x) > 4096 * f, L = [L, sha256(x(4096 * f + 1:end))]; end
    h = sha256(L(:));
end

function s = toySecret(n, key)
    u = double(typecast(uint8(key(1:16)), 'uint32')) / 4294967296;
    [~, s.perm] = sort(logistic(0.1 + 0.8 * u(1), 3.99999, n));
    s.k = mod(floor(logistic(0.1 + 0.8 * u(2), 3.99998, n) * 1e14), 256);
end

function C = toyEncrypt(I, s)
    x = double(I(:));
    c = mod(cumsum(x(s.perm) + s.k), 256);
    d = flipud(mod(cumsum(flipud(c + flipud(s.k))), 256));
    C = reshape(uint8(d), size(I));
end

function p = undo(C, C0)
    d = mod(double(C(:)) - C0(:), 256);
    c = mod(d - [d(2:end); 0], 256);
    p = mod(c - [0; c(1:end-1)], 256);
end

function o = logistic(x, mu, n)
    for i = 1:1000, x = mu * x * (1 - x); end
    o = zeros(n, 1);
    for i = 1:n
        x = mu * x * (1 - x);
        o(i) = x;
    end
end

function b = derive(label, i, n)
    h = sha256(uint8(sprintf('paper %s %d', label, i)).');
    b = h(1:n);
end

function I = randomImage(sz)
    I = reshape(secureRandomBytes(prod(sz)), sz);
end
