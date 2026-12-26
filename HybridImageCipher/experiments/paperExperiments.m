function paperExperiments(part)
%PAPEREXPERIMENTS  Experiments reported in the paper, on 100 USC-SIPI images.
%   paperExperiments('dataset')  select 100 images from the unpacked USC-SIPI volumes
%                                in <tempdir>/sipi and write the manifest
%   paperExperiments('stats')    metrics of five generators on every image, and attacks
%   paperExperiments('tamper')   rejection of altered cipher-images, nonces and tags
%   paperExperiments('timing')   running time on the 100 images
%   paperExperiments('scaling')  running time against image size, and by stage
%   paperExperiments('system')   platform description
%   CSV files are written to <project>/paper_results. No toolbox is needed.
%
%   Generators compared:
%     proposed  the cipher of this project (encryptImage)
%     standard  the same tag and ChaCha20 mask, chaotic layer removed
%     textbook  logistic-map permutation-diffusion cipher under a fixed key;
%               broken here with four chosen images
%     weak16    ChaCha20 keyed by SHA-256(public image digest | 16-bit secret);
%               broken here by exhausting the 65 536 secrets, ciphertext only
%     random    uniform random images (control: what an ideal cipher would give)

    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root, fullfile(root, 'core'), fullfile(root, 'analysis'));
    out = fullfile(root, 'paper_results');
    if exist(out, 'dir') ~= 7, mkdir(out); end
    cache = fullfile(tempdir, 'sipi_100.mat');
    switch part
        case 'dataset', makeDataset(fullfile(tempdir, 'sipi'), cache, out);
        case 'stats',   runStats(cache, out);
        case 'tamper',  runTamper(cache, out);
        case 'timing',  runTiming(cache, out);
        case 'scaling', runScaling(cache, out);
        case 'system',  writeSystem(out);
        otherwise, error('paperExperiments:part', 'Unknown part %s.', part);
    end
end

% ---------------------------------------------------------------- data set ----------
function makeDataset(dl, cache, out)
%   Rule: every native 512 x 512 image of the volumes aerials, misc and textures, then
%   1024 x 1024 images of aerials and misc in file-name order, central 512 x 512 crop,
%   until there are 100. (The 1024 x 1024 textures repeat scenes of the smaller ones.)
    vols = {'aerials', 'misc', 'textures'};
    P = {}; name = {}; vol = {}; native = []; prints = {};
    for wanted = [512 1024]
        for v = 1:numel(vols)
            if wanted == 1024 && strcmp(vols{v}, 'textures'), continue; end
            L = dir(fullfile(dl, vols{v}, '*.tif*'));
            files = sort({L.name});
            for k = 1:numel(files)
                if numel(P) == 100, break; end
                I = imread(fullfile(dl, vols{v}, files{k}));
                if size(I, 1) ~= wanted || size(I, 2) ~= wanted || ~isa(I, 'uint8'), continue; end
                if wanted == 1024, I = I(257:768, 257:768, :); end
                fp = hexOf(fingerprint(I));
                if any(strcmp(prints, fp)), fprintf('duplicate skipped: %s\n', files{k}); continue; end
                P{end+1} = I; name{end+1} = files{k}; vol{end+1} = vols{v};      %#ok<AGROW>
                native(end+1) = wanted; prints{end+1} = fp;                      %#ok<AGROW>
            end
        end
    end
    fid = fopen(fullfile(out, 'manifest.csv'), 'w');
    fprintf(fid, 'id,volume,file,native_size,channels,fingerprint\n');
    for i = 1:numel(P)
        fprintf(fid, '%d,%s,%s,%d,%d,%s\n', i, vol{i}, name{i}, native(i), size(P{i}, 3), prints{i});
    end
    fclose(fid);
    save(cache, 'P', 'name', 'vol', 'native');
    ch = cellfun(@(x) size(x, 3), P);
    fprintf('%d images: %d grey, %d colour, %d cropped\n', numel(P), sum(ch == 1), sum(ch == 3), sum(native == 1024));
end

% ---------------------------------------------------------------- statistics --------
function runStats(cache, out)
    s = load(cache); P = s.P;
    f1 = fopen(fullfile(out, 'stats.csv'), 'w');
    fprintf(f1, ['id,channels,cipher,entropy,chi2,chi2_p,hist_var,local_entropy,local_ok,' ...
        'corr_h,corr_v,corr_d,npcr,uaci,npcr_ok,uaci_ok\n']);
    f2 = fopen(fullfile(out, 'proposed_extra.csv'), 'w');
    fprintf(f2, ['id,channels,plain_entropy,plain_chi2,plain_corr_h,plain_corr_v,plain_corr_d,' ...
        'mse,psnr,ssim,lossless,key_npcr,key_uaci,key_npcr_ok,key_uaci_ok,' ...
        'nonce_npcr,nonce_uaci,nonce_npcr_ok,nonce_uaci_ok,wrongkey_npcr,wrongkey_uaci,wrongkey_flagged\n']);
    f3 = fopen(fullfile(out, 'attacks.csv'), 'w');
    fprintf(f3, 'id,channels,textbook_recovered,textbook_s,weak16_recovered,weak16_s\n');
    names = {'proposed', 'standard', 'textbook', 'weak16', 'random'};
    t0 = tic;
    for i = 1:numel(P)
        I = P{i};
        rng(1000 + i, 'twister');
        key = derive('key', i, 32); nonce = derive('nonce', i, 16);
        Q = flipOneBit(I);                              % same altered image for every cipher
        toy = toySecret(numel(I), key);
        w16 = randi([0 65535]);
        A = cell(1, 5); B = cell(1, 5);
        [A{1}, meta] = encryptImage(I, key, nonce);  B{1} = encryptImage(Q, key, nonce);
        A{2} = standardEncrypt(I, key, nonce);       B{2} = standardEncrypt(Q, key, nonce);
        A{3} = toyEncrypt(I, toy);                   B{3} = toyEncrypt(Q, toy);
        [A{4}, head4] = weakEncrypt(I, w16);         B{4} = weakEncrypt(Q, w16);
        A{5} = randomImage(size(I));                 B{5} = randomImage(size(I));
        for c = 1:5
            m = imageMetrics(A{c});
            h = accumarray(double(A{c}(:)) + 1, 1, [256 1]);
            d = differentialMetrics(A{c}, B{c});
            fprintf(f1, '%d,%d,%s,%.6f,%.3f,%.5f,%.2f,%.6f,%d,%.6f,%.6f,%.6f,%.5f,%.5f,%d,%d\n', ...
                i, size(I, 3), names{c}, m.entropy, m.chi2, m.chi2p, var(h), m.localEntropy, ...
                m.localOk, m.corr, d.npcr, d.uaci, d.npcrOk, d.uaciOk);
        end

        % proposed cipher only: distortion, lossless recovery, key and nonce sensitivity
        C = A{1};
        a = imageMetrics(I);
        mse = mean((double(I(:)) - double(C(:))) .^ 2);
        R = decryptImage(C, meta, key);
        bit = randi([0 255]); k2 = key; j = floor(bit / 8) + 1;
        k2(j) = bitxor(k2(j), uint8(2 ^ mod(bit, 8)));
        dk = differentialMetrics(C, encryptImage(I, k2, nonce));
        n2 = nonce; bit = randi([0 127]); j = floor(bit / 8) + 1;
        n2(j) = bitxor(n2(j), uint8(2 ^ mod(bit, 8)));
        dn = differentialMetrics(C, encryptImage(I, key, n2));
        [W, okW] = decryptImage(C, meta, k2, 'unverified');
        dw = differentialMetrics(I, W);
        fprintf(f2, ['%d,%d,%.5f,%.1f,%.5f,%.5f,%.5f,%.2f,%.4f,%.6f,%d,%.5f,%.5f,%d,%d,' ...
            '%.5f,%.5f,%d,%d,%.5f,%.5f,%d\n'], i, size(I, 3), a.entropy, a.chi2, a.corr, mse, ...
            10 * log10(255 ^ 2 / mse), ssimOf(I, C), isequal(R, I), dk.npcr, dk.uaci, dk.npcrOk, dk.uaciOk, ...
            dn.npcr, dn.uaci, dn.npcrOk, dn.uaciOk, dw.npcr, dw.uaci, ~okW);

        % attacks on the two weak ciphers; neither uses the secret
        t = tic; r3 = isequal(breakTextbook(@(X) toyEncrypt(X, toy), A{3}), I); t3 = toc(t);
        t = tic; r4 = isequal(breakWeak(A{4}, head4), I); t4 = toc(t);
        fprintf(f3, '%d,%d,%d,%.3f,%d,%.3f\n', i, size(I, 3), r3, t3, r4, t4);
        if mod(i, 10) == 0, fprintf('stats: %d images, %.0f s\n', i, toc(t0)); end
    end
    fclose(f1); fclose(f2); fclose(f3);
    disp('stats finished');
end

function runTamper(cache, out)
    s = load(cache); P = s.P;
    fid = fopen(fullfile(out, 'tamper.csv'), 'w');
    fprintf(fid, 'id,cipher_bit,nonce_bit,tag_bit,swapped_meta\n');
    [~, metaX] = encryptImage(P{1}, derive('key', 1, 32), derive('nonce', 999, 16));
    total = 0;
    for i = 1:numel(P)
        rng(5000 + i, 'twister');
        key = derive('key', i, 32);
        [C, meta] = encryptImage(P{i}, key, derive('nonce', i, 16));
        D = flipOneBit(C);
        m1 = meta; m1.nonce = flipOneBit(meta.nonce);
        m2 = meta; m2.tag = flipOneBit(meta.tag);
        r = [rejected(D, meta, key), rejected(C, m1, key), rejected(C, m2, key), rejected(C, metaX, key)];
        fprintf(fid, '%d,%d,%d,%d,%d\n', i, r);
        total = total + sum(r);
    end
    fclose(fid);
    fprintf('tamper: %d of %d alterations rejected\n', total, 4 * numel(P));
end

% ---------------------------------------------------------------- timing ------------
function runTiming(cache, out)
    s = load(cache); P = s.P; REPS = 5;
    key = derive('key', 0, 32); nonce = derive('nonce', 0, 16);
    for w = 1:5, [C, m] = encryptImage(P{1}, key, nonce); decryptImage(C, m, key); end    % warm-up
    fid = fopen(fullfile(out, 'timing.csv'), 'w');
    fprintf(fid, 'id,channels,enc_s,dec_s,std_enc_s,std_dec_s\n');
    for i = 1:numel(P)
        I = P{i}; t = zeros(REPS, 4);
        for r = 1:REPS
            a = tic; [C, m] = encryptImage(I, key, nonce); t(r, 1) = toc(a);
            a = tic; decryptImage(C, m, key); t(r, 2) = toc(a);
            a = tic; [C, m] = standardEncrypt(I, key, nonce); t(r, 3) = toc(a);
            a = tic; standardDecrypt(C, m, key); t(r, 4) = toc(a);
        end
        fprintf(fid, '%d,%d,%.6f,%.6f,%.6f,%.6f\n', i, size(I, 3), median(t));
    end
    fclose(fid);
    disp('timing finished');
end

function runScaling(cache, out)
    s = load(cache); REPS = 15;
    key = derive('key', 0, 32); nonce = derive('nonce', 0, 16);
    g = s.P{find(cellfun(@(x) size(x, 3), s.P) == 1, 1)};
    big = repmat(g, 4, 4);
    cfg = [128 1; 256 1; 512 1; 1024 1; 2048 1; 256 3; 512 3; 1024 3];
    encryptImage(g, key, nonce);
    fid = fopen(fullfile(out, 'scaling.csv'), 'w');
    fprintf(fid, 'size,channels,bytes,enc_med,enc_q1,enc_q3,dec_med,dec_q1,dec_q3,std_enc_med,aesgcm_enc_med\n');
    for c = 1:size(cfg, 1)
        n = cfg(c, 1); I = repmat(big(1:n, 1:n), 1, 1, cfg(c, 2));
        t = zeros(REPS, 4);
        for r = 1:REPS
            a = tic; [C, m] = encryptImage(I, key, nonce); t(r, 1) = toc(a);
            a = tic; decryptImage(C, m, key); t(r, 2) = toc(a);
            a = tic; standardEncrypt(I, key, nonce); t(r, 3) = toc(a);
            t(r, 4) = aesGcmTime(I, key, nonce);
        end
        q = @(x, p) quantileOf(x, p);
        fprintf(fid, '%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', n, cfg(c, 2), numel(I), ...
            median(t(:, 1)), q(t(:, 1), .25), q(t(:, 1), .75), median(t(:, 2)), q(t(:, 2), .25), ...
            q(t(:, 2), .75), median(t(:, 3)), median(t(:, 4)));
        fprintf('scaling: %d x %d x %d done\n', n, n, cfg(c, 2));
    end
    fclose(fid);

    % time by stage, 512 x 512 grey
    M = 512; n = M * M; t = zeros(REPS, 6);
    for r = 1:REPS
        a = tic; [macKey, encKey] = masterSubkeys(key); tag = imageTag(g, nonce, macKey); t(r, 1) = toc(a);
        a = tic; kLat = hmacSha256(encKey, [uint8(1); tag]); kMask = hmacSha256(encKey, [uint8(2); tag]);
        st = chaoticLattice(kLat, 8 * n); t(r, 2) = toc(a);
        a = tic; [~, perm] = sort(double(typecast(st(1:4 * n), 'uint32'))); t(r, 3) = toc(a);
        a = tic; X = diffuseForward(reshape(g(perm), M, M), reshape(st(4 * n + 1:8 * n), M, M, 4)); t(r, 4) = toc(a);
        a = tic; mask = reshape(chacha20Keystream(kMask, n), M, M); C = bitxor(X, mask); t(r, 5) = toc(a);
        a = tic; C2 = encryptImage(g, key, nonce); t(r, 6) = toc(a);
        assert(isequal(C, C2), 'stage breakdown differs from encryptImage');
    end
    fid = fopen(fullfile(out, 'stages.csv'), 'w');
    fprintf(fid, 'tag_s,lattice_s,sort_s,diffusion_s,mask_s,total_s\n%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n', median(t));
    fclose(fid);
    disp('scaling finished');
end

function t = aesGcmTime(I, key, nonce)
%AESGCMTIME  AES-256-GCM of the Java runtime, transfer to and from Java included; NaN if absent.
    t = NaN;
    try
        a = tic;
        c = javaMethod('getInstance', 'javax.crypto.Cipher', 'AES/GCM/NoPadding');
        k = javaObject('javax.crypto.spec.SecretKeySpec', typecast(key(:), 'int8'), 'AES');
        p = javaObject('javax.crypto.spec.GCMParameterSpec', 128, typecast(nonce(1:12), 'int8'));
        c.init(1, k, p);
        ct = c.doFinal(typecast(I(:), 'int8'));
        if numel(ct) == numel(I) + 16, t = toc(a); end
    catch
    end
end

function writeSystem(out)
    fid = fopen(fullfile(out, 'system.txt'), 'w');
    fprintf(fid, 'version: %s\nthreads: %d\n', version, maxNumCompThreads);
    try
        x = fileread('/proc/cpuinfo');
        m = regexp(x, 'model name\s*:\s*([^\n]*)', 'tokens');
        fprintf(fid, 'cpu: %s\nlogical cpus: %d\n', m{1}{1}, numel(m));
        x = fileread('/proc/meminfo');
        m = regexp(x, 'MemTotal:\s*([^\n]*)', 'tokens'); fprintf(fid, 'memory: %s\n', m{1}{1});
    catch
    end
    % fingerprint of one mebibyte of lattice output, to check ports of the generator
    fprintf(fid, 'lattice_1MiB(key 0..31): %s\n', hexOf(fingerprint(chaoticLattice(uint8(0:31).', 1048576))));
    fclose(fid);
    type(fullfile(out, 'system.txt'));
end

% ---------------------------------------------------------------- comparison ciphers -
function [C, meta] = standardEncrypt(P, key, nonce)
%   The proposed construction without its chaotic layer.
    [macKey, encKey] = masterSubkeys(key);
    tag = imageTag(P, nonce, macKey);
    mask = chacha20Keystream(hmacSha256(encKey, [uint8(2); tag]), numel(P));
    C = reshape(bitxor(P(:), mask), size(P));
    meta = struct('nonce', nonce, 'tag', tag);
end

function P = standardDecrypt(C, meta, key)
    [macKey, encKey] = masterSubkeys(key);
    mask = chacha20Keystream(hmacSha256(encKey, [uint8(2); meta.tag]), numel(C));
    P = reshape(bitxor(C(:), mask), size(C));
    assert(isequal(imageTag(P, meta.nonce, macKey), meta.tag), 'standard:authentication', 'rejected');
end

function [C, head] = weakEncrypt(P, secret)
%   Passes the usual tests; its secret has 16 bits. head is public.
    head = fingerprint(P);
    k = sha256([head; typecast(uint16(secret), 'uint8').']);
    C = reshape(bitxor(P(:), chacha20Keystream(k, numel(P))), size(P));
end

function P = breakWeak(C, head)
%   Ciphertext-only search over all 65 536 secrets. Candidates are ranked by the mean
%   absolute difference of the first 256 decrypted pixels, then confirmed by the digest.
    N = 65536;
    msg = [repmat(head, 1, N); reshape(typecast(uint16(0:N-1), 'uint8'), 2, N)];
    keys = sha256(msg);
    score = zeros(1, N);
    first = zeros(256, N, 'uint8');
    for b = 0:3
        first(64 * b + (1:64), :) = chachaBlock(keys, b);
    end
    D = double(bitxor(first, repmat(C(1:256).', 1, N)));
    score(:) = mean(abs(diff(D)), 1);
    [~, order] = sort(score);
    P = [];
    for j = order(1:200)
        X = reshape(bitxor(C(:), chacha20Keystream(keys(:, j), numel(C))), size(C));
        if isequal(fingerprint(X), head), P = X; return; end
    end
end

function out = chachaBlock(keys, counter)
%   One ChaCha20 block for each column of keys (32 x N), zero nonce.
    N = size(keys, 2);
    s = zeros(16, N, 'uint32');
    s(1:4, :) = repmat(uint32([1634760805; 857760878; 2036477234; 1797285236]), 1, N);
    s(5:12, :) = reshape(typecast(keys(:), 'uint32'), 8, N);
    s(13, :) = uint32(counter);
    a = s(1:4, :); b = s(5:8, :); c = s(9:12, :); d = s(13:16, :);
    for r = 1:10
        [a, b, c, d] = qr(a, b, c, d);
        b = b([2 3 4 1], :); c = c([3 4 1 2], :); d = d([4 1 2 3], :);
        [a, b, c, d] = qr(a, b, c, d);
        b = b([4 1 2 3], :); c = c([3 4 1 2], :); d = d([2 3 4 1], :);
    end
    z = add([a; b; c; d], s);
    out = reshape(typecast(z(:), 'uint8'), 64, N);
end

function [a, b, c, d] = qr(a, b, c, d)
    a = add(a, b); d = rot(bitxor(d, a), 16); c = add(c, d); b = rot(bitxor(b, c), 12);
    a = add(a, b); d = rot(bitxor(d, a), 8);  c = add(c, d); b = rot(bitxor(b, c), 7);
end
function z = add(x, y), z = uint32(mod(double(x) + double(y), 4294967296)); end
function y = rot(x, n), y = bitor(bitshift(x, n), bitshift(x, n - 32)); end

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

function o = logistic(x, mu, n)
    for i = 1:1000, x = mu * x * (1 - x); end
    o = zeros(n, 1);
    for i = 1:n
        x = mu * x * (1 - x);
        o(i) = x;
    end
end

function R = breakTextbook(oracle, C)
%   Four chosen images: all zero, and the three base-256 digits of the pixel index.
    sz = size(C); n = numel(C);
    C0 = double(oracle(zeros(sz, 'uint8')));
    index = zeros(n, 1);
    for digit = 0:2
        D = reshape(uint8(mod(floor((0:n-1).' / 256 ^ digit), 256)), sz);
        index = index + undo(oracle(D), C0) * 256 ^ digit;
    end
    R = zeros(sz, 'uint8');
    R(index + 1) = uint8(undo(C, C0));
end

function p = undo(C, C0)
    d = mod(double(C(:)) - C0(:), 256);
    c = mod(d - [d(2:end); 0], 256);
    p = mod(c - [0; c(1:end-1)], 256);
end

% ---------------------------------------------------------------- small helpers ------
function b = derive(label, i, n)
    h = sha256(uint8(sprintf('paper %s %d', label, i)).');
    b = h(1:n);
end

function Q = flipOneBit(P)
    j = randi(numel(P));
    Q = P;
    Q(j) = bitxor(P(j), uint8(2 ^ randi([0 7])));
end

function I = randomImage(sz)
    I = reshape(secureRandomBytes(prod(sz)), sz);
end

function h = fingerprint(C)
    h = sha256(reshape(sha256(reshape(C, 4096, [])), [], 1));
end

function s = hexOf(b), s = lower(reshape(dec2hex(b(:), 2).', 1, [])); end

function r = rejected(C, meta, key)
    r = false;
    try
        decryptImage(C, meta, key);
    catch err
        r = strcmp(err.identifier, 'HybridImageCipher:authentication');
    end
end

function v = quantileOf(x, p)
    x = sort(x(:)); n = numel(x); h = 1 + (n - 1) * p;
    v = x(floor(h)) + (h - floor(h)) * (x(ceil(h)) - x(floor(h)));
end

function v = ssimOf(A, B)
%   Mean structural similarity, 11 x 11 Gaussian window (sigma 1.5), averaged over channels.
    [x, y] = meshgrid(-5:5); w = exp(-(x .^ 2 + y .^ 2) / 4.5); w = w / sum(w(:));
    c1 = (0.01 * 255) ^ 2; c2 = (0.03 * 255) ^ 2; v = 0;
    for k = 1:size(A, 3)
        a = double(A(:, :, k)); b = double(B(:, :, k));
        f = @(z) conv2(z, w, 'valid');
        ma = f(a); mb = f(b);
        sa = f(a .^ 2) - ma .^ 2; sb = f(b .^ 2) - mb .^ 2; sab = f(a .* b) - ma .* mb;
        q = ((2 * ma .* mb + c1) .* (2 * sab + c2)) ./ ((ma .^ 2 + mb .^ 2 + c1) .* (sa + sb + c2));
        v = v + mean(q(:)) / size(A, 3);
    end
end
