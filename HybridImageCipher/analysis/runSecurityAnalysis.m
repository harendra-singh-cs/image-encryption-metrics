function results = runSecurityAnalysis(nTrials)
%RUNSECURITYANALYSIS  Reproduce every measured value reported for the scheme.
%   results = RUNSECURITYANALYSIS() uses 200 random single-bit changes for the
%   differential tests and all 256 single-bit key changes.
%   RUNSECURITYANALYSIS(nTrials) changes the number of differential trials.
%   Tables are printed and written to the folder results/ as CSV files.

    if nargin < 1, nTrials = 200; end
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root, fullfile(root, 'core'), fullfile(root, 'analysis'));
    outDir = fullfile(root, 'results');
    if exist(outDir, 'dir') ~= 7, mkdir(outDir); end
    rng(2026, 'twister');
    key = sha256(uint8('analysis key, public by design').');

    % --- 1. Per-image statistics ------------------------------------------------------
    names = {'camera', 'brick', 'grass', 'gravel', 'black', 'white', 'tissue_rgb'};
    fid = fopen(fullfile(outDir, 'per_image.csv'), 'w');
    fprintf(fid, ['image,plain_entropy,plain_corr_h,plain_corr_v,plain_corr_d,cipher_entropy,' ...
        'chi2,chi2_p,local_entropy,local_ok,corr_h,corr_v,corr_d,npcr,uaci,npcr_ok,uaci_ok\n']);
    for i = 1:numel(names)
        P = loadTestImage(root, names{i});
        nonce = testNonce(i);
        C = encryptImage(P, key, nonce);
        a = imageMetrics(P);
        b = imageMetrics(C);
        d = differentialMetrics(C, encryptImage(flipOneBit(P), key, nonce));
        fprintf(fid, '%s,%.4f,%.4f,%.4f,%.4f,%.5f,%.1f,%.3f,%.5f,%d,%.5f,%.5f,%.5f,%.4f,%.4f,%d,%d\n', ...
            names{i}, a.entropy, a.corr, b.entropy, b.chi2, b.chi2p, b.localEntropy, ...
            b.localOk, b.corr, d.npcr, d.uaci, d.npcrOk, d.uaciOk);
        fprintf('%-11s H=%.5f chi2 p=%.3f local=%.5f corr=[%+.4f %+.4f %+.4f] NPCR=%.4f UACI=%.4f\n', ...
            names{i}, b.entropy, b.chi2p, b.localEntropy, b.corr, d.npcr, d.uaci);
        results.perImage(i) = struct('name', names{i}, 'plain', a, 'cipher', b, 'diff', d);
    end
    fclose(fid);

    % --- 2. Repeated differential test, full scheme -------------------------------------
    P = loadTestImage(root, 'camera');
    nonce = testNonce(100);
    C = encryptImage(P, key, nonce);
    full = zeros(nTrials, 4);
    for t = 1:nTrials
        d = differentialMetrics(C, encryptImage(flipOneBit(P), key, nonce));
        full(t, :) = [d.npcr, d.uaci, d.npcrOk, d.uaciOk];
    end
    writeTable(fullfile(outDir, 'differential_full.csv'), 'npcr,uaci,npcr_ok,uaci_ok', full);
    fprintf('Full scheme, %d one-bit changes: NPCR %.4f, UACI %.4f, accepted %.1f %% / %.1f %%\n', ...
        nTrials, mean(full(:, 1)), mean(full(:, 2)), 100 * mean(full(:, 3)), 100 * mean(full(:, 4)));
    results.differentialFull = full;

    % --- 3. Ablation: permutation + diffusion alone, tag held fixed ------------------------
    [~, encKey] = masterSubkeys(key);
    tag = sha256(uint8('fixed tag').');
    [perm, Z] = imageSchedule(tag, encKey, 512, 512);
    for passes = [1 2 3 4]
        inner = @(I) diffuseForward(reshape(I(perm), 512, 512), Z(:, :, 1:passes));
        A = inner(P);
        v = zeros(nTrials, 2);
        for t = 1:nTrials
            d = differentialMetrics(A, inner(flipOneBit(P)));
            v(t, :) = [d.npcr, d.uaci];
        end
        fprintf('Inner layer, %d pass(es), fixed tag: NPCR mean %.4f min %.4f, UACI mean %.4f\n', ...
            passes, mean(v(:, 1)), min(v(:, 1)), mean(v(:, 2)));
        writeTable(fullfile(outDir, sprintf('ablation_%dpass.csv', passes)), 'npcr,uaci', v);
        results.ablation{passes} = v;
    end
    m = imageMetrics(diffuseForward(reshape(zeros(1, 512^2, 'uint8'), 512, 512), Z));
    fprintf('Inner layer alone, black image: H=%.5f, chi2 p=%.3f, corr=[%+.4f %+.4f %+.4f]\n', ...
        m.entropy, m.chi2p, m.corr);
    results.innerBlack = m;

    % --- 4. Key sensitivity: every single-bit change of the 256-bit key ----------------------
    ks = zeros(256, 4);
    for bit = 0:255
        k2 = key;
        j = floor(bit / 8) + 1;
        k2(j) = bitxor(k2(j), uint8(2 ^ mod(bit, 8)));
        d = differentialMetrics(C, encryptImage(P, k2, nonce));
        ks(bit + 1, :) = [d.npcr, d.uaci, d.npcrOk, d.uaciOk];
    end
    writeTable(fullfile(outDir, 'key_sensitivity.csv'), 'npcr,uaci,npcr_ok,uaci_ok', ks);
    fprintf('Key sensitivity, 256 one-bit changes: NPCR %.4f, UACI %.4f, accepted %.1f %% / %.1f %%\n', ...
        mean(ks(:, 1)), mean(ks(:, 2)), 100 * mean(ks(:, 3)), 100 * mean(ks(:, 4)));
    results.keySensitivity = ks;

    % --- 5. Damage experiments (verification switched off on purpose) --------------------------
    [C, meta] = encryptImage(P, key, nonce);
    one = C; one(200, 300) = bitxor(one(200, 300), uint8(255));
    X = decryptImage(one, meta, key, 'unverified');
    fprintf('One damaged cipher pixel changes %d decrypted pixels\n', nnz(X ~= P));
    damage = {'crop 1/16', 'crop 1/4', 'salt-pepper 1 %', 'salt-pepper 5 %'};
    for i = 1:4
        D = C;
        switch i
            case 1, D(193:320, 193:320) = 0;
            case 2, D(1:256, 1:256) = 0;
            otherwise
                hit = rand(512) < [0.01 0.05] * [i == 3; i == 4];
                D(hit) = uint8(255 * (rand(nnz(hit), 1) > 0.5));
        end
        [X, ok] = decryptImage(D, meta, key, 'unverified');
        psnr = 10 * log10(255^2 / mean((double(X(:)) - double(P(:))) .^ 2));
        wrong = 100 * mean(X(:) ~= P(:));
        fprintf('%-16s PSNR %.2f dB, wrong pixels %.1f %%, flagged as altered: %d\n', ...
            damage{i}, psnr, wrong, ~ok);
        results.damage(i) = struct('name', damage{i}, 'psnr', psnr, 'wrong', wrong, 'image', X);
    end

    % --- 6. The textbook cipher under the same metrics -------------------------------------------
    r = textbookCipherAttack(P);
    fprintf(['Textbook cipher: H=%.5f, chi2 p=%.3f, corr=[%+.4f %+.4f %+.4f]; ' ...
        'image recovered from %d chosen images: %d\n'], r.metrics.entropy, r.metrics.chi2p, ...
        r.metrics.corr, r.chosenImages, r.recovered);
    results.textbook = r;
end

function P = loadTestImage(root, name)
    switch name
        case 'black', P = zeros(512, 'uint8');
        case 'white', P = 255 * ones(512, 'uint8');
        otherwise, P = imread(fullfile(root, 'images', [name '.png']));
    end
end

function n = testNonce(i)
    h = sha256(uint8(sprintf('nonce %d', i)).');
    n = h(1:16);
end

function Q = flipOneBit(P)
    j = randi(numel(P));
    Q = P;
    Q(j) = bitxor(P(j), uint8(2 ^ randi([0 7])));
end

function writeTable(file, header, X)
    fid = fopen(file, 'w');
    fprintf(fid, '%s\n', header);
    fprintf(fid, [repmat('%.6g,', 1, size(X, 2) - 1), '%.6g\n'], X.');
    fclose(fid);
end
