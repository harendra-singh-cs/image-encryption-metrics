function paperReplicate(nRep)
%PAPERREPLICATE  Independent repetition of the usual tests for the proposed cipher.
%   Encrypts each of the 100 images under nRep fresh nonces, and once more after a
%   random one-bit change, and counts how many of the 100*nRep cipher-images are accepted
%   at the 5 % level. Run paperExperiments('dataset') first.
    if nargin < 1, nRep = 10; end
    root = fileparts(fileparts(mfilename('fullpath')));
    addpath(root, fullfile(root, 'core'), fullfile(root, 'analysis'));
    s = load(fullfile(tempdir, 'sipi_100.mat')); P = s.P;
    out = fullfile(root, 'paper_results');
    fid = fopen(fullfile(out, 'replicate.csv'), 'w');
    fprintf(fid, 'id,rep,channels,chi2,local_entropy,corr_h,corr_v,corr_d,npcr,uaci\n');
    MU = 7.902469316639265; SD = 0.008694225842;       % exact; one 44 x 44 block of uniform bytes
    A = zeros(100 * nRep, 7); n = 0; t0 = tic;
    for r = 1:nRep
        rng(9000 + r, 'twister');
        for i = 1:numel(P)
            I = P{i}; ch = size(I, 3);
            key = derive('key', i, 32); nonce = derive('replicate nonce', 1000 * r + i, 16);
            j = randi(numel(I)); Q = I; Q(j) = bitxor(I(j), uint8(2 ^ randi([0 7])));
            C = encryptImage(I, key, nonce);
            m = imageMetrics(C); d = differentialMetrics(C, encryptImage(Q, key, nonce));
            fprintf(fid, '%d,%d,%d,%.3f,%.6f,%.6f,%.6f,%.6f,%.5f,%.5f\n', i, r, ch, m.chi2, ...
                m.localEntropy, m.corr, d.npcr, d.uaci);
            pairs = ch * [512 * 511, 512 * 511, 511 * 511];
            n = n + 1;
            A(n, :) = [m.chi2 <= 293.24783, abs(m.corr) .* sqrt(pairs) <= 1.959963985, d.npcrOk, d.uaciOk, ...
                abs(m.localEntropy - MU) <= 1.959963985 * SD / sqrt(30 * ch)];
        end
        fprintf('replicate %d of %d, %.0f s\n', r, nRep, toc(t0));
    end
    fclose(fid);
    copyfile(fullfile(out, 'replicate.csv'), fullfile(out, 'replicate.txt'));
    fprintf('accepted of %d: chi2 %d, corr %d %d %d, NPCR %d, UACI %d, local %d\n', n, sum(A));
end

function b = derive(label, i, n)
    h = sha256(uint8(sprintf('paper %s %d', label, i)).');
    b = h(1:n);
end
