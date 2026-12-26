% MAIN_DEMO  End-to-end example: load, encrypt, store, reload, decrypt, verify, measure.
%
% Set imageFile to any image. Input that is not 512 x 512 is resampled to that size
% first, because the scheme is lossless only with respect to the image it is given.

clear; close all; clc;
root = fileparts(mfilename('fullpath'));
if isempty(root), root = pwd; end
addpath(root, fullfile(root, 'core'), fullfile(root, 'analysis'));
outDir = fullfile(root, 'results');
if exist(outDir, 'dir') ~= 7, mkdir(outDir); end

imageFile = fullfile(root, 'images', 'camera.png');     % <-- your image here

%% 1. Load the image as uint8, 512 x 512
P = prepareImage(imageFile, 512);

%% 2. Generate a key. Keep it secret; whoever holds it can decrypt.
key = secureRandomBytes(32);

%% 3. Encrypt and store. C is public, and so are the nonce and the tag.
tic; [C, meta] = encryptImage(P, key); tEnc = toc;
imwrite(C, fullfile(outDir, 'cipher.png'));             % lossless format is mandatory
save(fullfile(outDir, 'cipher_meta.mat'), 'meta');

%% 4. Receiver: reload, decrypt, verify
Crx = imread(fullfile(outDir, 'cipher.png'));
rx = load(fullfile(outDir, 'cipher_meta.mat'));
tic; R = decryptImage(Crx, rx.meta, key); tDec = toc;   % raises an error if altered
imwrite(R, fullfile(outDir, 'decrypted.png'));
fprintf('Decrypted image identical to the original: %d\n', isequal(R, P));
fprintf('Encryption %.3f s, decryption %.3f s\n', tEnc, tDec);

%% 5. A wrong key, or any alteration, is detected
badKey = key; badKey(1) = bitxor(badKey(1), uint8(1));
try
    decryptImage(Crx, rx.meta, badKey);
catch err
    fprintf('Key differing in one bit: %s\n', err.message);
end

%% 6. Metrics of the cipher-image
m = imageMetrics(C);
Q = P; Q(1) = bitxor(Q(1), uint8(1));
d = differentialMetrics(C, encryptImage(Q, key, meta.nonce));
fprintf('Entropy %.5f bit/pixel, local entropy %.5f\n', m.entropy, m.localEntropy);
fprintf('Histogram chi-square %.1f (p = %.3f)\n', m.chi2, m.chi2p);
fprintf('Adjacent correlation H %+.4f, V %+.4f, D %+.4f\n', m.corr);
fprintf('NPCR %.4f %% (accept if >= %.4f)\n', d.npcr, d.npcrMin);
fprintf('UACI %.4f %% (accept within [%.4f, %.4f])\n', d.uaci, d.uaciRange);

%% 7. Figure
show = {P, 'Original'; C, 'Cipher-image'; R, 'Decrypted'};
figure('Name', 'Hybrid image cipher', 'Color', 'w', 'Position', [100 100 1100 640]);
for i = 1:3
    subplot(2, 3, i);
    image(show{i, 1}); axis image off;
    if size(show{i, 1}, 3) == 1, colormap(gray(256)); end
    title(show{i, 2});
    subplot(2, 3, i + 3);
    bar(0:255, accumarray(double(show{i, 1}(:)) + 1, 1, [256 1]), 1);
    xlim([0 255]); xlabel('Pixel value'); ylabel('Count');
end
