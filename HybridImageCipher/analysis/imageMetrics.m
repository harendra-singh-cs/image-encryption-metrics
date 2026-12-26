function m = imageMetrics(I)
%IMAGEMETRICS  Statistical metrics of an 8-bit image (all colour planes pooled).
%   m.entropy        global Shannon entropy, bits per pixel (ideal: 8)
%   m.chi2, m.chi2p  histogram uniformity statistic (255 d.o.f.) and its p-value
%   m.localEntropy   mean entropy of 30 random non-overlapping 44 x 44 blocks
%   m.localOk        true if localEntropy lies in the 95 % interval for random data
%   m.corr           adjacent-pixel correlation [horizontal, vertical, diagonal],
%                    computed over ALL adjacent pairs, not over a random sample
%
%   Interval for the local entropy: mean 7.902469317 and standard deviation 0.008694226
%   of one block (both exact, see local_entropy_exact.py), divided by sqrt(30) for the
%   30 blocks of a grey image and by sqrt(90) for the 3 x 30 of a colour image. This is
%   wider than an interval often quoted in the literature, which truly random images fail
%   far more often than its nominal level allows.

    n = numel(I);
    h = accumarray(double(I(:)) + 1, 1, [256 1]);
    m.entropy = entropyOf(h);
    m.chi2 = sum((h - n / 256) .^ 2) / (n / 256);
    m.chi2p = gammainc(m.chi2 / 2, 255 / 2, 'upper');

    B = 44; k = 30;
    gr = floor(size(I, 1) / B); gc = floor(size(I, 2) / B);
    if gr * gc >= k
        pick = randperm(gr * gc, k);
        e = zeros(k, size(I, 3));
        for j = 1:k
            [r, c] = ind2sub([gr gc], pick(j));
            for p = 1:size(I, 3)
                b = I((r-1)*B+1:r*B, (c-1)*B+1:c*B, p);
                e(j, p) = entropyOf(accumarray(double(b(:)) + 1, 1, [256 1]));
            end
        end
        m.localEntropy = mean(e(:));
        m.localOk = abs(m.localEntropy - 7.902469316647) < 1.959963985 * 0.008694225842 / sqrt(numel(e));
    else
        m.localEntropy = NaN;
        m.localOk = false;
    end

    D = double(I);
    m.corr = [corrOf(D(:, 1:end-1, :), D(:, 2:end, :)), ...
              corrOf(D(1:end-1, :, :), D(2:end, :, :)), ...
              corrOf(D(1:end-1, 1:end-1, :), D(2:end, 2:end, :))];
end

function e = entropyOf(h)
    p = h(h > 0) / sum(h);
    e = -sum(p .* log2(p));
end

function r = corrOf(a, b)
    a = a(:) - mean(a(:));
    b = b(:) - mean(b(:));
    s = sqrt(sum(a .^ 2) * sum(b .^ 2));
    if s == 0
        r = NaN;                    % undefined for a constant image
    else
        r = sum(a .* b) / s;
    end
end
