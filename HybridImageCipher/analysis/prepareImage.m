function P = prepareImage(file, n)
%PREPAREIMAGE  Read an image file and return it as uint8, n-by-n (grey) or n-by-n-by-3.
%   Handles indexed, logical and 16-bit files. An image of another size is resampled
%   bilinearly after block averaging; no toolbox is needed.

    [I, map] = imread(file);
    if ~isempty(map)
        I = uint8(round(255 * reshape(map(double(I(:)) + 1, :), size(I, 1), size(I, 2), 3)));
        if isequal(I(:, :, 1), I(:, :, 2), I(:, :, 3)), I = I(:, :, 1); end
    end
    if islogical(I)
        I = uint8(I) * 255;
    elseif isa(I, 'uint16')
        I = uint8(floor(double(I) / 256));
    end
    assert(isa(I, 'uint8'), 'prepareImage:type', 'Unsupported pixel type %s.', class(I));
    if size(I, 3) > 3, I = I(:, :, 1:3); end
    if size(I, 3) == 2, I = I(:, :, 1); end

    if size(I, 1) ~= n || size(I, 2) ~= n
        fprintf('Resampling %d x %d to %d x %d before encryption.\n', size(I, 1), size(I, 2), n, n);
        P = zeros(n, n, size(I, 3), 'uint8');
        for k = 1:size(I, 3)
            P(:, :, k) = uint8(resample2(double(I(:, :, k)), n));
        end
    else
        P = I;
    end
end

function Y = resample2(X, n)
    f = max(1, floor(min(size(X)) / n));            % average f-by-f blocks when shrinking
    if f > 1
        r = floor(size(X, 1) / f); c = floor(size(X, 2) / f);
        T = reshape(X(1:r*f, 1:c*f), f, r, f, c);
        Y = zeros(r, c);
        for i = 1:f
            for j = 1:f
                Y = Y + reshape(T(i, :, j, :), r, c);
            end
        end
        X = Y / f ^ 2;
    end
    rq = min(max(((1:n) - 0.5) * size(X, 1) / n + 0.5, 1), size(X, 1));
    cq = min(max(((1:n) - 0.5) * size(X, 2) / n + 0.5, 1), size(X, 2));
    [cg, rg] = meshgrid(cq, rq);
    Y = interp2(X, cg, rg, 'linear');
end
