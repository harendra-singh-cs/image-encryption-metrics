function d = differentialMetrics(C1, C2)
%DIFFERENTIALMETRICS  NPCR and UACI (percent) with their acceptance limits.
%   d.npcr, d.uaci         measured values
%   d.npcrMin              one-sided 5 % critical value: accept if npcr >= npcrMin
%   d.uaciRange            two-sided 5 % limits for uaci
%   d.npcrOk, d.uaciOk     acceptance decisions
%   The limits are computed for independent uniform images of the same size, as in
%   Wu, Noonan and Agaian (2011). For 512 x 512: 99.5893 % and [33.3730, 33.5541] %.

    n = numel(C1);
    delta = abs(double(C1(:)) - double(C2(:)));
    d.npcr = 100 * mean(delta > 0);
    d.uaci = 100 * mean(delta) / 255;

    p = 255 / 256;
    d.npcrMin = 100 * (p - 1.644853627 * sqrt(p * (1 - p) / n));
    [a, b] = meshgrid(0:255, 0:255);
    u = abs(a(:) - b(:)) / 255;
    half = 1.959963985 * sqrt((mean(u .^ 2) - mean(u) ^ 2) / n);
    d.uaciRange = 100 * [mean(u) - half, mean(u) + half];
    d.npcrOk = d.npcr >= d.npcrMin;
    d.uaciOk = d.uaci >= d.uaciRange(1) && d.uaci <= d.uaciRange(2);
end
