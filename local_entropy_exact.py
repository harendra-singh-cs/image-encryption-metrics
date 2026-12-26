"""Exact mean and standard deviation of the entropy of a block of n uniform bytes, and the
5 % interval for the mean of k blocks. Reproduces the audit in the paper; needs scipy."""
import sys
import math
import numpy as np
from scipy.stats import binom, norm


def block(n, L=256):
    q = 1 / L
    K = min(n, int(n * q + 40 * math.sqrt(n * q) + 60))
    k = np.arange(K + 1)
    g = np.where(k > 0, -(k / n) * np.log2(np.maximum(k, 1) / n), 0.0)
    p = binom.pmf(k, n, q)
    m, m2 = (p * g).sum(), (p * g * g).sum()
    # second cell given the first: binomial(n - a, q / (1 - q))
    cross = sum(p[a] * g[a] * (binom.pmf(k, n - a, q / (1 - q)) * g).sum() for a in range(K + 1))
    return L * m, math.sqrt(L * m2 + L * (L - 1) * cross - (L * m) ** 2)


if __name__ == "__main__":
    print("16 x 16: %.10f %.10f" % block(256), "(preprint, Table 1: 7.1749663525 0.0524379986)")
    mu, sd = block(1936); z = norm.isf(0.025); k = 30
    print("44 x 44: %.9f %.9f" % (mu, sd))
    print("correct interval  [%.6f, %.6f]" % (mu - z * sd / k ** .5, mu + z * sd / k ** .5))
    print("  colour, 90 blocks [%.6f, %.6f]" % (mu - z * sd / 90 ** .5, mu + z * sd / 90 ** .5))
    print("divided by k      [%.9f, %.9f]" % (mu - z * sd / k, mu + z * sd / k))
    print("quoted            [7.901901305, 7.903037329]")
    y = norm.isf(0.0005)
    print("0.1 %%, divided by k [%.9f, %.9f]" % (mu - y * sd / k, mu + y * sd / k))
    print("quoted              [7.901515698, 7.903422936]")
    s = sd / k ** .5
    print("random images inside the quoted interval: %.4f"
          % (norm.cdf((7.903037329 - mu) / s) - norm.cdf((7.901901305 - mu) / s)))

    if sys.argv[1:] == ["table"]:
        # What Table 4 of Wu et al., Information Sciences 222 (2013), prints, and what its Eq. (27) gives
        for name, m, d in (("binary, blocks of 2", 0.5, 0.5), ("8 bits, blocks of 1936", mu, sd)):
            print("\n%s: mu -+ z sigma/k, as printed there | mu -+ z sigma/sqrt(k), as its Eq. (27) says" % name)
            for k in range(30, 151, 10):
                for a in (0.05, 0.01, 0.001):
                    w = norm.isf(a / 2) * d
                    print("k = %3d, alpha = %-5g  %.9f %.9f | %.9f %.9f"
                          % (k, a, m - w / k, m + w / k, m - w / k ** .5, m + w / k ** .5))
