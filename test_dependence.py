"""How dependent are the seven acceptance decisions of one generator, and does it matter for the
number of out-of-range counts (Section VI-B)? Simulates pairs of uniform random images with
test_dependence.c. Needs gcc, numpy, scipy.   python3 test_dependence.py [pairs in thousands]"""
import os, subprocess, sys, tempfile
import numpy as np
from scipy.stats import binom, norm

here = os.path.dirname(os.path.abspath(__file__))
pairs = 1000 * int(sys.argv[1]) if len(sys.argv) > 1 else 100000
with tempfile.TemporaryDirectory() as d:
    exe = os.path.join(d, "t")
    subprocess.run(["gcc", "-O3", "-march=native", "-o", exe, os.path.join(here, "test_dependence.c"), "-lm"], check=True)
    out = [os.path.join(d, "o%d.bin" % i) for i in (0, 1)]
    run = [subprocess.Popen([exe, str(20261225 + i), str(pairs // 2), out[i]]) for i in (0, 1)]
    assert all(p.wait() == 0 for p in run)
    v = np.vstack([np.fromfile(o).reshape(-1, 7) for o in out])

z, mu, sd = norm.isf(0.025), 7.902469316647, 0.008694225842
m = np.array([512 * 511, 512 * 511, 511 * 511])
ok = np.column_stack([v[:, 0] <= 293.24783, np.abs(v[:, 1:4]) * np.sqrt(m) <= z, v[:, 4] >= 99.5893,
                      (v[:, 5] >= 33.3730) & (v[:, 5] <= 33.5541), np.abs(v[:, 6] - mu) <= z * sd / 30 ** .5])
R = np.corrcoef(ok.T)
off = np.abs(R[np.triu_indices(7, 1)])
print("%d pairs; accepted: %s" % (len(v), " ".join("%.4f" % a for a in ok.mean(0))))
q = v[:, 6]
print("local entropy inside the interval quoted in the literature: %.1f %% (5 %% level), %.1f %% (0.1 %% level)"
      % (100 * ((q >= 7.901901305) & (q <= 7.903037329)).mean(), 100 * ((q >= 7.901515698) & (q <= 7.903422936)).mean()))
print("largest correlation of two decisions %.4f (standard error %.4f)" % (off.max(), len(v) ** -.5))

g, n, reps = np.random.default_rng(1), 1000, 100000
def outside(R):
    """counts outside 936..963 among 6 x 7 cells, without NPCR and UACI of Textbook"""
    L, total = np.linalg.cholesky(R), np.zeros(reps, int)
    for k in range(6):
        c = binom.ppf(norm.cdf(g.standard_normal((reps, 7)) @ L.T), n, 0.95)
        o = (c < 936) | (c > 963)
        if k == 5:
            o[:, 4:6] = False
        total += o.sum(1)
    return total.mean(), (total >= 3).mean()
for name, r in (("independent", np.eye(7)), ("measured correlations", R), ("0.1 for every pair", np.full((7, 7), .1) + .9 * np.eye(7))):
    print("%-22s mean %.3f, three or more %.3f" % ((name,) + outside(r)))
