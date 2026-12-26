"""Compiled encryption time against image size, and by stage (Fig. 4b and c).
    gcc -O3 -march=native -ffp-contract=off -shared -fPIC -o libhic.so hic.c -lcrypto
    python3 scaling.py [repetitions]"""
import ctypes as ct, os, sys, time
import numpy as np
from cryptography.hazmat.primitives.ciphers.aead import AESGCMSIV
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from benchmark import B, U, KEY, L, NONCE

L.hic_stages.argtypes = [B, U, U, U, B, B, B, ct.POINTER(ct.c_double)]
L.hic_stages.restype = None
reps, siv = int(sys.argv[1]) if len(sys.argv) > 1 else 101, AESGCMSIV(KEY)
print("grey images, medians in ms\n  side   Proposed  No chaos  AES-256-GCM-SIV  Proposed/No chaos")
for side in (128, 256, 512, 1024, 2048):
    r, s = np.mgrid[0:side, 0:side]
    p = ((r * s // 64 + 3 * r + 5 * s) % 256).astype(np.uint8).ravel(order="F").tobytes()
    out, tag = ct.create_string_buffer(len(p)), ct.create_string_buffer(32)
    calls = (lambda: L.hic_encrypt(p, side, side, 1, KEY, NONCE, out, tag, 0),
             lambda: L.std_encrypt(p, side, side, 1, KEY, NONCE, out, tag),
             lambda: siv.encrypt(NONCE[:12], p, None))
    n = reps if side < 2048 else max(5, reps * 2 // 5)
    t = np.empty((n + 3, 3))
    for i in range(n + 3):                       # interleaved; the first three are discarded
        for k, f in enumerate(calls):
            a = time.perf_counter(); f(); t[i, k] = time.perf_counter() - a
    a, b, c = 1e3 * np.median(t[3:], 0)
    print("%6d %10.3f %9.4f %16.4f %18.1f" % (side, a, b, c, a / b))
    if side == 512:
        sec, st = (ct.c_double * 5)(), []
        for _ in range(reps):
            L.hic_stages(p, side, side, 1, KEY, NONCE, out, sec)
            st.append(list(sec))
        st = np.median(st, 0)
print("share of time at 512 x 512: " + ", ".join("%s %.0f %%" % (n, 100 * v / st.sum()) for n, v in
      zip(("tag and keys", "lattice", "sorting and permuting", "diffusion", "mask"), st)))
