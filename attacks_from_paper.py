"""The three weak ciphers and the attacks on them in Python, following Appendix B of the paper
and separate from the MATLAB code. Encrypts the grey reference image, compares the SHA-256
values of the cipher-images with those printed in the paper, breaks the ciphers without the
key, and compares the recovered image with the original. Takes one to two minutes.
    python3 attacks_from_paper.py"""
import hashlib, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cipher_from_paper import chacha20

sha = lambda b: hashlib.sha256(b).digest()


# ---------------------------------------------------------------- the weak ciphers ------
def phi(v, mu, n):                               # logistic map, first 1000 values left out
    for _ in range(1000):
        v = mu * v * (1 - v)
    out = []
    for _ in range(n):
        v = mu * v * (1 - v)
        out.append(v)
    return np.array(out)


def tables(a, b, n):                             # permutation and key stream from two maps
    pi = np.argsort(phi(*a, n), kind="stable")
    theta = np.floor(phi(*b, n) * 1e14).astype(np.int64) % 256
    return pi, theta


def running_sums(p, pi, theta):                  # p: samples in column-major order
    a = np.cumsum(p.astype(np.int64)[pi] + theta) % 256
    return (np.cumsum((a + theta[::-1])[::-1]) % 256)[::-1].astype(np.uint8)


def textbook(key, n):
    k = np.frombuffer(key, "<u4").astype(float) / 2 ** 32
    t = tables((0.1 + 0.8 * k[0], 3.99999), (0.1 + 0.8 * k[1], 3.99998), n)
    return lambda p: running_sums(p, *t)


def fold(p):                                     # first four bytes of MD5, folded by XOR
    d = hashlib.md5(p.tobytes()).digest()
    return d[0] ^ d[1] ^ d[2] ^ d[3]


def linked256(key, n):
    k = np.frombuffer(key, "<u4").astype(float)
    u = (k[0::2] + k[1::2] / 2 ** 32) / 2 ** 32
    cache = {}

    def encrypt(p):
        h = fold(p)
        if h not in cache:
            cache[h] = tables((0.1 + 0.8 * ((u[0] + h / 256) % 1), 3.99 + 0.0099 * u[1]),
                              (0.1 + 0.8 * ((u[2] + h / 256) % 1), 3.99 + 0.0099 * u[3]), n)
        return running_sums(p, *cache[h])
    return encrypt


def digest(p):                                   # public, sent with the cipher-image
    b = p.tobytes()
    return sha(b"".join(sha(b[i:i + 4096]) for i in range(0, len(b), 4096)))


def weak16(secret, p):
    d = digest(p)
    return p ^ np.frombuffer(chacha20(sha(d + secret.to_bytes(2, "little")), p.size), np.uint8), d


# ---------------------------------------------------------------- the attacks -----------
def undo(C, C0):
    """Permuted plain-image from a cipher-image C and that of the zero image, same tables."""
    E = np.append(C.astype(np.int64) - C0, 0)
    x = np.append(0, E[:-1] - E[1:])
    return (x[1:] - x[:-1]) % 256


def digits(n):
    i = np.arange(n)
    return [np.zeros(n, np.uint8)] + [(i // 256 ** d % 256).astype(np.uint8) for d in range(3)]


def break_textbook(oracle, C):
    q = [oracle(p) for p in digits(C.size)]
    index = sum(undo(q[d + 1], q[0]) * 256 ** d for d in range(3))
    P = np.empty_like(C)
    P[index] = undo(C, q[0])
    return P, len(q)


def adjust(p, zero=None):
    """For each folded digest, values of the first two samples that give it."""
    p, v = p.copy(), {}
    for a in range(255, -1, -1):
        for b in range(256):
            p[:2] = a, b
            h = fold(p)
            if h in v:
                continue
            if zero is not None:                 # third digit of both above all true ones
                e = [(a - int(zero[h][0])) % 256, (b - int(zero[h][1])) % 256]
                if min(e) < 16 or e[0] == e[1]:
                    continue
            v[h] = (a, b)
            if len(v) == 256:
                return v
    raise RuntimeError("not all digest values reached")


def break_linked(oracle, C):
    n, base = C.size, digits(C.size)
    v = [adjust(base[0]), adjust(base[1]), adjust(base[2])]
    v.append(adjust(base[3], v[0]))
    best, P, queries = np.inf, None, 0
    for h in range(256):
        q, img = [], []
        for d in range(4):
            p = base[d].copy(); p[:2] = v[d][h]
            q.append(oracle(p)); img.append(p[:2].astype(np.int64)); queries += 1
        index = sum(undo(q[d + 1], q[0]) * 256 ** d for d in range(3))
        for s in (0, 1):                         # the two adjusted samples show false indices
            false = sum(((img[d + 1][s] - img[0][s]) % 256) * 256 ** d for d in range(3))
            index[index == false] = s
        X = np.empty_like(C)
        X[index] = undo(C, q[0])
        X[:2] = (X[:2].astype(np.int64) + img[0]) % 256
        rough = np.abs(np.diff(X[:4096].astype(int))).mean()
        if fold(X) == h and rough < best:
            best, P = rough, X
    return P, queries


def break_weak16(C, d):
    keys = b"".join(sha(d + i.to_bytes(2, "little")) for i in range(65536))
    first = np.empty((65536, 256), np.uint8)
    for i in range(65536):                       # one key at a time; slow but plain
        first[i] = np.frombuffer(chacha20(keys[32 * i:32 * i + 32], 256), np.uint8)
    rough = np.abs(np.diff((first ^ C[:256]).astype(int), axis=1)).mean(1)
    for tried, i in enumerate(np.argsort(rough, kind="stable")[:200], 1):
        P = C ^ np.frombuffer(chacha20(keys[32 * i:32 * i + 32], C.size), np.uint8)
        if digest(P) == d:
            return P, int(i), tried
    return None, None, 200


if __name__ == "__main__":
    r, s = np.mgrid[0:512, 0:512]
    P = ((r * s // 64 + 3 * r + 5 * s) % 256).astype(np.uint8).flatten("F")
    key, n = bytes(range(32)), P.size
    print("plain-image             SHA-256", sha(P.tobytes()).hex())

    want = {"Textbook": "e263d7141fc28f2a3f43acfb88a94a1bf320b426927056c77ce9c7866b066e4f",
            "Linked-256": "9c318b45e726ec38b6c171dfab41a57dd511e792b20822b560c43766d9901877",
            "Weak-16": "162227fe61ca265109448f050587b66f68e82cb1c9dd5eab7b327d30b901dab2"}

    def report(name, C, R, note, t):
        c, ok = sha(C.tobytes()).hex(), R is not None and np.array_equal(R, P)
        print("%-11s cipher-image SHA-256 %s\n%-11s recovered    SHA-256 %s"
              % (name, c, "", sha(R.tobytes()).hex() if R is not None else "none"))
        print("%-11s as printed in Appendix B: %s; image recovered: %s; %s; %.0f s"
              % ("", c == want[name], ok, note, time.time() - t))

    f = textbook(key, n); C = f(P); t = time.time()
    R, q = break_textbook(f, C)
    report("Textbook", C, R, "%d chosen images" % q, t)

    f = linked256(key, n); C = f(P); t = time.time()
    R, q = break_linked(f, C)
    report("Linked-256", C, R, "%d chosen images" % q, t)

    C, d = weak16(40000, P); t = time.time()
    R, found, tried = break_weak16(C, d)
    report("Weak-16", C, R, "no query, secret %d found at rank %d" % (found, tried), t)
