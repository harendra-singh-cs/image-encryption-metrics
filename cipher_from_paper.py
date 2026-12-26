"""Encryption written only from the text of the paper (Section III), in pure Python and numpy,
independently of hic.c and of the MATLAB code. Compares the reference vectors of the Appendix.
    python3 cipher_from_paper.py"""
import hashlib, hmac
import numpy as np

H = lambda k, m: hmac.new(k, m, hashlib.sha256).digest()


def chacha20(key, nbytes):                       # RFC 8439, zero nonce, block counter from 0
    nb = -(-nbytes // 64)
    s = np.zeros((16, nb), np.uint32)
    s[:4] = np.array([1634760805, 857760878, 2036477234, 1797285236], np.uint32)[:, None]
    s[4:12] = np.frombuffer(key, "<u4")[:, None]
    s[12] = np.arange(nb, dtype=np.uint32)
    z = s.copy()
    rot = lambda a, n: (a << np.uint32(n)) | (a >> np.uint32(32 - n))
    for _ in range(10):
        for a, b, c, d in ((0, 4, 8, 12), (1, 5, 9, 13), (2, 6, 10, 14), (3, 7, 11, 15),
                           (0, 5, 10, 15), (1, 6, 11, 12), (2, 7, 8, 13), (3, 4, 9, 14)):
            z[a] += z[b]; z[d] = rot(z[d] ^ z[a], 16); z[c] += z[d]; z[b] = rot(z[b] ^ z[c], 12)
            z[a] += z[b]; z[d] = rot(z[d] ^ z[a], 8); z[c] += z[d]; z[b] = rot(z[b] ^ z[c], 7)
    return (z + s).T.astype("<u4").tobytes()[:nbytes]


def lattice(k_l, nbytes):                        # Eqs. (3) to (6), integers only
    L, h = 512, 256
    u = np.uint64
    seed = np.frombuffer(chacha20(k_l, 16 * L), "<u4").reshape(4, L).astype(u)
    M = u(2 ** 32 - 1)
    x, c = seed[0].copy(), seed[1].copy()
    w, P = seed[2] // u(2) * u(2) + u(1), u(2 ** 18) + seed[3] % u(2 ** 19)
    f = lambda y: np.where(y < (P << u(12)), (y << u(20)) // P, ((M - y) << u(20)) // (u(2 ** 20) - P))
    j, i, out = np.arange(1, h + 1), np.arange(1, L + 1), []
    for t in range(64 + -(-nbytes // 1024)):
        c = (c + w) & M
        y = f(f((x + c) & M))
        top = (y[:h] + y[h:]) & M
        x = np.concatenate([top, (y[h:] + top[(j - 1 + 2 ** (t % 8)) % h]) & M])
        if t >= 64:
            out.append(((x % u(65536)) ^ (x[(i - 1 + L // 4) % L] >> u(16))).astype("<u2"))
    return np.concatenate(out).tobytes()[:nbytes]


def aes_sbox():
    e, v = [], 1
    for _ in range(255):
        e.append(v)
        t = v << 1
        v ^= t ^ 0x11B if t > 255 else t
    log = {a: k for k, a in enumerate(e)}
    S = []
    for a in range(256):
        r = q = 0 if a == 0 else e[(255 - log[a]) % 255]
        for _ in range(4):
            q = ((q << 1) | (q >> 7)) & 255
            r ^= q
        S.append(r ^ 0x63)
    return np.array(S, np.uint8)


S = aes_sbox()


def encrypt(P, K, N):
    M, Nc, c = P.shape[0], P.shape[1], 1 if P.ndim == 2 else 3
    n, W, v = M * Nc * c, Nc * c, P.flatten("F")
    label = b"HybridImageCipher-v1"
    Km, Ke, b = H(K, label + b" mac"), H(K, label + b" enc"), v.tobytes()
    leaves = b"".join(hashlib.sha256(b"\0" + b[k:k + 4096]).digest() for k in range(0, n, 4096))
    T = H(Km, b"\1" + label + np.array([M, Nc, c], "<u4").tobytes() + N + leaves)
    s = lattice(H(Ke, b"\1" + T), 8 * n)
    order = np.argsort(np.frombuffer(s[:4 * n], "<u4"), kind="stable")
    Z = np.frombuffer(s[4 * n:], np.uint8).reshape(4, W, M).transpose(0, 2, 1)
    X = v[order].reshape(W, M).T
    for k in range(4):                           # rows, columns, rows, columns
        A, z = (X, Z[k]) if k % 2 == 0 else (X.T, Z[k].T)
        Y, prev = np.empty_like(A), A[-1]
        for r in range(A.shape[0]):
            prev = S[(A[r] + z[r]) ^ prev]
            Y[r] = prev
        X = Y if k % 2 == 0 else Y.T
    mask = np.frombuffer(chacha20(H(Ke, b"\2" + T), n), np.uint8)
    return (X.flatten("F") ^ mask).tobytes(), T


if __name__ == "__main__":
    r, s = np.mgrid[0:512, 0:512]
    g = ((r * s // 64 + 3 * r + 5 * s) % 256).astype(np.uint8)
    K, N = bytes(range(32)), bytes(range(240, 256))
    want = {"grey": (g, "f301c3c56f26512374f8d1528aec292aac01905f577efdaf6e3fd563cd03b04a",
                     "2f97c25e328dbe60176ed143c5126f59f050bcb9bd37acd72e6a451b26bedaf2"),
            "colour": (np.dstack([g, g.T, 255 - g]), "b2479db6bf96fdc8d66457609a5b9c984932a7c4a8711c5c26a02ceead99edc8",
                       "e74945130c965286633c46cae9d39ad32a49f7e995cd5de4ea58a3a8b5b20a98")}
    for name, (img, tag, digest) in want.items():
        C, T = encrypt(img, K, N)
        print("%-6s tag as printed in the Appendix: %s; cipher-image: %s"
              % (name, T.hex() == tag, hashlib.sha256(C).hexdigest() == digest))
