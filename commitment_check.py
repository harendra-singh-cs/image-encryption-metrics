"""Tests two statements of Section IV on a scaled-down copy of the scheme in which collisions are
easy to find: SHA-256 truncated to one byte, 1-byte keys, 4-byte HMAC blocks, 4-byte chunks.
 (1) Lemma 2: equal tag inputs of different (nonce, image) pairs give a chunk collision.
 (2) Proposition 1: the five-case algorithm turns any two valid triples into a hash collision.
Then checks the byte layout of the tag input on the real scheme.   python3 commitment_check.py"""
import collections, hashlib, os, random, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

BLOCK, CHUNK, LABEL = 4, 4, b"mac"
h = lambda m: hashlib.sha256(m).digest()[:1]
pad = lambda k, c: bytes(b ^ c for b in k + bytes(BLOCK - len(k)))
mac = lambda k, m: h(pad(k, 0x5C) + h(pad(k, 0x36) + m))


def chunks(P):
    return [P[2][i:i + CHUNK] for i in range(0, len(P[2]), CHUNK)]


def x(N, P):                                  # P = (M, Nc, samples)
    return b"\x01" + bytes([P[0], P[1]]) + N + b"".join(h(b"\0" + b) for b in chunks(P))


def lemma(P, Q):
    for a, b in zip(chunks(P), chunks(Q)):
        if a != b:
            return b"\0" + a, b"\0" + b


def extract(t, u):
    (K, N, P), (K2, N2, P2) = t, u
    Km, Km2, X, X2 = mac(K, LABEL), mac(K2, LABEL), x(N, P), x(N2, P2)
    a, a2 = h(pad(Km, 0x36) + X), h(pad(Km2, 0x36) + X2)
    if Km != Km2:
        return 1, pad(Km, 0x5C) + a, pad(Km2, 0x5C) + a2
    if K != K2:
        return 2, pad(K, 0x5C) + h(pad(K, 0x36) + LABEL), pad(K2, 0x5C) + h(pad(K2, 0x36) + LABEL)
    if a != a2:
        return 3, pad(Km, 0x5C) + a, pad(Km, 0x5C) + a2
    if X != X2:
        return 4, pad(Km, 0x36) + X, pad(Km, 0x36) + X2
    return (5,) + lemma(P, P2)


def image(r, dims):
    M, Nc = r.choice(dims)
    return M, Nc, bytes(r.randrange(256) for _ in range(M * Nc))


if __name__ == "__main__":
    r = random.Random(1)
    cases, equal = collections.Counter(), 0
    for run in range(400):
        dims, keys = [(2, 2), (2, 3), (3, 2)], [bytes([r.randrange(256)]) for _ in range(6)]
        if run % 2:                           # few keys, nonces and sizes: more pairs that share an input
            dims, keys = [(2, 2)], keys[:1] * 2
        by_tag = collections.defaultdict(set)
        for _ in range(1500):
            t = (r.choice(keys), bytes([r.randrange(2)]), image(r, dims))
            by_tag[mac(mac(t[0], LABEL), x(t[1], t[2]))].add(t)
        for group in by_tag.values():
            g = sorted(group)[:12]
            for i in range(len(g)):
                for j in range(i):
                    c, m1, m2 = extract(g[i], g[j])
                    assert m1 != m2 and h(m1) == h(m2), (c, g[i], g[j])
                    cases[c] += 1
                    equal += c == 5
    print("pairs of valid triples: %d; every one gave a collision" % sum(cases.values()))
    print("by case:", dict(sorted(cases.items())))

    # the real layout, against hashlib and the implementation written from the paper
    import numpy as np
    from cipher_from_paper import H, encrypt
    for shape in ((512, 512), (37, 53), (2, 2), (64, 64), (33, 47, 3)):
        P = np.random.default_rng(5).integers(0, 256, shape, dtype=np.uint8)
        K, N, v = bytes(range(32)), bytes(range(240, 256)), P.flatten("F").tobytes()
        M, Nc, c = shape[0], shape[1], shape[2] if len(shape) == 3 else 1
        n, s = M * Nc * c, -(-M * Nc * c // 4096)
        y = bytearray(49 + 32 * s)
        y[0:1], y[1:21], y[21:25], y[25:29], y[29:33], y[33:49] = (b"\1", b"HybridImageCipher-v1", M.to_bytes(4, "little"),
                                                                  Nc.to_bytes(4, "little"), c.to_bytes(4, "little"), N)
        size = [4096] * (s - 1) + [n - 4096 * (s - 1)]
        for j in range(s):
            b = v[4096 * j:4096 * j + size[j]]
            assert len(b) == size[j] > 0
            y[49 + 32 * j:81 + 32 * j] = hashlib.sha256(b"\0" + b).digest()
        assert encrypt(P, K, N)[1] == H(H(K, b"HybridImageCipher-v1 mac"), bytes(y))
    print("byte positions of the tag input as stated in Section III-B: correct for 5 image sizes")
