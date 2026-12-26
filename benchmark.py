"""Checks hic.c against the MATLAB reference vectors, then reproduces the compiled
benchmark (Table IV, Fig. 4b), the tie counts and the damage bound of the paper.

    gcc -O3 -march=native -ffp-contract=off -shared -fPIC -o libhic.so hic.c -lcrypto
    python3 benchmark.py [repetitions]          needs numpy and cryptography >= 44
"""
import ctypes as ct, hashlib, pathlib, sys, time
import numpy as np
from cryptography.hazmat.primitives.ciphers.aead import AESGCM, AESGCMSIV

L = ct.CDLL(str(pathlib.Path(__file__).resolve().parent / "libhic.so"))
B, U = ct.c_char_p, ct.c_uint32
L.hic_encrypt.argtypes = [B, U, U, U, B, B, B, B, ct.c_int]
L.hic_decrypt.argtypes = [B, U, U, U, B, B, B, B, ct.c_int]
L.std_encrypt.argtypes = L.std_decrypt.argtypes = [B, U, U, U, B, B, B, B]
L.hic_ties.argtypes = [B, B, ct.c_size_t]; L.hic_ties.restype = ct.c_size_t
L.hic_subkeys.argtypes = [B, B, B]
KEY, NONCE = bytes(range(32)), bytes(range(240, 256))
col = lambda a: a.ravel(order="F").tobytes()                 # column-major samples
shape = lambda a: (a.shape[0], a.shape[1], 1 if a.ndim == 2 else a.shape[2])


def encrypt(img, reverse_ties=0):
    c, tag = ct.create_string_buffer(img.size), ct.create_string_buffer(32)
    assert L.hic_encrypt(col(img), *shape(img), KEY, NONCE, c, tag, reverse_ties) == 0
    return c.raw, tag.raw


def decrypt(c, dims, tag, verify=1):
    p = ct.create_string_buffer(len(c))
    ok = L.hic_decrypt(c, *dims, KEY, NONCE, tag, p, verify)
    return ok, p.raw


def main(reps):
    r, s = np.mgrid[0:512, 0:512]
    grey = ((r * s // 64 + 3 * r + 5 * s) % 256).astype(np.uint8)
    colour = np.stack([grey, grey.T, 255 - grey], 2)
    want = {"grey": ("f301c3c56f26512374f8d1528aec292aac01905f577efdaf6e3fd563cd03b04a",
                     "2f97c25e328dbe60176ed143c5126f59f050bcb9bd37acd72e6a451b26bedaf2"),
            "colour": ("b2479db6bf96fdc8d66457609a5b9c984932a7c4a8711c5c26a02ceead99edc8",
                       "e74945130c965286633c46cae9d39ad32a49f7e995cd5de4ea58a3a8b5b20a98")}
    km, ke = ct.create_string_buffer(32), ct.create_string_buffer(32)
    L.hic_subkeys(KEY, km, ke)
    for name, img in (("grey", grey), ("colour", colour)):
        c, tag = encrypt(img)
        assert (tag.hex(), hashlib.sha256(c).hexdigest()) == want[name], name
        assert decrypt(c, shape(img), tag) == (1, col(img))
        d, tag2 = encrypt(img, reverse_ties=1)
        print(f"{name}: reference vector reproduced; {L.hic_ties(ke.raw, tag, img.size)} ties; "
              f"other tie order accepted by the decoder: {bool(decrypt(d, shape(img), tag2)[0])}")

    out, tag = ct.create_string_buffer(3 << 18), ct.create_string_buffer(32)
    for name, img in (("grey", grey), ("colour", colour)):
        p, dims = col(img), shape(img)
        c, t = encrypt(img)
        siv, gcm = AESGCMSIV(KEY), AESGCM(KEY)
        v = siv.encrypt(NONCE[:12], p, None)
        L.std_encrypt(p, *dims, KEY, NONCE, out, tag)
        d, u = out.raw[:len(p)], tag.raw
        calls = {"Proposed, encryption": lambda: L.hic_encrypt(p, *dims, KEY, NONCE, out, tag, 0),
                 "Proposed, decryption": lambda: L.hic_decrypt(c, *dims, KEY, NONCE, t, out, 1),
                 "No chaos, encryption": lambda: L.std_encrypt(p, *dims, KEY, NONCE, out, tag),
                 "No chaos, decryption": lambda: L.std_decrypt(d, *dims, KEY, NONCE, u, out),
                 "AES-256-GCM-SIV, encryption": lambda: siv.encrypt(NONCE[:12], p, None),
                 "AES-256-GCM-SIV, decryption": lambda: siv.decrypt(NONCE[:12], v, None),
                 "AES-256-GCM, encryption": lambda: gcm.encrypt(NONCE[:12], p, None)}
        times = {k: [] for k in calls}
        for i in range(reps + 5):                            # interleaved; first five discarded
            for k, f in calls.items():
                a = time.perf_counter(); f(); b = time.perf_counter()
                if i >= 5: times[k].append(b - a)
        print(f"\n{name}, {len(p)} bytes, medians of {reps}")
        for k, x in times.items():
            print(f"  {k:30s}{1e3 * np.median(x):9.4f} ms {len(p) / np.median(x) / 1e6:9.1f} MB/s")

    small = grey[100:132, 200:240]
    c, t = encrypt(small); p = np.frombuffer(col(small), np.uint8); hurt = np.zeros((1280, 255), int)
    for pos in range(1280):
        for delta in range(1, 256):
            x = bytearray(c); x[pos] ^= delta
            ok, q = decrypt(bytes(x), (32, 40, 1), t, 0)
            assert not ok
            hurt[pos, delta - 1] = (np.frombuffer(q, np.uint8) != p).sum()
    rows = np.where(np.isin(np.arange(32), (29, 30)), 4, 3)
    cols = np.where(np.isin(np.arange(40), (37, 38)), 4, 3)
    bound = np.outer(rows, cols)
    print("\ndamage bound attained at every position:", bool((hurt.max(1).reshape(32, 40, order="F") == bound).all()))
    inner = np.stack([h.reshape(32, 40, order="F") for h in hurt.T], 2)
    inner = inner[:29, :37]
    print("away from the border: exactly 9 samples damaged in %.1f %% of the changes, otherwise %d to %d"
          % (100 * (inner == 9).mean(), inner.min(), inner[inner < 9].max()))


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 301)
