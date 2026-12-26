/* hic.c - compiled reference implementation of HybridImageCipher-v1.
 *
 * Follows the specification in the paper and is checked against the reference vectors of
 * runTests.m (see benchmark.py). SHA-256 and ChaCha20 come from OpenSSL's libcrypto; the
 * lattice, the sort and the diffusion are plain C with no intrinsics and one thread.
 * An image is its bytes in column-major order: rows fastest, then columns, then channels.
 *
 *   gcc -O3 -march=native -ffp-contract=off -shared -fPIC -o libhic.so hic.c -lcrypto
 */
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <openssl/evp.h>
#include <openssl/hmac.h>
#include <openssl/sha.h>

#define SITES 512
#define HALF 256
static const double M32 = 4294967296.0, T20 = 1048576.0;
static uint8_t SB[256], SI[256];
static int ready = 0;

static void tables(void) {
    if (ready) return;
    uint8_t p = 1, q = 1;                       /* q is the inverse of p in GF(2^8) */
    do {
        p = p ^ (uint8_t)(p << 1) ^ ((p & 0x80) ? 0x1B : 0);
        q ^= q << 1; q ^= q << 2; q ^= q << 4;
        if (q & 0x80) q ^= 0x09;
        uint8_t r = q, x = q;
        for (int k = 0; k < 4; k++) { r = (uint8_t)((r << 1) | (r >> 7)); x ^= r; }
        SB[p] = x ^ 0x63;
    } while (p != 1);
    SB[0] = 0x63;
    for (int i = 0; i < 256; i++) SI[SB[i]] = (uint8_t)i;
    ready = 1;
}

static void hmac(const uint8_t key[32], const uint8_t *m, size_t n, uint8_t out[32]) {
    unsigned len = 32;
    HMAC(EVP_sha256(), key, 32, m, n, out, &len);
}

/* ChaCha20, zero nonce, block counter from 0, XORed into buf */
static void chacha_xor(const uint8_t key[32], uint8_t *buf, size_t n) {
    static const uint8_t iv[16] = {0};
    EVP_CIPHER_CTX *c = EVP_CIPHER_CTX_new();
    EVP_EncryptInit_ex(c, EVP_chacha20(), NULL, key, iv);
    while (n) {
        int k = n > (1u << 30) ? (1 << 30) : (int)n, l;
        EVP_EncryptUpdate(c, buf, &l, buf, k);
        buf += k; n -= (size_t)k;
    }
    EVP_CIPHER_CTX_free(c);
}

static void put32(uint8_t *p, uint32_t v) { for (int i = 0; i < 4; i++) p[i] = (uint8_t)(v >> (8 * i)); }

static void subkeys(const uint8_t key[32], uint8_t km[32], uint8_t ke[32]) {
    hmac(key, (const uint8_t *)"HybridImageCipher-v1 mac", 24, km);
    hmac(key, (const uint8_t *)"HybridImageCipher-v1 enc", 24, ke);
}

static void image_tag(const uint8_t *P, uint32_t M, uint32_t N, uint32_t ch, const uint8_t nonce[16],
                      const uint8_t km[32], uint8_t tag[32]) {
    size_t n = (size_t)M * N * ch, leaves = (n + 4095) / 4096;
    uint8_t *h = malloc(49 + 32 * leaves);
    h[0] = 1; memcpy(h + 1, "HybridImageCipher-v1", 20);
    put32(h + 21, M); put32(h + 25, N); put32(h + 29, ch); memcpy(h + 33, nonce, 16);
    uint8_t block[4097]; block[0] = 0;
    for (size_t j = 0; j < leaves; j++) {
        size_t k = n - 4096 * j < 4096 ? n - 4096 * j : 4096;
        memcpy(block + 1, P + 4096 * j, k);
        SHA256(block, k + 1, h + 49 + 32 * j);
    }
    hmac(km, h, 49 + 32 * leaves, tag);
    free(h);
}

static inline double wrap(double v) { return v >= M32 ? v - M32 : v; }

void hic_lattice(const uint8_t key[32], uint8_t *out, size_t nbytes) {
    double x[SITES], c[SITES], w[SITES], P[SITES], Q[SITES], bp[SITES], y[SITES], a[HALF];
    uint8_t seed[16 * SITES]; memset(seed, 0, sizeof seed); chacha_xor(key, seed, sizeof seed);
    uint32_t s[4 * SITES]; memcpy(s, seed, sizeof seed);                /* little-endian host */
    for (int i = 0; i < SITES; i++) {
        x[i] = s[i]; c[i] = s[SITES + i]; w[i] = (double)(s[2 * SITES + i] | 1u);
        P[i] = 262144 + s[3 * SITES + i] % 524288; Q[i] = T20 - P[i]; bp[i] = 4096 * P[i];
    }
    size_t done = 0;
    for (uint64_t t = 0; done < nbytes; t++) {
        for (int i = 0; i < SITES; i++) { c[i] = wrap(c[i] + w[i]); y[i] = wrap(x[i] + c[i]); }
        for (int r = 0; r < 2; r++)
            for (int i = 0; i < SITES; i++) {
                int up = y[i] >= bp[i];
                double v = up ? M32 - 1 - y[i] : y[i], d = up ? Q[i] : P[i];
                y[i] = (double)(int64_t)(v * T20 / d);
            }
        int sh = 1 << (t & 7);
        for (int i = 0; i < HALF; i++) a[i] = wrap(y[i] + y[i + HALF]);
        for (int i = 0; i < HALF; i++) { x[i] = a[i]; x[i + HALF] = wrap(y[i + HALF] + a[(i + sh) & (HALF - 1)]); }
        if (t < 64) continue;
        uint16_t o[SITES];
        for (int i = 0; i < SITES; i++)
            o[i] = (uint16_t)(uint32_t)x[i] ^ (uint16_t)((uint32_t)x[(i + SITES / 4) & (SITES - 1)] >> 16);
        size_t k = nbytes - done < sizeof o ? nbytes - done : sizeof o;
        memcpy(out + done, o, k); done += k;
    }
}

/* Indices of the keys in ascending order; equal keys keep ascending index (stable), or with
 * tie_reversed descending index, which is what a conforming decoder must not do. */
static void sort_index(const uint32_t *key, uint32_t *idx, size_t n, int tie_reversed) {
    uint32_t *tmp = malloc(4 * n), *a = idx, *b = tmp;
    for (size_t i = 0; i < n; i++) a[i] = (uint32_t)(tie_reversed ? n - 1 - i : i);
    for (int pass = 0; pass < 4; pass++) {
        size_t cnt[257] = {0};
        for (size_t i = 0; i < n; i++) cnt[((key[i] >> (8 * pass)) & 255) + 1]++;
        for (int i = 0; i < 256; i++) cnt[i + 1] += cnt[i];
        for (size_t i = 0; i < n; i++) b[cnt[(key[a[i]] >> (8 * pass)) & 255]++] = a[i];
        uint32_t *s = a; a = b; b = s;
    }
    free(tmp);                                                          /* four passes: result is in idx */
}

/* passes 0..3; even index: down the rows, odd index: across the columns */
static void diffuse(uint8_t *X, const uint8_t *Z, size_t M, size_t W) {
    uint8_t *v = malloc(M);
    for (int pass = 0; pass < 4; pass++, Z += M * W) {
        if (pass % 2 == 0) {
            for (size_t c = 0; c < W; c++) {
                uint8_t *x = X + c * M; const uint8_t *z = Z + c * M;
                uint8_t prev = x[M - 1];
                for (size_t r = 0; r < M; r++) x[r] = prev = SB[(uint8_t)(x[r] + z[r]) ^ prev];
            }
        } else {
            memcpy(v, X + (W - 1) * M, M);
            for (size_t c = 0; c < W; c++) {
                uint8_t *x = X + c * M; const uint8_t *z = Z + c * M;
                for (size_t r = 0; r < M; r++) x[r] = v[r] = SB[(uint8_t)(x[r] + z[r]) ^ v[r]];
            }
        }
    }
    free(v);
}

static void undiffuse(uint8_t *X, const uint8_t *Z, size_t M, size_t W) {
    for (int pass = 3; pass >= 0; pass--) {
        const uint8_t *z = Z + (size_t)pass * M * W;
        if (pass % 2 == 0) {
            for (size_t c = 0; c < W; c++) {
                uint8_t *x = X + c * M; const uint8_t *zz = z + c * M;
                for (size_t r = M - 1; r > 0; r--) x[r] = (uint8_t)((SI[x[r]] ^ x[r - 1]) - zz[r]);
                x[0] = (uint8_t)((SI[x[0]] ^ x[M - 1]) - zz[0]);
            }
        } else {
            for (size_t c = W - 1; c > 0; c--) {
                uint8_t *x = X + c * M; const uint8_t *zz = z + c * M;
                for (size_t r = 0; r < M; r++) x[r] = (uint8_t)((SI[x[r]] ^ x[r - M]) - zz[r]);
            }
            uint8_t *l = X + (W - 1) * M;
            for (size_t r = 0; r < M; r++) X[r] = (uint8_t)((SI[X[r]] ^ l[r]) - z[r]);
        }
    }
}

static void image_keys(const uint8_t ke[32], const uint8_t tag[32], uint8_t kl[32], uint8_t kmask[32]) {
    uint8_t m[33]; memcpy(m + 1, tag, 32);
    m[0] = 1; hmac(ke, m, 33, kl);
    m[0] = 2; hmac(ke, m, 33, kmask);
}

/* 2 <= M, N < 2^32 (by type) and M * N * ch <= 2^38; M * N cannot overflow 64 bits */
static int valid(uint32_t M, uint32_t N, uint32_t ch) {
    return M >= 2 && N >= 2 && (ch == 1 || ch == 3) && (uint64_t)M * N <= (1ull << 38) / ch;
}

int hic_encrypt(const uint8_t *P, uint32_t M, uint32_t N, uint32_t ch, const uint8_t key[32],
                const uint8_t nonce[16], uint8_t *C, uint8_t tag[32], int tie_reversed) {
    if (!valid(M, N, ch)) return -1;
    tables();
    size_t n = (size_t)M * N * ch, W = (size_t)N * ch;
    uint8_t km[32], ke[32], kl[32], kx[32];
    subkeys(key, km, ke); image_tag(P, M, N, ch, nonce, km, tag); image_keys(ke, tag, kl, kx);
    uint8_t *s = malloc(8 * n); hic_lattice(kl, s, 8 * n);
    uint32_t *idx = malloc(4 * n); sort_index((uint32_t *)s, idx, n, tie_reversed);
    for (size_t i = 0; i < n; i++) C[i] = P[idx[i]];
    diffuse(C, s + 4 * n, M, W);
    chacha_xor(kx, C, n);
    free(idx); free(s);
    return 0;
}

/* returns 1 if the tag is correct. verify = 0 keeps the output even if it is not. */
int hic_decrypt(const uint8_t *C, uint32_t M, uint32_t N, uint32_t ch, const uint8_t key[32],
                const uint8_t nonce[16], const uint8_t tag[32], uint8_t *P, int verify) {
    if (!valid(M, N, ch)) return -1;
    tables();
    size_t n = (size_t)M * N * ch, W = (size_t)N * ch;
    uint8_t km[32], ke[32], kl[32], kx[32], t[32], d = 0;
    subkeys(key, km, ke); image_keys(ke, tag, kl, kx);
    uint8_t *s = malloc(8 * n), *X = malloc(n); hic_lattice(kl, s, 8 * n);
    uint32_t *idx = malloc(4 * n); sort_index((uint32_t *)s, idx, n, 0);
    memcpy(X, C, n); chacha_xor(kx, X, n);
    undiffuse(X, s + 4 * n, M, W);
    for (size_t i = 0; i < n; i++) P[idx[i]] = X[i];
    image_tag(P, M, N, ch, nonce, km, t);
    for (int i = 0; i < 32; i++) d |= t[i] ^ tag[i];
    if (d && verify) memset(P, 0, n);
    free(idx); free(X); free(s);
    return d == 0;
}

/* The construction without its chaotic layer ("No chaos") */
int std_encrypt(const uint8_t *P, uint32_t M, uint32_t N, uint32_t ch, const uint8_t key[32],
                const uint8_t nonce[16], uint8_t *C, uint8_t tag[32]) {
    if (!valid(M, N, ch)) return -1;
    size_t n = (size_t)M * N * ch;
    uint8_t km[32], ke[32], kl[32], kx[32];
    subkeys(key, km, ke); image_tag(P, M, N, ch, nonce, km, tag); image_keys(ke, tag, kl, kx);
    memcpy(C, P, n); chacha_xor(kx, C, n);
    return 0;
}

int std_decrypt(const uint8_t *C, uint32_t M, uint32_t N, uint32_t ch, const uint8_t key[32],
                const uint8_t nonce[16], const uint8_t tag[32], uint8_t *P) {
    size_t n = (size_t)M * N * ch;
    uint8_t km[32], ke[32], kl[32], kx[32], t[32], d = 0;
    subkeys(key, km, ke); image_keys(ke, tag, kl, kx);
    memcpy(P, C, n); chacha_xor(kx, P, n);
    image_tag(P, M, N, ch, nonce, km, t);
    for (int i = 0; i < 32; i++) d |= t[i] ^ tag[i];
    return d == 0;
}

/* Number of the n sort keys that equal a smaller-indexed key, for one image */
size_t hic_ties(const uint8_t ke[32], const uint8_t tag[32], size_t n) {
    uint8_t kl[32], kx[32]; image_keys(ke, tag, kl, kx);
    uint8_t *s = malloc(4 * n); hic_lattice(kl, s, 4 * n);
    uint32_t *k = (uint32_t *)s, *idx = malloc(4 * n); size_t t = 0;
    sort_index(k, idx, n, 0);
    for (size_t i = 1; i < n; i++) t += k[idx[i]] == k[idx[i - 1]];
    free(idx); free(s);
    return t;
}
void hic_subkeys(const uint8_t key[32], uint8_t km[32], uint8_t ke[32]) { subkeys(key, km, ke); }

/* Seconds spent in each part: tag, lattice, sort and permute, diffusion, mask */
#include <time.h>
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
void hic_stages(const uint8_t *P, uint32_t M, uint32_t N, uint32_t ch, const uint8_t key[32],
                const uint8_t nonce[16], uint8_t *C, double sec[5]) {
    tables();
    size_t n = (size_t)M * N * ch;
    uint8_t km[32], ke[32], kl[32], kx[32], tag[32];
    double t0 = now();
    subkeys(key, km, ke); image_tag(P, M, N, ch, nonce, km, tag); image_keys(ke, tag, kl, kx);
    double t1 = now();
    uint8_t *s = malloc(8 * n); hic_lattice(kl, s, 8 * n);
    double t2 = now();
    uint32_t *idx = malloc(4 * n); sort_index((uint32_t *)s, idx, n, 0);
    for (size_t i = 0; i < n; i++) C[i] = P[idx[i]];
    double t3 = now();
    diffuse(C, s + 4 * n, M, (size_t)N * ch);
    double t4 = now();
    chacha_xor(kx, C, n);
    double t5 = now();
    free(idx); free(s);
    sec[0] = t1 - t0; sec[1] = t2 - t1; sec[2] = t3 - t2; sec[3] = t4 - t3; sec[4] = t5 - t4;
}
