/* lattice_integer_check.c - is floor(a / b) of the chaotic lattice exact in double precision?
 *
 * The lattice computes floor(2^20 v / b) with v < 2^12 b and 2^18 <= b <= 3 * 2^18 as a
 * double-precision division followed by rounding down. The rounded quotient itself is in
 * general not exact. The paper proves that its floor always is; this program tests it
 * against 64-bit integer arithmetic, in all four IEEE 754 rounding modes:
 *   1. hardest cases: for every divisor b, the numerators with the largest possible
 *      remainder (quotient just below an integer) and the largest quotients;
 *   2. random numerators and divisors;
 *   3. the whole lattice, written with integers only, against hic_lattice of hic.c.
 *
 *   gcc -O2 -march=native -ffp-contract=off -frounding-math -o lic lattice_integer_check.c hic.c -lcrypto -lm
 *   ./lic [hardest cases per divisor] [random cases in millions] [MiB of lattice output]
 */
#include <fenv.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <openssl/evp.h>

void hic_lattice(const uint8_t key[32], uint8_t *out, size_t nbytes);
static const int MODE[4] = {FE_TONEAREST, FE_UPWARD, FE_DOWNWARD, FE_TOWARDZERO};
static const char *NAME[4] = {"to nearest", "upward", "downward", "toward zero"};

static uint64_t by_double(uint64_t v, uint64_t b) {
    volatile double q = (double)v * 1048576.0 / (double)b;          /* volatile: no reordering, no excess precision */
    return (uint64_t)q;
}

static uint64_t inverse(uint64_t a, uint64_t m) {                   /* a^-1 mod m, gcd(a, m) = 1 */
    int64_t t = 0, u = 1, r = (int64_t)m, s = (int64_t)(a % m);
    while (s) { int64_t k = r / s, x = t - k * u; t = u; u = x; x = r - k * s; r = s; s = x; }
    return (uint64_t)(t < 0 ? t + (int64_t)m : t);
}

static uint64_t rnd(uint64_t *s) {                                  /* splitmix64 */
    uint64_t z = (*s += 0x9E3779B97F4A7C15ull);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
    return z ^ (z >> 31);
}

/* the lattice of Section III-C in unsigned 32- and 64-bit integers */
static void integer_lattice(const uint8_t key[32], uint8_t *out, size_t nbytes) {
    enum { L = 512, H = 256 };
    uint8_t zero[16 * L] = {0}, seed[16 * L]; static const uint8_t iv[16] = {0}; int n;
    EVP_CIPHER_CTX *c_ = EVP_CIPHER_CTX_new();
    EVP_EncryptInit_ex(c_, EVP_chacha20(), NULL, key, iv); EVP_EncryptUpdate(c_, seed, &n, zero, sizeof zero);
    EVP_CIPHER_CTX_free(c_);
    uint32_t s[4 * L], x[L], c[L], w[L], P[L], y[L], a[H]; memcpy(s, seed, sizeof seed);
    for (int i = 0; i < L; i++) { x[i] = s[i]; c[i] = s[L + i]; w[i] = s[2 * L + i] | 1; P[i] = 262144 + s[3 * L + i] % 524288; }
    size_t done = 0;
    for (uint64_t t = 0; done < nbytes; t++) {
        for (int i = 0; i < L; i++) {
            c[i] += w[i]; y[i] = x[i] + c[i];
            for (int r = 0; r < 2; r++) {
                int up = y[i] >= (P[i] << 12);
                uint64_t v = up ? 0xFFFFFFFFu - y[i] : y[i], d = up ? 1048576 - P[i] : P[i];
                y[i] = (uint32_t)((v << 20) / d);
            }
        }
        for (int i = 0; i < H; i++) a[i] = y[i] + y[i + H];
        for (int i = 0; i < H; i++) { x[i] = a[i]; x[i + H] = y[i + H] + a[(i + (1 << (t & 7))) & (H - 1)]; }
        if (t < 64) continue;
        uint16_t o[L];
        for (int i = 0; i < L; i++) o[i] = (uint16_t)(x[i] ^ (x[(i + L / 4) & (L - 1)] >> 16));
        size_t k = nbytes - done < sizeof o ? nbytes - done : sizeof o;
        memcpy(out + done, o, k); done += k;
    }
}

int main(int argc, char **argv) {
    uint64_t hard = argc > 1 ? strtoull(argv[1], 0, 10) : 256, mill = argc > 2 ? strtoull(argv[2], 0, 10) : 200;
    size_t mib = argc > 3 ? strtoull(argv[3], 0, 10) : 256;
    for (int m = 0; m < 4; m++) {
        fesetround(MODE[m]);
        uint64_t n1 = 0, bad1 = 0, inexact = 0, n2 = 0, bad2 = 0, st = 1 + m; double maxq = 0;
        for (uint64_t b = 1u << 18; b <= 3u << 18; b++) {
            uint64_t g = b & -b; if (g > 1048576) g = 1048576;
            uint64_t mm = b / g, v0 = mm == 1 ? 0 : (mm - inverse(1048576 / g, mm)) % mm, top = (b << 12) - 1;
            uint64_t v = v0 + (top - v0) / mm * mm;                 /* largest v with maximal remainder */
            for (uint64_t k = 0; k < hard && v >= mm; k++, v -= mm) {
                uint64_t a = v << 20, e = a / b;
                if (mm > 1 && a - e * b != b - g) { puts("internal error"); return 1; }
                n1++; bad1 += by_double(v, b) != e; if ((double)e > maxq) maxq = (double)e;
            }
        }
        for (uint64_t k = 0; k < mill * 1000000; k++) {
            uint64_t r = rnd(&st), b = (1u << 18) + (r >> 40) % ((1u << 19) + 1), v = rnd(&st) % (b << 12);
            n2++; bad2 += by_double(v, b) != (v << 20) / b;
            inexact += (v << 20) % b != 0;
        }
        printf("rounding %-12s hardest cases %llu, wrong %llu; random %llu, wrong %llu; quotients with a fraction %.2f %%; largest quotient %.0f\n",
               NAME[m], (unsigned long long)n1, (unsigned long long)bad1, (unsigned long long)n2, (unsigned long long)bad2, 100.0 * inexact / n2, maxq);
        fflush(stdout);
    }
    size_t n = mib << 20; uint8_t *A = malloc(n), *B = malloc(n), key[32];
    for (int m = 0; m < 4; m++) {
        for (int i = 0; i < 32; i++) key[i] = (uint8_t)(i + 32 * m);
        fesetround(MODE[m]); hic_lattice(key, A, n);
        fesetround(FE_TONEAREST); integer_lattice(key, B, n);
        printf("lattice, key %d, rounding %-12s %zu MiB identical to the integer version: %s\n", m, NAME[m], mib, memcmp(A, B, n) ? "NO" : "yes");
        fflush(stdout);
    }
    return 0;
}
