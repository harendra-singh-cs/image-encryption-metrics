/* local_entropy_sim.c - how often truly random images pass the local entropy test
 * (Section VI-D). Each image is k blocks of 1936 uniform bytes, k = 30 (grey) or 90 (colour).
 *   gcc -O3 -march=native -o local_entropy_sim local_entropy_sim.c -lm
 *   ./local_entropy_sim seed images
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static uint64_t s[4][8];
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static void fill(uint64_t *o, int n)                       /* 8 interleaved xoshiro256++ streams */
{
    for (int i = 0; i < n; i += 8) for (int j = 0; j < 8; j++) {
        uint64_t r = rotl(s[0][j] + s[3][j], 23) + s[0][j], t = s[1][j] << 17;
        s[2][j] ^= s[0][j]; s[3][j] ^= s[1][j]; s[1][j] ^= s[2][j]; s[0][j] ^= s[3][j];
        s[2][j] ^= t; s[3][j] = rotl(s[3][j], 45); o[i + j] = r;
    }
}
int main(int argc, char **argv)
{
    uint64_t z = argc > 1 ? strtoull(argv[1], 0, 10) : 1;
    long images = argc > 2 ? atol(argv[2]) : 1000000;
    for (int i = 0; i < 4; i++) for (int j = 0; j < 8; j++) {
        z += 0x9E3779B97F4A7C15ull; uint64_t y = z;
        y = (y ^ (y >> 30)) * 0xBF58476D1CE4E5B9ull; y = (y ^ (y >> 27)) * 0x94D049BB133111EBull;
        s[i][j] = y ^ (y >> 31);
    }
    const double mu = 7.902469316647, sd = 0.008694225839, z05 = 1.959963985, z001 = 3.290526731;
    double g[1937]; g[0] = 0;
    for (int k = 1; k <= 1936; k++) g[k] = -(k / 1936.0) * log2(k / 1936.0);
    long tab05 = 0, tab001 = 0, ex05 = 0, ex001 = 0, col = 0, groups = 0;
    double sum = 0, sq = 0, three = 0;
    static uint64_t buf[248];                              /* 1984 bytes, 1936 of them used */
    for (long t = 0; t < images; t++) {
        double H = 0;
        for (int b = 0; b < 30; b++) {
            int h[256] = {0}; const uint8_t *p = (const uint8_t *)buf;
            fill(buf, 248);
            for (int i = 0; i < 1936; i++) h[p[i]]++;
            double e = 0; for (int i = 0; i < 256; i++) e += g[h[i]];
            H += e; sum += e - mu; sq += (e - mu) * (e - mu);
        }
        three += H; H /= 30;
        tab05 += H >= 7.901901305 && H <= 7.903037329;     /* limits of the published table */
        tab001 += H >= 7.901515698 && H <= 7.903422936;
        ex05 += fabs(H - mu) <= z05 * sd / sqrt(30); ex001 += fabs(H - mu) <= z001 * sd / sqrt(30);
        if (t % 3 == 2) { groups++; col += fabs(three / 90 - mu) <= z05 * sd / sqrt(90); three = 0; }
    }
    double blocks = 30.0 * images, m = sum / blocks;
    printf("%.0f blocks: mean %.9f, standard deviation %.9f\n", blocks, mu + m, sqrt(sq / blocks - m * m));
    printf("%ld random grey images, 5 %% level: tabulated interval accepts %.2f %%, mu +- z sigma/sqrt(30) accepts %.2f %%\n",
           images, 100.0 * tab05 / images, 100.0 * ex05 / images);
    printf("%ld random grey images, 0.1 %% level: tabulated interval accepts %.2f %%, mu +- z sigma/sqrt(30) accepts %.2f %%\n",
           images, 100.0 * tab001 / images, 100.0 * ex001 / images);
    printf("%ld random colour images, 5 %% level: mu +- z sigma/sqrt(90) accepts %.2f %%\n", groups, 100.0 * col / groups);
    return 0;
}
