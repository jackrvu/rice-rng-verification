/* Used by scan_rodent_seeds.py. MATLAB randn (ziggurat on MT19937), and a window search by Pearson correlation. */
#include <stdint.h>
#include <math.h>
#include <string.h>
typedef struct { uint32_t s[624]; int i; } MT;
static void seed(MT *g, uint32_t v) {
    if (!v) v = 5489;
    g->s[0] = v;
    for (int i = 1; i < 624; i++) g->s[i] = 1812433253u * (g->s[i-1] ^ (g->s[i-1] >> 30)) + i;
    g->i = 624;
}
static uint32_t word(MT *g) {
    if (g->i == 624) {
        for (int k = 0; k < 624; k++) {
            uint32_t y = (g->s[k] & 0x80000000u) | (g->s[(k+1) % 624] & 0x7fffffffu);
            g->s[k] = g->s[(k+397) % 624] ^ (y >> 1) ^ (y & 1 ? 0x9908b0dfu : 0);
        }
        g->i = 0;
    }
    uint32_t y = g->s[g->i++];
    y ^= y >> 11; y ^= (y << 7) & 0x9d2c5680u; y ^= (y << 15) & 0xefc60000u;
    return y ^ (y >> 18);
}
static double u53(MT *g) { uint32_t a = word(g) >> 5, b = word(g) >> 6; return (a * 67108864.0 + b) / 9007199254740992.0; }
#define F(x) exp(-0.5 * (x) * (x))
void m_randn(uint32_t sd, int n, const double *X, double *o) {      /* X: layer edges from matlab_rng.py */
    MT g; seed(&g, sd);
    const double R = X[255];
    for (int k = 0; k < n; k++) for (;;) {
        uint32_t a = word(&g), b = word(&g);
        int L = ((b >> 24) + 1) & 255;
        int64_t q = (int64_t)(((uint64_t)(a >> 3) << 24) | (b & 0xffffff)) - ((int64_t)1 << 52);
        double top = L ? X[L] : X[256], in = L ? X[L-1] : R, x = q / 4503599627370496.0 * top;
        if (fabs(x) < in) { o[k] = x; break; }
        if (!L) {
            double xx, yy;
            do { xx = -log(u53(&g)) / R; yy = -log(u53(&g)); } while (yy + yy < xx * xx);
            o[k] = copysign(R + xx, q); break;
        }
        if (F(top) + u53(&g) * (F(in) - F(top)) < F(x)) { o[k] = x; break; }
    }
}
/* Y: nw unit-norm, zero-mean windows of 12. For each, the largest |r| against every 12-draw window of z; keeps the running best. */
void scan(const float *Y, int nw, const double *z, int n, float *best, int *where) {
    enum { W = 12, B = 512 };
    float M[W][B];
    for (int s = 0; s + W <= n; s += B) {
        int m = n - W + 1 - s; if (m > B) m = B; if (m <= 0) break;
        for (int j = 0; j < m; j++) {
            double a = 0, v = 0;
            for (int k = 0; k < W; k++) a += z[s+j+k];
            a /= W;
            for (int k = 0; k < W; k++) v += (z[s+j+k] - a) * (z[s+j+k] - a);
            v = 1 / sqrt(v);
            for (int k = 0; k < W; k++) M[k][j] = (float)((z[s+j+k] - a) * v);
        }
        for (int i = 0; i < nw; i++) {
            float c[B] = {0}; const float *y = Y + i * W;
            for (int k = 0; k < W; k++) { float t = y[k]; for (int j = 0; j < m; j++) c[j] += t * M[k][j]; }
            float t = 0;
            for (int j = 0; j < m; j++) { float a = fabsf(c[j]); t = a > t ? a : t; }
            if (t > best[i]) { best[i] = t; for (int j = 0; j < m; j++) if (fabsf(c[j]) == t) { where[i] = s + j; break; } }
        }
    }
}
