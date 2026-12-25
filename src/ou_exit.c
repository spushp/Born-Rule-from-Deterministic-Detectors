// Monte Carlo check of Theorem 3 (colored-noise Born deviation), two-channel logit model.
// Fast-slow form (paper eq. fast_slow):  dx = [h(x) + y/eps] ds,  dy = -y/eps^2 ds + (sqrt2/eps) dB,
// h(x) = tanh(x/2), y(0) ~ N(0,1) stationary.
// Exact identity: (1/eps) int_0^s y = sqrt2 B_s - eps (y_s - y_0), so the colored path is the
// white-noise path (dx = h dx + sqrt2 dB) plus the bounded term -eps (y_s - y_0).
// We run colored and white paths with common random numbers (same B) and estimate
// delta = P_colored - P_white; P_white = p0 exactly in the continuum.
// Noise integrated exactly (joint Gaussian of dB and OU innovation); drift by Heun.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include "compat.h"

static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
typedef struct { uint64_t s[4]; int has; double spare; } rng_t;
static inline uint64_t next(rng_t *r) {
  uint64_t *s = r->s; const uint64_t result = rotl(s[1] * 5, 7) * 9; const uint64_t t = s[1] << 17;
  s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return result; }
static inline double unif(rng_t *r) { return ((next(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double gauss(rng_t *r) {
  if (r->has) { r->has = 0; return r->spare; }
  double u1 = unif(r), u2 = unif(r); double rad = sqrt(-2.0 * log(u1));
  r->spare = rad * sin(2 * M_PI * u2); r->has = 1; return rad * cos(2 * M_PI * u2); }
static uint64_t splitmix(uint64_t *x) { uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static inline double h(double x) { return tanh(0.5 * x); }

int main(int argc, char **argv) {
  if (argc < 6) { fprintf(stderr, "usage: p0 eps2 dt Npairs seed [Xmax]\n"); return 1; }
  double p0 = atof(argv[1]), eps2 = atof(argv[2]), dt = atof(argv[3]);
  long N = atol(argv[4]); uint64_t seed = strtoull(argv[5], 0, 10);
  double Xmax = argc > 6 ? atof(argv[6]) : 10.0;
  double x0 = log(p0 / (1 - p0)), eps = sqrt(eps2), th = 1.0 / eps2;
  double a = exp(-th * dt), varJ = 1 - a * a, cov = sqrt(2.0) * eps * (1 - a);
  double sdt = sqrt(dt), c1 = cov / sdt, c2 = sqrt(varJ - cov * cov / dt), s2 = sqrt(2.0);
  long maxsteps = (long)(500.0 / dt);
  double sc = 0, sw = 0, sd = 0, sdd = 0; long stuck = 0;
#pragma omp parallel reduction(+:sc,sw,sd,sdd,stuck)
  {
    rng_t r; uint64_t sm = seed * 1000003ULL + 7919ULL * (uint64_t)omp_get_thread_num();
    for (int i = 0; i < 4; i++) r.s[i] = splitmix(&sm);
    r.has = 0;
#pragma omp for schedule(dynamic, 1000)
    for (long n = 0; n < N; n++) {
      double y = gauss(&r), xc = x0, xw = x0; int dc = 0, dw = 0, wc = 0, ww = 0; long k = 0;
      while ((!dc || !dw) && k < maxsteps) {
        double z1 = gauss(&r), z2 = gauss(&r);
        double dB = sdt * z1, ynew = a * y + c1 * z1 + c2 * z2;
        double nw = s2 * dB, nc = nw - eps * (ynew - y);
        if (!dc) { double hp = h(xc), xp = xc + hp * dt + nc; xc += 0.5 * (hp + h(xp)) * dt + nc;
                   if (fabs(xc) > Xmax) { dc = 1; wc = xc > 0; } }
        if (!dw) { double hp = h(xw), xp = xw + hp * dt + nw; xw += 0.5 * (hp + h(xp)) * dt + nw;
                   if (fabs(xw) > Xmax) { dw = 1; ww = xw > 0; } }
        y = ynew; k++;
      }
      if (!dc || !dw) stuck++;
      sc += wc; sw += ww; double d = wc - ww; sd += d; sdd += d * d;
    }
  }
  double Pc = sc / N, Pw = sw / N, D = sd / N, seD = sqrt((sdd / N - D * D) / N);
  double pred = (2.0 / 3.0) * eps2 * p0 * (1 - p0) * (2 * p0 - 1);
  printf("p0=%.4f eps2=%.3f dt=%.4f N=%ld | Pc=%.5f Pw=%.5f (Pw-p0=%+.5f) | Pc-Pw=%+.5f +- %.5f | theory(2/3)=%+.5f | stuck=%ld\n",
         p0, eps2, dt, N, Pc, Pw, Pw - p0, D, seD, pred, stuck);
  return 0;
}
