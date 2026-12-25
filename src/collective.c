// Collective two-channel detector: one symplectic kick map for two channel modes, one shared
// electromagnetic (EM) mode, and four bath modes, each a canonical pair (x_i, y_i) on the unit torus:
//   y_i <- y_i + (1/2pi) [ K_i sin 2pi x_i + sum_k J_ik sin 2pi(x_i - x_k) + B |A_i| sin 2pi(x_i - x*_i) ],
//   x_i <- x_i + y_i   (mod 1).
// Lebesgue measure is invariant for all parameters. Channel j (modes 0, 1) captures when its mode enters a window of
// radius proportional to |A_j| centred at (x*_j, 0.5): disk (d = 2), strip in x (d = 1), or a 4-ball in the
// channel mode times one of its bath modes (d = 4). First entry wins (ties: smaller normalized distance).
// Modes: forward (capture ratio P2/P1 for amplitude ratio r) and return (backward return times from each window).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "compat.h"

#define NM 7
static double K[NM], J[NM][NM], Bk;
static int d;
static double xs[2], r1;                       // capture coordinates x*_j and radius of channel 1
static double amp[2];                          // |A_1|, |A_2|
static int bathpartner[2] = {3, 5};            // bath mode paired with each channel for the d = 4 window

static uint64_t splitmix(uint64_t *x) { uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static double unif(uint64_t *s) { return ((splitmix(s) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static double wrap(double a) { a -= floor(a); return a; }
static double tdist(double a, double c) { double t = fabs(a - c); t -= floor(t); return t > 0.5 ? 1 - t : t; }

static void force(const double *x, double *F) {
  for (int i = 0; i < NM; i++) {
    double f = K[i] * sin(2 * M_PI * x[i]);
    for (int k = 0; k < NM; k++) if (J[i][k] != 0) f += J[i][k] * sin(2 * M_PI * (x[i] - x[k]));
    if (i < 2) f += Bk * amp[i] * sin(2 * M_PI * (x[i] - xs[i]));
    F[i] = f / (2 * M_PI);
  }
}
static void fwd(double *x, double *y) { double F[NM]; force(x, F);
  for (int i = 0; i < NM; i++) { y[i] = wrap(y[i] + F[i]); x[i] = wrap(x[i] + y[i]); } }
static void bwd(double *x, double *y) { double F[NM];
  for (int i = 0; i < NM; i++) x[i] = wrap(x[i] - y[i]);
  force(x, F); for (int i = 0; i < NM; i++) y[i] = wrap(y[i] - F[i]); }
static double ndist(const double *x, const double *y, int j) {
  double r = r1 * amp[j] / amp[0];
  double dx = tdist(x[j], xs[j]), dy = tdist(y[j], 0.5);
  if (d == 1) return dx / r;
  if (d == 2) return sqrt(dx * dx + dy * dy) / r;
  int b = bathpartner[j]; double bx = tdist(x[b], 0.5), by = tdist(y[b], 0.5);
  return sqrt(dx * dx + dy * dy + bx * bx + by * by) / r;
}
static double wmeas(double r) { return d == 1 ? 2 * r : d == 2 ? M_PI * r * r : M_PI * M_PI / 2 * r * r * r * r; }

static void setup(const char *variant) {
  memset(K, 0, sizeof K); memset(J, 0, sizeof J);
  // modes: 0,1 channels; 2 EM; 3..6 bath ring; channel 0 couples to baths 3,4; channel 1 to baths 5,6
  int ring[4] = {3, 4, 5, 6};
#define SETJ(a, b, v) do { J[a][b] = v; J[b][a] = v; } while (0)
  double jcb = 1, jbb = 1, jce = 0.05, jeb = 0.05; double kb = 9.5, kc = 0.5, ke = 0;
  if (!strcmp(variant, "em")) { jcb = 0.05; jbb = 1; jce = 1.5; jeb = 1; }
  if (!strcmp(variant, "near")) { kb = 0.1; kc = 0.1; ke = 0.1; jcb = jbb = jce = jeb = 0.02; }
  for (int i = 3; i < 7; i++) K[i] = kb;
  K[0] = K[1] = kc; K[2] = ke;
  if (!strcmp(variant, "uncoupled")) { K[0] = K[1] = 9.5; return; }
  SETJ(0, 3, jcb); SETJ(0, 4, jcb); SETJ(1, 5, jcb); SETJ(1, 6, jcb);
  for (int q = 0; q < 4; q++) SETJ(ring[q], ring[(q + 1) % 4], jbb);
  SETJ(0, 2, jce); SETJ(1, 2, jce); for (int q = 0; q < 4; q++) SETJ(2, ring[q], jeb);
}

int main(int argc, char **argv) {
  if (argc < 9) { fprintf(stderr, "usage: forward|return variant d mu1 r phase_deg N seed\n"); return 1; }
  int ret = !strcmp(argv[1], "return"); setup(argv[2]); d = atoi(argv[3]);
  double mu1 = atof(argv[4]), r = atof(argv[5]), ph = atof(argv[6]) * M_PI / 180; long N = atol(argv[7]);
  uint64_t seed = strtoull(argv[8], 0, 10);
  Bk = argc > 9 ? atof(argv[9]) : 0.5; amp[0] = 1; amp[1] = r;
  xs[0] = 0.3; xs[1] = 0.3 + ph / (2 * M_PI);
  if (d == 1) r1 = mu1 / 2; else if (d == 2) r1 = sqrt(mu1 / M_PI); else r1 = pow(2 * mu1 / (M_PI * M_PI), 0.25);
  double m1 = wmeas(r1), m2 = wmeas(r1 * r), muW = m1 + m2;
  const long TMAX = 4000;
  if (!ret) {
    long w1 = 0, w2 = 0, none = 0;
#pragma omp parallel reduction(+:w1,w2,none)
    {
      uint64_t s = seed * 0x100000001b3ULL + 977 * (uint64_t)omp_get_thread_num();
#pragma omp for schedule(dynamic, 256)
      for (long n = 0; n < N; n++) {
        double x[NM], y[NM]; for (int i = 0; i < NM; i++) { x[i] = unif(&s); y[i] = unif(&s); }
        int win = -1;
        for (long t = 0; t < TMAX && win < 0; t++) {
          fwd(x, y);
          double q0 = ndist(x, y, 0), q1 = ndist(x, y, 1);
          if (q0 < 1 || q1 < 1) win = (q0 < 1 && (q1 >= 1 || q0 <= q1)) ? 0 : 1;
        }
        if (win == 0) w1++; else if (win == 1) w2++; else none++;
      }
    }
    printf("forward %s d=%d r=%.3f phase=%.0f N=%ld | P1=%ld P2=%ld none=%ld | P2/P1=%.4f +- %.4f | r^2=%.4f\n",
           argv[2], d, r, atof(argv[6]), N, w1, w2, none, (double)w2 / w1,
           (double)w2 / w1 * sqrt(1.0 / w1 + 1.0 / w2), r * r);
  } else {
    double mean[2], ks[2], s10[2];
    for (int j = 0; j < 2; j++) {
      double *R = malloc(N * sizeof(double)); long short10 = 0;
#pragma omp parallel reduction(+:short10)
      {
        uint64_t s = seed * 0x100000001b3ULL + 31 * j + 977 * (uint64_t)omp_get_thread_num();
#pragma omp for schedule(dynamic, 64)
        for (long n = 0; n < N; n++) {
          double x[NM], y[NM];
          do { for (int i = 0; i < NM; i++) { x[i] = unif(&s); y[i] = unif(&s); } }
          while (!(ndist(x, y, j) < 1 && ndist(x, y, 1 - j) >= 1));
          long t = 1;
          for (; t < 400000; t++) { bwd(x, y); if (ndist(x, y, 0) < 1 || ndist(x, y, 1) < 1) break; }
          R[n] = t; if (t <= 10) short10++;
        }
      }
      double sum = 0; for (long n = 0; n < N; n++) sum += R[n]; mean[j] = sum / N; s10[j] = (double)short10 / N;
      // KS distance of mu(W) R from unit exponential
      int cmp(const void *a, const void *b) { double u = *(double *)a, v = *(double *)b; return (u > v) - (u < v); }
      qsort(R, N, sizeof(double), cmp);
      double D = 0; for (long n = 0; n < N; n++) { double F = 1 - exp(-muW * R[n]);
        double a = fabs((double)(n + 1) / N - F), b = fabs((double)n / N - F); if (a > D) D = a; if (b > D) D = b; }
      ks[j] = D; free(R);
    }
    double lemma = (m2 * mean[1]) / (m1 * mean[0]);
    printf("return %s d=%d r=%.3f N=%ld | 1/mu(W)=%.1f | <R>_1=%.1f <R>_2=%.1f | KS=%.3f,%.3f | s(10)=%.3f,%.3f (Poisson %.3f) | Lemma P2/P1=%.4f\n",
           argv[2], d, r, N, 1 / muW, mean[0], mean[1], ks[0], ks[1], s10[0], s10[1], 1 - exp(-10 * muW), lemma);
  }
  return 0;
}
