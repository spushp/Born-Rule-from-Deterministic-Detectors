// Four-site deterministic detector: mixing (cat map) vs ergodic non-mixing (irrational rotation).
// Each site j carries a state on the d-torus in exact integer arithmetic modulo the prime P = 2^31 - 1.
// Channel j captures when its state enters a window of radius proportional to |A_j| = sqrt(I_j):
//   d = 2: disk in the site's 2-torus (measure ~ I_j); d = 1: strip (measure ~ I_j^{1/2});
//   d = 4: ball in the product of two cat maps (measure ~ I_j^2).
// The first site to enter its window wins (ties: smallest normalized distance). Only initial states are sampled.
// Mode "forward": capture frequencies.  Mode "return": backward return times to the union of windows,
// sampled from each window, using the exact inverse maps (Lemma: P_j = mu(W_j) <R^->_{W_j}).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "compat.h"

static const int64_t P = 2147483647LL;
static uint64_t sm = 88172645463325252ULL;
static uint64_t rnd(void) { uint64_t z = (sm += 0x9e3779b97f4a7c15ULL); z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
  z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static int64_t ru(void) { return (int64_t)(rnd() % (uint64_t)P); }
static int64_t md(int64_t a) { a %= P; return a < 0 ? a + P : a; }

typedef struct { int64_t x[4]; } St;           // up to 4 coordinates (two 2-tori for d = 4)
static int dyn, d;                               // dyn: 0 cat map, 1 rotation
static int64_t ra, rb;                           // rotation increments
static double cx[4];                             // window centre (fractions)
static double rad[4];                            // window radius per site (in torus units)

static void fwd(St *s) {
  if (dyn == 0) {
    int64_t X = s->x[0], Y = s->x[1]; s->x[0] = md(2 * X + Y); s->x[1] = md(X + Y);
    if (d == 4) { int64_t U = s->x[2], V = s->x[3]; s->x[2] = md(3 * U + 2 * V); s->x[3] = md(U + V); }
  } else { s->x[0] = md(s->x[0] + ra); s->x[1] = md(s->x[1] + rb); }
}
static void bwd(St *s) {
  if (dyn == 0) {
    int64_t X = s->x[0], Y = s->x[1]; s->x[0] = md(X - Y); s->x[1] = md(-X + 2 * Y);       // inverse of [[2,1],[1,1]]
    if (d == 4) { int64_t U = s->x[2], V = s->x[3]; s->x[2] = md(U - 2 * V); s->x[3] = md(-U + 3 * V); } // inv [[3,2],[1,1]]
  } else { s->x[0] = md(s->x[0] - ra); s->x[1] = md(s->x[1] - rb); }
}
static double tdist(double a, double c) { double t = fabs(a - c); return t > 0.5 ? 1 - t : t; }
// normalized distance (<1 inside window)
static double ndist(const St *s, int j) {
  double r = rad[j];
  if (d == 1) return tdist((double)s->x[0] / P, cx[0]) / r;
  double q = 0; int nc = (d == 4) ? 4 : 2;
  for (int k = 0; k < nc; k++) { double t = tdist((double)s->x[k] / P, cx[k]); q += t * t; }
  return sqrt(q) / r;
}
static double wmeasure(double r) { // window measure for radius r
  if (d == 1) return 2 * r;
  if (d == 2) return M_PI * r * r;
  return M_PI * M_PI / 2 * r * r * r * r;
}

int main(int argc, char **argv) {
  if (argc < 8) { fprintf(stderr, "usage: forward|return dyn(0 cat,1 rot) d mu1 Ncenters N seed\n"); return 1; }
  int ret = !strcmp(argv[1], "return"); dyn = atoi(argv[2]); d = atoi(argv[3]);
  double mu1 = atof(argv[4]); int nc = atoi(argv[5]); long N = atol(argv[6]); sm = strtoull(argv[7], 0, 10) * 7919 + 1;
  ra = (int64_t)llround(P * (sqrt(5.0) - 1) / 2); rb = (int64_t)llround(P * (sqrt(2.0) - 1));
  double I[4] = {1, 0.5, 0.25, 0.125}, Isum = 1.875;
  // radius of site 1 from its window measure; others scale with |A_j| = sqrt(I_j)
  double r1;
  if (d == 1) r1 = mu1 / 2; else if (d == 2) r1 = sqrt(mu1 / M_PI); else r1 = pow(2 * mu1 / (M_PI * M_PI), 0.25);
  for (int j = 0; j < 4; j++) rad[j] = r1 * sqrt(I[j]);
  double mu[4], muW = 0; for (int j = 0; j < 4; j++) { mu[j] = wmeasure(rad[j]); muW += mu[j]; }
  double centers[6][4] = {{0.31, 0.47, 0.62, 0.21}, {0.73, 0.18, 0.37, 0.84}, {0.12, 0.66, 0.55, 0.43},
                          {0.48, 0.91, 0.26, 0.69}, {0.85, 0.34, 0.71, 0.08}, {0.27, 0.79, 0.14, 0.58}};
  double Ptot[4] = {0}, Rtot[4] = {0};
  for (int c = 0; c < nc; c++) {
    memcpy(cx, centers[c], sizeof cx);
    if (!ret) {
      long wins[4] = {0}, cap = 0;
      for (long n = 0; n < N; n++) {
        St s[4]; for (int j = 0; j < 4; j++) for (int k = 0; k < 4; k++) s[j].x[k] = ru();
        int win = -1;
        for (long t = 0; t < 1000000 && win < 0; t++) {
          double best = 1e9;
          for (int j = 0; j < 4; j++) { fwd(&s[j]); double q = ndist(&s[j], j); if (q < 1 && q < best) { best = q; win = j; } }
        }
        if (win >= 0) { wins[win]++; cap++; }
      }
      printf("forward dyn=%d d=%d centre=%d mu1=%.4g N=%ld eff=%.4f | P =", dyn, d, c, mu1, N, (double)cap / N);
      for (int j = 0; j < 4; j++) { double p = (double)wins[j] / cap; Ptot[j] += p / nc; printf(" %.4f", p); }
      // fit alpha: weighted LSQ of ln P_j vs ln I_j
      double sw = 0, sx = 0, sy = 0, sxx = 0, sxy = 0;
      for (int j = 0; j < 4; j++) { double p = (double)wins[j] / cap, w = wins[j] > 0 ? wins[j] : 1, x = log(I[j]), y = log(p);
        sw += w; sx += w * x; sy += w * y; sxx += w * x * x; sxy += w * x * y; }
      double alpha = (sw * sxy - sx * sy) / (sw * sxx - sx * sx);
      double tv = 0; for (int j = 0; j < 4; j++) tv += fabs((double)wins[j] / cap - I[j] / Isum); tv /= 2;
      printf(" | alpha=%.3f TV=%.4f\n", alpha, tv);
    } else {
      printf("return dyn=%d d=%d centre=%d mu1=%.4g 1/mu(W)=%.2f | <R>_j =", dyn, d, c, mu1, 1 / muW);
      double Pl[4];
      for (int j = 0; j < 4; j++) {
        double sum = 0;
        for (long n = 0; n < N; n++) {
          St s[4];
          for (int k = 0; k < 4; k++) { // site k: uniform, outside its window; site j: uniform inside its window
            do { for (int q = 0; q < 4; q++) s[k].x[q] = ru(); } while ((k == j) != (ndist(&s[k], k) < 1));
          }
          long R = 0;
          for (long t = 1; t < 10000000; t++) {
            int hit = 0; for (int k = 0; k < 4; k++) { bwd(&s[k]); if (ndist(&s[k], k) < 1) hit = 1; }
            if (hit) { R = t; break; }
          }
          sum += R;
        }
        double Rm = sum / N; Rtot[j] += Rm / nc; Pl[j] = mu[j] * Rm; printf(" %.2f", Rm);
      }
      double S = Pl[0] + Pl[1] + Pl[2] + Pl[3];
      printf(" | Lemma P =");
      for (int j = 0; j < 4; j++) printf(" %.4f", Pl[j] / S);
      printf("\n");
    }
  }
  if (!ret && nc > 1) { printf("centre-averaged P ="); for (int j = 0; j < 4; j++) printf(" %.4f", Ptot[j]); printf("\n"); }
  return 0;
}
