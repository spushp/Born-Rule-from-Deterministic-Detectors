// Accumulating deterministic detector elements: test of the coupling-order law beta = m*beta0/2.
// Element microstate: chaotic internal oscillator (integer cat map (X,Y) -> (2X+Y, X+Y) mod 2^64, iterated
// three times per step) and a conserved energy deficit s0 >= 0 below the capture threshold, drawn from the
// stationary measure: Gamma(beta0, 1), so that its density behaves as s^(beta0-1) near s = 0.
// Only the initial microstate is sampled; all later evolution is deterministic.
// The local field (Psi, Phi) = sqrt(I) (cos a, sin a) does work on the oscillator of phase phi_n = 2 pi X_n/2^64:
//   drive d_n = Psi cos phi_n + Phi sin phi_n
//   m = 1 (amplitude coupling, work of either sign):  W_{n+1} = W_n + g d_n
//   m = 2 (intensity coupling, absorption):           W_{n+1} = W_n + g d_n^2
// Capture at the first time the accumulated work reaches the deficit, W >= s0 (linear interpolation within
// the step). No field, no capture. First capture anywhere takes the whole quantum.
//
// Modes:
//   race   m beta0 g p M1 M2 N seed     -> P(K=1|click), mean click time (channel 1: M1 elements sharing p)
//   single m beta0 g I t N seed         -> F_t(I) = P(capture by step t) for one element, computed by
//                                          averaging the exact Gamma CDF of max_{n<=t} W_n over trajectories
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "compat.h"

static uint64_t splitmix(uint64_t *x) { uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static inline double unif(uint64_t *s) { return ((splitmix(s) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static const double TWO64 = 18446744073709551616.0;

static double gamma_deficit(int beta0, uint64_t *s) {         // Gamma(beta0,1), integer beta0
  double v = 0; for (int i = 0; i < beta0; i++) v -= log(unif(s)); return v; }
static double gamma_cdf(int beta0, double w) {                // P(s <= w), accurate for small w
  if (w <= 0) return 0;
  if (beta0 == 1) return -expm1(-w);
  if (w < 1e-3) return w * w / 2 - w * w * w / 3 + w * w * w * w / 8;   // 1 - e^{-w}(1+w)
  return 1 - exp(-w) * (1 + w);
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: race|single ...\n"); return 1; }
  if (!strcmp(argv[1], "race")) {
    if (argc < 10) { fprintf(stderr, "race m beta0 g p M1 M2 N seed\n"); return 1; }
    int m = atoi(argv[2]), beta0 = atoi(argv[3]); double g = atof(argv[4]), p = atof(argv[5]);
    int M1 = atoi(argv[6]), M2 = atoi(argv[7]); long N = atol(argv[8]); uint64_t seed = strtoull(argv[9], 0, 10);
    int M = M1 + M2; const long nmax = 100000; if (M > 2048) { fprintf(stderr, "M too large\n"); return 1; }
    long wins1 = 0, clicks = 0; double tsum = 0;
#pragma omp parallel reduction(+:wins1,clicks,tsum)
    {
      uint64_t sm = seed * 0x100000001b3ULL + 977 * (uint64_t)omp_get_thread_num();
#pragma omp for schedule(dynamic, 64)
      for (long tr = 0; tr < N; tr++) {
        double best = 1e300; int bestch = 0;
        uint64_t Xs[2048], Ys[2048]; double s0[2048], W[2048], Ps[2048], Ph[2048];
        for (int j = 0; j < M; j++) {
          Xs[j] = splitmix(&sm); Ys[j] = splitmix(&sm); s0[j] = gamma_deficit(beta0, &sm); W[j] = 0;
          double a = 2 * M_PI * unif(&sm), amp = sqrt(j < M1 ? p / M1 : (1 - p) / M2);
          Ps[j] = amp * cos(a); Ph[j] = amp * sin(a);
        }
        for (long n = 0; n < nmax && best > 1e299; n++) {       // all elements advance together
          for (int j = 0; j < M; j++) {
            uint64_t X = Xs[j], Y = Ys[j];
            for (int it = 0; it < 3; it++) { uint64_t Xn = 2 * X + Y, Yn = X + Y; X = Xn; Y = Yn; }
            Xs[j] = X; Ys[j] = Y;
            double ph = 2 * M_PI * (X / TWO64), d = Ps[j] * cos(ph) + Ph[j] * sin(ph);
            double dW = (m == 1) ? g * d : g * d * d;
            if (W[j] + dW >= s0[j]) { double t = n + (s0[j] - W[j]) / dW; if (t < best) { best = t; bestch = (j < M1); } }
            W[j] += dW;
          }
        }
        if (best < 1e299) { clicks++; wins1 += bestch; tsum += best; }
      }
    }
    double P1 = (double)wins1 / clicks, se = sqrt(P1 * (1 - P1) / clicks);
    printf("race m=%d beta0=%d g=%.3g p=%.2f M1=%d M2=%d N=%ld | P1|click=%.4f +- %.4f | eff=%.4f | mean t=%.2f\n",
           m, beta0, g, p, M1, M2, N, P1, se, (double)clicks / N, tsum / clicks);
  } else {
    if (argc < 9) { fprintf(stderr, "single m beta0 g I t N seed\n"); return 1; }
    int m = atoi(argv[2]), beta0 = atoi(argv[3]); double g = atof(argv[4]), I = atof(argv[5]);
    long T = atol(argv[6]), N = atol(argv[7]); uint64_t seed = strtoull(argv[8], 0, 10);
    double sum = 0, sum2 = 0;
#pragma omp parallel reduction(+:sum,sum2)
    {
      uint64_t sm = seed * 0x100000001b3ULL + 977 * (uint64_t)omp_get_thread_num();
#pragma omp for schedule(static)
      for (long tr = 0; tr < N; tr++) {
        uint64_t X = splitmix(&sm), Y = splitmix(&sm);
        double a = 2 * M_PI * unif(&sm), Ps = sqrt(I) * cos(a), Ph = sqrt(I) * sin(a);
        double W = 0, Wmax = 0;
        for (long n = 0; n < T; n++) {
          for (int it = 0; it < 3; it++) { uint64_t Xn = 2 * X + Y, Yn = X + Y; X = Xn; Y = Yn; }
          double ph = 2 * M_PI * (X / TWO64), d = Ps * cos(ph) + Ph * sin(ph);
          W += (m == 1) ? g * d : g * d * d; if (W > Wmax) Wmax = W;
        }
        double F = gamma_cdf(beta0, Wmax); sum += F; sum2 += F * F;
      }
    }
    double mean = sum / N, se = sqrt((sum2 / N - mean * mean) / N);
    printf("single m=%d beta0=%d g=%.3g I=%.3e t=%ld N=%ld | F=%.6e +- %.2e\n", m, beta0, g, I, T, N, mean, se);
  }
  return 0;
}
