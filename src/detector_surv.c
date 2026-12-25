// Deterministic multi-element detector with click-time survival output (stability test).
// Prints, for t = 1..TMAX steps, the number of clicks with T* <= t and how many of them were in channel 1.
// Each detector element j has a deterministic chaotic internal state: an integer cat map
// (X,Y) -> (2X+Y, X+Y) mod 2^64 (hyperbolic toral automorphism on a 2^-64 lattice; Lebesgue invariant).
// Only the initial microstates are sampled, from the invariant (stationary) measure, independently
// of the incoming wave. Everything after that is deterministic.
// Field at element j: real quadratures (Psi_j, Phi_j) = A*sqrt(eps_j)*(cos a_j, sin a_j), eps_j = local
// intensity share. Drive seen by the element at step n: d = env(n)*(Psi_j cos phi_n + Phi_j sin phi_n),
// phi_n = 2*pi*x_n (internal oscillator phase). Capture at the first step with y_n < R(d), at fractional
// time n + y_n/R(d) (deterministic tie-break). First capture anywhere takes the whole quantum.
// Channel 1: M1 elements sharing intensity p; channel 2: M2 elements sharing 1-p.
// Response classes R(d): 0 smooth poly  k d^2 (1+2d)^2
//                        1 smooth trig  k (1-cos 2d)(1+0.8 sin 3d)/2
//                        2 cusp         k |d|
//                        3 quartic      k d^4
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include "compat.h"

static uint64_t splitmix(uint64_t *x) { uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }

static inline double resp(int type, double k, double d) {
  switch (type) {
    case 0: { double q = d * (1 + 2 * d); return k * q * q; }
    case 1: return k * (1 - cos(2 * d)) * (1 + 0.8 * sin(3 * d)) * 0.5;
    case 2: return k * fabs(d);
    default: return k * d * d * d * d;
  }
}

int main(int argc, char **argv) {
  if (argc < 9) { fprintf(stderr, "usage: type k p M1 M2 Ntrials ramp seed\n"); return 1; }
  int type = atoi(argv[1]); double k = atof(argv[2]), p = atof(argv[3]);
  int M1 = atoi(argv[4]), M2 = atoi(argv[5]); long N = atol(argv[6]); int ramp = atoi(argv[7]);
  uint64_t seed = strtoull(argv[8], 0, 10);
  const double A = 1.0, TWO64 = 18446744073709551616.0; const long nmax = 20000;
  int M = M1 + M2;
  long wins1 = 0, clicks = 0; double tsum = 0;
  enum { TMAX = 80 }; long cum[TMAX + 1] = {0}, cum1[TMAX + 1] = {0};
#pragma omp parallel reduction(+:wins1,clicks,tsum) reduction(+:cum[:TMAX+1],cum1[:TMAX+1])
  {
    uint64_t sm = seed * 0x100000001b3ULL + 977 * (uint64_t)omp_get_thread_num();
#pragma omp for schedule(dynamic, 256)
    for (long tr = 0; tr < N; tr++) {
      double best = 1e300; int bestch = 0;
      for (int j = 0; j < M; j++) {
        // sample this element's initial microstate from the invariant measure (and the field phase at j)
        uint64_t X = splitmix(&sm), Y = splitmix(&sm);
        double aj = 2 * M_PI * (splitmix(&sm) >> 11) * (1.0 / 9007199254740992.0);
        double amp = A * sqrt(j < M1 ? p / M1 : (1 - p) / M2);
        double Ps = amp * cos(aj), Ph = amp * sin(aj);
        long nlim = best < 1e299 ? (long)best + 1 : nmax;
        for (long n = 0; n < nlim; n++) {
          for (int it = 0; it < 3; it++) { uint64_t Xn = 2 * X + Y, Yn = X + Y; X = Xn; Y = Yn; } // deterministic
          double x = X / TWO64, y = Y / TWO64, ph = 2 * M_PI * x;
          double env = (ramp > 0 && n < ramp) ? (double)(n + 1) / ramp : 1.0;
          double d = env * (Ps * cos(ph) + Ph * sin(ph));
          double r = resp(type, k, d);
          if (y < r) { double t = n + y / r; if (t < best) { best = t; bestch = (j < M1); } break; }
        }
      }
      if (best < 1e299) { clicks++; wins1 += bestch; tsum += best;
        for (int t = 1; t <= TMAX; t++) if (best <= t) { cum[t]++; cum1[t] += bestch; } }
    }
  }
  double P1 = (double)wins1 / clicks, se = sqrt(P1 * (1 - P1) / clicks);
  printf("type=%d k=%.3g p=%.2f M1=%d M2=%d ramp=%d N=%ld | P1|click=%.4f +- %.4f | eff=%.4f | mean t=%.2f\n",
         type, k, p, M1, M2, ramp, N, P1, se, (double)clicks / N, tsum / clicks);
  for (int t = 1; t <= TMAX; t++) printf("t %d %ld %ld\n", t, cum[t], cum1[t]);
  return 0;
}
