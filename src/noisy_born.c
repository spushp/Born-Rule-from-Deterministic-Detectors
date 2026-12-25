// Born rule with noise in every sector: wave function, environment, detector, preparation.
// Detector: each element a captures when its absorbed dose  D_a(t) = int kappa_a(s) [I_a(s) + b] ds
//           reaches its deficit delta_a ~ Exp(1)  (detector microstate noise; deterministic given delta).
// Wave:     psi(t) in C^E (E = n_ch * M elements), I_a = |psi_a|^2, sum I_a = 1.
//           (i) dephasing: random site energies eps_a(t) (OU, colored)  -> populations unchanged
//           (ii) hopping:  random couplings J_ab(t) (OU, colored), exact unitary Cayley step
//           (iii) collapse-type nonlinear noise on intensities (Stratonovich, colored OU), optional
//                 Wong-Zakai compensation f_a = g^2 p_a (p_a - Q)
// Environment: kappa_a(t) = kbar * (1 + s_c sig_c(t)) * (1 + s_l sig_a(t)), telegraph signals
//           (common sig_c, local independent sig_a), flip rate nu (nu = 0: static).
// Other:    background intensity b per element (non-unitary additive noise), random preparation phases.
// Output: P(channel k | click) and, when the clock is common to all elements, the pathwise estimator
//         S_k = int kappa(t) e^{-K(t)} I_k(t) dt, whose mean the theorem says equals P(K=k).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <complex.h>
#undef I
#define IU _Complex_I
#include <string.h>
#include "compat.h"

#define EMAX 64
typedef struct { uint64_t s; } rng;
static inline uint64_t nx(rng *r) { uint64_t z = (r->s += 0x9e3779b97f4a7c15ULL);
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; return z ^ (z >> 31); }
static inline double un(rng *r) { return ((nx(r) >> 11) + 0.5) * (1.0 / 9007199254740992.0); }
static inline double gs(rng *r) { double u1 = un(r), u2 = un(r); return sqrt(-2 * log(u1)) * cos(2 * M_PI * u2); }

typedef struct {
  int nch, M; double p[8];
  double dt; long runs; uint64_t seed;
  double deph, hop, tauw;          // wave: dephasing / hopping strengths, noise correlation time
  double gam, tauc; int comp;      // collapse-type noise
  double sc, sl, nu;               // environment telegraph noise
  double b; int prep;              // background, random preparation phases
} cfg;

// solve (A) x = y for complex E x E by Gaussian elimination (E small)
static void csolve(int E, double complex A[EMAX][EMAX], double complex *y) {
  for (int c = 0; c < E; c++) {
    int piv = c; for (int r = c + 1; r < E; r++) if (cabs(A[r][c]) > cabs(A[piv][c])) piv = r;
    if (piv != c) { for (int k = 0; k < E; k++) { double complex t = A[c][k]; A[c][k] = A[piv][k]; A[piv][k] = t; }
                    double complex t = y[c]; y[c] = y[piv]; y[piv] = t; }
    for (int r = c + 1; r < E; r++) { double complex f = A[r][c] / A[c][c];
      for (int k = c; k < E; k++) A[r][k] -= f * A[c][k];
      y[r] -= f * y[c]; }
  }
  for (int r = E - 1; r >= 0; r--) { double complex s = y[r]; for (int k = r + 1; k < E; k++) s -= A[r][k] * y[k]; y[r] = s / A[r][r]; }
}

static void run(const cfg *C, const char *label) {
  int E = C->nch * C->M, nch = C->nch;
  int commonclock = (C->sl == 0 && C->b == 0);
  double win[8] = {0}, est[8] = {0}, est2[8] = {0}; long clicks = 0;
#pragma omp parallel reduction(+:clicks) reduction(+:win[:8]) reduction(+:est[:8]) reduction(+:est2[:8])
  {
    rng r = { C->seed * 0x100000001b3ULL + 7777ULL * (uint64_t)omp_get_thread_num() };
#pragma omp for schedule(dynamic, 512)
    for (long n = 0; n < C->runs; n++) {
      double complex psi[EMAX]; double I[EMAX], delta[EMAX], D[EMAX], eps[EMAX], J[EMAX][EMAX], eta[EMAX], sig[EMAX];
      for (int k = 0; k < nch; k++) for (int m = 0; m < C->M; m++) {
        int a = k * C->M + m; double ph = C->prep ? 2 * M_PI * un(&r) : 0;
        psi[a] = sqrt(C->p[k] / C->M) * cexp(IU * ph); }
      for (int a = 0; a < E; a++) { I[a] = creal(psi[a] * conj(psi[a])); delta[a] = -log(un(&r)); D[a] = 0;
        eps[a] = gs(&r) / sqrt(2 * C->tauw); eta[a] = gs(&r) / sqrt(2 * C->tauc); sig[a] = un(&r) < 0.5 ? 1 : -1;
        if (C->hop > 0) for (int c = 0; c < E; c++) J[a][c] = gs(&r) / sqrt(2 * C->tauw); }
      double sigc = un(&r) < 0.5 ? 1 : -1;
      double t = 0, K = 0, S[8] = {0}; int captured = -1; double tcap = 1e300;
      double aw = exp(-C->dt / C->tauw), bw = sqrt((1 - aw * aw) / (2 * C->tauw));
      double ac = exp(-C->dt / C->tauc), bc = sqrt((1 - ac * ac) / (2 * C->tauc));
      double pflip = 1 - exp(-C->nu * C->dt);
      while (1) {
        // environment rates
        double kap[EMAX], kcom = 1.0 * (1 + C->sc * sigc);
        for (int a = 0; a < E; a++) kap[a] = kcom * (1 + C->sl * sig[a]);
        // estimator (common clock only): S_k += kappa e^{-K} I_k dt
        // detector dose and capture
        if (captured < 0) {
          for (int a = 0; a < E; a++) { double inc = kap[a] * (I[a] + C->b) * C->dt;
            if (D[a] + inc >= delta[a]) { double tc = t + C->dt * (delta[a] - D[a]) / inc; if (tc < tcap) { tcap = tc; captured = a;
                for (int k = 0; k < nch; k++) { double Ik = 0; for (int m = 0; m < C->M; m++) Ik += I[k * C->M + m]; S[k] = Ik; } } }
            D[a] += inc; }
        }
        K += kcom * C->dt; t += C->dt;
        if (captured >= 0) break;
        if (t > 400) break;
        // wave evolution
        if (C->gam > 0) { // collapse-type nonlinear noise on intensities (channels = elements, M = 1)
          double etan[EMAX]; for (int a = 0; a < E; a++) etan[a] = eta[a] * ac + bc * gs(&r);
          double F0[EMAX], Pp[EMAX], F1[EMAX], Q, se;
          Q = 0; se = 0; for (int a = 0; a < E; a++) { Q += I[a] * I[a]; se += I[a] * eta[a]; }
          for (int a = 0; a < E; a++) F0[a] = (C->comp ? C->gam * C->gam * I[a] * (I[a] - Q) : 0) + C->gam * I[a] * (eta[a] - se);
          for (int a = 0; a < E; a++) Pp[a] = I[a] + F0[a] * C->dt;
          Q = 0; se = 0; for (int a = 0; a < E; a++) { Q += Pp[a] * Pp[a]; se += Pp[a] * etan[a]; }
          for (int a = 0; a < E; a++) F1[a] = (C->comp ? C->gam * C->gam * Pp[a] * (Pp[a] - Q) : 0) + C->gam * Pp[a] * (etan[a] - se);
          double tot = 0; for (int a = 0; a < E; a++) { I[a] += 0.5 * (F0[a] + F1[a]) * C->dt; if (I[a] < 1e-300) I[a] = 1e-300; tot += I[a]; }
          for (int a = 0; a < E; a++) I[a] /= tot;
          for (int a = 0; a < E; a++) eta[a] = etan[a];
        } else if (C->hop > 0) { // unitary step with random Hamiltonian, Cayley (exactly unitary)
          double complex A[EMAX][EMAX], y[EMAX];
          for (int a = 0; a < E; a++) for (int c = 0; c < E; c++) {
            double h = (a == c) ? C->deph * eps[a] : C->hop * (a < c ? J[a][c] : J[c][a]);
            A[a][c] = (a == c ? 1.0 : 0.0) + IU * 0.5 * C->dt * h; }
          for (int a = 0; a < E; a++) { double complex s = psi[a];
            for (int c = 0; c < E; c++) { double h = (a == c) ? C->deph * eps[a] : C->hop * (a < c ? J[a][c] : J[c][a]); s -= IU * 0.5 * C->dt * h * psi[c]; }
            y[a] = s; }
          csolve(E, A, y); for (int a = 0; a < E; a++) { psi[a] = y[a]; I[a] = creal(psi[a] * conj(psi[a])); }
        } else if (C->deph > 0) { // pure dephasing: exact phase rotation
          for (int a = 0; a < E; a++) { psi[a] *= cexp(-IU * C->deph * eps[a] * C->dt); I[a] = creal(psi[a] * conj(psi[a])); }
        }
        if (C->deph > 0 || C->hop > 0) for (int a = 0; a < E; a++) { eps[a] = eps[a] * aw + bw * gs(&r); if (C->hop > 0) for (int c = a + 1; c < E; c++) J[a][c] = J[a][c] * aw + bw * gs(&r); }
        if (C->nu > 0) { if (un(&r) < pflip) sigc = -sigc; for (int a = 0; a < E; a++) if (un(&r) < pflip) sig[a] = -sig[a]; }
      }
      if (captured >= 0) { clicks++; win[captured / C->M] += 1; }
      if (commonclock) for (int k = 0; k < nch; k++) { est[k] += S[k]; est2[k] += S[k] * S[k]; }
    }
  }
  printf("%-46s", label);
  for (int k = 0; k < nch; k++) printf(" P%d=%.4f", k + 1, win[k] / clicks);
  printf("  (se %.4f)", sqrt(0.25 / clicks));
  if (commonclock) { printf(" | E[I(T*)]:"); for (int k = 0; k < nch; k++) printf(" %.4f", est[k] / clicks); }
  printf("\n"); fflush(stdout);
}

int main(int argc, char **argv) {
  long R = argc > 1 ? atol(argv[1]) : 1000000;
  int which = argc > 2 ? atoi(argv[2]) : 0;
  cfg base; memset(&base, 0, sizeof base);
  base.nch = 3; base.M = 1; base.p[0] = 0.2; base.p[1] = 0.3; base.p[2] = 0.5;
  base.dt = 0.005; base.runs = R; base.tauw = 0.2; base.tauc = 0.05;
  cfg c;
  if (which == 0 || which == 1) {
    c = base; c.seed = 1; run(&c, "A0 no noise except detector deficits");
    c = base; c.seed = 2; c.deph = 3.0; c.prep = 1; run(&c, "A1 + wave dephasing + random prep phases");
    c = base; c.seed = 3; c.deph = 3.0; c.prep = 1; c.sc = 0.8; c.nu = 0.5; run(&c, "A2 + common env telegraph (s=0.8, nu=0.5)");
    c = base; c.seed = 4; c.deph = 3.0; c.prep = 1; c.sc = 0.8; c.nu = 0; run(&c, "A3 + common env static (s=0.8)");
  }
  if (which == 0 || which == 2) {
    c = base; c.seed = 5; c.hop = 0.4; c.deph = 1.0;  run(&c, "B1 wave hopping noise (unitary)");
    c = base; c.seed = 6; c.hop = 0.4; c.deph = 1.0;  c.sc = 0.8; c.nu = 0.5; run(&c, "B2 hopping + common env telegraph");
  }
  if (which == 0 || which == 3) {
    c = base; c.seed = 7; c.sl = 0.5; c.nu = 0; run(&c, "C1 local env static (s=0.5)");
    c = base; c.seed = 8; c.sl = 0.5; c.nu = 0.5; run(&c, "C2 local env telegraph s=0.5, nu=0.5 (k*tc=1)");
    c = base; c.seed = 9; c.sl = 0.5; c.nu = 5.0; run(&c, "C3 local env telegraph s=0.5, nu=5 (k*tc=0.1)");
    c = base; c.seed = 10; c.sl = 0.25; c.nu = 0; run(&c, "C4 local env static (s=0.25)");
  }
  if (which == 0 || which == 4) {
    c = base; c.nch = 2; c.p[0] = 0.3; c.p[1] = 0.7; c.sl = 0.5; c.nu = 0;
    c.M = 1; c.seed = 11; run(&c, "D1 local static s=0.5, 2 ch x M=1");
    c.M = 4; c.seed = 12; run(&c, "D2 local static s=0.5, 2 ch x M=4");
    c.M = 16; c.seed = 13; run(&c, "D3 local static s=0.5, 2 ch x M=16");
  }
  if (which == 0 || which == 5) {
    c = base; c.seed = 14; c.b = 0.05; run(&c, "E1 background intensity b=0.05");
  }
  if (which == 0 || which == 6) {
    c = base; c.seed = 15; c.gam = sqrt(0.3); c.comp = 0; c.tauc = 0.02; c.dt = 0.002;  run(&c, "F1 collapse noise, uncompensated (g^2=0.3)");
    c = base; c.seed = 16; c.gam = sqrt(0.3); c.comp = 1; c.tauc = 0.02; c.dt = 0.002;  run(&c, "F2 collapse noise, compensated (g^2=0.3)");
  }
  if (which == 7) { // local environment noise vs kappa*tau_c (s = 0.5), tau_c = 1/(2 nu)
    double kt[] = {0.03, 0.3, 3.0, 10.0};
    for (int i = 0; i < 4; i++) { c = base; c.seed = 70 + i; c.sl = 0.5; c.nu = 1.0 / (2 * kt[i]);
      char lab[64]; sprintf(lab, "G local s=0.5 kappa*tau_c=%.2f", kt[i]); run(&c, lab); }
  }
  if (which == 8) { // spreading: 2 channels x M, static local noise s = 0.5
    int Ms[] = {2, 8};
    for (int i = 0; i < 2; i++) { c = base; c.nch = 2; c.p[0] = 0.3; c.p[1] = 0.7; c.sl = 0.5; c.nu = 0; c.M = Ms[i]; c.seed = 80 + i;
      char lab[64]; sprintf(lab, "H local static s=0.5, 2 ch x M=%d", Ms[i]); run(&c, lab); }
  }
  if (which == 9) { // collapse-type noise vs g^2
    double g2[] = {0.1, 0.6};
    for (int i = 0; i < 2; i++) for (int cp = 0; cp < 2; cp++) { c = base; c.seed = 90 + 2 * i + cp; c.gam = sqrt(g2[i]); c.comp = cp; c.tauc = 0.02; c.dt = 0.002;
      char lab[64]; sprintf(lab, "I collapse g^2=%.1f comp=%d", g2[i], cp); run(&c, lab); }
  }
  if (which == 10) { // check kappa*tau_c = 1 with new seeds and smaller time step
    c = base; c.seed = 101; c.sl = 0.5; c.nu = 0.5; run(&c, "J local s=0.5 kt=1 dt=0.005 seed101");
    c = base; c.seed = 102; c.sl = 0.5; c.nu = 0.5; c.dt = 0.0025; run(&c, "J local s=0.5 kt=1 dt=0.0025 seed102");
  }
  return 0;
}
