// Rigorous upper bound (and greedy lower bound) for D(n)=M(n)-H(n), n in [n0,n1].
// Fixed point: value x represented by integer X with X/K, K=2^SH. All reciprocals rounded outward.
// UB: D <= 1/(n-1) + sum_p [1/(n-u_p) - 1/p] + sum_p y_p + sum_S max(0, Delta_S - y(S)), any y>=0.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef __int128 i128;
#define SH 64
static const i128 K = ((i128)1) << SH;
static i128 rdn(long d) { return K / d; }                       // floor(K/d)
static i128 rup(long d) { return (K + d - 1) / d; }             // ceil(K/d)
static int *spf; static int NMAX;
static int *stamp; // per radical
typedef struct { int k; int p[8]; long a; i128 dhi, dlo; double dd; } Cand;
static Cand *C; static int nc;
static int *plist_start, *plist, *pcount; // prime -> cand indices
static double *y; static i128 *yfx;
static i128 *slo, *shi; // singleton bounds per prime
static int *primes; static int np;
static int cmpdd(const void *a, const void *b) {
  double x = C[*(int*)a].dd, z = C[*(int*)b].dd; return (x < z) - (x > z);
}
static double Lval(void) {
  double s = 0; for (int i = 0; i < np; i++) s += y[primes[i]];
  for (int c = 0; c < nc; c++) { double t = C[c].dd; for (int j = 0; j < C[c].k; j++) t -= y[C[c].p[j]]; if (t > 0) s += t; }
  return s;
}
int main(int argc, char **argv) {
  int n0 = atoi(argv[1]), n1 = atoi(argv[2]); int verbose = argc > 3 ? atoi(argv[3]) : 0;
  int passes = argc > 4 ? atoi(argv[4]) : 50;
  NMAX = n1 + 2;
  spf = calloc(NMAX + 1, sizeof(int));
  for (int i = 2; i <= NMAX; i++) if (!spf[i]) for (long j = i; j <= NMAX; j += i) if (!spf[j]) spf[j] = i;
  stamp = calloc(NMAX + 1, sizeof(int));
  C = malloc(sizeof(Cand) * (NMAX / 2 + 10));
  pcount = calloc(NMAX + 1, sizeof(int)); plist_start = calloc(NMAX + 2, sizeof(int)); plist = malloc(sizeof(int) * 8 * (NMAX / 2 + 10));
  y = calloc(NMAX + 1, sizeof(double)); yfx = calloc(NMAX + 1, sizeof(i128));
  slo = calloc(NMAX + 1, sizeof(i128)); shi = calloc(NMAX + 1, sizeof(i128));
  primes = malloc(sizeof(int) * (NMAX + 1));
  int *order = malloc(sizeof(int) * (NMAX / 2 + 10)); char *used = calloc(NMAX + 1, 1);
  double worst = -1; int worstn = 0; int nviol = 0;
  for (int n = n0; n <= n1; n++) {
    np = 0;
    i128 base_hi = rup(n - 1), base_lo = rdn(n - 1);
    for (int p = 2; p < n; p++) if (spf[p] == p) {
      primes[np++] = p; long u = p; while (u * p < n) u *= p;
      slo[p] = rdn(n - u); shi[p] = rup(n - u);
      base_hi += shi[p] - rdn(p); base_lo += slo[p] - rup(p);
      y[p] = 0; pcount[p] = 0;
    }
    nc = 0;
    for (long a = n - 1; 2 * (n - a) < n; a--) {
      int k = 0, ps[8]; long r = 1, t = a;
      while (t > 1) { int p = spf[t]; ps[k++] = p; r *= p; while (t % p == 0) t /= p; }
      if (k < 2) continue;
      if (stamp[r] == n) continue; stamp[r] = n;   // first hit in descending order = largest a with this radical
      i128 dhi = rup(n - a), dlo = rdn(n - a);
      for (int j = 0; j < k; j++) { dhi -= slo[ps[j]]; dlo -= shi[ps[j]]; }
      if (dhi <= 0) continue;
      Cand *c = &C[nc++]; c->k = k; c->a = a; c->dhi = dhi; c->dlo = dlo; c->dd = (double)dhi / (double)K;
      for (int j = 0; j < k; j++) { c->p[j] = ps[j]; pcount[ps[j]]++; }
    }
    // build prime -> cand lists
    int s = 0; for (int i = 0; i < np; i++) { int p = primes[i]; plist_start[p] = s; s += pcount[p]; pcount[p] = 0; }
    for (int c = 0; c < nc; c++) for (int j = 0; j < C[c].k; j++) { int p = C[c].p[j]; plist[plist_start[p] + pcount[p]++] = c; }
    // y heuristic: coordinate descent on L(y)
    double *slack = malloc(sizeof(double) * (nc + 1)); // Delta - y(S)
    for (int c = 0; c < nc; c++) slack[c] = C[c].dd;
    double Lcur = Lval();
    for (int it = 0; it < passes; it++) {
      for (int i = 0; i < np; i++) {
        int p = primes[i]; if (!pcount[p]) continue;
        double c1 = 0, c2 = 0; // largest, second largest of slack+y_p (clamped at 0)
        for (int q = 0; q < pcount[p]; q++) { int c = plist[plist_start[p] + q]; double v = slack[c] + y[p];
          if (v > c1) { c2 = c1; c1 = v; } else if (v > c2) c2 = v; }
        double ny = (it % 2 == 0) ? c2 : 0.5 * (c1 + c2);  // any point in [c2,c1] minimizes along this coordinate
        if (ny < 0) ny = 0;
        double dy = ny - y[p]; if (dy == 0) continue;
        y[p] = ny;
        for (int q = 0; q < pcount[p]; q++) slack[plist[plist_start[p] + q]] -= dy;
      }
      double Ln = Lval(); if (it > 4 && Ln > Lcur - 1e-15) { Lcur = Ln; if (it % 2 == 1) break; } Lcur = Ln;
    }
    free(slack);
    // rigorous evaluation
    i128 ub = 0;
    for (int i = 0; i < np; i++) { int p = primes[i]; double v = y[p]; if (!(v > 0)) v = 0; if (v > 4) v = 4;
      yfx[p] = (i128)ldexp(v, SH); if (yfx[p] < 0) yfx[p] = 0; ub += yfx[p]; }
    for (int c = 0; c < nc; c++) { i128 t = C[c].dhi; for (int j = 0; j < C[c].k; j++) t -= yfx[C[c].p[j]]; if (t > 0) ub += t; }
    i128 Dhi = base_hi + ub;
    // greedy lower bound
    for (int c = 0; c < nc; c++) order[c] = c;
    qsort(order, nc, sizeof(int), cmpdd);
    i128 lb = 0;
    for (int q = 0; q < nc; q++) { Cand *c = &C[order[q]]; int ok = 1;
      for (int j = 0; j < c->k; j++) if (used[c->p[j]]) ok = 0;
      if (ok && c->dlo > 0) { for (int j = 0; j < c->k; j++) used[c->p[j]] = 1; lb += c->dlo; } }
    for (int c = 0; c < nc; c++) for (int j = 0; j < C[c].k; j++) used[C[c].p[j]] = 0;
    i128 Dlo = base_lo + lb;
    double dh = (double)Dhi / (double)K, dl = (double)Dlo / (double)K;
    if (Dhi >= K) { nviol++; printf("ALERT n=%d Dhi=%.12f Dlo=%.12f\n", n, dh, dl); }
    if (n > 1000 && dh > worst) { worst = dh; worstn = n; }
    if (verbose) printf("%d %.15f %.15f gap=%.3e nc=%d\n", n, dl, dh, dh - dl, nc);
    fflush(stdout);
  }
  printf("DONE %d..%d alerts=%d worstDhi(n>1000)=%.15f at n=%d\n", n0, n1, nviol, worst, worstn);
  return 0;
}
