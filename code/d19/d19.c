// d19.c - plane of order n = N+1 (N odd) with D_N = <sigma, iota>:
// sigma of order N fixing a triangle, iota an involution inverting sigma (fixes V0, swaps V1, V2).
// Reduced problem (notes/d19.md section 3.2): table A[r][k] in {0} U {1..H} (H = (N-1)/2, class of +-a),
//  (R)  row r uses each class once;  (RO) {k +- a} U {r} = Z_N
//  (RR) rows r != r': classes {a+b, a-b over common columns} U {r-r'} = all classes, once each
//  (C),(CO),(CC) the same for columns (used only for pruning; implied by the row conditions).
// A row r is the translate A[r][k] = P[k-r] of a "row-0 pattern" P (a perfect matching of Z_N\{0}
// into pairs {k-a, k+a} with distinct midpoints k and distinct classes a).
// usage: d19 N mode sym [samples seed | donefile]
//   mode 0: all row-0 choices, print totals;  mode 1: Knuth estimate (samples seed);
//   mode 2: resumable full run, one line "idx nodes sols" per row-0 choice appended to donefile.
//   mode 3: statistics (for each canonical row 0, the number of shifts r with no compatible row);
//           env D19_CERT=file also writes the certificate "row-0 pattern | r" for all row-0 patterns.
//   sym 0: row 0 = any pattern (raw count of tables);  sym 1: row 0 = canonical under multipliers and
//          row 0 is the least row (canonical index) in the table.
//   env D19_DUMP: print solutions.  env D19_NOCOL: no column pruning.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#include <windows.h> /* only to lower the process priority */
#endif
typedef unsigned long long u64;
#define MN 32
int N, H, inv2;
int npat, capat; signed char (*pat)[MN]; int *canidx; // canidx[p] = index of the canonical image of p
int mul[MN], nmul;
static int md(int x) { x %= N; return x < 0 ? x + N : x; }
static int cls(int x) { x = md(x); return x == 0 ? 0 : (x < N - x ? x : N - x); }
static signed char cur[MN];
static void genpat(unsigned cov, unsigned usedk, unsigned usedc) {
  int x, y;
  if (cov == (1u << N) - 1) {
    if (npat == capat) { capat = capat ? 2 * capat : 1024; pat = realloc(pat, capat * sizeof(*pat)); }
    memcpy(pat[npat++], cur, MN); return;
  }
  for (x = 1; x < N; x++) if (!(cov >> x & 1)) break;
  for (y = x + 1; y < N; y++) {
    if (cov >> y & 1) continue;
    int k = md((x + y) * inv2), c = cls((y - x) * inv2);
    if (usedk >> k & 1 || usedc >> c & 1) continue;
    cur[k] = c; genpat(cov | 1u << x | 1u << y, usedk | 1u << k, usedc | 1u << c); cur[k] = 0;
  }
}
static int cmppat(const void *a, const void *b) { return memcmp(a, b, MN); }
static int findpat(signed char *q) { // binary search (pat sorted)
  int lo = 0, hi = npat - 1;
  while (lo <= hi) { int m = (lo + hi) / 2, c = memcmp(pat[m], q, MN); if (!c) return m; if (c < 0) lo = m + 1; else hi = m - 1; }
  return -1;
}
// compatibility of pattern p at row r and q at row r2
static int compat(int p, int r, int q, int r2) {
  unsigned used = 1u << cls(r - r2); int k, cnt = 1;
  for (k = 0; k < N; k++) {
    int a = pat[p][md(k - r)], b = pat[q][md(k - r2)];
    if (!a || !b) continue;
    int c1 = cls(a + b), c2 = cls(a - b);
    if (!c1 || !c2 || c1 == c2) return 0;
    if (used >> c1 & 1 || used >> c2 & 1) return 0;
    used |= 1u << c1 | 1u << c2; cnt += 2;
  }
  return cnt == H;
}
// search state
int row0, sym, nocol, dump, mode;
int cst[MN], cen[MN], ctot; int *cpat; // candidates of row r: global idx cst[r]..cen[r]-1, pattern cpat[i]
u64 *cmat; int W; // compat bitsets, W words per candidate
unsigned colcls[MN], colval[MN], cc[MN][MN];
int chosen[MN], choice[MN];
long long nodes, sols;
double west, est;
static u64 rs = 88172645463325252ULL;
static unsigned rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 11); }
typedef struct { unsigned cl[MN], va[MN], cc[MN][MN]; } colstate;
static int applycol(int p, int r) { // returns 0 on conflict (state may be dirty: caller restores)
  if (nocol) return 1;
  int k, k2;
  for (k = 0; k < N; k++) {
    int a = pat[p][md(k - r)]; if (!a) continue;
    unsigned v = 1u << md(r + a) | 1u << md(r - a);
    if (colcls[k] >> a & 1 || colval[k] & v) return 0;
    colcls[k] |= 1u << a; colval[k] |= v;
  }
  for (k = 0; k < N; k++) {
    int a = pat[p][md(k - r)]; if (!a) continue;
    for (k2 = k + 1; k2 < N; k2++) {
      int b = pat[p][md(k2 - r)]; if (!b) continue;
      int c1 = cls(a + b), c2 = cls(a - b);
      if (!c1 || !c2 || c1 == c2) return 0;
      unsigned m = 1u << c1 | 1u << c2;
      if (cc[k][k2] & m) return 0;
      cc[k][k2] |= m;
    }
  }
  return 1;
}
static void savecol(colstate *s) { memcpy(s->cl, colcls, sizeof colcls); memcpy(s->va, colval, sizeof colval); memcpy(s->cc, cc, sizeof cc); }
static void loadcol(colstate *s) { memcpy(colcls, s->cl, sizeof colcls); memcpy(colval, s->va, sizeof colval); memcpy(cc, s->cc, sizeof cc); }
static void printsol(void) {
  int r, k; printf("SOL N=%d\n", N);
  for (r = 0; r < N; r++) { for (k = 0; k < N; k++) printf("%d ", r == 0 ? pat[row0][k] : pat[cpat[choice[r]]][md(k - r)]); printf("\n"); }
  fflush(stdout);
}
static void rec(int depth, u64 *avail) {
  nodes++;
  if (depth == N - 1) { sols++; if (dump) printsol(); return; }
  int r, best = -1, bc = 1 << 30, i;
  for (r = 1; r < N; r++) {
    if (chosen[r]) continue;
    int c = 0; for (i = cst[r]; i < cen[r]; i++) c += avail[i >> 6] >> (i & 63) & 1;
    if (c < bc) { bc = c; best = r; if (!c) return; }
  }
  r = best;
  u64 *nav = malloc(W * sizeof(u64)); colstate *s = malloc(sizeof(colstate)); savecol(s);
  int list[4096], nl = 0;
  for (i = cst[r]; i < cen[r]; i++) if (avail[i >> 6] >> (i & 63) & 1) {
    if (applycol(cpat[i], r)) list[nl++] = i;
    loadcol(s);
  }
  if (mode == 1) { if (!nl) { free(nav); free(s); return; } west *= nl; est += west; list[0] = list[rnd() % nl]; nl = 1; }
  chosen[r] = 1;
  for (i = 0; i < nl; i++) {
    int c = list[i], w; applycol(cpat[c], r);
    for (w = 0; w < W; w++) nav[w] = avail[w] & cmat[(size_t)c * W + w];
    choice[r] = c; rec(depth + 1, nav); loadcol(s);
  }
  chosen[r] = 0; free(nav); free(s);
}
static void setup_row0(int p) { // build candidates and compat matrix for row 0 = p
  int r, q, i, j; row0 = p; ctot = 0;
  free(cpat); cpat = malloc(sizeof(int) * (size_t)N * npat);
  for (r = 1; r < N; r++) { cst[r] = ctot;
    for (q = 0; q < npat; q++) { if (sym && canidx[q] < canidx[p]) continue; if (compat(p, 0, q, r)) cpat[ctot++] = q; }
    cen[r] = ctot; }
  W = (ctot + 63) / 64; free(cmat); cmat = calloc((size_t)ctot * W, sizeof(u64));
  int rowof[1 << 16]; for (r = 1; r < N; r++) for (i = cst[r]; i < cen[r]; i++) rowof[i] = r;
  for (i = 0; i < ctot; i++) for (j = i + 1; j < ctot; j++) if (rowof[i] != rowof[j] && compat(cpat[i], rowof[i], cpat[j], rowof[j])) {
    cmat[(size_t)i * W + (j >> 6)] |= 1ULL << (j & 63); cmat[(size_t)j * W + (i >> 6)] |= 1ULL << (i & 63); }
  memset(colcls, 0, sizeof colcls); memset(cc, 0, sizeof cc);
  { int k, k2; for (k = 0; k < N; k++) { colval[k] = 1u << k; for (k2 = 0; k2 < N; k2++) cc[k][k2] = 1u << cls(k - k2); } }
  memset(chosen, 0, sizeof chosen);
}
static int run_row0(int p, long long *nd, long long *sl) { // returns 0 if row-0 pattern is unusable
  setup_row0(p); nodes = 0; sols = 0;
  if (!applycol(p, 0)) { *nd = 0; *sl = 0; return 1; }
  u64 *av = malloc(W * sizeof(u64)); memset(av, 0xff, W * sizeof(u64));
  rec(0, av); free(av); *nd = nodes; *sl = sols; return 1;
}
int main(int argc, char **argv) {
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
  printf("priority class = 0x%lx\n", GetPriorityClass(GetCurrentProcess()));
#endif
  N = atoi(argv[1]); mode = atoi(argv[2]); sym = atoi(argv[3]); H = (N - 1) / 2; inv2 = (N + 1) / 2;
  nocol = getenv("D19_NOCOL") != NULL; dump = getenv("D19_DUMP") != NULL;
  printf("N=%d n=%d mode=%d sym=%d nocol=%d\n", N, N + 1, mode, sym, nocol);
  genpat(1u, 0, 0);
  qsort(pat, npat, MN, cmppat);
  int m, p, k; for (m = 1; m < N; m++) { int x = m, y = N; while (y) { int t = x % y; x = y; y = t; } if (x == 1) mul[nmul++] = m; }
  canidx = malloc(sizeof(int) * (npat ? npat : 1)); int ncan = 0;
  for (p = 0; p < npat; p++) { int best = p; for (m = 0; m < nmul; m++) { signed char q[MN] = { 0 };
      for (k = 0; k < N; k++) if (pat[p][k]) q[md(mul[m] * k)] = cls(mul[m] * pat[p][k]);
      int j = findpat(q); if (j < 0) { printf("BUG: image not a pattern\n"); return 1; } if (j < best) best = j; }
    canidx[p] = best; ncan += best == p; }
  printf("row-0 patterns: %d (canonical under %d multipliers: %d)\n", npat, nmul, ncan); fflush(stdout);
  if (mode == 1) {
    int samples = atoi(argv[4]); rs ^= (u64)atoll(argv[5]) * 0x9E3779B97F4A7C15ULL;
    int cl[1 << 16], ncl = 0; for (p = 0; p < npat; p++) if (!sym || canidx[p] == p) cl[ncl++] = p;
    double sum = 0, sum2 = 0; int s; int last = -1;
    for (s = 0; s < samples; s++) {
      p = cl[rnd() % ncl];
      if (p != last) { setup_row0(p); last = p; }
      west = ncl; est = ncl; nodes = 0;
      memset(colcls, 0, sizeof colcls); { int k2; for (k = 0; k < N; k++) { colval[k] = 1u << k; for (k2 = 0; k2 < N; k2++) cc[k][k2] = 1u << cls(k - k2); } }
      memset(chosen, 0, sizeof chosen);
      if (applycol(p, 0)) { u64 *av = malloc(W * sizeof(u64)); memset(av, 0xff, W * sizeof(u64)); rec(0, av); free(av); }
      sum += est; sum2 += est * est;
    }
    printf("knuth: samples=%d mean nodes=%.4g (sd of mean %.3g)\n", samples, sum / samples, sqrt(fabs(sum2 / samples - (sum / samples) * (sum / samples)) / samples));
    return 0;
  }
  if (mode == 3) { // stats: for each canonical row 0, number of rows r with no compatible pattern, and the candidate counts
    int hist[MN] = { 0 }, r; long long tc = 0;
    for (p = 0; p < npat; p++) { if (canidx[p] != p) continue; setup_row0(p); int z = 0; for (r = 1; r < N; r++) { z += cst[r] == cen[r]; } hist[z]++; tc += ctot; }
    if (getenv("D19_CERT")) { FILE *cf = fopen(getenv("D19_CERT"), "w"); for (p = 0; p < npat; p++) { setup_row0(p); for (r = 1; r < N; r++) if (cst[r] == cen[r]) break;
        for (k = 0; k < N; k++) fprintf(cf, "%d ", pat[p][k]); fprintf(cf, "| %d\n", r < N ? r : -1); } fclose(cf); }
    for (r = 0; r < N; r++) if (hist[r]) printf("canonical row-0 patterns with %d empty shifts: %d\n", r, hist[r]);
    printf("total candidates over all canonical row 0 and shifts: %lld\n", tc); return 0; }
  char *done = calloc(npat, 1); FILE *fp; long long q, nd, sl, tn = 0, ts = 0, nrun = 0;
  if (mode == 2 && (fp = fopen(argv[4], "r"))) { while (fscanf(fp, "%lld %lld %lld", &q, &nd, &sl) == 3) { done[q] = 1; tn += nd; ts += sl; nrun++; } fclose(fp); }
  for (p = 0; p < npat; p++) {
    if (sym && canidx[p] != p) continue;
    if (done[p]) continue;
    run_row0(p, &nd, &sl); tn += nd; ts += sl; nrun++;
    if (mode == 2) { fp = fopen(argv[4], "a"); fprintf(fp, "%d %lld %lld\n", p, nd, sl); fclose(fp); }
    if (sl) { printf("row0 #%d: nodes=%lld sols=%lld (candidates %d)\n", p, nd, sl, ctot); fflush(stdout); }
  }
  printf("all row-0 choices done: %lld choices, nodes=%lld, sols=%lld\n", nrun, tn, ts);
  return 0;
}
