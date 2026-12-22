// bfree.c - G = E x| Z3, type B (rho fixes the triangle): A-free row search.
// Row t: delta_t(c) = c1 - c0 of the line joining P_t = (0, t, f(t)) and s_0(c), c != 0.
// Conditions: R1 c + delta(c) injective, != t; R2 c + g(delta(c)) injective, != f(t);
// pair (t, t', e): #{c : delta_t(c) = delta_t'(c - e)} = tgt (1, or 0 if the two points share a pencil line).
// usage: bfree N mode(0=count,1=knuth) gsel(-1=all | index | -2 = random g per sample) samples seed [nodelimit]
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <windows.h>
#define M 25
int PER = 3, N, add[M][M], sub[M][M], om[M];
int g[M], f[M], del[M][M];
int uR1[M][M], uR2[M][M], uF[M], uFm[M];
short cnt[M][M][M];
unsigned char uCol[M][M], pu[M][M][M];
int bk[M][M * M][2], bn[M];
int reps[M], nrep, ndone, donelist[M];
int aut[2 * M][M], naut, stab[2 * M], nstab, useCol, useStab, dump;
long long nodes, sols, nodelimit = 0;
int mode, aborted;
double west, lev[1024], levsum[1024];
int maxdepth;
static unsigned long long rs = 88172645463325252ULL;
static unsigned rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (unsigned)(rs >> 11); }
static inline int tgt(int t, int t2, int e) {
  if (t == t2) return e != 0;
  return !(e == 0 || e == sub[t][t2] || e == sub[f[t]][f[t2]]);
}
static int assign_cell(int t, int c, int j) {
  int s1 = add[c][j], s2 = add[c][g[j]];
  if (s1 == t || uR1[t][s1] || s2 == f[t] || uR2[t][s2] || uCol[c][j]) return 0;
  int k;
  for (k = 0; k < bn[j]; k++) {
    int t2 = bk[j][k][0], c2 = bk[j][k][1], e = sub[c][c2];
    if (cnt[t][t2][e] >= tgt(t, t2, e)) {
      for (k--; k >= 0; k--) { t2 = bk[j][k][0]; c2 = bk[j][k][1]; e = sub[c][c2]; cnt[t][t2][e]--; cnt[t2][t][sub[0][e]]--; }
      return 0;
    }
    cnt[t][t2][e]++; cnt[t2][t][sub[0][e]]++;
  }
  { // dual conditions: column Latin, and (delta(c), delta(c2), c2 - c) unique over all rows
    int c2, bad = 0;
    for (c2 = 1; c2 < N; c2++) { int j2 = del[t][c2]; if (j2 < 0) continue; if (pu[j][j2][sub[c2][c]]) { bad = 1; break; } }
    if (bad) { for (k = 0; k < bn[j]; k++) { int t2 = bk[j][k][0], cc = bk[j][k][1], e = sub[c][cc]; cnt[t][t2][e]--; cnt[t2][t][sub[0][e]]--; } return 0; }
    for (c2 = 1; c2 < N; c2++) { int j2 = del[t][c2]; if (j2 < 0) continue; pu[j][j2][sub[c2][c]] = 1; pu[j2][j][sub[c][c2]] = 1; }
  }
  uCol[c][j] = 1;
  uR1[t][s1] = uR2[t][s2] = 1; del[t][c] = j;
  bk[j][bn[j]][0] = t; bk[j][bn[j]][1] = c; bn[j]++;
  return 1;
}
static void unassign_cell(int t, int c) {
  int j = del[t][c], k; bn[j]--;
  for (k = 0; k < bn[j]; k++) { int t2 = bk[j][k][0], c2 = bk[j][k][1], e = sub[c][c2]; cnt[t][t2][e]--; cnt[t2][t][sub[0][e]]--; }
  uR1[t][add[c][j]] = 0; uR2[t][add[c][g[j]]] = 0; del[t][c] = -1; uCol[c][j] = 0;
  { int c2; for (c2 = 1; c2 < N; c2++) { int j2 = del[t][c2]; if (j2 < 0) continue; pu[j][j2][sub[c2][c]] = 0; pu[j2][j][sub[c][c2]] = 0; } }
}
static int assign_orb(int t, int c, int j) {
  if (!assign_cell(t, c, j)) return 0;
  if (PER == 1) return 1;
  int t1 = om[t], c1 = om[c], j1 = om[j];
  if (!assign_cell(t1, c1, j1)) { unassign_cell(t, c); return 0; }
  if (!assign_cell(om[t1], om[c1], om[j1])) { unassign_cell(t1, c1); unassign_cell(t, c); return 0; }
  return 1;
}
static void unassign_orb(int t, int c) { if (PER == 1) { unassign_cell(t, c); return; } int t1 = om[t], c1 = om[c]; unassign_cell(om[t1], om[c1]); unassign_cell(t1, c1); unassign_cell(t, c); }
static void rowstart(int ri, int depth);
static void colstage(int k, int depth);
static int canon0(void);
static void visit(int depth) {
  nodes++;
  if (depth < 890) lev[depth] = west;
  if (depth > maxdepth) maxdepth = depth;
  if (nodelimit && nodes > nodelimit) aborted = 1;
}
// fill row t (rep index ri; ri = -1 is row 0)
static void fill(int ri, int depth) {
  if (aborted) return;
  int t = ri < 0 ? 0 : reps[ri];
  int bc[M], bj[M], nb = -1, i, e, c;
  for (i = 0; i < ndone && nb != 0; i++) { // most constrained deficit shift against complete rows
    int t2 = donelist[i];
    for (e = 0; e < N; e++) {
      if (cnt[t][t2][e] || !tgt(t, t2, e)) continue;
      int oc[M], oj[M], no = 0;
      for (c = 1; c < N; c++) {
        if (del[t][c] >= 0) continue;
        int c2 = sub[c][e]; if (c2 == 0) continue;
        int j = del[t2][c2], s1 = add[c][j], s2 = add[c][g[j]];
        if (s1 == t || uR1[t][s1] || s2 == f[t] || uR2[t][s2] || uCol[c][j]) continue;
        oc[no] = c; oj[no] = j; no++;
      }
      if (nb < 0 || no < nb) { nb = no; memcpy(bc, oc, sizeof(int) * no); memcpy(bj, oj, sizeof(int) * no); if (nb == 0) break; }
    }
  }
  if (nb == 0) return;
  if (nb < 0) { // no deficit: branch on a cell
    for (c = 1; c < N; c++) if (del[t][c] < 0) break;
    if (c == N) { // row complete: exact check
      int rows[3] = { t, om[t], om[om[t]] }, a, b, nr = t ? PER : 1;
      for (a = 0; a < nr; a++) {
        for (i = 0; i < ndone; i++) for (e = 0; e < N; e++) if (cnt[rows[a]][donelist[i]][e] != tgt(rows[a], donelist[i], e)) return;
        for (b = 0; b < nr; b++) for (e = 0; e < N; e++) if (cnt[rows[a]][rows[b]][e] != tgt(rows[a], rows[b], e)) return;
      }
      for (a = 0; a < nr; a++) donelist[ndone++] = rows[a];
      if (ri < 0) { if (!useStab || canon0()) colstage(0, depth); } else rowstart(ri + 1, depth);
      ndone -= nr;
      return;
    }
    nb = 0;
    for (i = 0; i < N; i++) { bc[nb] = c; bj[nb] = i; nb++; }
  }
  if (mode == 1) {
    int ok[M], nok = 0;
    for (i = 0; i < nb; i++) if (assign_orb(t, bc[i], bj[i])) { unassign_orb(t, bc[i]); ok[nok++] = i; }
    if (!nok) return;
    i = ok[rnd() % nok]; west *= nok;
    assign_orb(t, bc[i], bj[i]); visit(depth + 1); fill(ri, depth + 1); unassign_orb(t, bc[i]);
    return;
  }
  for (i = 0; i < nb; i++) if (assign_orb(t, bc[i], bj[i])) { visit(depth + 1); fill(ri, depth + 1); unassign_orb(t, bc[i]); }
}
long long rowcomplete[M];
static void rowstart(int ri, int depth) { // rows 0 and reps[0..ri-1] are complete
  if (aborted) return;
  if (mode == 1) levsum[900 + ri] += west; else rowcomplete[ri]++;
  if (ri == nrep) { sols++;
    if (dump) { int a, b; printf("SOL %d %d\n", N, PER); for (a = 0; a < N; a++) printf("%d ", g[a]); printf("\n"); for (a = 0; a < N; a++) printf("%d ", f[a]); printf("\n");
      for (a = 0; a < N; a++) { for (b = 1; b < N; b++) printf("%d ", del[a][b]); printf("\n"); } }
    return; }
  int t = reps[ri], v, ok[M], nok = 0, i;
  if (f[t] >= 0) { fill(ri, depth); return; }
  for (v = 0; v < N; v++) { if (uF[v] || uFm[sub[v][t]]) continue; ok[nok++] = v; }
  if (!nok) return;
  int lo = 0, hi = nok;
  if (mode == 1) { lo = rnd() % nok; hi = lo + 1; west *= nok; }
  for (i = lo; i < hi; i++) {
    v = ok[i];
    int tt = t, vv = v, k;
    for (k = 0; k < PER; k++) { f[tt] = vv; uF[vv] = 1; uFm[sub[vv][tt]] = 1; tt = om[tt]; vv = om[vv]; }
    visit(depth + 1); fill(ri, depth + 1);
    tt = t; vv = v;
    for (k = 0; k < PER; k++) { f[tt] = -1; uF[vv] = 0; uFm[sub[vv][tt]] = 0; tt = om[tt]; vv = om[vv]; }
  }
}
static int canon0(void) { // delta_0 lexicographically least under the stabilizer of g
  int k, c;
  for (k = 0; k < nstab; k++) { int *a = aut[stab[k]], h[M];
    for (c = 1; c < N; c++) h[a[c]] = a[del[0][c]];
    for (c = 1; c < N; c++) { if (h[c] < del[0][c]) return 0; if (h[c] > del[0][c]) break; } }
  return 1;
}
static void setf(int t, int v, int on) { int k; for (k = 0; k < PER; k++) { f[t] = on ? v : -1; uF[v] = on; uFm[sub[v][t]] = on; t = om[t]; v = om[v]; } }
static void colstage(int k, int depth) { // fixed column j = 0: for each u the row t = tau(u) with delta_t(-u) = 0
  if (aborted) return;
  if (!useCol) { rowstart(0, depth); return; }
  if (k == nrep) { int e; for (e = 1; e < N; e++) if (!pu[0][0][e]) return; if (mode == 1) levsum[950] += west; rowstart(0, depth); return; }
  int c = sub[0][reps[k]];
  if (uCol[c][0]) { colstage(k + 1, depth); return; }
  static int CT[64][M * M], CF[64][M * M]; int *ct = CT[k], *cf = CF[k], nc = 0, t, v, i;
  for (t = 1; t < N; t++) {
    if (f[t] >= 0) { ct[nc] = t; cf[nc] = -1; nc++; }
    else for (v = 0; v < N; v++) if (!uF[v] && !uFm[sub[v][t]]) { ct[nc] = t; cf[nc] = v; nc++; }
  }
  if (mode == 1) {
    int nok = 0;
    for (i = 0; i < nc; i++) { if (cf[i] >= 0) setf(ct[i], cf[i], 1); if (assign_orb(ct[i], c, 0)) { unassign_orb(ct[i], c); ct[nok] = ct[i]; cf[nok] = cf[i]; nok++; } if (cf[i] >= 0) setf(ct[i], cf[i], 0); }
    if (!nok) return;
    i = rnd() % nok; west *= nok; ct[0] = ct[i]; cf[0] = cf[i]; nc = 1;
  }
  for (i = 0; i < nc; i++) {
    int tt = ct[i], ff = cf[i];
    if (ff >= 0) setf(tt, ff, 1);
    if (assign_orb(tt, c, 0)) { visit(depth + 1); colstage(k + 1, depth + 1); unassign_orb(tt, c); }
    if (ff >= 0) setf(tt, ff, 0);
  }
}
int (*glist)[M]; long long ng, gcap;
int ug[M], ugm[M];
static void geng(int ri) {
  if (ri == nrep) { if (ng == gcap) { gcap *= 2; glist = realloc(glist, gcap * sizeof(*glist)); } memcpy(glist[ng++], g, sizeof(g)); return; }
  int t = reps[ri], v;
  for (v = 1; v < N; v++) {
    int tt = t, vv = v, k, bad = 0;
    for (k = 0; k < PER; k++) { if (ug[vv] || ugm[sub[vv][tt]]) bad = 1; g[tt] = vv; ug[vv]++; ugm[sub[vv][tt]]++; tt = om[tt]; vv = om[vv]; }
    if (!bad) geng(ri + 1);
    tt = t; vv = v;
    for (k = 0; k < PER; k++) { ug[vv]--; ugm[sub[vv][tt]]--; tt = om[tt]; vv = om[vv]; }
  }
}
static void reset(void) {
  memset(del, -1, sizeof(del)); memset(f, -1, sizeof(f)); f[0] = 0;
  memset(uF, 0, sizeof(uF)); memset(uFm, 0, sizeof(uFm)); uF[0] = uFm[0] = 1;
  nodes = 0; sols = 0; aborted = 0; maxdepth = 0;
  { int k, a; nstab = 0; for (k = 0; k < naut; k++) { for (a = 0; a < N; a++) if (aut[k][g[a]] != g[aut[k][a]]) break; if (a == N) stab[nstab++] = k; } }
}
int main(int argc, char **argv) {
  SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
  N = atoi(argv[1]); if (N < 0) { N = -N; PER = 1; } mode = atoi(argv[2]);
  long long gsel = atoll(argv[3]); int samples = atoi(argv[4]); rs ^= (unsigned long long)atoll(argv[5]) * 0x9E3779B97F4A7C15ULL;
  if (argc > 6 && mode != 2) nodelimit = atoll(argv[6]);
  int a, b, i;
  if (N == 25) {
    for (a = 0; a < 25; a++) for (b = 0; b < 25; b++) { add[a][b] = (a % 5 + b % 5) % 5 + 5 * ((a / 5 + b / 5) % 5); sub[a][b] = (a % 5 - b % 5 + 5) % 5 + 5 * ((a / 5 - b / 5 + 5) % 5); }
    for (a = 0; a < 25; a++) { int x = a % 5, y = a / 5; om[a] = (5 - y) % 5 + 5 * ((x - y + 5) % 5); } // w*(x+yw), w^2 = -w-1
  } else {
    int w = 0; for (a = 2; a < N; a++) if ((a * a * a) % N == 1) { w = a; break; }
    if (PER == 1) w = 1;
    if (!w) { printf("no omega\n"); return 1; }
    for (a = 0; a < N; a++) { for (b = 0; b < N; b++) { add[a][b] = (a + b) % N; sub[a][b] = (a - b + N) % N; } om[a] = (a * w) % N; }
  }
  int seen[M] = { 0 }; seen[0] = 1;
  for (a = 1; a < N; a++) if (!seen[a]) { reps[nrep++] = a; seen[a] = seen[om[a]] = seen[om[om[a]]] = 1; }
  gcap = 1024; glist = malloc(gcap * sizeof(*glist));
  g[0] = 0; ug[0] = 1; ugm[0] = 1; geng(0);
  printf("priority class = 0x%lx\nN=%d reps=%d equivariant orthomorphisms g: %lld\n", GetPriorityClass(GetCurrentProcess()), N, nrep, ng);
  fflush(stdout);
  // automorphisms of E normalizing <omega>: canonical g = lexicographically least among a g a^-1
  useCol = getenv("BF_COL") != NULL; useStab = getenv("BF_STAB") != NULL; dump = getenv("BF_DUMP") != NULL;
  if (N == 25) {
    int l, fr;
    for (l = 1; l < 25; l++) for (fr = 0; fr < 2; fr++) {
      for (a = 0; a < 25; a++) { int x = a % 5, y = a / 5; if (fr) { x = (x - y + 5) % 5; y = (5 - y) % 5; }
        int x2 = l % 5, y2 = l / 5; int rx = ((x * x2 - y * y2) % 5 + 5) % 5, ry = ((x * y2 + x2 * y - y * y2) % 5 + 10) % 5; aut[naut][a] = rx + 5 * ry; }
      naut++;
    }
  } else { int l; for (l = 1; l < N; l++) { int x = l, y = N; while (y) { int r = x % y; x = y; y = r; } if (x != 1) continue; for (a = 0; a < N; a++) aut[naut][a] = (a * l) % N; naut++; } }
  char *canon = calloc(ng, 1); long long ncanon = 0;
  { long long q; int k; for (q = 0; q < ng; q++) { int best = 1;
      for (k = 0; k < naut && best; k++) { int h[M]; for (a = 0; a < N; a++) h[aut[k][a]] = aut[k][glist[q][a]];
        for (a = 0; a < N; a++) { if (h[a] < glist[q][a]) { best = 0; break; } if (h[a] > glist[q][a]) break; } }
      canon[q] = best; ncanon += best; } }
  printf("canonical g (under %d automorphisms): %lld\n", naut, ncanon); fflush(stdout);
  if (mode == 2) { // resumable full run over canonical g; log file argv[6]
    char *done = calloc(ng, 1); FILE *fp = fopen(argv[6], "r"); long long q, nd, sl, tn = 0, ts = 0, ndone_g = 0;
    if (fp) { while (fscanf(fp, "%lld %lld %lld", &q, &nd, &sl) == 3) { done[q] = 1; tn += nd; ts += sl; ndone_g++; } fclose(fp); }
    nodelimit = 0; mode = 0;
    for (q = 0; q < ng; q++) { if (!canon[q] || done[q]) continue;
      memcpy(g, glist[q], sizeof(g)); reset(); fill(-1, 0);
      fp = fopen(argv[6], "a"); fprintf(fp, "%lld %lld %lld\n", q, nodes, sols); fclose(fp); tn += nodes; ts += sols; ndone_g++;
      if (sols) { printf("SOLUTION g#%lld sols=%lld\n", q, sols); fflush(stdout); } }
    printf("all canonical g done: %lld g, nodes=%lld, sols=%lld\n", ndone_g, tn, ts);
    for (i = 0; i <= nrep; i++) printf("  (this session) partial solutions with row 0 and %d row-orbits complete: %lld\n", i, rowcomplete[i]);
    return 0;
  }
  long long gi, g0 = gsel < 0 ? 0 : gsel, g1 = gsel < 0 ? ng : gsel + 1, totsol = 0, totnodes = 0;
  int s;
  if (mode == 1) {
    double sum = 0, sum2 = 0;
    for (s = 0; s < samples; s++) {
      gi = (gsel == -2) ? (long long)(rnd() % ng) : g0;
      if (gsel == -2 && useStab) while (!canon[gi]) gi = (long long)(rnd() % ng);
      memcpy(g, glist[gi], sizeof(g)); reset();
      west = (gsel == -2) ? (useStab ? (double)ncanon : (double)ng) : 1;
      for (i = 0; i < 890; i++) lev[i] = 0;
      fill(-1, 0);
      double est = 0; for (i = 0; i <= maxdepth && i < 890; i++) { est += lev[i]; levsum[i] += lev[i]; }
      sum += est; sum2 += est * est;
    }
    if (getenv("BF_PROF")) for (i = 0; i < 60; i++) if (levsum[i] > 0) printf("  depth %d: %.3g\n", i, levsum[i] / samples);
    printf("  est # (g, row 0, column 0): %.4g\n", levsum[950] / samples);
    printf("knuth: samples=%d mean nodes=%.4g (sd of mean %.3g)\n", samples, sum / samples, sqrt(fabs(sum2 / samples - (sum / samples) * (sum / samples)) / samples));
    for (i = 0; i <= nrep; i++) printf("  est # of partial solutions with row 0 and %d row-orbits complete: %.4g\n", i, levsum[900 + i] / samples);
    return 0;
  }
  for (gi = g0; gi < g1; gi++) {
    memcpy(g, glist[gi], sizeof(g)); reset();
    fill(-1, 0);
    totsol += sols; totnodes += nodes;
    if (sols || aborted || gsel >= 0) { printf("g#%lld nodes=%lld sols=%lld%s\n", gi, nodes, sols, aborted ? " ABORTED" : ""); fflush(stdout); }
  }
  printf("total: g=%lld nodes=%lld sols=%lld\n", g1 - g0, totnodes, totsol);
  for (i = 0; i <= nrep; i++) printf("  partial solutions with row 0 and %d row-orbits complete: %lld\n", i, rowcomplete[i]);
  (void)b;
  return 0;
}
