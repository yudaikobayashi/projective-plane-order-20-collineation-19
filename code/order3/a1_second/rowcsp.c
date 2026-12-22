/* bfm.c -- type B filter for G = E x| <rho> (E abelian of odd order N, rho acts on E by alpha, fixed-point-free, order 3).
   Input (stdin, whitespace separated):
     N  add[N][N]  alpha[N]  e1(normalisation element)  A[N][N]  pi[N]  pip[N]
   Labels: row t -> y_t in E, column j -> x_j in E, with y(pi t) = alpha y(t), x(pip j) = alpha x(j), fixed row/col -> 0.
   Conditions (NOTES sec.1, all necessary):
     FM :  x = -A^T y  (equivalently y = -A x);   f(y_t) = -sum_j A[t][j] g(x_j)
     ORT:  g, f are alpha-commuting orthomorphisms (g, g-id bijective, g(0)=0; same for f)
     ROW:  for each row t an  phi_t : E\{0} -> labels with |phi^{-1}(x_j)| = A[t][j],
           c+phi(c) bijective onto E\{y_t}, c+g(phi(c)) bijective onto E\{f(y_t)}, in-fibre differences = E\{0} once;
           the fixed row's phi is alpha-equivariant.
     COL:  the same for every column j with (A^T, y<->x, f<->g).
   Normalisation y(first rep row) = e1 (the centraliser of alpha acts transitively on E\{0}: valid for Z_p, F_q).
   Output: counts per stage, and the first survivors.  Usage: bfm [maxsurv_print] [rowlimit] < input
   Sets IDLE priority. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>
#define MX 64
static int N, ADD[MX][MX], NEG[MX], AL[MX], AL2[MX], e1, A[MX][MX], PI[MX], PIP[MX];
static int orb[MX];            /* alpha-orbit id of nonzero element (fixed-point-free: orbits of size 3), -1 for 0 */
static int norb;
static int r0, c0, K, rrep[MX], crep[MX];
static int MUL[MX][MX];        /* MUL[a][e] = a*e (integer multiple), a < MX */
static long long cnt_y = 0, cnt_g = 0, cnt_f = 0, cnt_rows = 0, cnt_all = 0, cnt_row_fail[2 * MX + 2], cnt_abort = 0;
static long long nodes_row = 0, nodes_call = 0; static long long rowlimit = 2000000000LL;
static int maxprint = 3, printed = 0, MODE = 0;

static int y[MX], x[MX], g[MX], f[MX];     /* y[t], x[j] labels; g, f as tables on E */
static int TY[MX][MX][MX];  /* TY[k][j][v]: contribution to X_j from y(rrep[k]) = v  (sum over the cycle) */
static int TU[MX][MX][MX];  /* TU[k][m][h]: contribution to F_k from g(x(crep[m])) = h */

/* ---------- row/column check ---------- */
static int R_lab[MX];          /* label of target index (x_j or y_t) */
static int R_cap[MX];          /* remaining capacity per label value */
static int R_G[MX];            /* g or f table */
static int R_s1, R_s2, R_eq;   /* forbidden values, equivariant flag */
static int R_used1[MX], R_used2[MX], R_diff[MX];
static int R_phi[MX];          /* phi(c) label value, -1 unassigned */
static int R_order[MX], R_nord;
static int R_abort;
static int rc_dfs(int pos) {
  nodes_row++; if (++nodes_call > rowlimit) { R_abort = 1; return 0; }
  if (pos == R_nord) return 1;
  int c = R_order[pos];
  int cs[3]; int nc = 1; cs[0] = c;
  if (R_eq) { cs[1] = AL[c]; cs[2] = AL2[c]; nc = 3; }
  for (int L = 0; L < N; L++) {
    if (R_cap[L] <= 0) continue;
    int Ls[3]; Ls[0] = L; if (R_eq) { Ls[1] = AL[L]; Ls[2] = AL2[L]; }
    /* capacity */
    int need[MX]; int ok = 1;
    if (R_eq) { if (L == 0) { if (R_cap[0] < 3) continue; } else { if (R_cap[Ls[0]] < 1) continue; } }
    int u1[3], u2[3], nd = 0, dl[64];
    for (int i = 0; i < nc && ok; i++) {
      int v1 = ADD[cs[i]][Ls[i]], v2 = ADD[cs[i]][R_G[Ls[i]]];
      if (v1 == R_s1 || R_used1[v1]) ok = 0;
      if (v2 == R_s2 || R_used2[v2]) ok = 0;
      for (int k = 0; k < i && ok; k++) if (u1[k] == v1 || u2[k] == v2) ok = 0;
      u1[i] = v1; u2[i] = v2;
    }
    if (!ok) continue;
    /* differences with existing members of the same fibre (and among the new ones) */
    for (int i = 0; i < nc && ok; i++) {
      for (int c2 = 1; c2 < N && ok; c2++) {
        int same = (R_phi[c2] == Ls[i]);
        if (!same) { for (int k = 0; k < i; k++) if (cs[k] == c2 && Ls[k] == Ls[i]) same = 1; }
        if (!same || c2 == cs[i]) continue;
        int d1 = ADD[cs[i]][NEG[c2]], d2 = NEG[d1];
        if (R_diff[d1] || R_diff[d2]) { ok = 0; break; }
        for (int q = 0; q < nd; q++) if (dl[q] == d1 || dl[q] == d2) { ok = 0; break; }
        if (!ok) break;
        dl[nd++] = d1; dl[nd++] = d2;
      }
    }
    if (!ok) continue;
    (void)need;
    for (int i = 0; i < nc; i++) { R_phi[cs[i]] = Ls[i]; R_cap[Ls[i]]--; R_used1[u1[i]] = 1; R_used2[u2[i]] = 1; }
    for (int q = 0; q < nd; q++) R_diff[dl[q]] = 1;
    int r = rc_dfs(pos + 1);
    for (int i = 0; i < nc; i++) { R_phi[cs[i]] = -1; R_cap[Ls[i]]++; R_used1[u1[i]] = 0; R_used2[u2[i]] = 0; }
    for (int q = 0; q < nd; q++) R_diff[dl[q]] = 0;
    if (r || R_abort) return r;
  }
  return 0;
}

/* MRV version for non-equivariant lines: items = unassigned domain elements c, uncovered values of space 1 and 2 */
static int Ginv[MX], mem[MX][MX], nmem[MX], assigned_c[MX];
static inline int feas(int c, int L) {
  if (R_cap[L] <= 0) return 0;
  int v1 = ADD[c][L]; if (v1 == R_s1 || R_used1[v1]) return 0;
  int v2 = ADD[c][R_G[L]]; if (v2 == R_s2 || R_used2[v2]) return 0;
  for (int q = 0; q < nmem[L]; q++) { int d = ADD[c][NEG[mem[L][q]]]; if (R_diff[d] || R_diff[NEG[d]]) return 0; }
  return 1;
}
static long long CNTMODE = 0, cntsol = 0; static int STORE = 0;
static unsigned char *sbuf = 0; static long long scnt = 0, scap = 0;
static unsigned char *store_push(void) { if (scnt == scap) { scap = scap ? 2 * scap : 4096; sbuf = realloc(sbuf, scap * MX); if (!sbuf) { fprintf(stderr, "oom\n"); exit(9); } } unsigned char *p = sbuf + scnt * MX; memset(p, 255, MX); scnt++; return p; }
static int rc_mrv(int left) {
  nodes_row++; if (++nodes_call > rowlimit) { R_abort = 1; return 0; }
  if (left == 0) {
    if (STORE) { unsigned char *p = store_push(); for (int L = 0; L < N; L++) for (int q = 0; q < nmem[L]; q++) p[mem[L][q]] = (unsigned char)L; }
    if (CNTMODE) { cntsol++; return cntsol >= CNTMODE; } return 1; }
  int best = 1 << 30, bc[MX], bl[MX], nb = 0;
  int oc[MX], ol[MX];
  /* domain items */
  for (int c = 1; c < N; c++) if (!assigned_c[c]) {
    int no = 0;
    for (int L = 0; L < N; L++) if (feas(c, L)) { oc[no] = c; ol[no] = L; no++; if (no >= best) break; }
    if (no < best) { best = no; nb = no; memcpy(bc, oc, no * sizeof(int)); memcpy(bl, ol, no * sizeof(int)); if (no == 0) return 0; }
  }
  /* space-1 items */
  for (int v = 0; v < N; v++) if (v != R_s1 && !R_used1[v]) {
    int no = 0;
    for (int c = 1; c < N; c++) if (!assigned_c[c]) { int L = ADD[v][NEG[c]]; if (feas(c, L)) { oc[no] = c; ol[no] = L; no++; if (no >= best) break; } }
    if (no < best) { best = no; nb = no; memcpy(bc, oc, no * sizeof(int)); memcpy(bl, ol, no * sizeof(int)); if (no == 0) return 0; }
  }
  /* space-2 items */
  for (int v = 0; v < N; v++) if (v != R_s2 && !R_used2[v]) {
    int no = 0;
    for (int c = 1; c < N; c++) if (!assigned_c[c]) { int L = Ginv[ADD[v][NEG[c]]]; if (feas(c, L)) { oc[no] = c; ol[no] = L; no++; if (no >= best) break; } }
    if (no < best) { best = no; nb = no; memcpy(bc, oc, no * sizeof(int)); memcpy(bl, ol, no * sizeof(int)); if (no == 0) return 0; }
  }
  for (int o = 0; o < nb; o++) {
    int c = bc[o], L = bl[o];
    int v1 = ADD[c][L], v2 = ADD[c][R_G[L]], dl[2 * MX], nd = 0;
    for (int q = 0; q < nmem[L]; q++) { int d = ADD[c][NEG[mem[L][q]]]; dl[nd++] = d; dl[nd++] = NEG[d]; }
    for (int q = 0; q < nd; q++) R_diff[dl[q]] = 1;
    R_used1[v1] = R_used2[v2] = 1; R_cap[L]--; mem[L][nmem[L]++] = c; assigned_c[c] = 1;
    int r = rc_mrv(left - 1);
    for (int q = 0; q < nd; q++) R_diff[dl[q]] = 0;
    R_used1[v1] = R_used2[v2] = 0; R_cap[L]++; nmem[L]--; assigned_c[c] = 0;
    if (r || R_abort) return r;
  }
  return 0;
}
/* is_row: 1 -> row t (targets = columns, labels x, G = g, s1 = y_t, s2 = f(y_t));
           0 -> column t (targets = rows, labels y, G = f, s1 = x_t, s2 = g(x_t)) */
static int check_line(int is_row, int t, int eq) {
  memset(R_cap, 0, sizeof R_cap);
  for (int j = 0; j < N; j++) {
    int a = is_row ? A[t][j] : A[j][t];
    int lab = is_row ? x[j] : y[j];
    R_cap[lab] += a;
  }
  for (int v = 0; v < N; v++) R_G[v] = is_row ? g[v] : f[v];
  R_s1 = is_row ? y[t] : x[t];
  R_s2 = R_G[R_s1];
  R_eq = eq;
  memset(R_used1, 0, sizeof R_used1); memset(R_used2, 0, sizeof R_used2); memset(R_diff, 0, sizeof R_diff);
  for (int c = 0; c < N; c++) R_phi[c] = -1;
  R_nord = 0;
  if (eq) { int seen[MX] = {0}; for (int c = 1; c < N; c++) if (!seen[c]) { R_order[R_nord++] = c; seen[c] = seen[AL[c]] = seen[AL2[c]] = 1; } }
  else for (int c = 1; c < N; c++) R_order[R_nord++] = c;
  R_abort = 0; nodes_call = 0;
  int r;
  if (eq) r = rc_dfs(0);
  else {
    for (int v = 0; v < N; v++) Ginv[R_G[v]] = v;
    memset(nmem, 0, sizeof nmem); memset(assigned_c, 0, sizeof assigned_c);
    r = rc_mrv(N - 1);
  }
  if (R_abort) return -1;
  return r;
}

static int gh[MX], hused[MX], dused[MX], Facc[MX][MX];
static void print_state(const char *tag) {
  printf("%s y", tag); for (int t = 0; t < N; t++) printf(" %d", y[t]);
  printf(" x"); for (int j = 0; j < N; j++) printf(" %d", x[j]);
  printf(" g"); for (int v = 0; v < N; v++) printf(" %d", g[v]);
  printf(" f"); for (int v = 0; v < N; v++) printf(" %d", f[v]);
  printf("\n"); fflush(stdout);
}
static int lines_order[2 * MX][2], nlines;
/* ================= type A1 search =================
   rho(u,v,w) = (alpha w, alpha u, alpha v), base point = the rho-fixed point P (row r0, y = 0, f(0) = 0).
   Column cycle (j, pip j, pip^2 j) with labels (a, b, c): c = -al^2 a - al b, g(a) = -al^2 b, g(b) = al a + b, g(c) = -al^2 a.
   Fixed column c0: label z, g(z) = -al^2 z.  Rows: y = -A x; need y(r0) = 0, y bijective; f(y_t) = -al^2 y(pi t);
   f - id bijective (f bijective follows).  Then line checks (rows, columns), non-equivariant.
   Normalisation: scalars commuting with alpha (centraliser, transitive on E\{0}): z in {0, e1}; if z = 0 then first cycle a = e1. */
static int xused[MX], gused[MX], gdused[MX];
static long long cnt_x = 0, cnt_ybij = 0, nodes_x = 0;
static int NEGAL2[MX];  /* -al^2 */
static void leaf_x(void) {
  cnt_x++;
  int yu[MX] = {0};
  for (int t = 0; t < N; t++) { int s = 0; for (int j = 0; j < N; j++) s = ADD[s][MUL[A[t][j]][x[j]]]; y[t] = NEG[s]; }
  if (y[r0] != 0) return;
  for (int t = 0; t < N; t++) { if (yu[y[t]]) return; yu[y[t]] = 1; }
  cnt_ybij++;
  int du[MX] = {0};
  for (int t = 0; t < N; t++) { f[y[t]] = NEGAL2[y[PI[t]]]; int d = ADD[f[y[t]]][NEG[y[t]]]; if (du[d]) return; du[d] = 1; }
  cnt_f++;
  /* consistency: FM for f */
  for (int t = 0; t < N; t++) { int s = 0; for (int j = 0; j < N; j++) s = ADD[s][MUL[A[t][j]][g[x[j]]]]; if (f[y[t]] != NEG[s]) { fprintf(stderr, "A1 FM f inconsistency\n"); exit(5); } }
  for (int q = 0; q < nlines; q++) {
    int isr = lines_order[q][0], t = lines_order[q][1];
    int r = check_line(isr, t, 0);
    if (r == 0) { cnt_row_fail[q] += 1; return; }
    if (r < 0) cnt_abort++;
    if (q == 0) cnt_rows++;
  }
  cnt_all++;
  if (printed < maxprint) { printed++; print_state("SURV"); }
}
static int try_mark(int *vals, int n, int *used) { /* all distinct and unused */
  for (int i = 0; i < n; i++) { if (used[vals[i]]) return 0; for (int k = 0; k < i; k++) if (vals[k] == vals[i]) return 0; }
  return 1; }
static int z0;
static void dfs_x(int m) {
  nodes_x++;
  if (m == K) { leaf_x(); return; }
  int j = crep[m], j1 = PIP[j], j2 = PIP[j1];
  for (int a = 0; a < N; a++) {
    if (xused[a]) continue;
    if (m == 0 && z0 == 0 && a != e1) continue;
    for (int b = 0; b < N; b++) {
      if (b == a || xused[b]) continue;
      int c = ADD[NEGAL2[a]][NEG[AL[b]]];
      int xs[3] = {a, b, c};
      if (!try_mark(xs, 3, xused)) continue;
      int gs[3] = {NEGAL2[b], ADD[AL[a]][b], NEGAL2[a]};
      if (!try_mark(gs, 3, gused)) continue;
      int ds[3] = {ADD[gs[0]][NEG[a]], ADD[gs[1]][NEG[b]], ADD[gs[2]][NEG[c]]};
      if (!try_mark(ds, 3, gdused)) continue;
      for (int i = 0; i < 3; i++) { xused[xs[i]] = gused[gs[i]] = gdused[ds[i]] = 1; g[xs[i]] = gs[i]; }
      x[j] = a; x[j1] = b; x[j2] = c;
      dfs_x(m + 1);
      for (int i = 0; i < 3; i++) { xused[xs[i]] = gused[gs[i]] = gdused[ds[i]] = 0; g[xs[i]] = -1; }
    }
  }
}

/* ---------------- row CSP (type A1, all labels fixed) ----------------
   Row t: phi_t : E\{0} -> labels (values of x).  Pair condition (rows t != t'): for every d in E,
   #{c in E\{0,d} : phi_t(c) = phi_t'(c - d)} = 1 - [d in {0, y_t - y_t', f(y_t) - f(y_t')}].
   rho (A1): phi_{pi t}( al(c + g(L) - f(y_t)) ) = -al g(L)  where L = phi_t(c).
   Rows of a rho-cycle are derived from the rep; the fixed row r0 must be self-consistent. */
static int TYPEB = 0; static int nrep; static int repr_[MX];
static long long dom_n[MX]; static unsigned char *dom[MX];
static unsigned char cur[MX][MX]; static int assigned[MX];
static int derive(const unsigned char *src, int t, unsigned char *dst) {
  for (int c = 0; c < N; c++) dst[c] = 255;
  for (int c = 1; c < N; c++) { int L = src[c]; int c2, L2;
    if (TYPEB) { c2 = AL[c]; L2 = AL[L]; } else { c2 = AL[ADD[ADD[c][g[L]]][NEG[f[y[t]]]]]; L2 = NEG[AL[g[L]]]; }
    if (c2 == 0) return 0; if (dst[c2] != 255) return 0; dst[c2] = (unsigned char)L2; }
  return 1; }
static int pair_ok(int t, int t2) {
  const unsigned char *a = cur[t], *b = cur[t2];
  int s1 = ADD[y[t]][NEG[y[t2]]], s2 = ADD[f[y[t]]][NEG[f[y[t2]]]];
  for (int d = 0; d < N; d++) {
    int want = (d == 0 || d == s1 || d == s2) ? 0 : 1, k = 0;
    for (int c = 1; c < N; c++) { int c2 = ADD[c][NEG[d]]; if (c2 == 0) continue; if (a[c] == b[c2]) { if (++k > want) return 0; } }
    if (k != want) return 0;
  }
  return 1; }
static long long csp_nodes = 0, csp_sols = 0;
static int rows_of[MX][3], nrows_of[MX];
static int csp(int lev) {
  csp_nodes++;
  if (lev == nrep) { csp_sols++; return 1; }
  int k = lev;
  for (long long s = 0; s < dom_n[k]; s++) {
    const unsigned char *p = dom[k] + s * MX;
    int ok = 1;
    int t0 = rows_of[k][0];
    memcpy(cur[t0], p, MX);
    if (nrows_of[k] == 3) { derive(cur[t0], t0, cur[rows_of[k][1]]); derive(cur[rows_of[k][1]], rows_of[k][1], cur[rows_of[k][2]]); }
    for (int i = 0; i < nrows_of[k] && ok; i++) for (int k2 = 0; k2 < lev && ok; k2++) for (int i2 = 0; i2 < nrows_of[k2] && ok; i2++)
      if (!pair_ok(rows_of[k][i], rows_of[k2][i2])) ok = 0;
    if (!ok) continue;
    if (csp(lev + 1)) return 1;
  }
  return 0; }
int main(int argc, char **argv) {
  SetPriorityClass(GetCurrentProcess(), 0x40);
  long long cap = argc > 1 ? atoll(argv[1]) : 10000000;
  if (argc > 2) rowlimit = atoll(argv[2]);
  if (argc > 3) TYPEB = atoi(argv[3]);
  if (scanf("%d", &N) != 1) return 1;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) scanf("%d", &ADD[i][j]);
  for (int i = 0; i < N; i++) scanf("%d", &AL[i]);
  scanf("%d", &e1);
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) scanf("%d", &A[i][j]);
  for (int i = 0; i < N; i++) scanf("%d", &PI[i]);
  for (int i = 0; i < N; i++) scanf("%d", &PIP[i]);
  for (int i = 0; i < N; i++) scanf("%d", &y[i]);
  for (int i = 0; i < N; i++) scanf("%d", &x[i]);
  for (int i = 0; i < N; i++) scanf("%d", &g[i]);
  for (int i = 0; i < N; i++) scanf("%d", &f[i]);
  for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) if (ADD[i][j] == 0) NEG[i] = j; AL2[i] = AL[AL[i]]; }
  for (int e = 0; e < N; e++) { MUL[0][e] = 0; for (int a = 1; a < MX; a++) MUL[a][e] = ADD[MUL[a - 1][e]][e]; }
  /* reps: fixed row first, then cycle reps; check derived rows agree with pi */
  nrep = 0; int seen[MX] = {0};
  for (int t = 0; t < N; t++) if (PI[t] == t) { rows_of[nrep][0] = t; nrows_of[nrep] = 1; repr_[nrep++] = t; seen[t] = 1; }
  for (int t = 0; t < N; t++) if (!seen[t]) { rows_of[nrep][0] = t; rows_of[nrep][1] = PI[t]; rows_of[nrep][2] = PI[PI[t]]; nrows_of[nrep] = 3; repr_[nrep++] = t; seen[t] = seen[PI[t]] = seen[PI[PI[t]]] = 1; }
  DWORD T0 = GetTickCount();
  STORE = 1; CNTMODE = cap;
  for (int k = 0; k < nrep; k++) {
    int t = rows_of[k][0];
    scnt = 0; cntsol = 0; sbuf = 0; scap = 0;
    check_line(1, t, 0);
    if (R_abort || cntsol >= cap) { printf("row %d: enumeration incomplete (%lld)\n", t, cntsol); return 3; }
    /* filter: within-cycle consistency (fixed row: self-consistent; cycle: derived rows valid + pairwise within cycle) */
    long long m = 0;
    for (long long s = 0; s < scnt; s++) {
      unsigned char *p = sbuf + s * MX; int ok = 1;
      memcpy(cur[t], p, MX);
      if (nrows_of[k] == 1) { unsigned char tmp[MX]; if (!derive(p, t, tmp) || memcmp(tmp + 1, p + 1, N - 1)) ok = 0; }
      else {
        int t1 = rows_of[k][1], t2 = rows_of[k][2];
        if (!derive(cur[t], t, cur[t1]) || !derive(cur[t1], t1, cur[t2])) ok = 0;
        else { unsigned char back[MX]; if (!derive(cur[t2], t2, back) || memcmp(back + 1, p + 1, N - 1)) ok = 0; }
        if (ok && (!pair_ok(t, t1) || !pair_ok(t, t2) || !pair_ok(t1, t2))) ok = 0;
      }
      if (ok) { memmove(sbuf + m * MX, p, MX); m++; }
    }
    dom[k] = sbuf; dom_n[k] = m;
    printf("rep %d (row %d): phi solutions %lld, after rho/within-cycle filter %lld\n", k, t, scnt, m); fflush(stdout);
    if (m == 0) { printf("CSP RESULT UNSAT (empty domain) ms %lu prio 0x%lx\n", (unsigned long)(GetTickCount() - T0), (unsigned long)GetPriorityClass(GetCurrentProcess())); return 0; }
  }
  /* order by domain size (fixed row stays where it is in the sort) */
  for (int a = 0; a < nrep; a++) for (int b = a + 1; b < nrep; b++) if (dom_n[b] < dom_n[a]) {
    long long tn = dom_n[a]; dom_n[a] = dom_n[b]; dom_n[b] = tn; unsigned char *tp = dom[a]; dom[a] = dom[b]; dom[b] = tp;
    int tr[3]; memcpy(tr, rows_of[a], sizeof tr); memcpy(rows_of[a], rows_of[b], sizeof tr); memcpy(rows_of[b], tr, sizeof tr);
    int tq = nrows_of[a]; nrows_of[a] = nrows_of[b]; nrows_of[b] = tq; }
  int r = csp(0);
  printf("CSP RESULT %s nodes %lld ms %lu prio 0x%lx\n", r ? "SAT" : "UNSAT", csp_nodes, (unsigned long)(GetTickCount() - T0), (unsigned long)GetPriorityClass(GetCurrentProcess()));
  if (r) { for (int t = 0; t < N; t++) { printf("PHI %d", t); for (int c = 1; c < N; c++) printf(" %d", cur[t][c]); printf("\n"); } }
  return 0;
}
