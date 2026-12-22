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
static int rc_mrv(int left) {
  nodes_row++; if (++nodes_call > rowlimit) { R_abort = 1; return 0; }
  if (left == 0) return 1;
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
  if (MODE == 1) { print_state("LAB"); return; }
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

/* ---- partial check of the fixed row r0 (type A1, rho-equivariant), valid at partial labelings ----
   Lines through P (y = 0, f(0) = 0): pairs (c, L), c in E\{0}; rho maps (c, L) -> (al(c + g(L)), -al g(L)).
   For a labelled column cycle with labels (x_j, x_pj, x_ppj) the label orbit is exactly this cycle (-al g(x_j) = x_pj).
   Constraints on the placed pairs (a subset of the true phi_r0 restricted to the labelled fibres):
   c distinct and != 0; c + L distinct and != 0; c + g(L) distinct and != 0; in-fibre differences distinct. */
static int PRUNE = 0, nsupp = 0, supp_cap[MX];
static long long r0_calls = 0, r0_fail = 0, r0_nodes = 0;
static int P_usedc[MX], P_u1[MX], P_u2[MX], P_diff[MX], P_mem[MX][MX], P_nmem[MX];
static int slotL[64], nslot, slotFix[64];
static int place1(int c, int L, int *undo, int *nu) {
  if (c == 0 || P_usedc[c]) return 0;
  int v1 = ADD[c][L], v2 = ADD[c][g[L]];
  if (v1 == 0 || P_u1[v1] || v2 == 0 || P_u2[v2]) return 0;
  int dl[2 * MX], nd = 0;
  for (int q = 0; q < P_nmem[L]; q++) { int d = ADD[c][NEG[P_mem[L][q]]]; if (P_diff[d] || P_diff[NEG[d]]) return 0; dl[nd++] = d; dl[nd++] = NEG[d]; }
  for (int q = 0; q < nd; q++) for (int r = q + 1; r < nd; r++) if (dl[q] == dl[r]) return 0;
  P_usedc[c] = P_u1[v1] = P_u2[v2] = 1; for (int q = 0; q < nd; q++) P_diff[dl[q]] = 1;
  P_mem[L][P_nmem[L]++] = c;
  undo[(*nu)++] = c; undo[(*nu)++] = L;
  return 1; }
static void unplace1(int c, int L) {
  int v1 = ADD[c][L], v2 = ADD[c][g[L]];
  P_nmem[L]--;
  for (int q = 0; q < P_nmem[L]; q++) { int d = ADD[c][NEG[P_mem[L][q]]]; P_diff[d] = P_diff[NEG[d]] = 0; }
  P_usedc[c] = P_u1[v1] = P_u2[v2] = 0; }
static int slot_last_c[64];
static int r0_dfs(int s) {
  r0_nodes++;
  if (s == nslot) return 1;
  int L = slotL[s];
  int cmin = (s > 0 && slotL[s - 1] == L) ? slot_last_c[s - 1] + 1 : 1;
  for (int c = cmin; c < N; c++) {
    int undo[12], nu = 0, ok = 1, cc = c, LL = L;
    for (int i = 0; i < 3 && ok; i++) { if (!place1(cc, LL, undo, &nu)) ok = 0; else { int nc = AL[ADD[cc][g[LL]]]; LL = NEG[AL[g[LL]]]; cc = nc; } }
    if (ok && (cc != c || LL != L)) ok = 0;  /* orbit must close */
    if (ok) { slot_last_c[s] = c; if (r0_dfs(s + 1)) { for (int q = nu - 2; q >= 0; q -= 2) unplace1(undo[q], undo[q + 1]); return 1; } }
    for (int q = nu - 2; q >= 0; q -= 2) unplace1(undo[q], undo[q + 1]);
  }
  return 0; }
/* mdone: number of column cycles (in crep order) already labelled */
static int r0check(int mdone) {
  r0_calls++;
  nslot = 0;
  if (A[r0][c0] > 0) { if (A[r0][c0] % 3) return 0; for (int k = 0; k < A[r0][c0] / 3; k++) slotL[nslot++] = x[c0]; }
  for (int m = 0; m < mdone && m < nsupp; m++) for (int k = 0; k < supp_cap[m]; k++) slotL[nslot++] = x[crep[m]];
  memset(P_usedc, 0, sizeof P_usedc); memset(P_u1, 0, sizeof P_u1); memset(P_u2, 0, sizeof P_u2); memset(P_diff, 0, sizeof P_diff); memset(P_nmem, 0, sizeof P_nmem);
  int r = r0_dfs(0);
  if (!r) r0_fail++;
  return r; }
static int z0;
static void dfs_x(int m) {
  nodes_x++;
  if (m == 1) { fprintf(stderr, "progress z=%d a0=%d b0=%d x %lld ybij %lld f %lld ms %lu\n", z0, x[crep[0]], x[PIP[crep[0]]], cnt_x, cnt_ybij, cnt_f, (unsigned long)GetTickCount()); }
  if (PRUNE && m <= nsupp && !r0check(m)) return;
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
int main(int argc, char **argv) {
  SetPriorityClass(GetCurrentProcess(), 0x40);
  if (argc > 1) maxprint = atoi(argv[1]);
  if (argc > 2) rowlimit = atoll(argv[2]);
  if (argc > 3) MODE = atoi(argv[3]);
  if (argc > 4) PRUNE = atoi(argv[4]);
  if (scanf("%d", &N) != 1) return 1;
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) scanf("%d", &ADD[i][j]);
  for (int i = 0; i < N; i++) scanf("%d", &AL[i]);
  scanf("%d", &e1);
  for (int i = 0; i < N; i++) for (int j = 0; j < N; j++) scanf("%d", &A[i][j]);
  for (int i = 0; i < N; i++) scanf("%d", &PI[i]);
  for (int i = 0; i < N; i++) scanf("%d", &PIP[i]);
  for (int i = 0; i < N; i++) { for (int j = 0; j < N; j++) if (ADD[i][j] == 0) NEG[i] = j; AL2[i] = AL[AL[i]]; }
  for (int i = 0; i < N; i++) NEGAL2[i] = NEG[AL2[i]];
  for (int e = 0; e < N; e++) { MUL[0][e] = 0; for (int a = 1; a < MX; a++) MUL[a][e] = ADD[MUL[a - 1][e]][e]; }
  r0 = c0 = -1; K = 0; int K2 = 0;
  { int seen[MX] = {0}; for (int t = 0; t < N; t++) { if (seen[t]) continue; if (PI[t] == t) { if (r0 >= 0) { fprintf(stderr, "2 fixed rows\n"); return 2; } r0 = t; seen[t] = 1; } else { rrep[K++] = t; seen[t] = seen[PI[t]] = seen[PI[PI[t]]] = 1; } } }
  { int seen[MX] = {0}; for (int j = 0; j < N; j++) { if (seen[j]) continue; if (PIP[j] == j) { c0 = j; seen[j] = 1; } else { crep[K2++] = j; seen[j] = seen[PIP[j]] = seen[PIP[PIP[j]]] = 1; } } }
  if (r0 < 0 || c0 < 0 || K != K2) { fprintf(stderr, "structure mismatch\n"); return 2; }
  if (PRUNE) { /* support cycles of r0 first, larger cap first */
    for (int a = 0; a < K; a++) for (int b = a + 1; b < K; b++) if (A[r0][crep[b]] > A[r0][crep[a]]) { int t_ = crep[a]; crep[a] = crep[b]; crep[b] = t_; }
    nsupp = 0; for (int m = 0; m < K; m++) if (A[r0][crep[m]] > 0) { supp_cap[m] = A[r0][crep[m]]; nsupp++; }
    fprintf(stderr, "prune: r0 support cycles %d caps", nsupp); for (int m = 0; m < nsupp; m++) fprintf(stderr, " %d", supp_cap[m]); fprintf(stderr, " fixedcol %d\n", A[r0][c0]); }
  for (int t = 0; t < N; t++) for (int j = 0; j < N; j++) if (A[PI[t]][PIP[j]] != A[t][j]) { fprintf(stderr, "A not rho-symmetric\n"); return 2; }
  nlines = 0;
  lines_order[nlines][0] = 1; lines_order[nlines++][1] = r0;
  lines_order[nlines][0] = 0; lines_order[nlines++][1] = c0;
  for (int k = 0; k < K; k++) { lines_order[nlines][0] = 1; lines_order[nlines++][1] = rrep[k]; lines_order[nlines][0] = 0; lines_order[nlines++][1] = crep[k];
    lines_order[nlines][0] = 1; lines_order[nlines++][1] = PI[rrep[k]]; lines_order[nlines][0] = 0; lines_order[nlines++][1] = PIP[crep[k]];
    lines_order[nlines][0] = 1; lines_order[nlines++][1] = PI[PI[rrep[k]]]; lines_order[nlines][0] = 0; lines_order[nlines++][1] = PIP[PIP[crep[k]]]; }
  DWORD t0 = GetTickCount();
  for (int zz = 0; zz < 2; zz++) {
    int z = zz == 0 ? 0 : e1; z0 = z;
    memset(xused, 0, sizeof xused); memset(gused, 0, sizeof gused); memset(gdused, 0, sizeof gdused);
    for (int v = 0; v < N; v++) g[v] = -1;
    int gz = NEGAL2[z], dz = ADD[gz][NEG[z]];
    xused[z] = 1; gused[gz] = 1; gdused[dz] = 1; g[z] = gz; x[c0] = z;
    dfs_x(0);
  }
  printf("R0CHECK calls %lld fail %lld nodes %lld\n", r0_calls, r0_fail, r0_nodes);
  printf("RESULT N %d x %lld ybij %lld f %lld row0 %lld all %lld nodes_x %lld nodes_row %lld ms %lu prio 0x%lx\n", N, cnt_x, cnt_ybij, cnt_f, cnt_rows, cnt_all, nodes_x, nodes_row,
         (unsigned long)(GetTickCount() - t0), (unsigned long)GetPriorityClass(GetCurrentProcess()));
  printf("FAILS"); for (int q = 0; q < nlines; q++) printf(" %lld", cnt_row_fail[q]); printf(" aborted %lld\n", cnt_abort);
  return 0;
}
