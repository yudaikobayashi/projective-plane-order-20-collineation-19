// d19b.c - second, independent search for D_N (N odd) on planes of order N+1.
// Does NOT use the class table / patterns of d19.c. Works with lines as (c1, c2) pairs directly.
// Coordinates: interior point (u1,u2), on pencil lines p1(u1), p2(u2), p0((u1+u2)/2).
// interior line (c1,c2): meets S1 at s1(c1), S2 at s2(c2), S0 at s0((c1+c2)/2).
// sigma: +1 on everything; iota: (x1,x2) -> (-x2,-x1) on points and lines.
// Unknown: for each point-orbit rep (0,w), the set R_w of N-1 interior lines through it.
//  point/side-point condition: the c1's of R_w are Z_N\{0}, the c2's Z_N\{w}, the c0's Z_N\{w/2};
//  iota-closure: (c1,c2) in R_w => (w-c2, w-c1) in R_w;
//  point-pair condition: for (0,w), (s,s+w'): #common interior lines + #common pencil lines = 1.
// usage: d19b N   (prints counts; env D19B_DUMP prints solutions as the line sets)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h> /* only to lower the process priority */
#endif
typedef unsigned long long u64;
#define MN 32
#define WD 16 // words for N*N bits (N <= 31)
int N, inv2, nw;
static int md(int x) { x %= N; return x < 0 ? x + N : x; }
typedef struct { u64 b[WD]; } bits;
bits *rows[MN]; int nrows[MN], cap[MN];
bits *shf[MN]; // shf[w][i*N+s] = row i of w shifted by s
int pi[MN], usedc2[MN], usedc0[MN], curw;
static void addrow(void) {
  int w = curw, c1; bits B; memset(&B, 0, sizeof B);
  for (c1 = 1; c1 < N; c1++) { int L = c1 * N + pi[c1]; B.b[L >> 6] |= 1ULL << (L & 63); }
  if (nrows[w] == cap[w]) { cap[w] = cap[w] ? 2 * cap[w] : 256; rows[w] = realloc(rows[w], cap[w] * sizeof(bits)); }
  rows[w][nrows[w]++] = B;
}
static void genrow(int c1) {
  int w = curw;
  while (c1 < N && pi[c1] >= 0) c1++;
  if (c1 == N) { addrow(); return; }
  int c2;
  for (c2 = 0; c2 < N; c2++) {
    if (c2 == w || usedc2[c2]) continue;
    int c0 = md((c1 + c2) * inv2); if (c0 == md(w * inv2) || usedc0[c0]) continue;
    int d1 = md(w - c2), d2 = md(w - c1); // iota partner (d1, d2)
    if (d1 == c1) continue; // partner equal to itself would mean c1 + c2 = w, i.e. c0 = w/2 (excluded above)
    if (d1 == 0 || pi[d1] >= 0 || d2 == w || (usedc2[d2]) || d2 == c2) continue;
    int e0 = md((d1 + d2) * inv2); if (e0 == md(w * inv2) || usedc0[e0] || e0 == c0) continue;
    pi[c1] = c2; usedc2[c2] = 1; usedc0[c0] = 1; pi[d1] = d2; usedc2[d2] = 1; usedc0[e0] = 1;
    genrow(c1 + 1);
    pi[c1] = -1; usedc2[c2] = 0; usedc0[c0] = 0; pi[d1] = -1; usedc2[d2] = 0; usedc0[e0] = 0;
  }
}
static bits shiftb(bits *B, int s) { // lines (c1+s, c2+s)
  bits R; memset(&R, 0, sizeof R); int c1, c2;
  for (c1 = 0; c1 < N; c1++) for (c2 = 0; c2 < N; c2++) { int L = c1 * N + c2; if (B->b[L >> 6] >> (L & 63) & 1) { int M = md(c1 + s) * N + md(c2 + s); R.b[M >> 6] |= 1ULL << (M & 63); } }
  return R;
}
static int pc(bits *a, bits *b) { int i, c = 0; for (i = 0; i < nw; i++) c += __builtin_popcountll(a->b[i] & b->b[i]); return c; }
static int share(int w, int w2, int s) { // points (0,w) and (s,s+w2): number of common pencil lines
  int u1 = (s == 0), u2 = (w == md(s + w2)), u0 = (md(w * inv2) == md(s + w2 * inv2));
  return u1 + u2 + u0;
}
static int compat(int w, int i, int w2, int j) {
  int s;
  for (s = 0; s < N; s++) { if (w == w2 && s == 0) continue; if (pc(&rows[w][i], &shf[w2][j * N + s]) + share(w, w2, s) != 1) return 0; }
  return 1;
}
int choice[MN], chosen[MN]; long long nodes, sols; int dump;
int *lst[MN][MN]; int lsz[MN][MN]; // per depth, per w: surviving rows
static void rec(int depth) {
  nodes++;
  if (depth == N) { sols++;
    if (dump) { int w, c1; printf("SOL N=%d\n", N); for (w = 0; w < N; w++) { bits *B = &rows[w][choice[w]]; for (c1 = 0; c1 < N * N; c1++) if (B->b[c1 >> 6] >> (c1 & 63) & 1) printf("%d,%d ", c1 / N, c1 % N); printf("\n"); } fflush(stdout); }
    return; }
  int w, best = -1, bs = 1 << 30;
  for (w = 0; w < N; w++) if (!chosen[w] && lsz[depth][w] < bs) { bs = lsz[depth][w]; best = w; }
  w = best; if (!bs) return;
  int k, w2, t;
  chosen[w] = 1;
  for (k = 0; k < lsz[depth][w]; k++) {
    int i = lst[depth][w][k], ok = 1; choice[w] = i;
    for (w2 = 0; w2 < N && ok; w2++) {
      if (chosen[w2]) continue;
      int n2 = 0; for (t = 0; t < lsz[depth][w2]; t++) { int j = lst[depth][w2][t]; if (compat(w, i, w2, j)) lst[depth + 1][w2][n2++] = j; }
      lsz[depth + 1][w2] = n2; if (!n2) ok = 0;
    }
    if (ok) rec(depth + 1);
  }
  chosen[w] = 0;
}
int main(int argc, char **argv) {
#ifdef _WIN32
  SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
  printf("priority class = 0x%lx\n", GetPriorityClass(GetCurrentProcess()));
#endif
  N = atoi(argv[1]); inv2 = (N + 1) / 2; nw = (N * N + 63) / 64; dump = getenv("D19B_DUMP") != NULL;
  printf("N=%d n=%d\n", N, N + 1);
  int w, i, s, d;
  for (w = 0; w < N; w++) {
    curw = w; memset(pi, -1, sizeof pi); memset(usedc2, 0, sizeof usedc2); memset(usedc0, 0, sizeof usedc0);
    genrow(1);
    shf[w] = malloc((size_t)(nrows[w] ? nrows[w] : 1) * N * sizeof(bits));
    for (i = 0; i < nrows[w]; i++) for (s = 0; s < N; s++) shf[w][i * N + s] = shiftb(&rows[w][i], s);
  }
  // self condition within one orbit (pairs (0,w), (s,s+w), s != 0)
  long long tot = 0;
  for (w = 0; w < N; w++) { int n2 = 0; lst[0][w] = malloc(sizeof(int) * (nrows[w] + 1));
    for (i = 0; i < nrows[w]; i++) if (compat(w, i, w, i)) lst[0][w][n2++] = i;
    printf("w=%d: rows %d, self-consistent %d\n", w, nrows[w], n2); lsz[0][w] = n2; tot += n2; }
  for (d = 1; d <= N; d++) for (w = 0; w < N; w++) lst[d][w] = malloc(sizeof(int) * (nrows[w] + 1));
  fflush(stdout);
  rec(0);
  printf("done: nodes=%lld sols=%lld\n", nodes, sols);
  return 0;
}
