/* Row-side problem for type A7, E = Z_N cyclic (N prime), alpha = multiplication by AL (order 3).
   Same model as rowside.py (see there).  usage: rowside N AL nrows ncolFixed ncyc maxsol sym < sizes
   sizes: nrows lines, each ncolFixed + ncyc integers (the pencil cell of size 1 is added automatically).
   sym=1: the first fixed cell of size>=3 in row 0 contains the orbit of 1 (multiplier symmetry (ii));
          first nonempty cell of each cycle column contains 0 (translation, (i)). sym=0: translation only. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>
#define MAXC 40
#define MAXR 8
int N, AL, F, NF, NCYC, NCOL, SYM; long long maxsol;
int sz[MAXR][MAXC];
typedef struct { int n; int e[8]; } Set;
Set *ch[MAXC > 8 ? 8 : 8][2]; int nch[8][2]; /* by size; [0]=invariant sets, [1]=general sets */
Set *ch0[8]; int nch0[8];                   /* general sets containing 0 */
unsigned cover[MAXR][MAXR];
Set K[MAXR][MAXC];
long long nodes = 0, sols = 0;
int orb[64][3], norb, orbof[64];
static int diffmask(const Set *a, const Set *b, int cyc, int same, unsigned *out) {
    unsigned m = 0;
    for (int i = 0; i < a->n; i++) for (int j = 0; j < b->n; j++) {
        if (same && i == j) continue;
        int d = (a->e[i] - b->e[j] + N) % N;
        if (m >> d & 1) return 0; m |= 1u << d;
        if (cyc) { int d2 = d * AL % N, d3 = d2 * AL % N;
            if (m >> d2 & 1) return 0; m |= 1u << d2; if (m >> d3 & 1) return 0; m |= 1u << d3; }
    }
    *out = m; return 1;
}
static void gen(int size) {
    /* invariant */
    int k = size / 3, z = size % 3; int cap = 1 << 20;
    ch[size][0] = malloc(sizeof(Set) * 4096); nch[size][0] = 0;
    if (z != 2 && k <= norb) {
        int idx[8]; for (int i = 0; i < k; i++) idx[i] = i;
        while (1) {
            Set s; s.n = 0; if (z) s.e[s.n++] = 0;
            for (int i = 0; i < k; i++) for (int t = 0; t < 3; t++) s.e[s.n++] = orb[idx[i]][t];
            ch[size][0][nch[size][0]++] = s;
            int i = k - 1; while (i >= 0 && idx[i] == norb - k + i) i--;
            if (i < 0) break; idx[i]++; for (int j = i + 1; j < k; j++) idx[j] = idx[j - 1] + 1;
        }
    }
    ch[size][1] = malloc(sizeof(Set) * cap); nch[size][1] = 0;
    ch0[size] = malloc(sizeof(Set) * cap); nch0[size] = 0;
    if (size == 0) { Set s; s.n = 0; ch[0][1][nch[0][1]++] = s; ch0[0][nch0[0]++] = s; return; }
    int idx[8]; for (int i = 0; i < size; i++) idx[i] = i;
    while (1) {
        Set s; s.n = size; for (int i = 0; i < size; i++) s.e[i] = idx[i];
        if (nch[size][1] >= cap) { fprintf(stderr, "cap\n"); exit(1); }
        ch[size][1][nch[size][1]++] = s; if (idx[0] == 0) ch0[size][nch0[size]++] = s;
        int i = size - 1; while (i >= 0 && idx[i] == N - size + i) i--;
        if (i < 0) break; idx[i]++; for (int j = i + 1; j < size; j++) idx[j] = idx[j - 1] + 1;
    }
}
static int rec(int u, int c) {
    if (c == NCOL) { u++; c = 0; }
    if (u == NF) {
        unsigned full = (N == 32) ? 0xffffffffu : ((1u << N) - 1);
        for (int a = 0; a < NF; a++) { if (cover[a][a] != full - 1) { printf("BAD self\n"); exit(1); }
            for (int b = 0; b < a; b++) if (cover[b][a] != full) { printf("BAD pair\n"); exit(1); } }
        sols++;
        if (sols <= 2) { printf("SOLUTION");
            for (int a = 0; a < NF; a++) { printf(" /"); for (int j = 0; j < NCOL; j++) { printf(" {"); for (int t = 0; t < K[a][j].n; t++) printf("%s%d", t ? "," : "", K[a][j].e[t]); printf("}"); } }
            printf("\n"); fflush(stdout); }
        return sols >= maxsol;
    }
    int s = sz[u][c], cyc = c >= F;
    Set *L; int nl;
    if (!cyc) { L = ch[s][0]; nl = nch[s][0]; }
    else { int first = 1; for (int w = 0; w < u; w++) if (sz[w][c]) first = 0;
        if (first) { L = ch0[s]; nl = nch0[s]; } else { L = ch[s][1]; nl = nch[s][1]; } }
    int symfix = 0;
    if (SYM && !cyc && u == 0 && s >= 3) { symfix = 1; for (int j = 0; j < c; j++) if (sz[0][j] >= 3) symfix = 0; }
    for (int i = 0; i < nl; i++) {
        const Set *x = &L[i]; unsigned ms, ml[MAXR];
        if (symfix) { int has1 = 0; for (int t = 0; t < x->n; t++) if (x->e[t] == 1) has1 = 1; if (!has1) continue; }
        nodes++;
        if (!diffmask(x, x, cyc, 1, &ms) || (ms & cover[u][u])) continue;
        int ok = 1;
        for (int w = 0; w < u; w++) { if (!diffmask(&K[w][c], x, cyc, 0, &ml[w]) || (ml[w] & cover[w][u])) { ok = 0; break; } }
        if (!ok) continue;
        cover[u][u] |= ms; for (int w = 0; w < u; w++) cover[w][u] |= ml[w];
        K[u][c] = *x;
        if (rec(u, c + 1)) return 1;
        cover[u][u] ^= ms; for (int w = 0; w < u; w++) cover[w][u] ^= ml[w];
    }
    return 0;
}
int main(int argc, char **argv) {
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
    N = atoi(argv[1]); AL = atoi(argv[2]); NF = atoi(argv[3]); F = atoi(argv[4]); NCYC = atoi(argv[5]); maxsol = atoll(argv[6]); SYM = atoi(argv[7]);
    NCOL = F + NCYC + 1;
    for (int u = 0; u < NF; u++) { for (int c = 0; c < F + NCYC; c++) if (scanf("%d", &sz[u][c]) != 1) return 1; sz[u][NCOL - 1] = 1; }
    char seen[64] = {0}; norb = 0;
    for (int e = 1; e < N; e++) if (!seen[e]) { int a = e; for (int t = 0; t < 3; t++) { orb[norb][t] = a; seen[a] = 1; orbof[a] = norb; a = a * AL % N; } norb++; }
    for (int s = 0; s <= 7; s++) { int need = 0; for (int u = 0; u < NF; u++) for (int c = 0; c < NCOL; c++) if (sz[u][c] == s) need = 1; if (need) gen(s); }
    rec(0, 0);
    printf("priority 0x%lx N %d AL %d rows %d sym %d nodes %lld sols %lld (cap %lld)\n", GetPriorityClass(GetCurrentProcess()), N, AL, NF, SYM, nodes, sols, maxsol);
    printf("RESULT %s\n", sols ? "solution found" : "contradiction (no solution)");
    return 0;
}
