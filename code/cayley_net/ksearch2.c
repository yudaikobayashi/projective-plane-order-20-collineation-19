/* ksearch2.c - exhaustive search for E = Z_N of triangle type with f additive (f = g = multiplication by k, Lemma F). No assumption on the group beyond E.
   Coordinates x = u, y = v; the pencils are x = c, y = c, (1-k)x + ky = c. The base line l_j has pole (0,j); P_t = (0,t).
   d[t][c] = j (c = 1..N-1): the line joining P_t and s_0(c) is l_j + c. Conditions (notes/cayley_net.md section 3):
   row t: {c+j} distinct and avoiding t, {c+kj} distinct and avoiding kt.  column j: c distinct, {t-c} distinct, {kt-c} distinct.
   row pair (t,t'): over the cells (t,c),(t',c') with the same j, e = c-c' are distinct and avoid {0, t-t', k(t-t')} (also for t = t', avoiding only 0).
   column pair (j,j'): over the cells with the same t, c'-c are distinct and avoid {0, j-j', k(j-j')}.
   Symmetry: multipliers m (d[mt][mc] = m d[t][c]). With sym=1, row 0 is restricted to those where the minimum of d[0][c]/c is attained at c = 1.
   Branching: the missing coincidence (t', e) of the current row with fewest options, or a cell if it has fewer candidates.
   usage: ksearch2 N k sym [donefile taskdepth]   with donefile the run is resumable (one task per node of row 0 at depth taskdepth). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
typedef unsigned long long u64;
#define MX 32
static int N, K, SYM, TD = -1; static char *donefile; static char *done; static long long ndone_cap, taskidx;
static int d[MX][MX], colflag[MX][MX], inv[MX], ratio[MX][MX];
static u64 rowR1[MX], rowR2[MX], colY[MX], colW[MX], pairR[MX][MX], pairC[MX][MX];
static u64 nodes, sols, row0cnt, r1min;
static int mdt[4*MX*MX];
#define md(x) mdt[(x)+2*MX*MX]
static int add[MX][MX], sub[MX][MX], mulk[MX];
static int check(int t, int c, int j){
    if (colflag[j][c] >= 0) return 0;
    int a = add[c][j], b = add[c][mulk[j]];
    if (a == t || b == mulk[t]) return 0;
    if ((rowR1[t]>>a | rowR2[t]>>b | colY[j]>>sub[t][c] | colW[j]>>sub[mulk[t]][c]) & 1) return 0;
    if (t == 0 && SYM && c != 1 && d[0][1] >= 0 && ratio[c][j] < (int)r1min) return 0;
    for (int c2 = 1; c2 < N; c2++){ int t2 = colflag[j][c2]; if (t2 < 0) continue;
        if (pairR[t][t2]>>sub[c][c2] & 1) return 0; }
    for (int c2 = 1; c2 < N; c2++){ int j2 = d[t][c2]; if (j2 < 0) continue;
        if (pairC[j][j2]>>sub[c2][c] & 1) return 0; }
    return 1;
}
static void unplace_part(int t, int c, int j, int nr, int nc){
    int k1 = 0;
    for (int c2 = 1; c2 < N && k1 < nr; c2++){ int t2 = colflag[j][c2]; if (t2 < 0) continue; k1++;
        pairR[t][t2] &= ~(1ULL<<sub[c][c2]); pairR[t2][t] &= ~(1ULL<<sub[c2][c]); }
    k1 = 0;
    for (int c2 = 1; c2 < N && k1 < nc; c2++){ int j2 = d[t][c2]; if (j2 < 0) continue; k1++;
        pairC[j][j2] &= ~(1ULL<<sub[c2][c]); pairC[j2][j] &= ~(1ULL<<sub[c][c2]); }
}
static int place(int t, int c, int j){   /* called after check() passed; places the cell while checking the pair conflicts one by one */
    int nr = 0, nc = 0;
    for (int c2 = 1; c2 < N; c2++){ int t2 = colflag[j][c2]; if (t2 < 0) continue;
        int e = sub[c][c2], f = sub[c2][c];
        if ((pairR[t][t2]>>e & 1) || (pairR[t2][t]>>f & 1)){ unplace_part(t,c,j,nr,0); return 0; }
        pairR[t][t2] |= 1ULL<<e; pairR[t2][t] |= 1ULL<<f; nr++; }
    for (int c2 = 1; c2 < N; c2++){ int j2 = d[t][c2]; if (j2 < 0) continue;
        int e = sub[c2][c], f = sub[c][c2];
        if ((pairC[j][j2]>>e & 1) || (pairC[j2][j]>>f & 1)){ unplace_part(t,c,j,nr,nc); return 0; }
        pairC[j][j2] |= 1ULL<<e; pairC[j2][j] |= 1ULL<<f; nc++; }
    d[t][c] = j; colflag[j][c] = t;
    rowR1[t] |= 1ULL<<add[c][j]; rowR2[t] |= 1ULL<<add[c][mulk[j]]; colY[j] |= 1ULL<<sub[t][c]; colW[j] |= 1ULL<<sub[mulk[t]][c];
    return 1;
}
static void unplace(int t, int c, int j){
    d[t][c] = -1; colflag[j][c] = -1;
    rowR1[t] &= ~(1ULL<<add[c][j]); rowR2[t] &= ~(1ULL<<add[c][mulk[j]]); colY[j] &= ~(1ULL<<sub[t][c]); colW[j] &= ~(1ULL<<sub[mulk[t]][c]);
    unplace_part(t,c,j,1<<30,1<<30);
}

static int pc(u64 x){ return __builtin_popcountll(x); }
static void search(int t, int filled, int depth){
    nodes++;
    if (t == 0 && depth == TD){
        long long id = taskidx++;
        if (id < ndone_cap && done[id]) return;
        u64 n0 = nodes, s0 = sols; int save = TD; TD = -2;
        search(t, filled, depth);
        TD = save;
        FILE *fp = fopen(donefile, "a"); fprintf(fp, "%lld %llu %llu\n", id, nodes-n0+1, sols-s0); fclose(fp);
        return;
    }
    u64 cm[MX]; int bestn = 1<<30, kind = -1, bc = 0, bt = 0, be = 0;
    for (int c = 1; c < N; c++){ if (d[t][c] >= 0) continue;
        u64 m = 0; for (int j = 0; j < N; j++) if (check(t,c,j)) m |= 1ULL<<j;
        if (!m) return; cm[c] = m; int n = pc(m); if (n < bestn){ bestn = n; kind = 0; bc = c; } }
    if (t == 0 && SYM && d[0][1] < 0){ kind = 0; bc = 1; bestn = pc(cm[1]); }
    else {
        for (int t2 = 0; t2 < t; t2++){ u64 need = ~pairR[t][t2] & ((1ULL<<N)-1);
            while (need){ int e = __builtin_ctzll(need); need &= need-1; int n = 0;
                for (int c = 1; c < N; c++){ if (c == e || d[t][c] >= 0) continue; if (cm[c]>>d[t2][sub[c][e]] & 1) n++; }
                if (n == 0) return; if (n < bestn){ bestn = n; kind = 1; bt = t2; be = e; } } }
        u64 need = ~pairR[t][t] & ((1ULL<<N)-1);
        while (need){ int e = __builtin_ctzll(need); need &= need-1; int n = 0;
            for (int c = 1; c < N; c++){ if (c == e) continue; int c2 = sub[c][e]; int a = d[t][c], b = d[t][c2];
                if (a >= 0 && b >= 0) continue;
                if (a >= 0) n += cm[c2]>>a & 1; else if (b >= 0) n += cm[c]>>b & 1; else n += pc(cm[c] & cm[c2]); }
            if (n == 0) return; if (n < bestn){ bestn = n; kind = 2; be = e; } }
    }
    if (filled == N-1){
        if (t == 0) row0cnt++;
        if (t == N-1){ sols++; printf("SOL k=%d", K); for (int a = 0; a < N; a++){ printf(" |"); for (int c = 1; c < N; c++) printf(" %d", d[a][c]); } printf("\n"); fflush(stdout); return; }
        search(t+1, 0, depth); return;
    }
    if (kind == 0){
        u64 m = cm[bc];
        while (m){ int j = __builtin_ctzll(m); m &= m-1;
            if (place(t,bc,j)){ u64 sv = r1min; if (t == 0 && bc == 1) r1min = ratio[1][j];
                search(t, filled+1, depth+1); r1min = sv; unplace(t,bc,j); } }
    } else if (kind == 1){
        for (int c = 1; c < N; c++){ if (c == be || d[t][c] >= 0) continue; int j = d[bt][sub[c][be]];
            if (!(cm[c]>>j & 1)) continue;
            if (place(t,c,j)){ search(t, filled+1, depth+1); unplace(t,c,j); } }
    } else {
        for (int c = 1; c < N; c++){ if (c == be) continue; int c2 = sub[c][be]; int a = d[t][c], b = d[t][c2];
            if (a >= 0 && b >= 0) continue;
            if (a >= 0){ if ((cm[c2]>>a & 1) && place(t,c2,a)){ search(t, filled+1, depth+1); unplace(t,c2,a); } }
            else if (b >= 0){ if ((cm[c]>>b & 1) && place(t,c,b)){ search(t, filled+1, depth+1); unplace(t,c,b); } }
            else { u64 m = cm[c] & cm[c2];
                while (m){ int j = __builtin_ctzll(m); m &= m-1;
                    if (place(t,c,j)){ if (check(t,c2,j) && place(t,c2,j)){ search(t, filled+2, depth+1); unplace(t,c2,j); } unplace(t,c,j); } } } }
    }
}
int main(int argc, char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
    printf("priority class = 0x%lx pid = %lu\n", GetPriorityClass(GetCurrentProcess()), GetCurrentProcessId());
#endif
    N = atoi(argv[1]); K = atoi(argv[2]); SYM = atoi(argv[3]);
    for (int x = -2*MX*MX; x < 2*MX*MX; x++){ int r = x % N; if (r < 0) r += N; mdt[x+2*MX*MX] = r; }
    for (int a = 0; a < N; a++){ mulk[a] = md(K*a); for (int b = 0; b < N; b++){ add[a][b] = md(a+b); sub[a][b] = md(a-b); } }
    for (int c = 1; c < N; c++){ inv[c] = 0; for (int x = 1; x < N; x++) if (md(c*x) == 1) inv[c] = x; }
    for (int c = 1; c < N; c++) for (int j = 0; j < N; j++) ratio[c][j] = inv[c] ? md(j*inv[c]) : N;  /* no restriction for non-unit c */
    memset(d,-1,sizeof d); memset(colflag,-1,sizeof colflag);
    for (int t = 0; t < N; t++) for (int u = 0; u < N; u++)
        pairR[t][u] = pairC[t][u] = 1ULL | (1ULL<<sub[t][u]) | (1ULL<<mulk[sub[t][u]]);
    if (argc > 5){ donefile = argv[4]; TD = atoi(argv[5]); ndone_cap = 1<<24; done = calloc(ndone_cap,1);
        FILE *fp = fopen(donefile, "r"); long long id; u64 a, b, tn = 0, ts = 0, cnt = 0;
        if (fp){ while (fscanf(fp, "%lld %llu %llu", &id, &a, &b) == 3){ done[id] = 1; tn += a; ts += b; cnt++; } fclose(fp); }
        printf("resume: %llu tasks done, nodes=%llu sols=%llu\n", cnt, tn, ts);
        search(0,0,0);
        fp = fopen(donefile, "r"); tn = ts = cnt = 0; while (fscanf(fp, "%lld %llu %llu", &id, &a, &b) == 3){ tn += a; ts += b; cnt++; } fclose(fp);
        printf("all tasks done: N=%d k=%d sym=%d tasks=%llu (of %lld) nodes=%llu sols=%llu\n", N, K, SYM, cnt, taskidx, tn, ts);
        return 0;
    }
    search(0,0,0);
    printf("ksearch N=%d k=%d sym=%d: row0=%llu nodes=%llu sols=%llu\n", N, K, SYM, row0cnt, nodes, sols);
    return 0;
}
