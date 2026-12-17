/* dsearch.c - exhaustive search for type D_N (E = Z_N of triangle type + an involutory elation inverting E).
   n = N + 1, h = (N-1)/2. Unknowns d[t][p] = j (t in Z_N, p = 1..h): "on the base line l_j, the points with b = t have a = +-p".
   Conditions (notes/d19.md section 3.3): the j in a row are distinct, the j in a column p are distinct, {j+-p} avoid t and are distinct (R1), {t+-p} avoid j and are distinct (dual R1),
   row pairs (t,t'): over the common j, the {+-p+-p'} are distinct and avoid {0,+-(t-t')}; the same for column pairs (j,j').
   usage: dsearch N sym [maxsol] [dump]   sym=1: row 0 canonical under the multipliers. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
typedef unsigned long long u64;
#define MX 64
static int N, H, SYM, DUMP;
static long long maxsol = -1;
static int d[MX][MX];            /* d[t][p] */
static int inv[MX][MX];          /* inv[j][t] = p or 0 */
static u64 rowval[MX], colval[MX], rowcov[MX], jcov[MX];
static u64 pairR[MX][MX], pairC[MX][MX];
static u64 nodes, sols, row0cnt;
static u64 depthcnt[MX*MX];
static inline int md(int x){ x %= N; if (x < 0) x += N; return x; }
static inline u64 eset(int p, int q){ return (1ULL<<md(p+q))|(1ULL<<md(p-q))|(1ULL<<md(-p+q))|(1ULL<<md(-p-q)); }

/* try to place; returns 1 and applies, or 0 with nothing changed */
static int place(int t, int p, int j){
    if (rowval[t]>>j & 1) return 0;
    if (colval[p]>>j & 1) return 0;
    int a = md(j+p), b = md(j-p);
    if (a==t || b==t) return 0;
    if ((rowcov[t]>>a | rowcov[t]>>b) & 1) return 0;
    int c1 = md(t+p), c2 = md(t-p);
    if ((jcov[j]>>c1 | jcov[j]>>c2) & 1) return 0;
    /* row pairs */
    for (int t2 = 0; t2 < N; t2++){ int q = inv[j][t2]; if (!q) continue;
        if (pairR[t][t2] & eset(p,q)) return 0; }
    /* column pairs */
    for (int q = 1; q <= H; q++){ int j2 = d[t][q]; if (j2 < 0) continue;
        if (pairC[j][j2] & eset(p,q)) return 0; }
    for (int t2 = 0; t2 < N; t2++){ int q = inv[j][t2]; if (!q) continue;
        u64 m = eset(p,q); pairR[t][t2] |= m; pairR[t2][t] |= m; }
    for (int q = 1; q <= H; q++){ int j2 = d[t][q]; if (j2 < 0) continue;
        u64 m = eset(p,q); pairC[j][j2] |= m; pairC[j2][j] |= m; }
    d[t][p] = j; inv[j][t] = p;
    rowval[t] |= 1ULL<<j; colval[p] |= 1ULL<<j;
    rowcov[t] |= (1ULL<<a)|(1ULL<<b); jcov[j] |= (1ULL<<c1)|(1ULL<<c2);
    return 1;
}
static void unplace(int t, int p, int j){
    d[t][p] = -1; inv[j][t] = 0;
    rowval[t] &= ~(1ULL<<j); colval[p] &= ~(1ULL<<j);
    rowcov[t] &= ~((1ULL<<md(j+p))|(1ULL<<md(j-p))); jcov[j] &= ~((1ULL<<md(t+p))|(1ULL<<md(t-p)));
    for (int t2 = 0; t2 < N; t2++){ int q = inv[j][t2]; if (!q) continue;
        u64 m = ~eset(p,q); pairR[t][t2] &= m; pairR[t2][t] &= m; }
    for (int q = 1; q <= H; q++){ int j2 = d[t][q]; if (j2 < 0) continue;
        u64 m = ~eset(p,q); pairC[j][j2] &= m; pairC[j2][j] &= m; }
}
static int feasible(int t, int p, int j){
    if (rowval[t]>>j & 1) return 0;
    if (colval[p]>>j & 1) return 0;
    int a = md(j+p), b = md(j-p);
    if (a==t || b==t) return 0;
    if ((rowcov[t]>>a | rowcov[t]>>b) & 1) return 0;
    int c1 = md(t+p), c2 = md(t-p);
    if ((jcov[j]>>c1 | jcov[j]>>c2) & 1) return 0;
    for (int t2 = 0; t2 < N; t2++){ int q = inv[j][t2]; if (!q) continue;
        if (pairR[t][t2] & eset(p,q)) return 0; }
    for (int q = 1; q <= H; q++){ int j2 = d[t][q]; if (j2 < 0) continue;
        if (pairC[j][j2] & eset(p,q)) return 0; }
    return 1;
}
static int gcd(int a,int b){ return b?gcd(b,a%b):a; }
static int row0_canonical(void){
    int img[MX];
    for (int m = 2; m < N; m++){ if (gcd(m,N)!=1) continue;
        for (int p = 1; p <= H; p++){ int q = md(m*p); if (q > H) q = N-q; img[q] = md(m*d[0][p]); }
        for (int p = 1; p <= H; p++){ if (img[p] < d[0][p]) return 0; if (img[p] > d[0][p]) break; }
    }
    return 1;
}
static void dump(void){
    printf("SOL");
    for (int t = 0; t < N; t++){ printf(" |"); for (int p = 1; p <= H; p++) printf(" %d", d[t][p]); }
    printf("\n"); fflush(stdout);
}
static void search(int t, int filled, int depth){
    nodes++; depthcnt[depth]++;
    if (filled == H){
        if (t == 0){ row0cnt++; if (SYM && !row0_canonical()) return; }
        if (t == N-1){ sols++; if (DUMP) dump(); if (maxsol>=0 && (long long)sols>=maxsol){ printf("maxsol reached nodes=%llu\n",nodes); exit(0);} return; }
        search(t+1, 0, depth); return;
    }
    /* MRV over empty cells of row t, and also over uncovered values s (j+p or j-p = s) */
    int bestp = -1, bestc = 1<<30; int cand[MX], bc[MX];
    for (int p = 1; p <= H; p++){ if (d[t][p] >= 0) continue;
        int c = 0; for (int j = 0; j < N; j++) if (feasible(t,p,j)) cand[c++] = j;
        if (c < bestc){ bestc = c; bestp = p; memcpy(bc, cand, c*sizeof(int)); if (c == 0) return; }
    }
    for (int i = 0; i < bestc; i++){ int j = bc[i];
        if (place(t,bestp,j)){ search(t, filled+1, depth+1); unplace(t,bestp,j); }
    }
}
int main(int argc, char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
    printf("priority class = 0x%lx\n", GetPriorityClass(GetCurrentProcess()));
#endif
    N = atoi(argv[1]); SYM = argc>2?atoi(argv[2]):1; if (argc>3) maxsol = atoll(argv[3]); DUMP = argc>4?atoi(argv[4]):0;
    H = (N-1)/2;
    memset(d,-1,sizeof d);
    for (int t = 0; t < N; t++) for (int u = 0; u < N; u++){
        pairR[t][u] = 1ULL | (1ULL<<md(t-u)) | (1ULL<<md(u-t)); pairC[t][u] = pairR[t][u]; }
    search(0,0,0);
    printf("N=%d n=%d sym=%d: row0=%llu nodes=%llu sols=%llu\n", N, N+1, SYM, row0cnt, nodes, sols);
    printf("depth profile:"); for (int i = 0; i <= N*H; i++) if (depthcnt[i]) printf(" %d:%llu", i, depthcnt[i]); printf("\n");
    return 0;
}
