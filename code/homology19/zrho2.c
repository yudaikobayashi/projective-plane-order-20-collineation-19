/* zrho.c — homology group H = Z_N (N = n-1 odd) of a plane of order n, normalised by rho of order 3.
   Symmetric form: W = (w_ik), i != k in 0..N+1, w_ik = w_ki in Z_N, rows i != j: {w_ik - w_jk : k != i,j} = Z_N.
   rho: index permutation pi (FIX fixed indices 0..FIX-1, then 3-cycles (a, a+1, a+2)), multiplier M (M^3 = 1 mod N):
        w_{pi i, pi k} = M * w_ik.
   usage: zrho2 N FIX M classfile [maxnodes_per_class]     env NOGAUGE=1: no gauge fixing; PRINT=k: print first k solutions
   cases for N = 19:  (A) FIX=0 M=1,  (B1) FIX=3 M=7,  (B2) FIX=0 M=7. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _WIN32
#include <windows.h>
#endif
typedef unsigned long long u64;
#define MX 36
#define MV 700
static int N, V, FIX, M, M2, nogauge = 0, nprint = 0;
static int w[MX][MX], pi[MX];
static unsigned um[MX][MX];           /* um[i][j]: used differences w_ik - w_jk */
static int nv, va[MV][3], vb[MV][3], vsz[MV], vrow[MV], vfixed[MV], vval[MV], varof[MX][MX];
static u64 nodes, sols, limit; static int hitlimit; static double prof[MV];
static u64 rs = 88172645463325252ULL;
static u64 rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int md(int a){ a %= N; return a < 0 ? a+N : a; }
/* set one cell {a,b} = x; returns 0 on conflict (state then partially updated: caller must call unset_cell) */
static int set_cell(int a, int b, int x){
    int ok = 1;
    w[a][b] = w[b][a] = x;
    for (int k = 0; k < V; k++){ if (k == a || k == b) continue;
        if (w[a][k] >= 0){ int d = md(x - w[a][k]);           /* rows b,k at column a */
            if (um[b][k]>>d & 1) ok = 0; um[b][k] ^= 1u<<d; um[k][b] ^= 1u<<md(-d); if (!ok){ um[b][k] ^= 1u<<d; um[k][b] ^= 1u<<md(-d); /* mark where we stopped */ w[a][b] = w[b][a] = -2 - k*2; return 0; } }
        if (w[b][k] >= 0){ int d = md(x - w[b][k]);           /* rows a,k at column b */
            if (um[a][k]>>d & 1) ok = 0; um[a][k] ^= 1u<<d; um[k][a] ^= 1u<<md(-d); if (!ok){ um[a][k] ^= 1u<<d; um[k][a] ^= 1u<<md(-d); w[a][b] = w[b][a] = -2 - k*2 - 1; return 0; } }
    }
    return 1;
}
static void unset_cell(int a, int b, int x){
    int stopk = V, stophalf = 0;
    if (w[a][b] <= -2){ int c = -2 - w[a][b]; stopk = c/2; stophalf = c&1; }
    w[a][b] = w[b][a] = -1;
    for (int k = 0; k < V; k++){ if (k == a || k == b) continue;
        if (k > stopk) break;
        if (w[a][k] >= 0){ if (k == stopk && stophalf == 0) break; int d = md(x - w[a][k]); um[b][k] ^= 1u<<d; um[k][b] ^= 1u<<md(-d); }
        if (w[b][k] >= 0){ if (k == stopk) break; int d = md(x - w[b][k]); um[a][k] ^= 1u<<d; um[k][a] ^= 1u<<md(-d); }
    }
}
static int set_var(int v, int x){
    int y = x;
    for (int s = 0; s < vsz[v]; s++){
        if (!set_cell(va[v][s], vb[v][s], y)){ unset_cell(va[v][s], vb[v][s], y);
            int z = x; for (int r = 0; r < s; r++){ unset_cell(va[v][r], vb[v][r], z); z = z*M % N; } return 0; }
        y = y*M % N; }
    vval[v] = x; return 1;
}
static void unset_var(int v){ int z = vval[v]; int zs[3]; for (int s = 0; s < vsz[v]; s++){ zs[s] = z; z = z*M % N; }
    for (int s = vsz[v]-1; s >= 0; s--) unset_cell(va[v][s], vb[v][s], zs[s]); vval[v] = -1; }
static unsigned FULL, *mulperm[3];
static inline unsigned rotl(unsigned mk, int r){ return r ? ((mk << r) | (mk >> (N - r))) & FULL : mk; }
/* superset of the candidates of v (interactions between the cells of v itself are not checked here; set_var checks them) */
static unsigned cand(int v){
    unsigned m = FULL;
    for (int s = 0; s < vsz[v] && m; s++){ int a = va[v][s], b = vb[v][s]; unsigned F = 0;
        for (int k = 0; k < V; k++){ if (k == a || k == b) continue;
            if (w[a][k] >= 0) F |= rotl(um[b][k], w[a][k]);
            if (w[b][k] >= 0) F |= rotl(um[a][k], w[b][k]); }
        unsigned ok = FULL & ~F;              /* allowed values y of the cell; x = y * M^{-s} */
        m &= s ? mulperm[s][ok] : ok; }
    if (vsz[v] == 1){ unsigned z = 0; for (int x = 0; x < N; x++) if (md(x*(M-1)) == 0) z |= 1u<<x; m &= z; }
    return m;
}
static int order[MV], grp[MV], ngrp, gstart[MV+1];
static int pick(int g, int *pv, unsigned *pm){
    int bn = 1<<30, found = 0;
    for (int t = gstart[g]; t < gstart[g+1]; t++){ int v = order[t]; if (vval[v] >= 0) continue; found = 1;
        unsigned m = cand(v); int n = __builtin_popcount(m); if (n < bn){ bn = n; *pv = v; *pm = m; if (!n) return 1; } }
    return found;
}
static void printsol(void){ printf("SOL"); for (int i = 0; i < V; i++) for (int k = i+1; k < V; k++) printf(" %d", w[i][k]); printf("\n"); }
static void go(int g, int depth){
    if (hitlimit) return; nodes++; if (limit && nodes > limit){ hitlimit = 1; return; }
    int v; unsigned m;
    while (g < ngrp && !pick(g, &v, &m)) g++;
    if (g >= ngrp){ sols++; if ((long long)sols <= nprint) printsol(); return; }
    while (m){ int x = __builtin_ctz(m); m &= m-1; if (!set_var(v, x)) continue; go(g, depth+1); unset_var(v); }
}
static double knuth(void){
    double est = 1, wt = 1; int g = 0, st[MV], sp = 0;
    for(;;){ int v; unsigned m;
        while (g < ngrp && !pick(g, &v, &m)) g++;
        if (g >= ngrp) break;
        int n = __builtin_popcount(m); if (!n) break;
        wt *= n; est += wt; prof[sp] += wt; int r = rnd() % n; while (r--) m &= m-1; set_var(v, __builtin_ctz(m)); st[sp++] = v; }
    while (sp--) unset_var(st[sp]);
    return est;
}
int main(int argc, char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
#endif
    N = atoi(argv[1]); FIX = atoi(argv[2]); M = atoi(argv[3]); V = N+2; M2 = M*M % N;
    if (getenv("NOGAUGE")) nogauge = atoi(getenv("NOGAUGE")); if (getenv("PRINT")) nprint = atoi(getenv("PRINT"));
    FULL = (1u<<N)-1;
    { int inv = 1; for (int x = 1; x < N; x++) if (x*M % N == 1) inv = x; int t = 1;
      for (int s2 = 1; s2 < 3; s2++){ t = t*inv % N; mulperm[s2] = malloc(sizeof(unsigned) << N);
        for (unsigned mk = 0; mk <= FULL; mk++){ unsigned o = 0, q = mk; while (q){ int y = __builtin_ctz(q); q &= q-1; o |= 1u << (y*t % N); } mulperm[s2][mk] = o; } } }
    int INV = getenv("INV") ? atoi(getenv("INV")) : 0;
    if (INV){ /* involution t: fixes index 0, pairs (2p-1, 2p); M = 1 */ if (M != 1 || FIX != 1){ printf("INV needs FIX=1 M=1\n"); return 1; }
        pi[0] = 0; for (int a = 1; a < V; a += 2){ pi[a] = a+1; pi[a+1] = a; } }
    else {
    if ((V-FIX) % 3 || (M*M2) % N != 1 % N){ printf("bad parameters\n"); return 1; }
    for (int i = 0; i < FIX; i++) pi[i] = i;
    for (int a = FIX; a < V; a += 3){ pi[a] = a+1; pi[a+1] = a+2; pi[a+2] = a; } }
    memset(w, -1, sizeof w); memset(varof, -1, sizeof varof);
    /* variables = orbits of unordered pairs */
    for (int i = 0; i < V; i++) for (int k = i+1; k < V; k++){ if (varof[i][k] >= 0) continue;
        int v = nv++, a = i, b = k, s = 0;
        do { va[v][s] = a; vb[v][s] = b; varof[a][b] = varof[b][a] = v; s++; a = pi[a]; b = pi[b]; } while (!((a == i && b == k) || (a == k && b == i)));
        vsz[v] = s; vrow[v] = i; vval[v] = -1; }
    /* groups: row index of the representative (rows of fixed indices, then first index of each cycle) */
    int no = 0; ngrp = 0;
    for (int i = 0; i < V; i++){ int any = 0; gstart[ngrp] = no; for (int v = 0; v < nv; v++) if (vrow[v] == i){ order[no++] = v; any = 1; } if (any) ngrp++; }
    gstart[ngrp] = no;
    if (getenv("GLOBAL")){ ngrp = 1; gstart[1] = no; }
    /* gauge: w -> w - b_i - b_k (+t).  Fix to 0: (FIX>0) w_{0,c} for the first index c of every cycle;
       (FIX=0) the intra-cycle variable of cycle 0 and w_{0,c} for the first index c of every other cycle. */
    int nfixed = 0;
    if (INV){ /* standard form with base 0: row 0 = 0; Baer: w_{k,tk} constant, = 0 after translating the colours */
        for (int k = 1; k < V; k++){ int v = varof[0][k]; if (vval[v] < 0){ if (!set_var(v, 0)){ printf("gauge conflict\n"); return 1; } nfixed++; } }
        for (int a = 1; a < V; a += 2){ int v = varof[a][a+1]; if (!set_var(v, 0)){ printf("gauge conflict\n"); return 1; } nfixed++; } }
    else if (!nogauge){
        if (FIX == 0){ int v = varof[0][1]; if (!set_var(v, 0)){ printf("gauge conflict\n"); return 1; } vfixed[v] = 1; nfixed++; }
        for (int c = (FIX ? FIX : 3); c < V; c += 3){ int v = varof[0][c]; if (!set_var(v, 0)){ printf("gauge conflict\n"); return 1; } vfixed[v] = 1; nfixed++; } }
    fprintf(stderr, "zrho N=%d FIX=%d M=%d: %d indices, %d variables, %d fixed by gauge, %d groups\n", N, FIX, M, V, nv, nfixed, ngrp);
    ngrp = 1; gstart[0] = 0; gstart[1] = no;      /* global MRV */
    FILE *f = fopen(argv[4], "r"); if (!f){ printf("cannot open %s\n", argv[4]); return 1; }
    u64 maxnodes = argc > 5 ? strtoull(argv[5], 0, 10) : 0;
    int M1 = 1; /* inverse of M */ for (int x = 1; x < N; x++) if (x*M % N == 1) M1 = x;
    char line[4096]; double wsum = 0; u64 tn = 0, ts = 0;
    while (fgets(line, sizeof line, f)){
        if (line[0] == '#') continue;
        char *p = line; int id = strtol(p, &p, 10); double orb = strtod(p, &p);
        int pv[MV], np = 0, bad = 0;
        for(;;){ char *q; int i = strtol(p, &q, 10); if (q == p) break; p = q; int k = strtol(p, &p, 10), x = strtol(p, &p, 10);
            int v = varof[i][k], s = 0; while (!((va[v][s] == i && vb[v][s] == k) || (va[v][s] == k && vb[v][s] == i))) s++;
            for (int r = 0; r < s; r++) x = x*M1 % N;
            if (vval[v] >= 0){ if (vval[v] != x) bad = 1; continue; }
            if (!set_var(v, x)){ bad = 1; break; } pv[np++] = v; }
        nodes = 0; sols = 0; limit = maxnodes; hitlimit = 0;
        if (!bad) go(0, 0);
        printf("class %d orbit %.0f nodes %llu sols %llu%s%s\n", id, orb, nodes, sols, bad ? " PRESET-CONFLICT" : "", hitlimit ? " LIMIT" : ""); fflush(stdout);
        wsum += orb*sols; tn += nodes; ts += sols;
        while (np--) unset_var(pv[np]); }
    printf("total N=%d FIX=%d M=%d: nodes=%llu sols=%llu weighted_sols=%.0f\n", N, FIX, M, tn, ts, wsum);
    return 0;
}
