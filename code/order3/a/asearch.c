/* asearch.c - exhaustive search for type A_f (E = Z_N, rho of order 3 permutes the vertices cyclically and acts on E as multiplication by alpha). Derived from bsearch2.c.
   rho(u,v,w) = (alpha w, alpha u, alpha v), fixed point (0,0,0) (f(0) = 0). Lines: (c0,c1,c2) -> (alpha c2, alpha c0, alpha c1). g(0) is not normalised.
   f, g are orthomorphisms with h(-alpha h(x)) = alpha (x - h(x)). Permutation of point orbits pi(t) = -alpha f(t), of line orbits pi'(j) = -alpha g(j).
   d[t][c] = j  =>  d[pi(t)][alpha (c + g(j) - f(t))] = pi'(j) (see order3.md). All other conditions as in bsearch2.
   usage: asearch N alpha donefile [gfirst gcount]   env AS_FIX=1 or 7: only g with that number of fixed columns (type A1 or A7) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
typedef unsigned long long u64;
#define MX 32
static int N, AL, al[MX], G[MX], F[MX];
static int d[MX][MX], colflag[MX][MX];
static u64 rowR1[MX], rowR2[MX], colY[MX], colW[MX], pairR[MX][MX], pairC[MX][MX], FULLM;
static u64 nodes, sols, fvals, fdiff;
static int add[MX][MX], sub[MX][MX];
static int doneRows[MX], ndone, PI[MX], PJ[MX], gfix, ffix, nrowsdone;
static u64 colc[MX]; static unsigned *negt; static int VERIFY;
static inline u64 rotl(u64 m, int a){ return a ? ((m<<a)|(m>>(N-a))) & FULLM : m; }
static int pc(u64 x){ return __builtin_popcountll(x); }
static int check(int t, int c, int j){
    if (colflag[j][c] >= 0) return 0;
    int a = add[c][j], b = add[c][G[j]];
    if (a == t || b == F[t]) return 0;
    if ((rowR1[t]>>a | rowR2[t]>>b | colY[j]>>sub[t][c] | colW[j]>>sub[F[t]][c]) & 1) return 0;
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
static int place(int t, int c, int j){
    if (!check(t,c,j)) return 0;
    int nr = 0, nc = 0;
    for (int c2 = 1; c2 < N; c2++){ int t2 = colflag[j][c2]; if (t2 < 0) continue;
        int e = sub[c][c2], f = sub[c2][c];
        if ((pairR[t][t2]>>e & 1) || (pairR[t2][t]>>f & 1)){ unplace_part(t,c,j,nr,0); return 0; }
        pairR[t][t2] |= 1ULL<<e; pairR[t2][t] |= 1ULL<<f; nr++; }
    for (int c2 = 1; c2 < N; c2++){ int j2 = d[t][c2]; if (j2 < 0) continue;
        int e = sub[c2][c], f = sub[c][c2];
        if ((pairC[j][j2]>>e & 1) || (pairC[j2][j]>>f & 1)){ unplace_part(t,c,j,nr,nc); return 0; }
        pairC[j][j2] |= 1ULL<<e; pairC[j2][j] |= 1ULL<<f; nc++; }
    d[t][c] = j; colflag[j][c] = t; colc[j] |= 1ULL<<c;
    rowR1[t] |= 1ULL<<add[c][j]; rowR2[t] |= 1ULL<<add[c][G[j]]; colY[j] |= 1ULL<<sub[t][c]; colW[j] |= 1ULL<<sub[F[t]][c];
    return 1;
}
static void unplace(int t, int c, int j){
    d[t][c] = -1; colflag[j][c] = -1; colc[j] &= ~(1ULL<<c);
    rowR1[t] &= ~(1ULL<<add[c][j]); rowR2[t] &= ~(1ULL<<add[c][G[j]]); colY[j] &= ~(1ULL<<sub[t][c]); colW[j] &= ~(1ULL<<sub[F[t]][c]);
    unplace_part(t,c,j,1<<30,1<<30);
}
/* place values orbit by orbit under rho */
static inline void Mmap(int t, int c, int j, int *t1, int *c1, int *j1){ *t1 = PI[t]; *c1 = al[sub[add[c][G[j]]][F[t]]]; *j1 = PJ[j]; }
static int place3(int t, int c, int j){
    int t1, c1, j1, t2, c2, j2; Mmap(t,c,j,&t1,&c1,&j1);
    if (t1 == t && c1 == c && j1 == j) return place(t,c,j);
    Mmap(t1,c1,j1,&t2,&c2,&j2);
    if (c1 == 0 || c2 == 0) return 0;
    { int t3, c3, j3; Mmap(t2,c2,j2,&t3,&c3,&j3); if (t3 != t || c3 != c || j3 != j){ printf("M^3 != 1\n"); exit(4); } }
    if (!place(t,c,j)) return 0;
    if (!place(t1,c1,j1)){ unplace(t,c,j); return 0; }
    if (!place(t2,c2,j2)){ unplace(t1,c1,j1); unplace(t,c,j); return 0; }
    return 1;
}
static void unplace3(int t, int c, int j){
    int t1, c1, j1, t2, c2, j2; Mmap(t,c,j,&t1,&c1,&j1);
    if (t1 == t && c1 == c && j1 == j){ unplace(t,c,j); return; }
    Mmap(t1,c1,j1,&t2,&c2,&j2);
    unplace(t2,c2,j2); unplace(t1,c1,j1); unplace(t,c,j);
}
static void search(int t);
static void choose_f(void){
    int t = -1; for (int x = 0; x < N; x++) if (F[x] < 0){ t = x; break; }
    if (t < 0){ if (ffix != gfix) return;
        sols++; printf("SOL N=%d fix=%d g:", N, gfix); for (int x = 0; x < N; x++) printf(" %d", G[x]); printf(" f:"); for (int x = 0; x < N; x++) printf(" %d", F[x]);
        for (int a = 0; a < N; a++){ printf(" |"); for (int c = 1; c < N; c++) printf(" %d", d[a][c]); } printf("\n"); fflush(stdout); return; }
    for (int y = 0; y < N; y++){
        int t1 = sub[0][al[y]], rr[3], yy[3], nr;
        if (t1 == t){ if (ffix >= gfix) continue; rr[0] = t; yy[0] = y; nr = 1; }
        else { int y1 = al[sub[t][y]], t2 = sub[0][al[y1]], y2 = sub[0][al[al[t]]];
            if (F[t1] >= 0 || t2 == t || t2 == t1 || F[t2] >= 0) continue;
            rr[0] = t; rr[1] = t1; rr[2] = t2; yy[0] = y; yy[1] = y1; yy[2] = y2; nr = 3; }
        u64 vm = 0, dm = 0; for (int a = 0; a < nr; a++){ vm |= 1ULL<<yy[a]; dm |= 1ULL<<sub[yy[a]][rr[a]]; }
        if (pc(vm) != nr || pc(dm) != nr || (fvals & vm) || (fdiff & dm)) continue;
        nodes++;
        for (int a = 0; a < nr; a++){ F[rr[a]] = yy[a]; PI[rr[a]] = rr[(a+1)%nr]; } fvals |= vm; fdiff |= dm; if (nr == 1) ffix++;
        for (int a = 0; a < nr; a++) for (int u = 0; u < N; u++){ if (F[u] < 0 || u == rr[a]) continue;
            pairR[rr[a]][u] |= 1ULL<<sub[F[rr[a]]][F[u]]; pairR[u][rr[a]] |= 1ULL<<sub[F[u]][F[rr[a]]]; }
        search(t);
        for (int a = 0; a < nr; a++) for (int u = 0; u < N; u++){ if (F[u] < 0 || u == rr[a]) continue;
            pairR[rr[a]][u] &= ~(1ULL<<sub[F[rr[a]]][F[u]]); pairR[u][rr[a]] &= ~(1ULL<<sub[F[u]][F[rr[a]]]); }
        for (int a = 0; a < nr; a++) F[rr[a]] = -1; fvals &= ~vm; fdiff &= ~dm; if (nr == 1) ffix--;
    }
}
static void search(int t){
    nodes++;
    u64 cm[MX]; int bestn = 1<<30, kind = -1, bc = 0, bt = 0, be = 0, empty = 0;
    { u64 forb[MX]; u64 x1 = rowR1[t] | 1ULL<<t, x2 = rowR2[t] | 1ULL<<F[t];
      for (int j = 0; j < N; j++){
        u64 f = colc[j] | rotl(x1, j ? N-j : 0) | rotl(x2, G[j] ? N-G[j] : 0) | rotl(negt[colY[j]], t) | rotl(negt[colW[j]], F[t]);
        for (u64 m = colc[j]; m; m &= m-1){ int c2 = __builtin_ctzll(m); f |= rotl(pairR[t][colflag[j][c2]], c2); }
        for (int c2 = 1; c2 < N; c2++){ int j2 = d[t][c2]; if (j2 >= 0) f |= rotl(negt[pairC[j][j2]], c2); }
        forb[j] = f; }
      for (int c = 1; c < N; c++){ if (d[t][c] >= 0) continue; empty++;
        u64 m = 0; for (int j = 0; j < N; j++) if (!(forb[j]>>c & 1)) m |= 1ULL<<j;
        if (VERIFY){ u64 m0 = 0; for (int j = 0; j < N; j++) if (check(t,c,j)) m0 |= 1ULL<<j; if (m0 != m){ printf("VERIFY mismatch t=%d c=%d %llx %llx\n", t, c, m0, m); exit(3); } }
        if (!m) return; cm[c] = m; int n = pc(m); if (n < bestn){ bestn = n; kind = 0; bc = c; } } }
    for (int q = 0; q < ndone; q++){ int t2 = doneRows[q]; u64 need = ~pairR[t][t2] & FULLM;
        while (need){ int e = __builtin_ctzll(need); need &= need-1; int n = 0;
            for (int c = 1; c < N; c++){ if (c == e || d[t][c] >= 0) continue; if (cm[c]>>d[t2][sub[c][e]] & 1) n++; }
            if (n == 0) return; if (n < bestn){ bestn = n; kind = 1; bt = t2; be = e; } } }
    { u64 need = ~pairR[t][t] & FULLM;
        while (need){ int e = __builtin_ctzll(need); need &= need-1; int n = 0;
            for (int c = 1; c < N; c++){ if (c == e) continue; int c2 = sub[c][e]; int a = d[t][c], b = d[t][c2];
                if (a >= 0 && b >= 0) continue;
                if (a >= 0) n += cm[c2]>>a & 1; else if (b >= 0) n += cm[c]>>b & 1; else n += pc(cm[c] & cm[c2]); }
            if (n == 0) return; if (n < bestn){ bestn = n; kind = 2; be = e; } } }
    if (empty == 0){
        int k0 = ndone; doneRows[ndone++] = t;
        if (PI[t] != t){ int t1 = PI[t], t2 = PI[t1];
            if ((~pairR[t][t1] & FULLM) || (~pairR[t][t2] & FULLM)){ ndone = k0; return; }
            doneRows[ndone++] = t1; doneRows[ndone++] = t2; }
        choose_f();
        ndone = k0; return;
    }
    if (kind == 0){
        u64 m = cm[bc];
        while (m){ int j = __builtin_ctzll(m); m &= m-1;
            if (place3(t,bc,j)){ search(t); unplace3(t,bc,j); } }
    } else if (kind == 1){
        for (int c = 1; c < N; c++){ if (c == be || d[t][c] >= 0) continue; int j = d[bt][sub[c][be]];
            if (!(cm[c]>>j & 1)) continue;
            if (place3(t,c,j)){ search(t); unplace3(t,c,j); } }
    } else {
        for (int c = 1; c < N; c++){ if (c == be) continue; int c2 = sub[c][be]; int a = d[t][c], b = d[t][c2];
            if (a >= 0 && b >= 0) continue;
            if (a >= 0){ if ((cm[c2]>>a & 1) && place3(t,c2,a)){ search(t); unplace3(t,c2,a); } }
            else if (b >= 0){ if ((cm[c]>>b & 1) && place3(t,c,b)){ search(t); unplace3(t,c,b); } }
            else { u64 m = cm[c] & cm[c2];
                while (m){ int j = __builtin_ctzll(m); m &= m-1;
                    if (place3(t,c,j)){
                        if (d[t][c2] >= 0){ if (d[t][c2] == j) search(t); }      /* case: c2 was the rho-image of c */
                        else if (place3(t,c2,j)){ search(t); unplace3(t,c2,j); }
                        unplace3(t,c,j); } } } }
    }
}
/* ---- enumeration of g ---- */
static int (*glist)[MX]; static long long ng, gcap;
static int gg[MX]; static u64 gv, gd;
static int md(int x){ x %= N; if (x < 0) x += N; return x; }
static void geng(int x){
    while (x < N && gg[x] >= 0) x++;
    if (x == N){ if (ng == gcap){ gcap = gcap ? gcap*2 : 1024; glist = realloc(glist, gcap*sizeof(*glist)); } memcpy(glist[ng++], gg, sizeof gg); return; }
    for (int y = 0; y < N; y++){
        int x1 = sub[0][al[y]], rr[3], yy[3], nr;
        if (x1 == x){ rr[0] = x; yy[0] = y; nr = 1; }
        else { int y1 = al[sub[x][y]], x2 = sub[0][al[y1]], y2 = sub[0][al[al[x]]];
            if (gg[x1] >= 0 || x2 == x || x2 == x1 || gg[x2] >= 0) continue;
            rr[0] = x; rr[1] = x1; rr[2] = x2; yy[0] = y; yy[1] = y1; yy[2] = y2; nr = 3; }
        u64 vm = 0, dm = 0; for (int a = 0; a < nr; a++){ vm |= 1ULL<<yy[a]; dm |= 1ULL<<sub[yy[a]][rr[a]]; }
        if (pc(vm) != nr || pc(dm) != nr || (gv & vm) || (gd & dm)) continue;
        for (int a = 0; a < nr; a++) gg[rr[a]] = yy[a]; gv |= vm; gd |= dm;
        geng(x+1);
        for (int a = 0; a < nr; a++) gg[rr[a]] = -1; gv &= ~vm; gd &= ~dm; }
}
static int gcd(int a, int b){ return b ? gcd(b, a%b) : a; }
static int canonical(const int *g){
    for (int m = 2; m < N; m++){ if (gcd(m,N) != 1) continue; int mi = 1; while (md(m*mi) != 1) mi++;
        for (int x = 0; x < N; x++){ int v = md(m*g[md(mi*x)]); if (v < g[x]) return 0; if (v > g[x]) break; } }
    return 1;
}
int main(int argc, char **argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
    printf("priority class = 0x%lx pid = %lu\n", GetPriorityClass(GetCurrentProcess()), GetCurrentProcessId());
#endif
    N = atoi(argv[1]); AL = atoi(argv[2]); char *donefile = argv[3];
    long long gfirst = argc > 4 ? atoll(argv[4]) : 0, gcount = argc > 5 ? atoll(argv[5]) : (1LL<<60);
    FULLM = (1ULL<<N)-1; VERIFY = getenv("BS_VERIFY") != NULL;
    if (N > 21){ printf("N <= 21\n"); return 1; }
    negt = malloc(sizeof(unsigned) << N); for (unsigned m = 0; m < (1u<<N); m++){ unsigned r = m & 1; for (int i = 1; i < N; i++) if (m>>i & 1) r |= 1u<<(N-i); negt[m] = r; }
    for (int a = 0; a < N; a++){ al[a] = md(AL*a); for (int b = 0; b < N; b++){ add[a][b] = md(a+b); sub[a][b] = md(a-b); } }
    if (md(AL*AL*AL) != 1 || AL == 1){ printf("alpha must have order 3\n"); return 1; }
    memset(gg,-1,sizeof gg); gv = 0; gd = 0; geng(0);
    long long ncan = 0; int (*can)[MX] = malloc((ng+1)*sizeof(*can));
    for (long long i = 0; i < ng; i++) if (canonical(glist[i])) memcpy(can[ncan++], glist[i], sizeof gg);
    printf("N=%d alpha=%d: orthomorphisms g with g(-alpha g(x)) = alpha(x - g(x)): %lld, canonical: %lld\n", N, AL, ng, ncan);
    char *done = calloc(ncan+1, 1); u64 tn = 0, ts = 0, cnt = 0; long long id; u64 a, b;
    FILE *fp = fopen(donefile, "r"); if (fp){ while (fscanf(fp, "%lld %llu %llu", &id, &a, &b) == 3) if (id < ncan) done[id] = 1; fclose(fp); }
    int fixok[MX+1], hist[MX+1] = {0}; { char *e = getenv("AS_FIX"); for (int i = 0; i <= MX; i++) fixok[i] = e ? 0 : 1; if (e){ char *p = e; while (*p){ fixok[atoi(p)] = 1; while (*p && *p != ',') p++; if (*p) p++; } } }
    for (long long q = gfirst; q < ncan && q < gfirst+gcount; q++){ if (done[q]) continue;
        memcpy(G, can[q], sizeof G);
        memset(d,-1,sizeof d); memset(colflag,-1,sizeof colflag); memset(F,-1,sizeof F); F[0] = 0; PI[0] = 0; fvals = 1; fdiff = 1; ndone = 0; ffix = 1; gfix = 0;
        for (int x = 0; x < N; x++){ PJ[x] = sub[0][al[G[x]]]; if (PJ[x] == x) gfix++; }
        memset(rowR1,0,sizeof rowR1); memset(rowR2,0,sizeof rowR2); memset(colY,0,sizeof colY); memset(colW,0,sizeof colW); memset(colc,0,sizeof colc);
        for (int t = 0; t < N; t++) for (int u = 0; u < N; u++){
            pairR[t][u] = 1ULL | (1ULL<<sub[t][u]); pairC[t][u] = 1ULL | (1ULL<<sub[t][u]) | (1ULL<<sub[G[t]][G[u]]); }
        nodes = 0; sols = 0;
        if (!fixok[gfix]){ hist[gfix]++; continue; }
        hist[gfix]++; if (getenv("AS_COUNT")) continue;
        search(0);
        fp = fopen(donefile, "a"); fprintf(fp, "%lld %llu %llu\n", q, nodes, sols); fclose(fp);
        printf("g#%lld fix=%d nodes=%llu sols=%llu\n", q, gfix, nodes, sols); fflush(stdout);
    }
    printf("fixed-column histogram (this session, all scanned g):"); for (int i = 0; i <= MX; i++) if (hist[i]) printf(" %d:%d", i, hist[i]); printf("\n");
    long long need = 0; for (long long q = 0; q < ncan; q++){ int gf = 0; for (int x = 0; x < N; x++) if (md(-AL*can[q][x]) == x) gf++; if (fixok[gf]) need++; }
    fp = fopen(donefile, "r"); if (!fp){ printf("nothing done\n"); return 0; } while (fscanf(fp, "%lld %llu %llu", &id, &a, &b) == 3){ tn += a; ts += b; cnt++; } fclose(fp);
    if ((long long)cnt == need) printf("all canonical g done: %lld g (of %lld canonical, fix filter), nodes=%llu, sols=%llu\n", need, ncan, tn, ts);
    else printf("partial: %llu of %lld g done, nodes=%llu, sols=%llu\n", cnt, ncan, tn, ts);
    return 0;
}
