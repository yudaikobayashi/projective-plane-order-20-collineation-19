/* dcheck.c - second program, written separately from dsearch.c. Works from the line side (an even function phi_j per column j).
   Uses only the definition of a plane:
   (S) shape of a line: a -> a + phi_j(a) and a -> a - phi_j(a) are injective on a != 0 and do not take the values j / -j.
   (C) two interior points ((a1,b1),(a2,b2)) lie on at most one interior line. Normalised by translations of E to cov[b1][b2][a2-a1].
   The dual condition (meet of two lines), D1 and distinctness of j in a row are not used (they follow from (C)).
   Branching: columns j = 0,1,2,... in order, inside a column p = 1..H in order (no MRV). sym=1: column 0 canonical under the multipliers.
   usage: dcheck N sym */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#endif
#define MX 40
static int N, H, SYM;
static int phi[MX][MX];              /* phi[j][p] = t */
static unsigned char cov[MX][MX][MX];
static unsigned char plus[MX][MX], minus[MX][MX];   /* plus[j][s]: a+phi_j(a)=s already used */
static unsigned long long nodes, sols, col0;
static int md(int x){ x %= N; if (x < 0) x += N; return x; }
static int gcd(int a,int b){ return b?gcd(b,a%b):a; }
/* register a pair of points; on failure return 0 (caller undoes the trail) */
static int trail_b1[1<<12], trail_b2[1<<12], trail_e[1<<12]; static int ntrail;
static int mark(int a1,int b1,int a2,int b2){
    int e = md(a2-a1);
    if (cov[b1][b2][e]) return 0;
    cov[b1][b2][e] = 1; cov[b2][b1][md(-e)] = 1;
    trail_b1[ntrail]=b1; trail_b2[ntrail]=b2; trail_e[ntrail]=e; ntrail++;
    return 1;
}
static void undo_to(int k){
    while (ntrail > k){ ntrail--; int b1=trail_b1[ntrail], b2=trail_b2[ntrail], e=trail_e[ntrail];
        cov[b1][b2][e] = 0; cov[b2][b1][md(-e)] = 0; }
}
static int col0_canonical(void){
    int img[MX];
    for (int m = 2; m < N; m++){ if (gcd(m,N)!=1) continue;
        for (int p = 1; p <= H; p++){ int q = md(m*p); if (q > H) q = N-q; img[q] = md(m*phi[0][p]); }
        for (int p = 1; p <= H; p++){ if (img[p] < phi[0][p]) return 0; if (img[p] > phi[0][p]) break; }
    }
    return 1;
}
static void go(int j, int p){
    nodes++;
    if (p > H){
        if (j == 0){ col0++; if (SYM && !col0_canonical()) return; }
        if (j == N-1){ sols++; return; }
        go(j+1, 1); return;
    }
    for (int t = 0; t < N; t++){
        int s1 = md(p+t), s2 = md(-p+t), m1 = md(p-t), m2 = md(-p-t);
        if (s1==j || s2==j || m1==md(-j) || m2==md(-j)) continue;
        if (plus[j][s1] || plus[j][s2] || minus[j][m1] || minus[j][m2]) continue;
        int k = ntrail, ok = 1;
        if (!mark(p,t,N-p,t)) ok = 0;
        for (int q = 1; ok && q < p; q++){ int t2 = phi[j][q];
            if (!mark(p,t,q,t2) || !mark(p,t,N-q,t2) || !mark(N-p,t,q,t2) || !mark(N-p,t,N-q,t2)) ok = 0; }
        if (ok){
            plus[j][s1]=plus[j][s2]=1; minus[j][m1]=minus[j][m2]=1; phi[j][p]=t;
            go(j, p+1);
            plus[j][s1]=plus[j][s2]=0; minus[j][m1]=minus[j][m2]=0;
        }
        undo_to(k);
    }
}
int main(int argc,char**argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), 0x40);
    printf("priority class = 0x%lx\n", GetPriorityClass(GetCurrentProcess()));
#endif
    N = atoi(argv[1]); SYM = argc>2?atoi(argv[2]):1; H=(N-1)/2;
    go(0,1);
    printf("dcheck N=%d n=%d sym=%d: col0=%llu nodes=%llu sols=%llu\n", N, N+1, SYM, col0, nodes, sols);
    return 0;
}
